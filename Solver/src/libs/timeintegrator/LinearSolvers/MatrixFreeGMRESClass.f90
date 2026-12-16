!//////////////////////////////////////////////////////
!
!      Class for solving linear systems using a matrix free GMRES
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
#ifdef HAS_PETSC
#include "petsc/finclude/petsc.h"
#endif
module MatrixFreeGMRESClass
#ifdef HAS_PETSC
   use petsc
#endif
   use GenericLinSolverClass  , only: GenericLinSolver_t, MatrixShift_FCN, MatrixShift, LTS_invw, LTS_invwElem, &
                                      LMP_a, LMP_b, LMP_c
   use SMConstants            , only: RP, STD_OUT, LINE_LENGTH
   use DGSEMClass             , only: DGSem, ComputeTimeDerivative_f
   use FTValueDictionaryClass , only: FTValueDictionary
   use MatrixClass            , only: Matrix_t, DenseBlockDiagMatrix_t, SparseBlockDiagMatrix_t, csrMat_t, PETSCMatrix_t
   use AnalyticalJacobian     , only: AnJacobian_t
   use LinearMultigridSolverClass, only: LinearMultigridSolver_t, MG_CoarseSolve
   use PhysicsStorage        , only: NCONS, NGRAD, CTD_IGNORE_MODE
   use MPI_Utilities          , only: infNorm, L2Norm, MPI_SumAll
   use Utilities              , only: AlmostEqual
   implicit none
   
   private
   public   :: MatFreeGMRES_t
   
   abstract interface
      function MatrixAction_t(x)
         use SMConstants
         real(kind=RP), intent(in) :: x(:)
         real(kind=RP)             :: MatrixAction_t(size(x))
      end function
   end interface
   
!  ***********************
!  Matrix-Free GMRES class
!  ***********************
   type PetscPC_t
      integer, allocatable       :: rows(:), cols(:), perm(:)
      real(kind=RP), allocatable :: vals(:)
      logical                    :: ready = .FALSE.
      logical                    :: external = .FALSE.   ! the Mat belongs to a PETSCMatrix_t (MPI path)
      character(len=32)          :: prefix = ""
#ifdef HAS_PETSC
      Mat                        :: A
      KSP                        :: ksp
      Vec                        :: b, x
#endif
   end type PetscPC_t

   type :: MLOwnerPtr_t
      type(PetscPC_t), pointer :: pc => null()
   end type MLOwnerPtr_t
   type(MLOwnerPtr_t) :: mlCoarsePC                                ! PETSc preconditioner of the multilevel p-MG coarsest level

   type :: LineBlock_t
      real(kind=RP), allocatable :: M(:,:)
      integer      , allocatable :: piv(:)
      integer                    :: n = 0, kl = 0, ku = 0      ! banded line matrix (LAPACK storage)
   end type LineBlock_t

   type, extends(GenericLinSolver_t) :: MatFreeGMRES_t
      integer                              :: m = 30            ! Number of GMRES iterations before restart (PETSc default)
      integer                              :: maxiter = 500
      real(kind=RP)                        :: tol = 1e-15_RP
      real(kind=RP)                        :: res = -1._RP
      integer                              :: ERROR_CODE = 0
      real(kind=RP)                        :: norm0 = -1._RP
      real(kind=RP), allocatable           :: RHS(:)
      real(kind=RP), allocatable           :: x(:)
      real(kind=RP), allocatable           :: x0(:)
      real(kind=RP)                        :: rnorm
      real(kind=RP)                        :: target_res        ! Residual target: max(tol*||b||, tol)
      logical                              :: eqScaling = .FALSE. ! "linsolver equation scaling": GMRES on W*A*x = W*b
      real(kind=RP), allocatable           :: Wv(:)             ! W: per-equation weights (largest RHS equation norm / RHS norm of the equation)
      real(kind=RP)                        :: eps_fd            ! Finite-difference step factor for the matrix action
      logical                              :: ExternalLinearization = .FALSE.  ! Ur and F_Ur are set by the outer solver (GMRES preconditioner)
      
      real(kind=RP)                        :: timesolve        ! Time at the solution
      real(kind=RP)                        :: dtsolve          ! dt for the solution
      real(kind=RP)                        :: Ashift = 0.0_RP  ! Shift (-BDF coefficient/dt) applied to BlockA
      logical                              :: BlockAReady = .FALSE. ! BlockA holds a (shifted and factorized) Jacobian
      
!     Variables for matrix-free matrix action
!     ---------------------------------------
      real(kind=RP), allocatable           :: F_Ur(:)          ! Qdot at the beginning of solving procedure
      real(kind=RP), allocatable           :: Ur(:)            ! Q at the beginning of solving procedure
      
!     Variables for user-defined matrix action
!     ----------------------------------------
      logical                                    :: UserDef_Ax = .FALSE.
      procedure(MatrixAction_t), nopass, pointer :: User_MatrixAction => null()
      
!     Variables for preconditioners
!     -----------------------------
      integer                                :: Preconditioner    ! Which preconditioner is being used (PC_NONE, PC_GMRES, PC_BlockJacobi)
      ! Block-Jacobi:
      class(Matrix_t), allocatable           :: BlockA            ! Block-diagonal Jacobian matrix for BlockJacobi preconditioner
      class(Matrix_t), allocatable           :: BlockPreco        ! LU factorized Block-diagonal Jacobian matrix for BlockJacobi preconditioner (in each block Matrix = L+U, Indexes = LU-pivots)
      ! GMRES:
      type(MatFreeGMRES_t), pointer, private :: PCsolver          ! Inner GMRES solver for preconditioning
      ! Block-SGS (BlockA is the full CSR Jacobian, BlockD its diagonal blocks, BlockPreco their LU):
      type(DenseBlockDiagMatrix_t)           :: BlockD
      type(DenseBlockDiagMatrix_t)           :: BlockDLU
      integer                                :: sgsSweeps = 1     ! Symmetric (forward + backward) sweeps per application
      ! Block-Line (BlockA is the full CSR Jacobian): lines of strongly coupled elements, built from the
      ! Jacobian block norms (no mesh structure assumed); line l holds the elements lnElem(lnPtr(l):lnPtr(l+1)-1)
      ! in order; block-tridiagonal factors per position: Sinv = S^{-1}, L = A(e_k,e_{k-1}), G = S^{-1} A(e_k,e_{k+1})
      integer                                :: nLines = 0
      integer, allocatable                   :: lnPtr(:), lnElem(:)
      real(kind=RP)                          :: lineRatio = 2.0_RP   ! a link joins a line if it is lineRatio x stronger than the competitors
      logical                                :: lineFixed = .FALSE.  ! build the lines once (first Jacobian) and keep them
      logical                                :: lineDump  = .FALSE.
      integer                                :: lineRebuild = 0      ! with lineFixed: rebuild the lines every n Jacobians (0: never)
      integer                                :: lnJacCount = 0       ! Jacobian evaluations seen by the line preconditioner
      logical                                :: lnBuildNow = .TRUE.  ! the next LineSetup after a new Jacobian builds the lines
      logical                                :: lnMaskFrozen = .FALSE. ! the face mask holds the in-line faces only
      type(LineBlock_t), allocatable         :: lnSinv(:), lnL(:), lnG(:)   ! block Thomas (no LAPACK)
      type(LineBlock_t), allocatable         :: lnAB(:)                     ! banded LU per line (LAPACK dgbtrf)
      type(LineBlock_t), allocatable         :: lnS(:)                      ! block Thomas: LU (dgetrf) of S_k, per line position
      logical                                :: lineThomas = .TRUE.         ! "line solver" = "thomas" (default) or "banded"
      logical                                :: lineWall   = .TRUE.         ! "line wall seeding": lines start at the wall elements
      ! PETSc (BlockA is the full CSR Jacobian, copied into a PETSc SeqAIJ matrix; P⁻¹ = one KSPSolve
      ! with the options given in "petsc options", default "-ksp_type preonly -pc_type ilu"):
      type(PetscPC_t)                        :: petscPC
      ! p-multigrid (two levels): Block-Jacobi smoothing on the fine level (BlockA/BlockPreco)
      ! and a coarse level of order "pmg coarse order" (child sem, full analytical Jacobian,
      ! solved with PETSc, options "pmg coarse petsc options")
      type(DGSem), pointer                   :: pmgSem => null()
      type(AnJacobian_t)                     :: pmgJac
      type(csrMat_t)                         :: pmgA
      type(PetscPC_t)                        :: pmgPC
      integer                                :: pmgPre = 1, pmgPost = 1
      logical                                :: pmgLine = .FALSE.    ! "pmg smoother = line": element-line smoother (full CSR fine Jacobian)
      real(kind=RP)                          :: pmgOmega = 1.0_RP    ! "pmg smoother damping"
      real(kind=RP)                          :: pmgAshift = 0.0_RP
      logical                                :: pmgAReady = .FALSE.
      integer, allocatable                   :: pmgFoff(:), pmgCoff(:)
      integer                                :: pmgDimC = 0
      type(LinearMultigridSolver_t), pointer :: mlpmg => null()   ! multilevel p-multigrid preconditioner
      type(PetscPC_t), pointer               :: mlPC => null()    ! PETSc solve on its coarsest level
      real(kind=RP)                          :: mlDt = -1.0_RP    ! dt of its current set-up
      
!     Krylov subspace variables
!     -------------------------
      real(kind=RP), allocatable, private  :: H(:,:)
      real(kind=RP), allocatable, private  :: W(:)
      real(kind=RP), allocatable, private  :: V(:,:)           ! Orthogonal vectors of Krylov subspace (Arnoldi)
      real(kind=RP), allocatable, private  :: Z(:,:)
      real(kind=RP), allocatable, private  :: Y(:)
      real(kind=RP), allocatable, private  :: cc(:)
      real(kind=RP), allocatable, private  :: ss(:)
      real(kind=RP), allocatable, private  :: g(:)
      
      
      contains
         ! Overridden procedures:
         procedure                           :: Construct         => GMRES_Construct
         procedure                           :: Destroy           => GMRES_Destruct
         procedure                           :: SetRHSValue
         procedure                           :: SetRHSValues
         procedure                           :: SetOperatorDt
         procedure                           :: LineSetup
         procedure                           :: LinePrepareJacobian
         procedure                           :: ReSetOperatorDt
         procedure                           :: GetXValue
         procedure                           :: GetX
         procedure                           :: SetRHS            => GMRES_SetRHS
         procedure                           :: Getxnorm
         procedure                           :: Getrnorm
         procedure                           :: Solve             => GMRES_Solve
         ! Own procedures
         procedure                           :: SetTol
         procedure                           :: SetMaxIter
         procedure                           :: SetMaxInnerIter
         procedure                           :: SetInitialGuess
         procedure                           :: SetMatrixAction   => GMRES_SetMatrixAction
         
         ! Internal procedures:
         procedure :: p_F                                   ! Get the time derivative for a specific global Q
         procedure :: MatrixAction  => GMRES_MatrixAction   ! Matrix action
         
         ! Preconditioner action procedures
         procedure :: PC_GMRES_Ax         ! P⁻¹x for GMRES recursive preconditioning
         procedure :: PC_BlockJacobi_Ax   ! P⁻¹x for Block-Jacobi preconditioning
         procedure :: PC_BlockSGS_Ax      ! P⁻¹x for block symmetric Gauss-Seidel preconditioning
         procedure :: PC_BlockLine_Ax     ! P⁻¹x for the element-line (block-tridiagonal) preconditioner
         procedure :: FactorizeDiagonalBlocks
   end type MatFreeGMRES_t

!
!  Module variables
!  ----------------
   integer, parameter :: MAX_OUTER_ITER = 5000 ! this is a "security" limit, should never be reached....
   ! Preconditioners
   integer, parameter :: PC_NONE        = 0
   integer, parameter :: PC_GMRES       = 1
   integer, parameter :: PC_BlockJacobi = 2
   integer, parameter :: PC_BlockSGS    = 3
   integer, parameter :: PC_PETSc       = 4
   integer, parameter :: PC_PMG         = 5
   integer, parameter :: PC_MLPMG       = 6   ! multilevel p-multigrid V-cycle (LinearMultigridSolverClass)
   integer, parameter :: PC_BlockLine   = 7   ! element-line block-tridiagonal solve on the full Jacobian
   
contains
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      recursive subroutine GMRES_Construct(this,DimPrb, globalDimPrb, nEqn,controlVariables, sem,MatrixShiftFunc)
         implicit none
         !------------------------------------------------
         class(MatFreeGMRES_t)  , intent(inout), target :: this
         integer                , intent(in)            :: DimPrb
         integer                , intent(in)            :: globalDimPrb
         integer                , intent(in)            :: nEqn
         TYPE(FTValueDictionary), intent(in), optional  :: controlVariables
         TYPE(DGSem), target                , optional  :: sem
         procedure(MatrixShift_FCN)                     :: MatrixShiftFunc
         !------------------------------------------------
         character(len=LINE_LENGTH)                 :: pc
         integer                                    :: nelem
         integer                                    :: k, Nx, Ny, Nz
         integer, allocatable                       :: ndofelm(:)
         type(LinearMultigridSolver_t), pointer     :: mlC
#ifdef HAS_PETSC
         PetscErrorCode                             :: ierrPC
#endif
         !------------------------------------------------
         
         call this % GenericLinSolver_t % construct(DimPrb, globalDimPrb, nEqn,controlVariables,sem,MatrixShiftFunc)
         
         if ( present(sem) ) this % p_sem => sem
         
         MatrixShift => MatrixShiftFunc
         
         this % DimPrb = DimPrb
         
!        ***********************************         
!        Set variables from controlVariables
!        ***********************************
         if ( present(controlVariables) ) then
            
            if ( controlVariables % containsKey("linsolver equation scaling") ) &
               this % eqScaling = controlVariables % logicalValueForKey("linsolver equation scaling")
!           Inner iterations (before restart)
!           *********************************
            if ( controlVariables % containsKey("gmres inner iterations") ) then
               this % m = controlVariables % integerValueForKey("gmres inner iterations")
            end if
            
!           Preconditioner
!           **************
            pc = controlVariables % StringValueForKey("preconditioner",LINE_LENGTH)
            select case(pc)
!              
!              GMRES preconditioner
!              --------------------
               case('GMRES')
                  if (.not. associated(this % p_sem) ) error stop 'MatFreeGMRES needs sem for "GMRES" preconditioner'
               
                  ! Construct inner GMRES solver (matrix-free, no Jacobian computer needed)
                  allocate (this % PCsolver)
                  call this % PCsolver % Construct(dimprb, globalDimPrb, nEqn, MatrixShiftFunc = MatrixShiftFunc)
                  this % PCsolver % p_sem => sem
                  this % PCsolver % ExternalLinearization = .TRUE.
                  call this % PCsolver % SetMaxInnerIter(15)      ! Hardcoded to 15
                  call this % PCsolver % SetMaxIter(30)           ! Hardcoded to 30
                  this % Preconditioner = PC_GMRES
!              
!              Block-Jacobi preconditioner
!              ---------------------------
               case('Block-Jacobi')
                  if (.not. associated(this % p_sem) ) error stop 'MatFreeGMRES needs sem for "BlockJacobi" preconditioner'
                  
                  if ( controlVariables % containsKey("matrix type") ) then
                     
                     select case ( trim( controlVariables % StringValueForKey("matrix type",LINE_LENGTH) ) )
                        case ('dense block-diagonal')
                           allocate(DenseBlockDiagMatrix_t :: this % BlockA)
                           allocate(DenseBlockDiagMatrix_t :: this % BlockPreco)
                        case ('sparse block-diagonal')
                           allocate(SparseBlockDiagMatrix_t :: this % BlockA)
                           allocate(SparseBlockDiagMatrix_t :: this % BlockPreco)
                        case default
                           write(STD_OUT,'(3A)') 'Not recognized matrix type "', trim( controlVariables % StringValueForKey("matrix type",LINE_LENGTH) ), '"'
                           write(STD_OUT,'(A)' ) '-> Defaulting to "dense block-diagonal"'
                           allocate(DenseBlockDiagMatrix_t :: this % BlockA)
                           allocate(DenseBlockDiagMatrix_t :: this % BlockPreco)
                     end select
                  else
                     allocate(DenseBlockDiagMatrix_t :: this % BlockA)
                     allocate(DenseBlockDiagMatrix_t :: this % BlockPreco)
                  end if
                  
                  nelem = sem % mesh % no_of_elements
                  call this % BlockA     % construct (num_of_Blocks = nelem)
                  call this % BlockPreco % construct (num_of_Blocks = nelem)
                  
                  allocate ( ndofelm(nelem) )
                  do k = 1, nelem
                     Nx = sem % mesh % elements(k) % Nxyz(1)
                     Ny = sem % mesh % elements(k) % Nxyz(2)
                     Nz = sem % mesh % elements(k) % Nxyz(3)
                     ndofelm(k) = NCONS*(Nx+1)*(Ny+1)*(Nz+1)
                  end do
                  call this % BlockPreco % PreAllocate(nnzs = ndofelm)
                  
                  deallocate ( ndofelm )
                  
                  this % Preconditioner = PC_BlockJacobi
!
!              Block symmetric Gauss-Seidel preconditioner (full Jacobian with off-diagonal blocks:
!              needs a Jacobian with the neighbour couplings, e.g. the analytical one with IP)
!              --------------------------------------------------------------------------------
               case('Block-SGS')
                  if (.not. associated(this % p_sem) ) error stop 'MatFreeGMRES needs sem for "Block-SGS" preconditioner'
                  if ( this % withMPI ) error stop 'MatFreeGMRES: "Block-SGS" preconditioner is not implemented with MPI'
                  allocate(csrMat_t :: this % BlockA)
                  call this % BlockA % construct (num_of_Rows = DimPrb)

                  nelem = sem % mesh % no_of_elements
                  call this % BlockD     % construct (num_of_Blocks = nelem)
                  call this % BlockDLU   % construct (num_of_Blocks = nelem)
                  allocate ( ndofelm(nelem) )
                  do k = 1, nelem
                     Nx = sem % mesh % elements(k) % Nxyz(1)
                     Ny = sem % mesh % elements(k) % Nxyz(2)
                     Nz = sem % mesh % elements(k) % Nxyz(3)
                     ndofelm(k) = NCONS*(Nx+1)*(Ny+1)*(Nz+1)
                  end do
                  call this % BlockD     % PreAllocate(nnzs = ndofelm)
                  call this % BlockDLU   % PreAllocate(nnzs = ndofelm)
                  deallocate ( ndofelm )

                  if ( controlVariables % containsKey("sgs sweeps") ) then
                     this % sgsSweeps = controlVariables % integerValueForKey("sgs sweeps")
                  end if
                  this % Preconditioner = PC_BlockSGS
!
!              Element-line preconditioner (full Jacobian; lines from the Jacobian couplings)
!              -----------------------------------------------------------------------------
               case('Block-Line')
                  if (.not. associated(this % p_sem) ) error stop 'MatFreeGMRES needs sem for "Block-Line" preconditioner'
!                 MPI: the lines are local to each rank (they end at the MPI faces); the CSR matrix holds only
!                 local columns (non-preallocated assembly, MPI faces masked out, see LinePrepareJacobian)
                  allocate(csrMat_t :: this % BlockA)
                  call this % BlockA % construct (num_of_Rows = DimPrb)
                  if ( controlVariables % containsKey("line ratio") ) &
                     this % lineRatio = controlVariables % doublePrecisionValueForKey("line ratio")
                  if ( controlVariables % containsKey("line fixed") ) &
                     this % lineFixed = controlVariables % logicalValueForKey("line fixed")
                  if ( controlVariables % containsKey("line rebuild interval") ) &
                     this % lineRebuild = controlVariables % integerValueForKey("line rebuild interval")
                  if ( controlVariables % containsKey("line solver") ) &
                     this % lineThomas = ( trim(controlVariables % stringValueForKey("line solver", LINE_LENGTH)) /= "banded" )
                  if ( controlVariables % containsKey("line wall seeding") ) &
                     this % lineWall = controlVariables % logicalValueForKey("line wall seeding")
                  if ( controlVariables % containsKey("line dump") ) &
                     this % lineDump = controlVariables % logicalValueForKey("line dump")
                  this % Preconditioner = PC_BlockLine
!
!              PETSc preconditioner on the full assembled (analytical) Jacobian, sequential:
!              ILU(k), ASM, GAMG, ... selected with "petsc options"
!              -----------------------------------------------------------------------------
               case('PETSc')
#ifdef HAS_PETSC
                  if (.not. associated(this % p_sem) ) error stop 'MatFreeGMRES needs sem for "PETSc" preconditioner'
                  if ( this % withMPI ) then
!                    distributed (MPIAIJ) Jacobian: PETSCMatrix_t with global block indices
                     allocate(PETSCMatrix_t :: this % BlockA)
                     call this % BlockA % construct (num_of_Rows = DimPrb, num_of_TotalRows = globalDimPrb)
!                    point blocks of NCONS unknowns (used by AMG: nodal aggregation)
                     select type (BlkA => this % BlockA)
                     type is (PETSCMatrix_t)
                        call MatSetBlockSize(BlkA % A, NCONS, ierrPC)
                     end select
                  else
                     allocate(csrMat_t :: this % BlockA)
                     call this % BlockA % construct (num_of_Rows = DimPrb)
                  end if
                  call PETScPC_Init(this % petscPC, controlVariables, "petsc options", &
                                    "-ksp_type preonly -pc_type ilu", "")
                  this % Preconditioner = PC_PETSc
#else
                  error stop 'MatFreeGMRES: "PETSc" preconditioner needs a build with WITH_PETSC=YES'
#endif
!                 
!
!              Two-level p-multigrid: fine Block-Jacobi smoothing + coarse-order correction (PETSc)
!              ------------------------------------------------------------------------------------
               case('p-multigrid')
#ifdef HAS_PETSC
                  if (.not. associated(this % p_sem) ) error stop 'MatFreeGMRES needs sem for "p-multigrid" preconditioner'
                  if ( this % withMPI ) error stop 'MatFreeGMRES: "p-multigrid" preconditioner is not implemented with MPI'
                  if ( controlVariables % containsKey("pmg smoother") ) then
                     select case ( trim(controlVariables % StringValueForKey("pmg smoother",LINE_LENGTH)) )
                     case ('line')
                        this % pmgLine = .TRUE.
                     case ('block-jacobi')
                        this % pmgLine = .FALSE.
                     case default
                        error stop 'MatFreeGMRES: "pmg smoother" must be "block-jacobi" or "line"'
                     end select
                  end if
                  if ( controlVariables % containsKey("pmg smoother damping") ) &
                     this % pmgOmega = controlVariables % doublePrecisionValueForKey("pmg smoother damping")
                  if ( this % pmgLine ) then
!                    element-line smoother: full CSR fine Jacobian, lines as in "Block-Line"
                     allocate(csrMat_t :: this % BlockA)
                     call this % BlockA % construct (num_of_Rows = DimPrb)
                     if ( controlVariables % containsKey("line ratio") ) &
                        this % lineRatio = controlVariables % doublePrecisionValueForKey("line ratio")
                     if ( controlVariables % containsKey("line fixed") ) &
                        this % lineFixed = controlVariables % logicalValueForKey("line fixed")
                     if ( controlVariables % containsKey("line rebuild interval") ) &
                        this % lineRebuild = controlVariables % integerValueForKey("line rebuild interval")
                     if ( controlVariables % containsKey("line solver") ) &
                        this % lineThomas = ( trim(controlVariables % stringValueForKey("line solver", LINE_LENGTH)) /= "banded" )
                     if ( controlVariables % containsKey("line wall seeding") ) &
                        this % lineWall = controlVariables % logicalValueForKey("line wall seeding")
                     if ( controlVariables % containsKey("line dump") ) &
                        this % lineDump = controlVariables % logicalValueForKey("line dump")
                  else
                     allocate(DenseBlockDiagMatrix_t :: this % BlockA)
                     allocate(DenseBlockDiagMatrix_t :: this % BlockPreco)
                     nelem = sem % mesh % no_of_elements
                     call this % BlockA     % construct (num_of_Blocks = nelem)
                     call this % BlockPreco % construct (num_of_Blocks = nelem)
                     allocate ( ndofelm(nelem) )
                     do k = 1, nelem
                        Nx = sem % mesh % elements(k) % Nxyz(1)
                        Ny = sem % mesh % elements(k) % Nxyz(2)
                        Nz = sem % mesh % elements(k) % Nxyz(3)
                        ndofelm(k) = NCONS*(Nx+1)*(Ny+1)*(Nz+1)
                     end do
                     call this % BlockA     % PreAllocate(nnzs = ndofelm)
                     call this % BlockPreco % PreAllocate(nnzs = ndofelm)
                     deallocate ( ndofelm )
                  end if
                  if ( controlVariables % containsKey("pmg pre smooths") ) &
                     this % pmgPre  = controlVariables % integerValueForKey("pmg pre smooths")
                  if ( controlVariables % containsKey("pmg post smooths") ) &
                     this % pmgPost = controlVariables % integerValueForKey("pmg post smooths")
                  call PMG_ConstructCoarse(this, controlVariables, nEqn)
                  this % Preconditioner = PC_PMG
#else
                  error stop 'MatFreeGMRES: "p-multigrid" preconditioner needs a build with WITH_PETSC=YES'
#endif
!
!              Multilevel p-multigrid V-cycle: Block-Jacobi smoothing (matrix-free finest level, assembled
!              Jacobians on the coarse levels) and a PETSc solve (e.g. AMG, ILU(0)) on the coarsest level
!              ("multigrid levels", "define levels x/y/z", "pre/post smooths", "pmg coarse petsc options",
!              "coarse viscous discretization")
!              ---------------------------------------------------------------------------------------------
               case('multilevel p-multigrid')
                  if (.not. associated(this % p_sem) ) error stop 'MatFreeGMRES needs sem for "multilevel p-multigrid"'
                  if ( this % withMPI ) error stop 'MatFreeGMRES: "multilevel p-multigrid" is not implemented with MPI'
                  allocate(this % mlpmg)
                  call this % mlpmg % construct(DimPrb, globalDimPrb, nEqn, controlVariables, sem, MatrixShiftFunc)
                  mlC => this % mlpmg % Coarsest()
                  if ( mlC % matrixBased ) then
!                    Assembled coarsest level: PETSc solve (with "pmg matrix-based coarse levels = .false.",
!                    every level is matrix-free and Block-Jacobi smoothed, and PETSc is not needed)
                     allocate(this % mlPC)
                     call PETScPC_Init(this % mlPC, controlVariables, "pmg coarse petsc options", &
                                       "-pc_type ilu -pc_factor_levels 0", "pmgc_")
                     mlCoarsePC % pc => this % mlPC
                     MG_CoarseSolve => MLPMG_CoarseSolve
                  else
                     nullify(MG_CoarseSolve)
                  end if
                  this % Preconditioner = PC_MLPMG
!              No preconditioner
!              -----------------
               case ('none','')
                  this % Preconditioner = PC_NONE
               case default
                  write(STD_OUT,*) trim(pc), ' preconditioner not found. No preconditioner will be used for GMRES'
                  this % Preconditioner = PC_NONE
            end select
         else
            this % Preconditioner = PC_NONE
         end if
         
         if ( present(sem) .and. ((this % Preconditioner == PC_BlockJacobi) .or. (this % Preconditioner == PC_BlockSGS) &
                                  .or. (this % Preconditioner == PC_BlockLine) .or. (this % Preconditioner == PC_PETSc) .or. (this % Preconditioner == PC_PMG)) ) then
            if ( (this % Preconditioner == PC_BlockLine) .and. this % withMPI ) this % Jacobian % preAllocate = .FALSE.
            call this % Jacobian % Configure (sem % mesh, nEqn, this % BlockA)
         end if
         
!        ******************
!        Allocate variables
!        ******************
         
         allocate(this % RHS (DimPrb))
         allocate(this % x0  (DimPrb))
         allocate(this % x   (DimPrb))
         allocate(this % F_Ur(DimPrb))
         allocate(this % Ur  (DimPrb))
         this%x0 = 0.0_RP
         allocate(this%W (DimPrb))
         call AllocateKrylovSpace(this)
         
      end subroutine GMRES_Construct
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     (Re)allocates the storage that depends on the restart length m
!
      subroutine AllocateKrylovSpace(this)
         implicit none
         class(MatFreeGMRES_t), intent(inout) :: this
         
         if (allocated(this%V )) deallocate(this%V )
         if (allocated(this%Z )) deallocate(this%Z )
         if (allocated(this%H )) deallocate(this%H )
         if (allocated(this%Y )) deallocate(this%Y )
         if (allocated(this%cc)) deallocate(this%cc)
         if (allocated(this%ss)) deallocate(this%ss)
         if (allocated(this%g )) deallocate(this%g )
         
         allocate(this%V (this%DimPrb,this%m+1))
         if (this % Preconditioner /= PC_NONE) allocate(this%Z(this%DimPrb,this%m))
         allocate(this%H (this%m+1,this%m))
         allocate(this%Y (this%m))
         allocate(this%cc(this%m))
         allocate(this%ss(this%m))
         allocate(this%g (this%m+1))
         
      end subroutine AllocateKrylovSpace
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE SetRHSValue(this, irow, value)
         IMPLICIT NONE
         !-----------------------------------------------------------
         CLASS(MatFreeGMRES_t), INTENT(INOUT) :: this
         INTEGER              , INTENT(IN)    :: irow
         REAL(KIND=RP)        , INTENT(IN)    :: value
         !-----------------------------------------------------------
         
         this % RHS (irow) = value
         
      END SUBROUTINE SetRHSValue
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE SetRHSValues(this, nvalues, irow, values)
         IMPLICIT NONE
         !------------------------------------------------------
         CLASS(MatFreeGMRES_t)       , INTENT(INOUT)     :: this
         INTEGER                     , INTENT(IN)        :: nvalues
         INTEGER      , DIMENSION(1:), INTENT(IN)        :: irow
         REAL(KIND=RP), DIMENSION(1:), INTENT(IN)        :: values
         !------------------------------------------------------
         INTEGER                                        :: i
         
         DO i=1, nvalues
            IF (irow(i)<0) CYCLE
            this % RHS(irow(i)) = values(i)
         END DO
         
      END SUBROUTINE SetRHSValues
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
   subroutine GMRES_SetRHS(this, RHS)
      implicit none
      !-arguments-----------------------------------------------------------
      class(MatFreeGMRES_t), intent(inout)  :: this
      real(kind=RP)            , intent(in) :: RHS(this % DimPrb)
      !---------------------------------------------------------------------
      
      this % RHS = RHS
      
   end subroutine GMRES_SetRHS
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE GetXValue(this,irow,x_i)       
         IMPLICIT NONE
         !-----------------------------------------------------------
         CLASS(MatFreeGMRES_t), INTENT(INOUT) :: this
         INTEGER              , INTENT(IN)    :: irow
         REAL(KIND=RP)        , INTENT(OUT)   :: x_i
         !-----------------------------------------------------------
         
         x_i = this % x(irow)
         
      END SUBROUTINE GetXValue
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      function GetX(this) result(x)
         IMPLICIT NONE
         !-----------------------------------------------------------
         CLASS(MatFreeGMRES_t), INTENT(INOUT) :: this
         REAL(KIND=RP)                        :: x(this % DimPrb)
         !-----------------------------------------------------------
         
         x = this % x
         
      end function GetX
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
   FUNCTION Getxnorm(this,TypeOfNorm) RESULT(xnorm)
      IMPLICIT NONE
      !-----------------------------------------------------------
      CLASS(MatFreeGMRES_t), INTENT(INOUT) :: this
      CHARACTER(len=*)                         :: TypeOfNorm
      REAL(KIND=RP)                            :: xnorm
      !-----------------------------------------------------------
      
      SELECT CASE (TypeOfNorm)
         CASE ('infinity')
            xnorm = infNorm(this % x)
         CASE ('l2')
            xnorm = L2Norm(this % x)
         CASE DEFAULT
            error stop 'MatFreeSmoothClass ERROR: Norm not implemented yet'
      END SELECT
   END FUNCTION Getxnorm
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
   FUNCTION Getrnorm(this) RESULT(rnorm)
      IMPLICIT NONE
!
!     ----------------------------------------
!     Currently implemented with infinity norm
!     ----------------------------------------
!
      !-----------------------------------------------------------
      CLASS(MatFreeGMRES_t), INTENT(INOUT) :: this
      REAL(KIND=RP)                            :: rnorm
      !-----------------------------------------------------------
      REAL(KIND=RP)                            :: residual(this % DimPrb)
      !-----------------------------------------------------------
      
!~      rnorm = this % rnorm
      rnorm = this % res
      
   END FUNCTION Getrnorm
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine SetMaxInnerIter(this,m)
         implicit none
         !------------------------------------------------
         class(MatFreeGMRES_t), intent(inout) :: this 
         integer                              :: m
         !------------------------------------------------
         
         this % m = m
         if (allocated(this % V)) call AllocateKrylovSpace(this)
         
      end subroutine SetMaxInnerIter
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      recursive subroutine GMRES_Destruct(this)
         implicit none
         !-arguments--------------------------------------
         class(MatFreeGMRES_t), intent(inout)          :: this
         !------------------------------------------------
         
         deallocate(this % RHS )
         deallocate(this % x   )
         deallocate(this % x0  )
         deallocate(this % F_Ur)
         deallocate(this % Ur  )
         
         deallocate(this%V)
         deallocate(this%H)
         deallocate(this%W)
         deallocate(this%Y)
         deallocate(this%cc)
         deallocate(this%ss)
         deallocate(this%g)
         if (allocated(this%Z)) deallocate(this%Z)
         
         select case (this % Preconditioner)
            case (PC_GMRES)
               call this % PCsolver % destroy
               deallocate(this % PCsolver)
            case (PC_BlockJacobi)
               call this % BlockA % destruct
               call this % BlockPreco % destruct
            case (PC_BlockLine)
               call this % BlockA % destruct
               if (allocated(this % lnSinv)) deallocate(this % lnSinv)
               if (allocated(this % lnS))    deallocate(this % lnS)
               if (allocated(this % lnL))    deallocate(this % lnL, this % lnG)
               if (allocated(this % lnAB))   deallocate(this % lnAB)
            case (PC_BlockSGS)
               call this % BlockA % destruct
               call this % BlockD % destruct
               call this % BlockDLU % destruct
            case (PC_PETSc)
               call this % BlockA % destruct
               call PETScPC_Destroy(this % petscPC)
            case (PC_PMG)
               call this % BlockA % destruct
               if ( this % pmgLine ) then
                  if (allocated(this % lnSinv)) deallocate(this % lnSinv)
               if (allocated(this % lnS))    deallocate(this % lnS)
               if (allocated(this % lnL))    deallocate(this % lnL, this % lnG)
                  if (allocated(this % lnAB))   deallocate(this % lnAB)
               else
                  call this % BlockPreco % destruct
               end if
               call PETScPC_Destroy(this % pmgPC)
         end select
         
         this % UserDef_Ax        = .FALSE.
         this % User_MatrixAction => null()
         
      end subroutine GMRES_Destruct
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE SetOperatorDt(this, dt)  ! Modify for matrix peconditioners...
         IMPLICIT NONE
         !-arguments--------------------------------------
         CLASS(MatFreeGMRES_t), INTENT(INOUT) :: this
         REAL(KIND=RP)        , INTENT(IN)    :: dt
         !------------------------------------------------
         REAL(KIND=RP) :: shift

         this % dtsolve = dt
         
!        BlockA is a newly computed Jacobian: shift it and factorize
!        -----------------------------------------------------------
         if (this % Preconditioner == PC_BlockJacobi) then
            shift = MatrixShift(dt)
            call ShiftBlockA(this, shift)
            call this % BlockA % FactorizeBlocks_LU(this % BlockPreco)
            this % Ashift      = shift
            this % BlockAReady = .TRUE.
         else if (this % Preconditioner == PC_BlockSGS) then
            shift = MatrixShift(dt)
            call this % BlockA % shift( shift )
            call this % FactorizeDiagonalBlocks
            this % Ashift      = shift
            this % BlockAReady = .TRUE.
         else if (this % Preconditioner == PC_BlockLine) then
            shift = MatrixShift(dt)
            call this % BlockA % shift( shift )
            call this % LineSetup(buildLines = this % lnBuildNow .or. (this % nLines == 0))
            this % Ashift      = shift
            this % BlockAReady = .TRUE.
         else if (this % Preconditioner == PC_PETSc) then
            shift = MatrixShift(dt)
            call this % BlockA % shift( shift )
            call PETScPC_Update(this % petscPC, this % BlockA, newPattern = .TRUE.)
            this % Ashift      = shift
            this % BlockAReady = .TRUE.
         else if (this % Preconditioner == PC_PMG) then
            shift = MatrixShift(dt)
            call this % BlockA % shift( shift )
            if ( this % pmgLine ) then
               call this % LineSetup(buildLines = this % lnBuildNow .or. (this % nLines == 0))
            else
               call this % BlockA % FactorizeBlocks_LU(this % BlockPreco)
            end if
            this % Ashift      = shift
            this % BlockAReady = .TRUE.
            call this % pmgA % shift( shift )
            call PETScPC_Update(this % pmgPC, this % pmgA, newPattern = .TRUE.)
            this % pmgAshift = shift
            this % pmgAReady = .TRUE.
         end if
         
      END SUBROUTINE SetOperatorDt
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE ReSetOperatorDt(this, dt)  ! Modify for matrix peconditioners...
         IMPLICIT NONE
         !------------------------------------------------
         CLASS(MatFreeGMRES_t), INTENT(INOUT)  :: this
         REAL(KIND=RP)        , INTENT(IN)     :: dt
         !------------------------------------------------
         REAL(KIND=RP) :: shift
         
         this % dtsolve = dt
         
!        BlockA holds J + Ashift*I: replace the shift with the one of the new dt (the Jacobian
!        itself does not depend on dt) and factorize again
!        ------------------------------------------------------------------------------------
         if ( (this % Preconditioner == PC_BlockJacobi) .and. this % BlockAReady ) then
            shift = MatrixShift(dt)
            if ( AlmostEqual(shift, this % Ashift) ) return
            call ShiftBlockA(this, shift - this % Ashift)
            call this % BlockA % FactorizeBlocks_LU(this % BlockPreco)
            this % Ashift = shift
         else if ( (this % Preconditioner == PC_BlockSGS) .and. this % BlockAReady ) then
            shift = MatrixShift(dt)
            if ( AlmostEqual(shift, this % Ashift) ) return
            call this % BlockA % shift( shift - this % Ashift )
            call this % FactorizeDiagonalBlocks
            this % Ashift = shift
         else if ( (this % Preconditioner == PC_BlockLine) .and. this % BlockAReady ) then
            shift = MatrixShift(dt)
            if ( AlmostEqual(shift, this % Ashift) ) return
            call this % BlockA % shift( shift - this % Ashift )
            call this % LineSetup(buildLines = .FALSE.)
            this % Ashift = shift
         else if ( (this % Preconditioner == PC_PETSc) .and. this % BlockAReady ) then
            shift = MatrixShift(dt)
            if ( AlmostEqual(shift, this % Ashift) ) return
            call this % BlockA % shift( shift - this % Ashift )
            call PETScPC_Update(this % petscPC, this % BlockA, newPattern = .FALSE.)
            this % Ashift = shift
         else if ( (this % Preconditioner == PC_PMG) .and. this % BlockAReady ) then
            shift = MatrixShift(dt)
            if ( AlmostEqual(shift, this % Ashift) ) return
            call this % BlockA % shift( shift - this % Ashift )
            if ( this % pmgLine ) then
               call this % LineSetup(buildLines = .FALSE.)
            else
               call this % BlockA % FactorizeBlocks_LU(this % BlockPreco)
            end if
            this % Ashift = shift
            call this % pmgA % shift( shift - this % pmgAshift )
            call PETScPC_Update(this % pmgPC, this % pmgA, newPattern = .FALSE.)
            this % pmgAshift = shift
         end if
         
      END SUBROUTINE ReSetOperatorDt
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine SetTol(this,tol)
         implicit none
         class(MatFreeGMRES_t), intent(inout)      :: this
         real(kind = RP)                        :: tol
         this%tol = MAX(tol, EPSILON(1._RP)) ! This limits the solver tolerance to the used real precicision
         
      end subroutine SetTol
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!    
      subroutine SetMaxIter(this,maxiter)
         implicit none
         class(MatFreeGMRES_t), intent(inout)          :: this
         integer                                :: maxiter
         
         this%maxiter = maxiter
      end subroutine SetMaxIter
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine SetInitialGuess(this,x0)
         implicit none
         class(MatFreeGMRES_t), intent(inout)         :: this
         real(kind = RP)                           :: x0(:)
         
         this%x0 = x0
      end subroutine
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      recursive subroutine innerGMRES(this, ComputeTimeDerivative)
!
!        One restart cycle of (flexible, right-preconditioned) GMRES
!        -> Convergence is checked on the Givens-rotated residual estimate,
!           always after the rotation of the current column has been applied.
!
         implicit none
         class(MatFreeGMRES_t), intent(inout)   :: this
         procedure(ComputeTimeDerivative_f)     :: ComputeTimeDerivative
         integer                                :: i, j, k, m
         real(kind = RP)                        :: tmp1, tmp2, hnext
         
         this % CONVERGED = .FALSE.
         this % ERROR_CODE = 0
         
!        Initial residual
!        ----------------
         call this % MatrixAction(this%x0,this%V(:,1), ComputeTimeDerivative)
         
         this%V(:,1) = this%RHS - this%V(:,1)   
         if (this % eqScaling) this%V(:,1) = this % Wv * this%V(:,1)
         this%g      = 0.0_RP
         this%g(1)   = L2Norm(this%V(:,1))
         this%res    = this%g(1)
         
         if (this%g(1) <= this%target_res) then
            this%x = this%x0
            this%CONVERGED = .TRUE.
            return
         end if
         
         this%V(:,1) = this%V(:,1) / this%g(1)
         
         this%H = 0.0_RP
         m = 0
         do j = 1, this%m ! Krylov loop
            select case (this % Preconditioner)
               case (PC_GMRES)
                  call this % PC_GMRES_Ax(this%V(:,j),this%Z(:,j), ComputeTimeDerivative)
                  call this % MatrixAction(this%Z(:,j),this%W, ComputeTimeDerivative)
               case (PC_BlockJacobi)
                  if (this % eqScaling) then
                     call this % PC_BlockJacobi_Ax(this%V(:,j) / this % Wv,this%Z(:,j))
                     call this % MatrixAction(this%Z(:,j),this%W, ComputeTimeDerivative)
                     this%W = this % Wv * this%W
                  else
                     call this % PC_BlockJacobi_Ax(this%V(:,j),this%Z(:,j))
                     call this % MatrixAction(this%Z(:,j),this%W, ComputeTimeDerivative)
                  end if
               case (PC_BlockSGS)
                  call this % PC_BlockSGS_Ax(this%V(:,j),this%Z(:,j))
                  call this % MatrixAction(this%Z(:,j),this%W, ComputeTimeDerivative)
               case (PC_BlockLine)
                  call this % PC_BlockLine_Ax(this%V(:,j),this%Z(:,j))
                  call this % MatrixAction(this%Z(:,j),this%W, ComputeTimeDerivative)
               case (PC_PETSc)
                  call PETScPC_Apply(this % petscPC, this%V(:,j), this%Z(:,j))
                  call this % MatrixAction(this%Z(:,j),this%W, ComputeTimeDerivative)
               case (PC_PMG)
                  call PMG_Apply(this, this%V(:,j), this%Z(:,j), ComputeTimeDerivative)
                  call this % MatrixAction(this%Z(:,j),this%W, ComputeTimeDerivative)
               case (PC_MLPMG)
                  call this % mlpmg % PrecApply(this%V(:,j), this%Z(:,j), ComputeTimeDerivative)
                  call this % MatrixAction(this%Z(:,j),this%W, ComputeTimeDerivative)
               case default ! PC_NONE
                  call this % MatrixAction(this%V(:,j),this%W, ComputeTimeDerivative)
            end select
            
!           Modified Gram-Schmidt
!           ---------------------
            do i = 1,j
               this%H(i,j) = dot_product(this%W,this%V(:,i))
               call MPI_SumAll(this%H(i,j))
               
               this%W = this%W - this%H(i,j) * this%V(:,i)
            end do
            
            hnext = L2Norm(this%W)
            this%H(j+1,j) = hnext
            
!           Apply previous Givens rotations to the new column
!           -------------------------------------------------
            do i = 1, j-1
               tmp1 = this%H(i,j)
               tmp2 = this%H(i+1,j)
               this%H(i,j)   = this%cc(i) * tmp1 + this%ss(i) * tmp2
               this%H(i+1,j) = this%cc(i) * tmp2 - this%ss(i) * tmp1
            end do 
            
!           New rotation
!           ------------
            tmp1 = sqrt(this%H(j,j)**2 + this%H(j+1,j)**2)
            
            if (tmp1 <= tiny(1._RP)) then    ! A*Z(:,j) = 0: the Krylov space can't be extended
               this%ERROR_CODE = -1
               exit
            end if
            
            this%cc(j)  = this%H(j,j)   / tmp1
            this%ss(j)  = this%H(j+1,j) / tmp1
            this%g(j+1) = -this%ss(j) * this%g(j)
            this%g(j)   =  this%cc(j) * this%g(j)
            this%H(j,j) = tmp1
            this%H(j+1,j) = 0.0_RP
            
            m = j
            this%res   = abs(this%g(j+1))
            this%niter = this%niter + 1
            
            if (this%res <= this%target_res) then
               this%CONVERGED = .TRUE.
               exit
            end if
            
!           Happy breakdown: the solution lies in the current Krylov space
!           -> |g(j+1)| = |s_j g(j)| is then ~0 and the check above has already exited
!           --------------------------------------------------------------------------
            if (hnext <= epsilon(1._RP) * tmp1) then
               this%CONVERGED = .TRUE.
               exit
            end if
            
            this%V(:,j+1) = this%W / hnext
            
            if (this%niter >= this%maxiter) exit
         end do ! End of Krylov loop
         
!        Solve the upper-triangular system H(1:m,1:m) y = g(1:m)
!        -------------------------------------------------------
         do k = m, 1, -1
            this%y(k) = (this%g(k) - dot_product(this%H(k,k+1:m), this%y(k+1:m))) / this%H(k,k)
         end do
         
         select case (this % Preconditioner)
            case (PC_NONE)
               this%x = this%x0 + matmul(this%V(:,1:m),this%y(1:m))
            case default !PC_GMRES, PC_BlockJacobi
               this%x = this%x0 + matmul(this%Z(:,1:m),this%y(1:m))
         end select
       end subroutine innerGMRES
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
! 
      recursive subroutine GMRES_Solve(this, nEqn, nGradEqn, ComputeTimeDerivative, tol, maxiter,time,dt,computeA)
         implicit none
         !----------------------------------------------------
         class(MatFreeGMRES_t), target, intent(inout)      :: this
         integer,       intent(in)                :: nEqn
         integer,       intent(in)                :: nGradEqn
         procedure(ComputeTimeDerivative_f)                :: ComputeTimeDerivative
         real(kind=RP), optional                   :: tol
         integer      , optional                   :: maxiter
         real(kind=RP), optional                   :: time
         real(kind=RP), optional                   :: dt
         logical      , optional  , intent(inout)  :: computeA                !<> In case of block preconditioning, this tells the solver if the block preconditioner should be calculated
         !----------------------------------------------------
         integer                                :: i
         real(kind=RP)                          :: bnorm
         logical                                :: newSetup
         type(LinearMultigridSolver_t), pointer :: mlC
         integer(kind=8)                        :: tj0, tj1, trate
         !----------------------------------------------------
         
!        Set the optional values
!        -----------------------
         
         if (present(tol)    ) this % tol = max(tol, epsilon(1._RP))
         if (present(maxiter)) this % maxiter = maxiter
         
         if ( present(time) ) then
            this % timesolve = time
         else
            error stop ':: MatFreeGMRES needs the solution time'
         end if
         if ( present(dt) ) then
            this % dtsolve = dt
         else
            error stop ':: MatFreeGMRES needs the dt'
         end if
         
!        Linearization state: Ur, F_Ur = F(Ur) and the finite-difference step
!        (the GMRES preconditioner receives them from the outer solver)
!        ---------------------------------------------------------------------
         if ( (.not. this % UserDef_Ax) .and. (.not. this % ExternalLinearization) ) then
            if (.not. associated(this % p_sem) ) error stop 'MatFreeGMRES needs sem or MatrixAction'
            call this % p_sem % mesh % storage % local2GlobalQ(this % p_sem % NDOF)
            this % Ur   = this % p_sem % mesh % storage % Q
            this % F_Ur = this % p_F (this % Ur, ComputeTimeDerivative)
            this % eps_fd = sqrt(epsilon(1._RP)) * sqrt(1._RP + L2Norm(this % Ur))   ! Walker-Pernice (PETSc's default)
         end if
         
!        Preconditioner initializations
!        ------------------------------
         select case (this % Preconditioner)
            case (PC_BlockJacobi)
               if ( present(ComputeA)) then
                  if (ComputeA) then
                     call this % Jacobian % Compute (this % p_sem, nEqn, time, this % BlockA, ComputeTimeDerivative, BlockDiagonalized = .TRUE.)
                     call this % SetOperatorDt(dt) ! the matrix is factorized inside
                     
                     ComputeA = .FALSE.
                  else
                     call this % ReSetOperatorDt(dt) ! the time step may have changed (e.g. adaptive dt)
                  end if
               else
                  call this % Jacobian % Compute (this % p_sem, nEqn, time, this % BlockA, ComputeTimeDerivative, BlockDiagonalized = .TRUE.)
                  call this % SetOperatorDt(dt) ! the matrix is factorized inside
                  
               end if
            case (PC_PMG)
               if ( present(ComputeA) ) then
                  if (ComputeA) then
                     if ( this % pmgLine ) call this % LinePrepareJacobian
                     call this % Jacobian % Compute (this % p_sem, nEqn, time, this % BlockA, ComputeTimeDerivative, BlockDiagonalized = (.not. this % pmgLine))
                     call PMG_ComputeCoarseJacobian(this, nEqn, time, ComputeTimeDerivative)
                     call this % SetOperatorDt(dt)
                     ComputeA = .FALSE.
                  else
                     call this % ReSetOperatorDt(dt)
                  end if
               else
                  if ( this % pmgLine ) call this % LinePrepareJacobian
                  call this % Jacobian % Compute (this % p_sem, nEqn, time, this % BlockA, ComputeTimeDerivative, BlockDiagonalized = (.not. this % pmgLine))
                  call PMG_ComputeCoarseJacobian(this, nEqn, time, ComputeTimeDerivative)
                  call this % SetOperatorDt(dt)
               end if
!
!              The coarse-level residual evaluations may leave shared state (e.g. boundary-condition
!              data) of the coarse mesh: evaluate F(Ur) again so that the finite-difference products
!              F(Ur + eps x) - F(Ur) are consistent
!              -----------------------------------------------------------------------------------
               if ( (.not. this % UserDef_Ax) .and. (.not. this % ExternalLinearization) ) then
                  this % F_Ur = this % p_F (this % Ur, ComputeTimeDerivative)
               end if
            case (PC_MLPMG)
!              Set-up (Jacobians and factorizations on all levels) when the Jacobian is recomputed or dt changes
               newSetup = (this % mlDt < 0.0_RP) .or. (.not. AlmostEqual(dt, this % mlDt))
               if ( present(ComputeA) ) then
                  if (ComputeA) newSetup = .TRUE.
                  ComputeA = .FALSE.
               else
                  newSetup = .TRUE.
               end if
               if ( newSetup ) then
                  call this % mlpmg % PrecSetup(ComputeTimeDerivative, time, dt)
                  mlC => this % mlpmg % Coarsest()
                  if ( mlC % matrixBased ) call PETScPC_Update(this % mlPC, mlC % A, newPattern = .TRUE.)
                  this % mlDt = dt
!                 the coarse-level residual evaluations may leave shared boundary data: F(Ur) again
                  if ( (.not. this % UserDef_Ax) .and. (.not. this % ExternalLinearization) ) then
                     this % F_Ur = this % p_F (this % Ur, ComputeTimeDerivative)
                  end if
               end if
            case (PC_BlockSGS, PC_PETSc, PC_BlockLine)
               if ( present(ComputeA) ) then
                  if (ComputeA) then
                     call system_clock(tj0, trate)
                     if ( this % Preconditioner == PC_BlockLine ) call this % LinePrepareJacobian
                     call this % Jacobian % Compute (this % p_sem, nEqn, time, this % BlockA, ComputeTimeDerivative, BlockDiagonalized = .FALSE.)
                     call system_clock(tj1)
                     if ( this % Preconditioner == PC_BlockLine ) &
                        write(STD_OUT,'(A,F8.2,A)') '   Block-Line: Jacobian assembly ', real(tj1-tj0,RP)/trate, ' s'
                     call this % SetOperatorDt(dt)
                     ComputeA = .FALSE.
                  else
                     call this % ReSetOperatorDt(dt)
                  end if
               else
                  if ( this % Preconditioner == PC_BlockLine ) call this % LinePrepareJacobian
                  call this % Jacobian % Compute (this % p_sem, nEqn, time, this % BlockA, ComputeTimeDerivative, BlockDiagonalized = .FALSE.)
                  call this % SetOperatorDt(dt)
               end if
            case (PC_GMRES)
               if (.not. this % UserDef_Ax) then
                  this % PCsolver % Ur     = this % Ur
                  this % PCsolver % F_Ur   = this % F_Ur
                  this % PCsolver % eps_fd = this % eps_fd
               end if
               ! The inner solve only needs to reduce the residual of the (unit-norm) Krylov vector by a factor 10
               call this % PCsolver % SetTol(1e-1_RP)
         end select
         
!        Initializations
!        ---------------
         
         this%niter = 0
         this%CONVERGED = .FALSE.
         this%x0 = 0._RP   ! Good initial guess for the Newton linearized system 
         
!        Convergence target (same convention as PETSc's KSP with rtol=atol=tol)
!        ----------------------------------------------------------------------
         if (this % eqScaling) then
            call SetEquationWeights(this, nEqn)
            bnorm = L2Norm(this % Wv * this % RHS)
         else
            bnorm = L2Norm(this % RHS)
         end if
         this % target_res = max(this % tol * bnorm, this % tol)
         
         if (bnorm == 0.0_RP) then
            this % x     = 0.0_RP
            this % res   = 0.0_RP
            this % rnorm = 0.0_RP
            this % CONVERGED = .TRUE.
            return
         end if
!
!        Outer (restart) loop
!        --------------------
         do i = 1, MAX_OUTER_ITER
            call innerGMRES(this, ComputeTimeDerivative)
            if (this%ERROR_CODE .NE. 0) then
               write(STD_OUT,'(A,I0,A)') ' ** WARNING: GMRES breakdown (error code ', this%ERROR_CODE, ') **'
               this % CONVERGED = .FALSE.
               exit
            end if
            if(this%CONVERGED .OR. (this%niter .GE. this%maxiter)) exit
            this%x0 = this%x
         end do
         
         this % rnorm = this % res
         
         if (i > MAX_OUTER_ITER) write(STD_OUT,*) " ** WARNING!!: Reached max outer iter limit in GMRES ** "
         
      end subroutine GMRES_Solve
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     -----------------------------------------------------------------------------------------
!     Returns the preconditioning product   Pv = P⁻¹ * v for the GMRES recursive preconditioner
!     -----------------------------------------------------------------------------------------
      recursive subroutine PC_GMRES_Ax(this,v, Pv, ComputeTimeDerivative)
         implicit none
         !---------------------------------------------------------
         class(MatFreeGMRES_t), intent(inout) :: this
         real(kind=RP)        , intent(in)    :: v(:)
         real(kind=RP)        , intent(out)   :: Pv(:)
         procedure(ComputeTimeDerivative_f)           :: ComputeTimeDerivative
         !---------------------------------------------------------
          
         call this % PCSolver % SetRHS(v)
         call this % PCSolver % Solve(NCONS, NGRAD, ComputeTimeDerivative,time = this % timesolve, dt = this % dtsolve)
         Pv = this % PCSolver % x
                        
      end subroutine PC_GMRES_Ax
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     --------------------------------------------------------------------------------------
!     Returns the preconditioning product   Pv = P⁻¹ * v for the Block-Jacobi preconditioner
!     --------------------------------------------------------------------------------------
      subroutine PC_BlockJacobi_Ax(this, v, Pv)
         implicit none
         !---------------------------------------------------------
         class(MatFreeGMRES_t), intent(inout) :: this
         real(kind=RP)        , intent(in)    :: v(:)
         real(kind=RP)        , intent(out)   :: Pv(:)
         !---------------------------------------------------------
         integer :: eID
         real(kind=RP), allocatable :: x(:)
         !---------------------------------------------------------
         
         call this % BlockPreco % SolveBlocks_LU(Pv,v)
         
      end subroutine PC_BlockJacobi_Ax
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     ------------------------------------------------------------------------------------------
!     Copies the diagonal blocks of the (shifted) CSR Jacobian BlockA into BlockD and factorizes
!     them (LU) into BlockPreco
!     ------------------------------------------------------------------------------------------
      subroutine FactorizeDiagonalBlocks(this)
         implicit none
         class(MatFreeGMRES_t), intent(inout) :: this
         integer :: k, ii, l, RC0, RCf

         select type (A => this % BlockA)
         type is (csrMat_t)
            do k = 1, this % BlockD % num_of_Blocks
               RC0 = A % BlockIdx(k)
               RCf = A % BlockIdx(k+1) - 1
               this % BlockD % Blocks(k) % Matrix = 0.0_RP
               do ii = RC0, RCf
                  do l = A % Rows(ii), A % Rows(ii+1) - 1
                     if ( (A % Cols(l) >= RC0) .and. (A % Cols(l) <= RCf) ) then
                        this % BlockD % Blocks(k) % Matrix(ii-RC0+1, A % Cols(l)-RC0+1) = A % Values(l)
                     end if
                  end do
               end do
            end do
         class default
            error stop 'FactorizeDiagonalBlocks: the Block-SGS preconditioner needs a CSR matrix'
         end select
         call this % BlockD % FactorizeBlocks_LU(this % BlockDLU)

      end subroutine FactorizeDiagonalBlocks
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     ------------------------------------------------------------------------------------------
!     Returns Pv = P⁻¹ v for the block symmetric Gauss-Seidel preconditioner: sgsSweeps forward
!     + backward block Gauss-Seidel sweeps for A z = v, starting from z = 0, with the element
!     blocks in the mesh order (the first forward sweep is the block lower-triangular solve)
!     ------------------------------------------------------------------------------------------
      subroutine PC_BlockSGS_Ax(this, v, Pv)
         use DenseMatUtilities, only: SolveLU
         implicit none
         !---------------------------------------------------------
         class(MatFreeGMRES_t), intent(inout) :: this
         real(kind=RP)        , intent(in)    :: v(:)
         real(kind=RP)        , intent(out)   :: Pv(:)
         !---------------------------------------------------------
         integer :: sweep, k, nb
         !---------------------------------------------------------

         Pv = 0.0_RP
         nb = this % BlockD % num_of_Blocks
         select type (A => this % BlockA)
         type is (csrMat_t)
            do sweep = 1, this % sgsSweeps
               do k = 1, nb
                  call BlockUpdate(A, k)
               end do
               do k = nb, 1, -1
                  call BlockUpdate(A, k)
               end do
            end do
         end select

      contains

         subroutine BlockUpdate(A, k)
            implicit none
            type(csrMat_t), intent(in) :: A
            integer       , intent(in) :: k
            integer       :: ii, l, RC0, RCf
            real(kind=RP) :: r(A % BlockIdx(k+1) - A % BlockIdx(k))

            RC0 = A % BlockIdx(k)
            RCf = A % BlockIdx(k+1) - 1
            do ii = RC0, RCf
               r(ii-RC0+1) = v(ii)
               do l = A % Rows(ii), A % Rows(ii+1) - 1
                  if ( (A % Cols(l) < RC0) .or. (A % Cols(l) > RCf) ) then
                     r(ii-RC0+1) = r(ii-RC0+1) - A % Values(l) * Pv(A % Cols(l))
                  end if
               end do
            end do
            call SolveLU(ALU      = this % BlockDLU % Blocks(k) % Matrix, &
                         LUpivots = this % BlockDLU % Blocks(k) % Indexes, &
                         x        = Pv(RC0:RCf), &
                         b        = r)
         end subroutine BlockUpdate

      end subroutine PC_BlockSGS_Ax
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     ------------------------------------------------------------------------------------------------
!     Element-line preconditioner. The lines are built from the shifted Jacobian alone (any mesh):
!        * coupling of elements i, j: w_ij = max( |A_ij|_F / |A_ii|_F , |A_ji|_F / |A_jj|_F )
!        * elements are visited by decreasing anisotropy (strongest / second strongest coupling); a line
!          grows from a seed in both directions through the strongest unassigned neighbour, as long as that
!          link is lineRatio times stronger than the other candidate links of the current element and is one
!          of the two strongest links of the neighbour (lines do not branch); leftovers are lines of length 1
!     The block-tridiagonal system of every line is factorized (block Thomas with explicit inverses):
!        S_1 = D_1,  S_k = D_k - L_k S_{k-1}^{-1} U_{k-1},  G_k = S_k^{-1} U_k
!     Couplings to elements outside the line are dropped (line-Jacobi).
!     ------------------------------------------------------------------------------------------------
      subroutine LinePrepareJacobian(this)
!        Called before every new Jacobian of the line preconditioner. Decides whether the lines are
!        built from it (full assembly) or kept ("line fixed"): then only the diagonal blocks and the
!        neighbour blocks inside the lines are assembled (face mask of the analytical Jacobian).
         use MeshTypes, only: HMESH_INTERIOR
         implicit none
         class(MatFreeGMRES_t), intent(inout) :: this
         !---------------------------------------------------------
         integer :: nel, l, k, fID, e1, e2, nInt
         integer, allocatable :: lineOf(:), posOf(:)
         !---------------------------------------------------------
         this % lnJacCount = this % lnJacCount + 1
         this % lnBuildNow = (.not. this % lineFixed) .or. (this % nLines == 0)
         if ( (.not. this % lnBuildNow) .and. (this % lineRebuild > 0) ) &
            this % lnBuildNow = ( mod(this % lnJacCount - 1, this % lineRebuild) == 0 )

         select type (J => this % Jacobian)
         type is (AnJacobian_t)
            if ( this % lnBuildNow ) then
!              lines built from this Jacobian: all interior faces of this rank (no MPI faces)
               if ( allocated(J % faceMask) ) deallocate(J % faceMask)
               allocate( J % faceMask(size(this % p_sem % mesh % faces)) )
               J % faceMask = ( this % p_sem % mesh % faces(:) % faceType == HMESH_INTERIOR )
               this % lnMaskFrozen = .FALSE.
            else if ( .not. this % lnMaskFrozen ) then
               this % lnMaskFrozen = .TRUE.
               if ( allocated(J % faceMask) ) deallocate(J % faceMask)
               nel = this % p_sem % mesh % no_of_elements
               allocate( lineOf(nel), posOf(nel) )
               do l = 1, this % nLines
                  do k = this % lnPtr(l), this % lnPtr(l+1) - 1
                     lineOf(this % lnElem(k)) = l ; posOf(this % lnElem(k)) = k
                  end do
               end do
               allocate( J % faceMask(size(this % p_sem % mesh % faces)) )
               J % faceMask = .FALSE. ; nInt = 0
               do fID = 1, size(this % p_sem % mesh % faces)
                  associate( f => this % p_sem % mesh % faces(fID) )
                  if ( f % faceType /= HMESH_INTERIOR ) cycle
                  nInt = nInt + 1
                  e1 = f % elementIDs(1) ; e2 = f % elementIDs(2)
                  J % faceMask(fID) = ( lineOf(e1) == lineOf(e2) ) .and. ( abs(posOf(e1) - posOf(e2)) == 1 )
                  end associate
               end do
               write(STD_OUT,'(A,I0,A,I0,A)') '   Block-Line: lines frozen, assembling ', count(J % faceMask), ' of ', &
                  nInt, ' interior neighbour couplings'
               deallocate( lineOf, posOf )
            end if
         class default
            this % lnBuildNow = .TRUE.   ! other Jacobians: no mask, the lines are always rebuilt
         end select
      end subroutine LinePrepareJacobian
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine LineSetup(this, buildLines)
         use DenseMatUtilities, only: ComputeLU, SolveLU
         use MeshTypes        , only: HMESH_INTERIOR, HMESH_BOUNDARY
         use BoundaryConditions, only: BCs
         use MPI_Process_Info , only: MPI_Process
         implicit none
         class(MatFreeGMRES_t), intent(inout) :: this
         logical              , intent(in)    :: buildLines
         !---------------------------------------------------------
         integer, parameter :: MAXNB = 32
         integer       :: nel, i, j, k, l, n, ii, nb, e, ep, en, pos, cnt, nsingle, maxlen
         integer, allocatable :: rowBlk(:), nNb(:), nbr(:,:), order(:), assigned(:), fwd(:), bwd(:)
         real(kind=RP), allocatable :: nrm(:,:), dnrm(:), w(:,:), aniso(:), Dk(:,:), Lk(:,:), Uk(:,:), Sk(:,:)
         integer       :: nf, nbk, kd, ro, ir, jc, q, nc, cb(3), co(3), info
         real(kind=RP) :: c1, c2, wj, wcomp
         integer(kind=8) :: t0, t1, t2, rate
         integer       :: fb, nwall, nwallLen
         integer, parameter :: OPP(6) = [2, 1, 5, 6, 3, 4]   ! opposite element side (EFRONT/EBACK, EBOTTOM/ETOP, ERIGHT/ELEFT)
         integer, parameter :: OTHERS(2) = [2, 1]
#ifdef HAS_LAPACK
         external      :: dgbtrf, dgetrf
#endif
         !---------------------------------------------------------

         call system_clock(t0, rate)
         select type (A => this % BlockA)
         type is (csrMat_t)
         nel = this % p_sem % mesh % no_of_elements   ! (with MPI, BlockIdx spans all the global elements)

         if ( buildLines ) then
!           Block norms of the couplings
            allocate( rowBlk(A % num_of_Rows) )
            do k = 1, nel
               rowBlk(A % BlockIdx(k):A % BlockIdx(k+1)-1) = k
            end do
            allocate( nNb(nel), nbr(MAXNB,nel), nrm(MAXNB,nel), dnrm(nel) )
            nNb = 0 ; nrm = 0.0_RP ; dnrm = 0.0_RP
            do i = 1, nel
               do ii = A % BlockIdx(i), A % BlockIdx(i+1) - 1
                  do l = A % Rows(ii), A % Rows(ii+1) - 1
                     j = rowBlk(A % Cols(l))
                     if ( j == i ) then
                        dnrm(i) = dnrm(i) + A % Values(l)**2
                     else
                        do nb = 1, nNb(i)
                           if ( nbr(nb,i) == j ) exit
                        end do
                        if ( nb > nNb(i) ) then
                           if ( nNb(i) == MAXNB ) error stop 'LineSetup: too many neighbours'
                           nNb(i) = nb ; nbr(nb,i) = j
                        end if
                        nrm(nb,i) = nrm(nb,i) + A % Values(l)**2
                     end if
                  end do
               end do
            end do
            dnrm = sqrt(dnrm) ; nrm = sqrt(nrm)
            allocate( w(MAXNB,nel) ) ; w = 0.0_RP
            do i = 1, nel
               do nb = 1, nNb(i)
                  j = nbr(nb,i)
                  w(nb,i) = nrm(nb,i) / dnrm(i)
                  do nbk = 1, nNb(j)
                     if ( nbr(nbk,j) == i ) w(nb,i) = max( w(nb,i), nrm(nbk,j) / dnrm(j) )
                  end do
               end do
            end do
!           Anisotropy and visiting order
            allocate( aniso(nel), order(nel), assigned(nel), fwd(nel), bwd(nel) )
            do i = 1, nel
               c1 = 0.0_RP ; c2 = 0.0_RP
               do nb = 1, nNb(i)
                  if ( w(nb,i) > c1 ) then
                     c2 = c1 ; c1 = w(nb,i)
                  else if ( w(nb,i) > c2 ) then
                     c2 = w(nb,i)
                  end if
               end do
               aniso(i) = c1 / max(c2, tiny(1.0_RP))
            end do
            call SortRealDescending(aniso, order)
!           Lines
            if ( allocated(this % lnPtr) ) deallocate(this % lnPtr, this % lnElem)
            allocate( this % lnPtr(nel+1), this % lnElem(nel) )
            assigned = 0 ; this % nLines = 0 ; pos = 0
!
!           Pass 1: every wall element starts a line into the domain, through the face opposite its wall face,
!           while the coupling across that face dominates the lateral ones (stops at MPI faces)
            nwall = 0 ; nwallLen = 0
            if ( this % lineWall ) then
               do fb = 1, size(this % p_sem % mesh % faces)
                  associate( fw => this % p_sem % mesh % faces(fb) )
                  if ( fw % faceType /= HMESH_BOUNDARY ) cycle
                  if ( .not. IsWall(fw % zone) ) cycle
                  i = fw % elementIDs(1)
                  if ( assigned(i) /= 0 ) cycle
                  this % nLines = this % nLines + 1
                  assigned(i) = this % nLines
                  nf = 0
                  call GrowNormal(i, fw % elementSide(1), fwd, nf)
                  this % lnPtr(this % nLines) = pos + 1
                  pos = pos + 1 ; this % lnElem(pos) = i
                  do k = 1, nf
                     pos = pos + 1 ; this % lnElem(pos) = fwd(k)
                  end do
                  nwall = nwall + 1 ; if ( nf > 0 ) nwallLen = nwallLen + 1
                  end associate
               end do
            end if
!
!           Pass 2: the remaining elements, greedy by anisotropy
            do n = 1, nel
               i = order(n)
               if ( assigned(i) /= 0 ) cycle
               this % nLines = this % nLines + 1
               assigned(i) = this % nLines
               nf = 0
               call Grow(i, 0, fwd, nf)
               nbk = 0
               if ( nf > 0 ) then
                  call Grow(i, fwd(1), bwd, nbk)
               else
                  call Grow(i, 0, bwd, nbk)
               end if
               this % lnPtr(this % nLines) = pos + 1
               do k = nbk, 1, -1
                  pos = pos + 1 ; this % lnElem(pos) = bwd(k)
               end do
               pos = pos + 1 ; this % lnElem(pos) = i
               do k = 1, nf
                  pos = pos + 1 ; this % lnElem(pos) = fwd(k)
               end do
            end do
            this % lnPtr(this % nLines + 1) = pos + 1
            nsingle = 0 ; maxlen = 0
            do l = 1, this % nLines
               cnt = this % lnPtr(l+1) - this % lnPtr(l)
               if ( cnt == 1 ) nsingle = nsingle + 1
               maxlen = max(maxlen, cnt)
            end do
            if ( MPI_Process % doMPIAction ) write(STD_OUT,'(A,I0,A)', advance='no') '   [rank ', MPI_Process % rank, ']'
            write(STD_OUT,'(A,I0,A,I0,A,F6.2,A,I0,A,I0,A,I0,A,I0,A)') '   Block-Line: ', this % nLines, ' lines for ', nel, &
               ' elements (mean length ', real(nel,RP)/this % nLines, ', max ', maxlen, ', single elements ', nsingle, &
               '; ', nwall, ' wall elements, ', nwallLen, ' of them start lines)'
            if ( this % lineDump ) call DumpLines(this)
            deallocate( rowBlk, nNb, nbr, nrm, dnrm, w, aniso, order, assigned, fwd, bwd )
         end if
         call system_clock(t1)
!
!        Factorization of every line (LAPACK): block Thomas with partial pivoting inside each Schur
!        complement ("line solver" = "thomas", default), or banded LU of the whole line ("banded").
!        (Without LAPACK the block Thomas below uses the built-in LuDecomp, which chooses each pivot
!        from the not-yet-updated column, and it failed the self-test; with dgetrf it passes.)
!        ------------------------------------------------------------------------------------------------
#ifdef HAS_LAPACK
         if ( this % lineThomas ) then
            call FactorThomas(A)
         else
         if ( allocated(this % lnAB) ) deallocate(this % lnAB)
         allocate( this % lnAB(this % nLines) )
         do l = 1, this % nLines
            n = 0 ; nb = 0
            do pos = this % lnPtr(l), this % lnPtr(l+1) - 1
               e  = this % lnElem(pos)
               nb = max(nb, A % BlockIdx(e+1) - A % BlockIdx(e))
               n  = n + A % BlockIdx(e+1) - A % BlockIdx(e)
            end do
            this % lnAB(l) % n = n
            if ( this % lnPtr(l+1) - this % lnPtr(l) == 1 ) then
!              single element: dense LU (kl = -1 marks the dense storage)
               e = this % lnElem(this % lnPtr(l))
               this % lnAB(l) % kl = -1
               allocate( this % lnAB(l) % M(n,n), this % lnAB(l) % piv(n) )
               call GetBlock(A, e, e, this % lnAB(l) % M)
               call dgetrf(n, n, this % lnAB(l) % M, n, this % lnAB(l) % piv, info)
               if ( info /= 0 ) then
                  write(STD_OUT,'(A,I0,A,I0)') 'LineSetup: dgetrf failed on element ', e, ', info = ', info
                  error stop
               end if
               cycle
            end if
            this % lnAB(l) % kl = 2*nb - 1
            this % lnAB(l) % ku = this % lnAB(l) % kl
            kd = this % lnAB(l) % kl + this % lnAB(l) % ku + 1
            allocate( this % lnAB(l) % M(2*this % lnAB(l) % kl + this % lnAB(l) % ku + 1, n), this % lnAB(l) % piv(n) )
            this % lnAB(l) % M = 0.0_RP
            ro = 0
            do pos = this % lnPtr(l), this % lnPtr(l+1) - 1
               e = this % lnElem(pos) ; nc = 1 ; cb(1) = e ; co(1) = ro
               if ( pos > this % lnPtr(l) ) then
                  nc = nc + 1 ; cb(nc) = this % lnElem(pos-1) ; co(nc) = ro - (A % BlockIdx(cb(nc)+1) - A % BlockIdx(cb(nc)))
               end if
               if ( pos < this % lnPtr(l+1) - 1 ) then
                  nc = nc + 1 ; cb(nc) = this % lnElem(pos+1) ; co(nc) = ro + (A % BlockIdx(e+1) - A % BlockIdx(e))
               end if
               do ii = A % BlockIdx(e), A % BlockIdx(e+1) - 1
                  ir = ro + ii - A % BlockIdx(e) + 1
                  do k = A % Rows(ii), A % Rows(ii+1) - 1
                     do q = 1, nc
                        if ( (A % Cols(k) >= A % BlockIdx(cb(q))) .and. (A % Cols(k) < A % BlockIdx(cb(q)+1)) ) then
                           jc = co(q) + A % Cols(k) - A % BlockIdx(cb(q)) + 1
                           this % lnAB(l) % M(kd + ir - jc, jc) = this % lnAB(l) % M(kd + ir - jc, jc) + A % Values(k)
                        end if
                     end do
                  end do
               end do
               ro = ro + A % BlockIdx(e+1) - A % BlockIdx(e)
            end do
            call dgbtrf(n, n, this % lnAB(l) % kl, this % lnAB(l) % ku, this % lnAB(l) % M, size(this % lnAB(l) % M,1), &
                        this % lnAB(l) % piv, info)
            if ( info /= 0 ) then
               write(STD_OUT,'(A,I0,A,I0)') 'LineSetup: dgbtrf failed on line ', l, ', info = ', info
               error stop
            end if
         end do
         end if
#else
!        Without LAPACK: block Thomas with explicit inverses (unstable for strongly coupled lines)
         if ( .not. allocated(this % lnSinv) ) allocate( this % lnSinv(nel), this % lnL(nel), this % lnG(nel) )
         do l = 1, this % nLines
            do pos = this % lnPtr(l), this % lnPtr(l+1) - 1
               e  = this % lnElem(pos)
               n  = A % BlockIdx(e+1) - A % BlockIdx(e)
               allocate( Dk(n,n) )
               call GetBlock(A, e, e, Dk)
               if ( pos > this % lnPtr(l) ) then
                  ep = this % lnElem(pos-1)
                  if ( allocated(this % lnL(pos) % M) ) deallocate(this % lnL(pos) % M)
                  allocate( this % lnL(pos) % M(n, A % BlockIdx(ep+1) - A % BlockIdx(ep)) )
                  call GetBlock(A, e, ep, this % lnL(pos) % M)
                  Dk = Dk - matmul( this % lnL(pos) % M, this % lnG(pos-1) % M )
               end if
               if ( allocated(this % lnSinv(pos) % M) ) deallocate(this % lnSinv(pos) % M)
               allocate( this % lnSinv(pos) % M(n,n) )
               call LUInverse(Dk, this % lnSinv(pos) % M)
               deallocate( Dk )
               if ( pos < this % lnPtr(l+1) - 1 ) then
                  en = this % lnElem(pos+1)
                  allocate( Uk(n, A % BlockIdx(en+1) - A % BlockIdx(en)) )
                  call GetBlock(A, e, en, Uk)
                  if ( allocated(this % lnG(pos) % M) ) deallocate(this % lnG(pos) % M)
                  allocate( this % lnG(pos) % M(n, size(Uk,2)) )
                  this % lnG(pos) % M = matmul( this % lnSinv(pos) % M, Uk )
                  deallocate( Uk )
               end if
            end do
         end do
#endif
         call system_clock(t2)
         write(STD_OUT,'(A,F8.2,A,F8.2,A)') '   Block-Line: lines ', real(t1-t0,RP)/rate, ' s, factorization ', &
                                            real(t2-t1,RP)/rate, ' s'
         if ( this % lineDump ) call LineCheck(A)
         class default
            error stop 'LineSetup: the Block-Line preconditioner needs a CSR matrix'
         end select

      contains

#ifdef HAS_LAPACK
         subroutine FactorThomas(A)
!           Block LU along every line (block Thomas), with partial pivoting inside each Schur complement:
!              S_1 = D_1,  S_k = D_k - L_k G_{k-1},  G_k = S_k^{-1} U_k
!           (D_k diagonal block, L_k = A(e_k,e_{k-1}), U_k = A(e_k,e_{k+1})). No pivoting across blocks.
            type(csrMat_t), intent(in) :: A
            integer :: ll, pp, ee, eprev, enext, nn, np, nx, inf
            real(kind=RP), allocatable :: Uk(:,:)
            external :: dgemm, dgetrf, dgetrs
            if ( .not. allocated(this % lnS) ) allocate( this % lnS(nel), this % lnL(nel), this % lnG(nel) )
            do ll = 1, this % nLines
               do pp = this % lnPtr(ll), this % lnPtr(ll+1) - 1
                  ee = this % lnElem(pp)
                  nn = A % BlockIdx(ee+1) - A % BlockIdx(ee)
                  if ( allocated(this % lnS(pp) % M) ) then
                     if ( size(this % lnS(pp) % M,1) /= nn ) deallocate( this % lnS(pp) % M, this % lnS(pp) % piv )
                  end if
                  if ( .not. allocated(this % lnS(pp) % M) ) allocate( this % lnS(pp) % M(nn,nn), this % lnS(pp) % piv(nn) )
                  this % lnS(pp) % n = nn
                  call GetBlock(A, ee, ee, this % lnS(pp) % M)
                  if ( pp > this % lnPtr(ll) ) then
                     eprev = this % lnElem(pp-1) ; np = A % BlockIdx(eprev+1) - A % BlockIdx(eprev)
                     if ( allocated(this % lnL(pp) % M) ) deallocate(this % lnL(pp) % M)
                     allocate( this % lnL(pp) % M(nn,np) )
                     call GetBlock(A, ee, eprev, this % lnL(pp) % M)
!                    S_k = D_k - L_k G_{k-1}
                     call dgemm('N', 'N', nn, nn, np, -1.0_RP, this % lnL(pp) % M, nn, this % lnG(pp-1) % M, np, &
                                1.0_RP, this % lnS(pp) % M, nn)
                  end if
                  call dgetrf(nn, nn, this % lnS(pp) % M, nn, this % lnS(pp) % piv, inf)
                  if ( inf /= 0 ) then
                     write(STD_OUT,'(A,I0,A,I0,A,I0)') 'LineSetup: dgetrf failed on line ', ll, ', element ', ee, ', info = ', inf
                     error stop
                  end if
                  if ( pp < this % lnPtr(ll+1) - 1 ) then
!                    G_k = S_k^{-1} U_k
                     enext = this % lnElem(pp+1) ; nx = A % BlockIdx(enext+1) - A % BlockIdx(enext)
                     if ( allocated(this % lnG(pp) % M) ) deallocate(this % lnG(pp) % M)
                     allocate( this % lnG(pp) % M(nn,nx) )
                     call GetBlock(A, ee, enext, this % lnG(pp) % M)
                     call dgetrs('N', nn, nx, this % lnS(pp) % M, nn, this % lnS(pp) % piv, this % lnG(pp) % M, nn, inf)
                  end if
               end do
            end do
         end subroutine FactorThomas
#endif

         subroutine LineCheck(A)
!           Self-test: y = T x with T the line block-tridiagonal part of A, then x' = P^{-1} y must equal x
            type(csrMat_t), intent(in) :: A
            real(kind=RP), allocatable :: x(:), y(:), z(:)
            integer :: ll, pp, ee, rr, kk, cb(3), nc, q
            allocate( x(A % num_of_Rows), y(A % num_of_Rows), z(A % num_of_Rows) )
            call random_number(x) ; y = 0.0_RP
            do ll = 1, this % nLines
               do pp = this % lnPtr(ll), this % lnPtr(ll+1) - 1
                  ee = this % lnElem(pp) ; nc = 1 ; cb(1) = ee
                  if ( pp > this % lnPtr(ll) )     then ; nc = nc + 1 ; cb(nc) = this % lnElem(pp-1) ; end if
                  if ( pp < this % lnPtr(ll+1)-1 ) then ; nc = nc + 1 ; cb(nc) = this % lnElem(pp+1) ; end if
                  do rr = A % BlockIdx(ee), A % BlockIdx(ee+1) - 1
                     do kk = A % Rows(rr), A % Rows(rr+1) - 1
                        do q = 1, nc
                           if ( (A % Cols(kk) >= A % BlockIdx(cb(q))) .and. (A % Cols(kk) < A % BlockIdx(cb(q)+1)) ) &
                              y(rr) = y(rr) + A % Values(kk) * x(A % Cols(kk))
                        end do
                     end do
                  end do
               end do
            end do
            call this % PC_BlockLine_Ax(y, z)
            write(STD_OUT,'(A,ES10.3)') '   Block-Line self-test |P^{-1} T x - x| / |x| = ', &
                                        sqrt(sum((z-x)**2)) / sqrt(sum(x**2))
            do ll = 1, this % nLines
               if ( this % lnPtr(ll+1) - this % lnPtr(ll) < 2 ) cycle
               ee = this % lnElem(this % lnPtr(ll))
               write(STD_OUT,'(A,I0,A,I0,A,ES10.3)') '      line ', ll, ' length ', this % lnPtr(ll+1) - this % lnPtr(ll), &
                  ' err (first element) ', sqrt(sum( (z(A % BlockIdx(ee):A % BlockIdx(ee+1)-1) - x(A % BlockIdx(ee):A % BlockIdx(ee+1)-1))**2 ))
            end do
         end subroutine LineCheck

         subroutine LUInverse(Ain, Ainv)
!           Ainv = Ain^{-1} through the LU factors (no LAPACK needed)
            real(kind=RP), intent(in)  :: Ain(:,:)
            real(kind=RP), intent(out) :: Ainv(:,:)
            real(kind=RP) :: ALU(size(Ain,1),size(Ain,1)), ec(size(Ain,1))
            integer       :: piv(size(Ain,1)), c
            call ComputeLU(Ain, ALU, piv)
            do c = 1, size(Ain,1)
               ec = 0.0_RP ; ec(c) = 1.0_RP
               call SolveLU(ALU, piv, Ainv(:,c), ec)
            end do
         end subroutine LUInverse

         logical function IsWall(zoneID)
!           No-slip and wall-model boundaries (not free-slip / symmetry)
            integer, intent(in) :: zoneID
            IsWall = .FALSE.
            if ( zoneID < 1 ) return
            select case ( trim(BCs(zoneID) % bc % BCType) )
            case ( 'noslipwall', 'wallmodel' )
               IsWall = .TRUE.
            end select
         end function IsWall

         subroutine GrowNormal(seed, sideIn0, list, nlist)
!           From a wall element, across the face opposite sideIn0, then on through opposite faces; a step is taken
!           while the coupling across that face is >= lineRatio x every lateral coupling (not counting the previous
!           element) and the next element is local (interior face) and free
            integer, intent(in)    :: seed, sideIn0
            integer, intent(inout) :: list(:), nlist
            integer :: cur, prev, sideIn, sideOut, fID, fs, nxt, nb2
            real(kind=RP) :: wn, wl
            cur = seed ; prev = 0 ; sideIn = sideIn0
            do
               sideOut = OPP(sideIn)
               fID = this % p_sem % mesh % elements(cur) % faceIDs(sideOut)
               if ( this % p_sem % mesh % faces(fID) % faceType /= HMESH_INTERIOR ) exit
               fs  = this % p_sem % mesh % elements(cur) % faceSide(sideOut)
               nxt = this % p_sem % mesh % faces(fID) % elementIDs(OTHERS(fs))
               if ( assigned(nxt) /= 0 ) exit
               wn = 0.0_RP ; wl = 0.0_RP
               do nb2 = 1, nNb(cur)
                  if ( nbr(nb2,cur) == nxt ) then
                     wn = w(nb2,cur)
                  else if ( nbr(nb2,cur) /= prev ) then
                     wl = max(wl, w(nb2,cur))
                  end if
               end do
               if ( wn < this % lineRatio * wl ) exit
               nlist = nlist + 1 ; list(nlist) = nxt
               assigned(nxt) = this % nLines
               sideIn = this % p_sem % mesh % faces(fID) % elementSide(OTHERS(fs))
               prev = cur ; cur = nxt
            end do
         end subroutine GrowNormal

         integer function SideTo(el, nb)
!           Side of element el that faces the local neighbour nb (0 if none)
            integer, intent(in) :: el, nb
            integer :: sd, fid2
            SideTo = 0
            do sd = 1, 6
               fid2 = this % p_sem % mesh % elements(el) % faceIDs(sd)
               if ( this % p_sem % mesh % faces(fid2) % faceType /= HMESH_INTERIOR ) cycle
               if ( this % p_sem % mesh % faces(fid2) % elementIDs(OTHERS(this % p_sem % mesh % elements(el) % faceSide(sd))) == nb ) then
                  SideTo = sd ; return
               end if
            end do
         end function SideTo

         subroutine Grow(seed, avoid, list, nlist)
!           Extends a line from seed, away from element "avoid", through dominant unassigned links
            integer, intent(in)    :: seed, avoid
            integer, intent(inout) :: list(:), nlist
            integer :: cur, prev, best, nb2, jj, kk
            real(kind=RP) :: wbest, wother, w1, w2
            cur = seed ; prev = avoid
            do
               best = 0 ; wbest = 0.0_RP ; wother = 0.0_RP
               do nb2 = 1, nNb(cur)
                  jj = nbr(nb2,cur)
                  if ( jj == prev ) cycle
                  if ( w(nb2,cur) > wbest ) then
                     wother = wbest ; wbest = w(nb2,cur) ; best = nb2
                  else if ( w(nb2,cur) > wother ) then
                     wother = w(nb2,cur)
                  end if
               end do
               if ( best == 0 ) exit
               jj = nbr(best,cur)
               if ( assigned(jj) /= 0 ) exit
!              straight lines: leave through the face opposite the one towards the previous element
               if ( prev /= 0 ) then
                  if ( SideTo(cur, jj) /= OPP(max(1, SideTo(cur, prev))) ) exit
               end if
               if ( wbest < this % lineRatio * wother ) exit
!              the link must be one of the two strongest of jj (no branching into jj)
               w1 = 0.0_RP ; w2 = 0.0_RP
               do kk = 1, nNb(jj)
                  if ( w(kk,jj) > w1 ) then
                     w2 = w1 ; w1 = w(kk,jj)
                  else if ( w(kk,jj) > w2 ) then
                     w2 = w(kk,jj)
                  end if
               end do
               if ( wbest < w2 * (1.0_RP - 1.0e-12_RP) ) exit
               nlist = nlist + 1 ; list(nlist) = jj
               assigned(jj) = this % nLines
               prev = cur ; cur = jj
            end do
         end subroutine Grow

         subroutine GetBlock(A, i, j, M)
            type(csrMat_t), intent(in)  :: A
            integer       , intent(in)  :: i, j
            real(kind=RP) , intent(out) :: M(:,:)
            integer :: r, ll, c0, c1
            M = 0.0_RP
            c0 = A % BlockIdx(j) ; c1 = A % BlockIdx(j+1) - 1
            do r = A % BlockIdx(i), A % BlockIdx(i+1) - 1
               do ll = A % Rows(r), A % Rows(r+1) - 1
                  if ( (A % Cols(ll) >= c0) .and. (A % Cols(ll) <= c1) ) then
                     M(r - A % BlockIdx(i) + 1, A % Cols(ll) - c0 + 1) = M(r - A % BlockIdx(i) + 1, A % Cols(ll) - c0 + 1) &
                                                                        + A % Values(ll)   ! the CSR may hold repeated entries
                  end if
               end do
            end do
         end subroutine GetBlock

      end subroutine LineSetup

      subroutine DumpLines(this)
!        lines.dat (lines_<rank>.dat with MPI): one line per element: line, position, global element ID, centroid x y z
         use MPI_Process_Info, only: MPI_Process
         implicit none
         class(MatFreeGMRES_t), intent(in) :: this
         integer :: l, pos, e, fid
         real(kind=RP) :: xc(3)
         character(len=64) :: fname
         if ( this % withMPI ) then
            write(fname,'(A,I0,A)') 'lines_', MPI_Process % rank, '.dat'
         else
            fname = 'lines.dat'
         end if
         open(newunit = fid, file = trim(fname), status = 'replace')
         do l = 1, this % nLines
            do pos = this % lnPtr(l), this % lnPtr(l+1) - 1
               e = this % lnElem(pos)
               associate( x => this % p_sem % mesh % elements(e) % geom % x )
               xc(1) = sum(x(1,:,:,:)) / size(x(1,:,:,:))
               xc(2) = sum(x(2,:,:,:)) / size(x(2,:,:,:))
               xc(3) = sum(x(3,:,:,:)) / size(x(3,:,:,:))
               end associate
               write(fid,'(3(I0,1X),3(ES14.6,1X))') l, pos - this % lnPtr(l) + 1, this % p_sem % mesh % elements(e) % globID, xc
            end do
         end do
         close(fid)
      end subroutine DumpLines

      subroutine PC_BlockLine_Ax(this, v, Pv)
!        Pv = (line block-tridiagonal part of A)^{-1} v
         implicit none
         class(MatFreeGMRES_t), intent(inout) :: this
         real(kind=RP)        , intent(in)    :: v(:)
         real(kind=RP)        , intent(out)   :: Pv(:)
         integer :: l, pos, e, ep, en, r0, r1, p0, p1
#ifdef HAS_LAPACK
         integer :: ro, info
         real(kind=RP), allocatable :: b(:)
         external :: dgbtrs, dgetrs, dgemv
#endif
         select type (A => this % BlockA)
         type is (csrMat_t)
#ifdef HAS_LAPACK
         if ( this % lineThomas ) then
         do l = 1, this % nLines
!           forward: y_k = S_k^{-1} (v_k - L_k y_{k-1})
            do pos = this % lnPtr(l), this % lnPtr(l+1) - 1
               e = this % lnElem(pos) ; r0 = A % BlockIdx(e) ; r1 = A % BlockIdx(e+1) - 1
               Pv(r0:r1) = v(r0:r1)
               if ( pos > this % lnPtr(l) ) then
                  ep = this % lnElem(pos-1) ; p0 = A % BlockIdx(ep) ; p1 = A % BlockIdx(ep+1) - 1
                  call dgemv('N', r1-r0+1, p1-p0+1, -1.0_RP, this % lnL(pos) % M, r1-r0+1, Pv(p0:p1), 1, 1.0_RP, Pv(r0:r1), 1)
               end if
               call dgetrs('N', r1-r0+1, 1, this % lnS(pos) % M, r1-r0+1, this % lnS(pos) % piv, Pv(r0:r1), r1-r0+1, info)
            end do
!           backward: x_k = y_k - G_k x_{k+1}
            do pos = this % lnPtr(l+1) - 2, this % lnPtr(l), -1
               e  = this % lnElem(pos)   ; r0 = A % BlockIdx(e)  ; r1 = A % BlockIdx(e+1) - 1
               en = this % lnElem(pos+1) ; p0 = A % BlockIdx(en) ; p1 = A % BlockIdx(en+1) - 1
               call dgemv('N', r1-r0+1, p1-p0+1, -1.0_RP, this % lnG(pos) % M, r1-r0+1, Pv(p0:p1), 1, 1.0_RP, Pv(r0:r1), 1)
            end do
         end do
         else
         do l = 1, this % nLines
            allocate( b(this % lnAB(l) % n) )
            ro = 0
            do pos = this % lnPtr(l), this % lnPtr(l+1) - 1
               e = this % lnElem(pos) ; r0 = A % BlockIdx(e) ; r1 = A % BlockIdx(e+1) - 1
               b(ro+1:ro+r1-r0+1) = v(r0:r1) ; ro = ro + r1 - r0 + 1
            end do
            if ( this % lnAB(l) % kl < 0 ) then
               call dgetrs('N', this % lnAB(l) % n, 1, this % lnAB(l) % M, this % lnAB(l) % n, this % lnAB(l) % piv, &
                           b, this % lnAB(l) % n, info)
            else
               call dgbtrs('N', this % lnAB(l) % n, this % lnAB(l) % kl, this % lnAB(l) % ku, 1, this % lnAB(l) % M, &
                           size(this % lnAB(l) % M,1), this % lnAB(l) % piv, b, this % lnAB(l) % n, info)
            end if
            ro = 0
            do pos = this % lnPtr(l), this % lnPtr(l+1) - 1
               e = this % lnElem(pos) ; r0 = A % BlockIdx(e) ; r1 = A % BlockIdx(e+1) - 1
               Pv(r0:r1) = b(ro+1:ro+r1-r0+1) ; ro = ro + r1 - r0 + 1
            end do
            deallocate( b )
         end do
         end if
#else
         do l = 1, this % nLines
!           forward elimination: y_k = S_k^{-1} (v_k - L_k y_{k-1})
            do pos = this % lnPtr(l), this % lnPtr(l+1) - 1
               e = this % lnElem(pos) ; r0 = A % BlockIdx(e) ; r1 = A % BlockIdx(e+1) - 1
               if ( pos > this % lnPtr(l) ) then
                  ep = this % lnElem(pos-1) ; p0 = A % BlockIdx(ep) ; p1 = A % BlockIdx(ep+1) - 1
                  Pv(r0:r1) = matmul( this % lnSinv(pos) % M, v(r0:r1) - matmul(this % lnL(pos) % M, Pv(p0:p1)) )
               else
                  Pv(r0:r1) = matmul( this % lnSinv(pos) % M, v(r0:r1) )
               end if
            end do
!           back substitution: x_k = y_k - G_k x_{k+1}
            do pos = this % lnPtr(l+1) - 2, this % lnPtr(l), -1
               e  = this % lnElem(pos)   ; r0 = A % BlockIdx(e)  ; r1 = A % BlockIdx(e+1) - 1
               en = this % lnElem(pos+1) ; p0 = A % BlockIdx(en) ; p1 = A % BlockIdx(en+1) - 1
               Pv(r0:r1) = Pv(r0:r1) - matmul( this % lnG(pos) % M, Pv(p0:p1) )
            end do
         end do
#endif
         end select
      end subroutine PC_BlockLine_Ax

      subroutine SortRealDescending(a, idx)
!        idx such that a(idx) is descending (merge sort, stable)
         implicit none
         real(kind=RP), intent(in)  :: a(:)
         integer      , intent(out) :: idx(:)
         integer, allocatable :: tmp(:)
         integer :: i
         do i = 1, size(a) ; idx(i) = i ; end do
         allocate( tmp(size(a)) )
         call msort(1, size(a))
      contains
         recursive subroutine msort(lo, hi)
            integer, intent(in) :: lo, hi
            integer :: mid, i, j, k
            if ( hi <= lo ) return
            mid = (lo + hi) / 2
            call msort(lo, mid) ; call msort(mid+1, hi)
            i = lo ; j = mid + 1 ; k = lo
            do while ( (i <= mid) .and. (j <= hi) )
               if ( a(idx(i)) >= a(idx(j)) ) then
                  tmp(k) = idx(i) ; i = i + 1
               else
                  tmp(k) = idx(j) ; j = j + 1
               end if
               k = k + 1
            end do
            do while ( i <= mid ) ; tmp(k) = idx(i) ; i = i + 1 ; k = k + 1 ; end do
            do while ( j <= hi  ) ; tmp(k) = idx(j) ; j = j + 1 ; k = k + 1 ; end do
            idx(lo:hi) = tmp(lo:hi)
         end subroutine msort
      end subroutine SortRealDescending
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     ---------------------------------------------------
!     Returns the (matrix-free) matrix vector product 
!     ---------------------------------------------------
      subroutine SetEquationWeights(this, nEqn)
!        W_eq = max_e ||b_e|| / ||b_eq|| (floored): every equation weighs the same in the GMRES norm
         implicit none
         class(MatFreeGMRES_t), intent(inout) :: this
         integer,               intent(in)    :: nEqn
         real(kind=RP) :: nrm(nEqn), w(nEqn)
         integer       :: i
         if ( this % withMPI ) error stop 'MatFreeGMRES: "linsolver equation scaling" is not implemented with MPI'
         if (this % Preconditioner /= PC_BlockJacobi) error stop 'MatFreeGMRES: "linsolver equation scaling" needs Block-Jacobi'
         if (.not. allocated(this % Wv)) allocate(this % Wv(this % DimPrb))
         nrm = 0.0_RP
         do i = 1, this % DimPrb
            nrm(mod(i-1,nEqn)+1) = nrm(mod(i-1,nEqn)+1) + this % RHS(i)**2
         end do
         nrm = sqrt(nrm)
         w = maxval(nrm) / max(nrm, 1.0e-6_RP * maxval(nrm), tiny(1.0_RP))
         do i = 1, this % DimPrb
            this % Wv(i) = w(mod(i-1,nEqn)+1)
         end do
      end subroutine SetEquationWeights
!
      subroutine AddPreconditionedShift(shift, x, Ax)
!        Ax = Ax + shift * w * (x + c a (b.x)) node by node (w = 1 without local time stepping)
         implicit none
         real(kind=RP), intent(in)    :: shift, x(:)
         real(kind=RP), intent(inout) :: Ax(:)
         integer       :: n, i0
         real(kind=RP) :: w, bx
         do n = 1, size(LMP_c)
            i0 = (n-1) * NCONS
            w  = 1.0_RP ; if (allocated(LTS_invw)) w = LTS_invw(i0+1)
            bx = dot_product(LMP_b(i0+1:i0+NCONS), x(i0+1:i0+NCONS))
            Ax(i0+1:i0+NCONS) = Ax(i0+1:i0+NCONS) + shift * w * (x(i0+1:i0+NCONS) + LMP_c(n) * bx * LMP_a(i0+1:i0+NCONS))
         end do
      end subroutine AddPreconditionedShift
!
      subroutine ShiftBlockA(this, shift)
!        Adds the implicit shift to the diagonal blocks, element-wise with local time stepping
!        and node-wise (NCONS x NCONS) with low-Mach preconditioning
         implicit none
         class(MatFreeGMRES_t), intent(inout) :: this
         real(kind=RP),         intent(in)    :: shift
         integer       :: iBL, nn, n, i0, g0, r, c
         real(kind=RP) :: w
         if (allocated(LMP_c)) then
            select type (BlkA => this % BlockA)
            type is (DenseBlockDiagMatrix_t)
               g0 = 0
               do iBL = 1, BlkA % num_of_Blocks
                  w = 1.0_RP ; if (allocated(LTS_invwElem)) w = LTS_invwElem(iBL)
                  nn = size(BlkA % Blocks(iBL) % Matrix,1) / NCONS
                  do n = 1, nn
                     i0 = (n-1) * NCONS
                     do c = 1, NCONS ; do r = 1, NCONS
                        BlkA % Blocks(iBL) % Matrix(i0+r,i0+c) = BlkA % Blocks(iBL) % Matrix(i0+r,i0+c) + shift * w * &
                           ( merge(1.0_RP, 0.0_RP, r == c) + LMP_c(g0/NCONS+n) * LMP_a(g0+i0+r) * LMP_b(g0+i0+c) )
                     end do ; end do
                  end do
                  g0 = g0 + nn * NCONS
               end do
            class default
               error stop 'MatFreeGMRES: "pseudo-time preconditioning" needs the Block-Jacobi preconditioner'
            end select
         else if (allocated(LTS_invwElem)) then
            select type (BlkA => this % BlockA)
            type is (DenseBlockDiagMatrix_t)
               call BlkA % shiftBlocks(shift, LTS_invwElem)
            class default
               error stop 'MatFreeGMRES: "implicit lts" needs the Block-Jacobi preconditioner'
            end select
         else
            call this % BlockA % shift( shift )
         end if
      end subroutine ShiftBlockA
!
      subroutine GMRES_MatrixAction(this,x, Ax, ComputeTimeDerivative)
         implicit none
         !-arguments-----------------------------------------------
         class(MatFreeGMRES_t), intent(inout) :: this
         real(kind=RP), intent(in)            :: x (this % DimPrb)
         real(kind=RP), intent(out)           :: Ax(this % DimPrb)
         procedure(ComputeTimeDerivative_f)   :: ComputeTimeDerivative
         !-local-variables-----------------------------------------
         real(kind=RP) :: eps, shift, xnorm
         !---------------------------------------------------------
         
         if (this % UserDef_Ax) then
            Ax = this % User_MatrixAction(x)
         else
            xnorm = L2Norm(x)
            if (xnorm == 0.0_RP) then
               Ax = 0.0_RP
               return
            end if
            
            eps   = this % eps_fd / xnorm
            shift = MatrixShift(this % dtsolve)
            
            if (allocated(LMP_c)) then      ! low-Mach preconditioned pseudo time: shift * w_e * M_n x
               Ax = ( this % p_F(this % Ur + x * eps, ComputeTimeDerivative) - this % F_Ur)/ eps
               call AddPreconditionedShift(shift, x, Ax)
            else if (allocated(LTS_invw)) then   ! local time stepping: element shift -1/(dt w_e)
               Ax = ( this % p_F(this % Ur + x * eps, ComputeTimeDerivative) - this % F_Ur)/ eps  + shift * LTS_invw * x
            else
               Ax = ( this % p_F(this % Ur + x * eps, ComputeTimeDerivative) - this % F_Ur)/ eps  + shift * x     !First order 
            end if
         end if
         
      end subroutine GMRES_MatrixAction
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     ---------------------------------------------------
!     Function to return the time derivative using a specific solution vector
!     ---------------------------------------------------
      FUNCTION p_F(this,u, computeTimeDerivative) RESULT(F)
         IMPLICIT NONE
         !-arguments-----------------------------------------------
         class(MatFreeGMRES_t), INTENT(INOUT) :: this
         REAL(KIND=RP)        , INTENT(IN)    :: u(this % DimPrb)
         procedure(ComputeTimeDerivative_f)           :: ComputeTimeDerivative
         REAL(KIND=RP)                        :: F(this % DimPrb)
         !-local-variables-----------------------------------------
         REAL(KIND=RP)                        :: u_p(this % DimPrb)
         !---------------------------------------------------------
         
         ! Save original Q
         u_p = this % p_sem % mesh % storage % Q
         
         ! Obtain derivative with new Q
         this % p_sem % mesh % storage % Q = u
         call this % p_sem % mesh % storage % global2LocalQ
         call ComputeTimeDerivative(this % p_sem % mesh, this % p_sem % particles, this % timesolve, CTD_IGNORE_MODE)
         call this % p_sem % mesh % storage % local2GlobalQdot(this % p_sem % NDOF)
         
         F = this % p_sem % mesh % storage % Qdot

         ! Restore original Q
         this % p_sem % mesh % storage % Q = u_p   ! TODO: this step can be avoided if Ur is not read in the "child" GMRES (the preconditioner)
         call this % p_sem % mesh % storage % global2LocalQ
      END FUNCTION p_F
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     ------------------------------------------------
!     GMRES_SetMatrixAction:
!     Routine to set a user-defined Matrix-Action (Ax)
!     ------------------------------------------------
      subroutine GMRES_SetMatrixAction(this,MatrixAx)
         implicit none
         !-arguments-----------------------------------------------
         class(MatFreeGMRES_t), intent(inout) :: this
         procedure(MatrixAction_t)            :: MatrixAx
         !---------------------------------------------------------
         
         this % UserDef_Ax        = .TRUE.
         this % User_MatrixAction => MatrixAx
         
         if (this % Preconditioner == PC_GMRES) call this % PCsolver % SetMatrixAction(MatrixAx)
         
      end subroutine GMRES_SetMatrixAction

!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     ----------------------------------------------------------------------------------------------
!     PETSc preconditioner (sequential): the shifted CSR Jacobian BlockA is copied (0-based, sorted
!     columns) into a PETSc SeqAIJ matrix, and P⁻¹v is one KSPSolve configured with the PETSc options
!     of the control-file key "petsc options" (default "-ksp_type preonly -pc_type ilu"), e.g.
!        petsc options = "-pc_type ilu -pc_factor_levels 1"
!        petsc options = "-pc_type asm -pc_asm_overlap 1 -sub_pc_type ilu"
!        petsc options = "-pc_type gamg"   or   "-ksp_type gmres -ksp_max_it 10 -pc_type ilu"
!     ----------------------------------------------------------------------------------------------
      subroutine PETScPC_Init(pc, controlVariables, key, defaultOpts, prefix)
!
!        Reads the PETSc options of the control-file key (default defaultOpts), adds the options
!        prefix to every option name (so that several PETSc preconditioners can coexist) and inserts
!        them in the PETSc options database.
!
         implicit none
         type(PetscPC_t)        , intent(inout) :: pc
         type(FTValueDictionary), intent(in)    :: controlVariables
         character(len=*)       , intent(in)    :: key, defaultOpts, prefix
#ifdef HAS_PETSC
         character(len=LINE_LENGTH) :: opts
         character(len=2*LINE_LENGTH) :: popts
         PetscErrorCode             :: ierr
         PetscBool                  :: isInit
         integer                    :: i, j
         character(len=LINE_LENGTH) :: tok

         call PetscInitialized(isInit, ierr)
         if ( .not. isInit ) then
            call PetscInitialize(PETSC_NULL_CHARACTER, ierr)
            if ( ierr /= 0 ) error stop 'PETScPC: PetscInitialize failed'
         end if
         opts = defaultOpts
         if ( controlVariables % containsKey(key) ) opts = controlVariables % stringValueForKey(key, LINE_LENGTH)
         pc % prefix = prefix
!
!        "-name value" -> "-<prefix>name value" (an option starts with '-' followed by a letter)
!
         popts = "-" // trim(prefix) // "ksp_type preonly"
         i = 1
         do while ( i <= len_trim(opts) )
            if ( opts(i:i) == ' ' ) then
               i = i + 1 ; cycle
            end if
            j = index(opts(i:), ' ') ; if ( j == 0 ) j = len_trim(opts(i:)) + 1
            tok = opts(i:i+j-2)
            if ( len_trim(tok) >= 2 .and. tok(1:1) == '-' .and. &
                 verify(tok(2:2), 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ') == 0 ) then
               popts = trim(popts) // " -" // trim(prefix) // trim(tok(2:))
            else
               popts = trim(popts) // " " // trim(tok)
            end if
            i = i + j
         end do
         write(STD_OUT,'(A,A)') '   PETSc preconditioner options: ', trim(popts)
         call PetscOptionsInsertString(PETSC_NULL_OPTIONS, trim(popts), ierr)
         if ( ierr /= 0 ) error stop 'PETScPC: wrong petsc options'
         pc % ready = .FALSE.
#else
         error stop 'PETScPC: build with WITH_PETSC=YES'
#endif
      end subroutine PETScPC_Init

      subroutine PETScPC_Update(pc, Ain, newPattern)
!
!        Copies the CSR matrix into the PETSc SeqAIJ matrix (0-based, sorted columns; the CSR values
!        are used in place when the rows are already sorted) and sets up the KSP/PC
!
         implicit none
         type(PetscPC_t), intent(inout) :: pc
         class(Matrix_t), intent(in)    :: Ain
         logical        , intent(in)    :: newPattern
#ifdef HAS_PETSC
         PetscErrorCode :: ierr
         PetscInt       :: n
         integer        :: i, k, k0, k1, nnz
         logical        :: sorted
         integer, allocatable :: idx(:)

         select type (A => Ain)
         type is (csrMat_t)
            n   = A % num_of_Rows
            nnz = A % Rows(n+1) - 1
            if ( newPattern .or. (.not. pc % ready) ) then
               if ( pc % ready ) call PETScPC_Destroy(pc)
               allocate( pc % rows(n+1), pc % cols(nnz) )
               pc % rows = A % Rows(1:n+1) - 1
               sorted = .TRUE.
               do i = 1, n
                  do k = A % Rows(i), A % Rows(i+1) - 2
                     if ( A % Cols(k+1) <= A % Cols(k) ) then
                        sorted = .FALSE. ; exit
                     end if
                  end do
                  if ( .not. sorted ) exit
               end do
               if ( sorted ) then
                  pc % cols = A % Cols(1:nnz) - 1
                  call MatCreateSeqAIJWithArrays(PETSC_COMM_SELF, n, n, pc % rows, pc % cols, A % Values, pc % A, ierr)
               else
                  allocate( pc % perm(nnz), pc % vals(nnz) )
                  do i = 1, n
                     k0 = A % Rows(i) ; k1 = A % Rows(i+1) - 1
                     if ( k1 < k0 ) cycle
                     allocate( idx(k1-k0+1) )
                     call SortIndex(A % Cols(k0:k1), idx)
                     do k = k0, k1
                        pc % perm(k) = k0 - 1 + idx(k-k0+1)
                        pc % cols(k) = A % Cols(pc % perm(k)) - 1
                     end do
                     deallocate( idx )
                  end do
                  pc % vals = A % Values(pc % perm)
                  call MatCreateSeqAIJWithArrays(PETSC_COMM_SELF, n, n, pc % rows, pc % cols, pc % vals, pc % A, ierr)
               end if
               if ( ierr /= 0 ) error stop 'PETScPC: MatCreateSeqAIJWithArrays failed'
               call MatCreateVecs(pc % A, pc % x, pc % b, ierr)
               call KSPCreate(PETSC_COMM_SELF, pc % ksp, ierr)
               if ( len_trim(pc % prefix) > 0 ) call KSPSetOptionsPrefix(pc % ksp, trim(pc % prefix), ierr)
               call KSPSetOperators(pc % ksp, pc % A, pc % A, ierr)
               call KSPSetFromOptions(pc % ksp, ierr)
               call KSPSetUp(pc % ksp, ierr)
               if ( ierr /= 0 ) error stop 'PETScPC: KSPSetUp failed'
               pc % ready = .TRUE.
            else
!              Same pattern, new values (e.g. a new shift): refactorize
               if ( allocated(pc % perm) ) pc % vals = A % Values(pc % perm)
               call MatAssemblyBegin(pc % A, MAT_FINAL_ASSEMBLY, ierr)
               call MatAssemblyEnd  (pc % A, MAT_FINAL_ASSEMBLY, ierr)
               call KSPSetOperators(pc % ksp, pc % A, pc % A, ierr)
               call KSPSetUp(pc % ksp, ierr)
               if ( ierr /= 0 ) error stop 'PETScPC: KSPSetUp failed'
            end if
         type is (PETSCMatrix_t)
!           MPI path: use the assembled MPIAIJ matrix directly
            if ( .not. pc % ready ) then
               pc % external = .TRUE.
               pc % A = A % A
               call MatCreateVecs(pc % A, pc % x, pc % b, ierr)
               call KSPCreate(PETSC_COMM_WORLD, pc % ksp, ierr)
               if ( len_trim(pc % prefix) > 0 ) call KSPSetOptionsPrefix(pc % ksp, trim(pc % prefix), ierr)
               call KSPSetOperators(pc % ksp, pc % A, pc % A, ierr)
               call KSPSetFromOptions(pc % ksp, ierr)
               call KSPSetUp(pc % ksp, ierr)
               if ( ierr /= 0 ) error stop 'PETScPC: KSPSetUp failed (MPI)'
               pc % ready = .TRUE.
            else
               call KSPSetOperators(pc % ksp, pc % A, pc % A, ierr)
               call KSPSetUp(pc % ksp, ierr)
               if ( ierr /= 0 ) error stop 'PETScPC: KSPSetUp failed (MPI)'
            end if
         class default
            error stop 'PETScPC: needs a CSR or PETSc matrix'
         end select
#endif
      end subroutine PETScPC_Update

      subroutine PETScPC_Apply(pc, v, Pv)
         implicit none
         type(PetscPC_t), intent(inout) :: pc
         real(kind=RP)  , intent(in)    :: v (:)
         real(kind=RP)  , intent(out)   :: Pv(:)
#ifdef HAS_PETSC
         PetscErrorCode       :: ierr
         PetscScalar, pointer :: p(:)

         call VecGetArrayF90(pc % b, p, ierr) ; p = v ; call VecRestoreArrayF90(pc % b, p, ierr)
         call KSPSolve(pc % ksp, pc % b, pc % x, ierr)
         if ( ierr /= 0 ) error stop 'PETScPC: KSPSolve failed'
         call VecGetArrayReadF90(pc % x, p, ierr) ; Pv = p ; call VecRestoreArrayReadF90(pc % x, p, ierr)
#else
         Pv = v
#endif
      end subroutine PETScPC_Apply

      subroutine PETScPC_Destroy(pc)
         implicit none
         type(PetscPC_t), intent(inout) :: pc
#ifdef HAS_PETSC
         PetscErrorCode :: ierr
         if ( pc % ready ) then
            call KSPDestroy(pc % ksp, ierr)
            call VecDestroy(pc % b, ierr)
            call VecDestroy(pc % x, ierr)
            if ( .not. pc % external ) call MatDestroy(pc % A, ierr)
         end if
#endif
         if ( allocated(pc % rows) ) deallocate( pc % rows )
         if ( allocated(pc % cols) ) deallocate( pc % cols )
         if ( allocated(pc % perm) ) deallocate( pc % perm )
         if ( allocated(pc % vals) ) deallocate( pc % vals )
         pc % ready = .FALSE.
      end subroutine PETScPC_Destroy
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     -----------------------------------------------------------------------------------------------
!     Two-level p-multigrid preconditioner
!        coarse level: child DGSem of order "pmg coarse order" (default 1) in the directions where the
!        fine order is larger, the analytical Jacobian with neighbour blocks (BR1 needs
!        "br1 off-diagonal blocks = .true."), solved with PETSc ("pmg coarse petsc options", default
!        "-pc_type ilu -pc_factor_levels 1")
!        V-cycle: z = S v (pre), r = v - A z, z += P Ac⁻¹ R r, then post-smoothing z += S (v - A z),
!        with S the fine Block-Jacobi and A the matrix-free fine Jacobian
!     -----------------------------------------------------------------------------------------------
      subroutine PMG_ConstructCoarse(this, controlVariables, nEqn)
         use InterpolationMatrices, only: Tset
         use NodalStorageClass    , only: NodalStorage
         implicit none
         class(MatFreeGMRES_t)  , intent(inout) :: this
         type(FTValueDictionary), intent(in)    :: controlVariables
         integer                , intent(in)    :: nEqn
         !------------------------------------------
         integer :: Nc, k, nelem, d, zID, Nf(3), Ncel(3), nmaxG
         integer, allocatable :: Ncx(:), Ncy(:), Ncz(:)
         logical :: success
         !------------------------------------------
         associate( mesh => this % p_sem % mesh )
         Nc = 1
         if ( controlVariables % containsKey("pmg coarse order") ) Nc = controlVariables % integerValueForKey("pmg coarse order")
         nelem = mesh % no_of_elements
         nmaxG = maxval(mesh % elements(:) % globID)
         allocate( Ncx(nmaxG), Ncy(nmaxG), Ncz(nmaxG) )
         Ncx = Nc ; Ncy = Nc ; Ncz = Nc
         allocate( this % pmgFoff(nelem+1), this % pmgCoff(nelem+1) )
         this % pmgFoff(1) = 0 ; this % pmgCoff(1) = 0
         do k = 1, nelem
            Nf = mesh % elements(k) % Nxyz
            Ncel = min(Nf, Nc)
            Ncx(mesh % elements(k) % globID) = Ncel(1)
            Ncy(mesh % elements(k) % globID) = Ncel(2)
            Ncz(mesh % elements(k) % globID) = Ncel(3)
            do d = 1, 3
               call NodalStorage(Ncel(d)) % construct(this % p_sem % nodes, Ncel(d))
               if ( .not. Tset(Nf(d), Ncel(d)) % Constructed ) call Tset(Nf(d), Ncel(d)) % construct(Nf(d), Ncel(d))
               if ( .not. Tset(Ncel(d), Nf(d)) % Constructed ) call Tset(Ncel(d), Nf(d)) % construct(Ncel(d), Nf(d))
            end do
            this % pmgFoff(k+1) = this % pmgFoff(k) + NCONS*product(Nf+1)
            this % pmgCoff(k+1) = this % pmgCoff(k) + NCONS*product(Ncel+1)
         end do
         this % pmgDimC = this % pmgCoff(nelem+1)

         allocate( this % pmgSem )
         call this % pmgSem % construct(controlVariables = controlVariables, Nx_ = Ncx, Ny_ = Ncy, Nz_ = Ncz, &
                                        success = success, ChildSem = .TRUE.)
         if ( .not. success ) error stop 'p-multigrid: problem creating the coarse sem'
!        Coarse level with its own viscous scheme ("coarse viscous discretization", e.g. IP)
         if ( controlVariables % containsKey("coarse viscous discretization") ) this % pmgSem % mesh % viscousScheme = 1
         do zID = 1, size(mesh % zones)
            this % pmgSem % mesh % zones(zID) % useWallFunction = mesh % zones(zID) % useWallFunction
         end do
         end associate

         call this % pmgJac % construct(this % pmgSem % mesh, nEqn, controlVariables)
         call this % pmgA % construct(num_of_Rows = this % pmgDimC)
         call this % pmgJac % Configure(this % pmgSem % mesh, nEqn, this % pmgA)
         call PETScPC_Init(this % pmgPC, controlVariables, "pmg coarse petsc options", &
                           "-pc_type ilu -pc_factor_levels 1", "pmgc_")
         write(STD_OUT,'(A,I0,A,I0)') '   p-multigrid: coarse order ', Nc, ', coarse dofs ', this % pmgDimC

      end subroutine PMG_ConstructCoarse

      subroutine PMG_ComputeCoarseJacobian(this, nEqn, time, ComputeTimeDerivative)
         use InterpolationMatrices, only: Interp3DArrays
         implicit none
         class(MatFreeGMRES_t), intent(inout) :: this
         integer              , intent(in)    :: nEqn
         real(kind=RP)        , intent(in)    :: time
         procedure(ComputeTimeDerivative_f)   :: ComputeTimeDerivative
         integer :: k
!
!        Coarse state = projection of the fine state
!
         do k = 1, this % p_sem % mesh % no_of_elements
            associate( ef => this % p_sem % mesh % elements(k), ec => this % pmgSem % mesh % elements(k) )
            call Interp3DArrays(NCONS, ef % Nxyz, ef % storage % Q, ec % Nxyz, ec % storage % Q)
            end associate
         end do
         call this % pmgJac % Compute(this % pmgSem, nEqn, time, this % pmgA, ComputeTimeDerivative, BlockDiagonalized = .FALSE.)

      end subroutine PMG_ComputeCoarseJacobian

      subroutine MLPMG_CoarseSolve(b, x)
         implicit none
         real(kind=RP), intent(in)  :: b(:)
         real(kind=RP), intent(out) :: x(:)
         call PETScPC_Apply(mlCoarsePC % pc, b, x)
      end subroutine MLPMG_CoarseSolve

      subroutine PMG_Apply(this, v, z, ComputeTimeDerivative)
         use InterpolationMatrices, only: Interp3DArrays
         implicit none
         class(MatFreeGMRES_t), intent(inout) :: this
         real(kind=RP)        , intent(in)    :: v(this % DimPrb)
         real(kind=RP)        , intent(out)   :: z(this % DimPrb)
         procedure(ComputeTimeDerivative_f)   :: ComputeTimeDerivative
         !------------------------------------------
         real(kind=RP) :: r(this % DimPrb), e(this % DimPrb), Az(this % DimPrb)
         real(kind=RP) :: rc(this % pmgDimC), ec(this % pmgDimC)
         integer       :: k, it
         !------------------------------------------
!
!        Pre-smoothing (z0 = 0)
!
         z = 0.0_RP
         do it = 1, this % pmgPre
            if ( it == 1 ) then
               r = v
            else
               call this % MatrixAction(z, Az, ComputeTimeDerivative)
               r = v - Az
            end if
            call PMG_Smooth(r, e)
            z = z + this % pmgOmega * e
         end do
!
!        Coarse correction
!
         if ( this % pmgPre > 0 ) then
            call this % MatrixAction(z, Az, ComputeTimeDerivative)
            r = v - Az
         else
            r = v
         end if
         do k = 1, this % p_sem % mesh % no_of_elements
            associate( ef => this % p_sem % mesh % elements(k), ecl => this % pmgSem % mesh % elements(k) )
            call PMG_Interp(ef % Nxyz, r(this % pmgFoff(k)+1:this % pmgFoff(k+1)), &
                                       ecl % Nxyz, rc(this % pmgCoff(k)+1:this % pmgCoff(k+1)))
            end associate
         end do
         call PETScPC_Apply(this % pmgPC, rc, ec)
         do k = 1, this % p_sem % mesh % no_of_elements
            associate( ef => this % p_sem % mesh % elements(k), ecl => this % pmgSem % mesh % elements(k) )
            call PMG_Interp(ecl % Nxyz, ec(this % pmgCoff(k)+1:this % pmgCoff(k+1)), &
                                       ef % Nxyz, e(this % pmgFoff(k)+1:this % pmgFoff(k+1)))
            end associate
         end do
         z = z + e
!
!        Post-smoothing
!
         do it = 1, this % pmgPost
            call this % MatrixAction(z, Az, ComputeTimeDerivative)
            r = v - Az
            call PMG_Smooth(r, e)
            z = z + this % pmgOmega * e
         end do

      contains

         subroutine PMG_Smooth(rr, ee)
            real(kind=RP), intent(in)  :: rr(:)
            real(kind=RP), intent(out) :: ee(:)
            if ( this % pmgLine ) then
               call this % PC_BlockLine_Ax(rr, ee)
            else
               call this % PC_BlockJacobi_Ax(rr, ee)
            end if
         end subroutine PMG_Smooth

      end subroutine PMG_Apply

      subroutine PMG_Interp(Nin, a, Nout, b)
         use InterpolationMatrices, only: Interp3DArrays
         implicit none
         integer      , intent(in)  :: Nin(3), Nout(3)
         real(kind=RP), intent(in)  :: a(NCONS, 0:Nin(1), 0:Nin(2), 0:Nin(3))
         real(kind=RP), intent(out) :: b(NCONS, 0:Nout(1), 0:Nout(2), 0:Nout(3))
         call Interp3DArrays(NCONS, Nin, a, Nout, b)
      end subroutine PMG_Interp
!
!     Insertion sort of a short integer array: idx such that a(idx) is ascending
!
      subroutine SortIndex(a, idx)
         implicit none
         integer, intent(in)  :: a(:)
         integer, intent(out) :: idx(:)
         integer :: i, j, t
         do i = 1, size(a) ; idx(i) = i ; end do
         do i = 2, size(a)
            t = idx(i) ; j = i - 1
            do while ( j >= 1 )
               if ( a(idx(j)) <= a(t) ) exit
               idx(j+1) = idx(j) ; j = j - 1
            end do
            idx(j+1) = t
         end do
      end subroutine SortIndex
end module MatrixFreeGMRESClass