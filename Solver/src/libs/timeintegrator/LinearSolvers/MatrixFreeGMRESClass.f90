!//////////////////////////////////////////////////////
!
!      Class for solving linear systems using a matrix free GMRES
!
!      In OpenACC builds, the vectors (RHS, x, x0, Ur, F_Ur, W and the Krylov vectors V and Z) live
!      on the device, and the solver only uses device kernels (DeviceVectors) and
!      ComputeTimeDerivative. H, the Givens rotations, g and y (size m) are kept on the host. The
!      Block-Jacobi preconditioner and user-defined matrix actions still run on the host: their
!      input and output are copied between host and device in each call.
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
module MatrixFreeGMRESClass
   use GenericLinSolverClass  , only: GenericLinSolver_t, MatrixShift_FCN, MatrixShift
   use SMConstants            , only: RP, STD_OUT, LINE_LENGTH
   use DGSEMClass             , only: DGSem, ComputeTimeDerivative_f
   use FTValueDictionaryClass , only: FTValueDictionary
   use MatrixClass            , only: Matrix_t, DenseBlockDiagMatrix_t, SparseBlockDiagMatrix_t
   use PhysicsStorage        , only: NCONS, NGRAD, CTD_IGNORE_MODE
   use MPI_Utilities          , only: MPI_SumAll
   use DeviceVectors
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
      real(kind=RP)                        :: eps_fd            ! Finite-difference step factor for the matrix action
      logical                              :: ExternalLinearization = .FALSE.  ! Ur and F_Ur are set by the outer solver (GMRES preconditioner)
      
      real(kind=RP)                        :: timesolve        ! Time at the solution
      real(kind=RP)                        :: dtsolve          ! dt for the solution
      
!     Variables for matrix-free matrix action
!     ---------------------------------------
      real(kind=RP), allocatable           :: F_Ur(:)          ! Qdot at the beginning of solving procedure
      real(kind=RP), allocatable           :: Ur(:)            ! Q at the beginning of solving procedure
      real(kind=RP), allocatable, private  :: u_fd(:)          ! Perturbed state Ur + eps*x
      real(kind=RP), allocatable, private  :: F_fd(:)          ! F(Ur + eps*x)
      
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
         procedure :: EvalF                                 ! Get the time derivative for a specific global Q
         procedure :: MatrixAction  => GMRES_MatrixAction   ! Matrix action
         
         ! Preconditioner action procedures
         procedure :: PC_GMRES_Ax         ! P⁻¹x for GMRES recursive preconditioning
         procedure :: PC_BlockJacobi_Ax   ! P⁻¹x for Block-Jacobi preconditioning
   end type MatFreeGMRES_t

!
!  Module variables
!  ----------------
   integer, parameter :: MAX_OUTER_ITER = 5000 ! this is a "security" limit, should never be reached....
   ! Preconditioners
   integer, parameter :: PC_NONE        = 0
   integer, parameter :: PC_GMRES       = 1
   integer, parameter :: PC_BlockJacobi = 2
   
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
         !------------------------------------------------
         
         call this % GenericLinSolver_t % construct(DimPrb, globalDimPrb, nEqn,controlVariables,sem,MatrixShiftFunc)
         
         if ( present(sem) ) this % p_sem => sem
         
         MatrixShift => MatrixShiftFunc
         
         this % DimPrb = DimPrb
         
!        ***********************************         
!        Set variables from controlVariables
!        ***********************************
         if ( present(controlVariables) ) then
            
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
         
         if ( present(sem) .and. this % Preconditioner == PC_BlockJacobi ) then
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
         allocate(this%W (DimPrb))
         allocate(this % u_fd(DimPrb))
         allocate(this % F_fd(DimPrb))
         call DevCreate(this % u_fd)
         call DevCreate(this % F_fd)
         call DevCreate(this % RHS )
         call DevCreate(this % x0  )
         call DevCreate(this % x   )
         call DevCreate(this % F_Ur)
         call DevCreate(this % Ur  )
         call DevCreate(this % W   )
         call DevFill(DimPrb, 0.0_RP, this % x0)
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
         
         if (allocated(this%V )) then
            call DevDelete(this%V)
            deallocate(this%V )
         end if
         if (allocated(this%Z )) then
            call DevDelete(this%Z)
            deallocate(this%Z )
         end if
         if (allocated(this%H )) deallocate(this%H )
         if (allocated(this%Y )) deallocate(this%Y )
         if (allocated(this%cc)) deallocate(this%cc)
         if (allocated(this%ss)) deallocate(this%ss)
         if (allocated(this%g )) deallocate(this%g )
         
         allocate(this%V (this%DimPrb,this%m+1))
         call DevCreate(this%V)
         if (this % Preconditioner /= PC_NONE) then
            allocate(this%Z(this%DimPrb,this%m))
            call DevCreate(this%Z)
         end if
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
      
      call DevCopy(this % DimPrb, RHS, this % RHS)   ! RHS must be on the device (OpenACC builds)
      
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
         
         call DevUpdateHost(this % x)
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
            xnorm = DevInfNorm(this % DimPrb, this % x)
         CASE ('l2')
            xnorm = DevL2Norm(this % DimPrb, this % x)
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
         
         call DevDelete(this % RHS )
         call DevDelete(this % x   )
         call DevDelete(this % x0  )
         call DevDelete(this % F_Ur)
         call DevDelete(this % Ur  )
         call DevDelete(this % W   )
         call DevDelete(this % u_fd)
         call DevDelete(this % F_fd)
         call DevDelete(this % V   )
         if (allocated(this%Z)) call DevDelete(this % Z)
         
         deallocate(this % RHS )
         deallocate(this % x   )
         deallocate(this % x0  )
         deallocate(this % F_Ur)
         deallocate(this % Ur  )
         
         deallocate(this%V)
         deallocate(this%H)
         deallocate(this%W)
         deallocate(this % u_fd, this % F_fd)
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
         end select
         
         this % UserDef_Ax        = .FALSE.
         this % User_MatrixAction => null()

         call this % DestroyJacobian
         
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
         
         if (this % Preconditioner == PC_BlockJacobi) then
            shift = MatrixShift(dt)
            call this % BlockA % shift( shift )
            call this % BlockA % FactorizeBlocks_LU(this % BlockPreco)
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
         
         if (this % Preconditioner == PC_BlockJacobi) then
            shift = MatrixShift(dt)
            call this % BlockA % shift( shift )
            call this % BlockA % FactorizeBlocks_LU(this % BlockPreco)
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
         
         this%x0 = x0                      ! Host input
         call DevUpdateDevice(this % x0)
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
         integer                                :: i, j, k, m, n
         real(kind = RP)                        :: tmp1, tmp2, hnext
         
         n = this % DimPrb
         this % CONVERGED = .FALSE.
         this % ERROR_CODE = 0
         
!        Initial residual
!        ----------------
         call this % MatrixAction(this%x0,this%V(:,1), ComputeTimeDerivative)
         
         call DevSubFrom(n, this%RHS, this%V(:,1))     ! V(:,1) = RHS - A x0
         this%g      = 0.0_RP
         this%g(1)   = DevL2Norm(n, this%V(:,1))
         this%res    = this%g(1)
         
         if (this%g(1) <= this%target_res) then
            call DevCopy(n, this%x0, this%x)
            this%CONVERGED = .TRUE.
            return
         end if
         
         call DevDivide(n, this%g(1), this%V(:,1))
         
         this%H = 0.0_RP
         m = 0
         do j = 1, this%m ! Krylov loop
            select case (this % Preconditioner)
               case (PC_GMRES)
                  call this % PC_GMRES_Ax(this%V(:,j),this%Z(:,j), ComputeTimeDerivative)
                  call this % MatrixAction(this%Z(:,j),this%W, ComputeTimeDerivative)
               case (PC_BlockJacobi)
                  call this % PC_BlockJacobi_Ax(this%V(:,j),this%Z(:,j))
                  call this % MatrixAction(this%Z(:,j),this%W, ComputeTimeDerivative)
               case default ! PC_NONE
                  call this % MatrixAction(this%V(:,j),this%W, ComputeTimeDerivative)
            end select
            
!           Modified Gram-Schmidt
!           ---------------------
            do i = 1,j
               this%H(i,j) = DevDot(n, this%W, this%V(:,i))
               call MPI_SumAll(this%H(i,j))
               
               call DevSubScaled(n, this%H(i,j), this%V(:,i), this%W)   ! W = W - H(i,j) V(:,i)
            end do
            
            hnext = DevL2Norm(n, this%W)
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
            
            call DevDivideCopy(n, hnext, this%W, this%V(:,j+1))
            
            if (this%niter >= this%maxiter) exit
         end do ! End of Krylov loop
         
!        Solve the upper-triangular system H(1:m,1:m) y = g(1:m)
!        -------------------------------------------------------
         do k = m, 1, -1
            this%y(k) = (this%g(k) - dot_product(this%H(k,k+1:m), this%y(k+1:m))) / this%H(k,k)
         end do
         
         select case (this % Preconditioner)
            case (PC_NONE)
               call DevLinComb(n, m, this%x0, this%V, this%y, this%x)   ! x = x0 + V(:,1:m) y
            case default !PC_GMRES, PC_BlockJacobi
               call DevLinComb(n, m, this%x0, this%Z, this%y, this%x)   ! x = x0 + Z(:,1:m) y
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
            call Local2GlobalQ_dev(this % p_sem % mesh, this % p_sem % NDOF, NCONS)
            call DevCopy(this % DimPrb, this % p_sem % mesh % storage % Q, this % Ur)
            call this % EvalF(this % Ur, this % F_Ur, ComputeTimeDerivative)
            this % eps_fd = sqrt(epsilon(1._RP)) * sqrt(1._RP + DevL2Norm(this % DimPrb, this % Ur))   ! Walker-Pernice (PETSc's default)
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
                  end if
               else
                  call this % Jacobian % Compute (this % p_sem, nEqn, time, this % BlockA, ComputeTimeDerivative, BlockDiagonalized = .TRUE.)
                  call this % SetOperatorDt(dt) ! the matrix is factorized inside
                  
               end if
            case (PC_GMRES)
               if (.not. this % UserDef_Ax) then
                  call DevCopy(this % DimPrb, this % Ur  , this % PCsolver % Ur  )
                  call DevCopy(this % DimPrb, this % F_Ur, this % PCsolver % F_Ur)
                  this % PCsolver % eps_fd = this % eps_fd
               end if
               ! The inner solve only needs to reduce the residual of the (unit-norm) Krylov vector by a factor 10
               call this % PCsolver % SetTol(1e-1_RP)
         end select
         
!        Initializations
!        ---------------
         
         this%niter = 0
         this%CONVERGED = .FALSE.
         call DevFill(this % DimPrb, 0._RP, this % x0)   ! Good initial guess for the Newton linearized system 
         
!        Convergence target (same convention as PETSc's KSP with rtol=atol=tol)
!        ----------------------------------------------------------------------
         bnorm = DevL2Norm(this % DimPrb, this % RHS)
         this % target_res = max(this % tol * bnorm, this % tol)
         
         if (bnorm == 0.0_RP) then
            call DevFill(this % DimPrb, 0._RP, this % x)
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
            call DevCopy(this % DimPrb, this % x, this % x0)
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
         real(kind=RP)        , intent(in)    :: v(this % DimPrb)
         real(kind=RP)        , intent(out)   :: Pv(this % DimPrb)
         procedure(ComputeTimeDerivative_f)           :: ComputeTimeDerivative
         !---------------------------------------------------------
          
         call this % PCSolver % SetRHS(v)
         call this % PCSolver % Solve(NCONS, NGRAD, ComputeTimeDerivative,time = this % timesolve, dt = this % dtsolve)
         call DevCopy(this % DimPrb, this % PCSolver % x, Pv)
                        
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
         real(kind=RP)        , intent(inout) :: v(:)
         real(kind=RP)        , intent(inout) :: Pv(:)
         !---------------------------------------------------------
         
!        The block LU solve runs on the host (TODO: port the Block-Jacobi preconditioner)
         call DevUpdateHost(v)
         call this % BlockPreco % SolveBlocks_LU(Pv,v)
         call DevUpdateDevice(Pv)
         
      end subroutine PC_BlockJacobi_Ax
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     ---------------------------------------------------
!     Returns the (matrix-free) matrix vector product 
!     ---------------------------------------------------
      subroutine GMRES_MatrixAction(this,x, Ax, ComputeTimeDerivative)
         implicit none
         !-arguments-----------------------------------------------
         class(MatFreeGMRES_t), intent(inout) :: this
         real(kind=RP), intent(inout)         :: x (this % DimPrb)
         real(kind=RP), intent(inout)         :: Ax(this % DimPrb)
         procedure(ComputeTimeDerivative_f)   :: ComputeTimeDerivative
         !-local-variables-----------------------------------------
         integer       :: n
         real(kind=RP) :: eps, shift, xnorm
         !---------------------------------------------------------
         
         n = this % DimPrb
         
         if (this % UserDef_Ax) then
!           User-defined matrix actions run on the host
            call DevUpdateHost(x)
            Ax = this % User_MatrixAction(x)
            call DevUpdateDevice(Ax)
         else
            xnorm = DevL2Norm(n, x)
            if (xnorm == 0.0_RP) then
               call DevFill(n, 0.0_RP, Ax)
               return
            end if
            
            eps   = this % eps_fd / xnorm
            shift = MatrixShift(this % dtsolve)
            
!           First order: Ax = (F(Ur + x*eps) - F(Ur))/eps + shift*x
            call DevFDState(n, this % Ur, x, eps, this % u_fd)
            call this % EvalF(this % u_fd, this % F_fd, ComputeTimeDerivative)
            call DevFDProduct(n, this % F_fd, this % F_Ur, x, eps, shift, Ax)
         end if
         
      end subroutine GMRES_MatrixAction
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     -----------------------------------------------------------------------
!     Time derivative F = F(u) for a given solution vector u
!     -> The elements are loaded with u, and then restored with the global Q
!        (which is not modified). The global Qdot holds F on return.
!     -----------------------------------------------------------------------
      subroutine EvalF(this, u, F, ComputeTimeDerivative)
         implicit none
         !-arguments-----------------------------------------------
         class(MatFreeGMRES_t), intent(inout) :: this
         real(kind=RP)        , intent(in)    :: u(this % DimPrb)
         real(kind=RP)        , intent(inout) :: F(this % DimPrb)
         procedure(ComputeTimeDerivative_f)   :: ComputeTimeDerivative
         !---------------------------------------------------------
         
         associate( mesh => this % p_sem % mesh, n => this % DimPrb )
         
         ! Obtain derivative with the new Q
         call Global2LocalQ_dev(mesh, NCONS, n, u)
         call ComputeTimeDerivative(mesh, this % p_sem % particles, this % timesolve, CTD_IGNORE_MODE)
         call Local2GlobalQdot_dev(mesh, this % p_sem % NDOF, NCONS)
         
         call DevCopy(n, mesh % storage % Qdot, F)

         ! Restore the original Q in the elements
         call Global2LocalQ_dev(mesh, NCONS, n, mesh % storage % Q)
         
         end associate
      end subroutine EvalF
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

end module MatrixFreeGMRESClass