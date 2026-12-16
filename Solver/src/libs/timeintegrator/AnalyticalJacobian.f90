!//////////////////////////////////////////////////////
!
!  This module provides the routines for computing the analytical Jacobian matrix
!  -> Only for p-conforming representations (TODO: make general)
!  -> The Jacobian of the BCs is temporarily computed numerically
!
!//////////////////////////////////////////////////////
#include "Includes.h"
module AnalyticalJacobian
   use SMConstants
   use ElementClass
   use HexMeshClass
   use NodalStorageClass
   use PhysicsStorage
   use Physics
   use JacobianDefinitions             , only: JACEPS
   use JacobianComputerClass           , only: JacobianComputer_t
   use MatrixClass
   use DGSEMClass                      , only: DGSem, ComputeTimeDerivative_f
   use StopWatchClass
   use MeshTypes
#ifndef ACOUSTIC
   use EllipticDiscretizations
#endif
   use MPI_Process_Info                , only: MPI_Process
   use ElementConnectivityDefinitions  , only: axisMap, normalAxis
   use BoundaryConditions              , only: BCs
   use FaceClass                       , only: Face
   use Utilities                       , only: dot_product
   use ConnectivityClass               , only: Connectivity
   use FTValueDictionaryClass
#if defined(NAVIERSTOKES) && (!(SPALARTALMARAS))
   use RiemannSolvers_NS               , only: RiemannSolver_dFdQ !, RiemannSolver
   use HyperbolicDiscretizations       , only: HyperbolicDiscretization
   use VariableConversion              , only: NSGradientVariables_STATE, get_laminar_mu_kappa, Temperature, TemperatureDeriv
   use FluidData_NS, only: dimensionless
#elif defined(SPALARTALMARAS)
   use RiemannSolvers_NSSA               , only: RiemannSolver_dFdQ, RiemannSolver, TwoPointFlux_Selector
   use HyperbolicDiscretizations       , only: HyperbolicDiscretization, SplitDG_t
   use EllipticIP                      , only: IP_BoundaryPenalty, IP_BoundarySigma, IP_PenaltyParameter_acc, IP_TensorPenalty, &
                                               InteriorPenalty_t
   use VariableConversion              , only: NSGradientVariables_STATE, get_laminar_mu_kappa, Temperature, TemperatureDeriv
   use FluidData_NSSA, only: dimensionless
   use Physics_NSSA                    , only: SA_Viscosities
   use SpallartAlmarasTurbulence       , only: SAmodel, SA_SOURCE_JAC_FULL, SA_SOURCE_JAC_NEGATIVE, SA_SOURCE_JAC_NONE
#endif
#ifdef _HAS_MPI_
   use mpi
#endif
   implicit none

   type RightMetricsT_t
      real(kind=RP), allocatable :: T(:,:,:,:)   ! T(d,c,i,j) = [G_R G_L^-1](d,c) at face node (i,j)
   end type RightMetricsT_t
   integer, parameter :: NRMSLOTS = 6                                 ! face orders cached per face (multigrid levels)
   type(RightMetricsT_t), allocatable, save :: RightMetricsT(:,:)   ! (face, slot): one slot per face order, e.g. fine and p-multigrid coarse meshes
   
   private
   public AnJacobian_t
   
   integer, parameter :: other(2) = [2, 1]
   
!
!  **************************************************
!  Main type for the analytical Jacobian computations
!  **************************************************
   type, extends(JacobianComputer_t) :: AnJacobian_t
!
!     Optional face mask for the off-diagonal blocks: when allocated, only the neighbour blocks
!     across faces with faceMask(fID) = .true. are computed (the others stay zero). Used by the
!     element-line preconditioner, which only needs the couplings inside each line.
      logical, allocatable :: faceMask(:)
      contains
         procedure :: Construct => AnJacobian_Construct
         procedure :: Compute   => AnJacobian_Compute
   end type AnJacobian_t
   
   
#if defined(NAVIERSTOKES)
   real(kind=RP) :: Identity(NCONS,NCONS) ! identity matrix. TODO: Define only once in the constructor (When this is a class!!)
!
!  Jacobians of the boundary conditions on each boundary face (computed numerically with the
!  zone-level FlowState/FlowNeumann routines, see ComputeBoundaryConditionJacobians)
!  ------------------------------------------------------------------------------------------
   type BCJacobian_t
      real(kind=RP), allocatable :: dQext_dQ  (:,:,:,:)    ! dQ⁻/dQ⁺           (NCONS,NCONS,0:Nf(1),0:Nf(2))
      real(kind=RP), allocatable :: dFv_dQ    (:,:,:,:)    ! -dFv*/dQ⁺         (NCONS,NCONS,0:Nf(1),0:Nf(2))
      real(kind=RP), allocatable :: dFv_dGradQ(:,:,:,:,:)  !  dFv*/d∇Q⁺        (NCONS,NCONS,NDIM,0:Nf(1),0:Nf(2))
!     BR1 only: derivative of the lifted jump, unStar = (q̂ - Q⁺) J_f n, with respect to Q⁺
!     (BCs(zone) % bc % FlowGradVars)
      real(kind=RP), allocatable :: dUnStar_dQ(:,:,:,:,:)  !  dunStar/dQ⁺      (NCONS,NCONS,NDIM,0:Nf(1),0:Nf(2))
!     Wall model only: derivative of the numerical flux (FStar, scaled with the face Jacobian) with
!     respect to the state off the wall, Qwm (see WallGetFaceConnectedQ and ComputeWallModelJacobians)
      real(kind=RP), allocatable :: dFwm_dQ   (:,:,:,:)    !  dF*/dQwm         (NCONS,NCONS,0:Nf(1),0:Nf(2))
!     Work arrays (base states, NCONS,0:Nf(1),0:Nf(2))
      real(kind=RP), allocatable :: Qin(:,:,:)             ! Interior state
      real(kind=RP), allocatable :: Qex(:,:,:)             ! External state
      real(kind=RP), allocatable :: FStar2(:,:,:)          ! storage(2) % FStar on entry
      real(kind=RP), allocatable :: Fv(:,:,:)              ! Boundary viscous flux
      real(kind=RP), allocatable :: unStar1(:,:,:,:)       ! storage(1) % unStar on entry (NCONS,NDIM,0:Nf(1),0:Nf(2))
      real(kind=RP), allocatable :: unStarBase(:,:,:,:)    ! unStar for the base state (BR1)
   end type BCJacobian_t
   type(BCJacobian_t), allocatable :: BCJacobians(:)      ! One per face (only allocated on boundary faces)
!
!  Contravariant vectors ∇ξ_a = Ja^a/J of the neighbor element at all its nodes (NDIM, axis a, 0:Nx,0:Ny,0:Nz):
!  the viscous off-diagonal blocks need them. On MPI faces they are received from the neighbor process
!  -----------------------------------------------------------------------------------------------------------
   type NbGradXi_t
      real(kind=RP), allocatable :: v(:,:,:,:,:)
   end type NbGradXi_t
   type(NbGradXi_t), allocatable :: nbGradXi(:)           ! One per face (only allocated on MPI faces)
!
!  BR1 (only diagonal blocks and Gauss-Lobatto nodes): the face gradients are the lifted ones
!  -------------------------------------------------------------------------------------------
   logical :: isBR1 = .false.
!  "br1 off-diagonal blocks" = .true.: with BR1, also compute the neighbour blocks with the compact
!  (face) couplings only (inviscid flux, viscous flux average and BR1 jump), neglecting the
!  neighbour-of-neighbour coupling through the lifting: an approximation, meant for preconditioners
!  that use the off-diagonal blocks (e.g. Block-SGS)
   logical :: br1OffDiagonal = .false.
!
!  BR1 on MPI faces: 1/J * 1/w_end of the neighbour (remote) element at each face node,
!  exchanged once per Jacobian computation (geometry and polynomial order only)
   type BR1NbFactor_t
      real(kind=RP), allocatable :: v(:,:)
   end type BR1NbFactor_t
   type(BR1NbFactor_t), allocatable :: BR1nbFactor(:)   ! One per face (only allocated on MPI faces)
!
!  BR2: the face gradients include eta * r_f([[q]]), the lifting of the jump of that face only. At a face node
!     r_f = unStar * c,   c = sum_n b(n,side) v(n,side) / J(n),
!  with n the element nodes on the line normal to the face, and unStar = 1/2 (q_out - q_in) n dS.
!  liftBR2(fID) % c(i,j,side): c of the element on each side of the face, in face indexing (MPI faces:
!  the neighbor side is received from the neighbor process)
!  -----------------------------------------------------------------------------------------------------------
   type BR2Lift_t
      real(kind=RP), allocatable :: c(:,:,:)
   end type BR2Lift_t
   type(BR2Lift_t), allocatable :: liftBR2(:)             ! One per face
   logical       :: isBR2  = .false.
   real(kind=RP) :: etaBR2 = 0.0_RP
!
!  Wall model ("wall model jacobian"): the modelled wall shear stress on a wall face depends on
!  the state at the opposite face of the wall element, on the side of the next element off the
!  wall (WallGetFaceConnectedQ):
!     * exact (default): the term is added to the off-diagonal block (wall element, next element),
!                        so it is not in the block-diagonal Jacobian (Block-Jacobi).
!     * lumped:          the term is added to the diagonal block, with the trace of the wall
!                        element itself on the opposite face (equal to the one of the next element
!                        for a continuous solution). Not the exact Jacobian, but it keeps the wall
!                        shear stress in a block-diagonal preconditioner.
!     * none:            not added.
!  ------------------------------------------------------------------------------------------------
   integer, parameter :: WM_JAC_EXACT = 1, WM_JAC_LUMPED = 2, WM_JAC_NONE = 3
   integer :: WallModelJacMode = WM_JAC_EXACT
#endif
#if defined(SPALARTALMARAS)
!
!  Spalart-Allmaras source term Jacobian ("sa source jacobian" = full (default) / negative / none,
!  see SA_Compute_SourceJacobian)
!  -----------------------------------------------------------------------------------------------
   integer :: SASourceJacMode = SA_SOURCE_JAC_FULL
#endif
contains
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -------------------------------------------------------
!  AnJacobian_Construct:
!  Main class constructor
!  -------------------------------------------------------
   subroutine AnJacobian_Construct(this, mesh, nEqn, controlVariables)
      use RotationData, only: rotationParams
      implicit none
      !-arguments-----------------------------------------
      class(AnJacobian_t)  , intent(inout) :: this
      type(HexMesh)        , intent(inout) :: mesh
      integer              , intent(in)    :: nEqn
      type(FTValueDictionary)  , intent(in)    :: controlVariables
      !-local-variables-----------------------------------
      integer :: fID, eID
#if defined(NAVIERSTOKES)
      character(len=LINE_LENGTH) :: keyword
#endif
      !---------------------------------------------------
      
#if defined(NAVIERSTOKES)
!
!     Wall model Jacobian
!     -------------------
      if ( controlVariables % containsKey("wall model jacobian") ) then
         keyword = controlVariables % stringValueForKey("wall model jacobian", LINE_LENGTH)
         select case ( trim(adjustl(keyword)) )
         case ("exact")
            WallModelJacMode = WM_JAC_EXACT
         case ("lumped")
            WallModelJacMode = WM_JAC_LUMPED
         case ("none")
            WallModelJacMode = WM_JAC_NONE
         case default
            if (MPI_Process % isRoot) write(STD_OUT,'(A)') 'ERROR: "wall model jacobian" must be "exact", "lumped" or "none"'
            error stop
         end select
      end if
#endif
#if defined(SPALARTALMARAS)
!
!     Spalart-Allmaras source term Jacobian
!     -------------------------------------
      br1OffDiagonal = controlVariables % logicalValueForKey("br1 off-diagonal blocks")

      if ( controlVariables % containsKey("sa source jacobian") ) then
         keyword = controlVariables % stringValueForKey("sa source jacobian", LINE_LENGTH)
         select case ( trim(adjustl(keyword)) )
         case ("full")
            SASourceJacMode = SA_SOURCE_JAC_FULL
         case ("negative")
            SASourceJacMode = SA_SOURCE_JAC_NEGATIVE
         case ("none")
            SASourceJacMode = SA_SOURCE_JAC_NONE
         case default
            if (MPI_Process % isRoot) write(STD_OUT,'(A)') 'ERROR: "sa source jacobian" must be "full", "negative" or "none"'
            error stop
         end select
      end if
#endif
!
!     The rotations of the periodic revolution faces are not in the analytical Jacobian
!     -----------------------------------------------------------------------------------
      if (rotationParams % periodicEnabled) then
         if (MPI_Process % isRoot) then
            write(STD_OUT,'(A)') "ERROR: the analytical Jacobian does not support periodic revolution BCs yet"
         end if
         error stop
      end if
!
!     Construct parent
!     ----------------
      call this % JacobianComputer_t % construct (mesh, nEqn, controlVariables)
!
!     Create stopwatch event
!     ----------------------
      call Stopwatch % CreateNewEvent("Analytical Jacobian construction")
!
!     Construct specific storage
!     --------------------------
      ! (the storage belongs to the mesh: a second Jacobian object on the same mesh, e.g. the finest level of a
      !  multigrid preconditioner of a GMRES that has its own Jacobian, reuses it)
      if ( .not. mesh % storage % anJacobian ) then
      ! Global storage
      mesh % storage % anJacobian = .TRUE.
      ! Elements:
!$omp parallel do schedule(runtime)
      do eID=1, mesh % no_of_elements
         call mesh % storage % elements(eID) % ConstructAnJac ()
      end do
!$omp end parallel do
      
      ! Faces:
!$omp parallel do schedule(runtime)
      do fID=1, size(mesh % faces)
         call mesh % faces(fID) % storage % ConstructAnJac (NDIM)
      end do
!$omp end parallel do
      end if
      
      !TODO: Add conformity check
      
   end subroutine AnJacobian_Construct
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -------------------------------------------------------
!  Subroutine for computing the analytical Jacobian matrix
!  -------------------------------------------------------
   subroutine AnJacobian_Compute(this, sem, nEqn, time, Matrix, TimeDerivative, TimeDerivativeIsolated, eps_in, BlockDiagonalized, mode)
      implicit none
      !-arguments----------------------------------
      class(AnJacobian_t)      , intent(inout)     :: this
      type(DGSem)              , intent(inout)     :: sem
      integer,                   intent(in)        :: nEqn
      real(kind=RP)            , intent(in)        :: time
      class(Matrix_t)          , intent(inout)     :: Matrix
      procedure(ComputeTimeDerivative_f), optional :: TimeDerivative    ! Not needed here...
      procedure(ComputeTimeDerivative_f), optional :: TimeDerivativeIsolated
      real(kind=RP)  , optional, intent(in)        :: eps_in            ! Not needed here...
      logical        , optional, intent(in)        :: BlockDiagonalized !<? Construct only the block diagonal?
      integer        , optional, intent(in)        :: mode
#if defined(NAVIERSTOKES) 
      !--------------------------------------------
      integer :: nnz
      integer :: nelem, ierr
      logical :: BlockDiagonal
      integer :: eID, i, zoneID
      !--------------------------------------------
      
      
      call Stopwatch % Start("Analytical Jacobian construction")
!
!     Initializations
!     ---------------
      if ( present(BlockDiagonalized) ) then
         BlockDiagonal = BlockDiagonalized
      else
         BlockDiagonal = .FALSE.
      end if
      
      nelem = size(sem % mesh % elements)
!
!     Viscous scheme of this mesh (per-mesh viscous discretization)
#if defined(NAVIERSTOKES) && !defined(MULTIPHASE)
      if (flowIsNavierStokes) call SelectViscousDiscretization(sem % mesh % viscousScheme)
#endif
!
!     BR1: only the diagonal blocks, with Gauss-Lobatto nodes (MPI faces: one-time exchange)
!     ------------------------------------------------------------------------------
      isBR1 = .false.
      if (flowIsNavierStokes) then
         select type (vd => ViscousDiscretization)
            type is (BassiRebay1_t)
               isBR1 = .true.
         end select
      end if

      if (isBR1) then
         if (CurrentNodes /= GAUSSLOBATTO) then
            if (MPI_Process % isRoot) write(STD_OUT,'(A)') "ERROR: the analytical Jacobian with BR1 is only implemented for Gauss-Lobatto nodes"
            error stop
         end if
         if ( (.not. BlockDiagonal) .and. (.not. br1OffDiagonal) ) then
            if (MPI_Process % isRoot) write(STD_OUT,'(A)') "ERROR: the analytical Jacobian with BR1 only computes the diagonal blocks (block-Jacobi)"
            if (MPI_Process % isRoot) write(STD_OUT,'(A)') '       (set "br1 off-diagonal blocks = .true." for the approximate neighbour blocks)'
            error stop
         end if
         call ExchangeBR1NeighbourFactors(sem % mesh)
      end if
!
!     BR2: lifting coefficients of the face gradients
!     -----------------------------------------------
      isBR2 = .false.
      if (flowIsNavierStokes) then
         select type (vd => ViscousDiscretization)
            type is (BassiRebay2_t)
               isBR2  = .true.
               etaBR2 = vd % eta
         end select
      end if
      if (isBR2) call ComputeBR2LiftCoefficients(sem % mesh)

      !TODO: Check if there was p-adaptation and reconstruct if necessary
      
!
!     *************************************************
!     If Jacobian matrix was not preallocated, allocate
!     *************************************************
!
      if (.not. this % preAllocate) then
         select type(Matrix_p => Matrix)
!
!           If block-diagonal matrix, construct with size of blocks
!           -------------------------------------------------------
            type is(DenseBlockDiagMatrix_t)
               call Matrix_p % Preallocate(nnzs=this % ndofelm_l)
            type is(SparseBlockDiagMatrix_t)
               call Matrix_p % Preallocate(nnzs=this % ndofelm_l)
               
!
!           If matrix is CSR, standard preallocate with LinkedListMatrix
!           ------------------------------------------------------------
            type is(csrMat_t)
               call Matrix_p % Preallocate()
!
!           Otherwise, construct with nonzeros in each row
!           ----------------------------------------------
            class default 
               if (BlockDiagonal) then
                  nnz = maxval(this % ndofelm_l)
               else
                  nnz = 7*maxval(this % ndofelm_l) ! 20180201: hard-coded to 7, since the analytical Jacobian can only compute off-diagonal blocks for compact schemes (neighbors' effect)
               end if
               call Matrix_p % Preallocate(nnz)
         end select
         
         call Matrix % SpecifyBlockInfo(this % firstIdx,this % ndofelm)
      end if
      
      
      call Matrix % Reset (ForceDiagonal = .TRUE.)
!
!     Metrics of the neighbor elements across MPI faces (viscous off-diagonal blocks)
!     -------------------------------------------------------------------------------
      if (flowIsNavierStokes .and. (.not. BlockDiagonal)) call ExchangeNeighbourGradXi(sem % mesh)
      
!$omp parallel
!     ------------------
!     Prolong Q to faces
!     ------------------
!     Same routine as in ComputeTimeDerivative (HexMesh % ProlongSolutionToFaces is a no-op in the
!     GPU port, which left the faces with the state of the last residual evaluation)
!
      call HexMesh_ProlongSolToFaces(sem % mesh, NCONS)
!
!     ----------------
!     Update MPI Faces
!     ----------------
!
#ifdef _HAS_MPI_
!$omp single
      call HexMesh_UpdateMPIFacesSolution(sem % mesh, NCONS)
!$omp end single
#endif
!
!     -----------------------------------------------------------------------
!     External states of the boundary faces (needed by the gradients and the
!     boundary flux Jacobians), as in the time derivative
!     -----------------------------------------------------------------------
!
!$omp single
      do zoneID = 1, size(sem % mesh % zones)
         call BCs(zoneID) % bc % FlowState(sem % mesh, sem % mesh % zones(zoneID))
      end do
      !$acc wait
!$omp end single
!
!     ******************************************************************
!     If the physics has an elliptic component, compute the DG gradients
!     -> This routine also projects the appropriate grads to the faces
!     ******************************************************************
!
      if (flowIsNavierStokes) then
         call ViscousDiscretization % ComputeGradient (nEqn, nEqn, sem % mesh, time, NSGradientVariables_STATE)
#ifdef _HAS_MPI_
!$omp single
         call HexMesh_UpdateMPIFacesGradients(sem % mesh, NGRAD)
!$omp end single
#endif
      end if
!
!     ************************************************************************
!     Compute the Jacobian of the Numerical Fluxes \hat{f}^a and \hat{f}^{\nu}
!     ************************************************************************
!
      call ComputeNumericalFluxJacobian(sem % mesh,nEqn,time)
!
!     ***************
!     Diagonal blocks
!     ***************
!
      call AnalyticalJacobian_DiagonalBlocks(sem % mesh, nEqn,time, Matrix)
!
!     *******************
!     Off-Diagonal blocks
!     *******************
!
      if (.not. BlockDiagonal) then
         if ( allocated(this % faceMask) ) then
            call AnalyticalJacobian_OffDiagonalBlocks(sem % mesh,Matrix,this % faceMask)
         else
            call AnalyticalJacobian_OffDiagonalBlocks(sem % mesh,Matrix)
         end if
      end if
!$omp end parallel
!
!     ************************
!     Finish assembling matrix
!     ************************
!
!     Add an MPI Barrier
!     ------------------
#ifdef _HAS_MPI_
      if (MPI_Process % doMPIAction) then
         call mpi_barrier(MPI_COMM_WORLD, ierr)
      end if
#endif
      call Matrix % Assembly()
!
!     *********
!     Finish up
!     *********
!
      call Stopwatch % Pause("Analytical Jacobian construction")
      
      if ( this % verbose ) then
         write(STD_OUT,'(A,ES10.3,A)') "Analytical Jacobian construction: ", Stopwatch % lastElapsedtime("Analytical Jacobian construction"), ' seconds'
      end if
#else
      error stop ':: Analytical Jacobian only for NS'
#endif

   ! call Matrix % Visualize('Jacobian.txt')
   end subroutine AnJacobian_Compute
#if defined(NAVIERSTOKES) 
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -------------------------------------------------------------------------------------------
!  Subroutine for adding the faces' contribution to the diagonal blocks of the Jacobian matrix
!  -------------------------------------------------------------------------------------------
   subroutine AnalyticalJacobian_DiagonalBlocks(mesh,nEqn,time,Matrix)
      implicit none
      !--------------------------------------------
      type(HexMesh), target    , intent(inout) :: mesh
      integer,                   intent(in)    :: nEqn
      real(kind=RP)            , intent(in)    :: time
      class(Matrix_t)          , intent(inout) :: Matrix
      !--------------------------------------------
      integer :: eID, fID
      type(Element), pointer :: e   
      !--------------------------------------------
!
!     Project flux Jacobian to corresponding element
!     ----------------------------------------------
!$omp do schedule(runtime)
      do fID = 1, size(mesh % faces)
         call mesh % faces(fID) % ProjectFluxJacobianToElements(nEqn,LEFT ,LEFT )   ! dF/dQL to the left element 
         if (.not. (mesh % faces(fID) % faceType == HMESH_BOUNDARY)) call mesh % faces(fID) % ProjectFluxJacobianToElements(nEqn,RIGHT,RIGHT)   ! dF/dQR to the right element
      end do
!$omp end do
!
!     Project flux Jacobian with respect to gradients to corresponding elements
!     -------------------------------------------------------------------------
      if (flowIsNavierStokes) then
!$omp do schedule(runtime)
         do fID = 1, size(mesh % faces)
            call mesh % faces(fID) % ProjectGradJacobianToElements(LEFT, LEFT)   ! dF/dQL to the left element 
            if (.not. (mesh % faces(fID) % faceType == HMESH_BOUNDARY)) call mesh % faces(fID) % ProjectGradJacobianToElements(RIGHT,RIGHT)   ! dF/dQR to the right element
         end do
!$omp end do
      end if
!
!     Compute each element's diagonal block
!     -------------------------------------
!$omp do schedule(runtime) private(e)
      do eID = 1, size(mesh % elements)
         e => mesh % elements(eID)
         call Local_SetDiagonalBlock( e, &
                                      mesh % faces( e % faceIDs(EFRONT ) ), &
                                      mesh % faces( e % faceIDs(EBACK  ) ), &
                                      mesh % faces( e % faceIDs(EBOTTOM) ), &
                                      mesh % faces( e % faceIDs(ERIGHT ) ), &
                                      mesh % faces( e % faceIDs(ETOP   ) ), &
                                      mesh % faces( e % faceIDs(ELEFT  ) ), &
                                      Matrix,                               &
                                      mesh% IBM                             )
!
!        BR1: the face fluxes depend on q also through the lifting of the face gradients
!        -------------------------------------------------------------------------------
         if (isBR1) call Local_AddBR1LiftingTerms(e, mesh, Matrix)
      end do
!$omp end do
      nullify (e)
!
!     Wall model, lumped into the diagonal blocks
!     -------------------------------------------
      if ( flowIsNavierStokes .and. (WallModelJacMode == WM_JAC_LUMPED) ) then
!$omp single
         call AddWallModelBlocks(mesh, Matrix, lumped = .true.)
!$omp end single
      end if
   end subroutine AnalyticalJacobian_DiagonalBlocks   
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------------------------------------------------
!  Subroutine for adding the faces' contribution to the off-diagonal blocks of the Jacobian matrix
!  -> Note: Only the interior faces contribute to the off-diagonal blocks
!  -> only for p-conforming meshes
!  -----------------------------------------------------------------------------------------------
   subroutine AnalyticalJacobian_OffDiagonalBlocks(mesh,Matrix,faceMask)
      implicit none
      !--------------------------------------------
      type(HexMesh), target    , intent(inout) :: mesh
      class(Matrix_t)          , intent(inout) :: Matrix
      logical, optional        , intent(in)    :: faceMask(:)   ! compute only the blocks across these faces
      !--------------------------------------------
      integer :: eID, fID, elSide, side
      type(Element), pointer :: e_plus
      type(Face)   , pointer :: f
      real(kind=RP), allocatable :: gradXiNb(:,:,:,:,:)   ! ∇ξ_a of the neighbor element (viscous fluxes)
      !--------------------------------------------
      
!
!     Project flux Jacobian to opposed elements (RIGHT to LEFT and LEFT to RIGHT)
!     ---------------------------------------------------------------------------
!$omp do schedule(runtime)
      do fID = 1, size(mesh % faces)
         if (present(faceMask)) then
            if (.not. faceMask(fID)) cycle
         end if
         if (mesh % faces(fID) % faceType /= HMESH_BOUNDARY) then
            call mesh % faces(fID) % ProjectFluxJacobianToElements(NCONS, LEFT ,RIGHT)   ! dF/dQR to the left element
            call mesh % faces(fID) % ProjectFluxJacobianToElements(NCONS, RIGHT,LEFT )   ! dF/dQL to the right element 
         end if
      end do
!$omp end do

!
!     Project flux Jacobian with respect to gradients to opposed elements (RIGHT to LEFT and LEFT to RIGHT)
!     -----------------------------------------------------------------------------------------------------
      if (flowIsNavierStokes) then
!$omp do schedule(runtime)
         do fID = 1, size(mesh % faces)
            if (present(faceMask)) then
               if (.not. faceMask(fID)) cycle
            end if
            if (mesh % faces(fID) % faceType /= HMESH_BOUNDARY) then
               call mesh % faces(fID) % ProjectGradJacobianToElements(LEFT ,RIGHT)   ! dF/dGradQR to the left element
               call mesh % faces(fID) % ProjectGradJacobianToElements(RIGHT,LEFT )   ! dF/dGradQL to the right element 
            end if
         end do
!$omp end do
      end if
      
!
!     Compute the off-diagonal blocks for each element's equations
!     ------------------------------------------------------------
!$omp do schedule(runtime) private(e_plus,elSide,fID,side,f,gradXiNb)
      do eID = 1, mesh % no_of_elements
         e_plus => mesh % elements(eID)
!
!        One block for every neighbor element
!        ------------------------------------
         do elSide = 1, 6
            if (e_plus % NumberOfConnections(elSide) == 0) cycle
            
            fID  = e_plus % faceIDs(elSide)
            side = e_plus % faceSide(elSide)
            if (present(faceMask)) then
               if (.not. faceMask(fID)) cycle
            end if
            
            f => mesh % faces(fID)
!
!           Contravariant vectors of the neighbor (viscous face terms); received on MPI faces
            if ( .not. flowIsNavierStokes ) then
               if (.not. allocated(gradXiNb)) allocate(gradXiNb(NDIM,NDIM,0:0,0:0,0:0))
            else if ( f % faceType == HMESH_MPI ) then
               gradXiNb = nbGradXi(fID) % v
            else
               call ElementGradXi(mesh % elements(f % elementIDs(other(side))), gradXiNb)
            end if
            
            call Local_GetOffDiagonalBlock(f,e_plus,e_plus % Connection(elSide),side,Matrix,gradXiNb)
         end do
      end do
!$omp end do
      nullify (f, e_plus)
!
!     Wall model: exact term, in the block (wall element, next element off the wall)
!     ------------------------------------------------------------------------------
      if ( flowIsNavierStokes .and. (WallModelJacMode == WM_JAC_EXACT) ) then
!$omp single
         call AddWallModelBlocks(mesh, Matrix, lumped = .false.)
!$omp end single
      end if
   end subroutine AnalyticalJacobian_OffDiagonalBlocks
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------------------------------------------------
!  
!  -----------------------------------------------------------------------------------------------
   subroutine ComputeNumericalFluxJacobian(mesh,nEqn,time)
      implicit none
      !--------------------------------------------
      type(HexMesh), intent(inout)    :: mesh
      integer,       intent(in)       :: nEqn
      real(kind=RP), intent(in)       :: time
      !--------------------------------------------
      integer :: fID, ierr
      !--------------------------------------------
!
!     Jacobians of the boundary conditions
!     ------------------------------------
!
!$omp single
      call ComputeBoundaryConditionJacobians(mesh)
!$omp end single
!
!     Compute the non-shared faces
!     ----------------------------
!
!$omp do schedule(runtime)
      do fID = 1, size(mesh % faces)
         select case (mesh % faces(fID) % faceType)
            case (HMESH_INTERIOR)
               call ComputeInterfaceFluxJacobian(mesh % faces(fID))
            case (HMESH_BOUNDARY)
               call ComputeBoundaryFluxJacobian(mesh % faces(fID),time)
         end select
      end do
!$omp end do
!
!     Compute the MPI faces
!     ---------------------
!
#ifdef _HAS_MPI_
      if ( MPI_Process % doMPIAction ) then
!
!        Wait until the MPI messages have been received
!        ----------------------------------------------
!$omp single
         if ( flowIsNavierStokes ) then 
            call HexMesh_GatherMPIFacesGradients(mesh, NGRAD)
         else  
            call HexMesh_GatherMPIFacesSolution(mesh, NCONS)
         end if
!$omp end single
!$omp do schedule(runtime)
         do fID = 1, size(mesh % faces)
            select case (mesh % faces(fID) % faceType)
               case (HMESH_MPI)
                  call ComputeInterfaceFluxJacobian(mesh % faces(fID))
            end select
         end do
!$omp end do
!
!        Add an MPI Barrier
!        ------------------
!$omp single
            call mpi_barrier(MPI_COMM_WORLD, ierr)
!$omp end single
      end if
#endif
!
!     Wall model: derivative of the modelled wall shear stress with respect to the state off
!     the wall (it may be on an MPI face, so after the MPI faces have been received)
!     ---------------------------------------------------------------------------------------
      if ( flowIsNavierStokes ) then
!$omp single
         call ComputeWallModelJacobians(mesh)
!$omp end single
      end if
   end subroutine ComputeNumericalFluxJacobian
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------------------------------------------------
!  Computes the Jacobian of the numerical flux on a boundary as
!     dF*    dF*(Q⁺,Q⁻,n^)     dF*(Q⁺,Q⁻,n^)     dQ⁻
!    ---- = --------------- + --------------- * ----,
!     dQ⁺      dQ⁺               dQ⁻             dQ⁺
!  where the last term is the Jacobian of the boundary condition.... +: internal state
!                                                                    -: external state
!  -----------------------------------------------------------------------------------------------
   subroutine ComputeBoundaryFluxJacobian(f,time)
      implicit none
      !--------------------------------------------
      type(Face), intent(inout) :: f
      real(kind=RP), intent(in) :: time
      !--------------------------------------------
      integer :: i,j, n, m
      real(kind=RP) :: BCjac(NCONS,NCONS,0:f % Nf(1),0:f % Nf(2))
      real(kind=RP) :: dF_dQ     (NCONS,NCONS)
      real(kind=RP) :: dF_dgradQ (NCONS,NCONS,NDIM)
      real(kind=RP) :: MBR2(NCONS,NCONS), dUjump(NCONS,NCONS)
      !--------------------------------------------
      
!
!     *********************
!     Inviscid contribution
!     *********************
!
      do j = 0, f % Nf(2) ; do i = 0, f % Nf(1) 
!
!        Get external state
!        ------------------
         
!        f % storage(RIGHT) % Q holds the external state (set with BCs(zone) % bc % FlowState)
!
!        Get numerical flux jacobian on the face point (i,j)
!        ---------------------------------------------------

         call RiemannSolver_dFdQ(ql   = f % storage(LEFT)  % Q(:,i,j), &
                                 qr   = f % storage(RIGHT) % Q(:,i,j), &
                                 nHat = f % geom % normal (:,i,j)    , &
                                 dfdq_num = f % storage(LEFT) % dFStar_dqF (:,:,i,j), & ! this is dFStar/dqL
                                 side = LEFT)
         
         call RiemannSolver_dFdQ(ql   = f % storage(LEFT)  % Q(:,i,j), &
                                 qr   = f % storage(RIGHT) % Q(:,i,j), &
                                 nHat = f % geom % normal (:,i,j)    , &
                                 dfdq_num = f % storage(RIGHT) % dFStar_dqF (:,:,i,j), & ! this is dFStar/dqR
                                 side = RIGHT)
!
!        Scale with the mapping Jacobian
!        -------------------------------
         f % storage(LEFT ) % dFStar_dqF (:,:,i,j) = f % storage(LEFT ) % dFStar_dqF (:,:,i,j) * f % geom % jacobian(i,j)
         f % storage(RIGHT) % dFStar_dqF (:,:,i,j) = f % storage(RIGHT) % dFStar_dqF (:,:,i,j) * f % geom % jacobian(i,j)
         
!        Correct dFstar/dQL with the Jacobian of the boundary condition
!        --------------------------------------------------------------
         BCjac(:,:,i,j) = BCJacobians(f % ID) % dQext_dQ(:,:,i,j)
         
         f % storage(LEFT ) % dFStar_dqF (:,:,i,j) = f % storage(LEFT ) % dFStar_dqF (:,:,i,j) &
                                            + matmul(f % storage(RIGHT) % dFStar_dqF (:,:,i,j),BCjac(:,:,i,j))
      end do             ; end do
      
!
!     ********************
!     Viscous contribution - Temporarily done fully numerically. TODO: This can be improved
!     ********************
!
      if (flowIsNavierStokes) then
      
         call f % ProjectBCJacobianToElements(NCONS,BCjac)
      
         do j = 0, f % Nf(2) ; do i = 0, f % Nf(1) 
            
            dF_dQ     = BCJacobians(f % ID) % dFv_dQ    (:,:,i,j)
            dF_dgradQ = BCJacobians(f % ID) % dFv_dGradQ(:,:,:,i,j)
                                        
            f % storage(LEFT ) % dFStar_dqF (:,:,i,j)     = f % storage(LEFT ) % dFStar_dqF (:,:,i,j)  + dF_dQ     * f % geom % jacobian(i,j)
            
            associate ( dF_dGradQ_out => f % storage(LEFT ) % dFv_dGradQF(:,:,:,i,j), &
                        nHat => f % geom % normal(:,i,j))
         
            dF_dGradQ_out = dF_dgradQ * f % geom % jacobian(i,j)   ! Cartesian ∇q components
!
!           BR2: the face gradient includes eta * c * unStar, with unStar = 1/2 (Q⁻(Q⁺) - Q⁺) n dS
!           -------------------------------------------------------------------------------------
            if (isBR2) then
               MBR2 = 0.0_RP
               do n = 1, NDIM
                  MBR2 = MBR2 + dF_dGradQ_out(:,:,n) * nHat(n)
               end do
               MBR2 = MBR2 * etaBR2 * liftBR2(f % ID) % c(i,j,LEFT) * 0.5_RP * f % geom % jacobian(i,j)
               dUjump = BCjac(:,:,i,j)
               do n = 1, NCONS
                  dUjump(n,n) = dUjump(n,n) - 1.0_RP
               end do
               f % storage(LEFT) % dFStar_dqF(:,:,i,j) = f % storage(LEFT) % dFStar_dqF(:,:,i,j) - matmul(MBR2, dUjump)
            end if
            
            end associate
            
         end do             ; end do
      end if
      
   end subroutine ComputeBoundaryFluxJacobian
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------------------------------------------------
!  Computes the Jacobians of the numerical flux for an inner face as
!                         dF*(Q⁺,Q⁻,n^)                        dF*(Q⁺,Q⁻,n^) 
!           dFStar/dqL = ---------------         dFStar/dqR = ---------------
!                          dQ⁺                                  dQ⁻         
!  -----------------------------------------------------------------------------------------------
   subroutine ComputeInterfaceFluxJacobian(f)
      implicit none
      !--------------------------------------------
      type(Face), intent(inout) :: f
      !--------------------------------------------
      integer :: i,j
      !--------------------------------------------
      
      do j = 0, f % Nf(2) ; do i = 0, f % Nf(1) 
!
!        Get numerical flux jacobian on the face point (i,j)
!        ---------------------------------------------------
         
         call RiemannSolver_dFdQ(ql   = f % storage(LEFT)  % Q(:,i,j), &
                                 qr   = f % storage(RIGHT) % Q(:,i,j), &
                                 nHat = f % geom % normal (:,i,j)    , &
                                 dfdq_num = f % storage(LEFT) % dFStar_dqF (:,:,i,j), & ! this is dFStar/dqL
                                 side = LEFT)
         call RiemannSolver_dFdQ(ql   = f % storage(LEFT)  % Q(:,i,j), &
                                 qr   = f % storage(RIGHT) % Q(:,i,j), &
                                 nHat = f % geom % normal (:,i,j)    , &
                                 dfdq_num = f % storage(RIGHT) % dFStar_dqF (:,:,i,j), & ! this is dFStar/dqR
                                 side = RIGHT)
!
!        Scale with the mapping Jacobian
!        -------------------------------
         f % storage(LEFT ) % dFStar_dqF (:,:,i,j) = f % storage(LEFT  ) % dFStar_dqF (:,:,i,j) * f % geom % jacobian(i,j)
         f % storage(RIGHT) % dFStar_dqF (:,:,i,j) = f % storage(RIGHT ) % dFStar_dqF (:,:,i,j) * f % geom % jacobian(i,j)
         
      end do             ; end do
      if (flowIsNavierStokes) call ViscousDiscretization % RiemannSolver_Jacobians(f)
      if (flowIsNavierStokes .and. isBR2) call AddBR2FaceLiftingJacobian(f)

   end subroutine ComputeInterfaceFluxJacobian
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------------------------------------------------
!  ComputeBoundaryConditionJacobians:
!     Obtains numerically, for every boundary face point,
!     -> dQext_dQ  : the Jacobian of the external state, dQ⁻/dQ⁺ (BCs(zone) % bc % FlowState)
!     -> dFv_dQ    : minus the Jacobian of the boundary viscous flux with respect to Q⁺
!     -> dFv_dGradQ: the Jacobian of the boundary viscous flux with respect to ∇Q⁺
!     where the boundary viscous flux is the interior viscous flux modified by
!     BCs(zone) % bc % FlowNeumann.
!     The BCs act on whole zones and are local to each face point, so each component of Q⁺ (or ∇Q⁺)
!     is perturbed at all the points of a zone at once.
!  -----------------------------------------------------------------------------------------------
   subroutine ComputeBoundaryConditionJacobians(mesh)
      implicit none
      !--------------------------------------------
      type(HexMesh), intent(inout) :: mesh
      !--------------------------------------------
      real(kind=RP), parameter :: eps = 1.e-8_RP
      real(kind=RP), parameter :: epsGrad = 1.e-6_RP   ! dFv*/d∇Q⁺: Fv is linear in ∇Q⁺, and with eps the round-off of Fv is amplified by 1/eps
      integer :: zoneID, zonefID, fID, k, dir, Nf(2)
      !--------------------------------------------

      if ( allocated(BCJacobians) ) then
         if ( size(BCJacobians) /= size(mesh % faces) ) deallocate(BCJacobians)
      end if
      if ( .not. allocated(BCJacobians) ) allocate( BCJacobians(size(mesh % faces)) )

      do zoneID = 1, size(mesh % zones)
         associate( zone => mesh % zones(zoneID) )

         if ( zone % no_of_faces == 0 ) cycle
         if ( .not. any(mesh % faces(zone % faces) % faceType == HMESH_BOUNDARY) ) cycle

!
!        Storage (only allocated the first time, or if the polynomial order changes) and base states
!        --------------------------------------------------------------------------------------------
         do zonefID = 1, zone % no_of_faces
            fID = zone % faces(zonefID)
            Nf  = mesh % faces(fID) % Nf
            call AllocateBCJacobian(BCJacobians(fID), Nf)
            BCJacobians(fID) % Qin    = mesh % faces(fID) % storage(1) % Q    (:,0:Nf(1),0:Nf(2))
            BCJacobians(fID) % FStar2 = mesh % faces(fID) % storage(2) % FStar(:,0:Nf(1),0:Nf(2))
         end do

         call ZoneExternalState(mesh, zoneID)

         do zonefID = 1, zone % no_of_faces
            fID = zone % faces(zonefID)
            Nf  = mesh % faces(fID) % Nf
            BCJacobians(fID) % Qex = mesh % faces(fID) % storage(2) % Q(:,0:Nf(1),0:Nf(2))
         end do
!
!        Jacobian of the external state: dQ⁻/dQ⁺
!        ---------------------------------------
         do k = 1, NCONS
            do zonefID = 1, zone % no_of_faces
               fID = zone % faces(zonefID)
               Nf  = mesh % faces(fID) % Nf
               mesh % faces(fID) % storage(1) % Q(k,0:Nf(1),0:Nf(2)) = BCJacobians(fID) % Qin(k,:,:) + eps
            end do

            call ZoneExternalState(mesh, zoneID)

            do zonefID = 1, zone % no_of_faces
               fID = zone % faces(zonefID)
               Nf  = mesh % faces(fID) % Nf
               BCJacobians(fID) % dQext_dQ(:,k,:,:) = ( mesh % faces(fID) % storage(2) % Q(:,0:Nf(1),0:Nf(2)) &
                                                       - BCJacobians(fID) % Qex ) / eps
               mesh % faces(fID) % storage(1) % Q(k,0:Nf(1),0:Nf(2)) = BCJacobians(fID) % Qin(k,:,:)
            end do
         end do
!
!        BR1: Jacobian of the lifted jump, unStar = (q̂ - Q⁺) J_f n, with respect to Q⁺
!        (q̂ is set by BCs(zone) % bc % FlowGradVars, e.g. the wall values on walls)
!        ---------------------------------------------------------------------------------
         if (flowIsNavierStokes .and. isBR1) then
            do zonefID = 1, zone % no_of_faces
               fID = zone % faces(zonefID)
               Nf  = mesh % faces(fID) % Nf
               BCJacobians(fID) % unStar1 = mesh % faces(fID) % storage(1) % unStar(1:NCONS,:,0:Nf(1),0:Nf(2))
            end do

            call ZoneGradVars(mesh, zoneID)

            do zonefID = 1, zone % no_of_faces
               fID = zone % faces(zonefID)
               Nf  = mesh % faces(fID) % Nf
               BCJacobians(fID) % unStarBase = mesh % faces(fID) % storage(1) % unStar(1:NCONS,:,0:Nf(1),0:Nf(2))
            end do

            do k = 1, NCONS
               do zonefID = 1, zone % no_of_faces
                  fID = zone % faces(zonefID)
                  Nf  = mesh % faces(fID) % Nf
                  mesh % faces(fID) % storage(1) % Q(k,0:Nf(1),0:Nf(2)) = BCJacobians(fID) % Qin(k,:,:) + eps
               end do

               call ZoneGradVars(mesh, zoneID)

               do zonefID = 1, zone % no_of_faces
                  fID = zone % faces(zonefID)
                  Nf  = mesh % faces(fID) % Nf
                  BCJacobians(fID) % dUnStar_dQ(:,k,:,:,:) = ( mesh % faces(fID) % storage(1) % unStar(1:NCONS,:,0:Nf(1),0:Nf(2)) &
                                                              - BCJacobians(fID) % unStarBase ) / eps
                  mesh % faces(fID) % storage(1) % Q(k,0:Nf(1),0:Nf(2)) = BCJacobians(fID) % Qin(k,:,:)
               end do
            end do

            do zonefID = 1, zone % no_of_faces
               fID = zone % faces(zonefID)
               Nf  = mesh % faces(fID) % Nf
               mesh % faces(fID) % storage(1) % unStar(1:NCONS,:,0:Nf(1),0:Nf(2)) = BCJacobians(fID) % unStar1
               !$acc update device(mesh % faces(fID) % storage(1) % unStar)
            end do
         end if
!
!        Jacobians of the boundary viscous flux: dFv*/dQ⁺ and dFv*/d∇Q⁺
!        --------------------------------------------------------------
         if (flowIsNavierStokes) then
            call ZoneViscousFlux(mesh, zoneID, 0, 0, eps)
            do zonefID = 1, zone % no_of_faces
               fID = zone % faces(zonefID)
               Nf  = mesh % faces(fID) % Nf
               BCJacobians(fID) % Fv = mesh % faces(fID) % storage(2) % FStar(:,0:Nf(1),0:Nf(2))
            end do

            do k = 1, NCONS
               do zonefID = 1, zone % no_of_faces
                  fID = zone % faces(zonefID)
                  Nf  = mesh % faces(fID) % Nf
                  mesh % faces(fID) % storage(1) % Q(k,0:Nf(1),0:Nf(2)) = BCJacobians(fID) % Qin(k,:,:) + eps
               end do

               call ZoneViscousFlux(mesh, zoneID, 0, 0, eps)

               do zonefID = 1, zone % no_of_faces
                  fID = zone % faces(zonefID)
                  Nf  = mesh % faces(fID) % Nf
                  BCJacobians(fID) % dFv_dQ(:,k,:,:) = - ( mesh % faces(fID) % storage(2) % FStar(:,0:Nf(1),0:Nf(2)) - BCJacobians(fID) % Fv ) / eps
                  mesh % faces(fID) % storage(1) % Q(k,0:Nf(1),0:Nf(2)) = BCJacobians(fID) % Qin(k,:,:)
               end do
            end do

            do dir = 1, NDIM ; do k = 1, NCONS
               call ZoneViscousFlux(mesh, zoneID, k, dir, epsGrad)

               do zonefID = 1, zone % no_of_faces
                  fID = zone % faces(zonefID)
                  Nf  = mesh % faces(fID) % Nf
                  BCJacobians(fID) % dFv_dGradQ(:,k,dir,:,:) = ( mesh % faces(fID) % storage(2) % FStar(:,0:Nf(1),0:Nf(2)) - BCJacobians(fID) % Fv ) / epsGrad
               end do
            end do           ; end do
!
!           Wall model ("wall function boundaries"): in the time derivative, the momentum
!           components of the boundary viscous flux are replaced by the modelled wall shear
!           stress (computeBoundaryFlux), which does not depend on Q⁺ or ∇Q⁺ of the wall face
!           (it depends on the state off the wall, see WallGetFaceConnectedQ). The rest of
!           the flux (in particular the SA diffusive flux) is kept.
!           --------------------------------------------------------------------------------
            if ( zone % useWallFunction ) then
               do zonefID = 1, zone % no_of_faces
                  fID = zone % faces(zonefID)
                  BCJacobians(fID) % dFv_dQ    (IRHOU:IRHOW,:,:,:)   = 0.0_RP
                  BCJacobians(fID) % dFv_dGradQ(IRHOU:IRHOW,:,:,:,:) = 0.0_RP
               end do
            end if
         end if
!
!        Restore the states
!        ------------------
         do zonefID = 1, zone % no_of_faces
            fID = zone % faces(zonefID)
            Nf  = mesh % faces(fID) % Nf
            mesh % faces(fID) % storage(1) % Q    (:,0:Nf(1),0:Nf(2)) = BCJacobians(fID) % Qin
            mesh % faces(fID) % storage(2) % Q    (:,0:Nf(1),0:Nf(2)) = BCJacobians(fID) % Qex
            mesh % faces(fID) % storage(2) % FStar(:,0:Nf(1),0:Nf(2)) = BCJacobians(fID) % FStar2
            !$acc update device(mesh % faces(fID) % storage(1) % Q)
            !$acc update device(mesh % faces(fID) % storage(2) % Q)
            !$acc update device(mesh % faces(fID) % storage(2) % FStar)
         end do

         end associate
      end do

   end subroutine ComputeBoundaryConditionJacobians
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
   subroutine AllocateBCJacobian(self, Nf)
      implicit none
      type(BCJacobian_t), intent(inout) :: self
      integer           , intent(in)    :: Nf(2)

      if ( allocated(self % dQext_dQ) ) then
         if ( (ubound(self % dQext_dQ, dim=3) == Nf(1)) .and. (ubound(self % dQext_dQ, dim=4) == Nf(2)) ) return
         deallocate(self % dQext_dQ, self % dFv_dQ, self % dFv_dGradQ, self % dUnStar_dQ, self % Qin, self % Qex, &
                    self % FStar2, self % Fv, self % unStar1, self % unStarBase, self % dFwm_dQ)
      end if

      allocate( self % dQext_dQ  (NCONS,NCONS,     0:Nf(1),0:Nf(2)) )
      allocate( self % dFv_dQ    (NCONS,NCONS,     0:Nf(1),0:Nf(2)) )
      allocate( self % dFv_dGradQ(NCONS,NCONS,NDIM,0:Nf(1),0:Nf(2)) )
      allocate( self % dUnStar_dQ(NCONS,NCONS,NDIM,0:Nf(1),0:Nf(2)) )
      allocate( self % Qin       (NCONS,           0:Nf(1),0:Nf(2)) )
      allocate( self % Qex       (NCONS,           0:Nf(1),0:Nf(2)) )
      allocate( self % FStar2    (NCONS,           0:Nf(1),0:Nf(2)) )
      allocate( self % Fv        (NCONS,           0:Nf(1),0:Nf(2)) )
      allocate( self % unStar1   (NCONS,NDIM,      0:Nf(1),0:Nf(2)) )
      allocate( self % unStarBase(NCONS,NDIM,      0:Nf(1),0:Nf(2)) )
      allocate( self % dFwm_dQ   (NCONS,NCONS,     0:Nf(1),0:Nf(2)) )
      self % dQext_dQ   = 0.0_RP
      self % dFv_dQ     = 0.0_RP
      self % dFv_dGradQ = 0.0_RP
      self % dUnStar_dQ = 0.0_RP
      self % dFwm_dQ    = 0.0_RP

   end subroutine AllocateBCJacobian
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------------------------------------------------
!  ZoneExternalState:
!     Sets storage(2) % Q = Q⁻(storage(1) % Q) on the faces of a zone with BCs(zoneID) % bc % FlowState.
!     The face data used in the analytical Jacobian live on the host, so they are copied to/from
!     the device around the (OpenACC) BC routine.
!  -----------------------------------------------------------------------------------------------
   subroutine ZoneExternalState(mesh, zoneID)
      implicit none
      type(HexMesh), intent(inout) :: mesh
      integer      , intent(in)    :: zoneID
      integer :: zonefID, fID

      do zonefID = 1, mesh % zones(zoneID) % no_of_faces
         fID = mesh % zones(zoneID) % faces(zonefID)
         !$acc update device(mesh % faces(fID) % storage(1) % Q)
      end do

      call BCs(zoneID) % bc % FlowState(mesh, mesh % zones(zoneID))
      !$acc wait

      do zonefID = 1, mesh % zones(zoneID) % no_of_faces
         fID = mesh % zones(zoneID) % faces(zonefID)
         !$acc update self(mesh % faces(fID) % storage(2) % Q)
      end do

   end subroutine ZoneExternalState
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------------------------------------------------
!  ZoneGradVars (BR1):
!     Sets storage(1) % unStar = (q̂ - Q⁺) J_f n on the faces of a zone with
!     BCs(zoneID) % bc % FlowGradVars, as in BR1_LiftGradients. The external state
!     (storage(2) % Q), which FlowGradVars may use, is updated first.
!  -----------------------------------------------------------------------------------------------
   subroutine ZoneGradVars(mesh, zoneID)
      implicit none
      type(HexMesh), intent(inout) :: mesh
      integer      , intent(in)    :: zoneID
      integer :: zonefID, fID

      call ZoneExternalState(mesh, zoneID)

      call BCs(zoneID) % bc % FlowGradVars(mesh, mesh % zones(zoneID))
      !$acc wait

      do zonefID = 1, mesh % zones(zoneID) % no_of_faces
         fID = mesh % zones(zoneID) % faces(zonefID)
         !$acc update self(mesh % faces(fID) % storage(1) % unStar)
      end do

   end subroutine ZoneGradVars
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------------------------------------------------
!  ZoneViscousFlux:
!     Computes the boundary viscous flux on the faces of a zone, Fv(Q⁺,∇Q⁺)·n modified by
!     BCs(zoneID) % bc % FlowNeumann, and stores it in storage(2) % FStar (as in the time
!     derivative). If kGrad > 0, the component (kGrad,dirGrad) of ∇Q⁺ is perturbed by eps.
!     The viscosity and conductivity follow Sutherland's law at Q⁺, as in the time derivative
!     (storage(1) % mu_NS), so the finite differences include dmu/dQ⁺.
!  -----------------------------------------------------------------------------------------------
   subroutine ZoneViscousFlux(mesh, zoneID, kGrad, dirGrad, eps)
      implicit none
      type(HexMesh), intent(inout) :: mesh
      integer      , intent(in)    :: zoneID
      integer      , intent(in)    :: kGrad, dirGrad
      real(kind=RP), intent(in)    :: eps
      !--------------------------------------------
      integer       :: zonefID, fID, i, j, k
      real(kind=RP) :: mu, beta, kappa
      real(kind=RP) :: gradQ(NCONS,NDIM), fv_3d(NCONS,NDIM)
      !--------------------------------------------

      beta  = 0._RP
#if defined(SPALARTALMARAS)
!     IP boundary penalty: the external state must follow the (perturbed) interior state
      if ( IP_BoundaryPenalty .and. ViscousIsIP() ) call BCs(zoneID) % bc % FlowState(mesh, mesh % zones(zoneID))
#endif

      do zonefID = 1, mesh % zones(zoneID) % no_of_faces
         fID = mesh % zones(zoneID) % faces(zonefID)
         associate( f => mesh % faces(fID) )
         do j = 0, f % Nf(2) ; do i = 0, f % Nf(1)
            gradQ(:,IX) = f % storage(1) % U_x(:,i,j)
            gradQ(:,IY) = f % storage(1) % U_y(:,i,j)
            gradQ(:,IZ) = f % storage(1) % U_z(:,i,j)
            if (kGrad > 0) gradQ(kGrad,dirGrad) = gradQ(kGrad,dirGrad) + eps

#if defined(SPALARTALMARAS)
            call SA_Viscosities(f % storage(1) % Q(:,i,j), mu, kappa, beta)
#else
            call get_laminar_mu_kappa(f % storage(1) % Q(:,i,j), mu, kappa)
#endif
            call ViscousFlux_STATE(NCONS, NCONS, f % storage(1) % Q(:,i,j), gradQ(:,IX), gradQ(:,IY), gradQ(:,IZ), mu, beta, kappa, fv_3d)
            f % storage(2) % FStar(:,i,j) = fv_3d(:,IX) * f % geom % normal(IX,i,j) &
                                          + fv_3d(:,IY) * f % geom % normal(IY,i,j) &
                                          + fv_3d(:,IZ) * f % geom % normal(IZ,i,j)
#if defined(SPALARTALMARAS)
            if ( IP_BoundaryPenalty .and. IP_TensorPenalty .and. ViscousIsIP() ) then
               gradQ(:,IX) = (f % storage(1) % Q(:,i,j) - f % storage(2) % Q(:,i,j)) * f % geom % normal(IX,i,j)
               gradQ(:,IY) = (f % storage(1) % Q(:,i,j) - f % storage(2) % Q(:,i,j)) * f % geom % normal(IY,i,j)
               gradQ(:,IZ) = (f % storage(1) % Q(:,i,j) - f % storage(2) % Q(:,i,j)) * f % geom % normal(IZ,i,j)
               call ViscousFlux_STATE(NCONS, NCONS, f % storage(1) % Q(:,i,j), gradQ(:,IX), gradQ(:,IY), gradQ(:,IZ), mu, beta, kappa, fv_3d)
               f % storage(2) % FStar(:,i,j) = f % storage(2) % FStar(:,i,j) - IP_PenaltyParameter_acc(f, IP_BoundarySigma) &
                           * (fv_3d(:,IX) * f % geom % normal(IX,i,j) + fv_3d(:,IY) * f % geom % normal(IY,i,j) &
                            + fv_3d(:,IZ) * f % geom % normal(IZ,i,j))
            else if ( IP_BoundaryPenalty .and. ViscousIsIP() ) then
               f % storage(2) % FStar(:,i,j) = f % storage(2) % FStar(:,i,j) - IP_PenaltyParameter_acc(f, IP_BoundarySigma) &
                           * merge(beta, mu, [(k == IRHOTHETA, k = 1, NCONS)]) * (f % storage(1) % Q(:,i,j) - f % storage(2) % Q(:,i,j))
            end if
#endif
         end do              ; end do
         end associate
         !$acc update device(mesh % faces(fID) % storage(1) % Q)
         !$acc update device(mesh % faces(fID) % storage(2) % FStar)
      end do

      call BCs(zoneID) % bc % FlowNeumann(mesh, mesh % zones(zoneID))
      !$acc wait

      do zonefID = 1, mesh % zones(zoneID) % no_of_faces
         fID = mesh % zones(zoneID) % faces(zonefID)
         !$acc update self(mesh % faces(fID) % storage(2) % FStar)
      end do

   end subroutine ZoneViscousFlux
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------------------------------------------------
!  ComputeWallModelJacobians:
!     On the faces with a wall model, the momentum components of the boundary viscous flux are the
!     modelled wall shear stress (computeBoundaryFlux, WallViscousFlux), which depends on the state
!     Qwm off the wall (WallGetFaceConnectedQ), through the velocity, the density and the laminar
!     viscosity. The numerical flux is F* = (F^a - F^v) J_f, so
!        dF*/dQwm = - J_f dFwm/dQwm,
!        dFwm/dQwm = dFwm/dV dV/dQwm + dFwm/drho e_rho + dFwm/dmu dmu/dQwm,
!     with the derivatives of WallViscousFlux_Jacobian. Stored in BCJacobians(fID) % dFwm_dQ.
!  -----------------------------------------------------------------------------------------------
   subroutine ComputeWallModelJacobians(mesh)
      use WallFunctionConnectivity, only: wallFaceID, WallGetFaceConnectedQ, meanVelocity
      use WallFunctionDefinitions , only: useAverageV
      use WallFunctionBC          , only: WallViscousFlux_Jacobian
      implicit none
      type(HexMesh), intent(inout) :: mesh
      !--------------------------------------------
      integer       :: k, fID, i, j, m
      real(kind=RP) :: Qwm(NCONS), xwm(NDIM), V(NDIM), Vavg(NDIM)
      real(kind=RP) :: rho, muLam, kappaLam, dWall
      real(kind=RP) :: dF_dU(NDIM,NDIM), dF_drho(NDIM), dF_dmu(NDIM)
      real(kind=RP) :: dV_dQ(NDIM,NCONS), dmu_dQ(NCONS), dFwm(NCONS,NCONS)
      !--------------------------------------------

      if ( WallModelJacMode == WM_JAC_NONE ) return
      if ( .not. allocated(wallFaceID) ) return        ! No wall model

      do k = 1, size(wallFaceID)
         fID = wallFaceID(k)
         if ( .not. allocated(BCJacobians(fID) % dFwm_dQ) ) cycle
         associate( f => mesh % faces(fID) )

         do j = 0, f % Nf(2) ; do i = 0, f % Nf(1)
            call WallGetFaceConnectedQ(mesh, f, Qwm, xwm, k, i, j)
            rho = Qwm(IRHO)
            V   = Qwm(IRHOU:IRHOW) / rho
            call get_laminar_mu_kappa(Qwm, muLam, kappaLam)
            dWall = norm2(xwm - f % geom % x(:,i,j))
            if ( useAverageV ) then
               Vavg = meanVelocity(:,k,i,j)
            else
               Vavg = 0.0_RP
            end if

            call WallViscousFlux_Jacobian(V, dWall, f % geom % normal(:,i,j), rho, muLam, Vavg, &
                                          f % storage(1) % u_tau_NS(i,j), dF_dU, dF_drho, dF_dmu)

            dV_dQ = 0.0_RP
            dV_dQ(:,IRHO) = -V / rho
            do m = 1, NDIM
               dV_dQ(m,IRHOU+m-1) = 1.0_RP / rho
            end do
            dmu_dQ = LaminarViscosityDeriv(Qwm)

            dFwm = 0.0_RP
            dFwm(IRHOU:IRHOW,:) = matmul(dF_dU, dV_dQ)
            dFwm(IRHOU:IRHOW,IRHO) = dFwm(IRHOU:IRHOW,IRHO) + dF_drho
            do m = 1, NCONS
               dFwm(IRHOU:IRHOW,m) = dFwm(IRHOU:IRHOW,m) + dF_dmu * dmu_dQ(m)
            end do

            BCJacobians(fID) % dFwm_dQ(:,:,i,j) = - dFwm * f % geom % jacobian(i,j)
         end do              ; end do

         end associate
      end do

   end subroutine ComputeWallModelJacobians
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  Derivative of the laminar viscosity (get_laminar_mu_kappa: mu = mu_ref * SutherlandsLaw(T)) with
!  respect to the conserved variables
!     mu(T) = mu_ref g(c T), c = TemperatureReNormalization_Sutherland -> dmu/dq = mu_ref c g'(c T) dT/dq
!
   pure function LaminarViscosityDeriv(Q) result(dMu_dQ)
      implicit none
      real(kind=RP), intent(in) :: Q(NCONS)
      real(kind=RP)             :: dMu_dQ(NCONS)
      real(kind=RP)             :: tildeT

      tildeT = Temperature(Q) * TemperatureReNormalization_Sutherland
      dMu_dQ = dimensionless % mu * TemperatureReNormalization_Sutherland                          &
             * (1._RP + S_div_TRef_Sutherland) / (tildeT + S_div_TRef_Sutherland) * sqrt(tildeT) &
             * (1.5_RP - tildeT / (tildeT + S_div_TRef_Sutherland)) * TemperatureDeriv(Q)

   end function LaminarViscosityDeriv
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------------------------------------------------
!  AddWallModelBlocks:
!     Adds the wall-model term, dF*/dQwm (BCJacobians % dFwm_dQ), to the Jacobian. As for any face
!     flux, the flux at the wall face node (i,j) enters the equations of the nodes of the wall
!     element on the line normal to the wall through it (weights b of the wall side), and Qwm at
!     node (i,j) of the opposite face is the trace of an element there (weights v), which is
!        * the next element off the wall (lumped = .false.): exact term, off-diagonal block;
!        * the wall element itself (lumped = .true.): approximate term, diagonal block.
!     The face node (i,j) of the opposite face is the same as in the time derivative (face frame);
!     it is passed to the frame of the element with leftIndexes2Right if the element is on its
!     right side. Only conforming opposite faces (no projection) are supported.
!  -----------------------------------------------------------------------------------------------
   subroutine AddWallModelBlocks(mesh, Matrix, lumped)
      use WallFunctionConnectivity, only: wallFaceID, wallFaceOppositeID, wallSideID
      use PartitionedMeshClass    , only: mpi_partition
      implicit none
      type(HexMesh)  , intent(in)    :: mesh
      class(Matrix_t), intent(inout) :: Matrix
      logical        , intent(in)    :: lumped
      !--------------------------------------------
      integer       :: k, fIDw, fIDo, sideN, sideC, elSideW, elSideC, elSideWo
      integer       :: normAxW, normAxC, normSideW, normSideC, tanAxW(2), tanAxC(2)
      integer       :: NW(NDIM), NC(NDIM), colGlobID
      integer       :: i, j, ii, jj, r1, r2, eq1, eq2
      integer       :: elIndR(NDIM), elIndC(NDIM), baseRow, baseCol
      real(kind=RP) :: MatEntries(NCONS,NCONS)
      logical, save :: warned = .false.
      !--------------------------------------------

      if ( .not. allocated(wallFaceID) ) return        ! No wall model

      do k = 1, size(wallFaceID)
         fIDw = wallFaceID(k)
         fIDo = wallFaceOppositeID(k)
         sideN = wallSideID(k)          ! Side of the opposite face where Qwm is taken (next element)
         if ( .not. allocated(BCJacobians(fIDw) % dFwm_dQ) ) cycle

         associate( fW => mesh % faces(fIDw), fO => mesh % faces(fIDo), &
                    eW => mesh % elements( mesh % faces(fIDw) % elementIDs(1) ) )
!
!        Rows: wall element, normal line through the wall face node
!        ----------------------------------------------------------
         elSideW = fW % elementSide(1)
         normAxW = normalAxis(elSideW)
         normSideW = merge(LEFT, RIGHT, normAxW < 0)
         normAxW = abs(normAxW)
         tanAxW  = axisMap(:,elSideW)
         NW      = eW % Nxyz
!
!        Columns: element on side sideC of the opposite face
!        ---------------------------------------------------
         elSideWo = fO % elementSide(other(sideN))     ! Side of the wall element on the opposite face
         if ( lumped ) then
            sideC     = other(sideN)
            colGlobID = eW % GlobID
            NC        = eW % Nxyz
         else
            sideC     = sideN
            colGlobID = eW % Connection(elSideWo) % globID
            if ( mpi_partition % global2localeID(colGlobID) == 0 ) cycle   ! neighbour on another rank: not assembled
            NC        = eW % Connection(elSideWo) % Nxyz
         end if

         if ( fO % projectionType(sideC) /= 0 ) then
            if ( .not. warned ) write(STD_OUT,'(A)') "WARNING: the wall-model Jacobian is only computed for "// &
                                                     "conforming faces (it is skipped on the others)"
            warned = .true.
            cycle
         end if

         elSideC = fO % elementSide(sideC)
         normAxC = normalAxis(elSideC)
         normSideC = merge(LEFT, RIGHT, normAxC < 0)
         normAxC = abs(normAxC)
         tanAxC  = axisMap(:,elSideC)

         do j = 0, fW % Nf(2) ; do i = 0, fW % Nf(1)
            if ( sideC == 1 ) then
               ii = i ; jj = j
            else
               call leftIndexes2Right(i, j, fO % NfRight(1), fO % NfRight(2), fO % rotation, ii, jj)
            end if

            do r1 = 0, NW(normAxW)
               elIndR(tanAxW(1)) = i
               elIndR(tanAxW(2)) = j
               elIndR(normAxW)   = r1
               baseRow = elIndR(1)*NCONS + elIndR(2)*NCONS*(NW(1)+1) + elIndR(3)*NCONS*(NW(1)+1)*(NW(2)+1)

               do r2 = 0, NC(normAxC)
                  elIndC(tanAxC(1)) = ii
                  elIndC(tanAxC(2)) = jj
                  elIndC(normAxC)   = r2
                  baseCol = elIndC(1)*NCONS + elIndC(2)*NCONS*(NC(1)+1) + elIndC(3)*NCONS*(NC(1)+1)*(NC(2)+1)

                  MatEntries = - BCJacobians(fIDw) % dFwm_dQ(:,:,i,j)                   &
                               * NodalStorage(NW(normAxW)) % b(r1, normSideW)            &
                               * NodalStorage(NC(normAxC)) % v(r2, normSideC)            &
                               * eW % geom % invJacobian(elIndR(1), elIndR(2), elIndR(3))

                  do eq2 = 1, NCONS ; do eq1 = IRHOU, IRHOW
                     if ( MatEntries(eq1,eq2) == 0.0_RP ) cycle
                     call Matrix % AddToBlockEntry(eW % GlobID, colGlobID, eq1 + baseRow, eq2 + baseCol, MatEntries(eq1,eq2))
                  end do            ; end do
               end do
            end do
         end do              ; end do

         end associate
      end do

   end subroutine AddWallModelBlocks
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------------------------------------------------
!  RiemannSolverJacobian:
!     This routine obtains the Jacobian of any Riemann Solver numerically.
!     Currently not used, but can be activated if one wants to use a Riemann Solver that has no
!     analytical Jacobian implemented
!  -----------------------------------------------------------------------------------------------
   subroutine RiemannSolverJacobian(QLeft, QRight, nHat, t1, t2, side, BCjac)
      implicit none
      !--------------------------------------------
      real(kind=RP), intent(in)       :: QLeft (NCONS)
      real(kind=RP), intent(in)       :: QRight(NCONS)
      real(kind=RP), intent(in)       :: nHat(3)
      real(kind=RP), intent(in)       :: t1(3)
      real(kind=RP), intent(in)       :: t2(3)
      integer      , intent(in)       :: side
      real(kind=RP), intent(out)      :: BCjac(NCONS,NCONS)
      !--------------------------------------------
      real(kind=RP) :: flux (NCONS)
      real(kind=RP) :: newQext (NCONS)
      real(kind=RP) :: q(NCONS), buffer
      real(kind=RP),parameter :: eps = 1.e-8_RP
      integer :: i
      !--------------------------------------------
      
      !call RiemannSolver (Qleft, QRight, nHat, t1, t2, flux)
      
      select case (side)
      case(LEFT)
         q = QLeft
         do i = 1, NCONS
            buffer = q(i)
            q(i) = q(i) + eps
            
            !call RiemannSolver (q, QRight, nHat, t1, t2, newQext)
            
            BCjac(:,i) = (newQext-flux)/eps
            
            q(i) = buffer
         end do
         
      case(RIGHT)
         q = QRight
         do i = 1, NCONS
            buffer = q(i)
            q(i) = q(i) + eps
            
            !call RiemannSolver (QLeft, q, nHat, t1, t2, newQext)
            
            BCjac(:,i) = (newQext-flux)/eps
            
            q(i) = buffer
         end do
      end select
   end subroutine RiemannSolverJacobian
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------
!  Local_SetDiagonalBlock:
!     Subroutine to set a diagonal block in the Jacobian
!  -----------------------------------------------------
   subroutine Local_SetDiagonalBlock(e, fF, fB, fO, fR, fT, fL, Matrix, IBM)
      use IBMClass
      implicit none
      !-------------------------------------------
      type(Element)     , intent(inout) :: e
      type(Face), target, intent(in)    :: fF, fB, fO, fR, fT, fL !< The six faces of the element
      class(Matrix_t)   , intent(inout) :: Matrix
      type(IBM_type),     intent(inout) :: IBM
      !-------------------------------------------
      real(kind=RP) :: MatEntries(NCONS,NCONS)
      real(kind=RP) :: dFdQ      (NCONS,NCONS,NDIM,0:e%Nxyz(1),0:e%Nxyz(2),0:e%Nxyz(3))
      integer :: i, j             ! Matrix indices
      integer :: r                ! Additional index for counting
      integer :: i1, j1, k1, eq1  ! variable counters for row
      integer :: i2, j2, k2, eq2  ! variable counters for column
      integer :: i12, j12, k12    ! variable counters when (row index) = (column index)
      integer :: baseRow, baseCol ! Position of NCONS by NCONS miniblock of Jacobian
      integer :: nXi, nEta        ! Number of nodes in every direction
      integer :: EtaSpa, ZetaSpa  ! Spacing for these two coordinate directions
      integer :: Deltas           ! A variable to know if enough deltas are zero, in which case this is a zero entry of the matrix..
      integer :: sideF
      integer :: sideB
      integer :: sideO
      integer :: sideR
      integer :: sideT
      integer :: sideL
      real(kind=RP), dimension(:,:,:,:)      , pointer :: dfdq_fr, dfdq_ba, dfdq_bo, dfdq_to, dfdq_le, dfdq_ri
      real(kind=RP), dimension(:,:,:,:,:)    , pointer :: dfdGradQ_fr, dfdGradQ_ba, dfdGradQ_bo, dfdGradQ_to, dfdGradQ_ri, dfdGradQ_le
      real(kind=RP), dimension(:,:,:,:,:,:,:), pointer :: dF_dgradQ
      real(kind=RP) :: nF( NDIM, 0:e % Nxyz(1), 0:e % Nxyz(3) )   ! Normal vecs for FRONT  face
      real(kind=RP) :: nB( NDIM, 0:e % Nxyz(1), 0:e % Nxyz(3) )   ! Normal vecs for BACK   face
      real(kind=RP) :: nO( NDIM, 0:e % Nxyz(1), 0:e % Nxyz(2) )   ! Normal vecs for BOTTOM face
      real(kind=RP) :: nR( NDIM, 0:e % Nxyz(2), 0:e % Nxyz(3) )   ! Normal vecs for RIGHT  face
      real(kind=RP) :: nT( NDIM, 0:e % Nxyz(1), 0:e % Nxyz(2) )   ! Normal vecs for TOP    face
      real(kind=RP) :: nL( NDIM, 0:e % Nxyz(2), 0:e % Nxyz(3) )   ! Normal vecs for LEFT   face
      real(kind=RP) :: xiAux  (NCONS,NCONS,4)
      logical                    :: isSplit
      real(kind=RP), allocatable :: dFdQinv(:,:,:,:,:,:)                  ! inviscid part of dFdQ (split form)
      real(kind=RP), allocatable :: SJx(:,:,:,:,:,:), SJy(:,:,:,:,:,:), SJz(:,:,:,:,:,:) ! split-form volume Jacobians
      real(kind=RP) :: etaAux (NCONS,NCONS,4)
      real(kind=RP) :: zetaAux(NCONS,NCONS,4)
      real(kind=RP), pointer :: Gvec_xi(:,:,:), Gvec_eta (:,:,:), Gvec_zeta(:,:,:)
      real(kind=RP) :: dqHat_dqp ! Derivative of solution numerical flux, qHat, with respect to q⁺ (viscous method)
      real(kind=RP) :: dqHat_dqm ! Derivative of solution numerical flux, qHat, with respect to q⁻ (viscous method)
      real(kind=RP) :: temp
      real(kind=RP) :: Gsum(NCONS,NCONS,NDIM) ! ∇q-Jacobians acting on the ∇q at a node: volume flux and prolongation to the faces
      real(kind=RP) :: JacF( NCONS,NCONS, 0:e % Nxyz(1), 0:e % Nxyz(3) )   ! Jacobian for FRONT  face
      real(kind=RP) :: JacB( NCONS,NCONS, 0:e % Nxyz(1), 0:e % Nxyz(3) )   ! Jacobian for BACK   face
      real(kind=RP) :: JacO( NCONS,NCONS, 0:e % Nxyz(1), 0:e % Nxyz(2) )   ! Jacobian for BOTTOM face
      real(kind=RP) :: JacR( NCONS,NCONS, 0:e % Nxyz(2), 0:e % Nxyz(3) )   ! Jacobian for RIGHT  face
      real(kind=RP) :: JacT( NCONS,NCONS, 0:e % Nxyz(1), 0:e % Nxyz(2) )   ! Jacobian for TOP    face
      real(kind=RP) :: JacL( NCONS,NCONS, 0:e % Nxyz(2), 0:e % Nxyz(3) )   ! Jacobian for LEFT   face
      type(NodalStorage_t), pointer :: spAxi, spAeta, spAzeta
#if defined(SPALARTALMARAS)
      real(kind=RP) :: dSdGradQ(NCONS,NCONS,NDIM)
#endif
      
      optional :: IBM      
      
      !-------------------------------------------
      spAxi   => NodalStorage(e % Nxyz(1))
      spAeta  => NodalStorage(e % Nxyz(2))
      spAzeta => NodalStorage(e % Nxyz(3))
!
!     *******************
!     Initial definitions
!     *******************
!
      nXi   = e % Nxyz(1) + 1
      nEta  = e % Nxyz(2) + 1
      EtaSpa  = NCONS*nXi
      ZetaSpa = NCONS*nXi*nEta
      
!     TODO: Fill this only once in class constructor
!     ----------------------------------------------
      Identity = 0._RP
      do i=1, NCONS
         Identity(i,i) = 1._RP
      end do
      
      dF_dgradQ => e % storage % dF_dgradQ
      
      sideF = e % faceSide(EFRONT )
      sideB = e % faceSide(EBACK  )
      sideO = e % faceSide(EBOTTOM)
      sideR = e % faceSide(ERIGHT )
      sideT = e % faceSide(ETOP   )
      sideL = e % faceSide(ELEFT  )
      
!     Get normal vectors in element indexing
!     --------------------------------------      
      call AnJac_GetNormalVec(fF, sideF, nF)
      call AnJac_GetNormalVec(fB, sideB, nB)
      call AnJac_GetNormalVec(fO, sideO, nO)
      call AnJac_GetNormalVec(fR, sideR, nR)
      call AnJac_GetNormalVec(fT, sideT, nT)
      call AnJac_GetNormalVec(fL, sideL, nL)
      
!
!     *********************
!     Inviscid contribution
!     *********************
!
      call HyperbolicDiscretization % ComputeInnerFluxJacobian( e, dFdQ) 
!
!     Split form: the inviscid volume term is -sum_l sharpD(i,l) F#(Q_i,Q_l) instead of
!     hatD F(Q). Keep the inviscid dFdQ to remove it below and compute the split-form Jacobians.
      isSplit = .FALSE.
#if defined(SPALARTALMARAS)
      select type (HyperbolicDiscretization)
      type is (SplitDG_t)
         isSplit = .TRUE.
      end select
#endif
      if (isSplit) then
         allocate(dFdQinv, source = dFdQ)
         call SplitVolumeJacobian(e, SJx, SJy, SJz)
      end if
      if (flowIsNavierStokes) then
         call ViscousDiscretization % ComputeInnerFluxJacobian( e, dF_dgradQ, dFdQ)
         ! TODO: Read this from Viscous discretization
!        The local gradient is lifted with the jump (qHat - q), as in the solver: d(qHat - q)/dq
!        (qHat of the viscous scheme: BR1 and SIPG 1/2 and 1/2, IIPG 1 and 0, NIPG 3/2 and -1/2)
         call QHatDerivatives(dqHat_dqp, dqHat_dqm)
         dqHat_dqp = dqHat_dqp - 1.0_RP
         
         call AnJac_GetFaceJac(fF, sideF, JacF, dqHat_dqp, dqHat_dqm)
         call AnJac_GetFaceJac(fB, sideB, JacB, dqHat_dqp, dqHat_dqm)
         call AnJac_GetFaceJac(fO, sideO, JacO, dqHat_dqp, dqHat_dqm)
         call AnJac_GetFaceJac(fR, sideR, JacR, dqHat_dqp, dqHat_dqm)
         call AnJac_GetFaceJac(fT, sideT, JacT, dqHat_dqp, dqHat_dqm)
         call AnJac_GetFaceJac(fL, sideL, JacL, dqHat_dqp, dqHat_dqm)
!
!        BR1: on boundary faces q̂ is set by FlowGradVars (e.g. the wall values on walls)
!        --------------------------------------------------------------------------------
         if (isBR1) then
            if (fF % faceType == HMESH_BOUNDARY) call AnJac_GetFaceJacBR1Boundary(fF, JacF)
            if (fB % faceType == HMESH_BOUNDARY) call AnJac_GetFaceJacBR1Boundary(fB, JacB)
            if (fO % faceType == HMESH_BOUNDARY) call AnJac_GetFaceJacBR1Boundary(fO, JacO)
            if (fR % faceType == HMESH_BOUNDARY) call AnJac_GetFaceJacBR1Boundary(fR, JacR)
            if (fT % faceType == HMESH_BOUNDARY) call AnJac_GetFaceJacBR1Boundary(fT, JacT)
            if (fL % faceType == HMESH_BOUNDARY) call AnJac_GetFaceJacBR1Boundary(fL, JacL)
         end if

      end if
!
!     Pointers to the flux Jacobians with respect to q on the faces
!     -------------------------------------------------------------
      dfdq_fr(1:,1:,0:,0:) => fF % storage(sideF) % dFStar_dqEl(1:,1:,0:,0:,sideF)
      dfdq_ba(1:,1:,0:,0:) => fB % storage(sideB) % dFStar_dqEl(1:,1:,0:,0:,sideB)
      dfdq_bo(1:,1:,0:,0:) => fO % storage(sideO) % dFStar_dqEl(1:,1:,0:,0:,sideO)
      dfdq_to(1:,1:,0:,0:) => fT % storage(sideT) % dFStar_dqEl(1:,1:,0:,0:,sideT)
      dfdq_ri(1:,1:,0:,0:) => fR % storage(sideR) % dFStar_dqEl(1:,1:,0:,0:,sideR)
      dfdq_le(1:,1:,0:,0:) => fL % storage(sideL) % dFStar_dqEl(1:,1:,0:,0:,sideL)
      
!     Xi contribution (dj*dk)
!     -----------------------
      do k12 = 0, e % Nxyz(3) ; do j12 = 0, e % Nxyz(2) ; do i2 = 0, e % Nxyz(1) ; do i1 = 0, e % Nxyz(1)
         
         MatEntries = 0._RP
         
         MatEntries = MatEntries + &
                           (       dFdQ(:,:,1,i2,j12,k12) * spAXi   % hatD(i1,i2) &                           ! Volumetric contribution
                            -   dfdq_ri(:,:,j12,k12) * spAXi  % b(i1,RIGHT ) * spAXi  % v(i2,RIGHT )    & ! Face 4 Right
                            -   dfdq_le(:,:,j12,k12) * spAXi  % b(i1,LEFT  ) * spAXi  % v(i2,LEFT  )  )   ! Face 6 Left
         if (isSplit) MatEntries = MatEntries - dFdQinv(:,:,1,i2,j12,k12) * spAXi % hatD(i1,i2) + SJx(:,:,i1,i2,j12,k12)
                            
         MatEntries = MatEntries * e % geom % invJacobian(i1,j12,k12) ! Scale with Jacobian from mass matrix
            
         baseRow = i1*NCONS + j12*EtaSpa + k12*ZetaSpa
         baseCol = i2*NCONS + j12*EtaSpa + k12*ZetaSpa
         
         do eq2 = 1, NCONS ; do eq1 = 1, NCONS 
            i = eq1 + baseRow  ! row index (1-based)
            j = eq2 + baseCol  ! column index (1-based)
            
            call Matrix % AddToBlockEntry (e % GlobID, e % GlobID, i, j, MatEntries(eq1,eq2))  ! TODO: This can be improved by setting the whole matrix at once
            
         end do            ; end do
      end do                  ; end do                  ; end do                 ; end do
      
!     Eta contribution (di*dk)
!     ------------------------
      do k12 = 0, e % Nxyz(3) ; do j2 = 0, e % Nxyz(2) ; do j1 = 0, e % Nxyz(2) ; do i12 = 0, e % Nxyz(1)
         
         MatEntries = 0._RP
         
         MatEntries = MatEntries + &
                           (       dFdQ(:,:,2,i12,j2,k12) * spAEta  % hatD(j1,j2)                           & ! Volumetric contribution
                            -   dfdq_fr(:,:,i12,k12) * spAeta % b(j1,FRONT ) * spAeta % v(j2,FRONT )    & ! Face 1 Front
                            -   dfdq_ba(:,:,i12,k12) * spAeta % b(j1,BACK  ) * spAeta % v(j2,BACK  )  )   ! Face 2 Back
         if (isSplit) MatEntries = MatEntries - dFdQinv(:,:,2,i12,j2,k12) * spAEta % hatD(j1,j2) + SJy(:,:,j1,j2,i12,k12)
                            
         MatEntries = MatEntries * e % geom % invJacobian(i12,j1,k12) ! Scale with Jacobian from mass matrix
            
         baseRow = i12*NCONS + j1*EtaSpa + k12*ZetaSpa
         baseCol = i12*NCONS + j2*EtaSpa + k12*ZetaSpa
         
         do eq2 = 1, NCONS ; do eq1 = 1, NCONS 
            i = eq1 + baseRow  ! row index (1-based)
            j = eq2 + baseCol  ! column index (1-based)
            
            call Matrix % AddToBlockEntry (e % GlobID, e % GlobID, i, j, MatEntries(eq1,eq2))
            
         end do            ; end do
      end do                  ; end do                  ; end do                 ; end do
      
!     Zeta contribution (di*dj)
!     -------------------------
      do k2 = 0, e % Nxyz(3)  ; do k1 = 0, e % Nxyz(3)   ; do j12 = 0, e % Nxyz(2)  ; do i12 = 0, e % Nxyz(1)
         
         MatEntries = 0._RP
         
         MatEntries = MatEntries + &
                           (       dFdQ(:,:,3,i12,j12,k2) * spAZeta % hatD(k1,k2)                           & ! Volumetric contribution
                            -   dfdq_bo(:,:,i12,j12) * spAZeta% b(k1,BOTTOM) * spAZeta% v(k2,BOTTOM)    & ! Face 3 Bottom
                            -   dfdq_to(:,:,i12,j12) * spAZeta% b(k1,TOP   ) * spAZeta% v(k2,TOP   )  )   ! Face 5 Top
         if (isSplit) MatEntries = MatEntries - dFdQinv(:,:,3,i12,j12,k2) * spAZeta % hatD(k1,k2) + SJz(:,:,k1,k2,i12,j12)
         
         MatEntries = MatEntries * e % geom % invJacobian(i12,j12,k1) ! Scale with Jacobian from mass matrix
            
         baseRow = i12*NCONS + j12*EtaSpa + k1*ZetaSpa
         baseCol = i12*NCONS + j12*EtaSpa + k2*ZetaSpa
         
         do eq2 = 1, NCONS ; do eq1 = 1, NCONS 
            i = eq1 + baseRow  ! row index (1-based)
            j = eq2 + baseCol  ! column index (1-based)
            
            call Matrix % AddToBlockEntry (e % GlobID, e % GlobID, i, j, MatEntries(eq1,eq2))
            
         end do            ; end do
      end do                  ; end do                   ; end do                   ; end do
      nullify (dfdq_fr, dfdq_ba, dfdq_bo, dfdq_to, dfdq_le, dfdq_ri)
      
!
!     ********************
!     Viscous contribution
!     ********************
!      
      if (flowIsNavierStokes) then
!
!        Pointers to the flux Jacobians with respect to grad(q) on the faces
!        -------------------------------------------------------------------
         dfdGradQ_fr(1:,1:,1:,0:,0:) => fF % Storage(sideF) % dFv_dGradQEl(1:,1:,1:,0:,0:,sideF)
         dfdGradQ_ba(1:,1:,1:,0:,0:) => fB % Storage(sideB) % dFv_dGradQEl(1:,1:,1:,0:,0:,sideB)
         dfdGradQ_bo(1:,1:,1:,0:,0:) => fO % Storage(sideO) % dFv_dGradQEl(1:,1:,1:,0:,0:,sideO)
         dfdGradQ_to(1:,1:,1:,0:,0:) => fT % Storage(sideT) % dFv_dGradQEl(1:,1:,1:,0:,0:,sideT)
         dfdGradQ_ri(1:,1:,1:,0:,0:) => fR % Storage(sideR) % dFv_dGradQEl(1:,1:,1:,0:,0:,sideR)
         dfdGradQ_le(1:,1:,1:,0:,0:) => fL % Storage(sideL) % dFv_dGradQEl(1:,1:,1:,0:,0:,sideL)

!
!        (dj*dk) contribution
!        ********************
         do k12 = 0, e % Nxyz(3) ; do j12 = 0, e % Nxyz(2) ; do i2 = 0, e % Nxyz(1) ; do i1 = 0, e % Nxyz(1)
            MatEntries = 0._RP
            
!           Get Xi auxiliary terms
!           ---------------------
            xiAux   = 0._RP
            
            do r=0, e % Nxyz(1)
               
               temp = spAxi   % hatD(i1,r) * e % geom % invJacobian(r,j12,k12)
               
               Gvec_xi   => dF_dgradQ(:,:,:,1,r,j12,k12)
               
               xiAux(:,:,4)   = xiAux(:,:,4)   + temp *  ( spAXi   % b(r,LEFT  ) * spAXi   % v(i2,LEFT  ) * matmul( dot_product( Gvec_xi  , nL(:,j12,k12) ) , JacL(:,:,j12,k12) ) &
                                                          +spAXi   % b(r,RIGHT ) * spAXi   % v(i2,RIGHT ) * matmul( dot_product( Gvec_xi  , nR(:,j12,k12) ) , JacR(:,:,j12,k12) ) )
!              ∇q at r as in the solver: strong derivative D(r,i2) with the metrics at r, used by the volume flux and by the
!              face fluxes (prolongation). The minus sign: the strong-form D replaces the weak-form hatD(r,i2) of the bracket
               Gsum = - spAxi % hatD(i1,r) * Gvec_xi &
                    + spAxi % b(i1,LEFT) * spAxi % v(r,LEFT) * dfdGradQ_le(:,:,:,j12,k12) &
                    + spAxi % b(i1,RIGHT) * spAxi % v(r,RIGHT) * dfdGradQ_ri(:,:,:,j12,k12)
               xiAux(:,:,1) = xiAux(:,:,1) + spAxi % D(r,i2) * e % geom % invJacobian(r,j12,k12) * dot_product( Gsum, e % geom % jGradXi(:,r,j12,k12) )
            end do
            
!
!           Compute contributions to the Xi-component of the flux
!           -----------------------------------------------------
            MatEntries =  MatEntries &
                  +  xiAux(:,:,1) - xiAux(:,:,4)   ! xi-gradient to the xi-component of the volume and face fluxes
            
            MatEntries = MatEntries * e % geom % invJacobian(i1,j12,k12) ! Scale with Jacobian from mass matrix
            
            baseRow = i1*NCONS + j12*EtaSpa + k12*ZetaSpa
            baseCol = i2*NCONS + j12*EtaSpa + k12*ZetaSpa
            
            !-------------------------------------
            do eq2 = 1, NCONS ; do eq1 = 1, NCONS 
               i = eq1 + baseRow  ! row index (1-based)
               j = eq2 + baseCol  ! column index (1-based)
               
               call Matrix % AddToBlockEntry (e % GlobID, e % GlobID, i, j, MatEntries(eq1,eq2))
               
            end do            ; end do
            !-------------------------------------
         end do                  ; end do                  ; end do                 ; end do
!
!        (di*dk) contribution
!        ********************
         do k12 = 0, e % Nxyz(3) ; do j2 = 0, e % Nxyz(2) ; do j1 = 0, e % Nxyz(2) ; do i12 = 0, e % Nxyz(1)
            MatEntries = 0._RP
            
!           Get Eta auxiliary terms
!           ----------------------
            etaAux   = 0._RP
            
            do r=0, e % Nxyz(2)
               
               temp = spAEta  % hatD(j1,r) * e % geom % invJacobian(i12,r,k12)
               
               Gvec_eta  => dF_dgradQ(:,:,:,2,i12,r,k12)
               
               etaAux(:,:,4)  = etaAux(:,:,4)  + temp * ( spAEta  % b(r,FRONT ) * spAEta  % v(j2,FRONT ) * matmul( dot_product( Gvec_eta , nF(:,i12,k12) ), JacF(:,:,i12,k12)) &
                                                         +spAEta  % b(r,BACK  ) * spAEta  % v(j2,BACK  ) * matmul( dot_product( Gvec_eta , nB(:,i12,k12) ), JacB(:,:,i12,k12)) )
!              ∇q at r as in the solver: strong derivative D(r,i2) with the metrics at r, used by the volume flux and by the
!              face fluxes (prolongation). The minus sign: the strong-form D replaces the weak-form hatD(r,i2) of the bracket
               Gsum = - spAEta % hatD(j1,r) * Gvec_eta &
                    + spAEta % b(j1,FRONT) * spAEta % v(r,FRONT) * dfdGradQ_fr(:,:,:,i12,k12) &
                    + spAEta % b(j1,BACK) * spAEta % v(r,BACK) * dfdGradQ_ba(:,:,:,i12,k12)
               etaAux(:,:,1) = etaAux(:,:,1) + spAEta % D(r,j2) * e % geom % invJacobian(i12,r,k12) * dot_product( Gsum, e % geom % jGradEta(:,i12,r,k12) )
            end do
!
!           Compute contributions to the Eta-component of the flux
!           ------------------------------------------------------
            MatEntries =  MatEntries &
                  + etaAux(:,:,1) - etaAux(:,:,4)   ! eta-gradient to the eta-component of the volume and face fluxes
            
            MatEntries = MatEntries * e % geom % invJacobian(i12,j1,k12) ! Scale with Jacobian from mass matrix
            
            baseRow = i12*NCONS + j1*EtaSpa + k12*ZetaSpa
            baseCol = i12*NCONS + j2*EtaSpa + k12*ZetaSpa
            
            !-------------------------------------
            do eq2 = 1, NCONS ; do eq1 = 1, NCONS 
               i = eq1 + baseRow  ! row index (1-based)
               j = eq2 + baseCol  ! column index (1-based)
               
               call Matrix % AddToBlockEntry (e % GlobID, e % GlobID, i, j, MatEntries(eq1,eq2))
               
            end do            ; end do
            !-------------------------------------
         end do                  ; end do                  ; end do                 ; end do
!
!        (di*dj) contribution
!        ********************
         do k2 = 0, e % Nxyz(3)  ; do k1 = 0, e % Nxyz(3)   ; do j12 = 0, e % Nxyz(2)  ; do i12 = 0, e % Nxyz(1)
            MatEntries = 0._RP
            
!           Get Zeta auxiliary terms
!           -----------------------
            zetaAux   = 0._RP
                  
            do r=0, e % Nxyz(3)
               
               temp = spAZeta % hatD(k1,r) * e % geom % invJacobian(i12,j12,r)
               
               Gvec_zeta => dF_dgradQ(:,:,:,3,i12,j12,r)
               
               zetaAux(:,:,4) = zetaAux(:,:,4) + temp * ( spAZeta % b(r,BOTTOM) * spAZeta % v(k2,BOTTOM) * matmul( dot_product( Gvec_zeta, nO(:,i12,j12) ), JacO(:,:,i12,j12)) &
                                                         +spAZeta % b(r,TOP   ) * spAZeta % v(k2,TOP   ) * matmul( dot_product( Gvec_zeta, nT(:,i12,j12) ), JacT(:,:,i12,j12)) )
!              ∇q at r as in the solver: strong derivative D(r,i2) with the metrics at r, used by the volume flux and by the
!              face fluxes (prolongation). The minus sign: the strong-form D replaces the weak-form hatD(r,i2) of the bracket
               Gsum = - spAZeta % hatD(k1,r) * Gvec_zeta &
                    + spAZeta % b(k1,BOTTOM) * spAZeta % v(r,BOTTOM) * dfdGradQ_bo(:,:,:,i12,j12) &
                    + spAZeta % b(k1,TOP) * spAZeta % v(r,TOP) * dfdGradQ_to(:,:,:,i12,j12)
               zetaAux(:,:,1) = zetaAux(:,:,1) + spAZeta % D(r,k2) * e % geom % invJacobian(i12,j12,r) * dot_product( Gsum, e % geom % jGradZeta(:,i12,j12,r) )
            end do
!
!           Compute contributions to the Zeta-component of the flux
!           -------------------------------------------------------
            MatEntries = MatEntries &
                  + zetaAux(:,:,1) - zetaAux(:,:,4)   ! zeta-gradient to the zeta-component of the volume and face fluxes
            
            MatEntries = MatEntries * e % geom % invJacobian(i12,j12,k1) ! Scale with Jacobian from mass matrix
            
            baseRow = i12*NCONS + j12*EtaSpa + k1*ZetaSpa
            baseCol = i12*NCONS + j12*EtaSpa + k2*ZetaSpa
            
            !-------------------------------------
            do eq2 = 1, NCONS ; do eq1 = 1, NCONS 
               i = eq1 + baseRow  ! row index (1-based)
               j = eq2 + baseCol  ! column index (1-based)
               
               call Matrix % AddToBlockEntry (e % GlobID, e % GlobID, i, j, MatEntries(eq1,eq2))
               
            end do            ; end do
            !-------------------------------------
         end do                  ; end do                   ; end do                   ; end do
!
!        (di) contribution
!        *****************
         do k2 = 0, e % Nxyz(3) ; do k1 = 0, e % Nxyz(3)
            do j2 = 0, e % Nxyz(2) ; do j1 = 0, e % Nxyz(2)
               do i12 = 0, e % Nxyz(1)
                  MatEntries = 0._RP
                  
                  Gvec_eta  => dF_dgradQ(:,:,:,2,i12,j2,k1)
                  Gvec_zeta => dF_dgradQ(:,:,:,3,i12,j1,k2)
                  
!
!                 Contributions to the Eta-component of the flux
!                 **********************************************
                  MatEntries = MatEntries &
!
!                    Volumetric contribution: zeta-gradient to eta-component of the flux
!                    -------------------------------------------------------------------
                        + spAEta  % hatD(j1,j2) * e % geom % invJacobian(i12,j2,k1) *                                                  &
                           ( - spAZeta % D(k1,k2) * dot_product( Gvec_eta , e % geom % jGradZeta(:,i12,j2,k1) )                      &
                            - (  spAZeta % b(k1,BOTTOM) * spAZeta % v(k2,BOTTOM) * matmul ( dot_product( Gvec_eta , nO(:,i12,j2) ), JacO(:,:,i12,j2) ) &
                               + spAZeta % b(k1,TOP   ) * spAZeta % v(k2,TOP   ) * matmul ( dot_product( Gvec_eta , nT(:,i12,j2) ), JacT(:,:,i12,j2) ) &
                              )                                                                                                  &
                           )                                                                                                              &
                        
                        +   dot_product( dfdGradQ_bo(:,:,:,i12,j1), e % geom % jGradEta (:,i12,j1,k2) ) * e % geom % invJacobian(i12,j1,k2) * spAZeta % b(k1,BOTTOM) * spAEta  % D(j1,j2) * spAZeta % v(k2,BOTTOM) & ! Bottom face outer surface integral
                        +   dot_product( dfdGradQ_to(:,:,:,i12,j1), e % geom % jGradEta (:,i12,j1,k2) ) * e % geom % invJacobian(i12,j1,k2) * spAZeta % b(k1,TOP   ) * spAeta  % D(j1,j2) * spAZeta % v(k2,TOP   )   ! Top face outer surface integral
!
!                 Contributions to the Zeta-component of the flux
!                 ***********************************************
                  MatEntries = MatEntries &
!
!                    Volumetric contribution: eta-gradient to zeta-component of the flux
!                    -------------------------------------------------------------------
                        + spAZeta % hatD(k1,k2) * e % geom % invJacobian(i12,j1,k2) *                                                  &
                           ( - spAEta  % D(j1,j2) * dot_product( Gvec_zeta, e % geom % jGradEta (:,i12,j1,k2) )                      &
                            - (  spAEta  % b(j1,FRONT ) * spAEta  % v(j2,FRONT ) * matmul( dot_product( Gvec_zeta, nF(:,i12,k2) ), JacF(:,:,i12,k2) ) &
                               + spAEta  % b(j1,BACK  ) * spAEta  % v(j2,BACK  ) * matmul( dot_product( Gvec_zeta, nB(:,i12,k2) ), JacB(:,:,i12,k2) ) &
                              )                                                                                                  &
                           )                                                                                                              &
                        
                        +   dot_product( dfdGradQ_fr(:,:,:,i12,k1), e % geom % jGradZeta(:,i12,j2,k1) ) * e % geom % invJacobian(i12,j2,k1) * spAEta  % b(j1,FRONT ) * spAZeta % D(k1,k2) * spAEta  % v(j2,FRONT ) & ! Front face outer surface integral
                        +   dot_product( dfdGradQ_ba(:,:,:,i12,k1), e % geom % jGradZeta(:,i12,j2,k1) ) * e % geom % invJacobian(i12,j2,k1) * spAEta  % b(j1,BACK  ) * spAZeta % D(k1,k2) * spAEta  % v(j2,BACK  )   ! Back face outer surface integral
               
               
                  MatEntries = MatEntries * e % geom % invJacobian(i12,j1,k1) ! Scale with Jacobian from mass matrix
                  
                  baseRow = i12*NCONS + j1*EtaSpa + k1*ZetaSpa
                  baseCol = i12*NCONS + j2*EtaSpa + k2*ZetaSpa
                  
                  !-------------------------------------
                  do eq2 = 1, NCONS ; do eq1 = 1, NCONS 
                     i = eq1 + baseRow  ! row index (1-based)
                     j = eq2 + baseCol  ! column index (1-based)
                     
                     call Matrix % AddToBlockEntry (e % GlobID, e % GlobID, i, j, MatEntries(eq1,eq2))
                     
                  end do            ; end do
                  !-------------------------------------
               end do
            end do                 ; end do
         end do                 ; end do
!
!        (dj) contribution
!        *****************
         do k2 = 0, e % Nxyz(3) ; do k1 = 0, e % Nxyz(3)
            do j12 = 0, e % Nxyz(2)
               do i2 = 0, e % Nxyz(1) ; do i1 = 0, e % Nxyz(1)
                  MatEntries = 0._RP
                  
                  Gvec_xi   => dF_dgradQ(:,:,:,1,i2,j12,k1)
                  Gvec_zeta => dF_dgradQ(:,:,:,3,i1,j12,k2)
               
!
!                 Contributions to the Xi-component of the flux
!                 *********************************************
                  MatEntries = MatEntries &
!
!                    Volumetric contribution: zeta-gradient to xi-component of the flux
!                    ------------------------------------------------------------------
                        + spAXi   % hatD(i1,i2) * e % geom % invJacobian(i2,j12,k1) *                                                  &
                           ( - spAZeta % D(k1,k2) * dot_product( Gvec_xi  , e % geom % jGradZeta(:,i2,j12,k1) )                      & 
                            - (  spAZeta % b(k1,BOTTOM) * spAZeta % v(k2,BOTTOM) * matmul( dot_product( Gvec_xi  , nO(:,i2,j12) ), JacO(:,:,i2,j12) ) &
                               + spAZeta % b(k1,TOP   ) * spAZeta % v(k2,TOP   ) * matmul( dot_product( Gvec_xi  , nT(:,i2,j12) ), JacT(:,:,i2,j12) ) &
                              )                                                                                                  &
                           )                                                                                                              &
                        
                        +   dot_product( dfdGradQ_bo(:,:,:,i1,j12), e % geom % jGradXi  (:,i1,j12,k2) ) * e % geom % invJacobian(i1,j12,k2) * spAZeta % b(k1,BOTTOM) * spAXi   % D(i1,i2) * spAZeta % v(k2,BOTTOM) & ! Bottom face outer surface integral
                        +   dot_product( dfdGradQ_to(:,:,:,i1,j12), e % geom % jGradXi  (:,i1,j12,k2) ) * e % geom % invJacobian(i1,j12,k2) * spAZeta % b(k1,TOP   ) * spAXi   % D(i1,i2) * spAZeta % v(k2,TOP   )   ! Top face outer surface integral
!
!                 Contributions to the Zeta-component of the flux
!                 ***********************************************
                  MatEntries = MatEntries &
!
!                    Volumetric contribution: xi-gradient to zeta-component of the flux
!                    ------------------------------------------------------------------
                        + spAZeta % hatD(k1,k2) * e % geom % invJacobian(i1,j12,k2) *                                                  &
                           ( - spAXi   % D(i1,i2) * dot_product( Gvec_zeta, e % geom % jGradXi  (:,i1,j12,k2) )                      &
                            - (  spAXi   % b(i1,LEFT  ) * spAXi   % v(i2,LEFT  ) * matmul( dot_product( Gvec_zeta, nL(:,j12,k2) ), JacL(:,:,j12,k2) ) &
                               + spAXi   % b(i1,RIGHT ) * spAXi   % v(i2,RIGHT ) * matmul( dot_product( Gvec_zeta, nR(:,j12,k2) ), JacR(:,:,j12,k2) ) &
                              )                                                                                                  &
                           )                                                                                                              &
                        
                        +   dot_product( dfdGradQ_ri(:,:,:,j12,k1), e % geom % jGradZeta(:,i2,j12,k1) ) * e % geom % invJacobian(i2,j12,k1) * spAXi   % b(i1,RIGHT ) * spAZeta % D(k1,k2) * spAXi   % v(i2,RIGHT ) & ! Right face outer surface integral
                        +   dot_product( dfdGradQ_le(:,:,:,j12,k1), e % geom % jGradZeta(:,i2,j12,k1) ) * e % geom % invJacobian(i2,j12,k1) * spAXi   % b(i1,LEFT  ) * spAZeta % D(k1,k2) * spAXi   % v(i2,LEFT  )   ! Left  face outer surface integral
               
               
                  MatEntries = MatEntries * e % geom % invJacobian(i1,j12,k1) ! Scale with Jacobian from mass matrix
                  
                  baseRow = i1*NCONS + j12*EtaSpa + k1*ZetaSpa
                  baseCol = i2*NCONS + j12*EtaSpa + k2*ZetaSpa
                  
                  !-------------------------------------
                  do eq2 = 1, NCONS ; do eq1 = 1, NCONS 
                     i = eq1 + baseRow  ! row index (1-based)
                     j = eq2 + baseCol  ! column index (1-based)
                     
                     call Matrix % AddToBlockEntry (e % GlobID, e % GlobID, i, j, MatEntries(eq1,eq2))
                     
                  end do            ; end do
                  !-------------------------------------
               end do                 ; end do
            end do
         end do                 ; end do
!
!        (dk) contribution
!        *****************
         do k12 = 0, e % Nxyz(3)
            do j2 = 0, e % Nxyz(2) ; do j1 = 0, e % Nxyz(2)
               do i2 = 0, e % Nxyz(1) ; do i1 = 0, e % Nxyz(1)
                  MatEntries = 0._RP
                  
                  Gvec_xi   => dF_dgradQ(:,:,:,1,i2,j1,k12)
                  Gvec_eta  => dF_dgradQ(:,:,:,2,i1,j2,k12)
!
!                 Contributions to the Xi-component of the flux
!                 *********************************************
                  MatEntries = MatEntries &
!
!                    Volumetric contribution: eta-gradient to xi-component of the flux
!                    ------------------------------------------------------------------
                        + spAXi   % hatD(i1,i2) * e % geom % invJacobian(i2,j1,k12) *                                                  &
                           ( - spAEta  % D(j1,j2) * dot_product( Gvec_xi  , e % geom % jGradEta (:,i2,j1,k12) )                      &
                            - (  spAEta  % b(j1,FRONT ) * spAEta  % v(j2,FRONT ) * matmul( dot_product( Gvec_xi  , nF(:,i2,k12) ), JacF(:,:,i2,k12) ) &
                               + spAEta  % b(j1,BACK  ) * spAEta  % v(j2,BACK  ) * matmul( dot_product( Gvec_xi  , nB(:,i2,k12) ), JacB(:,:,i2,k12) ) &
                              )                                                                                                  &
                           )                                                                                                              &
                           
                        +   dot_product( dfdGradQ_fr(:,:,:,i1,k12), e % geom % jGradXi  (:,i1,j2,k12) ) * e % geom % invJacobian(i1,j2,k12) * spAEta  % b(j1,FRONT ) * spAXi   % D(i1,i2) * spAEta  % v(j2,FRONT ) & ! Front face outer surface integral
                        +   dot_product( dfdGradQ_ba(:,:,:,i1,k12), e % geom % jGradXi  (:,i1,j2,k12) ) * e % geom % invJacobian(i1,j2,k12) * spAEta  % b(j1,BACK  ) * spAXi   % D(i1,i2) * spAEta  % v(j2,BACK  )   ! Back  face outer surface integral
!
!                 Contributions to the Eta-component of the flux
!                 **********************************************
                  MatEntries = MatEntries &
!
!                    Volumetric contribution: xi-gradient to eta-component of the flux
!                    -----------------------------------------------------------------
                        + spAEta  % hatD(j1,j2) * e % geom % invJacobian(i1,j2,k12) *                                                  &
                           ( - spAXi   % D(i1,i2) * dot_product( Gvec_eta , e % geom % jGradXi  (:,i1,j2,k12) )                      &
                            - (  spAXi   % b(i1,LEFT  ) * spAXi   % v(i2,LEFT  ) * matmul( dot_product( Gvec_eta , nL(:,j2,k12) ), JacL(:,:,j2,k12) ) &
                               + spAXi   % b(i1,RIGHT ) * spAXi   % v(i2,RIGHT ) * matmul( dot_product( Gvec_eta , nR(:,j2,k12) ), JacR(:,:,j2,k12) ) &
                              )                                                                                                  &
                           )                                                                                                              &
                        
                        +   dot_product( dfdGradQ_ri(:,:,:,j1,k12), e % geom % jGradEta (:,i2,j1,k12) ) * e % geom % invJacobian(i2,j1,k12) * spAXi   % b(i1,RIGHT ) * spAeta  % D(j1,j2) * spAXi   % v(i2,RIGHT ) & ! Right face outer surface integral
                        +   dot_product( dfdGradQ_le(:,:,:,j1,k12), e % geom % jGradEta (:,i2,j1,k12) ) * e % geom % invJacobian(i2,j1,k12) * spAXi   % b(i1,LEFT  ) * spAeta  % D(j1,j2) * spAXi   % v(i2,LEFT  )   ! Left face outer surface integral
               
                  MatEntries = MatEntries * e % geom % invJacobian(i1,j1,k12) ! Scale with Jacobian from mass matrix
                  
                  baseRow = i1*NCONS + j1*EtaSpa + k12*ZetaSpa
                  baseCol = i2*NCONS + j2*EtaSpa + k12*ZetaSpa
                  
                  !-------------------------------------
                  do eq2 = 1, NCONS ; do eq1 = 1, NCONS 
                     i = eq1 + baseRow  ! row index (1-based)
                     j = eq2 + baseCol  ! column index (1-based)
                     
                     call Matrix % AddToBlockEntry (e % GlobID, e % GlobID, i, j, MatEntries(eq1,eq2))
                     
                  end do            ; end do
                  !-------------------------------------
               end do                 ; end do
            end do                 ; end do
         end do
            
         nullify (dfdGradQ_fr, dfdGradQ_ba, dfdGradQ_bo, dfdGradQ_to, dfdGradQ_ri, dfdGradQ_le )
      end if
      
#if defined(SPALARTALMARAS)
!
!     Spalart-Allmaras source term (QDot = ... + S, without the mapping Jacobian)
!     ---------------------------------------------------------------------------
!        * dS/dQ at constant ∇Q: pointwise.
!        * dS/d∇Q · d∇Q/dQ (full mode only): the gradient at node r depends on the nodes of
!          the three lines through r. The gradients are computed in strong form
!          (HexElement_ComputeLocalGradient) plus the lifting of (qHat - q) (IP), so
!             d(∇Q)(r)/dQ(i2) = invJ(r) [ D(r,i2) Ja^ξ(r) + Σ_{faces ξ=±1} b(r,f) v(i2,f) n_f (dqHat/dQ_f - I) ]
!          and the same along η and ζ, with dqHat/dQ in Jac[FBORTL] (which includes the BC
!          Jacobian on boundaries). This term matters near walls, where the source depends
!          strongly on the vorticity (S̃ and r).
      if ( SASourceJacMode /= SA_SOURCE_JAC_NONE ) then
         do k12 = 0, e % Nxyz(3) ; do j12 = 0, e % Nxyz(2) ; do i12 = 0, e % Nxyz(1)
            call SAmodel % ComputeSourceJacobian(e % storage % Q  (:,i12,j12,k12), &
                                                 e % storage % U_x(:,i12,j12,k12), &
                                                 e % storage % U_y(:,i12,j12,k12), &
                                                 e % storage % U_z(:,i12,j12,k12), &
                                                 e % geom % dWall(i12,j12,k12), SASourceJacMode, MatEntries, dSdGradQ)

            baseRow = i12*NCONS + j12*EtaSpa + k12*ZetaSpa
            baseCol = baseRow

            do eq2 = 1, NCONS ; do eq1 = 1, NCONS
               if ( MatEntries(eq1,eq2) == 0.0_RP ) cycle
               call Matrix % AddToBlockEntry (e % GlobID, e % GlobID, eq1 + baseRow, eq2 + baseCol, MatEntries(eq1,eq2))
            end do            ; end do

            if ( (SASourceJacMode /= SA_SOURCE_JAC_FULL) .or. (.not. flowIsNavierStokes) ) cycle
!
!           ξ line
!           ------
            do i2 = 0, e % Nxyz(1)
               MatEntries = spAXi % D(i12,i2) * GradContraction(dSdGradQ, e % geom % jGradXi(:,i12,j12,k12)) &
                          + spAXi % b(i12,LEFT ) * spAXi % v(i2,LEFT ) * matmul(GradContraction(dSdGradQ, nL(:,j12,k12)), JacL(:,:,j12,k12)) &
                          + spAXi % b(i12,RIGHT) * spAXi % v(i2,RIGHT) * matmul(GradContraction(dSdGradQ, nR(:,j12,k12)), JacR(:,:,j12,k12))
               call AddSourceGradEntries(i2*NCONS + j12*EtaSpa + k12*ZetaSpa)
            end do
!
!           η line
!           ------
            do j2 = 0, e % Nxyz(2)
               MatEntries = spAEta % D(j12,j2) * GradContraction(dSdGradQ, e % geom % jGradEta(:,i12,j12,k12)) &
                          + spAEta % b(j12,FRONT) * spAEta % v(j2,FRONT) * matmul(GradContraction(dSdGradQ, nF(:,i12,k12)), JacF(:,:,i12,k12)) &
                          + spAEta % b(j12,BACK ) * spAEta % v(j2,BACK ) * matmul(GradContraction(dSdGradQ, nB(:,i12,k12)), JacB(:,:,i12,k12))
               call AddSourceGradEntries(i12*NCONS + j2*EtaSpa + k12*ZetaSpa)
            end do
!
!           ζ line
!           ------
            do k2 = 0, e % Nxyz(3)
               MatEntries = spAZeta % D(k12,k2) * GradContraction(dSdGradQ, e % geom % jGradZeta(:,i12,j12,k12)) &
                          + spAZeta % b(k12,BOTTOM) * spAZeta % v(k2,BOTTOM) * matmul(GradContraction(dSdGradQ, nO(:,i12,j12)), JacO(:,:,i12,j12)) &
                          + spAZeta % b(k12,TOP   ) * spAZeta % v(k2,TOP   ) * matmul(GradContraction(dSdGradQ, nT(:,i12,j12)), JacT(:,:,i12,j12))
               call AddSourceGradEntries(i12*NCONS + j12*EtaSpa + k2*ZetaSpa)
            end do
         end do                  ; end do                  ; end do
      end if
#endif
!
!     adding IBM contributes
!     ---------------------- 
      if( present(IBM) .and. IBM% active ) then
         do k12 = 0, e% Nxyz(3); do j12 = 0, e% Nxyz(2) ; do i12 = 0, e% Nxyz(1)
            if( e% isInsideBody(i12,j12,k12) ) then
               associate( Q => e% storage% Q(:,i12,j12,k12) )
               call IBM% semiImplicitJacobian( e% GlobID, Q, MatEntries )

               baseRow = i12*NCONS + j12*EtaSpa + k12*ZetaSpa
               baseCol = i12*NCONS + j12*EtaSpa + k12*ZetaSpa
 
               ! IBM contributes affect only the diagonal of the block diag. matrix
               !-------------------------------------
               do eq2 = 1, NCONS ; do eq1 = 1, NCONS 
                  i = eq1 + baseRow  ! row index (1-based)
                  j = eq2 + baseCol  ! column index (1-based)
                  call Matrix % AddToBlockEntry (e % GlobID, e % GlobID, i, j, MatEntries(eq1,eq2))
               end do; end do

               end associate
            end if
         end do; end do; end do
      end if
      
      nullify(dF_dgradQ)
      nullify(spAxi,spAeta,spAzeta)
#if defined(SPALARTALMARAS)
   contains
      pure function GradContraction(dSdG, a) result(M)
!        Σ_d dS/d(∂Q/∂x_d) a_d
         implicit none
         real(kind=RP), intent(in) :: dSdG(NCONS,NCONS,NDIM), a(NDIM)
         real(kind=RP)             :: M(NCONS,NCONS)
         M = dSdG(:,:,1) * a(1) + dSdG(:,:,2) * a(2) + dSdG(:,:,3) * a(3)
      end function GradContraction

      subroutine AddSourceGradEntries(col0)
!        Adds row IRHOTHETA of MatEntries (scaled with invJ of the row node) to the block
         implicit none
         integer, intent(in) :: col0
         integer :: eqc
         do eqc = 1, NCONS
            if ( MatEntries(IRHOTHETA,eqc) == 0.0_RP ) cycle
            call Matrix % AddToBlockEntry (e % GlobID, e % GlobID, IRHOTHETA + baseRow, eqc + col0, &
                                           MatEntries(IRHOTHETA,eqc) * e % geom % invJacobian(i12,j12,k12))
         end do
      end subroutine AddSourceGradEntries
#endif
   end subroutine Local_SetDiagonalBlock
!
!///////////////////////////////////////////////////////////////////////////////////////
!
!  Jacobian of the split-form (two-point flux) volume term of an element,
!     R_i = - sum_l sharpD(i,l) F#(Q_i, Q_l)          (along each reference direction)
!     dR_i/dQ_m = - sharpD(i,m) dF#/dQR(Q_i,Q_m) - delta_im sum_l sharpD(i,l) dF#/dQL(Q_i,Q_l)
!  The derivatives of the two-point flux (TwoPointFlux_Selector, any "averaging") with respect
!  to its left and right states are computed with central differences.
!  SJx(:,:,i1,i2,j,k) = dR(i1,j,k)/dQ(i2,j,k), SJy(:,:,j1,j2,i,k), SJz(:,:,k1,k2,i,j).
!
   subroutine SplitVolumeJacobian(e, SJx, SJy, SJz)
      implicit none
      type(Element), intent(in) :: e
      real(kind=RP), allocatable, intent(out) :: SJx(:,:,:,:,:,:), SJy(:,:,:,:,:,:), SJz(:,:,:,:,:,:)
      integer       :: i, j, k, l, Nx, Ny, Nz
      real(kind=RP) :: dL(NCONS,NCONS), dR(NCONS,NCONS)
      Nx = e % Nxyz(1) ; Ny = e % Nxyz(2) ; Nz = e % Nxyz(3)
      allocate(SJx(NCONS,NCONS,0:Nx,0:Nx,0:Ny,0:Nz), SJy(NCONS,NCONS,0:Ny,0:Ny,0:Nx,0:Nz), &
               SJz(NCONS,NCONS,0:Nz,0:Nz,0:Nx,0:Ny))
      SJx = 0.0_RP ; SJy = 0.0_RP ; SJz = 0.0_RP
      do k = 0, Nz ; do j = 0, Ny ; do i = 0, Nx
         do l = 0, Nx
            call TwoPointFluxDerivs(e % storage % Q(:,i,j,k), e % storage % Q(:,l,j,k), &
                                    e % geom % jGradXi(:,i,j,k), e % geom % jGradXi(:,l,j,k), dL, dR)
            SJx(:,:,i,l,j,k) = SJx(:,:,i,l,j,k) - NodalStorage(Nx) % sharpD(i,l) * dR
            SJx(:,:,i,i,j,k) = SJx(:,:,i,i,j,k) - NodalStorage(Nx) % sharpD(i,l) * dL
         end do
         do l = 0, Ny
            call TwoPointFluxDerivs(e % storage % Q(:,i,j,k), e % storage % Q(:,i,l,k), &
                                    e % geom % jGradEta(:,i,j,k), e % geom % jGradEta(:,i,l,k), dL, dR)
            SJy(:,:,j,l,i,k) = SJy(:,:,j,l,i,k) - NodalStorage(Ny) % sharpD(j,l) * dR
            SJy(:,:,j,j,i,k) = SJy(:,:,j,j,i,k) - NodalStorage(Ny) % sharpD(j,l) * dL
         end do
         do l = 0, Nz
            call TwoPointFluxDerivs(e % storage % Q(:,i,j,k), e % storage % Q(:,i,j,l), &
                                    e % geom % jGradZeta(:,i,j,k), e % geom % jGradZeta(:,i,j,l), dL, dR)
            SJz(:,:,k,l,i,j) = SJz(:,:,k,l,i,j) - NodalStorage(Nz) % sharpD(k,l) * dR
            SJz(:,:,k,k,i,j) = SJz(:,:,k,k,i,j) - NodalStorage(Nz) % sharpD(k,l) * dL
         end do
      end do ; end do ; end do
   end subroutine SplitVolumeJacobian
!
   subroutine TwoPointFluxDerivs(QL, QR, JaL, JaR, dL, dR)
!     dF#/dQL and dF#/dQR (columns: derivative w.r.t. each conservative variable), central differences
      implicit none
      real(kind=RP), intent(in)  :: QL(NCONS), QR(NCONS), JaL(NDIM), JaR(NDIM)
      real(kind=RP), intent(out) :: dL(NCONS,NCONS), dR(NCONS,NCONS)
      real(kind=RP) :: Qp(NCONS), Qm(NCONS), Fp(NCONS), Fm(NCONS), h
      integer       :: c
#if defined(SPALARTALMARAS)
      do c = 1, NCONS
         h = 1.0e-5_RP * max(abs(QL(c)), abs(QR(c)), 1.0e-2_RP * abs(QL(IRHO)))
         Qp = QL ; Qp(c) = Qp(c) + h ; Qm = QL ; Qm(c) = Qm(c) - h
         call TwoPointFlux_Selector(Qp, QR, JaL, JaR, Fp)
         call TwoPointFlux_Selector(Qm, QR, JaL, JaR, Fm)
         dL(:,c) = (Fp - Fm) / (2.0_RP * h)
         Qp = QR ; Qp(c) = Qp(c) + h ; Qm = QR ; Qm(c) = Qm(c) - h
         call TwoPointFlux_Selector(QL, Qp, JaL, JaR, Fp)
         call TwoPointFlux_Selector(QL, Qm, JaL, JaR, Fm)
         dR(:,c) = (Fp - Fm) / (2.0_RP * h)
      end do
#else
      dL = 0.0_RP ; dR = 0.0_RP
      error stop 'Split-form analytical Jacobian is only implemented for NSSA'
#endif
   end subroutine TwoPointFluxDerivs
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------------------------------------------------
!  Local_GetOffDiagonalBlock:
!     Routine to compute the off-diagonal block that results of connecting e_plus with e_minus for 
!     the equations that correspond to e_plus and inserting it in the Matrix
!
!     -> Currently, this routine only works for p-conforming representations
!           TODO: Add routine for p-nonconforming representations (block computation is more expensive and delta cycling is ruled out)
!  -----------------------------------------------------------------------------------------------
   subroutine Local_GetOffDiagonalBlock(f,e_plus,e_minus,side,Matrix,gradXi_minus)
      implicit none
      !-arguments----------------------------------------------------------------------
      type(Face), target, intent(in)    :: f       !<  Face connecting elements
      type(Element)     , intent(in)    :: e_plus  !<  The off-diagonal block is the contribution to this element's equations
      type(Connectivity), intent(in)    :: e_minus !<  Element that connects with e_plus through "f"
      integer           , intent(in)    :: side    !<  side of face where e_plus is
      class(Matrix_t)   , intent(inout) :: Matrix  !<> Jacobian matrix
      real(kind=RP)     , intent(in)    :: gradXi_minus(:,:,0:,0:,0:) !<  ∇ξ_a of e⁻ at its nodes (NDIM, a, i,j,k) (only needed for viscous fluxes)
      !-local-variables----------------------------------------------------------------
      integer :: i, j                     ! Matrix indexes
      integer :: i1, j1, k1, eq1          ! variable counters
      integer :: i2, j2, k2, eq2          ! variable counters
      integer :: baseRow, baseCol         ! Position of NCONS by NCONS miniblock of Jacobian
      integer :: r                        ! Additional index for counting in the normal direction (only needed for viscous fluxes)
      integer :: nXi1, nEta1              ! Number of nodes in every direction
      integer :: EtaSpa1, ZetaSpa1        ! Spacing for these two coordinate directions
      integer :: nXi2, nEta2              ! Number of nodes in every direction
      integer :: EtaSpa2, ZetaSpa2        ! Spacing for these two coordinate directions
      integer :: elSide_plus              ! Element side where f is on e⁻
      integer :: elSide_minus             ! Element side where f is on e⁺
      integer :: elInd_plus(3)            ! Element indexes on e⁺
      integer :: elInd_minus(3)           ! Element indexes on e⁻
      integer :: normAx_plus              ! Normal axis to f on e⁺
      integer :: normAx_minus             ! Normal axis to f on e⁻
      integer :: tanAx_plus (2)           ! Tangent axes to f on e⁺
      integer :: tanAx_minus(2)           ! Tangent axes to f on e⁻
      integer :: normAxSide_plus          ! Side of the normal axis that is in contact with f on e⁺
      integer :: normAxSide_minus         ! Side of the normal axis that is in contact with f on e⁻
      integer :: faceInd_plus (2)         ! Face indexes on e⁺
      integer :: faceInd_minus(2)         ! Face indexes on e⁻
      integer :: NxyFace_plus (2)         ! Polynomial orders of face on element e⁺
      integer :: NxyFace_minus(2)         ! Polynomial orders of face on element e⁻ (only needed for viscous fluxes)
      integer :: faceInd_plus2minus(2)    ! Face indexes on e⁺ passed to the reference frame of e⁻
      integer :: faceInd_minus2plus(2)    ! Face indexes on e⁻ passed to the reference frame of e⁺ (only needed for viscous fluxes)
      integer :: Deltas                   ! Number of Kronecker deltas /= 0
      integer :: elInd_plus_norm(3)       ! Element indexes on e⁺, but the index in the normal direction has been replaced by a specified value "r"
      integer :: elInd_plus_tan1(3)       ! Element indexes on e⁺, but the index in the first tangent direction has been replaced by the index on e⁻ (in the reference frame of e⁺)
      integer :: elInd_plus_tan2(3)       ! Element indexes on e⁺, but the index in the second tangent direction has been replaced by the index on e⁻ (in the reference frame of e⁺)
      integer :: elInd_minus_aux(3)       ! Element indexes on e⁻ of a node where ∇q⁻ is taken (only needed for viscous fluxes)
      real(kind=RP) :: MatEntries(NCONS,NCONS)           ! Values of the matrix entries
      type(NodalStorage_t), target  :: spA_plus (3)      ! Nodal storage in the different directions for e_plus  - local copy
      type(NodalStorage_t), target  :: spA_minus(3)      ! Nodal storage in the different directions for e_minus - local copy
      type(NodalStorage_t), pointer :: spAnorm_plus      ! Nodal storage in the direction that is normal to the face for e⁺
      type(NodalStorage_t), pointer :: spAtan1_plus      ! Nodal storage in the tangent direction "1" to the face for e⁺ (only needed for viscous fluxes)
      type(NodalStorage_t), pointer :: spAtan2_plus      ! Nodal storage in the tangent direction "2" to the face for e⁺ (only needed for viscous fluxes)
      type(NodalStorage_t), pointer :: spAnorm_minus     ! Nodal storage in the direction that is normal to the face for e⁻
      type(NodalStorage_t), pointer :: spAtan1_minus     ! Nodal storage in the tangent direction "1" to the face for e⁻ (only needed for viscous fluxes)
      type(NodalStorage_t), pointer :: spAtan2_minus     ! Nodal storage in the tangent direction "2" to the face for e⁻ (only needed for viscous fluxes)
      real(kind=RP)       , pointer :: dfdq(:,:,:,:)     ! 
      real(kind=RP)       , pointer :: df_dGradQ_f(:,:,:,:,:)     ! Pointer to the Jacobian with respect to gradQ on face
      real(kind=RP)       , pointer :: df_dGradQ_e(:,:,:,:,:,:,:) ! Pointer to the Jacobian with respect to gradQ on face
      real(kind=RP) :: dtan1, dtan2             ! Kronecker deltas in the tangent directions
      real(kind=RP) :: dtan1_minus, dtan2_minus ! Kronecker deltas in the tangent directions in the reference frame of e⁻ (only needed for viscous fluxes)
      real(kind=RP) :: a_minus, a_plus_unused
      real(kind=RP) :: normAux(NCONS,NCONS)
      real(kind=RP), pointer :: Gvec_norm(:,:,:)       ! Auxiliary vector containing values of dFv_dgradQ in the direction normal to the face
      real(kind=RP), pointer :: Gvec_tan1(:,:,:)       ! Auxiliary vector containing values of dFv_dgradQ in the first tangent direction to the face
      real(kind=RP), pointer :: Gvec_tan2(:,:,:)       ! Auxiliary vector containing values of dFv_dgradQ in the second tangent direction to the face
      real(kind=RP), allocatable :: nHat(:,:,:)
#if defined(SPALARTALMARAS)
      real(kind=RP), allocatable :: nPlus(:,:,:)                 ! Normal vectors of f in the indexing of e⁺ (outward of e⁺)
      real(kind=RP) :: dSdQaux(NCONS,NCONS), dSdGradQ(NCONS,NCONS,NDIM), Grow(NCONS), coef
      integer       :: fi, fj, rm, ip(3), im(3), faceInd_p2m(2)
#endif
      !--------------------------------------------------------------------------------
!
!     ***********
!     Definitions
!     ***********
!
      call QHatDerivatives(a_plus_unused, a_minus)
      
      ! Entry spacing for element e⁺
      nXi1     = e_plus % Nxyz(1) + 1
      nEta1    = e_plus % Nxyz(2) + 1
      EtaSpa1  = NCONS*nXi1
      ZetaSpa1 = NCONS*nXi1*nEta1
      
      ! Entry spacing for element e⁻
      nXi2     = e_minus % Nxyz(1) + 1
      nEta2    = e_minus % Nxyz(2) + 1
      EtaSpa2  = NCONS*nXi2
      ZetaSpa2 = NCONS*nXi2*nEta2
      
      ! Element sides
      elSide_plus  = f % elementSide(side)
      elSide_minus = f % elementSide(other(side))
      
      ! Normal and tangent axes
      normAx_plus  = normalAxis (elSide_plus)
      normAx_minus = normalAxis (elSide_minus)
      tanAx_plus   = axisMap(:,f % elementSide(    side     ) )
      tanAx_minus  = axisMap(:,f % elementSide( other(side) ) )
      
      ! Side of axis where f is
      if (normAx_plus < 0) then
         normAxSide_plus = LEFT
      else
         normAxSide_plus = RIGHT
      end if
      normAx_plus = abs(normAx_plus)
      if (normAx_minus < 0) then
         normAxSide_minus = LEFT
      else
         normAxSide_minus = RIGHT
      end if
      normAx_minus = abs(normAx_minus)
      
      ! Nodal storage
      ! --------------------------------------
      ! TODO: Why this doesn't work since ifort ver. 19.1?
      ! --------------------------------------
      ! spA_plus  = NodalStorage(e_plus  % Nxyz)
      ! spA_minus = NodalStorage(e_minus % Nxyz)
      
      spA_plus(1)  = NodalStorage(e_plus  % Nxyz(1))
      spA_plus(2)  = NodalStorage(e_plus  % Nxyz(2))
      spA_plus(3)  = NodalStorage(e_plus  % Nxyz(3))
      spA_minus(1)  = NodalStorage(e_minus  % Nxyz(1))
      spA_minus(2)  = NodalStorage(e_minus  % Nxyz(2))
      spA_minus(3)  = NodalStorage(e_minus  % Nxyz(3))

      spAnorm_plus  => spA_plus( normAx_plus   )
      spAtan1_plus  => spA_plus( tanAx_plus(1) )
      spAtan2_plus  => spA_plus( tanAx_plus(2) )
      
      spAnorm_minus => spA_minus( normAx_minus   )
      spAtan1_minus => spA_minus( tanAx_minus(1) )
      spAtan2_minus => spA_minus( tanAx_minus(2) )
      
      ! Polynomial orders
      NxyFace_plus  = e_plus  % Nxyz ( tanAx_plus  )
      NxyFace_minus = e_minus % Nxyz ( tanAx_minus )
      
!     Get normal vectors in right element indexing (e⁻)
!     -------------------------------------------------
      allocate ( nHat(3,0:NxyFace_minus(1),0:NxyFace_minus(2)) )
      call AnJac_GetNormalVec(f, other(side), nHat)
      
!
!     *********************
!     Inviscid contribution
!     *********************
!
      
!
!     Pointers to the flux Jacobians with respect to q on the faces
!     -------------------------------------------------------------
      dfdq(1:,1:,0:,0:) => f % storage(side) % dFStar_dqEl(1:,1:,0:,0:,other(side))
      
      do k2 = 0, e_minus % Nxyz(3) ; do j2 = 0, e_minus % Nxyz(2) ; do i2 = 0, e_minus % Nxyz(1)
         do k1 = 0, e_plus % Nxyz(3) ; do j1 = 0, e_plus % Nxyz(2) ; do i1 = 0, e_plus % Nxyz(1) 
            
            elInd_plus  = [i1, j1, k1]
            elInd_minus = [i2, j2, k2]
            
            faceInd_plus  = elInd_plus ( tanAx_plus  )
            faceInd_minus = elInd_minus( tanAx_minus )
            
            call indexesOnOtherFace(faceInd_plus(1),faceInd_plus(2), NxyFace_plus(1),NxyFace_plus(2), f % rotation, side, faceInd_plus2minus(1),faceInd_plus2minus(2))
            
            ! "delta" cycling
            if ( any(faceInd_plus2minus /= faceInd_minus) ) cycle
            
            MatEntries = -    dfdq(:,:,faceInd_plus(1),faceInd_plus(2)) &
                            * spAnorm_plus  % b(elInd_plus ( normAx_plus  ), normAxSide_plus ) &
                            * spAnorm_minus % v(elInd_minus( normAx_minus ), normAxSide_minus )  & 
                            * e_plus % geom % invJacobian(i1,j1,k1)
            
            baseRow = i1*NCONS + j1*EtaSpa1 + k1*ZetaSpa1
            baseCol = i2*NCONS + j2*EtaSpa2 + k2*ZetaSpa2
            
            do eq2 = 1, NCONS ; do eq1 = 1, NCONS
               i = eq1 + baseRow ! row index (1-based)
               j = eq2 + baseCol ! column index (1-based)
               
               call Matrix % AddToBlockEntry (e_plus % globID, e_minus % globID, i, j, MatEntries(eq1,eq2))
            end do            ; end do
            
         end do                ; end do                ; end do
      end do                ; end do                ; end do
      nullify(dfdq)
!
!     ********************
!     Viscous contribution
!     ********************
!
      if (flowIsNavierStokes) then
!
!        Pointers to the flux Jacobians with respect to grad(q) on the faces
!        -------------------------------------------
         df_dGradQ_f(1:,1:,1:,0:,0:)    => f % Storage(side) % dFv_dGradQEl (1:,1:,1:,0:,0:, other(side) )
         df_dGradQ_e(1:,1:,1:,1:,0:,0:,0:) => e_plus % storage  % dF_dGradQ    (1:,1:,1:,1:,0:,0:,0:)
         do k2 = 0, e_minus % Nxyz(3) ; do j2 = 0, e_minus % Nxyz(2) ; do i2 = 0, e_minus % Nxyz(1)
            do k1 = 0, e_plus % Nxyz(3) ; do j1 = 0, e_plus % Nxyz(2) ; do i1 = 0, e_plus % Nxyz(1)
               
               elInd_plus  = [i1, j1, k1]
               elInd_minus = [i2, j2, k2]
               
               faceInd_plus  = elInd_plus ( tanAx_plus  )
               faceInd_minus = elInd_minus( tanAx_minus )
               
               call indexesOnOtherFace(faceInd_plus (1),faceInd_plus (2), NxyFace_plus (1),NxyFace_plus (2), f % rotation, side       , faceInd_plus2minus(1),faceInd_plus2minus(2))
               call indexesOnOtherFace(faceInd_minus(1),faceInd_minus(2), NxyFace_minus(1),NxyFace_minus(2), f % rotation, other(side), faceInd_minus2plus(1),faceInd_minus2plus(2))
               
               elInd_plus_tan1 = elInd_plus
               elInd_plus_tan1(tanAx_plus(1)) = faceInd_minus2plus(1)
               
               elInd_plus_tan2 = elInd_plus
               elInd_plus_tan2(tanAx_plus(2)) = faceInd_minus2plus(2)
               
!              Delta computation on "plus" side (used for delta cycling)
!              ---------------------------------------------------------
               Deltas = 0
               if ( faceInd_plus(1) == faceInd_minus2plus(1) ) then
                  dtan1 = 1._RP
                  Deltas = Deltas + 1
               else
                  dtan1 = 0._RP
               end if
               if ( faceInd_plus(2) == faceInd_minus2plus(2) ) then
                  dtan2 = 1._RP
                  Deltas = Deltas + 1
               else
                  dtan2 = 0._RP
               end if
               
               ! delta cycling
               if (Deltas < 1) cycle
               
!              Delta computation on "minus" side
!              ---------------------------------
               if ( faceInd_minus(1) == faceInd_plus2minus(1) ) then
                  dtan1_minus = 1._RP
               else
                  dtan1_minus = 0._RP
               end if
               if ( faceInd_minus(2) == faceInd_plus2minus(2) ) then
                  dtan2_minus = 1._RP
               else
                  dtan2_minus = 0._RP
               end if
               
!              Computation of the matrix entry
!              -------------------------------
               
!              Get NORMAL auxiliary term
!              ------------------------
               normAux = 0._RP
               if (dtan1*dtan2 > 0.5_RP) then
                  do r=0, e_plus  % Nxyz ( normAx_plus  )
                     
                     elInd_plus_norm = elInd_plus
                     elInd_plus_norm(normAx_plus) = r
                     
                     Gvec_norm => df_dGradQ_e(:,:,:,normAx_plus,elInd_plus_norm(1),elInd_plus_norm(2),elInd_plus_norm(3))
                     
                     normAux  = normAux  + &
                                e_plus % geom % invJacobian(elInd_plus_norm(1),elInd_plus_norm(2),elInd_plus_norm(3)) &
                              * spAnorm_plus  % hatD(elInd_plus ( normAx_plus  ),r) &
                              * spAnorm_plus  % b(r,normAxSide_plus ) &
                              * spAnorm_minus % v(elInd_minus( normAx_minus ),normAxSide_minus) &
                              * dot_product( Gvec_norm , nHat(:,faceInd_minus(1),faceInd_minus(2)) )
                  end do
                  normAux = normAux * a_minus
               end if
               
               Gvec_tan1 => df_dGradQ_e(:,:,:,tanAx_plus(1),elInd_plus_tan1(1),elInd_plus_tan1(2),elInd_plus_tan1(3))
               Gvec_tan2 => df_dGradQ_e(:,:,:,tanAx_plus(2),elInd_plus_tan2(1),elInd_plus_tan2(2),elInd_plus_tan2(3))
               
               MatEntries = 0._RP
!
!              Volumetric contribution (inner fluxes)
!              **************************************
!                    Normal direction:
               MatEntries = MatEntries + dtan1 * dtan2 * normAux
!                    Tangent direction 1:
               MatEntries = MatEntries + dtan2 * a_minus                                                           &
                     * e_plus % geom % invJacobian(elInd_plus_tan1(1),elInd_plus_tan1(2),elInd_plus_tan1(3))   &
                     * spAtan1_plus  % hatD(faceInd_plus(1),faceInd_minus2plus(1))                             &
                     * spAnorm_plus  % b(elInd_plus ( normAx_plus  ),normAxSide_plus )                         &
                     * spAnorm_minus % v(elInd_minus( normAx_minus ),normAxSide_minus)                         &
                     * dot_product( Gvec_tan1 , nHat(:,faceInd_minus(1),faceInd_minus(2)) ) 
!                    Tangent direction 2:
               MatEntries = MatEntries + dtan1 * a_minus                                                           &
                     * e_plus % geom % invJacobian(elInd_plus_tan2(1),elInd_plus_tan2(2),elInd_plus_tan2(3))   &
                     * spAtan2_plus  % hatD(faceInd_plus(2),faceInd_minus2plus(2))                             &
                     * spAnorm_plus  % b(elInd_plus ( normAx_plus  ),normAxSide_plus )                         &
                     * spAnorm_minus % v(elInd_minus( normAx_minus ),normAxSide_minus)                         &
                     * dot_product( Gvec_tan2, nHat(:,faceInd_minus(1),faceInd_minus(2)) )
!
!              Faces contribution (surface integrals from the outer equation) - PENALTY TERM IS BEING CONSIDERED IN THE INVISCID PART - TODO: Reorganize storage to put it explicitly in another place (needed for purely viscous equations)
!                 The tangent directions here are taken in the reference frame of e⁻
!              *********************************************************************
!
!
!              ∇q⁻ on the face is the prolongation of the ∇q⁻ of e⁻ (strong derivatives with the metrics of e⁻):
!              the Cartesian ∇q-Jacobian is contracted with ∇ξ⁻ (ξ = normal or tangent axis) at the node where ∇q⁻ is taken
!              Tangent directions: node faceInd_plus2minus on the face line through the column
               if ( dtan2_minus > 0.5_RP ) then
                  elInd_minus_aux = elInd_minus
                  elInd_minus_aux(tanAx_minus(1)) = faceInd_plus2minus(1)
                  MatEntries = MatEntries &
                      +   dot_product( df_dGradQ_f(:,:,:,faceInd_plus(1),faceInd_plus(2)), gradXi_minus(:,tanAx_minus(1),elInd_minus_aux(1),elInd_minus_aux(2),elInd_minus_aux(3)) ) &
                        * spAnorm_plus  % b   (elInd_plus ( normAx_plus  ), normAxSide_plus  )                             &
                        * spAtan1_minus % D   (faceInd_plus2minus(1),faceInd_minus(1))                                     &
                        * spAnorm_minus % v   (elInd_minus( normAx_minus ), normAxSide_minus )
               end if
               if ( dtan1_minus > 0.5_RP ) then
                  elInd_minus_aux = elInd_minus
                  elInd_minus_aux(tanAx_minus(2)) = faceInd_plus2minus(2)
                  MatEntries = MatEntries &
                      +   dot_product( df_dGradQ_f(:,:,:,faceInd_plus(1),faceInd_plus(2)), gradXi_minus(:,tanAx_minus(2),elInd_minus_aux(1),elInd_minus_aux(2),elInd_minus_aux(3)) ) &
                        * spAnorm_plus  % b   (elInd_plus ( normAx_plus  ), normAxSide_plus  )                             &
                        * spAtan2_minus % D   (faceInd_plus2minus(2),faceInd_minus(2))                                     &
                        * spAnorm_minus % v   (elInd_minus( normAx_minus ), normAxSide_minus )
               end if
!              Normal direction: nodes r on the normal line through the column
               if ( dtan1_minus*dtan2_minus > 0.5_RP ) then
                  do r = 0, e_minus % Nxyz ( normAx_minus )
                     elInd_minus_aux = elInd_minus
                     elInd_minus_aux(normAx_minus) = r
                     MatEntries = MatEntries &
                         +   dot_product( df_dGradQ_f(:,:,:,faceInd_plus(1),faceInd_plus(2)), gradXi_minus(:,normAx_minus,elInd_minus_aux(1),elInd_minus_aux(2),elInd_minus_aux(3)) ) &
                           * spAnorm_plus  % b   (elInd_plus ( normAx_plus  ), normAxSide_plus  )                          &
                           * spAnorm_minus % v   (r, normAxSide_minus ) * spAnorm_minus % D(r, elInd_minus( normAx_minus ))
                  end do
               end if
               
               MatEntries = MatEntries * e_plus % geom % invJacobian(i1,j1,k1) ! Scale with Jacobian from mass matrix
               
               baseRow = i1*NCONS + j1*EtaSpa1 + k1*ZetaSpa1
               baseCol = i2*NCONS + j2*EtaSpa2 + k2*ZetaSpa2
               
               do eq2 = 1, NCONS ; do eq1 = 1, NCONS 
                  i = eq1 + baseRow ! row index (1-based)
                  j = eq2 + baseCol ! column index (1-based)
               
                  call Matrix % AddToBlockEntry (e_plus % globID, e_minus % globID, i, j, MatEntries(eq1,eq2))
               end do            ; end do
               
            end do                ; end do                ; end do
         end do                ; end do                ; end do
         nullify(df_dGradQ_f)
         nullify(df_dGradQ_e)
      end if
#if defined(SPALARTALMARAS)
!
!     ******************************************************************************************
!     Spalart-Allmaras source term: dS/d∇Q · d∇Q/dQ⁻. The (lifted) gradient at the nodes of e⁺ on
!     the lines normal to f depends on Q⁻ through qHat (d qHat/dQ⁻ = a⁻ I), as in the viscous
!     volume term above; the diagonal-block counterpart is in Local_SetDiagonalBlock:
!        dS(p)/dQ⁻(m) = invJ(p) b(p,f) v(m,f) a⁻ Σ_d dS/d(∂Q/∂x_d)(p) n_d(f)
!     with n the outward normal of e⁺ scaled with the surface Jacobian.
!     ******************************************************************************************
!
      if ( flowIsNavierStokes .and. (SASourceJacMode == SA_SOURCE_JAC_FULL) ) then
         allocate ( nPlus(3,0:NxyFace_plus(1),0:NxyFace_plus(2)) )
         call AnJac_GetNormalVec(f, side, nPlus)
         do fj = 0, NxyFace_plus(2) ; do fi = 0, NxyFace_plus(1)
            call indexesOnOtherFace(fi, fj, NxyFace_plus(1), NxyFace_plus(2), f % rotation, side, faceInd_p2m(1), faceInd_p2m(2))
            do r = 0, e_plus % Nxyz(normAx_plus)
               ip(tanAx_plus(1)) = fi ; ip(tanAx_plus(2)) = fj ; ip(normAx_plus) = r
               coef = a_minus * spAnorm_plus % b(r, normAxSide_plus) * e_plus % geom % invJacobian(ip(1),ip(2),ip(3))
               if ( coef == 0.0_RP ) cycle
               call SAmodel % ComputeSourceJacobian(e_plus % storage % Q  (:,ip(1),ip(2),ip(3)), &
                                                    e_plus % storage % U_x(:,ip(1),ip(2),ip(3)), &
                                                    e_plus % storage % U_y(:,ip(1),ip(2),ip(3)), &
                                                    e_plus % storage % U_z(:,ip(1),ip(2),ip(3)), &
                                                    e_plus % geom % dWall(ip(1),ip(2),ip(3)), SASourceJacMode, dSdQaux, dSdGradQ)
               Grow = dSdGradQ(IRHOTHETA,:,1) * nPlus(1,fi,fj) + dSdGradQ(IRHOTHETA,:,2) * nPlus(2,fi,fj) &
                    + dSdGradQ(IRHOTHETA,:,3) * nPlus(3,fi,fj)
               baseRow = ip(1)*NCONS + ip(2)*EtaSpa1 + ip(3)*ZetaSpa1
               do rm = 0, e_minus % Nxyz(normAx_minus)
                  im(tanAx_minus(1)) = faceInd_p2m(1) ; im(tanAx_minus(2)) = faceInd_p2m(2) ; im(normAx_minus) = rm
                  baseCol = im(1)*NCONS + im(2)*EtaSpa2 + im(3)*ZetaSpa2
                  do eq2 = 1, NCONS
                     if ( Grow(eq2) == 0.0_RP ) cycle
                     call Matrix % AddToBlockEntry (e_plus % globID, e_minus % globID, IRHOTHETA + baseRow, eq2 + baseCol, &
                                                    coef * spAnorm_minus % v(rm, normAxSide_minus) * Grow(eq2))
                  end do
               end do
            end do
         end do ; end do
      end if
#endif
!
!     *********
!     Finish up
!     *********
!
      nullify(spAnorm_plus, spAtan1_plus, spAtan2_plus, spAnorm_minus, spAtan1_minus, spAtan2_minus)
      
   end subroutine Local_GetOffDiagonalBlock
   
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  ----------------------------------------------------------------------
!  AnJac_GetNormalVec: 
!  Get normal vector for element indexing and scale with surface Jacobian
!     (Only for p-conforming meshes)
!  ----------------------------------------------------------------------
   subroutine AnJac_GetNormalVec(f, faceSide, nEl)
      implicit none
      !-arguments-----------------------------------------------------
      type(Face)     , intent(in)    :: f
      integer        , intent(in)    :: faceSide
      real(kind=RP)  , intent(inout) :: nEl (:,0:,0:)
      !-local-variables-----------------------------------------------
      integer :: i,j, ii, jj
      !---------------------------------------------------------------
      
      select case (faceSide)
         case (LEFT)
            do j = 0, f % Nf(2)   ; do i = 0, f % Nf(1)
               nEl(:,i,j) = f % geom % normal(:,i,j) * f % geom % jacobian(i,j)
            end do                        ; end do
         case (RIGHT)
            do j = 0, f % Nf(2)   ; do i = 0, f % Nf(1)
               call leftIndexes2Right(i,j,f % Nf(1), f % Nf(2), f % rotation, ii, jj)
               
               nEl(1:NDIM,ii,jj) = - f % geom % normal (1:NDIM,i,j) * f % geom % jacobian(i,j)
            end do                        ; end do
      end select
      
   end subroutine AnJac_GetNormalVec  
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------------------------------------------------
!  ElementGradXi: contravariant vectors ∇ξ_a = Ja^a / J (a = 1, 2, 3) of element e at all its nodes
!  -----------------------------------------------------------------------------------------------
   subroutine ElementGradXi(e, gradXi)
      implicit none
      type(Element)             , intent(in)  :: e
      real(kind=RP), allocatable, intent(out) :: gradXi(:,:,:,:,:)
      integer :: i, j, k

      allocate(gradXi(NDIM,NDIM,0:e % Nxyz(1),0:e % Nxyz(2),0:e % Nxyz(3)))
      do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
         gradXi(:,1,i,j,k) = e % geom % jGradXi  (:,i,j,k) * e % geom % invJacobian(i,j,k)
         gradXi(:,2,i,j,k) = e % geom % jGradEta (:,i,j,k) * e % geom % invJacobian(i,j,k)
         gradXi(:,3,i,j,k) = e % geom % jGradZeta(:,i,j,k) * e % geom % invJacobian(i,j,k)
      end do                ; end do                ; end do
   end subroutine ElementGradXi
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------------------------------------------------
!  ExchangeNeighbourGradXi: on every MPI face, each process sends ElementGradXi of its element and
!  stores the one of the neighbor element in nbGradXi(fID). The MPI faces of a domain are ordered
!  in the same way in both processes. Only geometry and polynomial orders are involved.
!  -----------------------------------------------------------------------------------------------
   subroutine ExchangeNeighbourGradXi(mesh)
      implicit none
      type(HexMesh), intent(in) :: mesh
#ifdef _HAS_MPI_
      integer, parameter :: GRADXI_TAG = 1032
      integer :: domain, mpifID, fID, thisSide, eID, nb(3), nSend, nRecv, nReq, ierr
      integer :: req(2*MPI_Process % nProcs)
      real(kind=RP), allocatable :: gradXi(:,:,:,:,:)
      type(NbGradXi_t), allocatable :: sendBuf(:), recvBuf(:)   ! v(:,1,1,1,1) used as a buffer

      if (allocated(nbGradXi)) deallocate(nbGradXi)
      allocate(nbGradXi(size(mesh % faces)))
      if (.not. MPI_Process % doMPIAction) return
      if (.not. allocated(mesh % MPIfaces % faces)) return

      allocate(sendBuf(MPI_Process % nProcs), recvBuf(MPI_Process % nProcs))
!
!     Pack the own metrics and post the messages
!     ------------------------------------------
      nReq = 0
      do domain = 1, MPI_Process % nProcs
         associate (mf => mesh % MPIfaces % faces(domain))
         if (mf % no_of_faces == 0) cycle

         nSend = 0 ; nRecv = 0
         do mpifID = 1, mf % no_of_faces
            fID      = mf % faceIDs(mpifID)
            thisSide = mf % elementSide(mpifID)
            eID      = mesh % faces(fID) % elementIDs(thisSide)
            nb       = mesh % elements(eID) % Connection(mesh % faces(fID) % elementSide(thisSide)) % Nxyz
            nSend = nSend + NDIM*NDIM*product(mesh % elements(eID) % Nxyz + 1)
            nRecv = nRecv + NDIM*NDIM*product(nb + 1)
         end do
         allocate(sendBuf(domain) % v(nSend,1,1,1,1), recvBuf(domain) % v(nRecv,1,1,1,1))

         nSend = 0
         do mpifID = 1, mf % no_of_faces
            fID      = mf % faceIDs(mpifID)
            eID      = mesh % faces(fID) % elementIDs(mf % elementSide(mpifID))
            call ElementGradXi(mesh % elements(eID), gradXi)
            sendBuf(domain) % v(nSend+1:nSend+size(gradXi),1,1,1,1) = reshape(gradXi, [size(gradXi)])
            nSend = nSend + size(gradXi)
         end do

         nReq = nReq + 1
         call mpi_irecv(recvBuf(domain) % v, nRecv, MPI_DOUBLE_PRECISION, domain-1, GRADXI_TAG, MPI_COMM_WORLD, req(nReq), ierr)
         nReq = nReq + 1
         call mpi_isend(sendBuf(domain) % v, nSend, MPI_DOUBLE_PRECISION, domain-1, GRADXI_TAG, MPI_COMM_WORLD, req(nReq), ierr)
         end associate
      end do

      call mpi_waitall(nReq, req(1:nReq), MPI_STATUSES_IGNORE, ierr)
!
!     Unpack the neighbor metrics
!     ---------------------------
      do domain = 1, MPI_Process % nProcs
         associate (mf => mesh % MPIfaces % faces(domain))
         if (mf % no_of_faces == 0) cycle
         nRecv = 0
         do mpifID = 1, mf % no_of_faces
            fID      = mf % faceIDs(mpifID)
            thisSide = mf % elementSide(mpifID)
            eID      = mesh % faces(fID) % elementIDs(thisSide)
            nb       = mesh % elements(eID) % Connection(mesh % faces(fID) % elementSide(thisSide)) % Nxyz
            allocate(nbGradXi(fID) % v(NDIM,NDIM,0:nb(1),0:nb(2),0:nb(3)))
            nbGradXi(fID) % v = reshape(recvBuf(domain) % v(nRecv+1:nRecv+NDIM*NDIM*product(nb+1),1,1,1,1), &
                                        [NDIM,NDIM,nb(1)+1,nb(2)+1,nb(3)+1])
            nRecv = nRecv + NDIM*NDIM*product(nb + 1)
         end do
         end associate
      end do

      deallocate(sendBuf, recvBuf)
#endif
   end subroutine ExchangeNeighbourGradXi
   
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------------------------------------------------
!  ComputeBR2LiftCoefficients: liftBR2(fID) % c(i,j,side) (see the module data) of the elements of
!  this process, and of the neighbor elements across MPI faces (received from the neighbor process)
!  -----------------------------------------------------------------------------------------------
   subroutine ComputeBR2LiftCoefficients(mesh)
      implicit none
      type(HexMesh), intent(in) :: mesh
      !--------------------------------------------
      integer :: eID, fpos, fID, side, i, j, k, a, b, Na, Nb
      real(kind=RP), allocatable :: cEl(:,:)      ! c in the indexing of the element face
      !--------------------------------------------

      if (allocated(liftBR2)) then
         if (size(liftBR2) /= size(mesh % faces)) deallocate(liftBR2)
      end if
      if (.not. allocated(liftBR2)) allocate(liftBR2(size(mesh % faces)))

      do fID = 1, size(mesh % faces)
         if (allocated(liftBR2(fID) % c)) deallocate(liftBR2(fID) % c)
         allocate(liftBR2(fID) % c(0:mesh % faces(fID) % Nf(1), 0:mesh % faces(fID) % Nf(2), 2))
         liftBR2(fID) % c = 0.0_RP
      end do

      do eID = 1, size(mesh % elements)
         associate( e   => mesh % elements(eID)       , &
                    spX => NodalStorage(mesh % elements(eID) % Nxyz(1)), &
                    spY => NodalStorage(mesh % elements(eID) % Nxyz(2)), &
                    spZ => NodalStorage(mesh % elements(eID) % Nxyz(3)) )
         do fpos = 1, 6
            select case (fpos)
            case (ELEFT, ERIGHT)
               Na = e % Nxyz(2) ; Nb = e % Nxyz(3)
            case (EFRONT, EBACK)
               Na = e % Nxyz(1) ; Nb = e % Nxyz(3)
            case default        ! EBOTTOM, ETOP
               Na = e % Nxyz(1) ; Nb = e % Nxyz(2)
            end select
            allocate(cEl(0:Na,0:Nb))
            cEl = 0.0_RP

            do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
               select case (fpos)
               case (ELEFT)
                  cEl(j,k) = cEl(j,k) + spX % b(i,LEFT ) * spX % v(i,LEFT ) * e % geom % invJacobian(i,j,k)
               case (ERIGHT)
                  cEl(j,k) = cEl(j,k) + spX % b(i,RIGHT) * spX % v(i,RIGHT) * e % geom % invJacobian(i,j,k)
               case (EFRONT)
                  cEl(i,k) = cEl(i,k) + spY % b(j,LEFT ) * spY % v(j,LEFT ) * e % geom % invJacobian(i,j,k)
               case (EBACK)
                  cEl(i,k) = cEl(i,k) + spY % b(j,RIGHT) * spY % v(j,RIGHT) * e % geom % invJacobian(i,j,k)
               case (EBOTTOM)
                  cEl(i,j) = cEl(i,j) + spZ % b(k,LEFT ) * spZ % v(k,LEFT ) * e % geom % invJacobian(i,j,k)
               case (ETOP)
                  cEl(i,j) = cEl(i,j) + spZ % b(k,RIGHT) * spZ % v(k,RIGHT) * e % geom % invJacobian(i,j,k)
               end select
            end do                ; end do                ; end do
!
!           To face indexing (as in Face_ProjectGradientFluxToElements)
!           -----------------------------------------------------------
            fID  = e % faceIDs(fpos)
            side = e % faceSide(fpos)
            associate( f => mesh % faces(fID) )
            if (side == 1) then
               liftBR2(fID) % c(:,:,1) = cEl
            else
               do j = 0, f % NfRight(2) ; do i = 0, f % NfRight(1)
                  call leftIndexes2Right(i, j, f % NfRight(1), f % NfRight(2), f % rotation, a, b)
                  liftBR2(fID) % c(i,j,2) = cEl(a,b)
               end do                    ; end do
            end if
            end associate
            deallocate(cEl)
         end do
         end associate
      end do

      call ExchangeNeighbourBR2Lift(mesh)

   end subroutine ComputeBR2LiftCoefficients
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------------------------------------------------
!  ExchangeNeighbourBR2Lift: on every MPI face, each process sends liftBR2(fID) % c of its side and
!  stores the one of the neighbor element in the other side (same face indexing in both processes)
!  -----------------------------------------------------------------------------------------------
   subroutine ExchangeNeighbourBR2Lift(mesh)
      implicit none
      type(HexMesh), intent(in) :: mesh
#ifdef _HAS_MPI_
      integer, parameter :: BR2LIFT_TAG = 1033
      integer :: domain, mpifID, fID, thisSide, nFace, nSend, nReq, ierr
      integer :: req(2*MPI_Process % nProcs)
      type(NbGradXi_t), allocatable :: sendBuf(:), recvBuf(:)   ! v(:,1,1,1,1) used as a buffer

      if (.not. MPI_Process % doMPIAction) return
      if (.not. allocated(mesh % MPIfaces % faces)) return

      allocate(sendBuf(MPI_Process % nProcs), recvBuf(MPI_Process % nProcs))

      nReq = 0
      do domain = 1, MPI_Process % nProcs
         associate (mf => mesh % MPIfaces % faces(domain))
         if (mf % no_of_faces == 0) cycle

         nSend = 0
         do mpifID = 1, mf % no_of_faces
            fID   = mf % faceIDs(mpifID)
            nSend = nSend + product(mesh % faces(fID) % Nf + 1)
         end do
         allocate(sendBuf(domain) % v(nSend,1,1,1,1), recvBuf(domain) % v(nSend,1,1,1,1))

         nSend = 0
         do mpifID = 1, mf % no_of_faces
            fID      = mf % faceIDs(mpifID)
            thisSide = mf % elementSide(mpifID)
            nFace    = product(mesh % faces(fID) % Nf + 1)
            sendBuf(domain) % v(nSend+1:nSend+nFace,1,1,1,1) = reshape(liftBR2(fID) % c(:,:,thisSide), [nFace])
            nSend = nSend + nFace
         end do

         nReq = nReq + 1
         call mpi_irecv(recvBuf(domain) % v, nSend, MPI_DOUBLE_PRECISION, domain-1, BR2LIFT_TAG, MPI_COMM_WORLD, req(nReq), ierr)
         nReq = nReq + 1
         call mpi_isend(sendBuf(domain) % v, nSend, MPI_DOUBLE_PRECISION, domain-1, BR2LIFT_TAG, MPI_COMM_WORLD, req(nReq), ierr)
         end associate
      end do

      call mpi_waitall(nReq, req(1:nReq), MPI_STATUSES_IGNORE, ierr)

      do domain = 1, MPI_Process % nProcs
         associate (mf => mesh % MPIfaces % faces(domain))
         if (mf % no_of_faces == 0) cycle
         nSend = 0
         do mpifID = 1, mf % no_of_faces
            fID      = mf % faceIDs(mpifID)
            thisSide = mf % elementSide(mpifID)
            nFace    = product(mesh % faces(fID) % Nf + 1)
            liftBR2(fID) % c(:,:,3-thisSide) = reshape(recvBuf(domain) % v(nSend+1:nSend+nFace,1,1,1,1), &
                                                       [mesh % faces(fID) % Nf(1)+1, mesh % faces(fID) % Nf(2)+1])
            nSend = nSend + nFace
         end do
         end associate
      end do

      deallocate(sendBuf, recvBuf)
#endif
   end subroutine ExchangeNeighbourBR2Lift
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------------------------------------------------
!  AddBR2FaceLiftingJacobian: BR2 face gradients, ∇q(side) = ∇q_local(side) + eta * c(side) * unStar,
!  with unStar = 1/2 (q2 - q1) n dS (n from side 1 to side 2), the same for both sides. Then
!     dF*/dq1 += M,  dF*/dq2 -= M,   M = eta * 1/2 dS * sum_side c(side) * sum_n dF*/d∇q_n(side) n_n
!  (dF*/dq holds minus the viscous flux derivatives; dF*/d∇q holds them with a plus sign)
!  -----------------------------------------------------------------------------------------------
   subroutine AddBR2FaceLiftingJacobian(f)
      implicit none
      type(Face), intent(inout) :: f
      !--------------------------------------------
      integer       :: i, j, n, side
      real(kind=RP) :: M(NCONS,NCONS)
      !--------------------------------------------

      do j = 0, f % Nf(2) ; do i = 0, f % Nf(1)
         M = 0.0_RP
         do side = 1, 2 ; do n = 1, NDIM
            M = M + liftBR2(f % ID) % c(i,j,side) * f % storage(side) % dFv_dGradQF(:,:,n,i,j) * f % geom % normal(n,i,j)
         end do         ; end do
         M = M * etaBR2 * 0.5_RP * f % geom % jacobian(i,j)

         f % storage(1) % dFStar_dqF(:,:,i,j) = f % storage(1) % dFStar_dqF(:,:,i,j) + M
         f % storage(2) % dFStar_dqF(:,:,i,j) = f % storage(2) % dFStar_dqF(:,:,i,j) - M
      end do              ; end do

   end subroutine AddBR2FaceLiftingJacobian
   !
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  ----------------------------------------------------------------------
!  AnJac_GetFaceJac: 
!  Get face Jacobian... This routine is used for the surface integrals of the grad (inner) equation
!  Perform the matrix operation only on boundaries....
!  ----------------------------------------------------------------------
   subroutine QHatDerivatives(dqp, dqm)
!     Derivatives of the gradient numerical flux qHat with respect to q+ (own side) and q- (other side).
!     BR1: qHat = (q+ + q-)/2. IP: qHat = q+ + f/2 (q+ - q-), f = -1 (SIPG), 0 (IIPG), 1 (NIPG)
!     (the lifting of IP_GradientInterfaceSolution is 0.5 f (q+ - q-)).
      implicit none
      real(kind=RP), intent(out) :: dqp, dqm
      real(kind=RP) :: f
      dqp = 0.5_RP ; dqm = 0.5_RP
#if defined(NAVIERSTOKES)
      select type (VD => ViscousDiscretization)
      type is (InteriorPenalty_t)
         f   = real(VD % IPmethod, kind=RP)
         dqp = 1.0_RP + 0.5_RP * f
         dqm = -0.5_RP * f
      end select
#endif
   end subroutine QHatDerivatives
!
   subroutine AnJac_GetFaceJac(f, faceSide, faceJac, dqHat_dqp, dqHat_dqm)
      implicit none
      !-arguments-----------------------------------------------------
      type(Face)     , intent(in)    :: f
      integer        , intent(in)    :: faceSide
      real(kind=RP)  , intent(inout) :: faceJac (:,:,0:,0:)
      real(kind=RP)  , intent(in)    :: dqHat_dqp, dqHat_dqm
      !-local-variables-----------------------------------------------
      integer :: i,j, ii, jj
      !---------------------------------------------------------------
      
      select case (faceSide)
         case (LEFT)
            if (f % FaceType == HMESH_BOUNDARY) then
               do j = 0, f % NelLeft(2)   ; do i = 0, f % NelLeft(1)
                  faceJac(:,:,i,j) = Identity * dqHat_dqp + dqHat_dqm * f % storage(1) % BCJac(:,:,i,j)
               end do                        ; end do
            else
               do j = 0, f % NelLeft(2)   ; do i = 0, f % NelLeft(1)
                  faceJac(:,:,i,j) = Identity * dqHat_dqp
               end do                        ; end do
            end if
         case (RIGHT)
            do j = 0, f % NelRight(2)   ; do i = 0, f % NelRight(1)
               faceJac(:,:,i,j) = Identity * dqHat_dqp
            end do                        ; end do
      end select
      
   end subroutine AnJac_GetFaceJac
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  ----------------------------------------------------------------------
!  AnJac_GetFaceJacBR1Boundary:
!  d(q̂ - Q⁺)/dQ⁺ on a boundary face for BR1 (the lifted jump, as in AnJac_GetFaceJac), from
!  unStar = (q̂ - Q⁺) J_f n:
!     d(q̂ - Q⁺)/dQ⁺ = (dunStar/dQ⁺)_c / (J_f n_c),   c: largest component of n
!  Boundary faces are always on side 1, so the face and element indexing coincide.
!  ----------------------------------------------------------------------
   subroutine AnJac_GetFaceJacBR1Boundary(f, faceJac)
      implicit none
      !-arguments-----------------------------------------------------
      type(Face)     , intent(in)    :: f
      real(kind=RP)  , intent(inout) :: faceJac (:,:,0:,0:)
      !-local-variables-----------------------------------------------
      integer :: i, j, c
      !---------------------------------------------------------------

      do j = 0, f % Nf(2)   ; do i = 0, f % Nf(1)
         c = maxloc(abs(f % geom % normal(:,i,j)), dim=1)
         faceJac(:,:,i,j) = BCJacobians(f % ID) % dUnStar_dQ(:,:,c,i,j) &
                            / (f % geom % jacobian(i,j) * f % geom % normal(c,i,j))
      end do                ; end do

   end subroutine AnJac_GetFaceJacBR1Boundary
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -----------------------------------------------------------------------------------------------
!  Local_AddBR1LiftingTerms:
!     BR1, Gauss-Lobatto nodes, diagonal block of element e. Adds the derivative of the face
!     viscous fluxes through the lifting of the face gradients, which Local_SetDiagonalBlock
!     does not include (it only differentiates the local gradient at the faces, as for IP).
!
!     With Gauss-Lobatto nodes, a face node s of face f is the volume node p, and
!        b_f(p) = 1/w_end,   q⁻_s = q_p,   ∇q⁻_s = G_p,
!     where G_p is the lifted gradient
!        G_p = G^loc_p + 1/J_p Σ_{f'∋p} b_f'(p) unStar_f'(s'),   unStar_f' = (q̂_f' - q_p) J_f' n_f'.
!     The lifting only depends on q_p, so only the (p,p) entries of the block change:
!
!        d(J_p dq_p/dt)/dq_p += Σ_{f∋p} b_f(p) [ Σ_b C_b,f(s) dG_b,p/dq_p  +  NB_f(s) ],
!
!     -> dG_b,p/dq_p = 1/J_p Σ_{f'∋p} b_f'(p) dunStar_b,f'/dq_p,
!           interior faces: dunStar_b/dq_p = -1/2 J_f n_b I;  boundary faces: from FlowGradVars
!     -> C_b,f = dF*_f/d∇q⁻_b (Cartesian): 1/2 J_f Σ_a n_a dFv_a/d(∂_b q) (interior faces),
!                                          J_f dFv*/d∇Q⁺_b (boundary faces, BCJacobians)
!     -> NB_f: the neighbour's lifted gradient on the shared face also depends on q_p
!              (its q̂ = 1/2(q⁺ + q⁻)):
!              NB_f = Σ_b C⁺_b,f(s) · 1/J⁺_p⁺ b⁺_f · (-1/2 J_f n_b),
!              with C⁺ evaluated at the neighbour's state, and p⁺ the neighbour's node at s.
!     n is the outward normal of e, and all the terms are scaled with 1/J_p (mass matrix).
!  -----------------------------------------------------------------------------------------------
   subroutine Local_AddBR1LiftingTerms(e, mesh, Matrix)
      implicit none
      !-arguments-----------------------------------------------------
      type(Element)  , intent(in)    :: e
      type(HexMesh)  , intent(in)    :: mesh
      class(Matrix_t), intent(inout) :: Matrix
      !-local-variables-----------------------------------------------
      integer       :: Nmax, ef, fID, side, oside, fi, fj, ii, jj, nii, njj, i, j, k, b, m
      integer       :: eq1, eq2, baseRow, EtaSpa, ZetaSpa
      integer       :: efList(6), nFaces, iList     ! up to 6 faces per node (order 0)
      real(kind=RP) :: Jf, nHat(NDIM), nbFactor
      real(kind=RP) :: df(NCONS,NCONS,NDIM,NDIM), dfq(NCONS,NCONS,NDIM), Cb(NCONS,NCONS,NDIM)
      real(kind=RP) :: bEnd(6), dG(NCONS,NCONS,NDIM), MatEntries(NCONS,NCONS)
      real(kind=RP), allocatable :: Lam (:,:,:,:,:,:)   ! dunStar_b/dq_p     (NCONS,NCONS,NDIM,0:Nmax,0:Nmax,6)
      real(kind=RP), allocatable :: Cown(:,:,:,:,:,:)   ! C_b,f              (NCONS,NCONS,NDIM,0:Nmax,0:Nmax,6)
      real(kind=RP), allocatable :: NB  (:,:,:,:,:)     ! NB_f               (NCONS,NCONS,     0:Nmax,0:Nmax,6)
      !---------------------------------------------------------------

      Nmax = maxval(e % Nxyz)
      allocate( Lam (NCONS,NCONS,NDIM,0:Nmax,0:Nmax,6) )
      allocate( Cown(NCONS,NCONS,NDIM,0:Nmax,0:Nmax,6) )
      allocate( NB  (NCONS,NCONS,     0:Nmax,0:Nmax,6) )
      Lam  = 0._RP
      Cown = 0._RP
      NB   = 0._RP

      EtaSpa  = NCONS * (e % Nxyz(1) + 1)
      ZetaSpa = NCONS * (e % Nxyz(1) + 1) * (e % Nxyz(2) + 1)
!
!     Face terms, in element-face indexing
!     ------------------------------------
      do ef = 1, 6
         bEnd(ef) = FaceEndWeightInverse(ef, e % Nxyz)

         fID  = e % faceIDs(ef)
         side = e % faceSide(ef)
         associate ( f => mesh % faces(fID) )

         do fj = 0, f % Nf(2) ; do fi = 0, f % Nf(1)
            if (side == LEFT) then
               ii = fi ; jj = fj
            else
               call leftIndexes2Right(fi, fj, f % Nf(1), f % Nf(2), f % rotation, ii, jj)
            end if

            Jf   = f % geom % jacobian(fi,fj)
            nHat = f % geom % normal(:,fi,fj)
            if (side == RIGHT) nHat = -nHat

            if (f % faceType == HMESH_BOUNDARY) then
               Lam (:,:,:,ii,jj,ef) = BCJacobians(fID) % dUnStar_dQ(:,:,:,fi,fj)
               Cown(:,:,:,ii,jj,ef) = Jf * BCJacobians(fID) % dFv_dGradQ(:,:,:,fi,fj)
            else
!
!              Own side
!              --------
               do b = 1, NDIM
                  Lam(:,:,b,ii,jj,ef) = -0.5_RP * Jf * nHat(b) * Identity
               end do

               call ViscousJacobian(f % storage(side) % Q  (:,fi,fj), f % storage(side) % U_x(:,fi,fj), &
                                    f % storage(side) % U_y(:,fi,fj), f % storage(side) % U_z(:,fi,fj), df, dfq)
               Cown(:,:,:,ii,jj,ef) = 0.0_RP
               do b = 1, NDIM ; do m = 1, NDIM
                  Cown(:,:,b,ii,jj,ef) = Cown(:,:,b,ii,jj,ef) + 0.5_RP * Jf * df(:,:,b,m) * nHat(m)
               end do         ; end do
!
!              Neighbour side: its lifted gradient on this face depends on q_p
!              ---------------------------------------------------------------
               oside  = other(side)
               if (f % faceType == HMESH_MPI) then
                  nbFactor = BR1nbFactor(fID) % v(fi,fj)    ! Received from the neighbour process
               else
                  nbFactor = OwnLiftFactor(mesh, f, oside, fi, fj)
               end if

               call ViscousJacobian(f % storage(oside) % Q  (:,fi,fj), f % storage(oside) % U_x(:,fi,fj), &
                                    f % storage(oside) % U_y(:,fi,fj), f % storage(oside) % U_z(:,fi,fj), df, dfq)
               Cb = 0.0_RP
               do b = 1, NDIM ; do m = 1, NDIM
                  Cb(:,:,b) = Cb(:,:,b) + 0.5_RP * Jf * df(:,:,b,m) * nHat(m)
               end do         ; end do

               do b = 1, NDIM
                  NB(:,:,ii,jj,ef) = NB(:,:,ii,jj,ef) + Cb(:,:,b) * nbFactor * (-0.5_RP * Jf * nHat(b))
               end do
            end if
         end do               ; end do
         end associate
      end do
!
!     Add the (p,p) entries for the nodes on the element faces
!     --------------------------------------------------------
      do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
         nFaces = 0
         if (i == 0           ) call AddFace(ELEFT  )
         if (i == e % Nxyz(1) ) call AddFace(ERIGHT )
         if (j == 0           ) call AddFace(EFRONT )
         if (j == e % Nxyz(2) ) call AddFace(EBACK  )
         if (k == 0           ) call AddFace(EBOTTOM)
         if (k == e % Nxyz(3) ) call AddFace(ETOP   )
         if (nFaces == 0) cycle
!
!        Derivative of the lifted gradient G_p with respect to q_p
!        ---------------------------------------------------------
         dG = 0._RP
         do iList = 1, nFaces
            ef = efList(iList)
            call ElementNodeOnFace(ef, i, j, k, ii, jj)
            dG = dG + bEnd(ef) * Lam(:,:,:,ii,jj,ef)
         end do
         dG = dG * e % geom % invJacobian(i,j,k)
!
!        Face fluxes
!        -----------
         MatEntries = 0._RP
         do iList = 1, nFaces
            ef = efList(iList)
            call ElementNodeOnFace(ef, i, j, k, ii, jj)
            do b = 1, NDIM
               MatEntries = MatEntries + bEnd(ef) * matmul(Cown(:,:,b,ii,jj,ef), dG(:,:,b))
            end do
            MatEntries = MatEntries + bEnd(ef) * NB(:,:,ii,jj,ef)
         end do
         MatEntries = MatEntries * e % geom % invJacobian(i,j,k) ! Scale with Jacobian from mass matrix

         baseRow = i*NCONS + j*EtaSpa + k*ZetaSpa
         do eq2 = 1, NCONS ; do eq1 = 1, NCONS
            call Matrix % AddToBlockEntry (e % GlobID, e % GlobID, eq1 + baseRow, eq2 + baseRow, MatEntries(eq1,eq2))
         end do            ; end do
      end do                ; end do                ; end do

      deallocate(Lam, Cown, NB)

   contains

      subroutine AddFace(elFace)
         integer, intent(in) :: elFace
         nFaces = nFaces + 1
         efList(nFaces) = elFace
      end subroutine AddFace

   end subroutine Local_AddBR1LiftingTerms
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  1/J * 1/w_end of the element on the given side of face f, at the face node (fi,fj) (face indexing):
!  how much the BR1 lifting of a jump at that node enters the element's gradient
!
   function OwnLiftFactor(mesh, f, side, fi, fj) result(factor)
      implicit none
      type(HexMesh), intent(in) :: mesh
      type(Face)   , intent(in) :: f
      integer      , intent(in) :: side, fi, fj
      real(kind=RP)             :: factor
      integer :: ii, jj, i, j, k, eID, elFace

      eID    = f % elementIDs(side)
      elFace = f % elementSide(side)
      if (side == LEFT) then
         ii = fi ; jj = fj
      else
         call leftIndexes2Right(fi, fj, f % Nf(1), f % Nf(2), f % rotation, ii, jj)
      end if
      call ElementFaceNode(elFace, ii, jj, mesh % elements(eID) % Nxyz, i, j, k)
      factor = mesh % elements(eID) % geom % invJacobian(i,j,k) * FaceEndWeightInverse(elFace, mesh % elements(eID) % Nxyz)

   end function OwnLiftFactor
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  BR1 on MPI faces: each process sends OwnLiftFactor at the nodes of its MPI faces (in face indexing,
!  with the face ordering of the MPI faces set, which is the same in both processes), and stores
!  the received values in BR1nbFactor. Only geometry and polynomial orders are involved.
!
   subroutine ExchangeBR1NeighbourFactors(mesh)
      implicit none
      type(HexMesh), intent(in) :: mesh
#ifdef _HAS_MPI_
      integer, parameter :: BR1_TAG = 1031
      integer :: domain, mpifID, fID, thisSide, fi, fj, counter, nDOFs, nReq, ierr
      integer :: req(2*MPI_Process % nProcs)
      type(BR1NbFactor_t), allocatable :: sendBuf(:), recvBuf(:)

      if (allocated(BR1nbFactor)) deallocate(BR1nbFactor)
      allocate(BR1nbFactor(size(mesh % faces)))
      if (.not. MPI_Process % doMPIAction) return
      if (.not. allocated(mesh % MPIfaces % faces)) return

      allocate(sendBuf(MPI_Process % nProcs), recvBuf(MPI_Process % nProcs))
!
!     Pack the own factors and post the messages
!     ------------------------------------------
      nReq = 0
      do domain = 1, MPI_Process % nProcs
         associate (mf => mesh % MPIfaces % faces(domain))
         if (mf % no_of_faces == 0) cycle

         nDOFs = 0
         do mpifID = 1, mf % no_of_faces
            fID   = mf % faceIDs(mpifID)
            nDOFs = nDOFs + (mesh % faces(fID) % Nf(1) + 1) * (mesh % faces(fID) % Nf(2) + 1)
         end do
         allocate(sendBuf(domain) % v(nDOFs,1), recvBuf(domain) % v(nDOFs,1))

         counter = 0
         do mpifID = 1, mf % no_of_faces
            fID      = mf % faceIDs(mpifID)
            thisSide = mf % elementSide(mpifID)
            do fj = 0, mesh % faces(fID) % Nf(2) ; do fi = 0, mesh % faces(fID) % Nf(1)
               counter = counter + 1
               sendBuf(domain) % v(counter,1) = OwnLiftFactor(mesh, mesh % faces(fID), thisSide, fi, fj)
            end do                               ; end do
         end do

         nReq = nReq + 1
         call mpi_irecv(recvBuf(domain) % v, nDOFs, MPI_DOUBLE_PRECISION, domain-1, BR1_TAG, MPI_COMM_WORLD, req(nReq), ierr)
         nReq = nReq + 1
         call mpi_isend(sendBuf(domain) % v, nDOFs, MPI_DOUBLE_PRECISION, domain-1, BR1_TAG, MPI_COMM_WORLD, req(nReq), ierr)
         end associate
      end do

      call mpi_waitall(nReq, req(1:nReq), MPI_STATUSES_IGNORE, ierr)
!
!     Unpack the neighbour factors
!     ----------------------------
      do domain = 1, MPI_Process % nProcs
         associate (mf => mesh % MPIfaces % faces(domain))
         if (mf % no_of_faces == 0) cycle
         counter = 0
         do mpifID = 1, mf % no_of_faces
            fID = mf % faceIDs(mpifID)
            allocate(BR1nbFactor(fID) % v(0:mesh % faces(fID) % Nf(1), 0:mesh % faces(fID) % Nf(2)))
            do fj = 0, mesh % faces(fID) % Nf(2) ; do fi = 0, mesh % faces(fID) % Nf(1)
               counter = counter + 1
               BR1nbFactor(fID) % v(fi,fj) = recvBuf(domain) % v(counter,1)
            end do                               ; end do
         end do
         end associate
      end do

      deallocate(sendBuf, recvBuf)
#endif
   end subroutine ExchangeBR1NeighbourFactors
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  Element-face indexes (ii,jj) of the volume node (i,j,k) on the element face elFace, as used in
!  Local_SetDiagonalBlock: FRONT/BACK (i,k), BOTTOM/TOP (i,j), RIGHT/LEFT (j,k)
!
   pure subroutine ElementNodeOnFace(elFace, i, j, k, ii, jj)
      implicit none
      integer, intent(in)  :: elFace, i, j, k
      integer, intent(out) :: ii, jj

      select case (elFace)
         case (EFRONT, EBACK)
            ii = i ; jj = k
         case (EBOTTOM, ETOP)
            ii = i ; jj = j
         case default   ! ERIGHT, ELEFT
            ii = j ; jj = k
      end select
   end subroutine ElementNodeOnFace
!
!  Volume node (i,j,k) of the element-face node (ii,jj) on the element face elFace (Gauss-Lobatto)
!
   pure subroutine ElementFaceNode(elFace, ii, jj, Nxyz, i, j, k)
      implicit none
      integer, intent(in)  :: elFace, ii, jj, Nxyz(3)
      integer, intent(out) :: i, j, k

      select case (elFace)
         case (EFRONT)
            i = ii ; j = 0       ; k = jj
         case (EBACK)
            i = ii ; j = Nxyz(2) ; k = jj
         case (EBOTTOM)
            i = ii ; j = jj      ; k = 0
         case (ETOP)
            i = ii ; j = jj      ; k = Nxyz(3)
         case (ERIGHT)
            i = Nxyz(1) ; j = ii ; k = jj
         case default   ! ELEFT
            i = 0       ; j = ii ; k = jj
      end select
   end subroutine ElementFaceNode
!
!  b(end) = l_end(±1)/w_end on the element face elFace (= 1/w_end for Gauss-Lobatto nodes)
!
   function FaceEndWeightInverse(elFace, Nxyz) result(bEnd)
      implicit none
      integer, intent(in) :: elFace, Nxyz(3)
      real(kind=RP)       :: bEnd

      select case (elFace)
         case (EFRONT)
            bEnd = NodalStorage(Nxyz(2)) % b(0      , LEFT )
         case (EBACK)
            bEnd = NodalStorage(Nxyz(2)) % b(Nxyz(2), RIGHT)
         case (EBOTTOM)
            bEnd = NodalStorage(Nxyz(3)) % b(0      , LEFT )
         case (ETOP)
            bEnd = NodalStorage(Nxyz(3)) % b(Nxyz(3), RIGHT)
         case (ERIGHT)
            bEnd = NodalStorage(Nxyz(1)) % b(Nxyz(1), RIGHT)
         case default   ! ELEFT
            bEnd = NodalStorage(Nxyz(1)) % b(0      , LEFT )
      end select
   end function FaceEndWeightInverse

#endif
end module AnalyticalJacobian
