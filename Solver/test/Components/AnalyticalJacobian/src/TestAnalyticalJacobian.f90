!
!//////////////////////////////////////////////////////////////////////////////////////
!
!     Unit test: analytical vs. numerical Jacobian of the NS (or NSSA) time derivative
!
!     The NS solver is set up from the control file given as the first argument
!     (as horses3d.ns does). The state is replaced by a smooth non-uniform field
!     (density, velocity and temperature vary, so Sutherland's law matters), and:
!
!        1) The full numerical Jacobian dQdot/dQ (NumJacobian_t: finite differences of
!           ComputeTimeDerivative, with a small step) is computed into a CSR matrix.
!        2) The time derivative is evaluated at a different state, and the state is
!           restored: the face storage is left stale, so the analytical Jacobian has
!           to prolong the solution to the faces itself.
!        3) The full analytical Jacobian (diagonal and off-diagonal blocks) is
!           computed into a CSR matrix. With BR1, only its diagonal blocks are
!           available (block-Jacobi, Gauss-Lobatto nodes).
!        4) Both are compared entry by entry, separately for the diagonal blocks and
!           the off-diagonal (neighbour) blocks, relative to max|J|. With BR1 only the
!           diagonal blocks are checked.
!        5) The products J·x of the analytical Jacobian with fixed vectors x (functions of
!           the global element ID and the element DOF) are written to RESULTS/<case>.anjac.
!
!     On several MPI processes, only the analytical Jacobian is computed (the numerical one
!     and the CSR matrix do not take blocks with columns in other processes): its products
!     J·x, recorded block by block with JxRecorder_t, are compared with those of the serial
!     run (RESULTS/<case>.anjac, step 5), which must be run first. This checks the MPI faces,
!     including the off-diagonal blocks of the neighbours in other processes.
!
!     Both Jacobians were also checked (on this case) against a second-order (central)
!     finite-difference Jacobian of ComputeTimeDerivative, column by column:
!        - analytical vs. central FD:                 ~5e-10 (relative to max|J|)
!        - numerical (EPS_NUM = 1e-8) vs. central FD: ~2e-7  (forward-difference error)
!        - numerical with its default step:           ~6e-3  (see EPS_NUM below)
!
!     Block-diagonal mode ("jacobian test block diagonal = .true." in the control file,
!     single process): only the diagonal blocks (the Block-Jacobi preconditioner) are
!     computed and compared, block by block, so that it can be run on larger cases. With
!     "restart = .true." the state of the restart file is used (instead of the non-uniform
!     field above).
!
!     Supported by the analytical Jacobian: Lax-Friedrichs, IP (SIPG), BR2, or BR1 (diagonal
!     blocks and Gauss-Lobatto nodes only), standard (non-split) volume integral, state gradient variables,
!     no LES/SVV/shock capturing.
!
!//////////////////////////////////////////////////////////////////////////////////////
!
!  --------------------------------------------------------------------------------------
!  JxRecorder_t: a "matrix" that only accumulates the products y = J·x with the vectors x
!  of TestVector, for the rows of the local elements, separately for the diagonal (part 1)
!  and the off-diagonal blocks (part 2). Block indexes are global element IDs.
!  --------------------------------------------------------------------------------------
module JxRecorderModule
   use SMConstants
   use GenericMatrixClass   , only: Matrix_t
   use PartitionedMeshClass , only: mpi_partition
   implicit none

   private
   public JxRecorder_t, TestVector, N_TEST_VECTORS

   integer, parameter :: N_TEST_VECTORS = 3

   type, extends(Matrix_t) :: JxRecorder_t
      real(kind=RP), allocatable :: y(:,:,:,:)   ! (DOF in element, local eID, vector, part)
      logical                    :: remoteColumns = .false.   ! A block with a column element in another process?
      contains
         procedure :: Preallocate      => Rec_Preallocate
         procedure :: Reset            => Rec_Reset
         procedure :: SpecifyBlockInfo => Rec_SpecifyBlockInfo
         procedure :: AddToBlockEntry  => Rec_AddToBlockEntry
         procedure :: Assembly         => Rec_Assembly
   end type JxRecorder_t

contains

   pure real(kind=RP) function TestVector(globID, dof, iVec)
      integer, intent(in) :: globID, dof, iVec
      TestVector = sin(0.37_RP*globID + 1.13_RP*dof + 2.71_RP*iVec) + 0.5_RP*cos(0.11_RP*dof*iVec + 0.29_RP*globID)
   end function TestVector

   subroutine Rec_Preallocate(this, nnz, nnzs)
      class(JxRecorder_t), intent(inout) :: this
      integer, optional, intent(in)      :: nnz
      integer, optional, intent(in)      :: nnzs(:)
   end subroutine Rec_Preallocate

   subroutine Rec_Reset(this, ForceDiagonal)
      class(JxRecorder_t), intent(inout) :: this
      logical, optional, intent(in)      :: ForceDiagonal
      this % y = 0.0_RP
      this % remoteColumns = .false.
   end subroutine Rec_Reset

   subroutine Rec_SpecifyBlockInfo(this, BlockIdx, BlockSize)
      class(JxRecorder_t), intent(inout) :: this
      integer            , intent(in)    :: BlockIdx(:)
      integer            , intent(in)    :: BlockSize(:)
   end subroutine Rec_SpecifyBlockInfo

   subroutine Rec_AddToBlockEntry(this, iBlock, jBlock, i, j, value)
      class(JxRecorder_t), intent(inout) :: this
      integer            , intent(in)    :: iBlock, jBlock
      integer            , intent(in)    :: i, j
      real(kind=RP)      , intent(in)    :: value
      integer :: eID, part, iVec

      eID  = mpi_partition % global2localeID(iBlock)
      part = merge(1, 2, iBlock == jBlock)
      if ( mpi_partition % global2localeID(jBlock) == 0 ) this % remoteColumns = .true.
      do iVec = 1, N_TEST_VECTORS
         this % y(i,eID,iVec,part) = this % y(i,eID,iVec,part) + value * TestVector(jBlock, j, iVec)
      end do
   end subroutine Rec_AddToBlockEntry

   subroutine Rec_Assembly(this)
      class(JxRecorder_t), intent(inout) :: this
   end subroutine Rec_Assembly

end module JxRecorderModule
!
!     Built with -DSPALARTALMARAS (make unittest-nssa), it tests the Spalart-Allmaras
!     solver: the state also has a smooth, positive SA variable (chi = 1.5-4.5, where fv1
!     varies strongly). In the SA case:
!        - the NS equations (rows 1-5) are compared with the numerical Jacobian as above;
!        - the SA equation (row 6) is compared separately, relative to its own largest entry
!          (its entries can be much smaller than those of the NS equations, so a relative error
!          against max|J| would hide errors in it). This includes the dependence of the source
!          term on the gradients of the neighbouring elements (lifting), in the off-diagonal blocks;
!        - the pointwise Jacobians used for the SA equation (source term at constant
!          gradients, viscous flux and Lax-Friedrichs flux) are compared with central
!          finite differences of the corresponding residual routines.
!
!//////////////////////////////////////////////////////////////////////////////////////
!
program TestAnalyticalJacobian
   use SMConstants
   use FTValueDictionaryClass
   use PhysicsStorage            , only: NCONS, IRHO, IRHOU, IRHOW, IRHOE, CTD_IGNORE_MODE, ConstructPhysicsStorage
#if defined(SPALARTALMARAS)
   use PhysicsStorage            , only: IRHOTHETA
#endif
   use FluidData                 , only: thermodynamics, dimensionless, refValues
   use SharedBCModule            , only: ConstructSharedBCModule
   use DGSEMClass                , only: DGSem
   use mainKeywordsModule        , only: saveGradientsToSolutionKey, saveSensorToSolutionKey, discretizationNodesKey, &
                                         inviscidDiscretizationKey, splitFormKey, readPartitioningKey
   use MPI_Process_Info          , only: MPI_Process
   use SpatialDiscretization     , only: ComputeTimeDerivative, Initialize_SpaceAndTimeMethods, viscousDiscretizationKey
   use pAdaptationClass          , only: GetMeshPolynomialOrders
   use NodalStorageClass         , only: InitializeNodalStorage
   use FileReaders               , only: ReadControlFile
   use InterpolationMatrices     , only: Initialize_InterpolationMatrices
   use ProblemFileFunctions      , only: UserDefinedStartup_f, UserDefinedFinalSetup_f
   use AnalyticalJacobian        , only: AnJacobian_t
   use NumericalJacobian         , only: NumJacobian_t
   use CSRMatrixClass            , only: csrMat_t
   use DenseBlockDiagonalMatrixClass, only: DenseBlockDiagMatrix_t
   use JacobianComputerClass     , only: local2ijk
   use WallFunctionConnectivity  , only: Initialize_WallConnection
   use JxRecorderModule          , only: JxRecorder_t, N_TEST_VECTORS
#ifdef HAS_HDF5
   use HDF5
#endif
   implicit none

   procedure(UserDefinedStartup_f)     :: UserDefinedStartup
   procedure(UserDefinedFinalSetup_f)  :: UserDefinedFinalSetup

   real(kind=RP), parameter :: TOL     = 1.0e-6_RP   ! Relative to max|J|
   real(kind=RP), parameter :: TOL_MPI = 1.0e-10_RP  ! Several processes vs. serial run (same computation)
!
!  Step of the (forward) finite differences of the numerical Jacobian. Its default step,
!  sqrt(eps)*(|Q|_2+1), is too large here: it crosses the kinks of the Lax-Friedrichs
!  constant, max(|v·n|+c), at faces where both sides are close.
   real(kind=RP), parameter :: EPS_NUM = 1.0e-8_RP

   type(FTValueDictionary)    :: controlVariables
   type(DGSem)                :: sem
   type(AnJacobian_t)         :: AnJac
   type(NumJacobian_t)        :: NumJac
   type(csrMat_t)             :: Jan, Jnum
   logical                    :: success
   integer                    :: initial_iteration, Nmax, ierr
   integer, allocatable       :: Nx(:), Ny(:), Nz(:)
   real(kind=RP)              :: initial_time, time
   integer                    :: nDOF, nElem, eID
   integer, allocatable       :: elemOf(:)            ! Element (local eID) of each matrix row/column
   integer, allocatable       :: firstIdx(:)          ! First matrix index of each local element
   real(kind=RP)              :: scale, errDiag, errOff, maxOff
   real(kind=RP)              :: scaleSA = 1.0_RP, errDiagSA = 0.0_RP, errOffSA = 0.0_RP   ! SA equation (row 6), own scale
   type(JxRecorder_t)         :: Jx                   ! Products J·x of the analytical Jacobian
   logical                    :: severalProcs
   character(len=LINE_LENGTH) :: JxFile               ! Products J·x of the serial run
   logical                    :: blockDiagonal        ! Only the diagonal blocks (BR1)
   character(len=LINE_LENGTH) :: viscousScheme

#if defined(SPALARTALMARAS)
   call SetSolver(NAVIERSTOKESSA_SOLVER)
#else
   call SetSolver(NAVIERSTOKES_SOLVER)
#endif
   call MPI_Process % Init
#ifdef HAS_HDF5
   call h5open_f(ierr)
#endif

   severalProcs = .false.
   if ( MPI_Process % doMPIAction ) severalProcs = ( MPI_Process % nProcs > 1 )
!
!  *************************************
!  Set up the solver (as in horses3d.ns)
!  *************************************
!
   call controlVariables % initWithSize(16)
   call UserDefinedStartup
   call ConstructSharedBCModule
   call ReadControlFile( controlVariables )
   call SetDefaultKeywords( controlVariables )

   call ConstructPhysicsStorage( controlVariables, success )
   if ( .not. success ) error stop "TestAnalyticalJacobian: physics parameters input error"

   call GetMeshPolynomialOrders(controlVariables, Nx, Ny, Nz, Nmax)
   call InitializeNodalStorage (controlVariables, Nmax)
   call Initialize_InterpolationMatrices(Nmax)

   call sem % construct ( controlVariables = controlVariables, &
                          Nx_ = Nx, Ny_ = Ny, Nz_ = Nz,        &
                          success = success )
   if ( .not. success ) error stop "TestAnalyticalJacobian: mesh reading error"

   call Initialize_SpaceAndTimeMethods(controlVariables, sem)
!
!  The analytical Jacobian with BR1 only has the diagonal blocks (block-Jacobi)
   viscousScheme = controlVariables % stringValueForKey(viscousDiscretizationKey, LINE_LENGTH)
   blockDiagonal = ( trim(viscousScheme) == "BR1" ) .and. (.not. controlVariables % logicalValueForKey("br1 off-diagonal blocks"))
   call UserDefinedFinalSetup(sem % mesh, thermodynamics, dimensionless, refValues)
   call sem % SetInitialCondition(controlVariables, initial_iteration, initial_time)
   time = initial_time
   sem % particles % active = .false.     ! No default value (main.f90 reads it from the control file)
!
!  Wall model ("wall function" and "wall function boundaries", WallModel boundaries), as the
!  time integrator does before integrating
   call Initialize_WallConnection(controlVariables, sem % mesh)
!
!  Non-uniform state
!  -----------------
   if ( .not. controlVariables % logicalValueForKey("restart") ) call SetNonUniformState(sem)
!
!  Global solution arrays (NumJacobian_Compute expects them, the time integrator sets them up)
!  -------------------------------------------------------------------------------------------
   call sem % mesh % storage % local2GlobalQ   (sem % NDOF)
   call sem % mesh % storage % local2GlobalQdot(sem % NDOF)
   call sem % mesh % storage % PointStorage()
!
!  ****************
!  Global numbering
!  ****************
!
   call AnJac  % Construct(sem % mesh, NCONS, controlVariables)
   call NumJac % Construct(sem % mesh, NCONS, controlVariables)

   if ( controlVariables % logicalValueForKey("jacobian test block diagonal") ) then
      if ( severalProcs ) then
         if ( MPI_Process % isRoot ) print*, 'TestAnalyticalJacobian: "jacobian test block diagonal" runs on a single process'
         error stop 1
      end if
      call BlockDiagonalComparison(success)
      if ( .not. success ) then
         print*, "TestAnalyticalJacobian: FAILED"
         error stop 1
      end if
      print*, "TestAnalyticalJacobian: PASSED"
      call MPI_Process % Close
      stop
   end if

   nElem = sem % mesh % no_of_elements
   nDOF  = NCONS * sem % NDOF

   JxFile = controlVariables % stringValueForKey("solution file name", LINE_LENGTH)
   JxFile = JxFile(1:index(JxFile, ".", back=.true.)-1) // ".anjac"
   allocate( Jx % y(maxval(AnJac % ndofelm_l), nElem, N_TEST_VECTORS, 2) )

   if ( severalProcs ) then
      call TestSeveralProcesses
      call MPI_Process % Close
      stop
   end if

   allocate( firstIdx(nElem), elemOf(nDOF) )
   do eID = 1, nElem
      firstIdx(eID) = AnJac % firstIdx( sem % mesh % elements(eID) % GlobID )
      elemOf(firstIdx(eID) : firstIdx(eID) + AnJac % ndofelm_l(eID) - 1) = eID
   end do

   write(STD_OUT,'(A,I0,A,I0,A)') "TestAnalyticalJacobian: ", nElem, " elements, ", nDOF, " degrees of freedom"
!
!  ******************
!  Numerical Jacobian
!  ******************
!
   call Jnum % construct(num_of_Rows = nDOF, withMPI = .false.)
   call NumJac % Configure(sem % mesh, NCONS, Jnum)
   call NumJac % Compute(sem, NCONS, time, Jnum, ComputeTimeDerivative, ComputeTimeDerivative, eps_in = EPS_NUM)
   call Jnum % Assembly()
!
!  ***************************************************************
!  Leave the faces with the data of another state (stale faces)
!  ***************************************************************
!
   call ScaleState(sem, 1.1_RP)
   call ComputeTimeDerivative(sem % mesh, sem % particles, time, CTD_IGNORE_MODE)
   call ScaleState(sem, 1.0_RP / 1.1_RP)
!
!  *****************************************************
!  Analytical Jacobian (full, or diagonal blocks for BR1)
!  *****************************************************
!
   call Jan % construct(num_of_Rows = nDOF, withMPI = .false.)
   call AnJac % Configure(sem % mesh, NCONS, Jan)
   call AnJac % Compute(sem, NCONS, time, Jan, ComputeTimeDerivative, ComputeTimeDerivative, &
                        BlockDiagonalized = blockDiagonal)
!
!  **********
!  Comparison
!  **********
!
   call CompareMatrices(Jan, Jnum, scale, errDiag, errOff, maxOff)
#if defined(SPALARTALMARAS)
   if ( .not. PointwiseChecksSA(sem) ) then
      print*, "TestAnalyticalJacobian: FAILED (pointwise SA Jacobians)"
      error stop 1
   end if
#endif

   if ( .not. PointwiseChecksWallModel(sem) ) then
      print*, "TestAnalyticalJacobian: FAILED (pointwise wall-model Jacobian)"
      error stop 1
   end if

   if ( blockDiagonal ) then
      write(STD_OUT,'(A)') "   (BR1: only the diagonal blocks are computed and checked)"
      success = ( errDiag / scale <= TOL ) .and. ( errDiagSA / scaleSA <= TOL )
   else
      success = ( errDiag / scale <= TOL ) .and. ( errOff / scale <= TOL ) .and. ( maxOff > 0.0_RP ) &
          .and. ( errDiagSA / scaleSA <= TOL ) .and. ( errOffSA / scaleSA <= TOL )
   end if

   if ( .not. success ) then
      print*, "TestAnalyticalJacobian: FAILED"
      error stop 1
   end if
   print*, "TestAnalyticalJacobian: PASSED"
!
!  Products J·x for the runs on several processes
!  ----------------------------------------------
   call AnJac % Compute(sem, NCONS, time, Jx, ComputeTimeDerivative, ComputeTimeDerivative, &
                        BlockDiagonalized = blockDiagonal)
   call WriteJx(trim(JxFile))

#ifdef HAS_HDF5
   call h5close_f(ierr)
#endif
   call MPI_Process % Close

contains
!
!  --------------------------------------------------------------------------
!  Block-diagonal mode: analytical vs. numerical diagonal blocks
!  --------------------------------------------------------------------------
   subroutine BlockDiagonalComparison(ok)
!
!     Errors are measured relative to the maximum of the row of the numerical block (so that
!     the rows of all the equations are seen), and reported by (row eq, column eq) together
!     with the worst entry and the boundary faces of its element.
!
      use MeshTypes, only: HMESH_INTERIOR
      implicit none
      logical, intent(out) :: ok
      type(DenseBlockDiagMatrix_t) :: Ban, Bnum
      integer, allocatable :: ndofEl(:)
      real(kind=RP) :: errEq(NCONS,NCONS), d, rowScale, worstVal(2,NCONS,NCONS)
      integer       :: eID, r, c, eqR, eqC, ijklR(4), ijklC(4), worst(3,NCONS,NCONS), nBad, fc
      character(len=256) :: bcs

      nElem = sem % mesh % no_of_elements
      call Bnum % construct(num_of_Blocks = nElem)
      call Ban  % construct(num_of_Blocks = nElem)
      allocate( ndofEl(nElem) )
      do eID = 1, nElem
         ndofEl(eID) = NCONS * product(sem % mesh % elements(eID) % Nxyz + 1)
      end do
      call Bnum % PreAllocate(nnzs = ndofEl)
      call Ban  % PreAllocate(nnzs = ndofEl)

      call NumJac % Compute(sem, NCONS, time, Bnum, ComputeTimeDerivative, ComputeTimeDerivative, &
                            eps_in = EPS_NUM, BlockDiagonalized = .true.)
      call AnJac  % Compute(sem, NCONS, time, Ban,  ComputeTimeDerivative, ComputeTimeDerivative, &
                            BlockDiagonalized = .true.)

      errEq = 0.0_RP ; worst = 0 ; worstVal = 0.0_RP ; nBad = 0
      do eID = 1, nElem
         associate( e => sem % mesh % elements(eID), A => Ban % Blocks(eID) % Matrix, N => Bnum % Blocks(eID) % Matrix )
         do r = 1, size(N,1)
            rowScale = max(maxval(abs(N(r,:))), tiny(1.0_RP))
            ijklR = local2ijk(r, NCONS, e % Nxyz(1), e % Nxyz(2), e % Nxyz(3))
            do c = 1, size(N,2)
               ijklC = local2ijk(c, NCONS, e % Nxyz(1), e % Nxyz(2), e % Nxyz(3))
               d = abs(A(r,c) - N(r,c)) / rowScale
               if ( d > errEq(ijklR(1),ijklC(1)) ) then
                  errEq(ijklR(1),ijklC(1)) = d
                  worst(:,ijklR(1),ijklC(1)) = [eID, r, c]
                  worstVal(:,ijklR(1),ijklC(1)) = [A(r,c), N(r,c)]
               end if
            end do
            if ( maxval(abs(A(r,:) - N(r,:))) > 1.0e-4_RP * rowScale ) nBad = nBad + 1
         end do
         end associate
      end do

      write(STD_OUT,'(A)') "   max|Ban - Bnum|/max|Bnum(row,:)| by (row eq, column eq):"
      do eqR = 1, NCONS
         write(STD_OUT,'(6X,*(ES10.2))') errEq(eqR,:)
      end do
      write(STD_OUT,'(A,I0)') "   rows with max|Ban - Bnum| > 1e-4 max|Bnum(row,:)|: ", nBad
      write(STD_OUT,'(A)') "   worst entries (eqR,eqC): element, x, (i,j,k) row, (i,j,k) column, Ban, Bnum, boundary faces"
      do eqR = 1, NCONS ; do eqC = 1, NCONS
         if ( errEq(eqR,eqC) < 1.0e-5_RP ) cycle
         associate( e => sem % mesh % elements(worst(1,eqR,eqC)) )
         ijklR = local2ijk(worst(2,eqR,eqC), NCONS, e % Nxyz(1), e % Nxyz(2), e % Nxyz(3))
         ijklC = local2ijk(worst(3,eqR,eqC), NCONS, e % Nxyz(1), e % Nxyz(2), e % Nxyz(3))
         bcs = ""
         do fc = 1, 6
            if ( sem % mesh % faces(e % faceIDs(fc)) % faceType /= HMESH_INTERIOR ) &
               write(bcs,'(A,1X,I0,":",A)') trim(bcs), fc, trim(sem % mesh % faces(e % faceIDs(fc)) % boundaryName)
         end do
         write(STD_OUT,'(5X,"(",I0,",",I0,") ",ES9.2,2X,I0,2X,2ES11.3,2X,3(I0,1X),2X,3(I0,1X),2ES12.4,1X,A)') &
               eqR, eqC, errEq(eqR,eqC), worst(1,eqR,eqC), e % geom % x(1:2,ijklR(2),ijklR(3),ijklR(4)), &
               ijklR(2:4), ijklC(2:4), worstVal(:,eqR,eqC), trim(bcs)
#if defined(SPALARTALMARAS)
         write(STD_OUT,'(9X,"theta(row node), theta(column node) =",2ES12.4,", rho =",2ES12.4)') &
               e % storage % Q(IRHOTHETA,ijklR(2),ijklR(3),ijklR(4)) / e % storage % Q(1,ijklR(2),ijklR(3),ijklR(4)), &
               e % storage % Q(IRHOTHETA,ijklC(2),ijklC(3),ijklC(4)) / e % storage % Q(1,ijklC(2),ijklC(3),ijklC(4)), &
               e % storage % Q(1,ijklR(2),ijklR(3),ijklR(4)), e % storage % Q(1,ijklC(2),ijklC(3),ijklC(4))
#endif
         end associate
      end do            ; end do

      ok = maxval(errEq) < TOL

   end subroutine BlockDiagonalComparison
!
!  --------------------------------------------------------------------------
!  Several MPI processes: diagonal blocks of the local elements, errors reduced
!  over the processes
!  --------------------------------------------------------------------------
   subroutine TestSeveralProcesses
#ifdef _HAS_MPI_
      use mpi
#endif
      implicit none
      real(kind=RP), allocatable :: yRef(:,:,:,:)
      real(kind=RP) :: err(2), scl(2), buf(2)
      integer       :: nRemote, part

      call ScaleState(sem, 1.1_RP)        ! Stale faces, as in the serial run
      call ComputeTimeDerivative(sem % mesh, sem % particles, time, CTD_IGNORE_MODE)
      call ScaleState(sem, 1.0_RP / 1.1_RP)

      call AnJac % Compute(sem, NCONS, time, Jx, ComputeTimeDerivative, ComputeTimeDerivative, &
                           BlockDiagonalized = blockDiagonal)
      call ReadJx(trim(JxFile), yRef)

      do part = 1, 2
         err(part) = maxval(abs(Jx % y(:,:,:,part) - yRef(:,:,:,part)))
         scl(part) = maxval(abs(yRef(:,:,:,part)))
      end do
      nRemote = merge(1, 0, Jx % remoteColumns)
#ifdef _HAS_MPI_
      buf = err ; call mpi_allreduce(buf, err, 2, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
      buf = scl ; call mpi_allreduce(buf, scl, 2, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
      call mpi_allreduce(MPI_IN_PLACE, nRemote, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
      if ( MPI_Process % isRoot ) then
         write(STD_OUT,'(A,I0,A)') "TestAnalyticalJacobian: ", MPI_Process % nProcs, " processes, J·x compared with the serial run"
         write(STD_OUT,'(A,ES12.4)') "   max|J·x - (J·x)serial|/max|(J·x)serial|, diagonal blocks : ", err(1) / scl(1)
         if ( blockDiagonal ) then
            write(STD_OUT,'(A)') "   (BR1: only the diagonal blocks are computed and checked)"
         else
            write(STD_OUT,'(A,ES12.4)') "   max|J·x - (J·x)serial|/max|(J·x)serial|, off-diagonal    : ", err(2) / scl(2)
            write(STD_OUT,'(A,I0)')     "   processes with blocks of neighbours in other processes  : ", nRemote
         end if
      end if
      if ( blockDiagonal ) then         ! No off-diagonal blocks
         err(2) = 0.0_RP
         nRemote = 1
      end if
      if ( (err(1) > TOL_MPI * scl(1)) .or. (err(2) > TOL_MPI * scl(2)) .or. (nRemote == 0) ) then
         if ( MPI_Process % isRoot ) print*, "TestAnalyticalJacobian: FAILED"
         error stop 1
      end if
      if ( MPI_Process % isRoot ) print*, "TestAnalyticalJacobian: PASSED"

   end subroutine TestSeveralProcesses
!
!  --------------------------------------------------------------------------
!  J·x of the local elements: write (serial run) and read (any partition)
!  --------------------------------------------------------------------------
   subroutine WriteJx(fileName)
      implicit none
      character(len=*), intent(in) :: fileName
      integer :: fid

      open(newunit=fid, file=fileName, form="unformatted", access="stream", status="replace")
      write(fid) nElem, size(Jx % y, 1)
      do eID = 1, nElem
         write(fid) sem % mesh % elements(eID) % GlobID, Jx % y(:,eID,:,:)
      end do
      close(fid)

   end subroutine WriteJx

   subroutine ReadJx(fileName, yRef)
      use PartitionedMeshClass, only: mpi_partition
      implicit none
      character(len=*)          , intent(in)  :: fileName
      real(kind=RP), allocatable, intent(out) :: yRef(:,:,:,:)
      integer       :: fid, nElemRef, nDofRef, iElem, globID, ios
      real(kind=RP) :: y(size(Jx % y,1), N_TEST_VECTORS, 2)

      open(newunit=fid, file=fileName, form="unformatted", access="stream", status="old", iostat=ios)
      if ( ios /= 0 ) then
         print*, "TestAnalyticalJacobian: ", fileName, " not found (run the serial case first)"
         error stop 1
      end if
      read(fid) nElemRef, nDofRef
      if ( nDofRef /= size(Jx % y,1) ) error stop "TestAnalyticalJacobian: J·x of the serial run has other polynomial orders"
      allocate( yRef, mold = Jx % y )
      yRef = huge(1.0_RP)
      do iElem = 1, nElemRef
         read(fid) globID, y
         eID = mpi_partition % global2localeID(globID)
         if ( eID > 0 ) yRef(:,eID,:,:) = y
      end do
      close(fid)

   end subroutine ReadJx
!
!  --------------------------------------------------------------------------
!  Q = smooth, non-uniform field: rho, u, v, w and T vary by O(10-50%)
!  --------------------------------------------------------------------------
   subroutine SetNonUniformState(sem)
      implicit none
      type(DGSem), intent(inout) :: sem
      integer       :: eID, i, j, k
      real(kind=RP) :: x(NDIM), a(NDIM), rho, u(NDIM), p, T

      a = 2.0_RP * PI / 3.0_RP     ! Box27 has side 3

      do eID = 1, sem % mesh % no_of_elements
         associate( e => sem % mesh % elements(eID) )
         do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
            x   = e % geom % x(:,i,j,k)
!           Order 0: the nodes are the element centres, where the period-3 fields take equal values on
!           some neighbours (e.g. cos(a 0.5) = cos(a 2.5)): equal wave speeds make the Lax-Friedrichs
!           constant max(lambda_L, lambda_R) non-differentiable. Shift the sampling point to avoid it.
            if ( maxval(e % Nxyz) == 0 ) x = x + [0.131_RP, 0.293_RP, 0.071_RP]
            rho = 1.0_RP + 0.15_RP * sin(a(1)*x(1)) * cos(a(2)*x(2)) + 0.05_RP * sin(a(3)*x(3))
!           The velocity components never vanish: |v·n| in the Lax-Friedrichs constant is not
!           differentiable at v·n = 0, where finite differences and the Jacobian legitimately differ
            u(1) = 1.0_RP + 0.30_RP * sin(a(2)*x(2) + 0.3_RP) * cos(a(3)*x(3))
            u(2) = 0.6_RP + 0.30_RP * cos(a(1)*x(1)) * sin(a(3)*x(3) + 0.7_RP)
            u(3) = 0.5_RP + 0.25_RP * sin(a(1)*x(1) + a(2)*x(2))
            T    = 1.0_RP + 0.30_RP * cos(a(1)*x(1) - 0.5_RP) * sin(a(2)*x(2) + 0.8_RP*a(3)*x(3) + 0.4_RP)
            p    = rho * T / dimensionless % gammaM2       ! p = rho*T/(gamma M^2) (dimensionless)
            e % storage % Q(IRHO,i,j,k)        = rho
            e % storage % Q(IRHOU:IRHOW,i,j,k) = rho * u
            e % storage % Q(IRHOE,i,j,k)       = p * thermodynamics % InvGammaMinus1 + 0.5_RP * rho * sum(u*u)
#if defined(SPALARTALMARAS)
!           rho*nuTilde = chi * mu(T), with mu(T) ~ 1
            e % storage % Q(IRHOTHETA,i,j,k)   = 3.0_RP + 1.5_RP * sin(a(1)*x(1) + 0.2_RP) * cos(a(3)*x(3) - 0.4_RP)
#endif
         end do                ; end do                ; end do
         end associate
      end do

   end subroutine SetNonUniformState
!
!  --------------------------------------------------------------------------
!  Q = factor * Q
!  --------------------------------------------------------------------------
   subroutine ScaleState(sem, factor)
      implicit none
      type(DGSem),   intent(inout) :: sem
      real(kind=RP), intent(in)    :: factor
      integer :: eID

      do eID = 1, sem % mesh % no_of_elements
         sem % mesh % elements(eID) % storage % Q = factor * sem % mesh % elements(eID) % storage % Q
      end do

   end subroutine ScaleState
!
!  --------------------------------------------------------------------------
!  Entry-by-entry comparison of two CSR matrices (through a dense copy)
!  --------------------------------------------------------------------------
   subroutine CompareMatrices(Jan, Jnum, scale, errDiag, errOff, maxOff)
      implicit none
      type(csrMat_t), intent(in)  :: Jan, Jnum
      real(kind=RP),  intent(out) :: scale, errDiag, errOff, maxOff
      real(kind=RP), allocatable  :: Jref(:,:), Jdiff(:,:)
      real(kind=RP) :: maxDiag
      integer       :: row, col, k, worstDiag(2), worstOff(2)

      allocate( Jref(nDOF,nDOF), Jdiff(nDOF,nDOF) )
      Jref = 0.0_RP
      do row = 1, nDOF
         do k = Jnum % Rows(row), Jnum % Rows(row+1) - 1
            Jref(row, Jnum % Cols(k)) = Jref(row, Jnum % Cols(k)) + Jnum % Values(k)
         end do
      end do
      Jdiff = -Jref
      do row = 1, nDOF
         do k = Jan % Rows(row), Jan % Rows(row+1) - 1
            Jdiff(row, Jan % Cols(k)) = Jdiff(row, Jan % Cols(k)) + Jan % Values(k)
         end do
      end do

      scale   = maxval(abs(Jref))
      errDiag = 0.0_RP ; errOff = 0.0_RP ; maxDiag = 0.0_RP ; maxOff = 0.0_RP
      worstDiag = 1    ; worstOff = 1
#if defined(SPALARTALMARAS)
!     SA equation, relative to its own largest entry
      scaleSA = 0.0_RP ; errDiagSA = 0.0_RP ; errOffSA = 0.0_RP
      do col = 1, nDOF ; do row = 1, nDOF
         if ( eqOf(row) /= IRHOTHETA ) cycle
         scaleSA = max(scaleSA, abs(Jref(row,col)))
         if ( elemOf(row) == elemOf(col) ) then
            errDiagSA = max(errDiagSA, abs(Jdiff(row,col)))
         else
            errOffSA  = max(errOffSA , abs(Jdiff(row,col)))
         end if
      end do ; end do
      scaleSA = max(scaleSA, tiny(1.0_RP))
      write(STD_OUT,'(A,ES12.4)') "   SA equation: max|J| in its rows            : ", scaleSA
      write(STD_OUT,'(A,ES12.4)') "   SA equation: max|Jan - Jnum|/max|J_SA|, diag: ", errDiagSA / scaleSA
      write(STD_OUT,'(A,ES12.4)') "   SA equation: max|Jan - Jnum|/max|J_SA|, off : ", errOffSA  / scaleSA
#endif
      do col = 1, nDOF ; do row = 1, nDOF
#if defined(SPALARTALMARAS)
         if ( eqOf(row) == IRHOTHETA ) cycle      ! SA equation: checked above with its own scale
#endif
         if ( elemOf(row) == elemOf(col) ) then
            maxDiag = max(maxDiag, abs(Jref(row,col)))
            if ( abs(Jdiff(row,col)) > errDiag ) then
               errDiag = abs(Jdiff(row,col)) ; worstDiag = [row, col]
            end if
         else
            maxOff = max(maxOff, abs(Jref(row,col)))
            if ( abs(Jdiff(row,col)) > errOff ) then
               errOff = abs(Jdiff(row,col)) ; worstOff = [row, col]
            end if
         end if
      end do           ; end do

      call ReportByEquation(Jdiff, scale)
      write(STD_OUT,'(A,ES12.4)') "   max|J| (numerical Jacobian)             : ", scale
      write(STD_OUT,'(A,ES12.4)') "   max|J| in the diagonal blocks           : ", maxDiag
      write(STD_OUT,'(A,ES12.4)') "   max|J| in the off-diagonal blocks       : ", maxOff
#if defined(SPALARTALMARAS)
      write(STD_OUT,'(A)')        "   (NS equations only, rows 1-5)"
#endif
      write(STD_OUT,'(A,ES12.4)') "   max|Jan - Jnum|/max|J|, diagonal blocks : ", errDiag / scale
      call ReportEntry("diagonal",     worstDiag, Jref(worstDiag(1), worstDiag(2)))
      write(STD_OUT,'(A,ES12.4)') "   max|Jan - Jnum|/max|J|, off-diagonal    : ", errOff / scale
      call ReportEntry("off-diagonal", worstOff,  Jref(worstOff(1), worstOff(2)))

   end subroutine CompareMatrices
!
!  --------------------------------------------------------------------------
!  Equation of a matrix row/column
!  --------------------------------------------------------------------------
   integer function eqOf(idx)
      implicit none
      integer, intent(in) :: idx
      integer :: ijkl(4)
      associate( e => sem % mesh % elements(elemOf(idx)) )
      ijkl = local2ijk(idx - firstIdx(elemOf(idx)) + 1, NCONS, e % Nxyz(1), e % Nxyz(2), e % Nxyz(3))
      end associate
      eqOf = ijkl(1)
   end function eqOf
!
!  --------------------------------------------------------------------------
!  Wall model (only if active): pointwise checks of WallFunctionBC at the states
!  used by the time derivative (Qwm of every wall-model face node), with the
!  velocity scaled to cover the log layer, the buffer layer and the viscous
!  sublayer of the Reichardt law (and the ABL law):
!     * WallViscousFlux_Jacobian vs. central finite differences of WallViscousFlux
!       with respect to the velocity, the density and the viscosity;
!     * the flux does not depend on the seed of the Newton method (u_tau);
!     * the flux is finite (zero) for a velocity normal to the wall.
!  --------------------------------------------------------------------------
   logical function PointwiseChecksWallModel(sem) result(ok)
      use WallFunctionConnectivity , only: wallFaceID, WallGetFaceConnectedQ
      use WallFunctionDefinitions  , only: wallFuncIndex, STD_WALL, ABL_WALL, y0, d, useAverageV
      use WallFunctionBC           , only: WallViscousFlux, WallViscousFlux_Jacobian
      use VariableConversion       , only: get_laminar_mu_kappa
      implicit none
      type(DGSem), intent(inout) :: sem
      real(kind=RP), parameter :: TOL_PW = 1.0e-6_RP, TOL_SEED = 1.0e-12_RP
      real(kind=RP), parameter :: SCALES(3) = [1.0_RP, 1.0e-2_RP, 1.0e-4_RP]
      integer,       parameter :: NIN = NDIM + 2          ! Inputs: U(1:3), rho, mu
      real(kind=RP) :: Qwm(NCONS), xwm(NDIM), nHat(NDIM), U(NDIM), Vavg(NDIM), rho, mu, kappaLam, dWall
      real(kind=RP) :: x(NIN), xp(NIN), xm(NIN), h, Jan_wm(NDIM,NIN), Jfd(NDIM,NIN)
      real(kind=RP) :: dF_dU(NDIM,NDIM), dF_drho(NDIM), dF_dmu(NDIM), Fp(NDIM), Fm(NDIM), F1(NDIM), F2(NDIM)
      real(kind=RP) :: err, maxJ, errSeed, maxF, y0_save, utau, Fn(NCONS)
      integer       :: k, fID, i, j, c, s, law, wallFuncIndex_save
      logical       :: finite

      ok = .true.
      if ( .not. allocated(wallFaceID) ) return
      if ( useAverageV ) return

      wallFuncIndex_save = wallFuncIndex
      y0_save            = y0
      Vavg               = 0.0_RP

      do law = 1, 2
         if ( law == 1 ) then
            wallFuncIndex = STD_WALL
         else
            wallFuncIndex = ABL_WALL
            if ( y0 <= 0.0_RP ) y0 = 1.0e-3_RP
         end if
         err = 0.0_RP ; maxJ = 0.0_RP ; errSeed = 0.0_RP ; maxF = 0.0_RP ; finite = .true.

         do k = 1, size(wallFaceID)
            fID = wallFaceID(k)
            associate( f => sem % mesh % faces(fID) )
            do j = 0, f % Nf(2) ; do i = 0, f % Nf(1)
               call WallGetFaceConnectedQ(sem % mesh, f, Qwm, xwm, k, i, j)
               call get_laminar_mu_kappa(Qwm, mu, kappaLam)
               dWall = norm2(xwm - f % geom % x(:,i,j))
               nHat  = f % geom % normal(:,i,j)
               rho   = Qwm(IRHO)

               do s = 1, size(SCALES)
                  if ( (law == 2) .and. (s > 1) ) exit
                  U = SCALES(s) * Qwm(IRHOU:IRHOW) / rho
                  x = [U, rho, mu]
                  utau = 0.05_RP
                  call WallViscousFlux_Jacobian(U, dWall, nHat, rho, mu, Vavg, utau, dF_dU, dF_drho, dF_dmu)
                  Jan_wm(:,1:NDIM) = dF_dU ; Jan_wm(:,NDIM+1) = dF_drho ; Jan_wm(:,NDIM+2) = dF_dmu

                  do c = 1, NIN
                     if ( c <= NDIM ) then
                        h = 1.0e-6_RP * maxval(abs(U))      ! (a velocity component may vanish)
                     else
                        h = 1.0e-6_RP * abs(x(c))           ! rho, mu
                     end if
                     xp = x ; xp(c) = xp(c) + h
                     xm = x ; xm(c) = xm(c) - h
                     Fp = WMFlux(xp, 0.05_RP, dWall, nHat) ; Fm = WMFlux(xm, 0.05_RP, dWall, nHat)
                     Jfd(:,c) = (Fp - Fm) / (2.0_RP * h)
                  end do
                  err  = max(err,  maxval(abs(Jan_wm - Jfd)) / max(maxval(abs(Jfd)), tiny(1.0_RP)))
                  maxJ = max(maxJ, maxval(abs(Jfd)))
!
!                 Seed independence
                  F1 = WMFlux(x, 1.0e-3_RP, dWall, nHat)
                  F2 = WMFlux(x, 1.0_RP, dWall, nHat)
                  errSeed = max(errSeed, maxval(abs(F1 - F2)) / max(maxval(abs(F1)), tiny(1.0_RP)))
               end do
!
!              Velocity normal to the wall: no parallel velocity
               Fn = 0.0_RP ; utau = 0.05_RP
               call WallViscousFlux(nHat, dWall, nHat, rho, mu, Vavg, Fn, utau)
               if ( any(Fn /= Fn) .or. maxval(abs(Fn)) > 0.0_RP ) finite = .false.
            end do              ; end do
            end associate
         end do

         if ( law == 1 ) then
            write(STD_OUT,'(A)')        "   Wall model (Reichardt) pointwise checks:"
         else
            write(STD_OUT,'(A)')        "   Wall model (ABL) pointwise checks:"
         end if
         write(STD_OUT,'(A,ES12.4)') "      dFwm/d(U,rho,mu) vs. central FD (relative)  : ", err
         write(STD_OUT,'(A,ES12.4)') "      flux, seed 1e-3 vs. seed 1 (relative)       : ", errSeed
         write(STD_OUT,'(A,L2)')     "      zero flux for a velocity normal to the wall :", finite
         ok = ok .and. (err < TOL_PW) .and. (errSeed < TOL_SEED) .and. finite
      end do

      wallFuncIndex = wallFuncIndex_save
      y0            = y0_save

   end function PointwiseChecksWallModel
!
!  Wall-model flux (momentum components) for the inputs xx = [U, rho, mu], from the seed u_tau = seed
   function WMFlux(xx, seed, dWall, nHat) result(F)
      use WallFunctionBC, only: WallViscousFlux
      implicit none
      real(kind=RP), intent(in) :: xx(NDIM+2), seed, dWall, nHat(NDIM)
      real(kind=RP)             :: F(NDIM)
      real(kind=RP)             :: flux(NCONS), ut, Vavg(NDIM)
      flux = 0.0_RP ; ut = seed ; Vavg = 0.0_RP
      call WallViscousFlux(xx(1:NDIM), dWall, nHat, xx(NDIM+1), xx(NDIM+2), Vavg, flux, ut)
      F = flux(IRHOU:IRHOW)
   end function WMFlux
#if defined(SPALARTALMARAS)
!
!  --------------------------------------------------------------------------
!  Pointwise Jacobians of the SA solver vs. central finite differences:
!     * source term, at constant gradients (all the element nodes)
!     * viscous flux, dF/dQ and dF/d∇Q (all the element nodes)
!     * Lax-Friedrichs flux, dF*/dQL and dF*/dQR (all the interior face nodes)
!  Errors are relative to the largest entry of each Jacobian.
!  --------------------------------------------------------------------------
   logical function PointwiseChecksSA(sem) result(ok)
      use Physics_NSSA              , only: ViscousJacobian, ViscousFlux_STATE, SA_Viscosities
      use SpallartAlmarasTurbulence , only: SAmodel, SA_SOURCE_JAC_FULL
      use RiemannSolvers_NSSA       , only: RiemannSolver, RiemannSolver_dFdQ
      use VariableConversion        , only: get_laminar_mu_kappa
      use MeshTypes                 , only: HMESH_INTERIOR
      implicit none
      type(DGSem), intent(inout) :: sem
      real(kind=RP), parameter :: TOL_PW = 1.0e-6_RP
      real(kind=RP) :: Q(NCONS), Qp(NCONS), Qm(NCONS), grad(NCONS,NDIM), gp(NCONS,NDIM), gm(NCONS,NDIM)
      real(kind=RP) :: dS(NCONS,NCONS), dSfd(NCONS,NCONS), Sp(NCONS), Sm(NCONS)
      real(kind=RP) :: dfdg(NCONS,NCONS,NDIM,NDIM), dfdq(NCONS,NCONS,NDIM), Fp(NCONS,NDIM), Fm(NCONS,NDIM)
      real(kind=RP) :: dFn(NCONS,NCONS), fp1(NCONS), fm1(NCONS), QL(NCONS), QR(NCONS)
      real(kind=RP) :: h, errS, maxS, errQ, maxQ, errG, maxG, errR, maxR
      integer       :: eID, fID, i, j, k, c, d, side

      errS = 0 ; maxS = 0 ; errQ = 0 ; maxQ = 0 ; errG = 0 ; maxG = 0 ; errR = 0 ; maxR = 0

      do eID = 1, sem % mesh % no_of_elements
         associate( e => sem % mesh % elements(eID) )
         do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
            Q = e % storage % Q(:,i,j,k)
            grad(:,IX) = e % storage % U_x(:,i,j,k)
            grad(:,IY) = e % storage % U_y(:,i,j,k)
            grad(:,IZ) = e % storage % U_z(:,i,j,k)
!
!           Source term
!           -----------
            call SAmodel % ComputeSourceJacobian(Q, grad(:,IX), grad(:,IY), grad(:,IZ), e % geom % dWall(i,j,k), &
                                                 SA_SOURCE_JAC_FULL, dS)
            do c = 1, NCONS
               h  = 1.0e-6_RP * max(1.0_RP, abs(Q(c)))
               Qp = Q ; Qp(c) = Q(c) + h
               Qm = Q ; Qm(c) = Q(c) - h
               call Source(Qp, grad, e % geom % dWall(i,j,k), Sp)
               call Source(Qm, grad, e % geom % dWall(i,j,k), Sm)
               dSfd(:,c) = (Sp - Sm) / (2.0_RP * h)
            end do
            errS = max(errS, maxval(abs(dS - dSfd))) ; maxS = max(maxS, maxval(abs(dSfd)))
!
!           Viscous flux
!           ------------
            call ViscousJacobian(Q, grad(:,IX), grad(:,IY), grad(:,IZ), dfdg, dfdq)
            do c = 1, NCONS
               h  = 1.0e-6_RP * max(1.0_RP, abs(Q(c)))
               Qp = Q ; Qp(c) = Q(c) + h
               Qm = Q ; Qm(c) = Q(c) - h
               call Flux(Qp, grad, Fp)
               call Flux(Qm, grad, Fm)
               errQ = max(errQ, maxval(abs(dfdq(:,c,:) - (Fp - Fm) / (2.0_RP * h))))
               maxQ = max(maxQ, maxval(abs(dfdq(:,c,:))))
               do d = 1, NDIM
                  h  = 1.0e-6_RP * max(1.0_RP, abs(grad(c,d)))
                  gp = grad ; gp(c,d) = grad(c,d) + h
                  gm = grad ; gm(c,d) = grad(c,d) - h
                  call Flux(Q, gp, Fp)
                  call Flux(Q, gm, Fm)
                  errG = max(errG, maxval(abs(dfdg(:,c,d,:) - (Fp - Fm) / (2.0_RP * h))))
                  maxG = max(maxG, maxval(abs(dfdg(:,c,d,:))))
               end do
            end do
         end do                ; end do                ; end do
         end associate
      end do
!
!     Lax-Friedrichs flux
!     -------------------
      do fID = 1, size(sem % mesh % faces)
         associate( f => sem % mesh % faces(fID) )
         if ( f % faceType /= HMESH_INTERIOR ) cycle
         do j = 0, f % Nf(2) ; do i = 0, f % Nf(1)
            do side = 1, 2
               call RiemannSolver_dFdQ(f % storage(1) % Q(:,i,j), f % storage(2) % Q(:,i,j), f % geom % normal(:,i,j), dFn, side)
               do c = 1, NCONS
                  QL = f % storage(1) % Q(:,i,j) ; QR = f % storage(2) % Q(:,i,j)
                  if (side == 1) then
                     h = 1.0e-6_RP * max(1.0_RP, abs(QL(c))) ; QL(c) = QL(c) + h
                  else
                     h = 1.0e-6_RP * max(1.0_RP, abs(QR(c))) ; QR(c) = QR(c) + h
                  end if
                  call RiemannSolver(QL, QR, f % geom % normal(:,i,j), f % geom % t1(:,i,j), f % geom % t2(:,i,j), fp1)
                  if (side == 1) then
                     QL(c) = QL(c) - 2.0_RP * h
                  else
                     QR(c) = QR(c) - 2.0_RP * h
                  end if
                  call RiemannSolver(QL, QR, f % geom % normal(:,i,j), f % geom % t1(:,i,j), f % geom % t2(:,i,j), fm1)
                  errR = max(errR, maxval(abs(dFn(:,c) - (fp1 - fm1) / (2.0_RP * h))))
                  maxR = max(maxR, maxval(abs(dFn(:,c))))
               end do
            end do
         end do              ; end do
         end associate
      end do

!     (the maxima can vanish, e.g. the viscous flux at p = 0 with IIPG, where the gradient is zero)
      maxS = max(maxS, tiny(1.0_RP)) ; maxQ = max(maxQ, tiny(1.0_RP))
      maxG = max(maxG, tiny(1.0_RP)) ; maxR = max(maxR, tiny(1.0_RP))
      write(STD_OUT,'(A)') "   Pointwise SA Jacobians vs. central finite differences (relative to max|J|):"
      write(STD_OUT,'(A,ES12.4)') "      source term dS/dQ (constant gradients) : ", errS / maxS
      write(STD_OUT,'(A,ES12.4)') "      viscous flux dF/dQ                     : ", errQ / maxQ
      write(STD_OUT,'(A,ES12.4)') "      viscous flux dF/d∇Q                    : ", errG / maxG
      write(STD_OUT,'(A,ES12.4)') "      Lax-Friedrichs flux dF*/dQ             : ", errR / maxR

      ok = (errS / maxS < TOL_PW) .and. (errQ / maxQ < TOL_PW) .and. (errG / maxG < TOL_PW) .and. (errR / maxR < TOL_PW) &
           .and. (maxS > 0.0_RP)

   end function PointwiseChecksSA

   subroutine Source(Q, grad, dWall, S)
!     SA source term as in the time derivative (TimeDerivative_ComputeQDot)
      use SpallartAlmarasTurbulence , only: SAmodel
      use VariableConversion        , only: get_laminar_mu_kappa
      implicit none
      real(kind=RP), intent(in)  :: Q(NCONS), grad(NCONS,NDIM), dWall
      real(kind=RP), intent(out) :: S(NCONS)
      real(kind=RP) :: mu, kappa
      call get_laminar_mu_kappa(Q, mu, kappa)
      call SAmodel % ComputeSourceTerms(Q(IRHOTHETA), mu / dimensionless % mu / Q(IRHO), Q(IRHO), dWall, Q, &
                                        grad(:,IX), grad(:,IY), grad(:,IZ), S)
   end subroutine Source

   subroutine Flux(Q, grad, F)
!     SA viscous flux with the viscosities of the time derivative
      use Physics_NSSA              , only: ViscousFlux_STATE, SA_Viscosities
      implicit none
      real(kind=RP), intent(in)  :: Q(NCONS), grad(NCONS,NDIM)
      real(kind=RP), intent(out) :: F(NCONS,NDIM)
      real(kind=RP) :: mu, kappa, eta
      call SA_Viscosities(Q, mu, kappa, eta)
      call ViscousFlux_STATE(NCONS, NCONS, Q, grad(:,IX), grad(:,IY), grad(:,IZ), mu, eta, kappa, F)
   end subroutine Flux
#endif
!
!  --------------------------------------------------------------------------
!  Largest discrepancy for each (row equation, column equation) pair
!  --------------------------------------------------------------------------
   subroutine ReportByEquation(Jdiff, scale)
      implicit none
      real(kind=RP), intent(in) :: Jdiff(:,:), scale
      real(kind=RP) :: errEq(NCONS,NCONS,2)
      integer :: row, col, eqR, eqC, ijkl(4), blk

      errEq = 0.0_RP
      do col = 1, nDOF ; do row = 1, nDOF
         associate( eR => sem % mesh % elements(elemOf(row)), eC => sem % mesh % elements(elemOf(col)) )
         ijkl = local2ijk(row - firstIdx(elemOf(row)) + 1, NCONS, eR % Nxyz(1), eR % Nxyz(2), eR % Nxyz(3)) ; eqR = ijkl(1)
         ijkl = local2ijk(col - firstIdx(elemOf(col)) + 1, NCONS, eC % Nxyz(1), eC % Nxyz(2), eC % Nxyz(3)) ; eqC = ijkl(1)
         end associate
         blk = merge(1, 2, elemOf(row) == elemOf(col))
         errEq(eqR,eqC,blk) = max(errEq(eqR,eqC,blk), abs(Jdiff(row,col)))
      end do           ; end do

      write(STD_OUT,'(A)') "   max|Jan - Jnum|/max|J| by (row eq, column eq), diagonal blocks:"
      do eqR = 1, NCONS
         write(STD_OUT,'(6X,*(ES10.2))') errEq(eqR,:,1) / scale
      end do
      write(STD_OUT,'(A)') "   max|Jan - Jnum|/max|J| by (row eq, column eq), off-diagonal blocks:"
      do eqR = 1, NCONS
         write(STD_OUT,'(6X,*(ES10.2))') errEq(eqR,:,2) / scale
      end do

   end subroutine ReportByEquation
!
!  --------------------------------------------------------------------------
!  Print where the largest discrepancy is
!  --------------------------------------------------------------------------
   subroutine ReportEntry(blockType, rc, Jnum_rc)
      implicit none
      character(len=*), intent(in) :: blockType
      integer,          intent(in) :: rc(2)
      real(kind=RP),    intent(in) :: Jnum_rc
      integer :: ijklRow(4), ijklCol(4), eRow, eCol

      eRow = elemOf(rc(1)) ; eCol = elemOf(rc(2))
      associate( eR => sem % mesh % elements(eRow), eC => sem % mesh % elements(eCol) )
      ijklRow = local2ijk(rc(1) - firstIdx(eRow) + 1, NCONS, eR % Nxyz(1), eR % Nxyz(2), eR % Nxyz(3))
      ijklCol = local2ijk(rc(2) - firstIdx(eCol) + 1, NCONS, eC % Nxyz(1), eC % Nxyz(2), eC % Nxyz(3))
      end associate
      write(STD_OUT,'(7X,A,A,I0,A,4(1X,I0),A,I0,A,4(1X,I0),A,ES12.4)') blockType, ": row in element ", eRow, &
            " (eq,i,j,k) =", ijklRow, ", column in element ", eCol, " (eq,i,j,k) =", ijklCol, ", Jnum = ", Jnum_rc

   end subroutine ReportEntry
!
!  --------------------------------------------------------------------------
!  Default values of the main keywords (as CheckInputIntegrity in main.f90)
!  --------------------------------------------------------------------------
   subroutine SetDefaultKeywords(controlVariables)
      use FTObjectClass, only: FTObject
      implicit none
      type(FTValueDictionary), intent(inout) :: controlVariables
      class(FTObject), pointer :: obj

      obj => controlVariables % objectForKey(saveGradientsToSolutionKey)
      if ( .not. associated(obj) ) call controlVariables % addValueForKey(".false.", saveGradientsToSolutionKey)
      obj => controlVariables % objectForKey(saveSensorToSolutionKey)
      if ( .not. associated(obj) ) call controlVariables % addValueForKey(".false.", saveSensorToSolutionKey)
      obj => controlVariables % objectForKey(discretizationNodesKey)
      if ( .not. associated(obj) ) call controlVariables % addValueForKey("Gauss", discretizationNodesKey)
      obj => controlVariables % objectForKey(inviscidDiscretizationKey)
      if ( .not. associated(obj) ) call controlVariables % addValueForKey("Standard", inviscidDiscretizationKey)
      obj => controlVariables % objectForKey(viscousDiscretizationKey)
      if ( .not. associated(obj) ) call controlVariables % addValueForKey("BR1", viscousDiscretizationKey)
      obj => controlVariables % objectForKey(splitFormKey)
      if ( .not. associated(obj) ) call controlVariables % addValueForKey("Ducros", splitFormKey)
      obj => controlVariables % objectForKey(readPartitioningKey)
      if ( .not. associated(obj) ) call controlVariables % addValueForKey(".false.", readPartitioningKey)

   end subroutine SetDefaultKeywords

end program TestAnalyticalJacobian
