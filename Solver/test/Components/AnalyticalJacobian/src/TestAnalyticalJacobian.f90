!
!//////////////////////////////////////////////////////////////////////////////////////
!
!     Unit test: analytical vs. numerical Jacobian of the NS time derivative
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
!
!     On several MPI processes (only with BR1, i.e. block-Jacobi), both Jacobians are
!     computed into block-diagonal matrices, the diagonal blocks of the local elements
!     are compared, and the errors are reduced over the processes. This checks the MPI
!     faces (the neighbour terms of BR1 need data exchanged between processes).
!
!     Both Jacobians were also checked (on this case) against a second-order (central)
!     finite-difference Jacobian of ComputeTimeDerivative, column by column:
!        - analytical vs. central FD:                 ~5e-10 (relative to max|J|)
!        - numerical (EPS_NUM = 1e-8) vs. central FD: ~2e-7  (forward-difference error)
!        - numerical with its default step:           ~6e-3  (see EPS_NUM below)
!
!     Supported by the analytical Jacobian: Lax-Friedrichs, IP (SIPG) or BR1 (diagonal
!     blocks and Gauss-Lobatto nodes only), standard (non-split)
!     volume integral, state gradient variables, no LES/SVV/shock capturing. On
!     curved elements the analytical Jacobian is only approximate, so use affine
!     meshes.
!
!//////////////////////////////////////////////////////////////////////////////////////
!
program TestAnalyticalJacobian
   use SMConstants
   use FTValueDictionaryClass
   use PhysicsStorage            , only: NCONS, IRHO, IRHOU, IRHOW, IRHOE, CTD_IGNORE_MODE, ConstructPhysicsStorage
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
#ifdef HAS_HDF5
   use HDF5
#endif
#ifdef _HAS_MPI_
   use mpi
#endif
   implicit none

   procedure(UserDefinedStartup_f)     :: UserDefinedStartup
   procedure(UserDefinedFinalSetup_f)  :: UserDefinedFinalSetup

   real(kind=RP), parameter :: TOL     = 1.0e-6_RP   ! Relative to max|J|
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
   type(DenseBlockDiagMatrix_t) :: JanB, JnumB          ! Several MPI processes (block-diagonal only)
   logical                    :: severalProcs
   logical                    :: success
   integer                    :: initial_iteration, Nmax, ierr
   integer, allocatable       :: Nx(:), Ny(:), Nz(:)
   real(kind=RP)              :: initial_time, time
   integer                    :: nDOF, nElem, eID
   integer, allocatable       :: elemOf(:)            ! Element (local eID) of each matrix row/column
   integer, allocatable       :: firstIdx(:)          ! First matrix index of each local element
   real(kind=RP)              :: scale, errDiag, errOff, maxOff
   logical                    :: blockDiagonal        ! Only the diagonal blocks (BR1)
   character(len=LINE_LENGTH) :: viscousScheme

   call SetSolver(NAVIERSTOKES_SOLVER)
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
   blockDiagonal = ( trim(viscousScheme) == "BR1" )
   if ( severalProcs .and. .not. blockDiagonal ) then
      if ( MPI_Process % isRoot ) print*, "TestAnalyticalJacobian: several processes only with BR1 (block-diagonal)"
      error stop 1
   end if
   call UserDefinedFinalSetup(sem % mesh, thermodynamics, dimensionless, refValues)
   call sem % SetInitialCondition(controlVariables, initial_iteration, initial_time)
   time = initial_time
   sem % particles % active = .false.     ! No default value (main.f90 reads it from the control file)
!
!  Non-uniform state
!  -----------------
   call SetNonUniformState(sem)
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

   nElem = sem % mesh % no_of_elements
   nDOF  = NCONS * sem % NDOF
   allocate( firstIdx(nElem), elemOf(nDOF) )
   if ( .not. severalProcs ) then        ! (firstIdx is global with several processes)
      do eID = 1, nElem
         firstIdx(eID) = AnJac % firstIdx( sem % mesh % elements(eID) % GlobID )
         elemOf(firstIdx(eID) : firstIdx(eID) + AnJac % ndofelm_l(eID) - 1) = eID
      end do
   end if

   write(STD_OUT,'(A,I0,A,I0,A)') "TestAnalyticalJacobian: ", nElem, " elements, ", nDOF, " degrees of freedom"

   if ( severalProcs ) then
      call TestBlockDiagonalMPI
      call MPI_Process % Close
      stop
   end if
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

   if ( blockDiagonal ) then
      write(STD_OUT,'(A)') "   (BR1: only the diagonal blocks are computed and checked)"
      success = ( errDiag / scale <= TOL )
   else
      success = ( errDiag / scale <= TOL ) .and. ( errOff / scale <= TOL ) .and. ( maxOff > 0.0_RP )
   end if

   if ( .not. success ) then
      print*, "TestAnalyticalJacobian: FAILED"
      error stop 1
   end if
   print*, "TestAnalyticalJacobian: PASSED"

#ifdef HAS_HDF5
   call h5close_f(ierr)
#endif
   call MPI_Process % Close

contains
!
!  --------------------------------------------------------------------------
!  Several MPI processes: diagonal blocks of the local elements, errors reduced
!  over the processes
!  --------------------------------------------------------------------------
   subroutine TestBlockDiagonalMPI
      implicit none
      real(kind=RP) :: locVals(2), glbVals(2)
      integer       :: worstElem

      call JnumB % construct(num_of_Blocks = nElem)
      call NumJac % Configure(sem % mesh, NCONS, JnumB)
      call NumJac % Compute(sem, NCONS, time, JnumB, ComputeTimeDerivative, ComputeTimeDerivative, eps_in = EPS_NUM)

      call ScaleState(sem, 1.1_RP)
      call ComputeTimeDerivative(sem % mesh, sem % particles, time, CTD_IGNORE_MODE)
      call ScaleState(sem, 1.0_RP / 1.1_RP)

      call JanB % construct(num_of_Blocks = nElem)
      call AnJac % Configure(sem % mesh, NCONS, JanB)
      call AnJac % Compute(sem, NCONS, time, JanB, ComputeTimeDerivative, ComputeTimeDerivative, &
                           BlockDiagonalized = .true.)

      scale = 0.0_RP ; errDiag = 0.0_RP ; worstElem = 1
      do eID = 1, nElem
         scale = max(scale, maxval(abs(JnumB % Blocks(eID) % Matrix)))
         if ( maxval(abs(JanB % Blocks(eID) % Matrix - JnumB % Blocks(eID) % Matrix)) > errDiag ) then
            errDiag   = maxval(abs(JanB % Blocks(eID) % Matrix - JnumB % Blocks(eID) % Matrix))
            worstElem = eID
         end if
      end do
      write(STD_OUT,'(A,I0,A,ES12.4,A,I0)') "   process ", MPI_Process % rank, ": max|Jan - Jnum| = ", errDiag, &
                                            " in element ", sem % mesh % elements(worstElem) % globID
#ifdef _HAS_MPI_
      locVals = [scale, errDiag]
      call mpi_allreduce(locVals, glbVals, 2, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
      scale = glbVals(1) ; errDiag = glbVals(2)
#endif
      if ( MPI_Process % isRoot ) then
         write(STD_OUT,'(A,I0,A)')   "   (", MPI_Process % nProcs, " processes: only the diagonal blocks are computed and checked)"
         write(STD_OUT,'(A,ES12.4)') "   max|J| in the diagonal blocks           : ", scale
         write(STD_OUT,'(A,ES12.4)') "   max|Jan - Jnum|/max|J|, diagonal blocks : ", errDiag / scale
      end if

      if ( errDiag / scale > TOL ) then
         if ( MPI_Process % isRoot ) print*, "TestAnalyticalJacobian: FAILED"
         error stop 1
      end if
      if ( MPI_Process % isRoot ) print*, "TestAnalyticalJacobian: PASSED"

   end subroutine TestBlockDiagonalMPI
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
            rho = 1.0_RP + 0.15_RP * sin(a(1)*x(1)) * cos(a(2)*x(2)) + 0.05_RP * sin(a(3)*x(3))
!           The velocity components never vanish: |v·n| in the Lax-Friedrichs constant is not
!           differentiable at v·n = 0, where finite differences and the Jacobian legitimately differ
            u(1) = 1.0_RP + 0.30_RP * sin(a(2)*x(2) + 0.3_RP) * cos(a(3)*x(3))
            u(2) = 0.6_RP + 0.30_RP * cos(a(1)*x(1)) * sin(a(3)*x(3) + 0.7_RP)
            u(3) = 0.5_RP + 0.25_RP * sin(a(1)*x(1) + a(2)*x(2))
            T    = 1.0_RP + 0.30_RP * cos(a(1)*x(1) - 0.5_RP) * sin(a(2)*x(2) + a(3)*x(3))
            p    = rho * T / dimensionless % gammaM2       ! p = rho*T/(gamma M^2) (dimensionless)
            e % storage % Q(IRHO,i,j,k)        = rho
            e % storage % Q(IRHOU:IRHOW,i,j,k) = rho * u
            e % storage % Q(IRHOE,i,j,k)       = p * thermodynamics % InvGammaMinus1 + 0.5_RP * rho * sum(u*u)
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
      do col = 1, nDOF ; do row = 1, nDOF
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

      write(STD_OUT,'(A,ES12.4)') "   max|J| (numerical Jacobian)             : ", scale
      write(STD_OUT,'(A,ES12.4)') "   max|J| in the diagonal blocks           : ", maxDiag
      write(STD_OUT,'(A,ES12.4)') "   max|J| in the off-diagonal blocks       : ", maxOff
      write(STD_OUT,'(A,ES12.4)') "   max|Jan - Jnum|/max|J|, diagonal blocks : ", errDiag / scale
      call ReportEntry("diagonal",     worstDiag, Jref(worstDiag(1), worstDiag(2)))
      write(STD_OUT,'(A,ES12.4)') "   max|Jan - Jnum|/max|J|, off-diagonal    : ", errOff / scale
      call ReportEntry("off-diagonal", worstOff,  Jref(worstOff(1), worstOff(2)))

   end subroutine CompareMatrices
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
