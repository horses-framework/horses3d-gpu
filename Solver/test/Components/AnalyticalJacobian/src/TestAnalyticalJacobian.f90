!
!//////////////////////////////////////////////////////////////////////////////////////
!
!     Unit test: analytical Jacobian vs. finite differences of ComputeTimeDerivative
!
!     The NS solver is set up from the control file given as the first argument
!     (as horses3d.ns does). The state is replaced by a smooth non-uniform field
!     (density, velocity and temperature vary, so Sutherland's law matters), and:
!
!        1) Every column of the Jacobian dQdot/dQ is computed with central finite
!           differences of ComputeTimeDerivative (the operator the solver uses).
!        2) The full analytical Jacobian (diagonal and off-diagonal blocks) is
!           computed into a CSR matrix. This is done AFTER the finite differences,
!           so the face storage holds a perturbed state: the analytical Jacobian
!           must prolong the solution to the faces itself.
!        3) Both are compared entry by entry, separately for the diagonal blocks
!           and the off-diagonal (neighbour) blocks, relative to max|J|.
!
!     Supported by the analytical Jacobian: Lax-Friedrichs, IP, standard (non-split)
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
   use CSRMatrixClass            , only: csrMat_t
   use JacobianComputerClass     , only: local2ijk
#ifdef HAS_HDF5
   use HDF5
#endif
   implicit none

   procedure(UserDefinedStartup_f)     :: UserDefinedStartup
   procedure(UserDefinedFinalSetup_f)  :: UserDefinedFinalSetup

   real(kind=RP), parameter :: TOL      = 1.0e-6_RP   ! Relative to max|J|
   real(kind=RP), parameter :: REL_STEP = 1.0e-6_RP   ! Finite-difference step (relative)

   type(FTValueDictionary)    :: controlVariables
   type(DGSem)                :: sem
   type(AnJacobian_t)         :: AnJac
   type(csrMat_t)             :: A
   logical                    :: success
   integer                    :: initial_iteration, Nmax, ierr
   integer, allocatable       :: Nx(:), Ny(:), Nz(:)
   real(kind=RP)              :: initial_time, time
!
!  Global (matrix) numbering
!  -------------------------
   integer                    :: nDOF, nElem
   integer, allocatable       :: elemOf(:)            ! Element (local eID) of each matrix row/column
   integer, allocatable       :: firstIdx(:)          ! First matrix index of each local element
!
!  Compressed-column copy of the analytical Jacobian
!  -------------------------------------------------
   integer, allocatable       :: colPtr(:), rowIdx(:)
   real(kind=RP), allocatable :: colVal(:)
!
!  Comparison
!  ----------
   real(kind=RP), allocatable :: Rplus(:), Rminus(:), Jfd(:), Jan(:)
   real(kind=RP)              :: h, q0, scale, errDiag, errOff, maxDiag, maxOff, absDiff
   integer                    :: col, row, eID, loc, ijkl(4), k, worstDiag(2), worstOff(2)

   call SetSolver(NAVIERSTOKES_SOLVER)
   call MPI_Process % Init
#ifdef HAS_HDF5
   call h5open_f(ierr)
#endif

   if ( MPI_Process % doMPIAction ) then
      if ( MPI_Process % nProcs > 1 ) then
         print*, "TestAnalyticalJacobian: run on a single process"
         error stop 1
      end if
   end if
!
!  ***************************************
!  Set up the solver (as in horses3d.ns)
!  ***************************************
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
   call UserDefinedFinalSetup(sem % mesh, thermodynamics, dimensionless, refValues)
   call sem % SetInitialCondition(controlVariables, initial_iteration, initial_time)
   time = initial_time
   sem % particles % active = .false.     ! No default value (main.f90 reads it from the control file)
!
!  Non-uniform state
!  -----------------
   call SetNonUniformState(sem)
!
!  ****************
!  Global numbering
!  ****************
!
   call AnJac % Construct(sem % mesh, NCONS, controlVariables)

   nElem = sem % mesh % no_of_elements
   nDOF  = NCONS * sem % NDOF
   allocate( firstIdx(nElem), elemOf(nDOF) )
   do eID = 1, nElem
      firstIdx(eID) = AnJac % firstIdx( sem % mesh % elements(eID) % GlobID )
      elemOf(firstIdx(eID) : firstIdx(eID) + AnJac % ndofelm_l(eID) - 1) = eID
   end do

   write(STD_OUT,'(A,I0,A,I0,A)') "TestAnalyticalJacobian: ", nElem, " elements, ", nDOF, " degrees of freedom"
!
!  *****************************************************
!  Finite-difference Jacobian, one column at a time, and
!  comparison with the analytical one (computed below)
!  *****************************************************
!
   allocate( Rplus(nDOF), Rminus(nDOF), Jfd(nDOF), Jan(nDOF) )
!
!  The finite differences go first: the faces are left with a perturbed state
!  and the analytical Jacobian has to update them. Store the columns meanwhile.
!
   block
      real(kind=RP), allocatable :: JfdAll(:,:)
      allocate( JfdAll(nDOF, nDOF) )

      do col = 1, nDOF
         eID  = elemOf(col)
         loc  = col - firstIdx(eID) + 1
         associate( e => sem % mesh % elements(eID) )
         ijkl = local2ijk(loc, NCONS, e % Nxyz(1), e % Nxyz(2), e % Nxyz(3))
         q0   = e % storage % Q(ijkl(1), ijkl(2), ijkl(3), ijkl(4))
         h    = REL_STEP * max(1.0_RP, abs(q0))

         e % storage % Q(ijkl(1), ijkl(2), ijkl(3), ijkl(4)) = q0 + h
         call EvaluateResidual(Rplus)
         e % storage % Q(ijkl(1), ijkl(2), ijkl(3), ijkl(4)) = q0 - h
         call EvaluateResidual(Rminus)
         e % storage % Q(ijkl(1), ijkl(2), ijkl(3), ijkl(4)) = q0
         end associate

         JfdAll(:,col) = (Rplus - Rminus) / (2.0_RP * h)
      end do
!
!     **************************
!     Analytical Jacobian (full)
!     **************************
!
      call A % construct(num_of_Rows = nDOF, withMPI = .false.)
      call AnJac % Configure(sem % mesh, NCONS, A)
      call AnJac % Compute(sem, NCONS, time, A, ComputeTimeDerivative, ComputeTimeDerivative, &
                           BlockDiagonalized = .false.)
      call CSRToCSC(A, nDOF, colPtr, rowIdx, colVal)
!
!     **********
!     Comparison
!     **********
!
      scale   = maxval(abs(JfdAll))
      errDiag = 0.0_RP ; errOff = 0.0_RP
      maxDiag = 0.0_RP ; maxOff = 0.0_RP
      worstDiag = 0    ; worstOff = 0

      do col = 1, nDOF
         Jfd = JfdAll(:,col)
         Jan = 0.0_RP
         do k = colPtr(col), colPtr(col+1) - 1
            Jan(rowIdx(k)) = Jan(rowIdx(k)) + colVal(k)
         end do

         do row = 1, nDOF
            absDiff = abs(Jan(row) - Jfd(row))
            if ( elemOf(row) == elemOf(col) ) then
               maxDiag = max(maxDiag, abs(Jfd(row)))
               if ( absDiff > errDiag ) then
                  errDiag = absDiff ; worstDiag = [row, col]
               end if
            else
               maxOff = max(maxOff, abs(Jfd(row)))
               if ( absDiff > errOff ) then
                  errOff = absDiff ; worstOff = [row, col]
               end if
            end if
         end do
      end do
!
!     Report
!     ------
      write(STD_OUT,'(A,ES12.4)') "   max|J| (finite differences)            : ", scale
      write(STD_OUT,'(A,ES12.4)') "   max|J| in the diagonal blocks          : ", maxDiag
      write(STD_OUT,'(A,ES12.4)') "   max|J| in the off-diagonal blocks      : ", maxOff
      write(STD_OUT,'(A,ES12.4)') "   max|Jan - Jfd|/max|J|, diagonal blocks : ", errDiag / scale
      if ( errDiag > 0.0_RP ) call ReportEntry("diagonal", worstDiag, JfdAll(worstDiag(1), worstDiag(2)))
      write(STD_OUT,'(A,ES12.4)') "   max|Jan - Jfd|/max|J|, off-diagonal    : ", errOff / scale
      if ( errOff > 0.0_RP )  call ReportEntry("off-diagonal", worstOff, JfdAll(worstOff(1), worstOff(2)))
   end block

   if ( (errDiag / scale > TOL) .or. (errOff / scale > TOL) .or. (maxOff == 0.0_RP) ) then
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
!  R = Qdot(Q) in the matrix numbering
!  --------------------------------------------------------------------------
   subroutine EvaluateResidual(R)
      implicit none
      real(kind=RP), intent(out) :: R(:)
      integer :: eID, i, j, k, l, idx

      call ComputeTimeDerivative(sem % mesh, sem % particles, time, CTD_IGNORE_MODE)

      do eID = 1, sem % mesh % no_of_elements
         associate( e => sem % mesh % elements(eID) )
         idx = firstIdx(eID)
         do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1) ; do l = 1, NCONS
            R(idx) = e % storage % QDot(l,i,j,k)
            idx = idx + 1
         end do                ; end do                ; end do                ; end do
         end associate
      end do

   end subroutine EvaluateResidual
!
!  --------------------------------------------------------------------------
!  Compressed-column copy of a CSR matrix
!  --------------------------------------------------------------------------
   subroutine CSRToCSC(A, n, colPtr, rowIdx, colVal)
      implicit none
      type(csrMat_t),             intent(in)  :: A
      integer,                    intent(in)  :: n
      integer,       allocatable, intent(out) :: colPtr(:), rowIdx(:)
      real(kind=RP), allocatable, intent(out) :: colVal(:)
      integer :: row, k, nnz, c
      integer, allocatable :: next(:)

      nnz = A % Rows(n+1) - 1
      allocate( colPtr(n+1), rowIdx(nnz), colVal(nnz), next(n) )

      colPtr = 0
      do k = 1, nnz
         colPtr(A % Cols(k)+1) = colPtr(A % Cols(k)+1) + 1
      end do
      colPtr(1) = 1
      do c = 1, n
         colPtr(c+1) = colPtr(c+1) + colPtr(c)
      end do

      next = colPtr(1:n)
      do row = 1, n
         do k = A % Rows(row), A % Rows(row+1) - 1
            c = A % Cols(k)
            rowIdx(next(c)) = row
            colVal(next(c)) = A % Values(k)
            next(c) = next(c) + 1
         end do
      end do

   end subroutine CSRToCSC
!
!  --------------------------------------------------------------------------
!  Print where the largest discrepancy is
!  --------------------------------------------------------------------------
   subroutine ReportEntry(blockType, rc, Jfd_rc)
      implicit none
      character(len=*), intent(in) :: blockType
      integer,          intent(in) :: rc(2)
      real(kind=RP),    intent(in) :: Jfd_rc
      integer :: ijklRow(4), ijklCol(4), eRow, eCol

      eRow = elemOf(rc(1)) ; eCol = elemOf(rc(2))
      associate( eR => sem % mesh % elements(eRow), eC => sem % mesh % elements(eCol) )
      ijklRow = local2ijk(rc(1) - firstIdx(eRow) + 1, NCONS, eR % Nxyz(1), eR % Nxyz(2), eR % Nxyz(3))
      ijklCol = local2ijk(rc(2) - firstIdx(eCol) + 1, NCONS, eC % Nxyz(1), eC % Nxyz(2), eC % Nxyz(3))
      end associate
      write(STD_OUT,'(7X,A,A,I0,A,4(1X,I0),A,I0,A,4(1X,I0),A,ES12.4)') blockType, ": row in element ", eRow, &
            " (eq,i,j,k) =", ijklRow, ", column in element ", eCol, " (eq,i,j,k) =", ijklCol, ", Jfd = ", Jfd_rc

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
