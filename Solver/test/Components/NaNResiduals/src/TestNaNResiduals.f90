!
!  Unit test of the NaN stop of the time integrator.
!
!  A. ContainsNaN and IsNaNBits (Solver/src/libs/foundation/Utilities.f90), used by IntegrateInTime
!     and ComputeMaxResiduals: finite values, a NaN in any position, all NaN, a NaN after a large
!     finite value, +Infinity (which is not NaN) and NaNs of any sign and mantissa, checked on the
!     bits (IsNaNBits does not depend on the compiler's floating point options, e.g. -Ofast).
!
!  B. ComputeMaxResiduals (Solver/src/libs/discretization/DGSEMClass.f90) on a minimal mesh
!     (two elements with only QDot allocated). max(), the OpenMP/OpenACC max-reductions and
!     MPI_MAX do not propagate NaN reliably, so ComputeMaxResiduals sets a flag explicitly. Checks:
!     B1. Finite QDot: the residuals are the maximum of |QDot| per component, and not NaN.
!     B2. A NaN in QDot of ONE element: all the residuals are NaN, so the time integrator stops
!         (and a steady run cannot announce a false convergence).
!     B3. As B2 with the NaN only in rank 0 of an MPI run (run with mpirun -np 2): every rank must
!         get NaN residuals, so that all of them leave the time loop at the same iteration.
!
program TestNaNResiduals
   use SMConstants,      only: RP
   use MPI_Process_Info, only: MPI_Process
   use Utilities,        only: ContainsNaN, IsNaNBits
   use PhysicsStorage,   only: NCONS
   use HexMeshClass,     only: HexMesh
   use DGSEMClass,       only: ComputeMaxResiduals
   use, intrinsic :: iso_fortran_env, only: int64
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, &
                                            ieee_get_halting_mode, ieee_set_halting_mode, ieee_set_flag, ieee_invalid
   implicit none

   integer, parameter :: nElem = 2, N = 2
   type(HexMesh)      :: mesh
   real(RP)           :: res(NCONS), nan, inf
   integer            :: nfail, i, id
   logical            :: oldHalting   ! Original trap mode for invalid operations

   call MPI_Process % Init

   nan   = ieee_value(1.0_RP, ieee_quiet_nan)
   inf   = ieee_value(1.0_RP, ieee_positive_inf)
   nfail = 0

!  ---- A. ContainsNaN ----
   res = 0.0_RP
   call expect(.not. ContainsNaN(res), "A1. zeros")
   res = 1.0_RP
   res(1) = 1.0e-300_RP ; res(NCONS) = 1.0e300_RP
   call expect(.not. ContainsNaN(res), "A2. finite values")
   do i = 1, NCONS
      res = 1.0_RP
      res(i) = nan
      call expect(ContainsNaN(res), "A3. single NaN in position "//char(48+i))
   end do
   res = nan
   call expect(ContainsNaN(res), "A4. all NaN")
   res = 1.0_RP ; res(1) = 1.0e10_RP ; res(NCONS) = nan
   call expect(ContainsNaN(res), "A5. NaN after a large finite value")
   res = 1.0_RP ; res(2) = inf
   call expect(.not. ContainsNaN(res), "A6. Infinity is not NaN")
   call expect(IsNaNBits(transfer(int(Z'7FF8000000000000', int64), 1.0_RP)), "A7. quiet NaN (bits)")
   call expect(IsNaNBits(transfer(ibset(int(Z'7FF8000000000001', int64), 63), 1.0_RP)), "A8. negative NaN with payload (bits)")
   call expect(.not. IsNaNBits(transfer(int(Z'7FF0000000000000', int64), 1.0_RP)), "A9. +Infinity (bits)")
   call expect(.not. IsNaNBits(transfer(ibset(int(Z'7FF0000000000000', int64), 63), 1.0_RP)), "A10. -Infinity (bits)")
   call expect(.not. IsNaNBits(huge(1.0_RP)) .and. .not. IsNaNBits(-tiny(1.0_RP)), "A11. extreme finite values (bits)")

!  ---- B. ComputeMaxResiduals ----
!  ComputeMaxResiduals has an OpenACC kernel with present(mesh): this mesh only exists on the host,
!  so in GPU builds B is skipped. In those builds only A runs (host code): the kernel itself is NOT
!  covered by this test.
#ifdef _OPENACC
   print '(A)', "  SKIP  B. ComputeMaxResiduals (OpenACC build: the test mesh is not on the device)"
#else
!  DEBUG builds trap invalid operations (-ffpe-trap=invalid): do not halt on the NaNs created on purpose,
!  and restore the original mode afterwards (RELEASE builds do not trap)
   call ieee_get_halting_mode(ieee_invalid, oldHalting)
   call ieee_set_halting_mode(ieee_invalid, .false.)
   allocate(mesh % elements(nElem))
   do id = 1, nElem
      mesh % elements(id) % Nxyz = N
      allocate(mesh % elements(id) % storage)
      allocate(mesh % elements(id) % storage % QDotNS(NCONS, 0:N, 0:N, 0:N))
      mesh % elements(id) % storage % QDotNS = 0.0_RP
      mesh % elements(id) % storage % QDot => mesh % elements(id) % storage % QDotNS
   end do

!  B1. Finite values (different rank offsets: the global maximum is checked)
   mesh % elements(1) % storage % QDot(2, 1, 1, 1) = -3.0_RP
   mesh % elements(2) % storage % QDot(NCONS, 0, 1, 2) = 7.0_RP
   res = ComputeMaxResiduals(mesh)
   call expect(.not. ContainsNaN(res), "B1a. finite QDot: residuals are not NaN")
   call expect(res(2) >= 3.0_RP .and. res(NCONS) >= 7.0_RP, "B1b. finite QDot: maxima are found")

!  B2. NaN in a single element/component. The rest is finite and larger than 0, so a max() that
!      discards the NaN would return a finite residual.
   mesh % elements(2) % storage % QDot(1, 2, 0, 1) = nan
   res = ComputeMaxResiduals(mesh)
   call expect(all(res /= res), "B2. NaN in one element: all the residuals are NaN")

!  B3. NaN only in rank 0 (if there is a single process, it is B2 again)
   mesh % elements(2) % storage % QDot(1, 2, 0, 1) = 0.0_RP
   if (MPI_Process % rank == 0) mesh % elements(1) % storage % QDot(NCONS, N, N, N) = nan
   res = ComputeMaxResiduals(mesh)
   call expect(all(res /= res), "B3. NaN only in rank 0: all the ranks get NaN residuals")

!  Clear the invalid flag raised by the NaNs and restore the trap, so that nothing after this point halts
   call ieee_set_flag(ieee_invalid, .false.)
   call ieee_set_halting_mode(ieee_invalid, oldHalting)
#endif

   call MPI_Process % Close

   if (nfail == 0) then
      print '(A)', "TestNaNResiduals: all checks passed"
   else
      print '(A,I0,A)', "TestNaNResiduals: ", nfail, " check(s) FAILED"
      error stop 1
   end if

contains

   subroutine expect(ok, label)
      logical,          intent(in) :: ok
      character(len=*), intent(in) :: label
      if (ok) then
         print '(2A)', "  PASS  ", label
      else
         print '(2A)', "  FAIL  ", label
         nfail = nfail + 1
      end if
   end subroutine expect

end program TestNaNResiduals
