!
!  Unit test of the NaN check used by the time integrator to stop the simulation when the
!  residuals are NaN (ContainsNaN, Solver/src/libs/foundation/Utilities.f90).
!
!  1. Finite residuals (zero, tiny, huge, negative): no NaN.
!  2. A NaN in any single position of the residuals vector is detected.
!  3. All entries NaN are detected.
!  4. A NaN placed after a large finite value is still reported.
!  5. +Infinity is not NaN (the run is stopped only for NaN).
!
program TestNaNResiduals
   use SMConstants,      only: RP
   use MPI_Process_Info, only: MPI_Process
   use Utilities,        only: ContainsNaN
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
   implicit none

   integer, parameter :: ncons = 5
   real(RP)           :: res(ncons), nan, inf
   integer            :: nfail, i

   call MPI_Process % Init

   nan   = ieee_value(1.0_RP, ieee_quiet_nan)
   inf   = ieee_value(1.0_RP, ieee_positive_inf)
   nfail = 0

   res = 0.0_RP
   call expect(.not. ContainsNaN(res), "1a. zeros")
   res = [1.0e-300_RP, 1.0e300_RP, -3.0_RP, 0.5_RP, 42.0_RP]
   call expect(.not. ContainsNaN(res), "1b. finite values")

   do i = 1, ncons
      res = [1.0_RP, 2.0_RP, 3.0_RP, 4.0_RP, 5.0_RP]
      res(i) = nan
      call expect(ContainsNaN(res), "2. single NaN in position "//char(48+i))
   end do

   res = nan
   call expect(ContainsNaN(res), "3. all NaN")

   res = [1.0e10_RP, 2.0_RP, 3.0_RP, 4.0_RP, nan]
   call expect(ContainsNaN(res), "4. NaN after a large finite value")

   res = [1.0_RP, inf, 3.0_RP, 4.0_RP, 5.0_RP]
   call expect(.not. ContainsNaN(res), "5. Infinity is not NaN")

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
