!
!//////////////////////////////////////////////////////////////////////
!
!     KernelTimers.f90
!
!     Wall-clock timers for the parts of the Navier-Stokes right-hand
!     side (prolongation, BR1 gradients, volume integral, face fluxes,
!     surface integral, ...). The same timers run in the CPU (OpenMP)
!     and GPU (OpenACC) builds, so the cost of each part can be
!     compared between them.
!
!     Compiled in only with -DKERNEL_TIMERS (make ... TIMERS=YES).
!     Otherwise every routine here is empty and the solver is unchanged.
!
!     The timers only count after KT_Begin is called (the Navier-Stokes
!     main program does so just before the time loop), so set-up work
!     and other solvers that share these routines are not timed.
!
!     How the timing works:
!       * GPU: before reading the clock, '!$acc wait' waits for all
!         queued kernels, so each block measures the kernels it
!         launched and not only the launch.
!       * CPU: '!$omp barrier' waits for all threads, and only the
!         master thread reads the clock. KT_Start / KT_Stop must
!         therefore be called by all threads of a parallel region
!         (never from inside '!$omp single' or '!$omp master').
!     Both synchronizations add a little time; compare the
!     'Solver efficiency' of a TIMERS=YES build with a normal build.
!
!//////////////////////////////////////////////////////////////////////
!
module KernelTimers
   use SMConstants, only: RP
   implicit none

   private
   public KT_Begin, KT_Start, KT_Stop, KT_Report

   integer, parameter, public :: KT_TIMELOOP     = 1
   integer, parameter, public :: KT_RHS          = 2
   integer, parameter, public :: KT_PROLONG      = 3
   integer, parameter, public :: KT_GRAD_LOCAL   = 4
   integer, parameter, public :: KT_GRAD_LIFT    = 5
   integer, parameter, public :: KT_VISCOSITY    = 6
   integer, parameter, public :: KT_VOLUME       = 7
   integer, parameter, public :: KT_FACE_FLUX    = 8
   integer, parameter, public :: KT_SURFACE      = 9
   integer, parameter, public :: KT_MPI_FACES    = 10
   integer, parameter, public :: KT_SOURCES      = 11
   integer, parameter         :: KT_NEVENTS      = 11

   character(len=48), parameter :: KT_NAMES(KT_NEVENTS) = [character(len=48) :: &
      "Time loop (total)",                    &
      "RHS: ComputeTimeDerivative (total)",   &
      "Prolongation to faces + BC states",    &
      "BR1: local gradients",                 &
      "BR1: lifting",                         &
      "Viscosity (elements + faces)",         &
      "Volume integral (split fluxes, fused)",&
      "Face fluxes (Riemann + BR1 viscous)",  &
      "Surface integral",                     &
      "MPI faces (fluxes + surface integral)",&
      "Source terms + final sync"             ]

   logical       :: kt_active = .false.
   integer(kind=8) :: kt_rate = 1
   integer(kind=8) :: kt_tstart(KT_NEVENTS) = 0
   real(kind=RP) :: kt_elapsed(KT_NEVENTS) = 0.0_RP
   integer       :: kt_calls(KT_NEVENTS)   = 0

contains

   subroutine KT_Sync()
#ifdef KERNEL_TIMERS
#ifdef _OPENACC
      !$acc wait
#endif
!$omp barrier
#endif
   end subroutine KT_Sync
!
!  Reset all timers and switch them on. Call once, outside any parallel region.
!
   subroutine KT_Begin()
#ifdef KERNEL_TIMERS
      integer(kind=8) :: count
      call system_clock(count, kt_rate)
      kt_tstart  = 0
      kt_elapsed = 0.0_RP
      kt_calls   = 0
      kt_active  = .true.
#endif
   end subroutine KT_Begin

   subroutine KT_Start(id)
      integer, intent(in) :: id
#ifdef KERNEL_TIMERS
      integer(kind=8) :: count
      if (.not. kt_active) return
      call KT_Sync()
!$omp master
      call system_clock(count)
      kt_tstart(id) = count
!$omp end master
#endif
   end subroutine KT_Start

   subroutine KT_Stop(id)
      integer, intent(in) :: id
#ifdef KERNEL_TIMERS
      integer(kind=8) :: count
      if (.not. kt_active) return
      call KT_Sync()
!$omp master
      call system_clock(count)
      kt_elapsed(id) = kt_elapsed(id) + real(count - kt_tstart(id), RP) / real(kt_rate, RP)
      kt_calls(id)   = kt_calls(id) + 1
!$omp end master
#endif
   end subroutine KT_Stop
!
!  Print the table to standard output and to 'fileName'. Switches the timers off.
!  Call once, outside any parallel region, after the time loop.
!
   subroutine KT_Report(nSteps, fileName)
      integer,          intent(in) :: nSteps
      character(len=*), intent(in) :: fileName
#ifdef KERNEL_TIMERS
      integer       :: fid
      if (.not. kt_active) return
      kt_active = .false.
      call KT_Write(6, nSteps)
      open(newunit=fid, file=trim(fileName), status="replace", action="write")
      call KT_Write(fid, nSteps)
      close(fid)
      write(6,'(A,A)') " Kernel timers written to ", trim(fileName)
#endif
   end subroutine KT_Report

   subroutine KT_Write(fid, nSteps)
      integer, intent(in) :: fid, nSteps
      integer       :: id
      real(kind=RP) :: rhs, parts, perStep
      character(len=48) :: label
      character(len=*), parameter :: fmt = '(A48,1X,I10,1X,ES12.4,1X,ES12.4,1X,F8.2)'

      rhs = kt_elapsed(KT_RHS)
      write(fid,'(A)') "# HORSES3D kernel timers (wall clock, seconds)"
#ifdef _OPENACC
      write(fid,'(A)') "# build: GPU (OpenACC)"
#else
      write(fid,'(A)') "# build: CPU"
#endif
      write(fid,'(A,I0)') "# time steps: ", nSteps
      label = "# region"
      write(fid,'(A48,1X,A10,1X,A12,1X,A12,1X,A8)') label, "calls", "total [s]", "per step [s]", "% RHS"
      parts = 0.0_RP
      do id = 1, KT_NEVENTS
         perStep = kt_elapsed(id) / real(max(nSteps,1), RP)
         write(fid,fmt) KT_NAMES(id), kt_calls(id), kt_elapsed(id), perStep, 100.0_RP * kt_elapsed(id) / max(rhs, tiny(rhs))
         if (id >= KT_PROLONG) parts = parts + kt_elapsed(id)
      end do
      label = "RHS not covered by the regions above"
      write(fid,fmt) label, kt_calls(KT_RHS), rhs - parts, &
                     (rhs - parts) / real(max(nSteps,1), RP), 100.0_RP * (rhs - parts) / max(rhs, tiny(rhs))
      label = "Time loop outside RHS (RK update, monitors, I/O)"
      write(fid,fmt) label, kt_calls(KT_TIMELOOP), &
                     kt_elapsed(KT_TIMELOOP) - rhs, (kt_elapsed(KT_TIMELOOP) - rhs) / real(max(nSteps,1), RP), &
                     100.0_RP * (kt_elapsed(KT_TIMELOOP) - rhs) / max(rhs, tiny(rhs))
   end subroutine KT_Write

end module KernelTimers
