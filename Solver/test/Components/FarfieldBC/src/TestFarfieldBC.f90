!
!//////////////////////////////////////////////////////////////////////////////////////
!
!     Unit test: characteristic farfield state (FarfieldBCClass, ComputeFarfieldState).
!
!     For a set of outward boundary normals and every flow regime at the boundary
!     (selected by the freestream normal velocity unInf and sound speed aInf), it checks:
!
!        1) Freestream preservation: Q = QInf  =>  Qext = QInf  (all regimes)
!        2) Supersonic inflow   (unInf < -aInf):       Qext = QInf
!        3) Supersonic outflow  (unInf >  aInf):       Qext = Q
!        4) Subsonic inflow     (-aInf < unInf < 0):   R+ from the interior; R-, entropy and
!                                                      tangential velocity from the freestream
!        5) Subsonic outflow    (0 < unInf < aInf):    R- from the freestream; R+, entropy and
!                                                      tangential velocity from the interior
!
!     with the Riemann invariants R+- = un +- 2a/(gamma-1) and the entropy p/rho^gamma.
!     The references are computed here from the primitive variables, independently of
!     the solver implementation.
!
!//////////////////////////////////////////////////////////////////////////////////////
!
program TestFarfieldBC
   use SMConstants
   use PhysicsStorage_NS, only: NCONS, IRHO, IRHOU, IRHOV, IRHOW, IRHOE
   use FarfieldBCClass,   only: ComputeFarfieldState
   implicit none

   real(kind=RP), parameter :: TOL   = 1.0e-12_RP
   real(kind=RP), parameter :: GAMMA = 1.4_RP
   integer,       parameter :: NO_OF_NORMALS = 5

   integer, parameter :: SUBSONIC_INFLOW = 1, SUBSONIC_OUTFLOW = 2, SUPERSONIC_INFLOW = 3, SUPERSONIC_OUTFLOW = 4
   character(len=18), parameter :: regimeNames(4) = ["subsonic inflow   ", "subsonic outflow  ", &
                                                     "supersonic inflow ", "supersonic outflow"]
!
!  Freestream normal and tangential Mach numbers (unInf/aInf, utInf/aInf) of each regime
!
   real(kind=RP), parameter :: machN(4) = [-0.4_RP,  0.5_RP, -1.6_RP, 1.8_RP]
   real(kind=RP), parameter :: machT(4) = [ 0.3_RP, -0.2_RP,  0.4_RP, 0.3_RP]

   integer       :: iNormal, iRegime, numberOfFailures, numberOfChecks
   real(kind=RP) :: normals(NDIM, NO_OF_NORMALS)

   numberOfFailures = 0
   numberOfChecks   = 0
!
!  Outward normals: aligned with the axes and oblique
!  --------------------------------------------------
   normals(:,1) = [ 1.0_RP,  0.0_RP,  0.0_RP]
   normals(:,2) = [ 0.0_RP, -1.0_RP,  0.0_RP]
   normals(:,3) = [ 1.0_RP,  1.0_RP,  0.0_RP]
   normals(:,4) = [ 1.0_RP, -2.0_RP,  3.0_RP]
   normals(:,5) = [-0.3_RP,  0.7_RP,  0.2_RP]
   do iNormal = 1, NO_OF_NORMALS
      normals(:,iNormal) = normals(:,iNormal) / norm2(normals(:,iNormal))
   end do

   do iNormal = 1, NO_OF_NORMALS ; do iRegime = 1, size(machN)
      call CheckFarfieldState(normals(:,iNormal), iRegime, iNormal)
   end do                        ; end do

   print "(A,I0,A,I0,A)", "TestFarfieldBC: ", numberOfChecks - numberOfFailures, " of ", numberOfChecks, " checks passed"
   if ( numberOfFailures .gt. 0 ) then
      print*, "TestFarfieldBC: FAILED"
      error stop 1
   end if
   print*, "TestFarfieldBC: PASSED"

contains

   subroutine CheckFarfieldState(nHat, iRegime, iNormal)
      implicit none
      real(kind=RP), intent(in) :: nHat(NDIM)
      integer,       intent(in) :: iRegime, iNormal
!
!     ---------------
!     Local variables
!     ---------------
!
      real(kind=RP)     :: tHat(NDIM), velInf(NDIM), vel(NDIM)
      real(kind=RP)     :: QInf(NCONS), Q(NCONS), Qext(NCONS)
      real(kind=RP)     :: rhoInf, pInf, rho, p
      real(kind=RP)     :: rPlus, rMinus, entropy, velT(NDIM)
      real(kind=RP)     :: rPlusExt, rMinusExt, entropyExt, velTExt(NDIM)
      real(kind=RP)     :: rPlusInf, rMinusInf, entropyInf, velTInf(NDIM)
      character(len=64) :: caseName

      write(caseName,'(A,A,I0)') trim(regimeNames(iRegime)), ", normal ", iNormal
!
!     Unit tangent to the boundary
!     ----------------------------
      if ( abs(nHat(1)) .lt. 0.9_RP ) then
         tHat = [1.0_RP, 0.0_RP, 0.0_RP]
      else
         tHat = [0.0_RP, 1.0_RP, 0.0_RP]
      end if
      tHat = tHat - dot_product(tHat, nHat) * nHat
      tHat = tHat / norm2(tHat)
!
!     Freestream with unit sound speed (aInf = 1), so the velocity components are Mach numbers
!     ----------------------------------------------------------------------------------------
      rhoInf = 1.2_RP
      pInf   = rhoInf / GAMMA
      velInf = machN(iRegime) * nHat + machT(iRegime) * tHat
      call SetState(rhoInf, velInf, pInf, QInf)
!
!     Interior state: a perturbation of the freestream that stays in the same regime
!     ------------------------------------------------------------------------------
      rho = 1.05_RP * rhoInf
      p   = 0.93_RP * pInf
      vel = velInf + [0.03_RP, -0.05_RP, 0.02_RP]
      call SetState(rho, vel, p, Q)
!
!     1) Freestream preservation
!     --------------------------
      call ComputeFarfieldState(QInf, QInf, nHat, GAMMA, Qext)
      call Check(maxval(abs(Qext - QInf)) .le. TOL * maxval(abs(QInf)), caseName, &
                 "Q = QInf => Qext = QInf", maxval(abs(Qext - QInf)), 0.0_RP)
!
!     Farfield state from the perturbed interior
!     ------------------------------------------
      call ComputeFarfieldState(Q, QInf, nHat, GAMMA, Qext)

      call Characteristics(Q,    nHat, rPlus,    rMinus,    entropy,    velT)
      call Characteristics(Qext, nHat, rPlusExt, rMinusExt, entropyExt, velTExt)
      call Characteristics(QInf, nHat, rPlusInf, rMinusInf, entropyInf, velTInf)

      select case (iRegime)
!
!     2) Supersonic inflow: everything from the freestream
!     ----------------------------------------------------
      case (SUPERSONIC_INFLOW)
         call Check(maxval(abs(Qext - QInf)) .le. TOL * maxval(abs(QInf)), caseName, &
                    "Qext = QInf", maxval(abs(Qext - QInf)), 0.0_RP)
!
!     3) Supersonic outflow: everything from the interior
!     ---------------------------------------------------
      case (SUPERSONIC_OUTFLOW)
         call Check(maxval(abs(Qext - Q)) .le. TOL * maxval(abs(Q)), caseName, &
                    "Qext = Q", maxval(abs(Qext - Q)), 0.0_RP)
!
!     4) Subsonic inflow: R+ from the interior, the rest from the freestream
!     ----------------------------------------------------------------------
      case (SUBSONIC_INFLOW)
         call Check(abs(rPlusExt - rPlus) .le. TOL * abs(rPlus), caseName, &
                    "R+ = interior R+", rPlusExt, rPlus)
         call Check(abs(rMinusExt - rMinusInf) .le. TOL * abs(rMinusInf), caseName, &
                    "R- = freestream R-", rMinusExt, rMinusInf)
         call Check(abs(entropyExt - entropyInf) .le. TOL * abs(entropyInf), caseName, &
                    "entropy = freestream entropy", entropyExt, entropyInf)
         call Check(norm2(velTExt - velTInf) .le. TOL * max(norm2(velTInf), 1.0_RP), caseName, &
                    "tangential velocity = freestream", norm2(velTExt), norm2(velTInf))
!
!     5) Subsonic outflow: R- from the freestream, the rest from the interior
!     -----------------------------------------------------------------------
      case (SUBSONIC_OUTFLOW)
         call Check(abs(rPlusExt - rPlus) .le. TOL * abs(rPlus), caseName, &
                    "R+ = interior R+", rPlusExt, rPlus)
         call Check(abs(rMinusExt - rMinusInf) .le. TOL * abs(rMinusInf), caseName, &
                    "R- = freestream R-", rMinusExt, rMinusInf)
         call Check(abs(entropyExt - entropy) .le. TOL * abs(entropy), caseName, &
                    "entropy = interior entropy", entropyExt, entropy)
         call Check(norm2(velTExt - velT) .le. TOL * max(norm2(velT), 1.0_RP), caseName, &
                    "tangential velocity = interior", norm2(velTExt), norm2(velT))
      end select

   end subroutine CheckFarfieldState

   subroutine SetState(rho, vel, p, Q)
!     Conservative variables from density, velocity and pressure
      implicit none
      real(kind=RP), intent(in)  :: rho, vel(NDIM), p
      real(kind=RP), intent(out) :: Q(NCONS)

      Q          = 0.0_RP
      Q(IRHO)    = rho
      Q(IRHOU)   = rho * vel(1)
      Q(IRHOV)   = rho * vel(2)
      Q(IRHOW)   = rho * vel(3)
      Q(IRHOE)   = p / (GAMMA - 1.0_RP) + 0.5_RP * rho * sum(vel*vel)

   end subroutine SetState

   subroutine Characteristics(Q, nHat, rPlus, rMinus, entropy, velT)
!     Riemann invariants, entropy and tangential velocity of a state on a boundary with normal nHat
      implicit none
      real(kind=RP), intent(in)  :: Q(NCONS), nHat(NDIM)
      real(kind=RP), intent(out) :: rPlus, rMinus, entropy, velT(NDIM)
      real(kind=RP) :: vel(NDIM), p, a, un

      vel     = [Q(IRHOU), Q(IRHOV), Q(IRHOW)] / Q(IRHO)
      p       = (GAMMA - 1.0_RP) * (Q(IRHOE) - 0.5_RP * Q(IRHO) * sum(vel*vel))
      a       = sqrt(GAMMA * p / Q(IRHO))
      un      = dot_product(vel, nHat)
      rPlus   = un + 2.0_RP * a / (GAMMA - 1.0_RP)
      rMinus  = un - 2.0_RP * a / (GAMMA - 1.0_RP)
      entropy = p / Q(IRHO)**GAMMA
      velT    = vel - un * nHat

   end subroutine Characteristics

   subroutine Check(condition, caseName, checkName, obtained, expected)
      implicit none
      logical,          intent(in) :: condition
      character(len=*), intent(in) :: caseName, checkName
      real(kind=RP),    intent(in) :: obtained, expected

      numberOfChecks = numberOfChecks + 1
      if ( .not. condition ) then
         numberOfFailures = numberOfFailures + 1
         print "(A,A,A,A,A,ES24.16,A,ES24.16)", "   FAILED [", trim(caseName), "] ", checkName, &
                                               ": obtained ", obtained, ", expected ", expected
      end if

   end subroutine Check

end program TestFarfieldBC
