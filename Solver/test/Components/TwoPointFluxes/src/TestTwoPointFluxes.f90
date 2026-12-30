!
!//////////////////////////////////////////////////////////////////////////////////////
!
!     Unit test of the two-point fluxes (keyword "averaging") of the Navier-Stokes
!     solver (Solver/src/libs/physics/navierstokes/RiemannSolvers_NS.f90).
!
!     Each flux is selected with its keyword through SetRiemannSolver, and evaluated with
!     the procedures used by the solver, TwoPointFlux_Selector (volume) and
!     RiemannSolver_Selector (faces), for the pairs of states of ExactFluxes.inc and for
!     pseudo-random pairs. With n = (JaL+JaR)/2, it checks:
!
!        EXACT) the volume flux is equal to exact values, computed with 50 digits
!        CONS ) f(Q,Q) = F(Q).n
!        SYMM ) f(QL,QR,JaL,JaR) = f(QR,QL,JaR,JaL)
!        KEP  ) kinetic energy preserving: f_mom = f_rho {{v}} + {{p}} n
!        PEP  ) pressure equilibrium preserving: with constant p and v,
!               f_E = (gamma/(gamma-1) p) v.n + v^2/2 f_rho
!        EC   ) entropy conserving: [[w]].f = [[rho v.n]]
!        FACE ) the flux of the central Riemann solver in the direction n is the volume flux
!        DISS ) the dissipation of the Roe-type solvers is the one of the group of the flux: same as
!               chandrasekar if it is entropy conserving. Otherwise, the largest one that pirozzoli
!               gives for the two sides of the face (its acoustic eigenvalue is |vn+a|)
!        SIDE ) the flux is the same from both sides of the face: F(QL,QR,n) = -F(QR,QL,-n)
!        DEV  ) the fluxes computed on the GPU are equal to those computed on the CPU
!               (only in OpenACC builds; otherwise the loops run on the CPU)
!
!     Existing fluxes that do not have each property are the negative controls: they must
!     fail the same check, otherwise the check itself does not work.
!
!     All the errors are divided by a typical size of the flux, hence round-off is ~1e-16
!
!//////////////////////////////////////////////////////////////////////////////////////
!
program TestTwoPointFluxes
   use SMConstants
   use FTValueDictionaryClass, only: FTValueDictionary
   use PhysicsStorage_NS
   use FluidData_NS
   use RiemannSolvers_NS, only: SetRiemannSolver, TwoPointFlux_Selector, RiemannSolver_Selector
   use Utilities,         only: IsNaNBits
#ifdef _OPENACC
   use openacc,           only: acc_on_device, acc_device_not_host
#endif
   implicit none
   include "ExactFluxes.inc"

   real(kind=RP), parameter :: TOL          = 1.0e-13_RP   ! Round-off
   real(kind=RP), parameter :: MIN_CONTROL  = 1.0e-3_RP    ! Negative controls must be above this value
   integer,       parameter :: N_PAIRS      = 1000
   integer,       parameter :: N_NEW        = 12           ! New fluxes, in the order of ExactFluxes.inc
   integer,       parameter :: N_FLUXES     = N_NEW + 5
   integer,       parameter :: N_DISS       = 5
   integer,       parameter :: N_CHECKS     = 10
   integer,       parameter :: EXACT = 1, CONS = 2, SYMM = 3, KEP = 4, PEP = 5, EC = 6, FACE = 7, DISS = 8, SIDE = 9, DEV = 10
   character(len=5),  parameter :: checkNames(N_CHECKS) = [character(len=5) :: "EXACT", "CONS", "SYMM", "KEP", "PEP", "EC", "FACE", "DISS", "SIDE", "DEV"]
   character(len=32), parameter :: dissSolvers(N_DISS)  = [character(len=32) :: "standard roe", "roe-pike", &
                                                           "low dissipation roe", "matrix dissipation", "viscous ns"]
   character(len=32), parameter :: names(N_FLUXES) = [character(len=32) :: "ranocha", "shima", &
      "de michele-coppola",          "de michele-coppola",          "de michele-coppola",          "de michele-coppola",          &
      "de michele-coppola harmonic", "de michele-coppola harmonic", "de michele-coppola harmonic", "de michele-coppola harmonic", &
      "de michele-coppola geometric", "pirozzoli harmonic", &
      "chandrasekar", "pirozzoli", "kennedy-gruber", "ducros", "entropy conserving"]
!  Series order; -1: the keyword is not given, and then the series are truncated at the default order, 2
   integer, parameter       :: orders(N_FLUXES) = [-1, -1, 0, 1, -1, 5, 0, 1, -1, 5, -1, -1, -1, -1, -1, -1, -1]
   logical, parameter       :: isEC(N_FLUXES)   = [.true., .false., .false., .false., .false., .false., .false., .false., .false., &
                                                   .false., .false., .false., .true., .false., .false., .false., .true.]
   integer, parameter       :: CHANDRASEKAR_ID = N_NEW + 1, PIROZZOLI_ID = N_NEW + 2, KENNEDYGRUBER_ID = N_NEW + 3
   integer, parameter       :: DUCROS_ID = N_NEW + 4

   type(FTValueDictionary)  :: physicsVariables
   real(kind=RP)            :: timeRef
   logical                  :: success
   integer                  :: iFlux, i, iDiss, iRef, iSide, nFail
   real(kind=RP)            :: err(N_CHECKS, N_FLUXES)
   real(kind=RP)            :: WL(5,N_PAIRS), WR(5,N_PAIRS), JaL(3,N_PAIRS), JaR(3,N_PAIRS), n(3,N_PAIRS), nUnit(3,N_PAIRS)
   real(kind=RP)            :: WP(5,N_PAIRS), scal(5,N_PAIRS)
   real(kind=RP)            :: f(5,N_PAIRS), g(5,N_PAIRS), fCentral(5,N_PAIRS), gCentral(5,N_PAIRS), expected(5)
   real(kind=RP)            :: dissipation(5,N_PAIRS,2,N_DISS,N_FLUXES)     ! From the left and from the right side
   integer                  :: largest(N_PAIRS)
   real(kind=RP)            :: errSide(2)
!
!  Set up the Navier-Stokes physics
!  --------------------------------
   call physicsVariables % initWithSize(8)
   call physicsVariables % addValueForKey("ns",     "flow equations")
   call physicsVariables % addValueForKey("0.3",    "mach number")
   call physicsVariables % addValueForKey("1000.0", "reynolds number")
   call ConstructPhysicsStorage_NS(physicsVariables, 1.0_RP, timeRef, success)
   if ( .not. success ) then
      print*, "TestTwoPointFluxes: could not construct the NS physics storage"
      error stop 1
   end if

   call GetPairs(WL, WR, JaL, JaR)
   n = 0.5_RP * (JaL + JaR)
   do i = 1, N_PAIRS
      nUnit(:,i) = n(:,i) / norm2(n(:,i))
      scal(:,i)  = FluxScale(WL(:,i), WR(:,i)) * norm2(n(:,i))
!     Right state of the pressure equilibrium check: density of WR, p and v of WL
      WP(:,i)    = [WR(1,i), WL(2:5,i)]
      largest(i) = LargestEigenvalueSide(WL(:,i), WR(:,i), nUnit(:,i))
   end do

   err = 0.0_RP
   do iFlux = 1, N_FLUXES
      call SelectFlux(names(iFlux), orders(iFlux), "central")
!
!     Volume flux
!     -----------
      call VolumeFluxes(WL, WR, JaL, JaR, f, err(DEV,iFlux))
      if ( iFlux .le. N_NEW ) then
         do i = 1, NO_OF_EXACT_PAIRS
            err(EXACT,iFlux) = max(err(EXACT,iFlux), MaxAbs((f(:,i) - exactFluxes(:,i,iFlux)) / scal(:,i)))
         end do
      end if

      call VolumeFluxes(WR, WL, JaR, JaL, g, err(DEV,iFlux))
      err(SYMM,iFlux) = MaxAbs(reshape((f - g) / scal, [5*N_PAIRS]))

      call VolumeFluxes(WL, WL, JaL, JaR, g, err(DEV,iFlux))
      do i = 1, N_PAIRS
         err(CONS,iFlux) = max(err(CONS,iFlux), MaxAbs((g(:,i) - EulerFlux(WL(:,i), n(:,i))) / scal(:,i)))
         expected(2:4)   = 0.5_RP * (f(1,i) * (WL(2:4,i) + WR(2:4,i)) + (WL(5,i) + WR(5,i)) * n(:,i))
         err(KEP,iFlux)  = max(err(KEP,iFlux), MaxAbs((f(2:4,i) - expected(2:4)) / scal(2:4,i)))
         err(EC,iFlux)   = max(err(EC,iFlux), EntropyError(WL(:,i), WR(:,i), n(:,i), f(:,i)))
      end do

      call VolumeFluxes(WL, WP, JaL, JaR, g, err(DEV,iFlux))
      do i = 1, N_PAIRS
         expected(1)    = g(1,i)
         expected(2:4)  = g(1,i) * WL(2:4,i) + WL(5,i) * n(:,i)
         expected(5)    = thermodynamics % gammaDivGammaMinus1 * WL(5,i) * dot_product(WL(2:4,i), n(:,i)) &
                          + 0.5_RP * sum(WL(2:4,i)**2) * g(1,i)
         err(PEP,iFlux) = max(err(PEP,iFlux), MaxAbs((g(:,i) - expected) / scal(:,i)))
      end do
!
!     Face flux of the central solver
!     -------------------------------
      call FaceFluxes(WL, WR, nUnit, fCentral, err(DEV,iFlux))
      call VolumeFluxes(WL, WR, nUnit, nUnit, g, err(DEV,iFlux))
      do i = 1, N_PAIRS
         err(FACE,iFlux) = max(err(FACE,iFlux), MaxAbs((g(:,i) - fCentral(:,i)) * norm2(n(:,i)) / scal(:,i)))
      end do
      call FaceFluxes(WR, WL, -nUnit, gCentral, err(DEV,iFlux))
!
!     Roe-type solvers: all the ones that use the averaging to correct the eigenvalues of the dissipation
!     ---------------------------------------------------------------------------------------------------
      do iDiss = 1, N_DISS
         call SelectFlux(names(iFlux), orders(iFlux), dissSolvers(iDiss))
         call FaceFluxes(WL, WR,  nUnit, f, err(DEV,iFlux))
         call FaceFluxes(WR, WL, -nUnit, g, err(DEV,iFlux))
         dissipation(:,:,1,iDiss,iFlux) = fCentral - f
         dissipation(:,:,2,iDiss,iFlux) = g - gCentral
         do i = 1, N_PAIRS
            err(SIDE,iFlux) = max(err(SIDE,iFlux), MaxAbs((f(:,i) + g(:,i)) * norm2(n(:,i)) / scal(:,i)))
         end do
      end do
   end do

   do iFlux = 1, N_FLUXES ; do iDiss = 1, N_DISS ; do i = 1, N_PAIRS
      iRef = merge(CHANDRASEKAR_ID, PIROZZOLI_ID, isEC(iFlux))
      do iSide = 1, 2
         errSide(iSide) = MaxAbs((dissipation(:,i,1,iDiss,iFlux) - dissipation(:,i,iSide,iDiss,iRef)) * norm2(n(:,i)) / scal(:,i))
      end do
      if ( largest(i) .eq. 0 ) then
         err(DISS,iFlux) = max(err(DISS,iFlux), minval(errSide))
      else
         err(DISS,iFlux) = max(err(DISS,iFlux), errSide(largest(i)))
      end if
   end do                ; end do               ; end do
!
!  Results
!  -------
   print '(/,A)', "TestTwoPointFluxes: maximum normalized errors"
   print '(A32,A3,10A10)', "flux", "N", checkNames
   do iFlux = 1, N_FLUXES
      print '(A32,I3,10ES10.2)', names(iFlux), orders(iFlux), err(:,iFlux)
   end do
   print '(A)', "N = -1: averaging series order not given"

   nFail = 0
   do iFlux = 1, N_NEW
      call Check([err([EXACT, CONS, SYMM, KEP, PEP, FACE, DISS, SIDE],iFlux)] .le. TOL, &
                 checkNames([EXACT, CONS, SYMM, KEP, PEP, FACE, DISS, SIDE]), iFlux)
      if ( isEC(iFlux) ) call Check([err(EC,iFlux)] .le. TOL, checkNames([EC]), iFlux)
   end do
   do iFlux = 1, N_FLUXES
      call Check([err(DEV,iFlux)] .le. TOL, checkNames([DEV]), iFlux)
   end do
!
!  The De Michele-Coppola fluxes with series tend to conserve entropy as the order increases
!  ----------------------------------------------------------------------------------------
   call Check([err(EC,3) > err(EC,4) .and. err(EC,4) > err(EC,5) .and. err(EC,5) > err(EC,6)],  ["EC(N) decreases"], 3)
   call Check([err(EC,7) > err(EC,8) .and. err(EC,8) > err(EC,9) .and. err(EC,9) > err(EC,10)], ["EC(N) decreases"], 7)
!
!  Negative controls
!  -----------------
   call Check([err(EC, 2)]                .ge. MIN_CONTROL, ["control EC "], 2)
   call Check([err(PEP,PIROZZOLI_ID)]     .ge. MIN_CONTROL, ["control PEP"], PIROZZOLI_ID)
   call Check([err(PEP,KENNEDYGRUBER_ID)] .ge. MIN_CONTROL, ["control PEP"], KENNEDYGRUBER_ID)
   call Check([err(KEP,DUCROS_ID)]        .ge. MIN_CONTROL, ["control KEP"], DUCROS_ID)
   do iDiss = 1, N_DISS - 1      ! Without viscous ns: maxval(abs(lambda)) can be the same for both averages
      call Check([maxval(abs(dissipation(:,:,:,iDiss,CHANDRASEKAR_ID) - dissipation(:,:,:,iDiss,PIROZZOLI_ID)))] .ge. MIN_CONTROL, &
                 ["control DISS "//dissSolvers(iDiss)], CHANDRASEKAR_ID)
   end do
   call Check([count(largest .eq. 1), count(largest .eq. 2)] .ge. N_PAIRS / 10, &
              ["control DISS, pairs with vn > 0", "control DISS, pairs with vn < 0"], PIROZZOLI_ID)

   if ( nFail .gt. 0 ) then
      print '(A,I0,A)', "TestTwoPointFluxes: ", nFail, " check(s) FAILED"
      error stop 1
   end if
   print '(A)', "TestTwoPointFluxes: all checks passed"

contains

   subroutine Check(ok, labels, iFlux)
      implicit none
      logical,          intent(in) :: ok(:)
      character(len=*), intent(in) :: labels(:)
      integer,          intent(in) :: iFlux
      integer :: i

      do i = 1, size(ok)
         if ( .not. ok(i) ) then
            print '(6A,I0)', "   FAILED [", trim(labels(i)), "] ", trim(names(iFlux)), ", ", "N = ", orders(iFlux)
            nFail = nFail + 1
         end if
      end do

   end subroutine Check

   subroutine SelectFlux(averaging, order, riemannSolver)
      implicit none
      character(len=*), intent(in) :: averaging, riemannSolver
      integer,          intent(in) :: order
      type(FTValueDictionary)      :: controlVariables
      character(len=8)             :: orderName

      call controlVariables % initWithSize(8)
      call controlVariables % addValueForKey(trim(averaging),     "averaging")
      call controlVariables % addValueForKey(trim(riemannSolver), "riemann solver")
      if ( order .ge. 0 ) then
         write(orderName,'(I0)') order
         call controlVariables % addValueForKey(trim(orderName), "averaging series order")
      end if
      call SetRiemannSolver(controlVariables)
      call controlVariables % destruct

   end subroutine SelectFlux
!
!  Volume fluxes: on the host, and in a compute region. devError is updated with their difference
!  ----------------------------------------------------------------------------------------------
   subroutine VolumeFluxes(WL, WR, JaL, JaR, f, devError)
      implicit none
      real(kind=RP), intent(in)    :: WL(5,N_PAIRS), WR(5,N_PAIRS), JaL(3,N_PAIRS), JaR(3,N_PAIRS)
      real(kind=RP), intent(out)   :: f(5,N_PAIRS)
      real(kind=RP), intent(inout) :: devError
      real(kind=RP) :: QL(5,N_PAIRS), QR(5,N_PAIRS), fDev(5,N_PAIRS)
      integer       :: i, onHost

      do i = 1, N_PAIRS
         QL(:,i) = Conservative(WL(:,i)) ; QR(:,i) = Conservative(WR(:,i))
         call TwoPointFlux_Selector(QL(:,i), QR(:,i), JaL(:,i), JaR(:,i), f(:,i))
      end do

      onHost = 0
      !$acc parallel loop gang vector copyin(QL, QR, JaL, JaR) copyout(fDev) reduction(+:onHost)
      do i = 1, N_PAIRS
         call TwoPointFlux_Selector(QL(:,i), QR(:,i), JaL(:,i), JaR(:,i), fDev(:,i))
#ifdef _OPENACC
         if ( .not. acc_on_device(acc_device_not_host) ) onHost = onHost + 1
#endif
      end do
      !$acc end parallel loop

      do i = 1, N_PAIRS
         devError = max(devError, MaxAbs((f(:,i) - fDev(:,i)) / FluxScale(WL(:,i), WR(:,i))))
      end do
      if ( onHost .gt. 0 ) devError = huge(1.0_RP)   ! The loop did not run on the device: nothing was tested

   end subroutine VolumeFluxes
!
!  Fluxes of the Riemann solver selected, in the direction of the unit vector n
!  ----------------------------------------------------------------------------
   subroutine FaceFluxes(WL, WR, n, f, devError)
      implicit none
      real(kind=RP), intent(in)    :: WL(5,N_PAIRS), WR(5,N_PAIRS), n(3,N_PAIRS)
      real(kind=RP), intent(out)   :: f(5,N_PAIRS)
      real(kind=RP), intent(inout) :: devError
      real(kind=RP), dimension(5,0:0,0:0,N_PAIRS) :: QL, QR, fHost, fDev
      real(kind=RP), dimension(3,0:0,0:0,N_PAIRS) :: nHat, t1, t2
      integer       :: i

      do i = 1, N_PAIRS
         QL(:,0,0,i)   = Conservative(WL(:,i)) ; QR(:,0,0,i) = Conservative(WR(:,i))
         nHat(:,0,0,i) = n(:,i)
         t1(:,0,0,i)   = merge([0.0_RP, 1.0_RP, 0.0_RP], [1.0_RP, 0.0_RP, 0.0_RP], abs(n(1,i)) .gt. 0.7_RP)
         t1(:,0,0,i)   = t1(:,0,0,i) - dot_product(t1(:,0,0,i), n(:,i)) * n(:,i)
         t1(:,0,0,i)   = t1(:,0,0,i) / norm2(t1(:,0,0,i))
         t2(:,0,0,i)   = [n(2,i)*t1(3,0,0,i) - n(3,i)*t1(2,0,0,i), n(3,i)*t1(1,0,0,i) - n(1,i)*t1(3,0,0,i), &
                          n(1,i)*t1(2,0,0,i) - n(2,i)*t1(1,0,0,i)]
         call RiemannSolver_Selector(0, 0, QL(:,:,:,i), QR(:,:,:,i), nHat(:,:,:,i), t1(:,:,:,i), t2(:,:,:,i), fHost(:,:,:,i))
         f(:,i) = fHost(:,0,0,i)
      end do

      !$acc parallel loop gang copyin(QL, QR, nHat, t1, t2) copyout(fDev)
      do i = 1, N_PAIRS
         call RiemannSolver_Selector(0, 0, QL(:,:,:,i), QR(:,:,:,i), nHat(:,:,:,i), t1(:,:,:,i), t2(:,:,:,i), fDev(:,:,:,i))
      end do
      !$acc end parallel loop

      do i = 1, N_PAIRS
         devError = max(devError, MaxAbs((f(:,i) - fDev(:,0,0,i)) / FluxScale(WL(:,i), WR(:,i))))
      end do

   end subroutine FaceFluxes

!
!  Largest absolute value, a very large one if there is any NaN (maxval ignores them)
!  ----------------------------------------------------------------------------------
   pure real(kind=RP) function MaxAbs(x)
      implicit none
      real(kind=RP), intent(in) :: x(:)

      MaxAbs = merge(huge(1.0_RP), maxval(abs(x)), any(IsNaNBits(x)))

   end function MaxAbs
!
!  States: W = (rho,u,v,w,p)
!  -------------------------
   pure function Conservative(W) result(Q)
      implicit none
      real(kind=RP), intent(in) :: W(5)
      real(kind=RP)             :: Q(NCONS)

      Q(IRHO)        = W(1)
      Q(IRHOU:IRHOW) = W(1) * W(2:4)
      Q(IRHOE)       = W(5) * thermodynamics % InvGammaMinus1 + 0.5_RP * W(1) * sum(W(2:4)**2)

   end function Conservative

   pure function EulerFlux(W, n) result(f)
      implicit none
      real(kind=RP), intent(in) :: W(5), n(3)
      real(kind=RP)             :: f(5)

      f(1)   = W(1) * dot_product(W(2:4), n)
      f(2:4) = f(1) * W(2:4) + W(5) * n
      f(5)   = f(1) * (thermodynamics % gammaDivGammaMinus1 * W(5) / W(1) + 0.5_RP * sum(W(2:4)**2))

   end function EulerFlux

   pure function FluxScale(WL, WR) result(s)
      implicit none
      real(kind=RP), intent(in) :: WL(5), WR(5)
      real(kind=RP)             :: s(5), rho, a

      rho = 0.5_RP * (WL(1) + WR(1))
      a   = 0.5_RP * (norm2(WL(2:4)) + norm2(WR(2:4))) + sqrt((WL(5) + WR(5)) / (WL(1) + WR(1)))
      s   = rho * a * [1.0_RP, a, a, a, a**2]

   end function FluxScale

!
!  Side of the face from which |vn+a| is the largest acoustic eigenvalue: the one where the flow comes from.
!  0 if it is not known: vn changes its sign, or the jump is so large that the entropy fix, which increases
!  the eigenvalues up to twice their jump, could change the order
!  ---------------------------------------------------------------------------------------------------------
   pure integer function LargestEigenvalueSide(WL, WR, n) result(iSide)
      implicit none
      real(kind=RP), intent(in) :: WL(5), WR(5), n(3)
      real(kind=RP)             :: vnL, vnR, aL, aR

      vnL = dot_product(WL(2:4), n)                       ; vnR = dot_product(WR(2:4), n)
      aL  = sqrt(thermodynamics % gamma * WL(5) / WL(1))  ; aR  = sqrt(thermodynamics % gamma * WR(5) / WR(1))
      iSide = 0
      if ( 2.0_RP * (abs(vnR - vnL) + abs(aR - aL)) .lt. min(aL, aR) ) then
         if ( min(vnL, vnR) .gt. 0.0_RP ) iSide = 1
         if ( max(vnL, vnR) .lt. 0.0_RP ) iSide = 2
      end if

   end function LargestEigenvalueSide

   pure function EntropyVariables(W) result(v)
      implicit none
      real(kind=RP), intent(in) :: W(5)
      real(kind=RP)             :: v(5), s

      s      = log(W(5)) - thermodynamics % gamma * log(W(1))
      v(1)   = (thermodynamics % gamma - s) * thermodynamics % InvGammaMinus1 - 0.5_RP * W(1) * sum(W(2:4)**2) / W(5)
      v(2:4) = W(1) * W(2:4) / W(5)
      v(5)   = -W(1) / W(5)

   end function EntropyVariables

   pure real(kind=RP) function EntropyError(WL, WR, n, f)
      implicit none
      real(kind=RP), intent(in) :: WL(5), WR(5), n(3), f(5)
      real(kind=RP)             :: vL(5), vR(5), psiL, psiR

      vL   = EntropyVariables(WL)               ; vR   = EntropyVariables(WR)
      psiL = WL(1) * dot_product(WL(2:4), n)    ; psiR = WR(1) * dot_product(WR(2:4), n)
!     Normalized with the terms before the subtraction: for similar states their difference is mostly round-off
!     (epsilon: they are zero in a fluid at rest)
      EntropyError = MaxAbs([dot_product(vR - vL, f) - (psiR - psiL)] / &
                            max(dot_product(abs(vL) + abs(vR), abs(f)) + abs(psiL) + abs(psiR), epsilon(1.0_RP)))

   end function EntropyError
!
!  Pairs of states: the ones of ExactFluxes.inc and pseudo-random (Park-Miller generator). Densities and
!  pressures in [0.4,2.5], half of the pairs with jumps below 10% (series branch of the logarithmic means)
!  --------------------------------------------------------------------------------------------------------
   subroutine GetPairs(WL, WR, JaL, JaR)
      implicit none
      real(kind=RP), intent(out) :: WL(5,N_PAIRS), WR(5,N_PAIRS), JaL(3,N_PAIRS), JaR(3,N_PAIRS)
      real(kind=RP) :: r(16), amp
      integer       :: i, j, seed

      WL(:,1:NO_OF_EXACT_PAIRS)  = exactL   ; WR(:,1:NO_OF_EXACT_PAIRS)  = exactR
      JaL(:,1:NO_OF_EXACT_PAIRS) = exactJaL ; JaR(:,1:NO_OF_EXACT_PAIRS) = exactJaR

      seed = 4242
      do i = NO_OF_EXACT_PAIRS + 1, N_PAIRS
         do j = 1, 16
            seed = 16807 * mod(seed, 127773) - 2836 * (seed / 127773)
            if ( seed .le. 0 ) seed = seed + 2147483647
            r(j) = 2.0_RP * real(seed, RP) / 2147483647.0_RP - 1.0_RP
         end do
         amp        = merge(0.05_RP, 0.9_RP, mod(i,2) .eq. 0)
         WL(:,i)    = [exp(0.9_RP*r(1)), r(2:4), exp(0.9_RP*r(5))]
         WR(:,i)    = [exp(0.9_RP*r(1)*(1.0_RP-amp) + amp*r(6)), r(2:4)*(1.0_RP-amp) + amp*r(7:9), exp(0.9_RP*r(5)*(1.0_RP-amp) + amp*r(10))]
         JaL(:,i)   = [1.0_RP, 0.0_RP, 0.0_RP] + 0.5_RP * r(11:13)
         JaR(:,i)   = [1.0_RP, 0.0_RP, 0.0_RP] + 0.5_RP * r(14:16)
         JaL(:,i)   = cshift(JaL(:,i), i)    ; JaR(:,i) = cshift(JaR(:,i), i)
      end do

   end subroutine GetPairs

end program TestTwoPointFluxes
