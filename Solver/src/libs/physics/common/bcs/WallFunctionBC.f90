#if defined(NAVIERSTOKES)
MODULE WallFunctionBC

   USE SMConstants
   USE PhysicsStorage
   IMPLICIT NONE

!   
!  *****************************
!  Default everything to private
!  *****************************
!
   PRIVATE
!
!  ****************
!  Public variables
!  ****************
!
!
!  ******************
!  Public definitions
!  ******************
!
   PUBLIC WallViscousFlux, wall_shear, u_tau_f, u_tau_f_ABL, y_plus_f, u_plus_f
   PUBLIC u_plus_deriv_f, wall_shear_ratio, WallViscousFlux_Jacobian, wall_shear_ratio_deriv
!
!  Below this wall Reynolds number, u_II*y/nu, the (standard) wall model uses its viscous
!  limit, u+ = y+ (tau_w = mu u_II/y). This only avoids the 0/0 at u_II = 0: at the
!  threshold, y+ ~ 1e-7 and both expressions agree to O(y+).
   REAL(kind=RP), PARAMETER :: RE_Y_VISCOUS_LIMIT = 1.0E-14_RP
!
!  Maximum number of step halvings of the damped Newton method
   INTEGER,       PARAMETER :: MAX_NEWTON_HALVINGS = 60
!

   CONTAINS
!
!------------------------------------------------------------------------------------------------------------------------
!
      ! Wall shear stress is computed here using the Reichardt model
      ! following Frere et al 2017.
      ! Wall shear stress (tau_w) is then used to compute the viscous flux.
      ! The viscous flux is set in the same direction as the parallel velocity:
      !
      !    visc_flux(IRHOU:IRHOW) = - tau_w x_II = - (tau_w/u_II) u_parallel
      !
      ! It is computed with the ratio tau_w/u_II (wall_shear_ratio), which is bounded
      ! (-> mu/y as u_II -> 0), so that the flux is smooth and well defined where the
      ! parallel velocity vanishes (no division by |u_parallel|).
      ! With "wall function use average", u_II is the magnitude of the parallel mean velocity
      ! and the direction is the one of the instantaneous parallel velocity (Schumann).

   SUBROUTINE WallViscousFlux (U_inst, dWall, nHat, rho, mu, U_avg, visc_flux, u_tau)
      !$acc routine seq
      USE WallFunctionDefinitions, ONLY: useAverageV
      IMPLICIT NONE

      REAL(kind=RP) , INTENT(IN)     :: U_inst(NDIM)       ! Instantaneous velocity from LES solver
      REAL(kind=RP) , INTENT(IN)     :: dWall              ! Normal wall distance
      REAL(kind=RP),  INTENT(IN)     :: nHat(NDIM)         ! Unitary vector normal to wall
      REAL(kind=RP) , INTENT(IN)     :: rho                ! Density
      REAL(kind=RP) , INTENT(IN)     :: mu                 ! Dynamic viscosity
      REAL(kind=RP) , INTENT(IN)     :: U_avg(NDIM)        ! Mean (in time) velocity from LES solver
      REAL(kind=RP) , INTENT(INOUT)  :: visc_flux(NCONS)   ! Viscous Flux
      REAL(kind=RP) , INTENT(INOUT)  :: u_tau              ! friction velocity

      !local variables
      REAL(kind=RP), DIMENSION(NDIM) :: U_ref              ! Reference Velocity
      REAL(kind=RP), DIMENSION(NDIM) :: u_parallel         ! Velocity parallel to wall
      REAL(kind=RP), DIMENSION(NDIM) :: u_parallel_aux     ! Velocity parallel to wall auxiliary, is the instantaneous when the average is used
      REAL(kind=RP)                  :: u_II               ! Velocity magnitude parallel to wall, used in Wall Function
      REAL(kind=RP)                  :: ratio              ! tau_w / u_II

      if (useAverageV) then
          U_ref = U_avg
      else
          U_ref = U_inst
      end if

      u_parallel = U_ref - (dot_product(U_ref, nHat) * nHat)
      u_II = norm2(u_parallel)

      ! Wall model only modifies momentum viscous fluxes.
      call wall_shear_ratio(u_II, dWall, rho, mu, ratio, u_tau)

      if (useAverageV) then
          ! schuman, the direction scales with the instantaneous values
          u_parallel_aux = U_inst - (dot_product(U_inst, nHat) * nHat)
          visc_flux(IRHOU:IRHOW) = - ratio * u_parallel_aux
      else
          visc_flux(IRHOU:IRHOW) = - ratio * u_parallel
      end if

   END SUBROUTINE
!
!------------------------------------------------------------------------------------------------------------------------
!
!  Derivatives of the wall-model flux of WallViscousFlux, F = visc_flux(IRHOU:IRHOW), with respect
!  to its inputs (for the analytical Jacobian):
!
!     F = - r(u_II, rho, mu) w,   r = tau_w/u_II,   w = P U_inst,   P = I - n n^T
!
!  with u_II = |P U_inst| (or |P U_avg|, constant, with "wall function use average"):
!
!     dF/dU_inst = - w (dr/du_II) w^T/u_II - r P      (the first term only without the average)
!     dF/drho    = - w dr/drho
!     dF/dmu     = - w dr/dmu
!
!  dr/d(u_II, rho, mu) are obtained in wall_shear_ratio_deriv (implicit function theorem for the
!  Reichardt law). u_tau is the seed of the Newton method, as in WallViscousFlux.
!
   SUBROUTINE WallViscousFlux_Jacobian (U_inst, dWall, nHat, rho, mu, U_avg, u_tau, dF_dU, dF_drho, dF_dmu)
      !$acc routine seq
      USE WallFunctionDefinitions, ONLY: useAverageV
      IMPLICIT NONE

      REAL(kind=RP) , INTENT(IN)     :: U_inst(NDIM)       ! Instantaneous velocity
      REAL(kind=RP) , INTENT(IN)     :: dWall              ! Normal wall distance
      REAL(kind=RP),  INTENT(IN)     :: nHat(NDIM)         ! Unitary vector normal to wall
      REAL(kind=RP) , INTENT(IN)     :: rho                ! Density
      REAL(kind=RP) , INTENT(IN)     :: mu                 ! Dynamic viscosity
      REAL(kind=RP) , INTENT(IN)     :: U_avg(NDIM)        ! Mean (in time) velocity
      REAL(kind=RP) , INTENT(IN)     :: u_tau              ! Friction velocity (seed)
      REAL(kind=RP) , INTENT(OUT)    :: dF_dU(NDIM,NDIM)   ! dF/dU_inst
      REAL(kind=RP) , INTENT(OUT)    :: dF_drho(NDIM)      ! dF/drho
      REAL(kind=RP) , INTENT(OUT)    :: dF_dmu(NDIM)       ! dF/dmu

      REAL(kind=RP), DIMENSION(NDIM) :: U_ref, w
      REAL(kind=RP)                  :: P(NDIM,NDIM)
      REAL(kind=RP)                  :: u_II, r, dr_du, dr_drho, dr_dmu
      INTEGER                        :: k

      P = 0.0_RP
      do k = 1, NDIM
         P(:,k) = - nHat * nHat(k)
         P(k,k) = P(k,k) + 1.0_RP
      end do

      if (useAverageV) then
          U_ref = U_avg
      else
          U_ref = U_inst
      end if 

      u_II = norm2( U_ref - (dot_product(U_ref, nHat) * nHat) )
      w    = U_inst - (dot_product(U_inst, nHat) * nHat)

      call wall_shear_ratio_deriv(u_II, dWall, rho, mu, u_tau, r, dr_du, dr_drho, dr_dmu)

      dF_dU = - r * P
      if ( (.not. useAverageV) .and. (u_II > 0.0_RP) ) then
         do k = 1, NDIM
            dF_dU(:,k) = dF_dU(:,k) - w * dr_du * w(k) / u_II
         end do
      end if
      dF_drho = - w * dr_drho
      dF_dmu  = - w * dr_dmu

   END SUBROUTINE WallViscousFlux_Jacobian
!
!------------------------------------------------------------------------------------------------------------------------
!
!  r = tau_w/u_II (as in wall_shear_ratio) and its derivatives with respect to u_II, rho and mu.
!     * Standard (Reichardt), r = rho u_tau²/u_II, with G(u_tau; u_II, nu) = u_II - u+(y u_tau/nu) u_tau = 0:
!          Dfac = -dG/du_tau = u+ + y+ u+',  du_tau/du_II = 1/Dfac,  du_tau/dnu = u+' y+ u_tau/(nu Dfac),  nu = mu/rho
!       Viscous limit: r = mu/y.
!     * ABL: r = rho kappa² u_II / L², L = log((y-d)/y0).
!
   SUBROUTINE wall_shear_ratio_deriv(u_II, y, rho, mu, u_tau0, r, dr_du, dr_drho, dr_dmu)
      !$acc routine seq
      USE WallFunctionDefinitions, ONLY: wallFuncIndex, STD_WALL, ABL_WALL, kappa, y0, d
      IMPLICIT NONE

      REAL(kind=RP), INTENT(IN)     :: u_II, y, rho, mu
      REAL(kind=RP), INTENT(IN)     :: u_tau0     ! Seed of the Newton method
      REAL(kind=RP), INTENT(OUT)    :: r, dr_du, dr_drho, dr_dmu

      REAL(kind=RP)                 :: u_tau, nu, yp, Dfac, dut_du, dut_dnu, logTerm

      u_tau = u_tau0
      call wall_shear_ratio(u_II, y, rho, mu, r, u_tau)
      nu = mu / rho

      select case (wallFuncIndex)
          case (STD_WALL)
              if ( u_II * y / nu < RE_Y_VISCOUS_LIMIT ) then
                  dr_du   = 0.0_RP
                  dr_drho = 0.0_RP
                  dr_dmu  = 1.0_RP / y
              else
                  yp      = y_plus_f(y, u_tau, nu)
                  Dfac    = u_plus_f(yp) + yp * u_plus_deriv_f(yp)
                  dut_du  = 1.0_RP / Dfac
                  dut_dnu = u_plus_deriv_f(yp) * yp * u_tau / (nu * Dfac)
                  dr_du   = 2.0_RP * rho * u_tau / u_II * dut_du - r / u_II
                  dr_drho = u_tau * u_tau / u_II - 2.0_RP * rho * u_tau / u_II * dut_dnu * nu / rho
                  dr_dmu  = 2.0_RP * rho * u_tau / u_II * dut_dnu / rho
              end if
          case (ABL_WALL)
              logTerm = log( (y-d) / y0 )
              dr_du   = rho * kappa * kappa / (logTerm * logTerm)
              dr_drho = kappa * kappa * u_II / (logTerm * logTerm)
              dr_dmu  = 0.0_RP
          case default
              dr_du = 0.0_RP ; dr_drho = 0.0_RP ; dr_dmu = 0.0_RP
      end select

   END SUBROUTINE wall_shear_ratio_deriv
!
!------------------------------------------------------------------------------------------------------------------------
!
!  Wall shear stress, tau_w = rho u_tau², of the wall model for a parallel velocity u_II
!  at a distance y from the wall.
!
   SUBROUTINE wall_shear(u_II, y, rho, mu, tau_w, u_tau)
      !$acc routine seq
      IMPLICIT NONE

      REAL(kind=RP), INTENT(IN)     :: u_II    ! Mean streamwise velocity parallel to the wall
      REAL(kind=RP), INTENT(IN)     :: y       ! Normal wall distance
      REAL(kind=RP), INTENT(IN)     :: rho     ! Density
      REAL(kind=RP), INTENT(IN)     :: mu      ! Dynamic viscosity
      REAL(kind=RP), INTENT(OUT)    :: tau_w   ! (OUT) Wall shear stress
      REAL(kind=RP), INTENT(INOUT)  :: u_tau   ! Friction velocity (in: seed of the Newton method)

      REAL(kind=RP)                 :: ratio

      call wall_shear_ratio(u_II, y, rho, mu, ratio, u_tau)
      tau_w = ratio * u_II

   END SUBROUTINE
!
!------------------------------------------------------------------------------------------------------------------------
!
!  ratio = tau_w / u_II, and the friction velocity u_tau.
!     * Standard (Reichardt): u_tau from the damped Newton method (u_tau_f), ratio = rho u_tau²/u_II.
!       In the viscous limit (u_II y/nu < RE_Y_VISCOUS_LIMIT, in particular u_II = 0): u+ = y+,
!       so u_tau = sqrt(nu u_II/y) and ratio = mu/y.
!     * ABL: u_tau = kappa u_II / log((y-d)/y0), ratio = rho kappa² u_II / log²((y-d)/y0).
!
   SUBROUTINE wall_shear_ratio(u_II, y, rho, mu, ratio, u_tau)
      !$acc routine seq
      USE WallFunctionDefinitions, ONLY: wallFuncIndex, STD_WALL, ABL_WALL, kappa, y0, d
      IMPLICIT NONE

      REAL(kind=RP), INTENT(IN)     :: u_II    ! Velocity magnitude parallel to the wall
      REAL(kind=RP), INTENT(IN)     :: y       ! Normal wall distance
      REAL(kind=RP), INTENT(IN)     :: rho     ! Density
      REAL(kind=RP), INTENT(IN)     :: mu      ! Dynamic viscosity
      REAL(kind=RP), INTENT(OUT)    :: ratio   ! tau_w / u_II
      REAL(kind=RP), INTENT(INOUT)  :: u_tau   ! Friction velocity (in: seed of the Newton method)

      REAL(kind=RP)                 :: nu, logTerm

      nu = mu / rho

      select case (wallFuncIndex)
          case (STD_WALL)
              if ( u_II * y / nu < RE_Y_VISCOUS_LIMIT ) then
                  u_tau = sqrt(nu * u_II / y)
                  ratio = mu / y
              else
                  ! u_tau is computed by solving Eq. (3) in Frere et al 2017
                  ! along with the definitions of u+ and y+.
                  ! use previous solution as the new starting point
                  u_tau = u_tau_f( u_II, y, nu, u_tau )
                  ratio = rho * u_tau * u_tau / u_II
              end if
          case (ABL_WALL)
              logTerm = log( (y-d) / y0 )
              u_tau = kappa * u_II / logTerm
              ratio = rho * kappa * kappa * u_II / (logTerm * logTerm)
          case default
              ratio = 0.0_RP
      end select

   END SUBROUTINE
!
!   ------------------------------------------------------------------------------------------------------------------------
!
!  Friction velocity of the Reichardt law, u_II = u+(y u_tau/nu) u_tau, with a damped Newton
!  method (analytical derivative of the auxiliary function).
!
!  The result must not depend on the seed (beyond round-off): the seed is the friction velocity
!  of the previous evaluation, so otherwise the residual would depend on the history of the
!  evaluations (e.g., the perturbed evaluations of the matrix-free Jacobian-vector products).
!  Hence, once the convergence criterion is met, one more (undamped) Newton step is taken:
!  Newton's method converges quadratically, so the error goes from ~newtonTol to round-off.
!  The seed is replaced by the viscous estimate sqrt(nu u_II/y) (a lower bound of u_tau, since
!  u+ <= y+) if it is not positive.
!
   FUNCTION u_tau_f (u_II,y,nu, u_tau0)
      !$acc routine seq
      USE WallFunctionDefinitions, ONLY: newtonTol, newtonAlpha, newtonMaxIter
      IMPLICIT NONE

      REAL(kind=RP), INTENT(IN)        :: u_II         ! Mean streamwise velocity parallel to the wall
      REAL(kind=RP), INTENT(IN)        :: y            ! Normal wall distance
      REAL(kind=RP), INTENT(IN)        :: nu           ! Kinematic viscosity
      REAL(kind=RP), INTENT(IN)        :: u_tau0       ! Seed

      REAL(kind=RP)                    :: u_tau_f      ! Friction velocity

      REAL(kind=RP)                    :: u_tau            ! Previous value for Newton method
      REAL(kind=RP)                    :: u_tau_next       ! Next value for Newton method
      INTEGER                          :: i, k             ! Counters
      REAL(kind=RP)                    :: Aux_x0           ! Objective function evaluated at x0
      REAL(kind=RP)                    :: JAC              ! Derivate of objective function evaluated at x0
      REAL(kind=RP)                    :: alpha            ! Parameter for the damped Newton method
      REAL(kind=RP)                    :: Aux_next

      ! The value of u_tau is found by solving a non linear equation.
      ! The damped Newton method is used.

      ! Initial seed for Newton method
      if ( u_tau0 > 0.0_RP ) then      ! (false for NaN)
         u_tau = u_tau0
      else
         u_tau = sqrt( nu * u_II / y )
      end if

      ! Iterate in Newton's method until convergence criteria is met
      DO i = 1, newtonMaxIter

         Aux_x0 = Aux_f ( u_tau , u_II, y, nu )
         JAC    = Aux_deriv_f ( u_tau, y, nu )

         ! Damped Newton step: halve alpha until |Aux| decreases (and u_tau stays positive)
         alpha      = newtonAlpha
         u_tau_next = u_tau - Aux_x0 / JAC * alpha
         DO k = 1, MAX_NEWTON_HALVINGS
            if ( u_tau_next > 0.0_RP ) then
               Aux_next = Aux_f(u_tau_next, u_II, y, nu)
               if ( ABS(Aux_next) <= ABS(Aux_x0) ) exit
            end if
            alpha      = alpha / 2
            u_tau_next = u_tau - Aux_x0 / JAC * alpha
         END DO

         ! Convergence criteria for Newton's method
         IF ( ( ABS ( ( u_tau_next - u_tau ) / u_tau ) < newtonTol ) &
                           .AND. &
              ( ABS ( Aux_x0 )                         < newtonTol ) ) THEN
            ! One more (undamped) Newton step: the error goes to round-off
            u_tau = u_tau_next
            u_tau_next = u_tau - Aux_f(u_tau, u_II, y, nu) / Aux_deriv_f(u_tau, y, nu)
            if ( u_tau_next > 0.0_RP ) u_tau = u_tau_next
            exit
         END IF

         ! Set value for u_tau for next iteration
         u_tau = u_tau_next

      END DO

      ! Not converged (i > newtonMaxIter): the last iterate is returned
      u_tau_f = u_tau

   END FUNCTION
!
!------------------------------------------------------------------------------------------------------------------------
!
   FUNCTION Aux_f (u_tau, u_II, y, nu)
      !$acc routine seq
      IMPLICIT NONE

      REAL(kind=RP), INTENT(IN)  :: u_tau
      REAL(kind=RP), INTENT(IN)  :: u_II
      REAL(kind=RP), INTENT(IN)  :: y
      REAL(kind=RP), INTENT(IN)  :: nu
      REAL(kind=RP)              :: Aux_f ! (OUT)

      REAL(kind=RP)              :: yplusf

      ! Auxiliary function is evaluated at x0
      ! When Aux_f = 0 The definition of the
      ! dimensionless mean streamwise velocity
      ! parallel to the wall is recovered and
      ! a valid value for u_tau is found.
      ! Aux_f = 0 -> u_II / u_tau = u_plus

      yplusf = y_plus_f(y, u_tau, nu)
      Aux_f = u_II - u_plus_f(yplusf) * u_tau

   END FUNCTION
!
!------------------------------------------------------------------------------------------------------------------------
!
!  dAux_f/du_tau = - ( u+(y+) + y+ u+'(y+) )
!
   FUNCTION Aux_deriv_f (u_tau, y, nu)
      !$acc routine seq
      IMPLICIT NONE

      REAL(kind=RP), INTENT(IN)  :: u_tau
      REAL(kind=RP), INTENT(IN)  :: y
      REAL(kind=RP), INTENT(IN)  :: nu
      REAL(kind=RP)              :: Aux_deriv_f ! (OUT)

      REAL(kind=RP)              :: yplusf

      yplusf = y_plus_f(y, u_tau, nu)
      Aux_deriv_f = - ( u_plus_f(yplusf) + yplusf * u_plus_deriv_f(yplusf) )

   END FUNCTION
!
!------------------------------------------------------------------------------------------------------------------------
!
!  Derivative of the Reichardt law, du+/dy+
!
   FUNCTION u_plus_deriv_f (y_plus)
      !$acc routine seq
      USE WallFunctionDefinitions, ONLY: kappa, WallC
      IMPLICIT NONE

      REAL(kind=RP), INTENT(IN)  :: y_plus
      REAL(kind=RP)              :: u_plus_deriv_f ! (OUT)

      u_plus_deriv_f = 1.0_RP / ( 1.0_RP + kappa * y_plus ) &
                     + ( WallC - 1.0_RP / kappa * log(kappa) ) * &
                       ( exp( -y_plus / 11.0_RP ) / 11.0_RP - exp( -y_plus / 3.0_RP ) / 11.0_RP &
                         + ( y_plus / 33.0_RP ) * exp( -y_plus / 3.0_RP ) )

   END FUNCTION
!   
!------------------------------------------------------------------------------------------------------------------------
!
   FUNCTION u_plus_f (y_plus)
      !$acc routine seq
       USE WallFunctionDefinitions, ONLY: kappa, WallC
      IMPLICIT NONE
      ! Definition of u_plus
      ! Reichardt law-of-the-wall (taken from Frere et al 2017 Eq. (3))
      REAL(kind=RP), INTENT(IN)  :: y_plus
      
      REAL(kind=RP)              :: u_plus_f ! (OUT)
      
      u_plus_f = 1.0_RP / kappa * log( 1.0_RP + kappa * y_plus ) &
                 + ( WallC - 1.0_RP / kappa * log(kappa) ) * & 
                   ( 1.0_RP - exp( -y_plus / 11.0_RP )-( y_plus / 11.0_RP ) * exp( -y_plus / 3.0_RP ) )

   END FUNCTION
!   
!------------------------------------------------------------------------------------------------------------------------
!
   FUNCTION y_plus_f (y, u_tau, nu)
      !$acc routine seq
      ! Definition of y_plus (taken from Frere et al 2017)

      REAL(kind=RP), INTENT(IN)  :: y
      REAL(kind=RP), INTENT(IN)  :: u_tau
      REAL(kind=RP), INTENT(IN)  :: nu

      REAL(kind=RP)              :: y_plus_f ! (OUT)

      y_plus_f = y * u_tau / nu 

   END FUNCTION
!   
!------------------------------------------------------------------------------------------------------------------------
!
   FUNCTION u_tau_f_ABL (u_II,y,nu)
      !$acc routine seq
      USE WallFunctionDefinitions, ONLY: y0, d, kappa
      IMPLICIT NONE

      REAL(kind=RP), INTENT(IN)        :: u_II         ! Mean streamwise velocity parallel to the wall
      REAL(kind=RP), INTENT(IN)        :: y            ! Normal wall distance
      REAL(kind=RP), INTENT(IN)        :: nu           ! Kinematic viscosity   
      REAL(kind=RP)                    :: u_tau_f_ABL  ! (OUT) Friction velocity

      u_tau_f_ABL = kappa * u_II / log( (y-d) / y0 )

   END FUNCTION u_tau_f_ABL
!   
!------------------------------------------------------------------------------------------------------------------------
!

END MODULE 
#endif