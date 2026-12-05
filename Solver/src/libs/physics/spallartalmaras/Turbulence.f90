#include "Includes.h"
module SpallartAlmarasTurbulence
   use SMConstants
   use VariableConversion_NSSA
   use FluidData_NSSA
   use PhysicsStorage_NSSA
   use FTValueDictionaryClass
   use Utilities
   use mainKeywordsModule
   use Headers
   implicit none
!
!  *****************************
!  Default everything to private
!  *****************************
!
   private
   public SAmodel, InitializeTurbulenceModel, Spalart_Almaras_t, SA_ComputeViscosity
   public SA_SOURCE_JAC_FULL, SA_SOURCE_JAC_NEGATIVE, SA_SOURCE_JAC_NONE

   integer, parameter :: SA_SOURCE_JAC_FULL = 1, SA_SOURCE_JAC_NEGATIVE = 2, SA_SOURCE_JAC_NONE = 3

!  ****************
!  Class definition
!  ****************
!
   type Spalart_Almaras_t
      logical                    :: constructed = .false.
      real(kind=RP)              :: cv1 = 7.1_RP
      real(kind=RP)              :: cv2 = 0.7_RP
      real(kind=RP)              :: cv3 = 0.9_RP
      real(kind=RP)              :: cb1 = 0.1355_RP
      real(kind=RP)              :: cb2 = 0.622_RP
      real(kind=RP)              :: cw2 = 0.3_RP
      real(kind=RP)              :: cw3 = 2.0_RP
      real(kind=RP)              :: kappa = 0.41_RP
      real(kind=RP)              :: sigma_sa = 2.0_RP/3.0_RP
      real(kind=RP)              :: rmax  = 2.0_RP
      real(kind=RP)              :: cw1
      real(kind=RP)              :: ct3   = 1.2_RP
      real(kind=RP)              :: ct4   = 0.5_RP
!
!     Trip term ft2 = ct3 exp(-ct4 chi²) in the positive branch ("sa ft2", default .false. = SA-noft2):
!        P = cb1 (1 - ft2) Stilde rho theta,   D = mu_ref (cw1 fw - cb1 ft2/kappa²) rho theta²/d²
!     With ft2 (and "sa negative production = standard") dP/dtheta is continuous at theta = 0:
!     cb1 (1 - ct3) Omega on both sides (without ft2 it jumps from cb1 Omega to cb1 (1 - ct3) Omega).
      logical                    :: useFt2 = .false.
!
!     Production for theta < 0 ("sa negative production"):
!        .false. ("gn", default): P = cb1 Omega rho theta gn(chi), gn = 1 - 1000 chi²/(1+chi²)
!        .true.  ("standard"):    P = cb1 (1 - ct3) Omega rho theta    (SA-neg, Allmaras, Johnson
!                                 & Spalart 2012; Lodares et al., JCP 455 (2022), eq. 16)
      logical                    :: standardNegativeProduction = .false.

      contains
!        procedure         :: Destruct          => Class_Destruct
         procedure         :: Initialize        => SAmodel_Initialize
         
         procedure, private ::      Compute_chi
         procedure, private ::      Compute_fv1
         procedure, private ::      Compute_fv2
         procedure, private ::      Compute_sbar
         procedure, private ::      Compute_modifiedvorticity
         procedure, private ::      Compute_gn
         procedure, private ::      Compute_ft2
         procedure, private ::      Compute_g
         procedure, private ::      Compute_fw
         procedure, private ::      Compute_ProductionTerm
         procedure, private ::      Compute_DestructionTerm
         procedure, private ::      Compute_AdditionalSourceTermKappa

         procedure, public  :: ComputeViscosity    => SA_ComputeViscosity
         procedure          :: ComputeSourceTerms  => SA_Compute_SourceTerms          
         procedure          :: ComputeSourceJacobian => SA_Compute_SourceJacobian
   end type Spalart_Almaras_t
!

!
   class(Spalart_Almaras_t), allocatable   :: SAmodel

!  ========
   contains
!  ========
!
!/////////////////////////////////////////////////////////
!
!        Class constructor
!        -----------------
!
!/////////////////////////////////////////////////////////
      subroutine InitializeTurbulenceModel(model, controlVariables)
         implicit none
         class(Spalart_Almaras_t), allocatable        :: model
         class(FTValueDictionary),  intent(in) :: controlVariables
!
!        ---------------
!        Local variables         
!        ---------------

         if (.not. allocated(model)) allocate( Spalart_Almaras_t :: model)

         call model % Initialize(controlVariables)
            
      end subroutine InitializeTurbulenceModel


      subroutine SAmodel_Initialize(self, controlVariables)
         implicit none
         class(Spalart_Almaras_t)              :: self
         class(FTValueDictionary),  intent(in) :: controlVariables

         character(len=LINE_LENGTH) :: negProd

         self % cw1  = self % cb1 / POW2(self % kappa)  + (1.0_RP + self % cb2)/ self % sigma_sa

         self % useFt2 = controlVariables % logicalValueForKey("sa ft2")
         if ( controlVariables % containsKey("sa rmax") ) then
            self % rmax = controlVariables % doublePrecisionValueForKey("sa rmax")
         end if

         self % standardNegativeProduction = .false.
         if ( controlVariables % containsKey("sa negative production") ) then
            negProd = controlVariables % stringValueForKey("sa negative production", LINE_LENGTH)
            call toLower(negProd)
            select case (trim(negProd))
            case ("standard")
               self % standardNegativeProduction = .true.
            case ("gn")
               self % standardNegativeProduction = .false.
            case default
               error stop 'SA :: "sa negative production" must be "gn" or "standard"'
            end select
         end if

      end subroutine SAmodel_Initialize
!

!/////////////////////////////////////////////////////////
!  
!        Suitable subroutines for Variable_procedure
!        ---------------------------------------------
!
!/////////////////////////////////////////////////////////
!

      subroutine SA_ComputeViscosity(self, rhotheta, kinematic_viscocity, rho, mu, mu_t, eta, xvec)
         implicit none
         class(Spalart_Almaras_t), intent(inout) :: self
         real(kind=RP), intent(in)            :: rhotheta
         real(kind=RP), intent(in)            :: rho
         real(kind=RP), intent(in)            :: kinematic_viscocity
         real(kind=RP), intent(in)            :: mu
         real(kind=RP), intent(inout)         :: mu_t
         real(kind=RP), intent(inout)         :: eta
         real(kind=RP), intent(in) , optional :: xvec(3)

         real(kind=RP)            :: fv1
         real(kind=RP)            :: chi
         real(kind=RP)            :: theta, etaexact

         theta = rhotheta / rho
         call self % Compute_chi(theta, kinematic_viscocity, chi)
         call self % Compute_fv1(chi, fv1)

         if (theta .GE. 0.0_RP ) then
            mu_t = rho * theta * fv1 
            eta  = dimensionless % mu * mu * (1.0_RP + chi) / self % sigma_sa
        else
             mu_t = 0.0_RP       
             eta  = dimensionless % mu * mu * (1.0_RP + chi + (POW2(chi))/2.0_RP) / self % sigma_sa
        endif 

      end subroutine SA_ComputeViscosity

      !/////////////////////////////////////////////////////////
! Compute Spallart Almaras Source  terms

       subroutine SA_Compute_SourceTerms(self, rhotheta, kinematic_viscocity, rho, dwall,&
                                         Q, Q_x, Q_y, Q_z, S_SA, xvec)
         implicit none
         !-----------------------------------------------------------
         class(Spalart_Almaras_t), intent(inout) :: self
         real(kind=RP), intent(in)            :: rhotheta
         real(kind=RP), intent(in)            :: kinematic_viscocity
         real(kind=RP), intent(in)            :: rho
         real(kind=RP), intent(in)            :: dwall
         real(kind=RP), intent(in)            :: Q(NCONS)
         real(kind=RP), intent(in)            :: Q_x(NCONS)
         real(kind=RP), intent(in)            :: Q_y(NCONS)
         real(kind=RP), intent(in)            :: Q_z(NCONS)
         real(kind=RP), intent(out)           :: S_SA(NCONS)
         real(kind=RP), intent(in) , optional :: xvec(NDIM)

         !-----------------------------------------------------------
         real(kind=RP)           :: chi , sbar, Production, thetaexact, rhoexact, DESTRUCTION2, DESTRUCTION1, DESTRUCTION3
         real(kind=RP)           :: theta
         real(kind=RP)           :: vort, somega
         real(kind=RP)           :: fv1
         real(kind=RP)           :: production_G
         real(kind=RP)           :: destruction_Y
         real(kind=RP)           :: source_Kappa
         real(kind=RP)           :: U_x(NDIM)
         real(kind=RP)           :: U_y(NDIM)
         real(kind=RP)           :: U_z(NDIM)         
         real(kind=RP)           :: Theta_x, Theta_y, Theta_z
         theta = rhotheta / rho
         call getVelocityGradients(Q,Q_x,Q_y,Q_z,U_x,U_y,U_z)
         call ComputeVorticity(U_x, U_y, U_z, vort)
         call geteddyviscositygradients(Q, Q_x, Q_y, Q_z, Theta_x, Theta_y, Theta_z)

         call self % Compute_chi(theta, kinematic_viscocity, chi)
         call self % Compute_fv1(chi, fv1)

         if (dwall .GT. 0.0_RP) then 
            call self % Compute_ProductionTerm(chi, fv1, vort, rho, theta, dwall,  production_G)
            call self % Compute_DestructionTerm(chi, fv1, vort, rho, theta, dwall,  destruction_Y)       
         else
            production_G = 0.0_RP
            destruction_Y = 0.0_RP
         endif

         call self % Compute_AdditionalSourceTermKappa(rho, Theta_x, Theta_y, Theta_z, source_Kappa)   

         S_SA(1:5) = 0.0_RP
         S_SA(6)   = production_G - destruction_Y + source_Kappa 
            
     end subroutine SA_Compute_SourceTerms



!/////////////////////////////////////////////////////////
!
!     ---------------------------------------------------------------------------------------
!     SA_Compute_SourceJacobian:
!        Jacobian of the source term of SA_Compute_SourceTerms with respect to the conserved
!        variables at a point, dS/dQ, with the gradients ∇Q frozen (the dependence through the
!        gradients couples different nodes and is neglected). Only the SA equation has a source:
!
!           S6 = P - D + K,
!           P  = cb1 Stilde q6               (theta >= 0)    P = cb1 Omega q6 gn(chi)   (theta < 0)
!                                                            (gn = 1 - ct3 with "sa negative production = standard")
!           D  = mu_ref cw1 fw q6 theta/d²   (theta >= 0)    D = -mu_ref cw1 q6 theta/d² (theta < 0)
!           K  = mu_ref cb2 rho |∇theta|²/sigma
!
!        with q6 = rho theta, chi = q6/S (S: Sutherland's law), and all the functions of the model
!        (fv1, fv2, Sbar, Stilde, r, g, fw, gn) differentiated with the chain rule. The vorticity
!        Omega and ∇theta depend on Q through 1/rho and the velocity (∇Q constant).
!
!        mode = SA_SOURCE_JAC_FULL:     full Jacobian (default)
!               SA_SOURCE_JAC_NEGATIVE: only min(dS6/dq6, 0): the destruction-like part of the
!                                       diagonal, which can only make the implicit operator more
!                                       diagonally dominant (robust choice for preconditioning)
!               SA_SOURCE_JAC_NONE:     zero
!     ---------------------------------------------------------------------------------------
      subroutine SA_Compute_SourceJacobian(self, Q, Q_x, Q_y, Q_z, dwall, mode, dS_dQ, dS_dGradQ)
!
!        Jacobian of the SA source term (only row IRHOTHETA is non-zero):
!           dS_dQ    : with respect to Q, at constant ∇Q
!           dS_dGradQ: with respect to ∇Q (optional), dS_dGradQ(:,c,d) = dS/d(∂Q_c/∂x_d).
!                      ∇Q enters through the vorticity magnitude (production, S̃ and r) and
!                      through ∇θ (the cb2 term). It is needed near walls, where the
!                      dependence of the source on the vorticity is strong.
!        The derivatives are computed with respect to the NV = NCONS*(1+NDIM) variables
!        [Q, ∇Q], the gradient ∂Q_c/∂x_d being the variable NCONS + c + NCONS*(d-1).
!
         implicit none
         !-----------------------------------------------------------
         class(Spalart_Almaras_t), intent(inout) :: self
         real(kind=RP), intent(in)            :: Q(NCONS)
         real(kind=RP), intent(in)            :: Q_x(NCONS)
         real(kind=RP), intent(in)            :: Q_y(NCONS)
         real(kind=RP), intent(in)            :: Q_z(NCONS)
         real(kind=RP), intent(in)            :: dwall
         integer,       intent(in)            :: mode
         real(kind=RP), intent(out)           :: dS_dQ(NCONS,NCONS)
         real(kind=RP), intent(out), optional :: dS_dGradQ(NCONS,NCONS,NDIM)
         !-----------------------------------------------------------
         integer, parameter :: NV = NCONS * (1 + NDIM)
         real(kind=RP) :: rho, invRho, q6, theta, T, S, chi, fv1, fv2, sbar, stilde, Omega, r, g, fw, gn, A
         real(kind=RP) :: c, kd2, cv13, cw36, a_lim, x6
         real(kind=RP) :: gradQ(NCONS,NDIM), u(NDIM), Gu(NDIM,NDIM), vortVec(NDIM), gradTheta(NDIM)
         real(kind=RP), dimension(NV) :: e1, e6, dtheta, dS_, dchi, dfv1, dfv2, dsbar, dstilde, dOmega
         real(kind=RP), dimension(NV) :: dr, dg, dfw, dgn, dP, dD, dK, dft2
         real(kind=RP) :: ft2
         real(kind=RP) :: dGu(NDIM,NDIM), dvort(NDIM), dgradTheta(NDIM)
         integer       :: cc, j, k, gc, gd
         !-----------------------------------------------------------

         dS_dQ = 0.0_RP
         if ( present(dS_dGradQ) ) dS_dGradQ = 0.0_RP
         if ( mode == SA_SOURCE_JAC_NONE ) return

         c     = dimensionless % mu
         rho   = Q(IRHO)
         invRho = 1.0_RP / rho
         q6    = Q(IRHOTHETA)
         theta = q6 * invRho
         e1 = 0.0_RP ; e1(IRHO) = 1.0_RP
         e6 = 0.0_RP ; e6(IRHOTHETA) = 1.0_RP
!
!        theta and chi = q6/S
!        --------------------
         dtheta = -theta * invRho * e1 + invRho * e6
         T    = Temperature(Q)
         S    = SutherlandsLaw(T)
         dS_  = 0.0_RP
         dS_(1:NCONS) = SutherlandDeriv(Q,T)
         chi  = q6 / S
         dchi = e6 / S - q6 * dS_ / (S*S)
!
!        Vorticity magnitude (as ComputeVorticity) and ∇theta, and their derivatives at constant ∇Q
!        ------------------------------------------------------------------------------------------
         gradQ(:,IX) = Q_x ; gradQ(:,IY) = Q_y ; gradQ(:,IZ) = Q_z
         u = Q(IRHOU:IRHOW) * invRho
         do j = 1, NDIM
            Gu(j,:)      = invRho * gradQ(IRHOU:IRHOW,j) - u * invRho * gradQ(IRHO,j)     ! Gu(j,k) = du_k/dx_j
            gradTheta(j) = invRho * gradQ(IRHOTHETA,j) - theta * invRho * gradQ(IRHO,j)
         end do
         call CurlVector(Gu, vortVec)
         Omega = norm2(vortVec)

         dOmega = 0.0_RP
         dK     = 0.0_RP
         do cc = 1, NV
            dGu = 0.0_RP
            dgradTheta = 0.0_RP
            if ( cc > NCONS ) then
!              Derivative with respect to gc = ∂Q_gc/∂x_gd
               gc = mod(cc - NCONS - 1, NCONS) + 1
               gd = (cc - NCONS - 1) / NCONS + 1
               select case (gc)
               case (IRHO)
                  dGu(gd,:)      = -u * invRho
                  dgradTheta(gd) = -theta * invRho
               case (IRHOU:IRHOW)
                  dGu(gd,gc-IRHOU+1) = invRho
               case (IRHOTHETA)
                  dgradTheta(gd) = invRho
               end select
            else
            select case (cc)
            case (IRHO)
               do j = 1, NDIM
                  dGu(j,:)      = -Gu(j,:) * invRho + u * gradQ(IRHO,j) * invRho**2
                  dgradTheta(j) = -gradTheta(j) * invRho + theta * gradQ(IRHO,j) * invRho**2
               end do
            case (IRHOU:IRHOW)
               k = cc - IRHOU + 1
               do j = 1, NDIM
                  dGu(j,k) = -gradQ(IRHO,j) * invRho**2
               end do
            case (IRHOTHETA)
               dgradTheta = -gradQ(IRHO,:) * invRho**2
            end select
            end if
            if ( Omega > 0.0_RP ) then
               call CurlVector(dGu, dvort)
               dOmega(cc) = dot_product(vortVec, dvort) / Omega
            end if
            dK(cc) = 2.0_RP * rho * dot_product(gradTheta, dgradTheta)
         end do
         dK = c * self % cb2 * ( sum(gradTheta**2) * e1 + dK ) / self % sigma_sa

         dP = 0.0_RP
         dD = 0.0_RP

         if ( dwall > 0.0_RP ) then
            kd2  = POW2(self % kappa) * POW2(dwall)
            cv13 = self % cv1**3

            if ( theta >= 0.0_RP ) then
!
!              Production
!              ----------
               fv1   = (chi**3)/(chi**3 + cv13)
               dfv1  = 3.0_RP * cv13 * chi*chi / (chi**3 + cv13)**2 * dchi
               fv2   = 1.0_RP - chi / (1.0_RP + chi * fv1)
               dfv2  = (chi*chi * dfv1 - dchi) / (1.0_RP + chi * fv1)**2
               sbar  = c * theta * fv2 / kd2
               dsbar = c * (dtheta * fv2 + theta * dfv2) / kd2

               if (sbar >= - self % cv2 * Omega) then
                  stilde  = Omega + sbar
                  dstilde = dOmega + dsbar
               else
!                 Stilde = Omega + Omega (cv2² Omega + cv3 sbar)/(a - sbar), a = (cv3 - 2 cv2) Omega
                  a_lim   = (self % cv3 - 2.0_RP * self % cv2) * Omega
                  stilde  = Omega + Omega * (POW2(self % cv2) * Omega + self % cv3 * sbar) / (a_lim - sbar)
                  dstilde = dOmega &
                          + dOmega * (POW2(self % cv2) * Omega + self % cv3 * sbar) / (a_lim - sbar) &
                          + Omega * ( (POW2(self % cv2) * dOmega + self % cv3 * dsbar) * (a_lim - sbar) &
                                    - (POW2(self % cv2) * Omega + self % cv3 * sbar) &
                                      * ((self % cv3 - 2.0_RP * self % cv2) * dOmega - dsbar) ) / (a_lim - sbar)**2
               end if

               dP = self % cb1 * (dstilde * q6 + stilde * e6)
               if ( self % useFt2 ) then
                  ft2  = self % ct3 * exp(- self % ct4 * chi*chi)
                  dft2 = - 2.0_RP * self % ct4 * chi * ft2 * dchi
                  dP   = dP * (1.0_RP - ft2) - self % cb1 * stilde * q6 * dft2
               end if
!
!              Destruction: D = c cw1 fw q6 theta / d²
!              ---------------------------------------
               if ( stilde == 0.0_RP ) then
                  r  = self % rmax
                  dr = 0.0_RP
               else
                  r = c * theta / (stilde * kd2)
                  if ( r < self % rmax ) then
                     dr = c * (dtheta / stilde - theta * dstilde / (stilde*stilde)) / kd2
                  else
                     r  = self % rmax
                     dr = 0.0_RP
                  end if
               end if
               g    = r + self % cw2 * (r**6 - r)
               dg   = (1.0_RP + self % cw2 * (6.0_RP * r**5 - 1.0_RP)) * dr
               cw36 = self % cw3**6
               A    = ((1.0_RP + cw36) / (g**6 + cw36))**(1.0_RP/6.0_RP)
               fw   = g * A
               dfw  = A * cw36 / (g**6 + cw36) * dg

               dD = c * self % cw1 * (dfw * q6 * theta + fw * (e6 * theta + q6 * dtheta)) / POW2(dwall)
               if ( self % useFt2 ) then
                  dD = dD - c * self % cb1 / POW2(self % kappa) &
                          * (dft2 * q6 * theta + ft2 * (e6 * theta + q6 * dtheta)) / POW2(dwall)
               end if

            else
!
!              Negative SA
!              -----------
               if ( self % standardNegativeProduction ) then
                  gn  = 1.0_RP - self % ct3
                  dgn = 0.0_RP
               else
                  gn  = 1.0_RP - (1000.0_RP*POW2(chi))/(1.0_RP + POW2(chi))
                  dgn = -2000.0_RP * chi / (1.0_RP + chi*chi)**2 * dchi
               end if
               dP  = self % cb1 * (dOmega * q6 * gn + Omega * (e6 * gn + q6 * dgn))
               dD  = - c * self % cw1 * (e6 * theta + q6 * dtheta) / POW2(dwall)
            end if
         end if

         dS_dQ(IRHOTHETA,:) = dP(1:NCONS) - dD(1:NCONS) + dK(1:NCONS)

         if ( mode == SA_SOURCE_JAC_NEGATIVE ) then
            x6    = min(dS_dQ(IRHOTHETA,IRHOTHETA), 0.0_RP)
            dS_dQ = 0.0_RP
            dS_dQ(IRHOTHETA,IRHOTHETA) = x6
         else if ( present(dS_dGradQ) ) then
            do gd = 1, NDIM
               dS_dGradQ(IRHOTHETA,:,gd) = dP(NCONS*gd+1:NCONS*(gd+1)) - dD(NCONS*gd+1:NCONS*(gd+1)) &
                                         + dK(NCONS*gd+1:NCONS*(gd+1))
            end do
         end if

      contains

         pure subroutine CurlVector(G, w)
!           Curl of a velocity gradient G(j,k) = du_k/dx_j (with the signs of ComputeVorticity)
            implicit none
            real(kind=RP), intent(in)  :: G(NDIM,NDIM)
            real(kind=RP), intent(out) :: w(NDIM)
            w = [ G(2,3) - G(3,2), G(3,1) - G(1,3), G(1,2) - G(2,1) ]
         end subroutine CurlVector

         pure function SutherlandDeriv(Q,T) result(dMu_dQ)
!           Derivative of SutherlandsLaw(Temperature(Q)) with respect to Q
            implicit none
            real(kind=RP), intent(in) :: Q(NCONS), T
            real(kind=RP)             :: dMu_dQ(NCONS)
            real(kind=RP)             :: tildeT
            tildeT = T * TemperatureReNormalization_Sutherland
            dMu_dQ = TemperatureReNormalization_Sutherland * (1._RP + S_div_TRef_Sutherland)/(tildeT + S_div_TRef_Sutherland) &
                   * sqrt(tildeT) * (1.5_RP - tildeT/(tildeT + S_div_TRef_Sutherland)) * TemperatureDeriv(Q)
         end function SutherlandDeriv

      end subroutine SA_Compute_SourceJacobian

!/////////////////////////////////////////////////////////
      subroutine Compute_chi(self, theta, kinematic_viscocity, chi)
         implicit none
         class(Spalart_Almaras_t), intent(inout) :: self
         real(kind=RP), intent(in)            :: theta
         real(kind=RP), intent(in)            :: kinematic_viscocity
         real(kind=RP), intent(out)           :: chi

         chi = theta / kinematic_viscocity

      end subroutine Compute_chi

      subroutine Compute_fv1(self, chi, fv1)
         implicit none
         class(Spalart_Almaras_t), intent(inout) :: self
         real(kind=RP), intent(in)            :: chi
         real(kind=RP), intent(out)            :: fv1

         fv1 = (chi**3.0_RP)/((chi**3.0_RP) + (self % cv1)**3.0_RP)

      end subroutine Compute_fv1

!/////////////////////////////////////////////////////////
! compute production terms 

      subroutine Compute_ProductionTerm(self, chi, fv1, vort, rho, theta, dwall, production_G)
         implicit none
         !-----------------------------------------------------------
         class(Spalart_Almaras_t), intent(inout) :: self
         real(kind=RP), intent(in)            :: chi
         real(kind=RP), intent(in)            :: fv1
         real(kind=RP), intent(in)            :: vort
         real(kind=RP), intent(in)            :: rho
         real(kind=RP), intent(in)            :: theta
         real(kind=RP), intent(in)            :: dwall
         real(kind=RP), intent(inout)         :: production_G
         !-----------------------------------------------------------
         real(kind=RP)                        :: fv2
         real(kind=RP)                        :: sbar, stilda 
         real(kind=RP)                        :: gn, PRODUCTION1, PRODUCTION2, PRODUCTION3

      if (theta .GE. 0.0_RP ) then

            fv2    =  Compute_fv2(self, chi, fv1)
            sbar   =  Compute_sbar(self, theta, dwall, fv2)
            stilda =  Compute_modifiedvorticity(self, vort, sbar)
            production_G = self % cb1 * stilda * rho * theta
            if ( self % useFt2 ) production_G = production_G * (1.0_RP - Compute_ft2(self, chi))
            
         else
            if ( self % standardNegativeProduction ) then
               production_G = self % cb1 * (1.0_RP - self % ct3) * vort * rho * theta
            else
               gn = Compute_gn(self, chi)
               production_G = self % cb1 * vort * rho * theta * gn 
            end if
            
         end if 

      end subroutine Compute_ProductionTerm

      function Compute_fv2(self, chi, fv1) result(fv2)
         implicit none
         class(Spalart_Almaras_t), intent(inout) :: self
         real(kind=RP), intent(in)            :: chi
         real(kind=RP), intent(in)            :: fv1
         real(kind=RP)                        :: fv2

         fv2 = 1.0_RP - chi / (1.0_RP + chi * fv1) 
     
      end function Compute_fv2

      function Compute_sbar(self, theta, dwall, fv2) result(sbar)
         implicit none
         class(Spalart_Almaras_t), intent(inout) :: self
         real(kind=RP), intent(in)            :: theta
         real(kind=RP), intent(in)            :: fv2
         real(kind=RP), intent(in)            :: dwall
         real(kind=RP)                        :: sbar

         sbar =  dimensionless % mu * theta * fv2/ (POW2(self % kappa) * POW2(dwall) ) 
     
      end function Compute_sbar

      function Compute_modifiedvorticity(self, vort, sbar) result(stilda)
         implicit none
         class(Spalart_Almaras_t), intent(inout) :: self
         real(kind=RP), intent(in)            :: vort
         real(kind=RP), intent(in)            :: sbar
         real(kind=RP)                        :: stilda

         IF (sbar .GE. - self % cv2 * vort) then
            stilda = vort + sbar 
         ELSE
            stilda =  vort +  (vort*(POW2(self % cv2)*vort + self % cv3 * sbar))/((self % cv3 - 2.0_RP* self % cv2)*vort - sbar)
         END IF     
      end function Compute_modifiedvorticity

      function Compute_ft2(self, chi) result (ft2)
         implicit none
         class(Spalart_Almaras_t), intent(in) :: self
         real(kind=RP), intent(in)            :: chi
         real(kind=RP)                        :: ft2

         ft2 = self % ct3 * exp(- self % ct4 * POW2(chi))

      end function Compute_ft2

      function Compute_gn(self, chi) result (gn)
         implicit none
         class(Spalart_Almaras_t), intent(inout) :: self
         real(kind=RP), intent(in)            :: chi
         real(kind=RP)                        :: gn

         gn = 1.0_RP - (1000.0_RP*POW2(chi))/(1.0_RP + POW2(chi) )

     end function Compute_gn

!/////////////////////////////////////////////////////////
! compute destruction terms 
      
      subroutine Compute_DestructionTerm(self, chi, fv1, vort, rho, theta, dwall, destruction_Y)
         implicit none
         class(Spalart_Almaras_t), intent(inout) :: self
         real(kind=RP), intent(in)            :: chi
         real(kind=RP), intent(in)            :: fv1
         real(kind=RP), intent(in)            :: vort
         real(kind=RP), intent(in)            :: rho
         real(kind=RP), intent(in)            :: theta
         real(kind=RP), intent(in)            :: dwall
         real(kind=RP), intent(inout)         :: destruction_Y
         
         real(kind=RP)            :: g
         real(kind=RP)            :: fw
         real(kind=RP)            :: fv2
         real(kind=RP)            :: sbar, stilda 

         if (theta .GE. 0.0_RP ) then
            fv2    =  Compute_fv2(self, chi, fv1)
            sbar   =  Compute_sbar(self, theta, dwall, fv2)
            stilda =  Compute_modifiedvorticity(self, vort, sbar)
            g  = Compute_g(self, theta, dwall, stilda)
            fw = Compute_fw(self, g)
            destruction_Y =    dimensionless % mu * self % cw1 * fw * (rho*POW2(theta))/(POW2(dwall))          
            if ( self % useFt2 ) then
               destruction_Y = destruction_Y - dimensionless % mu * self % cb1 * Compute_ft2(self, chi) &
                                             / POW2(self % kappa) * (rho*POW2(theta))/(POW2(dwall))
            end if
         else
            destruction_Y =  - dimensionless % mu * self % cw1 * (rho*POW2(theta))/(POW2(dwall)) 
         end if 

      end subroutine Compute_DestructionTerm

      function Compute_g(self, theta, dwall, stilda) result(g)
         implicit none
         class(Spalart_Almaras_t), intent(inout) :: self
         real(kind=RP), intent(in)            :: theta
         real(kind=RP), intent(in)            :: dwall
         real(kind=RP), intent(in)            :: stilda
         real(kind=RP)                        :: g
         real(kind=RP)                        :: r
         
         if (stilda .EQ. 0.0_RP) then
            r = self % rmax
         else 
            r = min(dimensionless % mu * theta/(stilda * POW2(self % kappa) * POW2(dwall)), self % rmax )
         endif

         g = r + self % cw2 * ( (r**6.0_RP) - r)

      end function Compute_g

      function Compute_fw(self, g) result(fw)
         implicit none
         class(Spalart_Almaras_t), intent(inout) :: self
         real(kind=RP), intent(in)            :: g
         real(kind=RP)            :: fw

         fw = g * ((1.0_RP + self % cw3**6.0_RP) / (g**6.0_RP + self % cw3**6.0_RP))**(1.0_RP/6.0_RP)

      end function Compute_fw

!/////////////////////////////////////////////////////////
! compute additional source  terms

       subroutine Compute_AdditionalSourceTermKappa(self, rho, Theta_x, Theta_y, Theta_z, source_Kappa)
         implicit none
         class(Spalart_Almaras_t), intent(inout) :: self
         real(kind=RP), intent(in)            :: rho
         real(kind=RP), intent(in)            :: Theta_x
         real(kind=RP), intent(in)            :: Theta_y
         real(kind=RP), intent(in)            :: Theta_z
         real(kind=RP), intent(inout)           :: source_Kappa

         source_Kappa  = dimensionless % mu * self % cb2 * rho * (POW2(Theta_x) + POW2(Theta_y) + POW2(Theta_z)) / self % sigma_sa
               
      end subroutine Compute_AdditionalSourceTermKappa

   
end module SpallartAlmarasTurbulence