#include "Includes.h"
!
!//////////////////////////////////////////////////////////////////////////////////////////
!
!     Wall-model boundary condition (wall-stress model)
!     -------------------------------------------------
!
!     Wall on which the near-wall layer is not resolved: the wall shear stress is given
!     by a wall model (WallFunctionBC, "wall function" keywords in the control file) and
!     no-slip is NOT imposed, neither on the inviscid flux nor on the gradients:
!
!        * Inviscid flux (FlowState): slip wall. The ghost state mirrors the normal
!          momentum and keeps the tangential one, density and total energy.
!        * Gradients (FlowGradVars): slip. The boundary value has the tangential velocity
!          of the interior, zero normal velocity and the interior internal energy.
!        * Viscous flux (FlowNeumann): no mass flux, adiabatic (no heat flux and no work,
!          the wall is at rest). The momentum flux is the wall shear stress, which the
!          spatial discretization computes with the wall model before calling FlowNeumann.
!
!     With the Spalart-Allmaras model the turbulence variable is zero at the wall
!     (Dirichlet, in the ghost state and in the gradients) and its diffusive flux is the
!     computed one: in the log layer nu_tilde = kappa u_tau y is linear through zero, so the
!     polynomial of the wall element can represent it.
!
!     The boundary is a wall for the rest of the code (wall distance, wall surfaces). It
!     must be listed in "wall function boundaries" (checked in Initialize_WallConnection).
!
!        #define boundary bname
!           type = WallModel
!        #end
!
!     Only adiabatic walls at rest are supported.
!
!     Only compressible Navier-Stokes and Spalart-Allmaras Reynolds-Averaged Navier-Stokes (RANS)
!     are supported.
!
!//////////////////////////////////////////////////////////////////////////////////////////
!
module WallModelBCClass
   use SMConstants
   use VariableConversion
   use PhysicsStorage
   use GenericBoundaryConditionClass
   use NoSlipWallBCClass, only: NoSlipWallBC_t
   use FluidData
   use HexMeshClass
   use ZoneClass
   implicit none

   private
   public WallModelBC_t

   type, extends(NoSlipWallBC_t) :: WallModelBC_t
      contains
         procedure         :: Describe          => WallModelBC_Describe
#if defined(NAVIERSTOKES)
         procedure         :: FlowState         => WallModelBC_FlowState
         procedure         :: FlowGradVars      => WallModelBC_FlowGradVars
         procedure         :: FlowNeumann       => WallModelBC_FlowNeumann
#endif
   end type WallModelBC_t

   interface WallModelBC_t
      module procedure ConstructWallModelBC
   end interface WallModelBC_t
!
!  ========
   contains
!  ========
!
      function ConstructWallModelBC(bname)
         implicit none
         type(WallModelBC_t)          :: ConstructWallModelBC
         character(len=*), intent(in) :: bname
!
!        Same settings as a no-slip wall (read from the "#define boundary" block)
!        ------------------------------------------------------------------------
         ConstructWallModelBC % NoSlipWallBC_t = NoSlipWallBC_t(bname)
         ConstructWallModelBC % BCType = "wallmodel"

#if !defined(NAVIERSTOKES)
!
!        The wall model only exists for the compressible Navier-Stokes (and SA) solvers
!        ------------------------------------------------------------------------------
         write(STD_OUT,'(A,A,A)') 'Boundary "', trim(bname), '": the WallModel boundary condition is only available '// &
                                  'for the compressible Navier-Stokes (NS, NSSA) solvers'
         errorMessage(STD_OUT)
         error stop
#endif

#if defined(NAVIERSTOKES)
         if ( .not. ConstructWallModelBC % isAdiabatic ) then
            write(STD_OUT,'(A,A,A)') 'Boundary "', trim(bname), '": the WallModel boundary condition only supports adiabatic walls'
            errorMessage(STD_OUT)
            error stop
         end if
#endif
#ifdef FLOW
         if ( any(ConstructWallModelBC % vWall /= 0.0_RP) ) then
            write(STD_OUT,'(A,A,A)') 'Boundary "', trim(bname), '": the WallModel boundary condition only supports walls at rest'
            errorMessage(STD_OUT)
            error stop
         end if
#endif

      end function ConstructWallModelBC

      subroutine WallModelBC_Describe(self)
         implicit none
         class(WallModelBC_t),  intent(in)  :: self
         write(STD_OUT,'(30X,A,A28,A)') "->", " Boundary condition type: ", "WallModel"
         write(STD_OUT,'(30X,A,A28,A)') "->", ' Wall shear stress: ', "wall model (slip wall)"
#ifdef NAVIERSTOKES
         write(STD_OUT,'(30X,A,A28,A)') "->", ' Thermal type: ', "Adiabatic"
#endif
      end subroutine WallModelBC_Describe
!
!////////////////////////////////////////////////////////////////////////////
!
!        Compressible Navier--Stokes (and Spalart-Allmaras)
!        --------------------------------------------------
!
!////////////////////////////////////////////////////////////////////////////
!
#if defined(NAVIERSTOKES)
      subroutine WallModelBC_FlowState(self, mesh, zone)
!
!        ************************************************************
!           Slip-wall ghost state: mirror the normal momentum, keep
!           density, tangential momentum and total energy (the kinetic
!           energy does not change). SA: nu_tilde = 0 at the wall.
!        ************************************************************
!
         implicit none
         class(WallModelBC_t),    intent(in)    :: self
         type(HexMesh),           intent(inout) :: mesh
         type(Zone_t),            intent(in)    :: zone
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP) :: qNorm
         real(kind=RP) :: Q(NCONS)
         integer       :: i, j, zonefID, fID

         !$acc parallel loop gang present(mesh, zone) private(fID) async(1)
         do zonefID = 1, zone % no_of_faces
            fID = zone % faces(zonefID)
            !$acc loop vector collapse(2) private(Q, qNorm)
            do j = 0, mesh % faces(fID) % Nf(2)  ; do i = 0, mesh % faces(fID) % Nf(1)
               Q = mesh % faces(fID) % storage(1) % Q(:,i,j)
               qNorm = mesh % faces(fID) % geom % normal(IX,i,j) * Q(IRHOU) + &
                       mesh % faces(fID) % geom % normal(IY,i,j) * Q(IRHOV) + &
                       mesh % faces(fID) % geom % normal(IZ,i,j) * Q(IRHOW)
               Q(IRHOU:IRHOW) = Q(IRHOU:IRHOW) - 2.0_RP * qNorm * mesh % faces(fID) % geom % normal(:,i,j)
#if defined(SPALARTALMARAS)
               Q(IRHOTHETA) = -Q(IRHOTHETA)
#endif
               mesh % faces(fID) % storage(2) % Q(:,i,j) = Q
            enddo ; enddo
         enddo
         !$acc end parallel loop

      end subroutine WallModelBC_FlowState

      subroutine WallModelBC_FlowGradVars(self, mesh, zone)
!
!        **************************************************************
!           Gradient variables at the wall: tangential velocity of the
!           interior, zero normal velocity, interior density and
!           internal energy. SA: nu_tilde = 0 at the wall.
!        **************************************************************
!
         implicit none
         class(WallModelBC_t),   intent(in)    :: self
         type(HexMesh),          intent(inout) :: mesh
         type(Zone_t),           intent(in)    :: zone
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)  :: Q_aux(NCONS), Q(NCONS)
         real(kind=RP)  :: u_int(NGRAD), u_star(NGRAD)
         real(kind=RP)  :: qNorm, e_int, invRho
         integer        :: i, j, zonefID, fID

         !$acc parallel loop gang present(mesh, zone) private(fID) async(1)
         do zonefID = 1, zone % no_of_faces
            fID = zone % faces(zonefID)
            !$acc loop vector collapse(2) private(Q, Q_aux, u_star, u_int, qNorm, e_int, invRho)
            do j = 0, mesh % faces(fID) % Nf(2)  ; do i = 0, mesh % faces(fID) % Nf(1)

               Q = mesh % faces(fID) % storage(1) % Q(:,i,j)
               call GradientVariables_Selector(grad_vars, NCONS, NGRAD, Q, u_int, 0.0_RP, 0.0_RP)

               invRho = 1.0_RP / Q(IRHO)
               e_int  = invRho*(Q(IRHOE) - 0.5_RP*invRho*(POW2(Q(IRHOU))+POW2(Q(IRHOV))+POW2(Q(IRHOW))))
               qNorm  = mesh % faces(fID) % geom % normal(IX,i,j) * Q(IRHOU) + &
                        mesh % faces(fID) % geom % normal(IY,i,j) * Q(IRHOV) + &
                        mesh % faces(fID) % geom % normal(IZ,i,j) * Q(IRHOW)

               Q_aux(IRHO)        = Q(IRHO)
               Q_aux(IRHOU:IRHOW) = Q(IRHOU:IRHOW) - qNorm * mesh % faces(fID) % geom % normal(:,i,j)
               Q_aux(IRHOE)       = Q(IRHO)*e_int + 0.5_RP*invRho*(POW2(Q_aux(IRHOU))+POW2(Q_aux(IRHOV))+POW2(Q_aux(IRHOW)))
#if defined(SPALARTALMARAS)
               Q_aux(IRHOTHETA)   = 0.0_RP
#endif
               call GradientVariables_Selector(grad_vars, NCONS, NGRAD, Q_aux, u_star, 0.0_RP, 0.0_RP)

               mesh % faces(fID) % storage(1) % unStar(:,1,i,j) = (u_star-u_int) * mesh % faces(fID) % geom % normal(1,i,j) * mesh % faces(fID) % geom % jacobian(i,j)
               mesh % faces(fID) % storage(1) % unStar(:,2,i,j) = (u_star-u_int) * mesh % faces(fID) % geom % normal(2,i,j) * mesh % faces(fID) % geom % jacobian(i,j)
               mesh % faces(fID) % storage(1) % unStar(:,3,i,j) = (u_star-u_int) * mesh % faces(fID) % geom % normal(3,i,j) * mesh % faces(fID) % geom % jacobian(i,j)

            enddo ; enddo
         enddo
         !$acc end parallel loop

      end subroutine WallModelBC_FlowGradVars

      subroutine WallModelBC_FlowNeumann(self, mesh, zone)
!
!        ***********************************************************************
!           Viscous flux at the wall: no mass flux and adiabatic wall at rest
!           (no heat flux, no work). The momentum flux, the wall shear stress of
!           the wall model, and the SA diffusive flux are kept.
!        ***********************************************************************
!
         implicit none
         class(WallModelBC_t),  intent(in)     :: self
         type(HexMesh),         intent(inout)  :: mesh
         type(Zone_t),          intent(in)     :: zone
!
!        ---------------
!        Local variables
!        ---------------
!
         integer        :: i, j, zonefID, fID

         !$acc parallel loop gang present(mesh, zone) private(fID) async(1)
         do zonefID = 1, zone % no_of_faces
            fID = zone % faces(zonefID)
            !$acc loop vector collapse(2)
            do j = 0, mesh % faces(fID) % Nf(2)  ; do i = 0, mesh % faces(fID) % Nf(1)
               mesh % faces(fID) % storage(2) % FStar(IRHO,i,j)  = 0.0_RP
               mesh % faces(fID) % storage(2) % FStar(IRHOE,i,j) = 0.0_RP
            enddo ; enddo
         enddo
         !$acc end parallel loop

      end subroutine WallModelBC_FlowNeumann
#endif

end module WallModelBCClass
