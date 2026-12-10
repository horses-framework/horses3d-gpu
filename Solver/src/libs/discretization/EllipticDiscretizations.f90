#include "Includes.h"
module EllipticDiscretizations
   use SMConstants
   use PhysicsStorage, only: NCONS
   use EllipticDiscretizationClass
   use EllipticBR1
   use EllipticIP
   use EllipticBR2
   implicit none

   private
   public   EllipticFlux_f, GetViscosity_f
   public   EllipticDiscretization_t, BassiRebay1_t, BassiRebay2_t, InteriorPenalty_t
   public   SIPG, IIPG, NIPG
   public   ELLIPTIC_NS, ELLIPTIC_NSSA, ELLIPTIC_iNS, ELLIPTIC_CH, ELLIPTIC_MU
   public   ELLIPTIC_BR1, ELLIPTIC_BR2, ELLIPTIC_IP
#if defined(FLOW) && !defined(MULTIPHASE)
   public   Elliptic_RiemannSolver_acc
   public   ViscousDiscretizationAlt, SelectViscousDiscretization, ViscousIsIP, CurrentViscousScheme
#endif
#ifdef FLOW
   public   ViscousDiscretization
#endif
#if defined(CAHNHILLIARD)
   public   CHDiscretization
#endif


#ifdef FLOW
   class(EllipticDiscretization_t), allocatable  :: ViscousDiscretization
   !$acc declare create(ViscousDiscretization)
!  Per-mesh viscous scheme: meshes with viscousScheme = 1 (e.g. the p = 0 level of a p-multigrid) use the alternate
!  discretization ("coarse viscous discretization"). The two objects are swapped (move_alloc) when a mesh with
!  another scheme is evaluated, so that every user of ViscousDiscretization sees the scheme of the current mesh.
   class(EllipticDiscretization_t), allocatable  :: ViscousDiscretizationAlt
   integer                                       :: CurrentViscousScheme = 0
#endif
#if defined(CAHNHILLIARD)
   class(EllipticDiscretization_t), allocatable  :: CHDiscretization
   !$acc declare create(CHDiscretization)
#endif

#if defined(FLOW) && !defined(MULTIPHASE)
   contains
!
!     ----------------------------------------------------------------------------
!     Device-callable numerical viscous flux at an interior/MPI face. The type-bound
!     RiemannSolver cannot be called in device code, so the scheme is selected here,
!     once per face, from the scheme and sigma of the discretization:
!        call Elliptic_RiemannSolver_acc(f, NCONS, NGRAD, ViscousDiscretization % scheme, &
!                                        ViscousDiscretization % sigma, f % storage(2) % FStar)
!     * IP:       average of the viscous fluxes minus the IP penalty (IP_RiemannSolver_acc)
!     * BR1, BR2: average of the viscous fluxes (BR1_RiemannSolver_acc)
!     Not available for MULTIPHASE, whose BR1 flux takes additional penalty arguments,
!     nor without FLOW (the face viscosity storage mu_NS is FLOW only).
!     ----------------------------------------------------------------------------
      subroutine Elliptic_RiemannSolver_acc(f, nEqn, nGradEqn, scheme, sigma, flux)
         !$acc routine vector
         use FaceClass
         implicit none
         type(Face),    intent(in)  :: f
         integer,       intent(in)  :: nEqn
         integer,       intent(in)  :: nGradEqn
         integer,       intent(in)  :: scheme
         real(kind=RP), intent(in)  :: sigma
         real(kind=RP), intent(out) :: flux(1:NCONS,0:f % Nf(1),0:f % Nf(2))

         select case (scheme)
         case (ELLIPTIC_IP)
            call IP_RiemannSolver_acc(f, nEqn, nGradEqn, sigma, flux)
         case default
            call BR1_RiemannSolver_acc(f, nEqn, nGradEqn, flux)
         end select

      end subroutine Elliptic_RiemannSolver_acc

      subroutine SelectViscousDiscretization(scheme)
         implicit none
         integer, intent(in) :: scheme
         class(EllipticDiscretization_t), allocatable :: tmp
         if ( scheme == CurrentViscousScheme ) return
         if ( .not. allocated(ViscousDiscretizationAlt) ) then
            write(*,'(A)') 'SelectViscousDiscretization: a mesh requests the alternate viscous scheme, but "coarse viscous discretization" is not set'
            error stop
         end if
         call move_alloc(ViscousDiscretization, tmp)
         call move_alloc(ViscousDiscretizationAlt, ViscousDiscretization)
         call move_alloc(tmp, ViscousDiscretizationAlt)
         CurrentViscousScheme = scheme
      end subroutine SelectViscousDiscretization

      logical function ViscousIsIP()
         implicit none
         ViscousIsIP = .false.
         if ( .not. allocated(ViscousDiscretization) ) return
         select type (vd => ViscousDiscretization)
         type is (InteriorPenalty_t)
            ViscousIsIP = .true.
         end select
      end function ViscousIsIP
#endif

end module EllipticDiscretizations
