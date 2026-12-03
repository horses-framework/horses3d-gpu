#include "Includes.h"
module EllipticDiscretizations
   use SMConstants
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
#ifdef FLOW
   public   ViscousDiscretization
   public   ViscousIsIP, ViscousIPsigma, SetViscousIPDeviceData
#endif
#if defined(CAHNHILLIARD)
   public   CHDiscretization
#endif


#ifdef FLOW
   class(EllipticDiscretization_t), allocatable  :: ViscousDiscretization
   !$acc declare create(ViscousDiscretization)
!
!  Copies of the IP settings of ViscousDiscretization that can be read in device code,
!  where the type-bound (polymorphic) IP Riemann solver cannot be called
!  -----------------------------------------------------------------------------------
   logical                                       :: ViscousIsIP = .false.
   real(kind=RP)                                 :: ViscousIPsigma = 0.0_RP
   !$acc declare create(ViscousIsIP, ViscousIPsigma)
#endif
#if defined(CAHNHILLIARD)
   class(EllipticDiscretization_t), allocatable  :: CHDiscretization
   !$acc declare create(CHDiscretization)
#endif

#ifdef FLOW
   contains
!
!     ---------------------------------------------------------------------------
!     Set ViscousIsIP and ViscousIPsigma from ViscousDiscretization (call it after
!     ViscousDiscretization % Construct) and copy them to the device
!     ---------------------------------------------------------------------------
      subroutine SetViscousIPDeviceData()
         implicit none

         ViscousIsIP    = .false.
         ViscousIPsigma = 0.0_RP

         if ( allocated(ViscousDiscretization) ) then
            select type ( ViscousDiscretization )
            type is ( InteriorPenalty_t )
               ViscousIsIP    = .true.
               ViscousIPsigma = ViscousDiscretization % sigma
            end select
         end if

         !$acc update device(ViscousIsIP, ViscousIPsigma)

      end subroutine SetViscousIPDeviceData
#endif

end module EllipticDiscretizations