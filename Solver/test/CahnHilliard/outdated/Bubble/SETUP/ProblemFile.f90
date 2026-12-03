#include "Includes.h"
#define USER_DEFINED_INITIAL_CONDITION
#define USER_DEFINED_PERIODIC_OPERATION
#include "ProblemFileDefaults.h"

         subroutine UserDefinedInitialCondition(mesh              &
#if defined(NAVIERSTOKES)
                                              , thermodynamics_   &
                                              , dimensionless_    &
                                              , refvalues_        &
#endif
#if defined(CAHNHILLIARD)
                                              , multiphase_       &
#endif

)
!
!           ------------------------------------------------
!           called to set the initial condition for the flow
!              - by default it sets an uniform initial
!                 condition.
!           ------------------------------------------------
!
            use SMConstants
            use PhysicsStorage
            use HexMeshClass
            use FluidData
            implicit none
            class(HexMesh)                      :: mesh
#if defined(NAVIERSTOKES)
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refvalues_
#endif
#if defined(CAHNHILLIARD)
            type(Multiphase_t),     intent(in)  :: multiphase_
#endif
!
!           ---------------
!           local variables
!           ---------------
!
            integer        :: eid, i, j, k
            real(kind=RP)  :: qq, u, v, w, p, x(NDIM)
#if defined(NAVIERSTOKES)
            real(kind=RP)  :: Q(NCONS), phi, theta
#endif

#if defined(NAVIERSTOKES)
            associate ( gammaM2 => dimensionless_ % gammaM2, &
                        gamma   => thermodynamics_ % gamma )
            theta = refvalues_ % aoatheta*(pi/180.0_RP)
            phi   = refvalues_ % aoaphi*(pi/180.0_RP)

            do eid = 1, mesh % no_of_elements
               associate( nx => mesh % elements(eid) % nxyz(1), &
                          ny => mesh % elements(eid) % nxyz(2), &
                          nz => mesh % elements(eid) % nxyz(3) )
               do k = 0, nz;  do j = 0, ny;  do i = 0, nx
                  qq = 1.0_RP
                  u  = qq*cos(theta)*cos(phi)
                  v  = qq*sin(theta)*cos(phi)
                  w  = qq*sin(phi)

                  q(1) = 1.0_RP
                  p    = 1.0_RP/(gammam2)
                  q(2) = q(1)*u
                  q(3) = q(1)*v
                  q(4) = q(1)*w
                  q(5) = p/(gamma - 1._RP) + 0.5_RP*q(1)*(u**2 + v**2 + w**2)

                  mesh % elements(eid) % storage % q(:,i,j,k) = q

               end do;        end do;        end do
               end associate

            end do
            end associate
#endif

#if defined(CAHNHILLIARD)
            do eID = 1, mesh % no_of_elements
               associate(e => mesh % elements(eID))
               do k = 0, e % Nxyz(3)   ; do j = 0, e % Nxyz(2)    ; do i = 0, e % Nxyz(1)
                  x = e % geom % x(:,i,j,k)

                  if ( (abs(x(1)-20.0_RP) .le. 7.0_RP) .and. (abs(x(3)-20.0_RP) .le. 7.0_RP)) then
                     e % storage % c(1,i,j,k) = -1.0_RP
                  else
                     e % storage % c(1,i,j,k) =  1.0_RP
                  end if

               end do                  ; end do                   ; end do
               end associate
            end do
#endif

         end subroutine UserDefinedInitialCondition
!
         SUBROUTINE UserDefinedPeriodicOperation(mesh, time, dt, Monitors)
!
!           ----------------------------------------------------------
!           Called at the output interval to allow periodic operations
!           to be performed
!           ----------------------------------------------------------
!
            USE HexMeshClass
            use SMConstants
            use MonitorsClass
            IMPLICIT NONE
            class(HexMesh)               :: mesh
            REAL(KIND=RP)                :: time
            type(Monitor_t), intent(in) :: monitors
            integer     :: eID

#if defined(CAHNHILLIARD)
            do eID = 1, mesh % no_of_elements
               if ( any(isnan(mesh % elements(eID) % storage % c) )) then
                  print*, "NAN!!!!"
                  error stop
               end if
            end do
#endif

         END SUBROUTINE UserDefinedPeriodicOperation
!
<<<<<<< HEAD
!

