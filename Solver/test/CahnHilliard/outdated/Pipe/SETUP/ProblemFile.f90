#include "Includes.h"
#define USER_DEFINED_INITIAL_CONDITION
#include "ProblemFileDefaults.h"

         subroutine UserDefinedInitialCondition(mesh &
#if defined(NAVIERSTOKES)
                                        , thermodynamics_ &
                                        , dimensionless_  &
                                        , refValues_ &
#endif
#if defined(CAHNHILLIARD)
                                        , multiphase_ &
#endif
                                        )
!
!           ------------------------------------------------
!           called to set the initial condition for the flow
!              - by default it sets an uniform initial
!                 condition.
!           ------------------------------------------------
!
            use smconstants
            use physicsstorage
            use hexmeshclass
            use fluiddata
            implicit none
            class(hexmesh)                      :: mesh
#if defined(NAVIERSTOKES)
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
#endif
#if defined(CAHNHILLIARD)
            type(Multiphase_t),     intent(in)  :: multiphase_
#endif
!
!           ---------------
!           local variables
!           ---------------
!
           interface
              FUNCTION RandomNormal(mean,sigma)
                      USE SMConstants
                      IMPLICIT NONE
                      REAL(KIND=RP) :: RandomNormal
                      REAL(KIND=RP) :: mean
                      REAL(KIND=RP) :: sigma
              end function randomnormal
           end interface

            integer        :: eid, i, j, k
            real(kind=RP)  :: qq, u, v, w, p
            real(kind=RP)  :: r2, x(NDIM)
#if defined(NAVIERSTOKES)
            real(kind=RP)  :: Q(NCONS), phi, theta
#endif
!
!           ---------------------------------------
!           Cahn-Hilliard default initial condition
!           ---------------------------------------
!
#if defined(CAHNHILLIARD)
            call random_seed()

            do eid = 1, mesh % no_of_elements
               associate( Nx => mesh % elements(eid) % Nxyz(1), &
                          Ny => mesh % elements(eid) % Nxyz(2), &
                          Nz => mesh % elements(eid) % Nxyz(3) )
               associate(e => mesh % elements(eID) % storage)
               call random_number(e % c)
               e % c = 2.0_RP * (e % c - 0.5_RP)
               end associate
               end associate
            end do
#endif
!
!           ---------------------------------------
!           Navier-Stokes default initial condition
!           ---------------------------------------
!
#if defined(NAVIERSTOKES)
            associate ( gammaM2 => dimensionless_ % gammaM2, &
                        gamma => thermodynamics_ % gamma )
            theta = refvalues_ % AOAtheta*(pi/180.0_RP)
            phi   = refvalues_ % AOAphi*(pi/180.0_RP)

            do eID = 1, mesh % no_of_elements
               associate( Nx => mesh % elements(eID) % Nxyz(1), &
                          ny => mesh % elemeNts(eID) % nxyz(2), &
                          Nz => mesh % elements(eID) % Nxyz(3) )
               do k = 0, Nz;  do j = 0, Ny;  do i = 0, Nx
                  x = mesh % elements(eID) % geom % x(:,i,j,k)
                  r2 = x(1) * x(1) + x(2) * x(2)

                  qq = 1.0_RP
                  u  = qq*cos(theta)*cos(phi)
                  v  = qq*sin(theta)*cos(phi)
                  w  = 2.0_RP * qq*sin(phi) * ( 1.0_RP - r2)

                  u = u + RandomNormal(0.0_RP, 0.1_RP)
                  v = v + RandomNormal(0.0_RP, 0.1_RP)
                  w = w + RandomNormal(0.0_RP, 0.1_RP)

#if defined(CAHNHILLIARD)
                  q(1) = multiphase_ % tildeRho * mesh % elements(eid) % storage % c(1,i,j,k) + multiphase_ % barRho
#else
                  q(1) = 1.0_RP
#endif
                  p    = q(1)/(gammaM2)
                  q(2) = q(1)*u
                  q(3) = q(1)*v
                  q(4) = q(1)*w
                  q(5) = p/(gamma - 1._RP) + 0.5_RP*q(1)*(u**2 + v**2 + w**2)

                  mesh % elements(eID) % storage % q(:,i,j,k) = q
               end do;        end do;        end do
               end associate
            end do

            end associate
#endif

         end subroutine UserDefinedInitialCondition
!

         FUNCTION RandomNormal(mean,sigma)
            ! RandomNormal function taken from a StackOverflow post

            ! mean  : mean of distribution
            ! sigma : number of standard deviations

            USE SMConstants

            IMPLICIT NONE

            REAL(KIND=RP) :: RandomNormal
            REAL(KIND=RP) :: mean
            REAL(KIND=RP) :: sigma

            REAL          :: rand_num
            REAL(KIND=RP) :: tmp
            REAL(KIND=RP) :: fac
            REAL(KIND=RP) :: gsave
            REAL(KIND=RP) :: rsq
            REAL(KIND=RP) :: r1
            REAL(KIND=RP) :: r2
            INTEGER       :: flag

            SAVE :: flag
            SAVE :: gsave
            DATA flag /0/

            IF (flag .EQ. 0) THEN
                  rsq = 2.0_RP

                  DO WHILE(rsq .GE. 1.0_RP .OR. rsq .EQ. 0.0_RP)
                        CALL RANDOM_NUMBER(rand_num)
                        r1  = 2.0_RP * rand_num - 1.0_RP
                        CALL RANDOM_NUMBER(rand_num)
                        r2  = 2.0_RP * rand_num - 1.0_RP
                        rsq = r1 * r1 + r2 * r2
                  ENDDO

                  fac   = SQRT( -2.0_RP * LOG( rsq ) / rsq )
                  gsave = r1 * fac
                  tmp   = r2 * fac
                  flag  = 1
            ELSE
                  tmp   = gsave
                  flag  = 0
            ENDIF

            RandomNormal = tmp * sigma + mean

            RETURN

            END FUNCTION RandomNormal

      
