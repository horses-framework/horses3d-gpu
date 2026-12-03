#include "Includes.h"
#define USER_DEFINED_INITIAL_CONDITION
#define USER_DEFINED_FINALIZE
#include "ProblemFileDefaults.h"

#if defined(NAVIERSTOKES)
#define NNS NCONS
#define NGRADNS NGRAD
#elif defined(INCNS)
#define NNS NCONS
#define NGRADNS NCONS
#endif

!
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
            integer        :: eid, i, j, k
            real(kind=RP)  :: qq, u, v, w, p, x, z, rho
#if defined(NAVIERSTOKES)
            real(kind=RP)  :: Q(NCONS), phi, theta
#endif
!
!           ---------------------------------------
!           Cahn-Hilliard default initial condition
!           ---------------------------------------
!
#if defined(CAHNHILLIARD)
            do eid = 1, mesh % no_of_elements
               associate(e => mesh % elements(eID))
               do k = 0, e % Nxyz(3); do j = 0, e % Nxyz(2); do i = 0, e % Nxyz(1)
                  x = e % geom % x(1,i,j,k)
                  z = e % geom % x(2,i,j,k)

                  e % storage % c(1,i,j,k) = 0.5_RP + 0.01_RP*(cos(0.105_RP*x)*cos(0.11_RP*z) + &
                                 (cos(0.13_RP*x)*cos(0.087_RP*z))**2 + cos(0.025_RP*x-0.15_RP*z) * &
                                 cos(0.07_RP*x - 0.02_RP*z))
               end do               ; end do                ; end do
               e % storage % c = (e % storage % c - 0.5_RP) * 5.0_RP
               e % storage % Q(1,:,:,:) = multiphase_ % tildeRho * e % storage % c(1,:,:,:) + multiphase_ % barRho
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
                  rho = mesh % elements(eID) % storage % Q(IRHO,i,j,k)
                  u  = 0.0_RP
                  v  = 0.0_RP
                  w  = 0.0_RP

                  q(1) = rho
                  p    = rho/(gammaM2)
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

#if defined(INCNS)
            do eID = 1, mesh % no_of_elements
               associate( Nx => mesh % elements(eID) % Nxyz(1), &
                          ny => mesh % elemeNts(eID) % nxyz(2), &
                          Nz => mesh % elements(eID) % Nxyz(3) )
               do k = 0, Nz;  do j = 0, Ny;  do i = 0, Nx
                  mesh % elements(eID) % storage % q(:,i,j,k) = [1.0_RP, 0.0_RP, 0.0_RP, 0.0_RP, 0.0_RP]
               end do;        end do;        end do
               end associate
            end do
#endif

         end subroutine UserDefinedInitialCondition
!
         SUBROUTINE UserDefinedFinalize(mesh, time, iter, maxResidual &
#if defined(NAVIERSTOKES) || defined(INCNS)
                                                    , thermodynamics_ &
                                                    , dimensionless_  &
                                                    , refValues_ &
#endif
#if defined(CAHNHILLIARD)
                                                    , multiphase_ &
#endif
                                                    , monitors, &
                                                      elapsedTime, &
                                                      CPUTime   )
!
!           --------------------------------------------------------
!           Called after the solution computed to allow, for example
!           error tests to be performed
!           --------------------------------------------------------
!
            use SMConstants
            USE HexMeshClass
            use FTAssertions
            use PhysicsStorage
            use FluidData
            use MonitorsClass
            IMPLICIT NONE
            class(HexMesh)                        :: mesh
            REAL(KIND=RP)                         :: time
            integer                               :: iter
            real(kind=RP)                         :: maxResidual
#if defined(NAVIERSTOKES) || defined(INCNS)
            type(Thermodynamics_t), intent(in)    :: thermodynamics_
            type(Dimensionless_t),  intent(in)    :: dimensionless_
            type(RefValues_t),      intent(in)    :: refValues_
#endif
#if defined(CAHNHILLIARD)
            type(Multiphase_t),     intent(in)    :: multiphase_
#endif
            type(Monitor_t),        intent(in)    :: monitors
            real(kind=RP),             intent(in) :: elapsedTime
            real(kind=RP),             intent(in) :: CPUTime
!
!           ---------------
!           Local variables
!           ---------------
!
            real(kind=RP), parameter   :: res(6) = [1.10289225288006_RP, &
                                                    4.18337424690376_RP, &
                                                    5.81187846520980_RP, &
                                                    9.128455041076324E-014_RP, &
                                                    243.746573081999_RP, &
                                                    120.193275531547_RP]

            CHARACTER(LEN=119)                 :: testName           = "T-Jokisaari benchmark"
            TYPE(FTAssertionsManager), POINTER :: sharedManager
            LOGICAL                            :: success

             CALL initializeSharedAssertionsManager
             sharedManager => sharedAssertionsManager()

             CALL FTAssertEqual(expectedValue = monitors % residuals % values(1,1) + 1.0_RP, &
                                actualValue   = res(1) + 1.0_RP, &
                                tol           = maxResidual*1.0e-10_RP, &
                                msg           = "density transport residual")

             CALL FTAssertEqual(expectedValue = monitors % residuals % values(2,1) + 1.0_RP, &
                                actualValue   = res(2) + 1.0_RP, &
                                tol           = maxResidual*1.0e-10_RP, &
                                msg           = "x-momentum residual")

             CALL FTAssertEqual(expectedValue = monitors % residuals % values(3,1) + 1.0_RP, &
                                actualValue   = res(3) + 1.0_RP, &
                                tol           = maxResidual*1.0e-10_RP, &
                                msg           = "y-momentum residual")

             CALL FTAssertEqual(expectedValue = monitors % residuals % values(4,1) + 1.0_RP, &
                                actualValue   = res(4) + 1.0_RP, &
                                tol           = maxResidual*1.0e-10_RP, &
                                msg           = "z-momentum residual")

             CALL FTAssertEqual(expectedValue = monitors % residuals % values(5,1) + 1.0_RP, &
                                actualValue   = res(5) + 1.0_RP, &
                                tol           = maxResidual*1.0e-10_RP, &
                                msg           = "div-V residual")

             CALL FTAssertEqual(expectedValue = monitors % residuals % values(6,1) + 1.0_RP, &
                                actualValue   = res(6) + 1.0_RP, &
                                tol           = maxResidual*1.0e-10_RP, &
                                msg           = "concentration residual")

             CALL sharedManager % summarizeAssertions(title = testName,iUnit = 6)

             IF ( sharedManager % numberOfAssertionFailures() == 0 )     THEN
                WRITE(6,*) testName, " ... Passed"
                WRITE(6,*) "This test case has no expected solution yet, only checks the residual after 100 iterations."
             ELSE
                WRITE(6,*) testName, " ... Failed"
                WRITE(6,*) "NOTE: Failure is expected when the max eigenvalue procedure is changed."
                WRITE(6,*) "      If that is done, re-compute the expected values and modify this procedure"
                 error stop 99
             END IF
             WRITE(6,*)

             CALL finalizeSharedAssertionsManager
             CALL detachSharedAssertionsManager

         END SUBROUTINE UserDefinedFinalize
!
