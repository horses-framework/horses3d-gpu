#include "Includes.h"
#define USER_DEFINED_FINALIZE
#include "ProblemFileDefaults.h"

!
!
         SUBROUTINE UserDefinedFinalize(mesh, time, iter, maxResidual &
#ifdef FLOW
                                                    , thermodynamics_ &
                                                    , dimensionless_  &
                                                    , refValues_ &
#endif
#ifdef CAHNHILLIARD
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
            use FTAssertions
            USE HexMeshClass
            use PhysicsStorage
            use FluidData
            use MonitorsClass
            IMPLICIT NONE
            CLASS(HexMesh)                        :: mesh
            REAL(KIND=RP)                         :: time
            integer                               :: iter
            real(kind=RP)                         :: maxResidual
#ifdef FLOW
            type(Thermodynamics_t), intent(in)    :: thermodynamics_
            type(Dimensionless_t),  intent(in)    :: dimensionless_
            type(RefValues_t),      intent(in)    :: refValues_
#endif
#ifdef CAHNHILLIARD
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
            CHARACTER(LEN=29)                  :: testName           = "Actuator Line"
            REAL(KIND=RP)                      :: maxError
            REAL(KIND=RP), ALLOCATABLE         :: QExpected(:,:,:,:)
            INTEGER                            :: eID
            INTEGER                            :: i, j, k, N
            TYPE(FTAssertionsManager), POINTER :: sharedManager
            LOGICAL                            :: success
!
!           --------------------------------------------------
!           Expected Solutions: Volume integral of source term
!           --------------------------------------------------
!
#if defined(NAVIERSTOKES)

            real(kind=RP), parameter :: residuals(5) = [ 8.3448348265495256E-03_RP,&
                                                         6.0418180386378295E-01_RP,&
                                                         2.3396790810953455E-01_RP,&
                                                         2.5949374476580855E-01_RP,&
                                                         2.3906860845643735E+01_RP]

            real(kind=RP), parameter :: source(5) =    [ 0.0000000000000000E+00_RP,&
                                                        -6.3277328483268723E-03_RP,&
                                                        -1.1490645475318143E-06_RP,&
                                                         2.9094005738307613E-07_RP,&
                                                         0.0000000000000000E+00_RP]

!
            CALL initializeSharedAssertionsManager
            sharedManager => sharedAssertionsManager()

            CALL FTAssertEqual(expectedValue = residuals(1)+1.0_RP, &
                               actualValue   = monitors % residuals % values(1,1)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Continuity residual")

            CALL FTAssertEqual(expectedValue = residuals(2)+1.0_RP, &
                               actualValue   = monitors % residuals % values(2,1)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "X-Momentum residual")

            CALL FTAssertEqual(expectedValue = residuals(3)+1.0_RP, &
                               actualValue   = monitors % residuals % values(3,1)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Y-Momentum residual")

            CALL FTAssertEqual(expectedValue = residuals(4)+1.0_RP, &
                               actualValue   = monitors % residuals % values(4,1)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Z-Momentum residual")

            CALL FTAssertEqual(expectedValue = residuals(5)+1.0_RP, &
                               actualValue   = monitors % residuals % values(5,1)+1.0_RP, &
                               tol           = 1.d-10, &
                               msg           = "Energy residual")

            CALL FTAssertEqual(expectedValue = source(1)+1.0_RP, &
                               actualValue   = monitors % volumeMonitors(1) % values(1,1)+1.0_RP, &
                               tol           = 1.0e-11_RP, &
                               msg           = "Continuity source")

            CALL FTAssertEqual(expectedValue = source(2)+1.0_RP, &
                               actualValue   = monitors % volumeMonitors(1) % values(2,1)+1.0_RP, &
                               tol           = 1.0e-11_RP, &
                               msg           = "X-Momentum source")

            CALL FTAssertEqual(expectedValue = source(3)+1.0_RP, &
                               actualValue   = monitors % volumeMonitors(1) % values(3,1)+1.0_RP, &
                               tol           = 1.0e-11_RP, &
                               msg           = "Y-Momentum source")

            CALL FTAssertEqual(expectedValue = source(4)+1.0_RP, &
                               actualValue   = monitors % volumeMonitors(1) % values(4,1)+1.0_RP, &
                               tol           = 1.0e-11_RP, &
                               msg           = "Z-Momentum source")

            CALL FTAssertEqual(expectedValue = source(5)+1.0_RP, &
                               actualValue   = monitors % volumeMonitors(1) % values(5,1)+1.0_RP, &
                               tol           = 1.0e-11_RP, &
                               msg           = "Energy source")

            CALL sharedManager % summarizeAssertions(title = testName,iUnit = 6)

            IF ( sharedManager % numberOfAssertionFailures() == 0 )     THEN
               WRITE(6,*) testName, " ... Passed"
               WRITE(6,*) "This test case has no expected solution yet, only checks the residual after 50 iterations."
            ELSE
               WRITE(6,*) testName, " ... Failed"
               WRITE(6,*) "NOTE: Failure is expected when the max eigenvalue procedure is changed."
               WRITE(6,*) "      If that is done, re-compute the expected values and modify this procedure"
                error stop 99
            END IF
            WRITE(6,*)

            CALL finalizeSharedAssertionsManager
            CALL detachSharedAssertionsManager
#endif

         END SUBROUTINE UserDefinedFinalize
!
