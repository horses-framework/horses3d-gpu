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
            CHARACTER(LEN=29)                  :: testName           = "Re 200 Cylinder"
            REAL(KIND=RP)                      :: maxError
            REAL(KIND=RP), ALLOCATABLE         :: QExpected(:,:,:,:)
            INTEGER                            :: eID
            INTEGER                            :: i, j, k, N
            TYPE(FTAssertionsManager), POINTER :: sharedManager
            LOGICAL                            :: success
!
!           -----------------------------------------------------------------------------------------
!           Expected solutions.
!           wall 0.0 NoSlipAdiabaticWall
!           FARFIELD 0.0 Outflow
!           fix_p 0.0 Outflow
!           PERIODLEFT 0.0 Periodic
!           PERIODRIGHT 0.0 Periodic
!           -----------------------------------------------------------------------------------------
!
!           ------------------------------------------------
!           Expected Solutions: Acoustic path based on p-Adaptation and virtual surfaces
!           Number of iterations are for CFL of 0.1, for
!           the roe solver and mach = 0.2
!           ------------------------------------------------
!
#if defined(NAVIERSTOKES)
             INTEGER                            :: iterations(3:7) = [10, 0, 0, 0, 0]

             real(kind=RP), parameter :: residuals(5) = [ 9.7539428251830515E+01_RP, &
                                                          3.9435745411448971E+02_RP, &
                                                          1.4296798381890116E+02_RP, &
                                                          3.6759663606977993E-12_RP, &
                                                          5.6106720322543460E+03_RP]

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
                                tol           = 1.d-11, &
                                msg           = "Energy residual")

             CALL sharedManager % summarizeAssertions(title = testName,iUnit = 6)

             IF ( sharedManager % numberOfAssertionFailures() == 0 )     THEN
                WRITE(6,*) testName, " ... Passed"
                WRITE(6,*) "This test case has no expected solution yet, only checks the residual after 10 iterations."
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
      
