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
            CHARACTER(LEN=29)                  :: testName           = "Energy conserving test"
            REAL(KIND=RP)                      :: maxError
            REAL(KIND=RP), ALLOCATABLE         :: QExpected(:,:,:,:)
            INTEGER                            :: eID
            INTEGER                            :: i, j, k, N
            TYPE(FTAssertionsManager), POINTER :: sharedManager
            LOGICAL                            :: success
!
!           -----------------------------------------------------------------------------------------
!           Expected solutions.
!           InnerCylinder 0.0 NoSlipAdiabaticWall
!           Front 0.0 Inflow
!           bottom 0.0 FreeSlipWall
!           top 0.0 FreeSlipWall
!           Back 0.0 Inflow
!           Left 0.0 Inflow
!           Right 0.0 OutflowSpecifyP
!           -----------------------------------------------------------------------------------------
!
!           ------------------------------------------------
!           Expected Solutions: Wall conditions on the sides
!           Number of iterations are for CFL of 0.3, for
!           the roe solver and mach = 0.3
!           ------------------------------------------------
!
#if defined(NAVIERSTOKES)
            INTEGER                            :: iterations = 100

            real(kind=RP), parameter :: residuals(5) = [  2.4415089739574196E+01_RP, &
                                                          8.6843849810808749E+01_RP, &
                                                          2.3320718696514724E-11_RP, &
                                                          1.0767476753496668E+02_RP, &
                                                          7.7066863114976661E+02_RP]
            real(kind=RP), parameter           :: wake_u = 1.6680552562875707E-14_RP
            real(kind=RP), parameter           :: cd = 3.5801576759972349E+01_RP
            real(kind=RP), parameter           :: cl = 7.1731887843551334E-04_RP
            real(kind=RP), parameter           :: entr_bal = -1.6399730139900661E-15_RP
            real(kind=RP), parameter           :: entr_rate = -1.3377302251066867E-01_RP

!write(STD_OUT,'(A)',advance="no") "["
!do i = 1, 4
!write(STD_OUT,'(ES24.16,A)') monitors % residuals % values(i,1), "_RP, &"
!enddo
!write(STD_OUT,'(ES24.16,A)') monitors % residuals % values(5,1), "_RP]"
!write(STD_OUT,'(ES24.16,A)') monitors % probes(1) % values(1,1), "_RP"
!write(STD_OUT,'(ES24.16,A)') monitors % surfaceMonitors(1) % values(1), "_RP"
!write(STD_OUT,'(ES24.16,A)') monitors % surfaceMonitors(2) % values(1), "_RP"
!write(STD_OUT,'(ES24.16,A)') monitors % volumeMonitors(1) % values(1,1), "_RP"
!write(STD_OUT,'(ES24.16,A)') monitors % volumeMonitors(2) % values(1,1), "_RP"
!
            N = mesh % elements(1) % Nxyz(1) ! This works here because all the elements have the same order in all directions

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

            CALL FTAssertEqual(expectedValue = iterations, &
                               actualValue   = iter, &
                               msg           = "Number of time steps to tolerance")

            CALL FTAssertEqual(expectedValue = wake_u + 1.0_RP, &
                               actualValue   = monitors % probes(1) % values(1,1) + 1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Wake final x-velocity at the point [0,2.0,4.0]")

            CALL FTAssertEqual(expectedValue = cd, &
                               actualValue   = monitors % surfaceMonitors(1) % values(1), &
                               tol           = 1.d-11, &
                               msg           = "Drag coefficient")

            CALL FTAssertEqual(expectedValue = cl + 1.0_RP, &
                               actualValue   = monitors % surfaceMonitors(2) % values(1) + 1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Lift coefficient")

            CALL FTAssertEqual(expectedValue = entr_bal + 1.0_RP, &
                               actualValue   = monitors % volumeMonitors(1) % values(1,1) + 1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Energy balance")

            CALL FTAssertEqual(expectedValue = entr_rate + 1.0_RP, &
                               actualValue   = monitors % volumeMonitors(2) % values(1,1) + 1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Energy rate")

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
#endif

         END SUBROUTINE UserDefinedFinalize
!
      
