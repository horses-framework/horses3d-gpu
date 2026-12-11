#include "Includes.h"
#define USER_DEFINED_FINALIZE
#include "ProblemFileDefaults.h"

!

!
         SUBROUTINE UserDefinedFinalize(mesh, time, iter, maxResidual &
#if defined(NAVIERSTOKES)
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
            use PhysicsStorage
            use FluidData
            use MonitorsClass
            use FTAssertions
            IMPLICIT NONE
            class(HexMesh)                        :: mesh
            REAL(KIND=RP)                         :: time
            integer                               :: iter
            real(kind=RP)                         :: maxResidual
#if defined(NAVIERSTOKES)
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
#if defined(NAVIERSTOKES)
            CHARACTER(LEN=29)                  :: testName           = "Re 48 Cylinder with IP+BDF2"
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
!#ifdef HAS_MKL  ! Version 18.0.2 (The LU routines that are used modify the residuals slightly)
            INTEGER                            :: iterations(3:7) = [2, 0, 0, 0, 0]
            REAL(KIND=RP), DIMENSION(3:7)      :: residuals = [2.8410807014535745E+01_RP, 0E-11_RP, &
                                                               0E-011_RP, 0E-011_RP, &
                                                               0E-011_RP]
            real(kind=RP), parameter           :: wake_u = -4.2936896453733210E-006_RP
            real(kind=RP), parameter           :: cd = 4.8357956435307337_RP
            real(kind=RP), parameter           :: cl = 8.1127751421217198E-06_RP

!~#else
!~            INTEGER                            :: iterations(3:7) = [2, 0, 0, 0, 0]
!~            REAL(KIND=RP), DIMENSION(3:7)      :: residuals = [28.516589371759036_RP, 0E-011_RP, &
!~                                                               0E-011_RP, 0E-011_RP, &
!~                                                               0E-011_RP]
!~            real(kind=RP), parameter           :: wake_u = -4.5319588018831309E-006_RP
!~            real(kind=RP), parameter           :: cd = 4.8760727342198127_RP
!~            real(kind=RP), parameter           :: cl = -5.8462394242342341E-005_RP
!~#endif

            N = mesh % elements(1) % Nxyz(1) ! This works here because all the elements have the same order in all directions

            CALL initializeSharedAssertionsManager
            sharedManager => sharedAssertionsManager()

            CALL FTAssertEqual(expectedValue = iterations(N), &
                               actualValue   = iter, &
                               msg           = "Number of time steps")

            CALL FTAssertEqual(expectedValue = residuals(N), &
                               actualValue   = maxResidual, &
                               tol           = 1.d-11, &
                               msg           = "Final maximum residual")

            CALL FTAssertEqual(expectedValue = 1.0_RP + wake_u , &
                               actualValue   = 1.0_RP + monitors % probes(1) % values(1,1) , &
                               tol           = 1.d-11, &
                               msg           = "Wake final x-velocity at the point [0,2.0,4.0]")

            CALL FTAssertEqual(expectedValue = 1.0_RP + cd, &
                               actualValue   = 1.0_RP + monitors % surfaceMonitors(1) % values(1), &
                               tol           = 1.d-11, &
                               msg           = "Drag coefficient")

            CALL FTAssertEqual(expectedValue = 1.0_RP + cl  , &
                               actualValue   = 1.0_RP + monitors % surfaceMonitors(2) % values(1) , &
                               tol           = 1.d-11, &
                               msg           = "Lift coefficient")

            CALL sharedManager % summarizeAssertions(title = testName,iUnit = 6)

            IF ( sharedManager % numberOfAssertionFailures() == 0 )     THEN
               WRITE(6,*) testName, " ... Passed"
               WRITE(6,*) "This test case has no expected solution yet, only checks the residual after 2 iterations."
            ELSE
               WRITE(6,*) testName, " ... Failed"
               WRITE(6,*) "NOTE: Failure is expected when the max eigenvalue procedure is changed."
               WRITE(6,*) "      If that is done, re-compute the expected values and modify this procedure"
               WRITE(6,*) "   -> Failure is also expected when external LU factorization routines are used."
                error stop 99
            END IF
            WRITE(6,*)

            CALL finalizeSharedAssertionsManager
            CALL detachSharedAssertionsManager
#endif

         END SUBROUTINE UserDefinedFinalize
!

