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
            real(kind=RP),          intent(in) :: elapsedTime
            real(kind=RP),          intent(in) :: CPUTime
!
!           ---------------
!           Local variables
!           ---------------
!
#if defined(NAVIERSTOKES)
            character(len=29)                  :: testName = "Forward Facing Step (SSPRK43)"
            type(FTAssertionsManager), pointer :: sharedManager
            real(kind=RP), parameter           :: res(5) = [ 5272.8265_RP, &
                                                             1508.0536_RP,  &
                                                             786.2639_RP,  &
                                                             0.0_RP,       &
                                                             4542.3299_RP  ]

            call initializeSharedAssertionsManager
            sharedManager => sharedAssertionsManager()

            call FTAssertEqual(expectedValue = res(1), &
                               actualValue   = monitors % residuals % values(1,1), &
                               tol           = 1.0e-3_RP, &
                               msg           = "Continuity residual")

            call FTAssertEqual(expectedValue = res(2), &
                               actualValue   = monitors % residuals % values(2,1), &
                               tol           = 1.0e-3_RP, &
                               msg           = "X-momentum residual")

            call FTAssertEqual(expectedValue = res(3), &
                               actualValue   = monitors % residuals % values(3,1), &
                               tol           = 1.0e-3_RP, &
                               msg           = "Y-momentum residual")

            call FTAssertEqual(expectedValue = res(4) + 1.0_RP, &
                               actualValue   = monitors % residuals % values(4,1) + 1.0_RP, &
                               tol           = 1.0e-3_RP, &
                               msg           = "Z-momentum residual")

            call FTAssertEqual(expectedValue = res(5), &
                               actualValue   = monitors % residuals % values(5,1), &
                               tol           = 1.0e-3_RP, &
                               msg           = "Energy residual")

            call sharedManager % summarizeAssertions(title = testName,iUnit = 6)

            if ( sharedManager % numberOfAssertionFailures() == 0 ) then
               write(6,*) testName, " ... Passed"
               write(6,*) "This test checks if: "
               write(6,*) "   - The restart file was read correctly (changes in output file format)"
               write(6,*) "   - The residuals are 'exact' (1e-3)"
            else
               write(6,*) testName, " ... Failed"
               error stop 99
            end if
            write(6,*)

            call finalizeSharedAssertionsManager
            call detachSharedAssertionsManager
#endif
         END SUBROUTINE UserDefinedFinalize
!
