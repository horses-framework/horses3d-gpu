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
#if defined(NAVIERSTOKES)
            CHARACTER(LEN=29)                  :: testName  = "BIRK5NumJac"
            REAL(KIND=RP)                      :: maxError
            REAL(KIND=RP), ALLOCATABLE         :: QExpected(:,:,:,:)
            INTEGER                            :: eID
            INTEGER                            :: i, j, k, N
            TYPE(FTAssertionsManager), POINTER :: sharedManager
            LOGICAL                            :: success
            integer                            :: rank
            real(kind=RP), parameter           :: residuals(5) = [3.8762352378135978E-03, &
                                                                  2.0357135365803405E-01, &
                                                                  6.2106502115207317E-02, &
                                                                  2.1504101079341739E-03, &
                                                                  3.6892058530566123E+00 ]

            CALL initializeSharedAssertionsManager
            sharedManager => sharedAssertionsManager()

            CALL FTAssertEqual(expectedValue = residuals(1)+0.0_RP, &
                               actualValue   = monitors % residuals % values(1,1)+0.0_RP, &
                               tol           = 1.d+0, &
                               msg           = "Continuity residual")

            CALL FTAssertEqual(expectedValue = residuals(2)+0.0_RP, &
                               actualValue   = monitors % residuals % values(2,1)+0.0_RP, &
                               tol           = 1.d+0, &
                               msg           = "X-Momentum residual")

            CALL FTAssertEqual(expectedValue = residuals(3)+0.0_RP, &
                               actualValue   = monitors % residuals % values(3,1)+0.0_RP, &
                               tol           = 1.d+0, &
                               msg           = "Y-Momentum residual")

            CALL FTAssertEqual(expectedValue = residuals(4)+0.0_RP, &
                               actualValue   = monitors % residuals % values(4,1)+0.0_RP, &
                               tol           = 1.d+0, &
                               msg           = "Z-Momentum residual")

            CALL FTAssertEqual(expectedValue = residuals(5)+0.0_RP, &
                               actualValue   = monitors % residuals % values(5,1)+0.0_RP, &
                               tol           = 5.d+0, &
                               msg           = "Energy residual")

            IF ( sharedManager % numberOfAssertionFailures() == 0 )     THEN
               WRITE(6,*) testName, " ... Passed"
               WRITE(6,*) "This test checks if: "
               WRITE(6,*) "                     1. The GMSH mesh 2.2 has been read correctly."
               WRITE(6,*) "                     2. Numerical Jacobian is correctly computed with BR1."
               WRITE(6,*) "                     3. BIRK5 works alongside FAS."
            ELSE
               WRITE(6,*) testName, " ... Failed"
               WRITE(6,*) "NOTE: Failure is expected when the GMSH mesh has not been read correctly or the Jacobian computation does not work."
                error stop 99
            END IF
            WRITE(6,*)

            CALL finalizeSharedAssertionsManager
            CALL detachSharedAssertionsManager
#endif
         END SUBROUTINE UserDefinedFinalize
!
      
