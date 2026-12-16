#include "Includes.h"
#define USER_DEFINED_INITIAL_CONDITION
#define USER_DEFINED_FINALIZE
#include "ProblemFileDefaults.h"

         subroutine UserDefinedInitialCondition(mesh &
#ifdef FLOW
                                        , thermodynamics_ &
                                        , dimensionless_  &
                                        , refValues_ &
#endif
#ifdef CAHNHILLIARD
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
#ifdef FLOW
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
#endif
#ifdef CAHNHILLIARD
            type(Multiphase_t),     intent(in)  :: multiphase_
#endif
!
!           ---------------
!           local variables
!           ---------------
!
            integer        :: eid, i, j, k
            real(kind=RP)  :: c, u, v, w, p, phi
            real(kind=RP)  :: x, y, z
!
!           ------------------------------------------------------
!           Incompressible Navier-Stokes default initial condition
!           ------------------------------------------------------
!
#if defined(MULTIPHASE)
            do eID = 1, mesh % no_of_elements
               associate( Nx => mesh % elements(eID) % Nxyz(1), &
                          ny => mesh % elemeNts(eID) % nxyz(2), &
                          Nz => mesh % elements(eID) % Nxyz(3) )
               do k = 0, Nz;  do j = 0, Ny;  do i = 0, Nx
                  x = mesh % elements(eID) % geom % x(IX,i,j,k)
                  y = mesh % elements(eID) % geom % x(IY,i,j,k)
                  z = mesh % elements(eID) % geom % x(IZ,i,j,k)

                  phi = 0.0_RP
                  c = 0.5_RP

                  u = 0.0_RP
                  v = 0.0_RP
                  w = 0.0_RP

                  p = 2*sin(PI*x)*sin(PI*y)

                  mesh % elements(eID) % storage % q(:,i,j,k) = [c,u,v,w,p]
               end do;        end do;        end do
               end associate
            end do
#endif

         end subroutine UserDefinedInitialCondition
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
            USE HexMeshClass
            use PhysicsStorage
            use FluidData
            use MonitorsClass
            use FTAssertions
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
            real(kind=RP)  :: x, y, z, c, locErr(5), phi, u, v, w, p, rho, rho0
            real(kind=RP), parameter  :: residuals_saved(5) = [7.3644444835909262E-02_RP, &
                                          1.6085710893905991E-00_RP, &
                                          1.6085710893905780E-00_RP, &
                                          1.6080541546271472E-17_RP, &
                                          3.2244103331817502E+02_RP]
            integer        :: i, j,k, eID
            CHARACTER(LEN=49)                  :: testName           = "Multiphase convergence non constant sound speed"
            real(kind=RP)  :: error(5)
            TYPE(FTAssertionsManager), POINTER :: sharedManager
            LOGICAL                            :: success

!
!           *********************************
!           Check the L-inf norm of the error
!           *********************************
!
#ifdef MULTIPHASE
            rho0 = dimensionless_ % rho(2)
#endif

            CALL initializeSharedAssertionsManager
            sharedManager => sharedAssertionsManager()

            CALL FTAssertEqual(expectedValue = residuals_saved(1), &
                               actualValue   = monitors % residuals % values(1,1), &
                               tol           = 1.d-11, &
                               msg           = "Conceentration Residual")

            CALL FTAssertEqual(expectedValue = residuals_saved(2), &
                               actualValue   = monitors % residuals % values(2,1), &
                               tol           = 1.d-11, &
                               msg           = "X-Momentum Residual")

            CALL FTAssertEqual(expectedValue = residuals_saved(3), &
                               actualValue   = monitors % residuals % values(3,1), &
                               tol           = 1.d-11, &
                               msg           = "Y-Momentum Residual")

            CALL FTAssertEqual(expectedValue = residuals_saved(4), &
                               actualValue   = monitors % residuals % values(4,1), &
                               tol           = 1.d-11, &
                               msg           = "Z-Momentum Residual")

            CALL FTAssertEqual(expectedValue = residuals_saved(5), &
                               actualValue   = monitors % residuals % values(5,1), &
                               tol           = 1.d-11, &
                               msg           = "Pressure Residual")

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
      
