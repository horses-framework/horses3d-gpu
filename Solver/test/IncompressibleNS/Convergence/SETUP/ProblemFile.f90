#include "Includes.h"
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
            integer,       parameter  :: no_of_iters = 331
            real(kind=RP), parameter  :: saved_errors(5) = [ 1.123289361943051E-005_RP, &
                                                             1.400770155204512E-003_RP, &
                                                             1.979726335452486E-003_RP, &
                                                             1.400770155204491E-003_RP, &
                                                             4.479970674933102E-003_RP]
            real(kind=RP), parameter  :: saved_residuals(5) = [1.107385575522812E-003_RP, &
                                                               6.29101636426761_RP, &
                                                               12.5774994950143_RP, &
                                                               6.29101636426761_RP, &
                                                               12.6895468014350_RP]
            CHARACTER(LEN=29)                  :: testName = "Incompressible convergence"
            real(kind=RP)                      :: error(5)
            TYPE(FTAssertionsManager), POINTER :: sharedManager
            LOGICAL                            :: success
            integer                            :: eID, i, j, k, eq, fid,N
            real(kind=RP)                      :: locErr(NCONS), L2Err(NCONS), Q(NCONS), x(NDIM), rho
            real(kind=RP)                      :: wi, wj, wk, Jijk
            real(kind=RP)                      :: cos_, sin_
            real(kind=RP), parameter           :: w_LGL(0:5) = [0.066666666666667_RP, &
                                                      0.378474956297847_RP, &
                                                      0.554858377035486_RP, &
                                                      0.554858377035486_RP, &
                                                      0.378474956297847_RP, &
                                                      0.066666666666667_RP ]
#ifdef INCNS
!
!           *********************************
!           Check the L-inf norm of the error
!           *********************************
!
            L2Err = 0.0_RP

            do eID = 1, mesh % no_of_elements
               associate( Nx => mesh % elements(eID) % Nxyz(1), &
                          ny => mesh % elemeNts(eID) % nxyz(2), &
                          Nz => mesh % elements(eID) % Nxyz(3) )
               do k = 0, Nz;  do j = 0, Ny;  do i = 0, Nx
                  x = mesh % elements(eID) % geom % X(:,i,j,k)

                  cos_ = cos(PI*(sum(x)-2.0_RP*time))
                  sin_ = sin(PI*(sum(x)-2.0_RP*time))
                  Q = mesh % elements(eID) % storage % q(:,i,j,k)
                  locErr = (Q-[1.0_RP,cos_,-2.0_RP*cos_,cos_,2.0_RP*cos_-3.0_RP*dimensionless_ % mu(1)*PI*sin_])**2

                  wi = w_LGL(i)
                  wj = w_LGL(j)
                  wk = w_LGL(k)
                  Jijk = mesh % elements(eID) % geom % jacobian(i,j,k)

                  L2Err = L2Err + wi*wj*wk*Jijk*locErr

               end do;        end do;        end do
               N = Nz
               end associate
            end do

            L2Err = sqrt(L2Err)

            print*, "ERROR = ", L2Err

            CALL initializeSharedAssertionsManager
            sharedManager => sharedAssertionsManager()

            CALL FTAssertEqual(expectedValue =  no_of_iters, &
                               actualValue   =  iter, &
                               msg           = "Number of time steps")

            CALL FTAssertEqual(expectedValue = saved_errors(1)+1.0_RP, &
                               actualValue   = L2Err(1)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Density error")

            CALL FTAssertEqual(expectedValue = saved_errors(2)+1.0_RP, &
                               actualValue   = L2Err(2)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "X-Momentum error")

            CALL FTAssertEqual(expectedValue = saved_errors(3)+1.0_RP, &
                               actualValue   = L2Err(3)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Y-Momentum error")

            CALL FTAssertEqual(expectedValue = saved_errors(4)+1.0_RP, &
                               actualValue   = L2Err(4)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Z-Momentum error")

            CALL FTAssertEqual(expectedValue = saved_errors(5)+1.0_RP, &
                               actualValue   = L2Err(5)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Pressure error")

            CALL FTAssertEqual(expectedValue = saved_residuals(1)+1.0_RP, &
                               actualValue   = monitors % residuals % values(1,1)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Density residual")

            CALL FTAssertEqual(expectedValue = saved_residuals(2)+1.0_RP, &
                               actualValue   = monitors % residuals % values(2,1)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "X-Momentum residual")

            CALL FTAssertEqual(expectedValue = saved_residuals(3)+1.0_RP, &
                               actualValue   = monitors % residuals % values(3,1)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Y-Momentum residual")

            CALL FTAssertEqual(expectedValue = saved_residuals(4)+1.0_RP, &
                               actualValue   = monitors % residuals % values(4,1)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Z-Momentum residual")

            CALL FTAssertEqual(expectedValue = saved_residuals(5)+1.0_RP, &
                               actualValue   = monitors % residuals % values(5,1)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Pressure residual")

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
      
