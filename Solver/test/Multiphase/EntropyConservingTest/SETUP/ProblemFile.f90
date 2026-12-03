#include "Includes.h"
#define USER_DEFINED_INITIAL_CONDITION
#define USER_DEFINED_STATE1
#define USER_DEFINED_GRADVARS1
#define USER_DEFINED_NEUMANN1
#define USER_DEFINED_PERIODIC_OPERATION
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

            real(kind=RP), parameter :: x0 = -0.262053844469162_RP 
            real(kind=RP), parameter :: Vmax1 = 11.0561751684845_RP
            real(kind=RP), parameter :: Vmax2 = 1.05617516848446_RP
            real(kind=RP), parameter :: interface_width = 0.0424_RP

            integer :: i, j, k, eID
            real(kind=RP) :: x(NDIM), c, u, v, w, p, rho, sqrtRho

#ifdef MULTIPHASE

!           ---------------------------------------
!           Navier-Stokes default initial condition
!           ---------------------------------------
!
            do eID = 1, mesh % no_of_elements
               associate( Nx => mesh % elements(eID) % Nxyz(1), &
                          ny => mesh % elemeNts(eID) % nxyz(2), &
                          Nz => mesh % elements(eID) % Nxyz(3) )
               do k = 0, Nz;  do j = 0, Ny;  do i = 0, Nx 
                  
                  x =  mesh%elements(eID)%geom%x(:,i,j,k)
                  c = 0.5_RP + 0.5_RP * tanh( ( x(1) - x0 + &
                           (interface_width/10 * sin ( 10 * x(3) ) + &
                           interface_width/10 * sin ( 20 * x(2) ) ) ) / interface_width )

                  rho = dimensionless_ % rho(1) * c + dimensionless_ % rho(2) * (1.0_RP-c)
                  sqrtRho = sqrt(rho)
                  
                  u = 0._RP
                  v = 0._RP
           
                  w = Vmax1 * c + Vmax2 * ( 1.0_RP - c )
                  w = w * ( 1._RP - 4.0_RP*( x(1)*x(1) + x(2)*x(2) ))  

                  p = 0.0_RP
                  
                  mesh % elements(eID) % storage % q(:,i,j,k) = [c,sqrtRho*u,sqrtRho*v,sqrtRho*w, p]

               end do;        end do;        end do
               end associate
            end do

#endif

         end subroutine UserDefinedInitialCondition
#ifdef FLOW
         subroutine UserDefinedState1(x, t, nHat, Q, thermodynamics_, dimensionless_, refValues_)
            use SMConstants
            use PhysicsStorage
            use FluidData
            implicit none
            real(kind=RP), intent(in)     :: x(NDIM)
            real(kind=RP), intent(in)     :: t
            real(kind=RP), intent(in)     :: nHat(NDIM)
            real(kind=RP), intent(inout)  :: Q(NCONS)
            type(Thermodynamics_t),    intent(in)  :: thermodynamics_
            type(Dimensionless_t),     intent(in)  :: dimensionless_
            type(RefValues_t),         intent(in)  :: refValues_
!
!           ---------------
!           Local variables         
!           ---------------
!
            real(kind=RP), parameter :: x0 = -0.262053844469162_RP 
            real(kind=RP), parameter :: Vmax1 = 11.0561751684845_RP
            real(kind=RP), parameter :: Vmax2 = 1.05617516848446_RP

            real(kind=RP)  :: c, u, v, w, p, rho, sqrtRho

#ifdef MULTIPHASE

            c = 0.5_RP * (1.0_RP + tanh((x(IX)-x0)/0.0424_RP))

            rho = dimensionless_ % rho(1)*c + dimensionless_ % rho(2)*(1.0_RP - c)

            sqrtRho = sqrt(rho)

            u = 0.0_RP
            v = 0.0_RP

            w = Vmax1 * c + Vmax2 * (1.0_RP - c)
            w = w*(1.0_RP - 4.0_RP * (x(IX)*x(IX)+x(IY)*x(IY)))

            p = Q(IMP)

            Q = [c,sqrtRho*u, sqrtRho*v, sqrtRho*w, p]

#endif

         end subroutine UserDefinedState1

         subroutine UserDefinedGradVars1(x, t, nHat, Q, U, GetGradients, thermodynamics_, dimensionless_, refValues_)
            use SMConstants
            use PhysicsStorage
            use FluidData
            use VariableConversion, only: GetGradientValues_f
            implicit none
            real(kind=RP), intent(in)          :: x(NDIM)
            real(kind=RP), intent(in)          :: t
            real(kind=RP), intent(in)          :: nHat(NDIM)
            real(kind=RP), intent(in)          :: Q(NCONS)
            real(kind=RP), intent(inout)       :: U(NGRAD)
            procedure(GetGradientValues_f)     :: GetGradients
            type(Thermodynamics_t), intent(in) :: thermodynamics_
            type(Dimensionless_t),  intent(in) :: dimensionless_
            type(RefValues_t),      intent(in) :: refValues_
!
!           ---------------
!           Local variables
!           ---------------
!
            real(kind=RP)  :: Q_aux(NCONS), rho, U_aux(NCONS)

#ifdef MULTIPHASE
         
            Q_aux = Q
!
!           Compute the state
!           -----------------
            call UserDefinedState1(x, t, nHat, Q_aux, thermodynamics_, dimensionless_, refValues_)

!
!           Get the entropy variables
!           -------------------------
            rho = dimensionless_ % rho(1)*Q(IMC) + dimensionless_ % rho(2)*(1.0_RP - Q(IMC))
            rho = max(min(rho,dimensionless_ % rho_max), dimensionless_ % rho_min)

            U_aux(IGMU)     = U(IGMU)
            U_aux(IMSQRHOU) = Q_aux(IMSQRHOU) / sqrt(rho)             
            U_aux(IMSQRHOV) = Q_aux(IMSQRHOV) / sqrt(rho)             
            U_aux(IMSQRHOW) = Q_aux(IMSQRHOW) / sqrt(rho)             
            U_aux(IMP)      = Q_aux(IMP)

            U = 0.5_RP * (U_aux + U)

#endif
         end subroutine UserDefinedGradVars1

         subroutine UserDefinedNeumann1(x, t, nHat, Q, U_x, U_y, U_z, flux, thermodynamics_, dimensionless_, refValues_)
            use SMConstants
            use PhysicsStorage
            use FluidData
            implicit none
            real(kind=RP), intent(in)    :: x(NDIM)
            real(kind=RP), intent(in)    :: t
            real(kind=RP), intent(in)    :: nHat(NDIM)
            real(kind=RP), intent(in)    :: Q(NCONS)
            real(kind=RP), intent(in)    :: U_x(NGRAD)
            real(kind=RP), intent(in)    :: U_y(NGRAD)
            real(kind=RP), intent(in)    :: U_z(NGRAD)
            real(kind=RP), intent(inout) :: flux(NCONS)
            type(Thermodynamics_t), intent(in) :: thermodynamics_
            type(Dimensionless_t),  intent(in) :: dimensionless_
            type(RefValues_t),      intent(in) :: refValues_

#ifdef MULTIPHASE
            flux(IGMU) = 0.0_RP
#endif
         end subroutine UserDefinedNeumann1
#endif
!
         SUBROUTINE UserDefinedPeriodicOperation(mesh, time, dt, Monitors)
!
!           ----------------------------------------------------------
!           Called before every time-step to allow periodic operations
!           to be performed
!           ----------------------------------------------------------
!
            use SMConstants
            USE HexMeshClass
            use MonitorsClass
            IMPLICIT NONE
            CLASS(HexMesh)               :: mesh
            REAL(KIND=RP)                :: time
            REAL(KIND=RP)                :: dt
            type(Monitor_t), intent(in) :: monitors
            
         END SUBROUTINE UserDefinedPeriodicOperation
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
            CHARACTER(LEN=29)                  :: testName           = "Multiphase:: Pipe"
            TYPE(FTAssertionsManager), POINTER :: sharedManager
            LOGICAL                            :: success
            real(kind=RP), parameter :: residuals_saved(5) = [  7.1078517814708857E+02_RP, &
                                                                4.6255275185794417E+03_RP, &
                                                                2.9389166901520975E+03_RP, &
                                                                2.3915958051890513E+04_RP, &
                                                                3.3733487700380390E+06_RP]
            real(kind=RP), parameter              :: entropyRate_saved =-7.8535366149447299E+01_RP
            real(kind=RP), parameter              :: entropyBal_saved = 1.8474111129762605E-13_RP
            integer :: i

            CALL initializeSharedAssertionsManager
            sharedManager => sharedAssertionsManager()
            

            CALL FTAssertEqual(expectedValue = residuals_saved(1)+100.0_RP, &
                               actualValue   = monitors % residuals % values(1,1)+100.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Continuity Residual")

            CALL FTAssertEqual(expectedValue = residuals_saved(2)+100.0_RP, &
                               actualValue   = monitors % residuals % values(2,1)+100.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "X-Momentum Residual")

            CALL FTAssertEqual(expectedValue = residuals_saved(3)+100.0_RP, &
                               actualValue   = monitors % residuals % values(3,1)+100.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Y-Momentum Residual")

            CALL FTAssertEqual(expectedValue = residuals_saved(4)+100.0_RP, &
                               actualValue   = monitors % residuals % values(4,1)+100.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Z-Momentum Residual")

            CALL FTAssertEqual(expectedValue = residuals_saved(5)+100.0_RP, &
                               actualValue   = monitors % residuals % values(5,1)+100.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Energy Residual")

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
      
