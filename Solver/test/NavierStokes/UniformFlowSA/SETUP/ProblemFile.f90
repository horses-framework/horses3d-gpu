!
!////////////////////////////////////////////////////////////////////////
!
!      Uniform flow with the Spalart-Allmaras equations (only for horses3d.nssa)
!      -------------------------------------------------------------------------
!      A uniform flow in a periodic box without walls is an exact solution for
!      the six variables: all the gradients are zero and, since the distance to
!      the wall is infinite, so is the destruction of the turbulence variable.
!      The test checks that the solution stays uniform to rounding level.
!
!      There is one control file for each tested combination of Riemann solver
!      and averaging. They are time-accurate because a steady-state run would
!      stop at once: the residual is already zero.
!
!////////////////////////////////////////////////////////////////////////
!
         SUBROUTINE UserDefinedStartup
            IMPLICIT NONE
         END SUBROUTINE UserDefinedStartup
!
!////////////////////////////////////////////////////////////////////////
!
         SUBROUTINE UserDefinedFinalSetup(mesh, thermodynamics_, dimensionless_, refValues_)
            use HexMeshClass
            use FluidData
            IMPLICIT NONE
            class(HexMesh)                      :: mesh
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
         END SUBROUTINE UserDefinedFinalSetup
!
!////////////////////////////////////////////////////////////////////////
!
         SUBROUTINE UniformFlowState(Q, thermodynamics_, dimensionless_, refValues_)
!
!           ---------------------------------------------
!           Exact solution, used as initial condition and
!           to check the final solution
!           ---------------------------------------------
!
            use SMConstants
            use PhysicsStorage
            use FluidData
            IMPLICIT NONE
            real(kind=RP),          intent(out) :: Q(NCONS)
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
!
!           ---------------
!           Local variables
!           ---------------
!
            real(kind=RP) :: theta, phi, u, v, w, p

            theta = refValues_ % AOAtheta*(PI/180.0_RP)
            phi   = refValues_ % AOAphi*(PI/180.0_RP)
            u     = cos(theta)*cos(phi)
            v     = sin(theta)*cos(phi)
            w     = sin(phi)
            p     = 1.0_RP/dimensionless_ % gammaM2

            Q(1) = 1.0_RP
            Q(2) = Q(1)*u
            Q(3) = Q(1)*v
            Q(4) = Q(1)*w
            Q(5) = p/(thermodynamics_ % gamma - 1.0_RP) + 0.5_RP*Q(1)*(u**2 + v**2 + w**2)
            Q(6) = Q(1)*3.0_RP

         END SUBROUTINE UniformFlowState
!
!////////////////////////////////////////////////////////////////////////
!
         SUBROUTINE UserDefinedInitialCondition(mesh, thermodynamics_, dimensionless_, refValues_)
            use SMConstants
            use PhysicsStorage
            use HexMeshClass
            use FluidData
            IMPLICIT NONE
            class(HexMesh)                      :: mesh
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
!
!           ---------------
!           Local variables
!           ---------------
!
            integer       :: eID, eq
            real(kind=RP) :: Q(NCONS)

            call UniformFlowState(Q, thermodynamics_, dimensionless_, refValues_)

            do eID = 1, mesh % no_of_elements
               do eq = 1, NCONS
                  mesh % elements(eID) % storage % Q(eq,:,:,:) = Q(eq)
               end do
            end do

         END SUBROUTINE UserDefinedInitialCondition
!
!////////////////////////////////////////////////////////////////////////
!
         SUBROUTINE UserDefinedState1(x, t, nHat, Q, thermodynamics_, dimensionless_, refValues_)
            use SMConstants
            use PhysicsStorage
            use FluidData
            IMPLICIT NONE
            real(kind=RP), intent(in)           :: x(NDIM)
            real(kind=RP), intent(in)           :: t
            real(kind=RP), intent(in)           :: nHat(NDIM)
            real(kind=RP), intent(inout)        :: Q(NCONS)
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
         END SUBROUTINE UserDefinedState1
!
!////////////////////////////////////////////////////////////////////////
!
         SUBROUTINE UserDefinedGradVars1(x, t, nHat, Q, U, GetGradients, thermodynamics_, dimensionless_, refValues_)
            use SMConstants
            use PhysicsStorage
            use FluidData
            use VariableConversion, only: GetGradientValues_f
            IMPLICIT NONE
            real(kind=RP), intent(in)           :: x(NDIM)
            real(kind=RP), intent(in)           :: t
            real(kind=RP), intent(in)           :: nHat(NDIM)
            real(kind=RP), intent(in)           :: Q(NCONS)
            real(kind=RP), intent(inout)        :: U(NGRAD)
            procedure(GetGradientValues_f)      :: GetGradients
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
         END SUBROUTINE UserDefinedGradVars1
!
!////////////////////////////////////////////////////////////////////////
!
         SUBROUTINE UserDefinedNeumann1(x, t, nHat, Q, U_x, U_y, U_z, flux, thermodynamics_, dimensionless_, refValues_)
            use SMConstants
            use PhysicsStorage
            use FluidData
            IMPLICIT NONE
            real(kind=RP), intent(in)           :: x(NDIM)
            real(kind=RP), intent(in)           :: t
            real(kind=RP), intent(in)           :: nHat(NDIM)
            real(kind=RP), intent(in)           :: Q(NCONS)
            real(kind=RP), intent(in)           :: U_x(NGRAD)
            real(kind=RP), intent(in)           :: U_y(NGRAD)
            real(kind=RP), intent(in)           :: U_z(NGRAD)
            real(kind=RP), intent(inout)        :: flux(NCONS)
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
         END SUBROUTINE UserDefinedNeumann1
!
!////////////////////////////////////////////////////////////////////////
!
         SUBROUTINE UserDefinedPeriodicOperation(mesh, time, dt, monitors, thermodynamics_, dimensionless_, refValues_)
            use SMConstants
            use HexMeshClass
            use MonitorsClass
            use FluidData
            IMPLICIT NONE
            class(HexMesh)                      :: mesh
            real(kind=RP)                       :: time
            real(kind=RP)                       :: dt
            type(Monitor_t),        intent(in)  :: monitors
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
         END SUBROUTINE UserDefinedPeriodicOperation
!
!////////////////////////////////////////////////////////////////////////
!
         SUBROUTINE UserDefinedSourceTermNS(x, Q, time, S, thermodynamics_, dimensionless_, refValues_)
            use SMConstants
            use PhysicsStorage
            use FluidData
            IMPLICIT NONE
            real(kind=RP), intent(in)           :: x(NDIM)
            real(kind=RP), intent(in)           :: Q(NCONS)
            real(kind=RP), intent(in)           :: time
            real(kind=RP), intent(inout)        :: S(NCONS)
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
         END SUBROUTINE UserDefinedSourceTermNS
!
!////////////////////////////////////////////////////////////////////////
!
         SUBROUTINE UserDefinedFinalize(mesh, time, iter, maxResidual, thermodynamics_, dimensionless_, &
                                        refValues_, monitors, elapsedTime, CPUTime)
!
!           ---------------------------------------------------------
!           Check that the solution is still the initial uniform flow
!           ---------------------------------------------------------
!
            use SMConstants
            use FTAssertions
            use HexMeshClass
            use PhysicsStorage
            use FluidData
            use MonitorsClass
            IMPLICIT NONE
            class(HexMesh)                      :: mesh
            real(kind=RP)                       :: time
            integer                             :: iter
            real(kind=RP)                       :: maxResidual
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
            type(Monitor_t),        intent(in)  :: monitors
            real(kind=RP),          intent(in)  :: elapsedTime
            real(kind=RP),          intent(in)  :: CPUTime
!
!           ---------------
!           Local variables
!           ---------------
!
            character(len=*),  parameter       :: testName = "Uniform flow with Spalart-Allmaras"
            character(len=10), parameter       :: varName(NCONS) = ["rho       ", "rho*u     ", "rho*v     ", &
                                                                    "rho*w     ", "rho*e     ", "turbulence"]
            integer                            :: eID, eq
            real(kind=RP)                      :: Q(NCONS), maxError(NCONS)
            type(FTAssertionsManager), pointer :: sharedManager
!
!           Maximum error of each variable (every process checks its own elements)
!           The rounding errors of a correct run are below 1.d-13
!           ----------------------------------------------------------------------
            call UniformFlowState(Q, thermodynamics_, dimensionless_, refValues_)

            maxError = 0.0_RP
            do eID = 1, mesh % no_of_elements
               do eq = 1, NCONS
                  maxError(eq) = max(maxError(eq), maxval(abs(mesh % elements(eID) % storage % Q(eq,:,:,:) - Q(eq))))
               end do
            end do

            CALL initializeSharedAssertionsManager
            sharedManager => sharedAssertionsManager()

            CALL FTAssertEqual(expectedValue = 10, &
                               actualValue   = iter, &
                               msg           = "Number of time steps")

            do eq = 1, NCONS
               CALL FTAssertEqual(expectedValue = 0.0_RP, &
                                  actualValue   = maxError(eq), &
                                  tol           = 1.d-11, &
                                  msg           = "Maximum error of " // trim(varName(eq)))
            end do

            CALL sharedManager % summarizeAssertions(title = testName, iUnit = STD_OUT)

            if ( sharedManager % numberOfAssertionFailures() == 0 ) then
               write(STD_OUT,*) testName, " ... Passed"
            else
               write(STD_OUT,*) testName, " ... Failed"
               error stop 99
            end if

            CALL finalizeSharedAssertionsManager
            CALL detachSharedAssertionsManager

         END SUBROUTINE UserDefinedFinalize
!
!////////////////////////////////////////////////////////////////////////
!
         SUBROUTINE UserDefinedTermination
            IMPLICIT NONE
         END SUBROUTINE UserDefinedTermination
