!
!////////////////////////////////////////////////////////////////////////
!
!     Regression test of two averagings for the split-form discretization with dissipative
!     Riemann solvers, walls and viscous terms: flow around a cylinder as in the other cylinder
!     tests, 100 time steps. The control files are <averaging>_<Riemann solver>.control:
!
!        Ranocha_MatrixDissipation
!        DeMicheleCoppola_LowDissipationRoe
!
!     The properties of the averagings are checked in Euler/TwoPointFluxes and in the unit
!     test Components/TwoPointFluxes.
!
!     run_all_controls.sh (two directories above) runs all the control files.
!
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine UserDefinedStartup
!
!        Called before any other routines
!        --------------------------------
         implicit none
      end subroutine UserDefinedStartup
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine UserDefinedFinalSetup(mesh, thermodynamics_, dimensionless_, refValues_)
!
!        Called after the mesh is read in to allow mesh related initializations
!        or memory allocations.
!        ----------------------------------------------------------------------
         use HexMeshClass
         use FluidData
         implicit none
         class(HexMesh)                      :: mesh
         type(Thermodynamics_t), intent(in)  :: thermodynamics_
         type(Dimensionless_t),  intent(in)  :: dimensionless_
         type(RefValues_t),      intent(in)  :: refValues_
      end subroutine UserDefinedFinalSetup
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine UserDefinedInitialCondition(mesh, thermodynamics_, dimensionless_, refValues_)
!
!        Called to set the initial condition for the flow: uniform flow
!        ---------------------------------------------------------------
         use SMConstants
         use PhysicsStorage
         use HexMeshClass
         use FluidData
         implicit none
         class(HexMesh)                      :: mesh
         type(Thermodynamics_t), intent(in)  :: thermodynamics_
         type(Dimensionless_t),  intent(in)  :: dimensionless_
         type(RefValues_t),      intent(in)  :: refValues_
!
!        ---------------
!        Local variables
!        ---------------
!
         integer       :: eID, i, j, k
         real(kind=RP) :: theta, phi, v(NDIM), p

         theta = refValues_ % AOAtheta * (PI / 180.0_RP)
         phi   = refValues_ % AOAphi   * (PI / 180.0_RP)
         v     = [cos(theta) * cos(phi), sin(theta) * cos(phi), sin(phi)]
         p     = 1.0_RP / dimensionless_ % gammaM2

         do eID = 1, mesh % no_of_elements
            associate(e => mesh % elements(eID))
            do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
               e % storage % Q(IRHO,i,j,k)        = 1.0_RP
               e % storage % Q(IRHOU:IRHOW,i,j,k) = v
               e % storage % Q(IRHOE,i,j,k)       = p / (thermodynamics_ % gamma - 1.0_RP) + 0.5_RP * sum(v**2)
            end do                ; end do                ; end do
            end associate
         end do

      end subroutine UserDefinedInitialCondition
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine UserDefinedState1(x, t, nHat, Q, thermodynamics_, dimensionless_, refValues_)
!
!        Used to define an user defined boundary condition
!        -------------------------------------------------
         use SMConstants
         use PhysicsStorage
         use FluidData
         implicit none
         real(kind=RP), intent(in)          :: x(NDIM)
         real(kind=RP), intent(in)          :: t
         real(kind=RP), intent(in)          :: nHat(NDIM)
         real(kind=RP), intent(inout)       :: Q(NCONS)
         type(Thermodynamics_t), intent(in) :: thermodynamics_
         type(Dimensionless_t),  intent(in) :: dimensionless_
         type(RefValues_t),      intent(in) :: refValues_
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
      end subroutine UserDefinedGradVars1

      subroutine UserDefinedNeumann1(x, t, nHat, Q, U_x, U_y, U_z, flux, thermodynamics_, dimensionless_, refValues_)
         use SMConstants
         use PhysicsStorage
         use FluidData
         implicit none
         real(kind=RP), intent(in)          :: x(NDIM)
         real(kind=RP), intent(in)          :: t
         real(kind=RP), intent(in)          :: nHat(NDIM)
         real(kind=RP), intent(in)          :: Q(NCONS)
         real(kind=RP), intent(in)          :: U_x(NGRAD)
         real(kind=RP), intent(in)          :: U_y(NGRAD)
         real(kind=RP), intent(in)          :: U_z(NGRAD)
         real(kind=RP), intent(inout)       :: flux(NCONS)
         type(Thermodynamics_t), intent(in) :: thermodynamics_
         type(Dimensionless_t),  intent(in) :: dimensionless_
         type(RefValues_t),      intent(in) :: refValues_
      end subroutine UserDefinedNeumann1
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine UserDefinedPeriodicOperation(mesh, time, dt, monitors)
!
!        Called before every time-step to allow periodic operations to be performed
!        --------------------------------------------------------------------------
         use SMConstants
         use HexMeshClass
         use MonitorsClass
         implicit none
         class(HexMesh)              :: mesh
         real(kind=RP)               :: time
         real(kind=RP)               :: dt
         type(Monitor_t), intent(in) :: monitors
      end subroutine UserDefinedPeriodicOperation
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine UserDefinedSourceTermNS(x, Q, time, S, thermodynamics_, dimensionless_, refValues_)
!
!        Called to apply source terms to the equation
!        --------------------------------------------
         use SMConstants
         use PhysicsStorage
         use FluidData
         implicit none
         real(kind=RP),          intent(in)    :: x(NDIM)
         real(kind=RP),          intent(in)    :: Q(NCONS)
         real(kind=RP),          intent(in)    :: time
         real(kind=RP),          intent(inout) :: S(NCONS)
         type(Thermodynamics_t), intent(in)    :: thermodynamics_
         type(Dimensionless_t),  intent(in)    :: dimensionless_
         type(RefValues_t),      intent(in)    :: refValues_
      end subroutine UserDefinedSourceTermNS
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine UserDefinedFinalize(mesh, time, iter, maxResidual, thermodynamics_, dimensionless_, refValues_, &
                                     monitors, elapsedTime, CPUTime)
!
!        Called after the solution computed to allow, for example error tests to be performed
!        ------------------------------------------------------------------------------------
         use SMConstants
         use FTAssertions
         use HexMeshClass
         use PhysicsStorage
         use FluidData
         use MonitorsClass
         implicit none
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
!        ---------------
!        Local variables
!        ---------------
!
         character(len=LINE_LENGTH)         :: testName, controlFile
         character(len=*), parameter        :: EQUATIONS(5) = ["continuity", "x-momentum", "y-momentum", "z-momentum", "energy    "]
         real(kind=RP)                      :: residuals(NCONS), storedResiduals(NCONS), cd, storedCd, cl, storedCl, wakeU, storedWakeU
         integer                            :: n
         type(FTAssertionsManager), pointer :: sharedManager

         call get_command_argument(1, controlFile)
         testName = "Cylinder, two-point fluxes: " // controlFile(1:index(controlFile, ".control")-1)

         select case ( controlFile )
         case ("Ranocha_MatrixDissipation.control")
            storedResiduals = [9.3337275139892775E+00_RP, 2.4442519705594069E+01_RP, 2.2838616156316863E-01_RP, &
                               2.7491335497925409E+01_RP, 2.5577138446773805E+02_RP]
            storedCd        = 3.5220321007701976E+01_RP
            storedCl        = -2.7238387681460807E-04_RP
            storedWakeU     = 2.7988391375878200E-14_RP
         case ("DeMicheleCoppola_LowDissipationRoe.control")
            storedResiduals = [1.3842486642330634E+01_RP, 2.7099978790139264E+01_RP, 4.5138236979192115E-01_RP, &
                               3.2461977757096200E+01_RP, 4.1346163895373434E+02_RP]
            storedCd        = 3.1876166461130602E+01_RP
            storedCl        = -6.7162778179863381E-04_RP
            storedWakeU     = -7.0096342752471069E-14_RP
         case default
            storedResiduals = 0.0_RP ; storedCd = 0.0_RP ; storedCl = 0.0_RP ; storedWakeU = 0.0_RP
         end select

         residuals = monitors % residuals % values(1:NCONS,1)
         cd        = monitors % surfaceMonitors(1) % values(1)
         cl        = monitors % surfaceMonitors(2) % values(1)
         wakeU     = monitors % probes(1) % values(1,1)

         write(6,'(1X,A)')          trim(testName)
         write(6,'(3X,A,5ES24.16)') "Residuals:", residuals
         write(6,'(3X,A,3ES24.16)') "Drag, lift and velocity in the wake:", cd, cl, wakeU

         call initializeSharedAssertionsManager
         sharedManager => sharedAssertionsManager()

         do n = 1, NCONS
            call FTAssertEqual(storedResiduals(n), residuals(n), tol = 1.0e-7_RP, msg = "Residual of " // EQUATIONS(n))
         end do
         call FTAssertEqual(storedCd, cd, tol = 1.0e-11_RP, msg = "Drag coefficient")
         call FTAssertEqual(0.0_RP, cl - storedCl, tol = 1.0e-11_RP, msg = "Lift coefficient minus stored value")
         call FTAssertEqual(0.0_RP, wakeU - storedWakeU, tol = 1.0e-11_RP, msg = "Velocity in the wake minus stored value")

         call sharedManager % summarizeAssertions(title = testName, iUnit = 6)

         if ( sharedManager % numberOfAssertionFailures() .eq. 0 ) then
            write(6,*) trim(testName), " ... Passed"
         else
            write(6,*) trim(testName), " ... Failed"
            write(6,*) "NOTE: Failure is expected when the averagings or the Riemann solvers are changed."
            write(6,*) "      If that is done, re-compute the stored values and modify this procedure"
            error stop 99
         end if
         write(6,*)

         call finalizeSharedAssertionsManager
         call detachSharedAssertionsManager

      end subroutine UserDefinedFinalize
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine UserDefinedTermination
!
!        Called at the end of the main driver after everything else is done
!        ------------------------------------------------------------------
         implicit none
      end subroutine UserDefinedTermination
