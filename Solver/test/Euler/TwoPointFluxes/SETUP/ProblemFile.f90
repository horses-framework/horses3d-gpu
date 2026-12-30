!
!////////////////////////////////////////////////////////////////////////
!
!     Properties of the two-point fluxes (keyword averaging) in the solver: split-form
!     discretization with central faces, periodic box with 64 distorted elements, P4,
!     and Re = 1e15, so that the viscous terms are negligible.
!
!     The control files are <initial condition>_<averaging>.control. The initial
!     conditions take random values at every node:
!
!        PEP_*: density. The velocity and the pressure are constant, and must stay
!               constant (pressure equilibrium preserving).
!
!        KEP_*: density, velocity and pressure. Only the work of the pressure can change
!               the kinetic energy (kinetic energy preserving), so the monitor "kinetic
!               energy balance" must be zero. It needs the energy gradient variables.
!
!     In both, the total entropy must stay constant with the entropy conserving averagings,
!     and the final residuals and the change of entropy must be equal to the stored values.
!
!     Negative controls: PEP_Pirozzoli and KEP_Chandrasekar must fail the check of the
!     property that these averagings do not have.
!
!     run_all_controls.sh (two directories above) runs all the control files.
!
!////////////////////////////////////////////////////////////////////////
!
module TwoPointFluxesTest
   use SMConstants
   use PhysicsStorage, only: NCONS, IRHO, IRHOU, IRHOV, IRHOW, IRHOE
   use HexMeshClass,   only: HexMesh
#ifdef _HAS_MPI_
   use mpi
#endif
   implicit none

   private
   public GetCase, SetInitialCondition, GetMeanEntropy, GetDeviation, GetStoredValues, initialEntropy

   real(kind=RP), parameter :: V0(NDIM)  = [0.5_RP, 0.3_RP, 0.2_RP]
   real(kind=RP), parameter :: P0        = 1.0_RP
   real(kind=RP), parameter :: AMPLITUDE = 0.3_RP
!
!  Gauss-Lobatto weights for P4. The nodal storage of the solver is not available here: the
!  problem file is a shared library, and cannot pull in objects of the solver with variables.
   real(kind=RP), parameter :: w(0:4) = [9.0_RP, 49.0_RP, 64.0_RP, 49.0_RP, 9.0_RP] / 90.0_RP

   real(kind=RP) :: initialEntropy = 0.0_RP

   contains
!
!     Initial condition and averaging, from the name of the control file (first argument)
!     -----------------------------------------------------------------------------------
      subroutine GetCase(initialCondition, averaging)
         character(len=*), intent(out) :: initialCondition, averaging
         character(len=LINE_LENGTH)    :: controlFile
         integer                       :: first, last

         call get_command_argument(1, controlFile)
         first = index(controlFile, "_")
         last  = index(controlFile, ".control")
         initialCondition = controlFile(1:first-1)
         averaging        = controlFile(first+1:last-1)

      end subroutine GetCase
!
!     Random number in [-1,1). Integer arithmetic (Lehmer generator, with the node as seed), so
!     that it does not depend on the compiler, on the machine or on the partition of the mesh
!     -----------------------------------------------------------------------------------------
      pure function RandomNumber(n, i, j, k, globID) result(x)
         integer, intent(in) :: n, i, j, k, globID
         real(kind=RP)       :: x
         integer, parameter  :: LONG = selected_int_kind(18)
         integer(kind=LONG), parameter :: A = 16807_LONG, M = 2147483647_LONG
         integer(kind=LONG)  :: s

         s = n + 7*i + 77*j + 777*k + 7919*int(globID, LONG)
         s = modulo(A * modulo(A * s, M), M)
         x = 2.0_RP * (real(s, RP) / real(M, RP)) - 1.0_RP

      end function RandomNumber

      subroutine SetInitialCondition(mesh, gamma, initialCondition)
         class(HexMesh)               :: mesh
         real(kind=RP),    intent(in) :: gamma
         character(len=*), intent(in) :: initialCondition
         integer       :: eID, i, j, k, n
         real(kind=RP) :: r(5), rho, v(NDIM), p

         do eID = 1, mesh % no_of_elements
            associate(e => mesh % elements(eID))
            do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
               do n = 1, 5
                  r(n) = AMPLITUDE * RandomNumber(n, i, j, k, e % globID)
               end do
               if ( initialCondition .eq. "PEP" ) r(2:5) = 0.0_RP

               rho = exp(r(1))
               v   = V0 + r(2:4)
               p   = P0 * exp(r(5))

               e % storage % Q(IRHO,i,j,k)        = rho
               e % storage % Q(IRHOU:IRHOW,i,j,k) = rho * v
               e % storage % Q(IRHOE,i,j,k)       = p / (gamma - 1.0_RP) + 0.5_RP * rho * sum(v**2)
            end do                ; end do                ; end do
            end associate
         end do

      end subroutine SetInitialCondition
!
!     Mean value of the mathematical entropy, -rho log(p rho^-gamma) / (gamma-1)
!     --------------------------------------------------------------------------
      function GetMeanEntropy(mesh, gamma) result(entropy)
         class(HexMesh)            :: mesh
         real(kind=RP), intent(in) :: gamma
         real(kind=RP)             :: entropy
         integer                   :: eID, i, j, k, ierr
         real(kind=RP)             :: p, dV, localSum(2), globalSum(2)

         localSum = 0.0_RP
         do eID = 1, mesh % no_of_elements
            associate(e => mesh % elements(eID))
            do k = 0, 4 ; do j = 0, 4 ; do i = 0, 4
               associate(Q => e % storage % Q(:,i,j,k))
               p  = (gamma - 1.0_RP) * (Q(IRHOE) - 0.5_RP * sum(Q(IRHOU:IRHOW)**2) / Q(IRHO))
               dV = w(i) * w(j) * w(k) * e % geom % jacobian(i,j,k)
               localSum(1) = localSum(1) + dV
               localSum(2) = localSum(2) - dV * Q(IRHO) * (log(p) - gamma * log(Q(IRHO))) / (gamma - 1.0_RP)
               end associate
            end do      ; end do      ; end do
            end associate
         end do

         globalSum = localSum
#ifdef _HAS_MPI_
         call MPI_Allreduce(localSum, globalSum, 2, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
         entropy = globalSum(2) / globalSum(1)

      end function GetMeanEntropy
!
!     Largest differences with the constant pressure (1), the constant velocity (2) and the
!     initial density (3)
!     -------------------------------------------------------------------------------------
      function GetDeviation(mesh, gamma) result(deviation)
         class(HexMesh)            :: mesh
         real(kind=RP), intent(in) :: gamma
         real(kind=RP)             :: deviation(3)
         integer                   :: eID, i, j, k, ierr
         real(kind=RP)             :: p, v(NDIM), rho0, localMax(3)

         localMax = 0.0_RP
         do eID = 1, mesh % no_of_elements
            associate(e => mesh % elements(eID))
            do k = 0, 4 ; do j = 0, 4 ; do i = 0, 4
               associate(Q => e % storage % Q(:,i,j,k))
               v = Q(IRHOU:IRHOW) / Q(IRHO)
               p = (gamma - 1.0_RP) * (Q(IRHOE) - 0.5_RP * Q(IRHO) * sum(v**2))
               rho0 = exp(AMPLITUDE * RandomNumber(1, i, j, k, e % globID))
               localMax = max(localMax, [abs(p - P0), maxval(abs(v - V0)), abs(Q(IRHO) - rho0)])
               end associate
            end do      ; end do      ; end do
            end associate
         end do

         deviation = localMax
#ifdef _HAS_MPI_
         call MPI_Allreduce(localMax, deviation, 3, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
#endif

      end function GetDeviation
!
!     Stored values: final residuals and change of the mean entropy (ranocha: no change). If the
!     velocity and the pressure are constant, the residual of continuity gives the other ones
!     ------------------------------------------------------------------------------------------
      subroutine GetStoredValues(initialCondition, averaging, residuals, entropyChange)
         character(len=*), intent(in)  :: initialCondition, averaging
         real(kind=RP),    intent(out) :: residuals(NCONS), entropyChange

         residuals = 0.0_RP ; entropyChange = 0.0_RP

         select case ( trim(initialCondition) // "_" // trim(averaging) )
         case ("KEP_Ranocha")
            residuals     = [3.6684748367207590E+01_RP, 2.6764161312291414E+01_RP, 2.1577808387773281E+01_RP, &
                             2.1061253778617758E+01_RP, 9.5776605095505786E+01_RP]
         case ("PEP_Ranocha")
            residuals     = 1.1696784458359183E+01_RP * [1.0_RP, V0, 0.5_RP * sum(V0**2)]
         case ("KEP_Shima")
            residuals     = [3.6513828563713730E+01_RP, 2.6766575777322494E+01_RP, 2.1608517651758227E+01_RP, &
                             2.1053823597491629E+01_RP, 9.6753181306410227E+01_RP]
            entropyChange = -9.6548176250432771E-05_RP
         case ("PEP_Shima")
            residuals     = 1.1545137096772400E+01_RP * [1.0_RP, V0, 0.5_RP * sum(V0**2)]
            entropyChange = -3.9200280160162082E-05_RP
         case ("KEP_DeMicheleCoppola")
            residuals     = [3.6684045492601172E+01_RP, 2.6764168418434721E+01_RP, 2.1577735118980712E+01_RP, &
                             2.1061250209943353E+01_RP, 9.5770837596375159E+01_RP]
            entropyChange = 1.0140982731332571E-07_RP
         case ("PEP_DeMicheleCoppola")
            residuals     = 1.1696380513869205E+01_RP * [1.0_RP, V0, 0.5_RP * sum(V0**2)]
            entropyChange = -7.0033977186967356E-08_RP
         case ("KEP_DeMicheleCoppolaHarmonic")
            residuals     = [3.6688789920491601E+01_RP, 2.6764119984912693E+01_RP, 2.1578227553269336E+01_RP, &
                             2.1061274217908711E+01_RP, 9.5809628894924913E+01_RP]
            entropyChange = -5.8096388133588306E-07_RP
         case ("PEP_DeMicheleCoppolaHarmonic")
            residuals     = 1.1699153399502306E+01_RP * [1.0_RP, V0, 0.5_RP * sum(V0**2)]
            entropyChange = 4.0640469846364713E-07_RP
         case ("KEP_DeMicheleCoppolaGeometric")
            residuals     = [3.6769924516371276E+01_RP, 2.6761594881992529E+01_RP, 2.1596065325139257E+01_RP, &
                             2.1061870735813237E+01_RP, 9.6331434062547331E+01_RP]
            entropyChange = -1.6194602936225877E-05_RP
         case ("PEP_DeMicheleCoppolaGeometric")
            residuals     = 1.1950297145300087E+01_RP * [1.0_RP, V0, 0.5_RP * sum(V0**2)]
            entropyChange = 1.9580141390904138E-05_RP
         case ("KEP_PirozzoliHarmonic")
            residuals     = [3.7009939127259983E+01_RP, 2.6746651153039227E+01_RP, 2.1632926465659530E+01_RP, &
                             2.1064839198253022E+01_RP, 9.9836585320858276E+01_RP]
            entropyChange = -5.9906805273707286E-05_RP
         case ("PEP_PirozzoliHarmonic")
            residuals     = 1.2689799319010463E+01_RP * [1.0_RP, V0, 0.5_RP * sum(V0**2)]
            entropyChange = 7.6658106922186664E-05_RP
         end select

      end subroutine GetStoredValues

end module TwoPointFluxesTest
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
!        Called to set the initial condition for the flow
!        ------------------------------------------------
         use SMConstants
         use HexMeshClass
         use FluidData
         use TwoPointFluxesTest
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
         character(len=LINE_LENGTH) :: initialCondition, averaging

         call GetCase(initialCondition, averaging)
         call SetInitialCondition(mesh, thermodynamics_ % gamma, initialCondition)
         initialEntropy = GetMeanEntropy(mesh, thermodynamics_ % gamma)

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
         use TwoPointFluxesTest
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
         character(len=LINE_LENGTH)         :: testName, initialCondition, averaging
         character(len=*), parameter        :: EQUATIONS(5) = ["continuity", "x-momentum", "y-momentum", "z-momentum", "energy    "]
         real(kind=RP)                      :: residuals(NCONS), storedResiduals(NCONS)
         real(kind=RP)                      :: entropyChange, storedEntropyChange, deviation(3)
         logical                            :: isControl
         integer                            :: n
         type(FTAssertionsManager), pointer :: sharedManager

         call GetCase(initialCondition, averaging)
         call GetStoredValues(initialCondition, averaging, storedResiduals, storedEntropyChange)
         testName  = "Two-point fluxes: " // trim(initialCondition) // ", " // trim(averaging)
         isControl = (averaging .eq. "Pirozzoli") .or. (averaging .eq. "Chandrasekar")

         residuals     = monitors % residuals % values(1:NCONS,1)
         entropyChange = GetMeanEntropy(mesh, thermodynamics_ % gamma) - initialEntropy
         deviation     = GetDeviation(mesh, thermodynamics_ % gamma)

         write(6,'(1X,A)')           trim(testName)
         write(6,'(3X,A,5ES24.16)') "Residuals:", residuals
         write(6,'(3X,A,ES24.16)')  "Entropy change:", entropyChange

         call initializeSharedAssertionsManager
         sharedManager => sharedAssertionsManager()
!
!        On the GPU, Q comes from the autosave after the last time step. The problem file cannot copy
!        it from the device: calling procedures of the mesh from here is a segmentation fault with
!        nvfortran. The checks below would accept the initial condition, so make sure that it is not
!        --------------------------------------------------------------------------------------------
         call FTAssert(deviation(3) .gt. 1.0e-3_RP, msg = "Q must be the final solution, not the initial condition")
!
!        Pressure equilibrium
!        --------------------
         if ( initialCondition .eq. "PEP" ) then
            write(6,'(3X,A,2ES10.2)') "Largest change of pressure and velocity:", deviation(1:2)

            if ( isControl ) then
               call FTAssert(deviation(1) .gt. 1.0e-3_RP, msg = "Pirozzoli must change the constant pressure")
            else
               call FTAssertEqual(0.0_RP, deviation(1), tol = 1.0e-11_RP, msg = "Constant pressure")
               call FTAssertEqual(0.0_RP, deviation(2), tol = 1.0e-11_RP, msg = "Constant velocity")
            end if
         end if
!
!        Kinetic energy. Not on the GPU: the monitor is computed on the host, but QDot and the gradients
!        are only on the device. This file is compiled without -acc, hence the compiler macros
!        -----------------------------------------------------------------------------------------------
#if !defined(__NVCOMPILER) && !defined(__PGI)
         if ( initialCondition .eq. "KEP" ) then
            associate(balance => monitors % volumeMonitors(1) % values(1,1))
            write(6,'(3X,A,ES10.2)') "Kinetic energy balance:", balance

            if ( isControl ) then
               call FTAssert(abs(balance) .gt. 1.0e-3_RP, msg = "Chandrasekar must not preserve the kinetic energy")
            else
               call FTAssertEqual(0.0_RP, balance, tol = 1.0e-14_RP, msg = "Kinetic energy balance")
            end if
            end associate
         end if
#endif
!
!        Total entropy. With the entropy conserving averagings, the time integration changes it
!        by 3e-12 (stored values of the other averagings: 7e-8 or more)
!        --------------------------------------------------------------------------------------
         if ( (averaging .eq. "Ranocha") .or. (averaging .eq. "Chandrasekar") ) then
            call FTAssertEqual(0.0_RP, entropyChange, tol = 1.0e-11_RP, msg = "Constant total entropy")
         else if ( .not. isControl ) then
            call FTAssertEqual(0.0_RP, entropyChange - storedEntropyChange, tol = 1.0e-12_RP, &
                               msg = "Entropy change minus stored value")
         end if
!
!        Residuals
!        ---------
         if ( .not. isControl ) then
            do n = 1, NCONS
               call FTAssertEqual(storedResiduals(n), residuals(n), tol = 1.0e-9_RP, msg = "Residual of " // EQUATIONS(n))
            end do
         end if

         call sharedManager % summarizeAssertions(title = testName, iUnit = 6)

         if ( sharedManager % numberOfAssertionFailures() .eq. 0 ) then
            write(6,*) trim(testName), " ... Passed"
         else
            write(6,*) trim(testName), " ... Failed"
            error stop 99
         end if
         write(6,*)
         flush(6)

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
