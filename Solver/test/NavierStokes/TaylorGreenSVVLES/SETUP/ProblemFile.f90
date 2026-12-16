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
!           Local variables
!           ---------------
!
            real(KIND=RP) :: x(3)
            integer       :: i, j, k, eID
            real(KIND=RP) :: rho , u , v , w , p
            real(KIND=RP) :: L, u_0, rho_0, p_0
            integer       :: Nx, Ny, Nz

!
!           ---------------------------------------
!           Navier-Stokes default initial condition
!           ---------------------------------------
!
#if defined(NAVIERSTOKES)
            L     = 1.0_RP
            u_0   = 1.0_RP
            rho_0 = 1.0_RP
            p_0   = 100.0_RP

            associate( gamma => thermodynamics_ % gamma )
            do eID = 1, size(mesh % elements)
               Nx = mesh % elements(eID) % Nxyz(1)
               Ny = mesh % elements(eID) % Nxyz(2)
               Nz = mesh % elements(eID) % Nxyz(3)

               do k = 0, Nz
                  do j = 0, Ny
                     do i = 0, Nx

                         x = mesh % elements(eID) % geom % x(:,i,j,k)

                         rho =  rho_0
                         u   =  u_0 * sin(x(1)/L) * cos(x(2)/L) * cos(x(3)/L)
                         v   = -u_0 * cos(x(1)/L) * sin(x(2)/L) * cos(x(3)/L)
                         w   =  0.0_RP
                         p   =  p_0 + rho_0 / 16.0_RP * (                               &
                               cos(2.0_RP*x(1)/L)*cos(2.0_RP*x(3)/L) +                  &
                               2.0_RP*cos(2.0_RP*x(2)/L) + 2.0_RP*cos(2.0_RP*x(1)/L) +  &
                               cos(2.0_RP*x(2)/L)*cos(2.0_RP*x(3)/L)                    &
                               )

                         mesh % elements(eID) % storage % Q(1,i,j,k) = rho
                         mesh % elements(eID) % storage % Q(2,i,j,k) = rho*u
                         mesh % elements(eID) % storage % Q(3,i,j,k) = rho*v
                         mesh % elements(eID) % storage % Q(4,i,j,k) = rho*w
                         mesh % elements(eID) % storage % Q(5,i,j,k) = p / (gamma - 1.0_RP) + 0.5_RP * rho * (u*u + v*v + w*w)

                     end do
                  end do
               end do

            end do
            end associate
#endif
!
!           ------------------------------------------------------
!           Incompressible Navier-Stokes default initial condition
!           ------------------------------------------------------
!
#if defined(INCNS)
            do eID = 1, mesh % no_of_elements
               associate( Nx => mesh % elements(eID) % Nxyz(1), &
                          ny => mesh % elemeNts(eID) % nxyz(2), &
                          Nz => mesh % elements(eID) % Nxyz(3) )
               do k = 0, Nz;  do j = 0, Ny;  do i = 0, Nx
                  mesh % elements(eID) % storage % q(:,i,j,k) = [1.0_RP, 1.0_RP,0.0_RP,0.0_RP,0.0_RP]
               end do;        end do;        end do
               end associate
            end do
#endif

!
!           ---------------------------------------
!           Cahn-Hilliard default initial condition
!           ---------------------------------------
!
#ifdef CAHNHILLIARD
            call random_seed()

            do eID = 1, mesh % no_of_elements
               associate( Nx => mesh % elements(eID) % Nxyz(1), &
                          Ny => mesh % elements(eID) % Nxyz(2), &
                          Nz => mesh % elements(eID) % Nxyz(3) )
               associate(e => mesh % elements(eID) % storage)
               call random_number(e % c)
               e % c = 2.0_RP * (e % c - 0.5_RP)
               end associate
               end associate
            end do
#endif
         end subroutine UserDefinedInitialCondition

!
         subroutine UserDefinedFinalize(mesh, time, iter, maxResidual &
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
            use HexMeshClass
            use PhysicsStorage
            use FluidData
            use MonitorsClass

            implicit none
            class(HexMesh)                     :: mesh
            real(kind=RP)                      :: time
            integer                            :: iter
            real(kind=RP)                      :: maxResidual
#ifdef FLOW
            type(Thermodynamics_t), intent(in) :: thermodynamics_
            type(Dimensionless_t),  intent(in) :: dimensionless_
            type(RefValues_t),      intent(in) :: refValues_
#endif
#ifdef CAHNHILLIARD
            type(Multiphase_t),     intent(in) :: multiphase_
#endif
            type(Monitor_t),        intent(in) :: monitors
            real(kind=RP),          intent(in) :: elapsedTime
            real(kind=RP),          intent(in) :: CPUTime
!
!           ---------------
!           Local variables
!           ---------------
!
#if defined(NAVIERSTOKES)
            CHARACTER(LEN=29)                  :: testName = "Taylor-Green vortex (SVV-LES)"
            TYPE(FTAssertionsManager), POINTER :: sharedManager
!           Reference values: bit-identical to legacy HORSES3D (18486ec, gfortran 13, serial), whose
!           own test still has older SVV dissipation and kinetic-energy-rate values.
            real(kind=RP), parameter           :: kinEn = 0.12499999989532021_RP
            real(kind=RP), parameter           :: kinEnRate = -2.4248179765015049e-8_RP
            real(kind=RP), parameter           :: SVVdiss = 2.6074138500269587e-8_RP
            real(kind=RP), parameter           :: res(5) = [ 9.6089299201416065e-5_RP,   &
                                                             0.12704234777396151_RP,   &
                                                             0.12704234731965755_RP,   &
                                                             0.25000646761649736_RP,   &
                                                             0.62824891369699054_RP    ]

            call initializeSharedAssertionsManager
            sharedManager => sharedAssertionsManager()

            call FTAssertEqual(expectedValue = res(1) + 1.0_RP, &
                               actualValue   = monitors % residuals % values(1,1) + 1.0_RP, &
                               tol           = 1.0e-7_RP, &
                               msg           = "Continuity residual")

            call FTAssertEqual(expectedValue = res(2), &
                               actualValue   = monitors % residuals % values(2,1), &
                               tol           = 1.0e-7_RP, &
                               msg           = "X-momentum residual")

            call FTAssertEqual(expectedValue = res(3), &
                               actualValue   = monitors % residuals % values(3,1), &
                               tol           = 1.0e-7_RP, &
                               msg           = "Y-momentum residual")

            call FTAssertEqual(expectedValue = res(4), &
                               actualValue   = monitors % residuals % values(4,1), &
                               tol           = 1.0e-7_RP, &
                               msg           = "Z-momentum residual")

            call FTAssertEqual(expectedValue = res(5), &
                               actualValue   = monitors % residuals % values(5,1), &
                               tol           = 1.0e-7_RP, &
                               msg           = "Energy residual")

            call FTAssertEqual(expectedValue = kinEn, &
                               actualValue   = monitors % volumeMonitors(1) % values(1,1), &
                               tol           = 1.0e-7_RP, &
                               msg           = "Kinetic energy")

!           As a ratio (see the SVV dissipation below). The rate is a small difference of large
!           terms, hence 1e-4. Not checked on the GPU: the monitor integrates QDot on the host,
!           which is never copied back, so it reads 0. nvfortran builds are always OpenACC builds,
!           but this file is compiled without -acc (_OPENACC undefined): the compiler macros tell.
#if !defined(__NVCOMPILER) && !defined(__PGI)
            call FTAssertEqual(expectedValue = 1.0_RP, &
                               actualValue   = monitors % volumeMonitors(2) % values(1,1) / kinEnRate, &
                               tol           = 1.0e-4_RP, &
                               msg           = "Kinetic energy rate")
#endif

!           As a ratio: FTAssertEqual compares absolutely when expected <= tol, and SVVdiss ~ 1e-8,
!           so a zero dissipation (AV off) would pass. The ratio makes it a relative check at 1e-7.
            call FTAssertEqual(expectedValue = 1.0_RP, &
                               actualValue   = monitors % volumeMonitors(3) % values(1,1) / SVVdiss, &
                               tol           = 1.0e-7_RP, &
                               msg           = "SVV dissipation")

            call sharedManager % summarizeAssertions(title = testName,iUnit = 6)

            if ( sharedManager % numberOfAssertionFailures() == 0 ) then
               write(6,*) testName, " ... Passed"
               write(6,*) "This test checks if:"
               write(6,*) "   - The residuals are exact to 1e-7"
               write(6,*) "   - The kinetic energy and the SVV dissipation are also exact (1e-7)"
#if !defined(__NVCOMPILER) && !defined(__PGI)
               write(6,*) "   - The kinetic energy rate is exact to 1e-4 (relative)"
#endif
            else
               write(6,*) testName, " ... Failed"
               error stop 99
            end if
            write(6,*)

            call finalizeSharedAssertionsManager
            call detachSharedAssertionsManager
#endif

         end subroutine UserDefinedFinalize
!
