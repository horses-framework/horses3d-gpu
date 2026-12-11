#include "Includes.h"
#define USER_DEFINED_INITIAL_CONDITION
#define USER_DEFINED_FINALIZE
#include "ProblemFileDefaults.h"

module AnalyticProbeField
   use SMConstants
   implicit none
   private
   public AnalyticField, AnalyticGradient

   real(kind=RP), parameter :: C0(5) = [ 1.0_RP, 0.10_RP, 0.0_RP, 1.0_RP, 0.0_RP ]
   real(kind=RP), parameter :: CG(3,5) = reshape( [ 0.005_RP,  0.010_RP, -0.004_RP, &   ! rho
                                                    0.010_RP,  0.020_RP, -0.015_RP, &   ! u
                                                    0.0_RP,    0.0_RP,    0.0_RP,   &   ! v
                                                    0.004_RP,  0.006_RP,  0.009_RP, &   ! w
                                                    0.020_RP, -0.010_RP,  0.030_RP ], & ! p
                                                  [3,5] )
contains
   subroutine AnalyticField(x, gammaM2, rho, u, v, w, p)
      real(kind=RP), intent(in)  :: x(3), gammaM2
      real(kind=RP), intent(out) :: rho, u, v, w, p
      rho = C0(1) + dot_product(CG(:,1), x)
      u   = C0(2) + dot_product(CG(:,2), x)
      v   = C0(3) + dot_product(CG(:,3), x)
      w   = C0(4) + dot_product(CG(:,4), x)
      p   = 1.0_RP/gammaM2 + dot_product(CG(:,5), x)
   end subroutine AnalyticField

!  ivar: 1 rho, 2 u, 3 v, 4 w, 5 p ; idir: 1 x, 2 y, 3 z
   pure function AnalyticGradient(ivar, idir) result(g)
      integer, intent(in) :: ivar, idir
      real(kind=RP)       :: g
      g = CG(idir, ivar)
   end function AnalyticGradient
end module AnalyticProbeField

!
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
            use AnalyticProbeField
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
            real(kind=RP)  :: qq, u, v, w, p
#if defined(NAVIERSTOKES)
            real(kind=RP)  :: Q(NCONS), phi, theta
#endif

!
!           ---------------------------------------
!           Navier-Stokes default initial condition
!           ---------------------------------------
!
#if defined(NAVIERSTOKES)
!
!           Analytic field, linear in x (v = 0 keeps the y free-slip walls
!           consistent). Probes are checked against it in UserDefinedFinalize.
!           -------------------------------------------------------------------
            associate ( gammaM2 => dimensionless_ % gammaM2, &
                        gamma => thermodynamics_ % gamma )
            do eID = 1, mesh % no_of_elements
               associate( Nx => mesh % elements(eID) % Nxyz(1), &
                          ny => mesh % elemeNts(eID) % nxyz(2), &
                          Nz => mesh % elements(eID) % Nxyz(3) )
               do k = 0, Nz;  do j = 0, Ny;  do i = 0, Nx
                  call AnalyticField( mesh % elements(eID) % geom % x(:,i,j,k), gammaM2, qq, u, v, w, p )
                  q(1) = qq
                  q(2) = qq*u
                  q(3) = qq*v
                  q(4) = qq*w
                  q(5) = p/(gamma - 1._RP) + 0.5_RP*qq*(u**2 + v**2 + w**2)
                  mesh % elements(eID) % storage % q(:,i,j,k) = q
               end do;        end do;        end do
               end associate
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

            do eid = 1, mesh % no_of_elements
               associate( Nx => mesh % elements(eid) % Nxyz(1), &
                          Ny => mesh % elements(eid) % Nxyz(2), &
                          Nz => mesh % elements(eid) % Nxyz(3) )
               associate(e => mesh % elements(eID) % storage)
               call random_number(e % c)
               e % c = 2.0_RP * (e % c - 0.5_RP)
               end associate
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
            use FTAssertions
            USE HexMeshClass
            use PhysicsStorage
            use FluidData
            use MonitorsClass
            use MPI_Process_Info
#ifdef _HAS_MPI_
            use mpi
#endif
            use AnalyticProbeField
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
            CHARACTER(LEN=48)                  :: testName = "Cylinder - file probes vs analytic linear field"
            TYPE(FTAssertionsManager), POINTER :: sharedManager
            integer                            :: myRank, ierr
            logical                            :: isRootRank
            real(kind=RP)                      :: maxPosErr
            INTEGER                            :: k, iv, nv, ivar, idir
            INTEGER,       ALLOCATABLE         :: worst(:)
            REAL(KIND=RP), ALLOCATABLE         :: maxErr(:)
            REAL(KIND=RP)                      :: rho, u, v, w, p, expected, err
            CHARACTER(LEN=16)                  :: vname
!
!           -----------------------------------------------------------------
!           The case runs 0 time steps, so the monitors hold the initial
!           (analytic) field. Every file-probe value and gradient is compared
!           with the exact value at the probe coordinates.
!           -----------------------------------------------------------------
!
#if defined(NAVIERSTOKES)
!
!           Rank of this process: MPI_Process % isRoot is not usable here, since
!           this shared library carries its own, never initialised, copy of it.
!           ---------------------------------------------------------------
            isRootRank = .true.
#ifdef _HAS_MPI_
            call MPI_Comm_rank(MPI_COMM_WORLD, myRank, ierr)
            isRootRank = ( myRank .eq. 0 )
#endif
            CALL initializeSharedAssertionsManager
            sharedManager => sharedAssertionsManager()

            nv = size(monitors % probesVariables)
            allocate( maxErr(nv), worst(nv) )
            maxErr = 0.0_RP
            worst  = 0

            if ( isRootRank ) then
               CALL FTAssertEqual(expectedValue = 0, actualValue = count(.not. monitors % fp_active), &
                                  msg = "File-probes not found in mesh")

               do k = 1, monitors % no_of_fileProbes
                  call AnalyticField(monitors % fp_x(:,k), dimensionless_ % gammaM2, rho, u, v, w, p)
                  do iv = 1, nv
                     vname = trim(monitors % probesVariables(iv))
                     select case (trim(vname))
                     case ("rho")      ; expected = rho
                     case ("u")        ; expected = u
                     case ("v")        ; expected = v
                     case ("w")        ; expected = w
                     case ("pressure") ; expected = p
                     case default
!                       Gradients are named <var>_<dir>
                        select case ( vname(1:max(0,index(vname,"_")-1)) )
                        case ("rho") ; ivar = 1
                        case ("u")   ; ivar = 2
                        case ("v")   ; ivar = 3
                        case ("w")   ; ivar = 4
                        case ("p")   ; ivar = 5
                        case default ; cycle
                        end select
                        idir     = index("xyz", vname(len_trim(vname):len_trim(vname)))
                        expected = AnalyticGradient(ivar, idir)
                     end select
                     err = abs( monitors % fp_buf((k-1)*nv+iv) - expected )
                     if ( .not. (err .le. maxErr(iv)) ) then
                        maxErr(iv) = err
                        worst(iv)  = k
                     end if
                  end do
               end do

               do iv = 1, nv
                  write(STD_OUT,'(A,A10,A,ES12.4,A,I0)') "Analytic probe check: ", &
                     trim(monitors % probesVariables(iv)), "  max|err| = ", maxErr(iv), "  at probe ", worst(iv)
                  CALL FTAssertEqual(expectedValue = 1.0_RP, actualValue = maxErr(iv) + 1.0_RP, &
                                     tol = 1.d-9, &
                                     msg = "File-probe "//trim(monitors % probesVariables(iv))//" vs analytic field")
               end do
            end if

            CALL sharedManager % summarizeAssertions(title = testName,iUnit = 6)

            IF ( sharedManager % numberOfAssertionFailures() == 0 )     THEN
               WRITE(6,*) testName, " ... Passed"
            ELSE
               WRITE(6,*) testName, " ... Failed"
               error stop 99
            END IF
            WRITE(6,*)

            CALL finalizeSharedAssertionsManager
            CALL detachSharedAssertionsManager
#endif

         END SUBROUTINE UserDefinedFinalize
!
      
