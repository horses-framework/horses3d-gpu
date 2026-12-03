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
            use MPI_Process_Info
#ifdef _HAS_MPI_
            use mpi
#endif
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
            CHARACTER(LEN=40)                  :: testName           = "Re 200 Cylinder - probe file (HDF5)"
            REAL(KIND=RP)                      :: maxError
            REAL(KIND=RP), ALLOCATABLE         :: QExpected(:,:,:,:)
            INTEGER                            :: eID
            INTEGER                            :: i, j, k, N, nv
            TYPE(FTAssertionsManager), POINTER :: sharedManager
            integer                            :: myRank, ierr
            logical                            :: isRootRank
            real(kind=RP)                      :: maxPosErr
            LOGICAL                            :: success
!
!           -----------------------------------------------------------------------------------------
!           Expected solutions.
!           InnerCylinder 0.0 NoSlipAdiabaticWall
!           Front 0.0 Inflow
!           bottom 0.0 FreeSlipWall
!           top 0.0 FreeSlipWall
!           Back 0.0 Inflow
!           Left 0.0 Inflow
!           Right 0.0 OutflowSpecifyP
!           -----------------------------------------------------------------------------------------
!
!           ------------------------------------------------
!           Expected Solutions: Wall conditions on the sides
!           Number of iterations are for CFL of 0.3, for
!           the roe solver and mach = 0.3
!           ------------------------------------------------
!
#if defined(NAVIERSTOKES)
            INTEGER                            :: iterations(3:7) = [100, 0, 0, 0, 0]

            real(kind=RP), parameter :: residuals(5) = [ 8.8131248889811715E+00_RP, &
                                                         1.7608838068776613E+01_RP, &
                                                         1.9037533106262516E-01_RP, &
                                                         2.4301352846288605E+01_RP, &
                                                         2.4063786464536835E+02_RP]

            real(kind=RP), parameter           :: wake_u = 1.0965307794823676E-08_RP
            real(kind=RP), parameter           :: cd = 3.4573345486345943E+01_RP
            real(kind=RP), parameter           :: cl = -4.6800322917661674E-04_RP

!
            N = mesh % elements(1) % Nxyz(1) ! This works here because all the elements have the same order in all directions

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

            CALL FTAssertEqual(expectedValue = residuals(1)+1.0_RP, &
                               actualValue   = monitors % residuals % values(1,1)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Continuity residual")

            CALL FTAssertEqual(expectedValue = residuals(2)+1.0_RP, &
                               actualValue   = monitors % residuals % values(2,1)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "X-Momentum residual")

            CALL FTAssertEqual(expectedValue = residuals(3)+1.0_RP, &
                               actualValue   = monitors % residuals % values(3,1)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Y-Momentum residual")

            CALL FTAssertEqual(expectedValue = residuals(4)+1.0_RP, &
                               actualValue   = monitors % residuals % values(4,1)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Z-Momentum residual")

            CALL FTAssertEqual(expectedValue = residuals(5)+1.0_RP, &
                               actualValue   = monitors % residuals % values(5,1)+1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Energy residual")

            CALL FTAssertEqual(expectedValue = iterations(N), &
                               actualValue   = iter, &
                               msg           = "Number of time steps to tolerance")

            CALL FTAssertEqual(expectedValue = wake_u + 1.0_RP, &
                               actualValue   = monitors % probes(1) % values(1,1) + 1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Wake final x-velocity at the point [0,2.0,4.0]")
!
!           -----------------------------------------------------------------
!           Bulk "probe file" checks (file-probes 1-4, all at [0,2.0,4.0]).
!           File-probes no longer live in monitors % probes(:) (that would
!           replicate a full Probe_t per probe on every rank - exactly the
!           O(1e6) memory problem this was fixed for); their reduced values
!           live in monitors % fp_buf, laid out as
!           (local_file_probe_index-1)*nv + variable_index. Variable 1 ("u")
!           must reproduce the inline-probe wake_u value exactly: same
!           point, same variable, independent computation path
!           (InitializeProbesFromFile / Monitor_UpdateFileProbes vs.
!           Probe_Update). fp_buf is populated the same way (via
!           Monitor_UpdateFileProbes's Allreduce) regardless of whether
!           ASCII or HDF5 output is selected, so this test is identical
!           to the ASCII one.
!           -----------------------------------------------------------------
!
!           On CPU builds the reduced values are only kept on rank 0; guard assertions.
            if ( isRootRank ) then
               nv = size(monitors % probesVariables)
               DO k = 1, 4
                  CALL FTAssertEqual(expectedValue = wake_u + 1.0_RP, &
                                     actualValue   = monitors % fp_buf((k-1)*nv+1) + 1.0_RP, &
                                     tol           = 1.d-11, &
                                     msg           = "File-probe x-velocity at the point [0,2.0,4.0]")
               END DO
!
!              Remaining file-probe variables (v, w, rho, pressure, mach, k,
!              velocity) at file-probe 1, hardened with ground-truth values
!              captured from an actual CI run (CI_parallel_NS, run 36995526283).
!              ---------------------------------------------------------------
               CALL FTAssertEqual(expectedValue = -5.1694788113224519E-12_RP + 1.0_RP, &
                                  actualValue   = monitors % fp_buf(2) + 1.0_RP, &
                                  tol           = 1.d-11, &
                                  msg           = "File-probe v at the point [0,2.0,4.0]")

               CALL FTAssertEqual(expectedValue = 1.0000001564970464_RP, &
                                  actualValue   = monitors % fp_buf(3), &
                                  tol           = 1.d-11, &
                                  msg           = "File-probe w at the point [0,2.0,4.0]")

               CALL FTAssertEqual(expectedValue = 1.0000000480383817_RP, &
                                  actualValue   = monitors % fp_buf(4), &
                                  tol           = 1.d-11, &
                                  msg           = "File-probe rho at the point [0,2.0,4.0]")

               CALL FTAssertEqual(expectedValue = 7.9365084721826635_RP, &
                                  actualValue   = monitors % fp_buf(5), &
                                  tol           = 1.d-11, &
                                  msg           = "File-probe pressure at the point [0,2.0,4.0]")

               CALL FTAssertEqual(expectedValue = 0.30000004403061858_RP, &
                                  actualValue   = monitors % fp_buf(6), &
                                  tol           = 1.d-11, &
                                  msg           = "File-probe mach at the point [0,2.0,4.0]")

               CALL FTAssertEqual(expectedValue = 0.50000018051624784_RP, &
                                  actualValue   = monitors % fp_buf(7), &
                                  tol           = 1.d-11, &
                                  msg           = "File-probe k at the point [0,2.0,4.0]")

               CALL FTAssertEqual(expectedValue = 1.0000001564970464_RP, &
                                  actualValue   = monitors % fp_buf(8), &
                                  tol           = 1.d-11, &
                                  msg           = "File-probe velocity at the point [0,2.0,4.0]")
            end if
!
!           Every owned file-probe must map back onto its own coordinates:
!           the position rebuilt from its stored element and Lagrange weights
!           must equal the probe's coordinates. Probes 5..nfp lie on three
!           lines crossing many element faces, so a wrong element or a xi
!           from a failed Newton solve in the point search shows up here.
!           The error is computed by the solver when the probes are set up.
!           -----------------------------------------------------------------
            maxPosErr = monitors % fp_maxPositionError   ! computed (and reduced over ranks) at probe setup
            if ( isRootRank ) then
               CALL FTAssertEqual(expectedValue = 0, actualValue = count( .not. monitors % fp_active ), &
                                  msg = "File-probes not found in mesh")
               CALL FTAssertEqual(expectedValue = 1.0_RP, actualValue = maxPosErr + 1.0_RP, &
                                  tol = 1.d-6, &
                                  msg = "File-probe element/weights reproduce probe position")
            end if

            CALL FTAssertEqual(expectedValue = cd, &
                               actualValue   = monitors % surfaceMonitors(1) % values(1), &
                               tol           = 1.d-11, &
                               msg           = "Drag coefficient")

            CALL FTAssertEqual(expectedValue = cl + 1.0_RP, &
                               actualValue   = monitors % surfaceMonitors(2) % values(1) + 1.0_RP, &
                               tol           = 1.d-11, &
                               msg           = "Lift coefficient")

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
      
