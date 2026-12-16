#include "Includes.h"
#define USER_DEFINED_STATE1
#define USER_DEFINED_NEUMANN1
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
#if defined(NAVIERSTOKES) || defined(INCNS)
         subroutine UserDefinedState1(x, t, nHat, Q, thermodynamics_, dimensionless_, refValues_)
!
!           -------------------------------------------------
!           Used to define an user defined boundary condition
!           -------------------------------------------------
!
            use SMConstants
            use PhysicsStorage
            use FluidData
            implicit none
            real(kind=RP), intent(in)     :: x(NDIM)
            real(kind=RP), intent(in)     :: t
            real(kind=RP), intent(in)     :: nHat(NDIM)
            real(kind=RP), intent(inout)  :: Q(NNS)
            type(Thermodynamics_t),    intent(in)  :: thermodynamics_
            type(Dimensionless_t),     intent(in)  :: dimensionless_
            type(RefValues_t),         intent(in)  :: refValues_

#if defined(INCNS)
            Q(INSRHOU) = 1.5_RP * x(IZ)*(2.0_RP - x(IZ))
            Q(INSRHOV) = 0.0_RP
            Q(INSRHOW) = 0.0_RP
#endif

         end subroutine UserDefinedState1

         subroutine UserDefinedNeumann1(x, t, nHat, U_x, U_y, U_z)
!
!           --------------------------------------------------------
!           Used to define a Neumann user defined boundary condition
!           --------------------------------------------------------
!
            use SMConstants
            use PhysicsStorage
            use FluidData
            implicit none
            real(kind=RP), intent(in)     :: x(NDIM)
            real(kind=RP), intent(in)     :: t
            real(kind=RP), intent(in)     :: nHat(NDIM)
            real(kind=RP), intent(inout)  :: U_x(NGRADNS)
            real(kind=RP), intent(inout)  :: U_y(NGRADNS)
            real(kind=RP), intent(inout)  :: U_z(NGRADNS)

         real(kind=RP) :: dpdn, drhodn

#if defined(INCNS)
         drhodn = (U_x(INSRHO)*nHat(IX) + U_y(INSRHO)*nHat(IY) + U_z(INSRHO)    *nHat(IZ))
         U_x(INSRHO) = U_x(INSRHO) - 2.0_RP * drhodn * nHat(IX)
         U_y(INSRHO) = U_y(INSRHO) - 2.0_RP * drhodn * nHat(IY)
         U_z(INSRHO) = U_z(INSRHO) - 2.0_RP * drhodn * nHat(IZ)

         dpdn = (U_x(INSP)*nHat(IX) + U_y(INSP)*nHat(IY) + U_z(INSP)*nHat(IZ    ))
         U_x(INSP) = U_x(INSP) - 2.0_RP * dpdn * nHat(IX)
         U_y(INSP) = U_y(INSP) - 2.0_RP * dpdn * nHat(IY)
         U_z(INSP) = U_z(INSP) - 2.0_RP * dpdn * nHat(IZ)

#endif

         end subroutine UserDefinedNeumann1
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
            USE HexMeshClass
            use FTAssertions
            use PhysicsStorage
            use FluidData
            use MonitorsClass
            IMPLICIT NONE
            class(HexMesh)                        :: mesh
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
#if defined(INCNS)
            CHARACTER(LEN=119)                  :: testName           = "Incompressible Poiseuille flow"
            TYPE(FTAssertionsManager), POINTER :: sharedManager
            LOGICAL                            :: success
            real(kind=RP)  :: res(NCONS) = [0.156026923392621_RP, 1510.95301432128_RP, &
                                          1.825033248043250E-012_RP, 1046.43551516435_RP, &
                                          15603445.8586930_RP]

             CALL initializeSharedAssertionsManager
             sharedManager => sharedAssertionsManager()

             CALL FTAssertEqual(expectedValue = monitors % residuals % values(1,1) + 1.0_RP, &
                                actualValue   = res(1) + 1.0_RP, &
                                tol           = maxResidual*1.0e-10_RP, &
                                msg           = "density transport residual")

             CALL FTAssertEqual(expectedValue = monitors % residuals % values(2,1) + 1.0_RP, &
                                actualValue   = res(2) + 1.0_RP, &
                                tol           = maxResidual*1.0e-10_RP, &
                                msg           = "x-momentum residual")

             CALL FTAssertEqual(expectedValue = monitors % residuals % values(3,1) + 1.0_RP, &
                                actualValue   = res(3) + 1.0_RP, &
                                tol           = maxResidual*1.0e-10_RP, &
                                msg           = "y-momentum residual")

             CALL FTAssertEqual(expectedValue = monitors % residuals % values(4,1) + 1.0_RP, &
                                actualValue   = res(4) + 1.0_RP, &
                                tol           = maxResidual*1.0e-10_RP, &
                                msg           = "z-momentum residual")

             CALL FTAssertEqual(expectedValue = monitors % residuals % values(5,1) + 1.0_RP, &
                                actualValue   = res(5) + 1.0_RP, &
                                tol           = maxResidual*1.0e-10_RP, &
                                msg           = "div-V residual")

             CALL sharedManager % summarizeAssertions(title = testName,iUnit = 6)

             IF ( sharedManager % numberOfAssertionFailures() == 0 )     THEN
                WRITE(6,*) testName, " ... Passed"
                WRITE(6,*) "This test case has no expected solution yet, only checks the residual after 1000 iterations."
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
      
