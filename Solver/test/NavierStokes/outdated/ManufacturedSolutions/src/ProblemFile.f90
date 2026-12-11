#include "Includes.h"
#define USER_DEFINED_INITIAL_CONDITION
#define USER_DEFINED_FINALIZE
#include "ProblemFileDefaults.h"

      MODULE UserDefinedDataStorage
         USE SMConstants
         IMPLICIT NONE
         REAL(KIND=RP) :: rad0, f, h
      END MODULE UserDefinedDataStorage
!
MODULE UserDefinedFunctions
   USE SMConstants
   IMPLICIT NONE

   CHARACTER(LEN=LINE_LENGTH) :: ManSolType
!
!     ========
      CONTAINS
!     ========
!
         SUBROUTINE UserDefinedInitialCondition(sem, controlVariables)
!
!           ------------------------------------------------
!           Called to set the initial condition for the flow
!           ------------------------------------------------
!
            USE SMConstants
            USE DGSEMClass
            USE PhysicsStorage
            USE BoundaryConditionFunctions
            IMPLICIT NONE

            TYPE(DGSem)                :: sem
            class(FTValueDictionary)   :: controlVariables
            !----------------------------------------------
            ABSTRACT INTERFACE
               SUBROUTINE GaussianPerturbSub(x,Q)
                  USE PhysicsStorage
                  USE SMConstants
                  REAL(KIND=RP) :: x(3)
                  REAL(KIND=RP) :: Q(N_EQN)
               END SUBROUTINE GaussianPerturbSub
            END INTERFACE
            PROCEDURE(GaussianPerturbSub), POINTER :: GaussianPerturb
            INTEGER                    :: i, j, k, eID

            ManSolType = controlVariables % StringValueForKey("manufactured solution",LINE_LENGTH)
            SELECT CASE (ManSolType)
               CASE('3D')
                  GaussianPerturb => GaussianPerturbUnitCube
               CASE('2D')
                  GaussianPerturb => GaussianPerturbUnitSquare
               CASE DEFAULT
                  print*, 'ERROR: Not recognized manufactured solution type "', TRIM(ManSolType), '"'
                  error stop
            END SELECT

            DO eID = 1, SIZE(sem % mesh % elements)
               DO k = 0, sem % mesh % elements(eID) % Nxyz(3)
                  DO j = 0, sem % mesh % elements(eID) % Nxyz(2)
                     DO i = 0, sem % mesh % elements(eID) % Nxyz(1)
                        CALL ManufacturedSolutionState( sem % mesh % elements(eID) % geom % x(:,i,j,k), 0.0_RP, &
                                               sem % mesh % elements(eID) % Q(i,j,k,1:N_EQN) )    !ZeroFlowState !ManufacturedSolutionState !UniformFlowState

                        CALL GaussianPerturb (sem % mesh % elements(eID) % geom % x(:,i,j,k),  &
                                              sem % mesh % elements(eID) % Q(i,j,k,1:N_EQN))
                     END DO
                  END DO
               END DO
!
!              -------------------------------------------------
!              Perturb mean flow in the expectation that it will
!              relax back to the mean flow
!              -------------------------------------------------
!
!~                sem % mesh % elements(eID) % Q(3,3,1,1) = 1.05_RP*sem % mesh % elements(eID) % Q(3,3,1,1)

            END DO

         END SUBROUTINE UserDefinedInitialCondition
!
         SUBROUTINE UserDefinedFinalize(sem, time)
            USE Physics
            USE FTAssertions
!
!           --------------------------------------------------------
!           Called after the solution computed to allow, for example
!           error tests to be performed
!           --------------------------------------------------------
!
            USE DGSEMClass
            IMPLICIT NONE
!
!           ---------
!           Arguments
!           ---------
!
            CLASS(DGSem)  :: sem
            REAL(KIND=RP) :: time
!
!           ---------------
!           Local variables
!           ---------------
!
            CHARACTER(LEN=29)                  :: testName           = "Manufactured Solutions"
            REAL(KIND=RP)                      :: maxError
            REAL(KIND=RP), ALLOCATABLE         :: QExpected(:,:,:,:)
            INTEGER                            :: eID
            INTEGER                            :: i, j, k
            TYPE(FTAssertionsManager), POINTER :: sharedManager
            LOGICAL                            :: success
!
!           -----------------------------------------------------------------------------------------
!           Expected solutions.
!           front 0.0 manufacturedsol
!           back 0.0 manufacturedsol
!           bottom 0.0 manufacturedsol   / freeslipWall
!           top 0.0 manufacturedsol      / freeslipWall
!           left 0.0 manufacturedsol
!           right 0.0 manufacturedsol
!           -----------------------------------------------------------------------------------------
!
!           ------------------------------------------------
!           Expected Solutions:
!           Number of iterations are for CFL of 0.4 (0.3 for NS 3D), for
!           the rusanov solver and mach = 1.5, N = 6 in the needed directions (3D/2D)
!           ------------------------------------------------
!
            INTEGER        :: iterations
            REAL(KIND=RP)  :: residuals
!

            IF ( sem % maxResidual < 1.D-10 )     THEN
               WRITE(6,*) testName, " ... Passed"
               WRITE(6,*) "This test case has no expected solution, only checks that the residual converges to the expected value."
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

END MODULE UserDefinedFunctions
