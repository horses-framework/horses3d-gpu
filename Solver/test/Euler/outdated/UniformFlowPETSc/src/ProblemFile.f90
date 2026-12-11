#include "Includes.h"
#define USER_DEFINED_INITIAL_CONDITION
#include "ProblemFileDefaults.h"

      MODULE UserDefinedFunctions

      CONTAINS
!
         SUBROUTINE UserDefinedInitialCondition(sem , controlVariables)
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

            TYPE(DGSem)              :: sem
            class(FTValueDictionary) :: controlVariables
            EXTERNAL                 :: initialStateSubroutine

            INTEGER     :: i, j, k, eID

            DO eID = 1, SIZE(sem % mesh % elements)
               DO k = 0, sem % mesh % elements(eID) % Nxyz(3)
                  DO j = 0, sem % mesh % elements(eID) % Nxyz(2)
                     DO i = 0, sem % mesh % elements(eID) % Nxyz(1)
                        CALL UniformFlowState( sem % mesh % elements(eID) % geom % x(:,i,j,k), 0.0_RP, &
                                               sem % mesh % elements(eID) % Q(i,j,k,1:N_EQN) )

                     END DO
                  END DO
               END DO
!
!              -------------------------------------------------
!              Perturb mean flow in the expectation that it will
!              relax back to the mean flow
!              -------------------------------------------------
!
               sem % mesh % elements(eID) % Q(1,1,1,1) = 1.05_RP*sem % mesh % elements(eID) % Q(1,1,1,1)

            END DO

         END SUBROUTINE UserDefinedInitialCondition
!

      END MODULE UserDefinedFunctions

!
!=====================================================================================================
!=====================================================================================================
!
!
