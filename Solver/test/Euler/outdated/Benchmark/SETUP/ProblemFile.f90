#include "Includes.h"
#define USER_DEFINED_FINAL_SETUP
#define USER_DEFINED_INITIAL_CONDITION
#define USER_DEFINED_FINALIZE
#include "ProblemFileDefaults.h"

module UserDefinedDataStorage
   use SMConstants

   private
   public   c1, c2, c3, c4, c5

   real(kind=RP)  :: c1
   real(kind=RP)  :: c2
   real(kind=RP)  :: c3
   real(kind=RP)  :: c4
   real(kind=RP)  :: c5

end module UserDefinedDataStorage

!
         SUBROUTINE UserDefinedFinalSetup(mesh , thermodynamics_, &
                                                 dimensionless_, &
                                                     refValues_ )
!
!           ----------------------------------------------------------------------
!           Called after the mesh is read in to allow mesh related initializations
!           or memory allocations.
!           ----------------------------------------------------------------------
!
            use SMConstants
            USE HexMeshClass
            use PhysicsStorage
            use UserDefinedDataStorage
            IMPLICIT NONE
            class(HexMesh)                      :: mesh
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
#if defined(NAVIERSTOKES)

            c1 =  0.1_RP * PI
            c2 = -0.2_RP * PI + 0.05_RP * PI * (1.0_RP + 5.0_RP * thermodynamics_ % gamma)
            c3 = 0.01_RP * PI * ( thermodynamics_ % gamma - 1.0_RP )
            c4 = 0.05_RP * ( -16.0_RP * PI + PI * (9.0_RP + 15.0_RP * thermodynamics_ % gamma ))
            c5 = 0.01_RP * ( 3.0_RP * PI * thermodynamics_ % gamma - 2.0_RP * PI )

#endif

         END SUBROUTINE UserDefinedFinalSetup
!
         SUBROUTINE UserDefinedInitialCondition(mesh, thermodynamics_, &
                                                      dimensionless_, &
                                                          refValues_  )
!
!           ------------------------------------------------
!           Called to set the initial condition for the flow
!              - By default it sets an uniform initial
!                 condition.
!           ------------------------------------------------
!
            USE SMConstants
            use PhysicsStorage
            use HexMeshClass
            implicit none
            class(HexMesh)                      :: mesh
            type(Thermodynamics_t), intent(in)  :: thermodynamics_
            type(Dimensionless_t),  intent(in)  :: dimensionless_
            type(RefValues_t),      intent(in)  :: refValues_
!
!           ---------------
!           Local variables
!           ---------------
!
            integer        :: eID, i, j, k
            real(kind=RP)  :: qq, u, v, w, p, x(NDIM)
            real(kind=RP)  :: Q(N_EQN), phi, theta
#if defined(NAVIERSTOKES)
            associate ( gammaM2 => dimensionless_ % gammaM2, &
                        gamma => thermodynamics_ % gamma )

            do eID = 1, mesh % no_of_elements
               associate( Nx => mesh % elements(eID) % Nxyz(1), &
                          Ny => mesh % elements(eID) % Nxyz(2), &
                          Nz => mesh % elements(eID) % Nxyz(3) )
               do k = 0, Nz;  do j = 0, Ny;  do i = 0, Nx
                  x = mesh % elements(eID) % geom % x(:,i,j,k)

                  Q(1) = ( 2.0_RP + 0.1_RP * sin(PI*(x(1) + x(2) - 1.0_RP + x(3))))
                  Q(2) = Q(1)
                  Q(3) = Q(1)
                  Q(4) = Q(1)
                  Q(5) = POW2(Q(1))

                  mesh % elements(eID) % storage % Q(:,i,j,k) = Q
               end do;        end do;        end do
               end associate
            end do

            end associate
#endif

         END SUBROUTINE UserDefinedInitialCondition

!
         SUBROUTINE UserDefinedFinalize(mesh, time, iter, maxResidual, thermodynamics_, &
                                                    dimensionless_, &
                                                        refValues_, &
                                                          monitors, &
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
            use PhysicsStorage
            use MonitorsClass
            IMPLICIT NONE
            class(HexMesh)                        :: mesh
            REAL(KIND=RP)                         :: time
            integer                               :: iter
            real(kind=RP)                         :: maxResidual
            type(Thermodynamics_t),    intent(in) :: thermodynamics_
            type(Dimensionless_t),     intent(in) :: dimensionless_
            type(RefValues_t),         intent(in) :: refValues_
            type(Monitor_t),           intent(in) :: monitors
            real(kind=RP),             intent(in) :: elapsedTime
            real(kind=RP),             intent(in) :: CPUTime
!
!           ---------------
!           Local variables
!           ---------------
!
            integer     :: eID, i, j, k, fid
            real(kind=RP)  :: x(NDIM)
            real(kind=RP)  :: L2error, L2local
            real(kind=RP)  :: Qexpected(5)

            L2error = 0.0_RP

            do eID = 1, mesh % no_of_elements
               associate ( e => mesh % elements(eID) )
               do k = 0, e % Nxyz(3)   ; do j = 0, e % Nxyz(2)    ; do i = 0, e % Nxyz(1)
                  x = e % geom % x(:,i,j,k)

                  Qexpected(1) = ( 2.0_RP + 0.1_RP * sin(PI*(x(1) + x(2) - 1.0_RP + x(3)- 2.0_RP * time)))
                  Qexpected(2) = Qexpected(1)
                  Qexpected(3) = Qexpected(1)
                  Qexpected(4) = Qexpected(1)
                  Qexpected(5) = POW2(Qexpected(1))

                  L2local = norm2( e % storage % Q(1:5,i,j,k) - Qexpected )
                  L2error = max(L2local,L2error)
               end do                  ; end do                   ; end do
               end associate
            end do
!
!           Write the results in a file
!           ---------------------------
            open(newunit=fid,file="./RESULTS/BenchResults.out",status="old",access="append",action="write")
            write(fid,*) mesh % no_of_elements, mesh % elements(1) % Nxyz(1), L2error, elapsedTime, CPUTime
            close(fid)

         END SUBROUTINE UserDefinedFinalize
!

