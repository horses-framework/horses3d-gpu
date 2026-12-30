#include "Includes.h"
!
!    SRF versions of the hot Navier-Stokes kernels. They are copies of the
!    kernels in SpatialDiscretization with the rotating-frame fluxes, kept
!    apart so the SRF choice is made once, outside the loops.
!
module SpatialDiscretizationSRF
      use SMConstants
      use HexMeshClass
      use ElementClass
      use PhysicsStorage
      use Physics
      use FluidData
      use DGIntegrals
      use ShockCapturing, only: SCdev_isActive
      implicit none

      private
      public   TimeDerivative_VolumetricContribution_SRF, TimeDerivative_VolumetricContribution_Split_SRF
      public   computeBoundaryFlux_SRF
!
!     ========
      CONTAINS
!     ========
!
      subroutine TimeDerivative_VolumetricContribution_SRF(mesh)
         use HexMeshClass
         use ElementClass
         use DGIntegrals
         implicit none
         type(HexMesh), intent (inout)           :: mesh
!
!        ---------------
!        Local variables
!        ---------------
!
         integer            :: i, j, k, l, eq, eID
         real(kind=RP)      :: mu, kappa, beta

         real(kind=RP) :: inviscidFlux(1:NCONS, 1:NDIM)
         real(kind=RP) :: viscousFlux(1:NCONS, 1:NDIM)
!
!        *************************************
!        Compute interior contravariant fluxes
!        *************************************
!
!        Compute inviscid - viscous contravariant flux
!        ---------------------------------------------
         !$omp do schedule(runtime)
         !$acc parallel loop gang vector_length(128) num_gangs(9700) present(mesh) async(1)
         do eID = 1 , size(mesh % elements)

!           The flow type is tested once per element, outside the node loops
            if (flowIsNavierStokes) then
            !$acc loop vector collapse(3) private(inviscidFlux, viscousFlux)
            do k = 0, mesh % elements(eID) % Nxyz(3) ; do j = 0, mesh % elements(eID) % Nxyz(2) ; do i = 0, mesh % elements(eID) % Nxyz(1)
               
               call EulerFlux_Rotref(mesh % elements(eID) % storage % Q(:,i,j,k), mesh % elements(eID) % geom % x(:,i,j,k), &
                                     rotationParams % omega, rotationParams % center, inviscidFlux)

               mu    = mesh % elements(eID) % storage % mu_ns(1,i,j,k)
               beta  = 0.0_RP
               kappa = mesh % elements(eID) % storage % mu_ns(2,i,j,k)

               call ViscousFlux_GradVars( NCONS, NGRAD, mesh % elements(eID) % storage % Q(:,i,j,k) , mesh % elements(eID) % storage % U_x(:,i,j,k) , & 
                                       mesh % elements(eID) % storage % U_y(:,i,j,k) , mesh % elements(eID) % storage % U_z(:,i,j,k), mu, beta, kappa, viscousFlux)
            
               do eq =1, NCONS

               inviscidFlux(eq,:) = inviscidFlux(eq,:) - viscousFlux(eq,:)
               
               mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IX)  = &
                                                           inviscidFlux(eq,IX) * mesh % elements(eID) % geom % jGradXi(IX,i,j,k)  &
                                                         + inviscidFlux(eq,IY) * mesh % elements(eID) % geom % jGradXi(IY,i,j,k)  &
                                                         + inviscidFlux(eq,IZ) * mesh % elements(eID) % geom % jGradXi(IZ,i,j,k)

               mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IY)  = &
                                                           inviscidFlux(eq,IX) * mesh % elements(eID) % geom % jGradEta(IX,i,j,k)  &
                                                         + inviscidFlux(eq,IY) * mesh % elements(eID) % geom % jGradEta(IY,i,j,k)  &
                                                         + inviscidFlux(eq,IZ) * mesh % elements(eID) % geom % jGradEta(IZ,i,j,k)
               
               mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IZ)  = &
                                                           inviscidFlux(eq,IX) * mesh % elements(eID) % geom % jGradZeta(IX,i,j,k)  &
                                                         + inviscidFlux(eq,IY) * mesh % elements(eID) % geom % jGradZeta(IY,i,j,k)  &
                                                         + inviscidFlux(eq,IZ) * mesh % elements(eID) % geom % jGradZeta(IZ,i,j,k)

               ! initialize to 0 to accumulate
               mesh % elements(eID) % storage % Qdot(eq,i,j,k)  = 0.0_RP
               end do
            end do               ; end do                ; end do

            else    ! Euler: no gradients, so no viscous flux
            !$acc loop vector collapse(3) private(inviscidFlux)
            do k = 0, mesh % elements(eID) % Nxyz(3) ; do j = 0, mesh % elements(eID) % Nxyz(2) ; do i = 0, mesh % elements(eID) % Nxyz(1)

               call EulerFlux_Rotref(mesh % elements(eID) % storage % Q(:,i,j,k), mesh % elements(eID) % geom % x(:,i,j,k), &
                                     rotationParams % omega, rotationParams % center, inviscidFlux)

               do eq =1, NCONS

               mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IX)  = &
                                                           inviscidFlux(eq,IX) * mesh % elements(eID) % geom % jGradXi(IX,i,j,k)  &
                                                         + inviscidFlux(eq,IY) * mesh % elements(eID) % geom % jGradXi(IY,i,j,k)  &
                                                         + inviscidFlux(eq,IZ) * mesh % elements(eID) % geom % jGradXi(IZ,i,j,k)

               mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IY)  = &
                                                           inviscidFlux(eq,IX) * mesh % elements(eID) % geom % jGradEta(IX,i,j,k)  &
                                                         + inviscidFlux(eq,IY) * mesh % elements(eID) % geom % jGradEta(IY,i,j,k)  &
                                                         + inviscidFlux(eq,IZ) * mesh % elements(eID) % geom % jGradEta(IZ,i,j,k)

               mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IZ)  = &
                                                           inviscidFlux(eq,IX) * mesh % elements(eID) % geom % jGradZeta(IX,i,j,k)  &
                                                         + inviscidFlux(eq,IY) * mesh % elements(eID) % geom % jGradZeta(IY,i,j,k)  &
                                                         + inviscidFlux(eq,IZ) * mesh % elements(eID) % geom % jGradZeta(IZ,i,j,k)

               ! initialize to 0 to accumulate
               mesh % elements(eID) % storage % Qdot(eq,i,j,k)  = 0.0_RP
               end do
            end do               ; end do                ; end do
            end if

!
!           Artificial viscosity, with the sign of the viscous flux
!           -------------------------------------------------------
            if (SCdev_isActive) then
               !$acc loop vector collapse(3)
               do k = 0, mesh % elements(eID) % Nxyz(3) ; do j = 0, mesh % elements(eID) % Nxyz(2) ; do i = 0, mesh % elements(eID) % Nxyz(1)
                  !$acc loop seq
                  do eq = 1, NCONS
                     mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IX) = mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IX) &
                                                                                     - mesh % elements(eID) % storage % AviscContravariantFlux(eq,i,j,k,IX)
                     mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IY) = mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IY) &
                                                                                     - mesh % elements(eID) % storage % AviscContravariantFlux(eq,i,j,k,IY)
                     mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IZ) = mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IZ) &
                                                                                     - mesh % elements(eID) % storage % AviscContravariantFlux(eq,i,j,k,IZ)
                  end do
               end do               ; end do                ; end do
            end if

            call ScalarWeakIntegrals_StdVolumeGreen( mesh % elements(eID) % Nxyz, NCONS, mesh % elements(eID) % storage % contravariantFlux, &
                                                     mesh % elements(eID) % storage % QDot)
   
         end do
         !$acc end parallel loop 
         !$omp end do

      end subroutine TimeDerivative_VolumetricContribution_SRF

!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine TimeDerivative_VolumetricContribution_Split_SRF(mesh)
         use HexMeshClass
         use NodalStorageClass, only: NodalStorage
         use ElementClass
         use DGIntegrals
         use RiemannSolvers_NS
         implicit none
         type(HexMesh), intent (inout)           :: mesh
!
!        ---------------
!        Local variables
!        ---------------
!
         integer       :: i, j, k,l,eq, eID
         real(kind=RP) :: Flux(1:NCONS, 1:NDIM)

!$omp do schedule(runtime)
         !$acc parallel present(mesh) vector_length(128) num_gangs(9750) async(1)
         !$acc loop gang
         do eID = 1 , size(mesh % elements)
      
!           The flow type is tested once per element, outside the node loops
            if (flowIsNavierStokes) then
            !$acc loop vector collapse(3) private(Flux)
            do k = 0, mesh % elements(eID) % Nxyz(3)  
               do j = 0, mesh % elements(eID) % Nxyz(2)  
                  do i = 0, mesh % elements(eID) % Nxyz(1)

                  call ViscousFlux_GradVars( NCONS, NGRAD, mesh % elements(eID) % storage % Q(:,i,j,k), mesh % elements(eID) % storage % U_x(:,i,j,k), & 
                                          mesh % elements(eID) % storage % U_y(:,i,j,k) , mesh % elements(eID) % storage % U_z(:,i,j,k), &
                                          mesh % elements(eID) % storage % mu_ns(1,i,j,k), 0.0_RP, &
                                          mesh % elements(eID) % storage % mu_ns(2,i,j,k), Flux)
                  !$acc loop seq
                  do eq = 1, NCONS
           
                     mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IX)  = - Flux(eq,IX) * mesh % elements(eID) % geom % jGradXi(IX,i,j,k)  &
                                                                                        - Flux(eq,IY) * mesh % elements(eID) % geom % jGradXi(IY,i,j,k)  &
                                                                                        - Flux(eq,IZ) * mesh % elements(eID) % geom % jGradXi(IZ,i,j,k)

                     mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IY) = - Flux(eq,IX) * mesh % elements(eID) % geom % jGradEta(IX,i,j,k)  &
                                                                                       - Flux(eq,IY) * mesh % elements(eID) % geom % jGradEta(IY,i,j,k)  &
                                                                                       - Flux(eq,IZ) * mesh % elements(eID) % geom % jGradEta(IZ,i,j,k)
               
                     mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IZ) = - Flux(eq,IX) * mesh % elements(eID) % geom % jGradZeta(IX,i,j,k)  &
                                                                                       - Flux(eq,IY) * mesh % elements(eID) % geom % jGradZeta(IY,i,j,k)  &
                                                                                       - Flux(eq,IZ) * mesh % elements(eID) % geom % jGradZeta(IZ,i,j,k)
                     ! initialize to 0 to accumulate
                     mesh % elements(eID) % storage % Qdot(eq,i,j,k)  = 0.0_RP
                  end do
            end do               ; end do                ; end do

            else    ! Euler: no viscous flux, only the two-point flux below
            !$acc loop vector collapse(3)
            do k = 0, mesh % elements(eID) % Nxyz(3) ; do j = 0, mesh % elements(eID) % Nxyz(2) ; do i = 0, mesh % elements(eID) % Nxyz(1)
               !$acc loop seq
               do eq = 1, NCONS
                  mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IX) = 0.0_RP
                  mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IY) = 0.0_RP
                  mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IZ) = 0.0_RP
                  ! initialize to 0 to accumulate
                  mesh % elements(eID) % storage % Qdot(eq,i,j,k)  = 0.0_RP
               end do
            end do               ; end do                ; end do
            end if

!
!           Artificial viscosity, with the sign of the viscous flux
!           -------------------------------------------------------
            if (SCdev_isActive) then
               !$acc loop vector collapse(3)
               do k = 0, mesh % elements(eID) % Nxyz(3) ; do j = 0, mesh % elements(eID) % Nxyz(2) ; do i = 0, mesh % elements(eID) % Nxyz(1)
                  !$acc loop seq
                  do eq = 1, NCONS
                     mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IX) = mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IX) &
                                                                                     - mesh % elements(eID) % storage % AviscContravariantFlux(eq,i,j,k,IX)
                     mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IY) = mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IY) &
                                                                                     - mesh % elements(eID) % storage % AviscContravariantFlux(eq,i,j,k,IY)
                     mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IZ) = mesh % elements(eID) % storage % contravariantFlux(eq,i,j,k,IZ) &
                                                                                     - mesh % elements(eID) % storage % AviscContravariantFlux(eq,i,j,k,IZ)
                  end do
               end do               ; end do                ; end do
            end if

         call ScalarWeakIntegrals_StdVolumeGreen( mesh % elements(eID) % Nxyz, NCONS, mesh % elements(eID) % storage % contravariantFlux, &
                                                  mesh % elements(eID) % storage % QDot)
!
!        *************************************
!        Compute interior contravariant fluxes
!        *************************************
!
!        Compute inviscid contravariant flux
!        -----------------------------------
            !$acc loop vector collapse(3) private(Flux)
            do k = 0, mesh % elements(eID) % Nxyz(3)  
               do j = 0, mesh % elements(eID) % Nxyz(2)  
                  do i = 0, mesh % elements(eID) % Nxyz(1)
                     !$acc loop seq
                     do l = 0, mesh % elements(eID) % Nxyz(1)
                        call TwoPointFluxRotref_Selector(mesh % elements(eID) % storage % Q(:,i,j,k), mesh % elements(eID) % storage % Q(:,l,j,k), &
                                                         mesh % elements(eID) % geom % x(:,i,j,k), mesh % elements(eID) % geom % x(:,l,j,k), &
                                                         mesh % elements(eID) % geom % jGradXi(:,i,j,k), mesh % elements(eID) % geom % jGradXi(:,l,j,k), &
                                                         rotationParams % omega, rotationParams % center, Flux(:,IX))
                        !$acc loop seq
                        do eq = 1, NCONS
                           mesh % elements(eID) % storage % QDot(eq,i,j,k) = mesh % elements(eID) % storage % QDot(eq,i,j,k) &
                                                                           - NodalStorage(mesh % elements(eID) % Nxyz(1)) % sharpD(i,l) * Flux(eq,IX)
                        end do
                     end do
                     !$acc loop seq
                     do l = 0, mesh % elements(eID) % Nxyz(2)
                        call TwoPointFluxRotref_Selector(mesh % elements(eID) % storage % Q(:,i,j,k), mesh % elements(eID) % storage % Q(:,i,l,k), &
                                                         mesh % elements(eID) % geom % x(:,i,j,k), mesh % elements(eID) % geom % x(:,i,l,k), &
                                                         mesh % elements(eID) % geom % jGradEta(:,i,j,k), mesh % elements(eID) % geom % jGradEta(:,i,l,k), &
                                                         rotationParams % omega, rotationParams % center, Flux(:,IY))
                        !$acc loop seq
                        do eq = 1, NCONS
                           mesh % elements(eID) % storage % QDot(eq,i,j,k) = mesh % elements(eID) % storage % QDot(eq,i,j,k) &
                                                                           - NodalStorage(mesh % elements(eID) % Nxyz(2)) % sharpD(j,l) * Flux(eq,IY)
                        end do
                     end do
                     !$acc loop seq
                     do l = 0, mesh % elements(eID) % Nxyz(3)
                        call TwoPointFluxRotref_Selector(mesh % elements(eID) % storage % Q(:,i,j,k), mesh % elements(eID) % storage % Q(:,i,j,l), &
                                                         mesh % elements(eID) % geom % x(:,i,j,k), mesh % elements(eID) % geom % x(:,i,j,l), &
                                                         mesh % elements(eID) % geom % jGradZeta(:,i,j,k), mesh % elements(eID) % geom % jGradZeta(:,i,j,l), &
                                                         rotationParams % omega, rotationParams % center, Flux(:,IZ))
                        !$acc loop seq
                        do eq = 1, NCONS
                           mesh % elements(eID) % storage % QDot(eq,i,j,k) = mesh % elements(eID) % storage % QDot(eq,i,j,k) &
                                                                           - NodalStorage(mesh % elements(eID) % Nxyz(3)) % sharpD(k,l) * Flux(eq,IZ)
                        end do
                     end do

            end do               ; end do                ; end do

         enddo
         !$acc end parallel loop
!$omp end do

      end subroutine TimeDerivative_VolumetricContribution_Split_SRF

!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine computeBoundaryFlux_SRF(mesh, zoneID)
         use FaceClass
         use RiemannSolvers_NS
         implicit none
         type(HexMesh), intent(inout) :: mesh
         integer,       intent(in)    :: zoneID
         integer :: i, j, eq, zonefID, fID

!$omp do schedule(runtime)
         !$acc parallel loop gang present(mesh) async(1)
         do zonefID = 1, mesh % zones(zoneID) % no_of_faces
            fID =  mesh % zones(zoneID) % faces(zonefID)

            call RiemannSolverRotref_Selector(Nx = mesh % faces(fID) % Nf(1), &
                                              Ny = mesh % faces(fID) % Nf(2), &
                                              QLeft  = mesh % faces(fID) % storage(1) % Q, &
                                              QRight = mesh % faces(fID) % storage(2) % Q, &
                                              nHat   = mesh % faces(fID) % geom % normal, &
                                              t1     = mesh % faces(fID) % geom % t1, &
                                              t2     = mesh % faces(fID) % geom % t2, &
                                              x      = mesh % faces(fID) % geom % x, &
                                              omega  = rotationParams % omega, &
                                              x0     = rotationParams % center, &
                                              flux   = mesh % faces(fID) % storage(1) % FStar )
!           ------------------------
!           Multiply by the Jacobian
!           ------------------------
            !$acc loop vector collapse(2)
            do j = 0, mesh % faces(fID) % Nf(2) ; do i = 0, mesh % faces(fID) % Nf(1)
               !$acc loop seq
               do eq = 1, NCONS
                  mesh % faces(fID) % storage(1) % FStar(eq,i,j) = (mesh % faces(fID) % storage(1) % FStar(eq,i,j)  - &
                                                                    mesh % faces(fID) % storage(2) % FStar(eq,i,j)) * &
                                                                    mesh % faces(fID) % geom % jacobian(i,j)
               enddo
            end do ;  end do
!
!           ---------------------------
!           Return the flux to elements
!           ---------------------------
!
            call Face_ProjectFluxToElements(mesh % faces(fID), NCONS, mesh % faces(fID) % storage(1) % FStar, 1)
         enddo
         !$acc end parallel loop 
!$omp end do

      end subroutine computeBoundaryFlux_SRF

end module SpatialDiscretizationSRF
