#include "Includes.h"
module RotaryFaceRotations
!
!  ***********************************************************************
!    Rotary periodic faces: the two sides live in frames rotated by the
!    face's rotaryAngle. Side 2 (or the received MPI side) is rotated into the
!    frame of the other side after prolongation, so the standard face
!    routines apply. Fluxes projected to side 2 are rotated back.
!  ***********************************************************************
!
   use SMConstants
   use MeshTypes,    only: HMESH_MPI
   use FaceClass,    only: Face
   use HexMeshClass, only: HexMesh
   use MPI_Process_Info, only: MPI_Process
   use RotationData, only: rotationParams
   use PhysicsStorage, only: NGRAD
#ifdef _HAS_MPI_
   use mpi
#endif
   implicit none

   private
   public RotateRotaryFacesSolution, RotateRotaryFacesGradients
   public RotateRotaryMPIFacesSolution, RotateRotaryMPIFacesGradients
   public RotateRotaryFacesAviscFlux, RotateRotaryMPIFacesAviscFlux
   public RotateBackRotaryFacesGradientFlux, RotateBackRotaryFacesFlux
   public CountRotaryFaces

   contains

   subroutine RotateRotaryFacesSolution(self)
!
!     Interior faces: rotate the state prolonged to side 2 (all elements: horses3d-gpu always prolongs the whole mesh)
!
      implicit none
      type(HexMesh), intent(inout) :: self
      integer                          :: iEl, eID, k, fID, i, j, nEl

      if (.not. rotationParams % periodicEnabled) return

      nEl = size(self % elements)
!$omp do schedule(runtime) private(eID, k, fID, i, j)
!$acc parallel loop gang present(self) private(eID, fID) async(1)
      do iEl = 1, nEl
         eID = iEl
         !$acc loop seq
         do k = 1, 6
            fID = self % elements(eID) % faceIDs(k)
            if (.not. IsRotarySide2(self % faces(fID), self % elements(eID) % faceSide(k))) cycle
            !$acc loop vector collapse(2)
            do j = 0, self % faces(fID) % Nf(2) ; do i = 0, self % faces(fID) % Nf(1)
               call RotateVectorAroundAxis(self % faces(fID) % storage(2) % Q(2:4,i,j), &
                                           -self % faces(fID) % rotaryAngle, rotationParams % axis)
            end do ; end do
         end do
      end do
!$acc end parallel loop
!$acc wait(1)
!$omp end do
   end subroutine RotateRotaryFacesSolution

   subroutine RotateRotaryFacesGradients(self)
!
!     Interior faces: rotate the gradients prolonged to side 2 (all elements: horses3d-gpu always prolongs the whole mesh)
!
      implicit none
      type(HexMesh), intent(inout) :: self
      integer                          :: iEl, eID, k, fID, i, j, nEl

      if (.not. rotationParams % periodicEnabled) return

      nEl = size(self % elements)
!$omp do schedule(runtime) private(eID, k, fID, i, j)
!$acc parallel loop gang present(self) private(eID, fID) async(1)
      do iEl = 1, nEl
         eID = iEl
         !$acc loop seq
         do k = 1, 6
            fID = self % elements(eID) % faceIDs(k)
            if (.not. IsRotarySide2(self % faces(fID), self % elements(eID) % faceSide(k))) cycle
            !$acc loop vector collapse(2)
            do j = 0, self % faces(fID) % Nf(2) ; do i = 0, self % faces(fID) % Nf(1)
               call RotateGradients(NGRAD, self % faces(fID) % storage(2) % U_x(:,i,j), self % faces(fID) % storage(2) % U_y(:,i,j), &
                                    self % faces(fID) % storage(2) % U_z(:,i,j), -self % faces(fID) % rotaryAngle)
            end do ; end do
         end do
      end do
!$acc end parallel loop
!$acc wait(1)
!$omp end do
   end subroutine RotateRotaryFacesGradients

   subroutine RotateRotaryMPIFacesSolution(self)
!
!     MPI faces: rotate the received state into the frame of the local side
!
      implicit none
      type(HexMesh), intent(inout) :: self
      integer                          :: iFace, fID, side, i, j
      real(kind=RP)                    :: angle

      if (.not. rotationParams % periodicEnabled) return
      if (.not. MPI_Process % doMPIAction) return

!$omp do schedule(runtime) private(fID, side, angle, i, j)
!$acc parallel loop gang present(self) private(fID, side, angle) async(1)
      do iFace = 1, size(self % faces_mpi)
         fID = self % faces_mpi(iFace)
         if (self % faces(fID) % rotaryAngle == 0.0_RP) cycle
         side  = ReceivedSide(self % faces(fID))
         angle = merge(-1.0_RP, 1.0_RP, side == 2) * self % faces(fID) % rotaryAngle
         !$acc loop vector collapse(2)
         do j = 0, self % faces(fID) % Nf(2) ; do i = 0, self % faces(fID) % Nf(1)
            call RotateVectorAroundAxis(self % faces(fID) % storage(side) % Q(2:4,i,j), &
                                        angle, rotationParams % axis)
         end do ; end do
      end do
!$acc end parallel loop
!$acc wait(1)
!$omp end do
   end subroutine RotateRotaryMPIFacesSolution

   subroutine RotateRotaryMPIFacesGradients(self)
!
!     MPI faces: rotate the received gradients into the frame of the local side
!
      implicit none
      type(HexMesh), intent(inout) :: self
      integer                          :: iFace, fID, side, i, j
      real(kind=RP)                    :: angle

      if (.not. rotationParams % periodicEnabled) return
      if (.not. MPI_Process % doMPIAction) return

!$omp do schedule(runtime) private(fID, side, angle, i, j)
!$acc parallel loop gang present(self) private(fID, side, angle) async(1)
      do iFace = 1, size(self % faces_mpi)
         fID = self % faces_mpi(iFace)
         if (self % faces(fID) % rotaryAngle == 0.0_RP) cycle
         side  = ReceivedSide(self % faces(fID))
         angle = merge(-1.0_RP, 1.0_RP, side == 2) * self % faces(fID) % rotaryAngle
         !$acc loop vector collapse(2)
         do j = 0, self % faces(fID) % Nf(2) ; do i = 0, self % faces(fID) % Nf(1)
            call RotateGradients(NGRAD, self % faces(fID) % storage(side) % U_x(:,i,j), self % faces(fID) % storage(side) % U_y(:,i,j), &
                                 self % faces(fID) % storage(side) % U_z(:,i,j), angle)
         end do ; end do
      end do
!$acc end parallel loop
!$acc wait(1)
!$omp end do
   end subroutine RotateRotaryMPIFacesGradients

   subroutine RotateRotaryFacesAviscFlux(self)
!
!     Interior faces: rotate the momentum rows of side 2's AV flux into side 1's frame (as
!     RotateRotaryFacesSolution does for Q), so that the face average adds vectors in one frame
!
      implicit none
      type(HexMesh), intent(inout) :: self
      integer                          :: iEl, eID, k, fID, i, j, nEl

      if (.not. rotationParams % periodicEnabled) return

      nEl = size(self % elements)
!$omp barrier   ! Redundant after SC_ProlongAviscFluxToFaces, whose !$omp do ends with a barrier
!$omp do schedule(runtime) private(eID, k, fID, i, j)
!$acc parallel loop gang present(self) private(eID, fID) async(1)
      do iEl = 1, nEl
         eID = iEl
         !$acc loop seq
         do k = 1, 6
            fID = self % elements(eID) % faceIDs(k)
            if (.not. IsRotarySide2(self % faces(fID), self % elements(eID) % faceSide(k))) cycle
            !$acc loop vector collapse(2)
            do j = 0, self % faces(fID) % Nf(2) ; do i = 0, self % faces(fID) % Nf(1)
               call RotateVectorAroundAxis(self % faces(fID) % storage(2) % AviscFlux(2:4,i,j), &
                                           -self % faces(fID) % rotaryAngle, rotationParams % axis)
            end do ; end do
         end do
      end do
!$acc end parallel loop
!$acc wait(1)
!$omp end do
   end subroutine RotateRotaryFacesAviscFlux

   subroutine RotateRotaryMPIFacesAviscFlux(self)
!
!     MPI faces: rotate the received AV flux into the local frame, as RotateRotaryMPIFacesSolution
!
      implicit none
      type(HexMesh), intent(inout) :: self
      integer                          :: iFace, fID, side, i, j
      real(kind=RP)                    :: angle

      if (.not. rotationParams % periodicEnabled) return
      if (.not. MPI_Process % doMPIAction) return

!$omp do schedule(runtime) private(fID, side, angle, i, j)
!$acc parallel loop gang present(self) private(fID, side, angle) async(1)
      do iFace = 1, size(self % faces_mpi)
         fID = self % faces_mpi(iFace)
         if (self % faces(fID) % rotaryAngle == 0.0_RP) cycle
         side  = ReceivedSide(self % faces(fID))
         angle = merge(-1.0_RP, 1.0_RP, side == 2) * self % faces(fID) % rotaryAngle
         !$acc loop vector collapse(2)
         do j = 0, self % faces(fID) % Nf(2) ; do i = 0, self % faces(fID) % Nf(1)
            call RotateVectorAroundAxis(self % faces(fID) % storage(side) % AviscFlux(2:4,i,j), &
                                        angle, rotationParams % axis)
         end do ; end do
      end do
!$acc end parallel loop
!$acc wait(1)
!$omp end do
   end subroutine RotateRotaryMPIFacesAviscFlux

   subroutine RotateBackRotaryFacesGradientFlux(self, no_of_faces, face_ids)
!
!     Interior faces: rotate the gradient flux projected to side 2 back to its frame
!
      implicit none
      type(HexMesh), intent(inout) :: self
      integer,          intent(in)    :: no_of_faces
      integer,          intent(in)    :: face_ids(no_of_faces)   ! Faces just computed
      integer                          :: iFace, fID, i, j

      if (.not. rotationParams % periodicEnabled) return

!$omp do schedule(runtime) private(fID, i, j)
!$acc parallel loop gang present(self, face_ids) private(fID) async(1)
      do iFace = 1, no_of_faces
         fID = face_ids(iFace)
         if (self % faces(fID) % rotaryAngle == 0.0_RP .or. self % faces(fID) % faceType == HMESH_MPI) cycle
         !$acc loop vector collapse(2)
         do j = 0, self % faces(fID) % NelRight(2) ; do i = 0, self % faces(fID) % NelRight(1)
            call RotateGradients(NGRAD, self % faces(fID) % storage(2) % unStar(:,IX,i,j), self % faces(fID) % storage(2) % unStar(:,IY,i,j), &
                                 self % faces(fID) % storage(2) % unStar(:,IZ,i,j), self % faces(fID) % rotaryAngle)
         end do ; end do
      end do
!$acc end parallel loop
!$acc wait(1)
!$omp end do
   end subroutine RotateBackRotaryFacesGradientFlux

   subroutine RotateBackRotaryFacesFlux(self, no_of_faces, face_ids)
!
!     Interior faces: rotate the flux projected to side 2 back to its frame
!
      implicit none
      type(HexMesh), intent(inout) :: self
      integer,          intent(in)    :: no_of_faces
      integer,          intent(in)    :: face_ids(no_of_faces)   ! Faces just computed
      integer                          :: iFace, fID, i, j

      if (.not. rotationParams % periodicEnabled) return
!$omp barrier   ! The flux loop before this one has no barrier
!$omp do schedule(runtime) private(fID, i, j)
!$acc parallel loop gang present(self, face_ids) private(fID) async(1)
      do iFace = 1, no_of_faces
         fID = face_ids(iFace)
         if (self % faces(fID) % rotaryAngle == 0.0_RP .or. self % faces(fID) % faceType == HMESH_MPI) cycle
         !$acc loop vector collapse(2)
         do j = 0, self % faces(fID) % NelRight(2) ; do i = 0, self % faces(fID) % NelRight(1)
            call RotateVectorAroundAxis(self % faces(fID) % storage(2) % FStar(2:4,i,j), &
                                        self % faces(fID) % rotaryAngle, rotationParams % axis)
         end do ; end do
      end do
!$acc end parallel loop
!$acc wait(1)
!$omp end do
   end subroutine RotateBackRotaryFacesFlux

   logical function IsRotarySide2(f, faceSide)
      !$acc routine seq
!     Is the element side 2 (faceSide == 2) of the interior rotary periodic face f? Checking the side,
!     not the element ID, also works when one element owns both sides of the face.
      implicit none
      type(Face), intent(in) :: f
      integer,    intent(in) :: faceSide
      IsRotarySide2 = f % rotaryAngle /= 0.0_RP .and. f % faceType /= HMESH_MPI .and. faceSide == 2
   end function IsRotarySide2

   integer function ReceivedSide(f)
      !$acc routine seq
!     Side of an MPI face received from the neighbour rank (the local element has the larger ID)
      implicit none
      type(Face), intent(in) :: f
      ReceivedSide = merge(2, 1, f % elementIDs(1) >= f % elementIDs(2))
   end function ReceivedSide

   integer function CountRotaryFaces(self) result(nRotaryFaces)
!
!     Number of rotary periodic faces in the whole mesh (an MPI face is present on both ranks)
!
      implicit none
      type(HexMesh), intent(in) :: self
      integer                   :: fID, nLocal, nMPILocal, nMPI, ierr

      nLocal    = 0
      nMPILocal = 0
      do fID = 1, size(self % faces)
         if (self % faces(fID) % rotaryAngle == 0.0_RP) cycle
         nLocal = nLocal + 1
         if (self % faces(fID) % faceType == HMESH_MPI) nMPILocal = nMPILocal + 1
      end do

      nRotaryFaces = nLocal
      nMPI         = nMPILocal
#ifdef _HAS_MPI_
      if (MPI_Process % doMPIAction) then
         call mpi_allreduce(nLocal,    nRotaryFaces, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
         call mpi_allreduce(nMPILocal, nMPI,         1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, ierr)
      end if
#endif
      nRotaryFaces = nRotaryFaces - nMPI / 2

   end function CountRotaryFaces
!
!  ------------------------------------------------------------------------
!  Rotation math
!  ------------------------------------------------------------------------
!
   subroutine BuildRotationMatrix(R, angle, axis)
     !$acc routine seq
     ! Construct the 3x3 rotation matrix for a given rotation angle and a UNIT axis
     implicit none
     real(kind=RP), intent(out) :: R(3,3)
     real(kind=RP), intent(in)  :: angle
     real(kind=RP), intent(in)  :: axis(3)
     real(kind=RP) :: c, s, t
     real(kind=RP) :: x, y, z

     x = axis(1)
     y = axis(2)
     z = axis(3)

     c = cos(angle)
     s = sin(angle)
     t = 1.0_rp - c

     R(1,1) = t*x*x + c
     R(1,2) = t*x*y - s*z
     R(1,3) = t*x*z + s*y

     R(2,1) = t*x*y + s*z
     R(2,2) = t*y*y + c
     R(2,3) = t*y*z - s*x

     R(3,1) = t*x*z - s*y
     R(3,2) = t*y*z + s*x
     R(3,3) = t*z*z + c

   end subroutine BuildRotationMatrix

   subroutine RotateVectorAroundAxis(v, angle, axis)
     !$acc routine seq
     implicit none
     real(kind=RP), intent(inout) :: v(3)
     real(kind=RP), intent(in)    :: axis(3)
     real(kind=RP), intent(in)    :: angle
     real(kind=RP)                :: R(3,3)
     real(kind=RP)                :: v1, v2, v3

     call BuildRotationMatrix(R, angle, axis)

     v1 = v(1) ; v2 = v(2) ; v3 = v(3)
     v(1) = R(1,1)*v1 + R(1,2)*v2 + R(1,3)*v3
     v(2) = R(2,1)*v1 + R(2,2)*v2 + R(2,3)*v3
     v(3) = R(3,1)*v1 + R(3,2)*v2 + R(3,3)*v3

   end subroutine RotateVectorAroundAxis

   subroutine RotateGradients(n, U_x, U_y, U_z, rotAngle)
     !$acc routine seq
!
!     Rotate the gradient tensor G = [U_x U_y U_z] of one point by rotAngle around the
!     rotation axis: G <- R G R^T
!        1) Rotate the momentum components (rows 2:4) of each column U_x, U_y, U_z
!        2) Rotate the spatial directions, i.e. [U_x(k), U_y(k), U_z(k)] for every variable k
!     Used for the gradients and for the gradient flux (unStar) of rotary periodic faces.
!
      implicit none
      integer,       intent(in)    :: n
      real(kind=RP), intent(inout) :: U_x(n), U_y(n), U_z(n)
      real(kind=RP), intent(in)    :: rotAngle
      real(kind=RP)                :: R(3,3), v(NDIM)
      integer                      :: k

      call BuildRotationMatrix(R, rotAngle, rotationParams % axis)

      v(1) = U_x(2) ; v(2) = U_x(3) ; v(3) = U_x(4)
      U_x(2) = R(1,1)*v(1) + R(1,2)*v(2) + R(1,3)*v(3)
      U_x(3) = R(2,1)*v(1) + R(2,2)*v(2) + R(2,3)*v(3)
      U_x(4) = R(3,1)*v(1) + R(3,2)*v(2) + R(3,3)*v(3)

      v(1) = U_y(2) ; v(2) = U_y(3) ; v(3) = U_y(4)
      U_y(2) = R(1,1)*v(1) + R(1,2)*v(2) + R(1,3)*v(3)
      U_y(3) = R(2,1)*v(1) + R(2,2)*v(2) + R(2,3)*v(3)
      U_y(4) = R(3,1)*v(1) + R(3,2)*v(2) + R(3,3)*v(3)

      v(1) = U_z(2) ; v(2) = U_z(3) ; v(3) = U_z(4)
      U_z(2) = R(1,1)*v(1) + R(1,2)*v(2) + R(1,3)*v(3)
      U_z(3) = R(2,1)*v(1) + R(2,2)*v(2) + R(2,3)*v(3)
      U_z(4) = R(3,1)*v(1) + R(3,2)*v(2) + R(3,3)*v(3)

      do k = 1, n
         v(1) = U_x(k) ; v(2) = U_y(k) ; v(3) = U_z(k)
         U_x(k) = R(1,1)*v(1) + R(1,2)*v(2) + R(1,3)*v(3)
         U_y(k) = R(2,1)*v(1) + R(2,2)*v(2) + R(2,3)*v(3)
         U_z(k) = R(3,1)*v(1) + R(3,2)*v(2) + R(3,3)*v(3)
      end do

   end subroutine RotateGradients

end module RotaryFaceRotations
