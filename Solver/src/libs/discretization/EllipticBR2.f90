#include "Includes.h"
!
!  BR2 viscous discretization.
!  NOTE: BR2 has only been tested on CPUs (gfortran + MPI: NavierStokes/CylinderBR2 and
!  NavierStokes/TaylorGreenKEP_BR2). Its OpenACC kernels compile with nvfortran, but have not been run on GPUs.
!  The HO_Elements path (local time stepping in the Euler RK3 method) is not ported, as in BR1 and IP.
!
module EllipticBR2
   use SMConstants
   use Headers
   use MeshTypes
   use ElementClass
   use HexMeshClass
   use PhysicsStorage
   use Physics
   use MPI_Process_Info
   use MPI_Face_Class
   use EllipticDiscretizationClass
   use VariableConversion
   use FluidData
   use BoundaryConditions, only: BCs
   implicit none
!
!
   private
   public   BassiRebay2_t

   type, extends(EllipticDiscretization_t)   :: BassiRebay2_t
      real(kind=RP)        :: eta = 1.0_RP
      contains
         procedure      :: Construct          => BR2_Construct
         procedure      :: ComputeGradient    => BR2_ComputeGradient
         ! procedure      :: ComputeInnerFluxes => BR2_ComputeInnerFluxes
         procedure      :: RiemannSolver      => BR2_RiemannSolver
#if defined(NAVIERSTOKES) && !(SPALARTALMARAS)
         procedure      :: RiemannSolver_Jacobians => BR2_RiemannSolver_Jacobians
#endif
         procedure      :: Describe           => BR2_Describe
         procedure      :: CreateDeviceData   => BR2_CreateDeviceData
   end type BassiRebay2_t
!
!  ========
   contains
!  ========
!
      subroutine BR2_Construct(self, controlVariables, eqname)
         use FTValueDictionaryClass
         use mainKeywordsModule
         use MPI_Process_Info
         use PhysicsStorage
         implicit none
         class(BassiRebay2_t)                  :: self
         class(FTValueDictionary), intent(in)  :: controlVariables
         integer,          intent(in)          :: eqname
!
!        ---------------
!        Local variables
!        ---------------
!
         character(len=LINE_LENGTH)            :: BR2variant

         self % scheme = ELLIPTIC_BR2
!
!        ----------------------------------------------------------
!        Set the particular procedures to compute the elliptic flux
!        ----------------------------------------------------------
!
         select case (eqName)
         case(ELLIPTIC_NS)
            self % eqName = ELLIPTIC_NS
         
         case(ELLIPTIC_NSSA)
            self % eqName = ELLIPTIC_NSSA

         case(ELLIPTIC_iNS)
            self % eqName = ELLIPTIC_iNS

         case(ELLIPTIC_CH)
            self % eqName = ELLIPTIC_CH

         case(ELLIPTIC_MU)
            self % eqName = ELLIPTIC_MU

         case default
            print*, "Unrecognized equation"
            errorMessage(STD_OUT)
            error stop

         end select

!
!        Request the penalty parameter
!        -----------------------------
         if ( controlVariables % containsKey("penalty parameter") ) then
            self % eta = controlVariables % doublePrecisionValueForKey("penalty parameter")

         else
!            
!           Set 3.0 by default
!           ------------------
            self % eta = 2.0_RP

         end if

      end subroutine BR2_Construct
   
      subroutine BR2_Describe(self)
         implicit none
         class(BassiRebay2_t),   intent(in)  :: self
!
!        Display the configuration
!        -------------------------
         if (MPI_Process % isRoot) write(STD_OUT,'(/)')
         call Subsection_Header("Viscous discretization")

         if (.not. MPI_Process % isRoot ) return

         write(STD_OUT,'(30X,A,A30,A)') "->","Numerical scheme: ","BR2"

         write(STD_OUT,'(30X,A,A30,F10.3)') "->","Penalty parameter: ", self % eta

#ifdef NAVIERSTOKES
         select case (self % eqName)
         case (ELLIPTIC_NS,ELLIPTIC_NSSA)
            select case (grad_vars)
            case(GRADVARS_STATE);   write(STD_OUT,'(30X,A,A30,A)') "->","Gradient variables: ","State"
            case(GRADVARS_ENTROPY); write(STD_OUT,'(30X,A,A30,A)') "->","Gradient variables: ","Entropy"
            case(GRADVARS_ENERGY);  write(STD_OUT,'(30X,A,A30,A)') "->","Gradient variables: ","Energy"
            end select
         end select
#endif
      end subroutine BR2_Describe

      subroutine BR2_CreateDeviceData(self)
         implicit none
         class(BassiRebay2_t), intent(in)  :: self

         !$acc enter data copyin(self)

      end subroutine BR2_CreateDeviceData

      subroutine BR2_ComputeGradient( self , nEqn, nGradEqn, mesh , time , GetGradients, HO_Elements)
         use HexMeshClass
         use RotaryFaceRotations
         use PhysicsStorage
         use Physics
         use MPI_Process_Info
         implicit none
         class(BassiRebay2_t), intent(in) :: self
         integer,              intent(in) :: nEqn
         integer,              intent(in) :: nGradEqn
         type(HexMesh),        intent(inout) :: mesh
         real(kind=RP),        intent(in) :: time
         procedure(GetGradientValues_f)   :: GetGradients
         logical, intent(in), optional    :: HO_Elements
!
!        ---------------
!        Local variables
!        ---------------
!
         integer :: Nx, Ny, Nz
         integer :: i, j, k
         integer :: eID , fID , dimID , eqID, fIDs(6), iFace, iEl
         integer :: gradVars
         logical :: HOElements

         if (present(HO_Elements)) then
            HOElements = HO_Elements
         else
            HOElements = .false.
         end if

         gradVars = self % GradientVariables()
!
!        The face gradient correction is only implemented for p-conforming faces
!        ------------------------------------------------------------------------
!$omp single
         call BR2_CheckConformingFaces(mesh)
!$omp end single
!
!        ***********************
!        Compute local gradients
!        ***********************
!
         call self % ComputeLocalGradients(nEqn, nGradEqn, mesh)

         if (HOElements) then
!$omp do schedule(runtime)
            do eID = 1, size(mesh % HO_Elements)
               associate( e => mesh % elements(mesh % HO_Elements(eID)))
               !call e % ComputeLocalGradient(nEqn, nGradEqn, GetGradients, .false.)
   !
   !           Prolong to faces
   !           ----------------
               fIDs = e % faceIDs
               !call e % ProlongGradientsToFaces(nGradEqn, mesh % faces(fIDs(1)),&
               !                                 mesh % faces(fIDs(2)),&
               !                                 mesh % faces(fIDs(3)),&
               !                                 mesh % faces(fIDs(4)),&
               !                                 mesh % faces(fIDs(5)),&
               !                                 mesh % faces(fIDs(6)) )

               end associate
            end do
!$omp end do    
         else
            call HexMesh_ProlongGradientsToFaces(mesh, size(mesh % elements_sequential), mesh % elements_sequential, nGradEqn)
            call HexMesh_ProlongGradientsToFaces(mesh, size(mesh % elements_mpi), mesh % elements_mpi, nGradEqn)
         end if
!
!        **********************************************
!        Compute interface solution of non-shared faces
!        **********************************************
!
         if (HOElements) then
!$omp do schedule(runtime) private(fID)
            do iFace = 1, size(mesh % HO_FacesInterior)
               fID = mesh % HO_FacesInterior(iFace)
               call BR2_GradientInterfaceSolution(self, mesh % faces(fID), nEqn, nGradEqn, gradVars)
            end do
!$omp end do nowait
         else
!$omp do schedule(runtime) private(fID)
!$acc parallel loop gang present(mesh, self) private(fID) async(1)
            do iFace = 1, size(mesh % faces_interior)
               fID = mesh % faces_interior(iFace)
               call BR2_GradientInterfaceSolution(self, mesh % faces(fID), nEqn, nGradEqn, gradVars)
            end do
!$acc end parallel loop
!$omp end do nowait
         end if
         
         if (HOElements) then
!$omp do schedule(runtime) private(fID)
            do iFace = 1, size(mesh % HO_FacesBoundary)
               fID = mesh % HO_FacesBoundary(iFace)
               call BR2_GradientInterfaceSolutionBoundary(mesh % faces(fID), nEqn, nGradEqn, gradVars, time)
            end do
!$omp end do 
         else
!$omp do schedule(runtime) private(fID)
!$acc parallel loop gang present(mesh) private(fID) async(1)
            do iFace = 1, size(mesh % faces_boundary)
               fID = mesh % faces_boundary(iFace)
               call BR2_GradientInterfaceSolutionBoundary(mesh % faces(fID), nEqn, nGradEqn, gradVars, time)
            end do
!$acc end parallel loop
!$omp end do 
         end if

!
!        Rotary periodic faces: rotate the gradient flux projected to side 2 back to its frame
!
         if (HOElements) then
            call RotateBackRotaryFacesGradientFlux(mesh, size(mesh % HO_FacesInterior), mesh % HO_FacesInterior)
         else
            call RotateBackRotaryFacesGradientFlux(mesh, size(mesh % faces_interior), mesh % faces_interior)
         end if
!
!        **********************
!        Compute face integrals
!        **********************
!
         if (HOElements) then
!$omp do schedule(runtime) private(eID) 
            do iEl = 1, size(mesh % HO_ElementsSequential)
               eID = mesh % HO_ElementsSequential(iEl)
               call BR2_ComputeGradientFaceIntegrals(self, nGradEqn, mesh % elements(eID), mesh)
            end do
!$omp end do
         else
!$omp do schedule(runtime) private(eID) 
!$acc parallel loop gang present(mesh, self) private(eID) async(1)
            do iEl = 1, size(mesh % elements_sequential)
               eID = mesh % elements_sequential(iEl)
               call BR2_ComputeGradientFaceIntegrals(self, nGradEqn, mesh % elements(eID), mesh)
            end do
!$acc end parallel loop
!$omp end do
         end if

!
!        ******************
!        Wait for MPI faces
!        ******************
!
#ifdef _HAS_MPI_
!$omp single
         if ( MPI_Process % doMPIAction ) then 
            call HexMesh_GatherMPIFacesSolution(mesh, nEqn)
         end if
!$omp end single
         call RotateRotaryMPIFacesSolution(mesh)
!
!        *******************************
!        Compute MPI interface solutions
!        *******************************
!
!$omp do schedule(runtime) private(fID)
!$acc parallel loop gang present(mesh, self) private(fID) async(1)
         do iFace = 1, size(mesh % faces_mpi)
            fID = mesh % faces_mpi(iFace)
            call BR2_GradientInterfaceSolutionMPI(self, mesh % faces(fID), nEqn, nGradEqn, gradVars)
         end do
!$acc end parallel loop
!$omp end do 
!
!        **************************************************
!        Compute face integrals for elements with MPI faces
!        **************************************************
!
         if (HOElements) then
!$omp do schedule(runtime) private(eID)
            do iEl = 1, size(mesh % HO_ElementsMPI)
               eID = mesh % HO_ElementsMPI(iEl)
               call BR2_ComputeGradientFaceIntegrals(self, nGradEqn, mesh % elements(eID), mesh)
            end do
!$omp end do
         else
!$omp do schedule(runtime) private(eID)
!$acc parallel loop gang present(mesh, self) private(eID) async(1)
            do iEl = 1, size(mesh % elements_mpi)
               eID = mesh % elements_mpi(iEl)
               call BR2_ComputeGradientFaceIntegrals(self, nGradEqn, mesh % elements(eID), mesh)
            end do
!$acc end parallel loop
!$omp end do
         end if
#endif

         if (.not. HOElements) call RotateRotaryFacesGradients(mesh)

      end subroutine BR2_ComputeGradient
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine BR2_CheckConformingFaces(mesh)
!
!        Stop on p-nonconforming faces: BR2_ComputeGradientFaceIntegrals adds the face gradient
!        correction, computed at the element face nodes (0:e % Nxyz), to the face nodes (0:Nf)
!        without projection, so it would write the wrong nodes (or out of bounds) there.
!        Boundary faces have the element's order on both sides, MPI faces the neighbour's.
!
         implicit none
         type(HexMesh), intent(in) :: mesh
         integer :: fID

         do fID = 1, size(mesh % faces)
            if (      any(mesh % faces(fID) % NfLeft  /= mesh % faces(fID) % Nf) &
                 .or. any(mesh % faces(fID) % NfRight /= mesh % faces(fID) % Nf) ) then
               write(STD_OUT,'(A,I0,A,2(1X,I0),A,2(1X,I0),A,2(1X,I0),A)') &
                  "ERROR. The BR2 viscous discretization does not support p-nonconforming faces: face ", fID, &
                  " has order", mesh % faces(fID) % Nf, " and element orders", mesh % faces(fID) % NfLeft, &
                  " and", mesh % faces(fID) % NfRight, "."
               errorMessage(STD_OUT)
               error stop
            end if
         end do

      end subroutine BR2_CheckConformingFaces
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine BR2_ComputeGradientFaceIntegrals( self, nGradEqn, e, mesh)
         !$acc routine vector
!
!        *******************************************************
!              The surface integrals in the BR2 method considers
!           also the correction of the surface gradients with
!           the stabilizing term:
!              \nabla u^* = \nabla u + \eta r_f([[u]])
!
!           where
!              \int_{e} r_f([[u]])\tau = -0.5\int_{f} [[u]] \tau ds
!
!        *******************************************************
!
         use ElementClass
         use HexMeshClass
         use PhysicsStorage
         use Physics
         use DGIntegrals
         use NodalStorageClass, only: NodalStorage
         implicit none
         type(BassiRebay2_t),   intent(in)  :: self
         integer,                intent(in)  :: nGradEqn
         type(Element)                       :: e
         type(HexMesh),        intent(inout) :: mesh
!
!        ---------------
!        Local variables
!        ---------------
!
         integer       :: i, j, k
         integer       :: fi, fj     ! Face node of the element face node (side 2: rotated)
         real(kind=RP) :: eta
         real(kind=RP) :: w          ! eta * r_f weight of the element node: eta * b * v / J
!
!        The face fluxes unStar hold the BR1-type lifting of the solution jump,
!           unStar = 0.5 * ( u_out - u_in ) * n * dS     (see BR2_GradientInterfaceSolution*),
!        so the (global) lifting is added to the volume gradients:
!           U_x = \nabla u + sum_f r_f([[u]]),
!        which is the CPU (horses3d) U_x = \nabla u - faceInt( 0.5*(u_in - u_out) n dS ) / J
!        --------------------------------------------------------------------------------
!
         call VectorWeakIntegrals_StdFace(e, nGradEqn, &
               mesh % faces(e % faceIDs(EFRONT))  % storage(e % faceSide(EFRONT))  % unStar, &
               mesh % faces(e % faceIDs(EBACK))   % storage(e % faceSide(EBACK))   % unStar, &
               mesh % faces(e % faceIDs(EBOTTOM)) % storage(e % faceSide(EBOTTOM)) % unStar, &
               mesh % faces(e % faceIDs(ERIGHT))  % storage(e % faceSide(ERIGHT))  % unStar, &
               mesh % faces(e % faceIDs(ETOP))    % storage(e % faceSide(ETOP))    % unStar, &
               mesh % faces(e % faceIDs(ELEFT))   % storage(e % faceSide(ELEFT))   % unStar, &
               e % storage % U_x, e % storage % U_y, e % storage % U_z )
!
!        ******************************************
!        Perform the interface gradients correction
!        ******************************************
!
!        The face gradients (the local gradients prolonged to the face) are corrected with the
!        lifting of the jump of that face only, scaled by eta:
!           U_x(face) = \nabla u(face) + eta * r_f([[u]])(face),
!        where r_f(face) = sum_i r_f(i) * v(i,side), with r_f(i) = unStar * b(i,side) / J(i)
!        unStar (projected to the elements) and the element nodes are in the indexing of the element
!        face, while the face gradients of side 2 are in the indexing of the face (rotated)
!        The face nodes are distributed among the vector lanes: each one writes its own node.
!
         eta = self % eta
!
!        ----------------
!>       Xi-contributions
!        ----------------
!
         associate(U_x => mesh % faces(e % faceIDs(ELEFT)) % storage(e % faceSide(ELEFT)) % U_x, &
                   U_y => mesh % faces(e % faceIDs(ELEFT)) % storage(e % faceSide(ELEFT)) % U_y, &
                   U_z => mesh % faces(e % faceIDs(ELEFT)) % storage(e % faceSide(ELEFT)) % U_z, &
                   unStar => mesh % faces(e % faceIDs(ELEFT)) % storage(e % faceSide(ELEFT)) % unStar )
         !$acc loop vector collapse(2) private(fi, fj, w)
         do k = 0, e%Nxyz(3) ; do j = 0, e%Nxyz(2)
            call BR2_FaceIndexes(e % faceSide(ELEFT), mesh % faces(e % faceIDs(ELEFT)) % rotation, &
                                 mesh % faces(e % faceIDs(ELEFT)) % NfRight, j, k, fi, fj)
            !$acc loop seq
            do i = 0, e%Nxyz(1)
               w = eta * NodalStorage(e % Nxyz(1)) % b(i,LEFT) * NodalStorage(e % Nxyz(1)) % v(i,LEFT) * e % geom % InvJacobian(i,j,k)
               U_x(1:nGradEqn,fi,fj) = U_x(1:nGradEqn,fi,fj) + w * unStar(1:nGradEqn,IX,j,k)
               U_y(1:nGradEqn,fi,fj) = U_y(1:nGradEqn,fi,fj) + w * unStar(1:nGradEqn,IY,j,k)
               U_z(1:nGradEqn,fi,fj) = U_z(1:nGradEqn,fi,fj) + w * unStar(1:nGradEqn,IZ,j,k)
            end do
         end do                 ; end do
         end associate

         associate(U_x => mesh % faces(e % faceIDs(ERIGHT)) % storage(e % faceSide(ERIGHT)) % U_x, &
                   U_y => mesh % faces(e % faceIDs(ERIGHT)) % storage(e % faceSide(ERIGHT)) % U_y, &
                   U_z => mesh % faces(e % faceIDs(ERIGHT)) % storage(e % faceSide(ERIGHT)) % U_z, &
                   unStar => mesh % faces(e % faceIDs(ERIGHT)) % storage(e % faceSide(ERIGHT)) % unStar )
         !$acc loop vector collapse(2) private(fi, fj, w)
         do k = 0, e%Nxyz(3) ; do j = 0, e%Nxyz(2)
            call BR2_FaceIndexes(e % faceSide(ERIGHT), mesh % faces(e % faceIDs(ERIGHT)) % rotation, &
                                 mesh % faces(e % faceIDs(ERIGHT)) % NfRight, j, k, fi, fj)
            !$acc loop seq
            do i = 0, e%Nxyz(1)
               w = eta * NodalStorage(e % Nxyz(1)) % b(i,RIGHT) * NodalStorage(e % Nxyz(1)) % v(i,RIGHT) * e % geom % InvJacobian(i,j,k)
               U_x(1:nGradEqn,fi,fj) = U_x(1:nGradEqn,fi,fj) + w * unStar(1:nGradEqn,IX,j,k)
               U_y(1:nGradEqn,fi,fj) = U_y(1:nGradEqn,fi,fj) + w * unStar(1:nGradEqn,IY,j,k)
               U_z(1:nGradEqn,fi,fj) = U_z(1:nGradEqn,fi,fj) + w * unStar(1:nGradEqn,IZ,j,k)
            end do
         end do                 ; end do
         end associate
!
!        -----------------
!>       Eta-contributions
!        -----------------
!
         associate(U_x => mesh % faces(e % faceIDs(EFRONT)) % storage(e % faceSide(EFRONT)) % U_x, &
                   U_y => mesh % faces(e % faceIDs(EFRONT)) % storage(e % faceSide(EFRONT)) % U_y, &
                   U_z => mesh % faces(e % faceIDs(EFRONT)) % storage(e % faceSide(EFRONT)) % U_z, &
                   unStar => mesh % faces(e % faceIDs(EFRONT)) % storage(e % faceSide(EFRONT)) % unStar )
         !$acc loop vector collapse(2) private(fi, fj, w)
         do k = 0, e%Nxyz(3) ; do i = 0, e%Nxyz(1)
            call BR2_FaceIndexes(e % faceSide(EFRONT), mesh % faces(e % faceIDs(EFRONT)) % rotation, &
                                 mesh % faces(e % faceIDs(EFRONT)) % NfRight, i, k, fi, fj)
            !$acc loop seq
            do j = 0, e%Nxyz(2)
               w = eta * NodalStorage(e % Nxyz(2)) % b(j,LEFT) * NodalStorage(e % Nxyz(2)) % v(j,LEFT) * e % geom % InvJacobian(i,j,k)
               U_x(1:nGradEqn,fi,fj) = U_x(1:nGradEqn,fi,fj) + w * unStar(1:nGradEqn,IX,i,k)
               U_y(1:nGradEqn,fi,fj) = U_y(1:nGradEqn,fi,fj) + w * unStar(1:nGradEqn,IY,i,k)
               U_z(1:nGradEqn,fi,fj) = U_z(1:nGradEqn,fi,fj) + w * unStar(1:nGradEqn,IZ,i,k)
            end do
         end do                 ; end do
         end associate

         associate(U_x => mesh % faces(e % faceIDs(EBACK)) % storage(e % faceSide(EBACK)) % U_x, &
                   U_y => mesh % faces(e % faceIDs(EBACK)) % storage(e % faceSide(EBACK)) % U_y, &
                   U_z => mesh % faces(e % faceIDs(EBACK)) % storage(e % faceSide(EBACK)) % U_z, &
                   unStar => mesh % faces(e % faceIDs(EBACK)) % storage(e % faceSide(EBACK)) % unStar )
         !$acc loop vector collapse(2) private(fi, fj, w)
         do k = 0, e%Nxyz(3) ; do i = 0, e%Nxyz(1)
            call BR2_FaceIndexes(e % faceSide(EBACK), mesh % faces(e % faceIDs(EBACK)) % rotation, &
                                 mesh % faces(e % faceIDs(EBACK)) % NfRight, i, k, fi, fj)
            !$acc loop seq
            do j = 0, e%Nxyz(2)
               w = eta * NodalStorage(e % Nxyz(2)) % b(j,RIGHT) * NodalStorage(e % Nxyz(2)) % v(j,RIGHT) * e % geom % InvJacobian(i,j,k)
               U_x(1:nGradEqn,fi,fj) = U_x(1:nGradEqn,fi,fj) + w * unStar(1:nGradEqn,IX,i,k)
               U_y(1:nGradEqn,fi,fj) = U_y(1:nGradEqn,fi,fj) + w * unStar(1:nGradEqn,IY,i,k)
               U_z(1:nGradEqn,fi,fj) = U_z(1:nGradEqn,fi,fj) + w * unStar(1:nGradEqn,IZ,i,k)
            end do
         end do                 ; end do
         end associate
!
!        ------------------
!>       Zeta-contributions
!        ------------------
!
         associate(U_x => mesh % faces(e % faceIDs(EBOTTOM)) % storage(e % faceSide(EBOTTOM)) % U_x, &
                   U_y => mesh % faces(e % faceIDs(EBOTTOM)) % storage(e % faceSide(EBOTTOM)) % U_y, &
                   U_z => mesh % faces(e % faceIDs(EBOTTOM)) % storage(e % faceSide(EBOTTOM)) % U_z, &
                   unStar => mesh % faces(e % faceIDs(EBOTTOM)) % storage(e % faceSide(EBOTTOM)) % unStar )
         !$acc loop vector collapse(2) private(fi, fj, w)
         do j = 0, e%Nxyz(2) ; do i = 0, e%Nxyz(1)
            call BR2_FaceIndexes(e % faceSide(EBOTTOM), mesh % faces(e % faceIDs(EBOTTOM)) % rotation, &
                                 mesh % faces(e % faceIDs(EBOTTOM)) % NfRight, i, j, fi, fj)
            !$acc loop seq
            do k = 0, e%Nxyz(3)
               w = eta * NodalStorage(e % Nxyz(3)) % b(k,LEFT) * NodalStorage(e % Nxyz(3)) % v(k,LEFT) * e % geom % InvJacobian(i,j,k)
               U_x(1:nGradEqn,fi,fj) = U_x(1:nGradEqn,fi,fj) + w * unStar(1:nGradEqn,IX,i,j)
               U_y(1:nGradEqn,fi,fj) = U_y(1:nGradEqn,fi,fj) + w * unStar(1:nGradEqn,IY,i,j)
               U_z(1:nGradEqn,fi,fj) = U_z(1:nGradEqn,fi,fj) + w * unStar(1:nGradEqn,IZ,i,j)
            end do
         end do                 ; end do
         end associate

         associate(U_x => mesh % faces(e % faceIDs(ETOP)) % storage(e % faceSide(ETOP)) % U_x, &
                   U_y => mesh % faces(e % faceIDs(ETOP)) % storage(e % faceSide(ETOP)) % U_y, &
                   U_z => mesh % faces(e % faceIDs(ETOP)) % storage(e % faceSide(ETOP)) % U_z, &
                   unStar => mesh % faces(e % faceIDs(ETOP)) % storage(e % faceSide(ETOP)) % unStar )
         !$acc loop vector collapse(2) private(fi, fj, w)
         do j = 0, e%Nxyz(2) ; do i = 0, e%Nxyz(1)
            call BR2_FaceIndexes(e % faceSide(ETOP), mesh % faces(e % faceIDs(ETOP)) % rotation, &
                                 mesh % faces(e % faceIDs(ETOP)) % NfRight, i, j, fi, fj)
            !$acc loop seq
            do k = 0, e%Nxyz(3)
               w = eta * NodalStorage(e % Nxyz(3)) % b(k,RIGHT) * NodalStorage(e % Nxyz(3)) % v(k,RIGHT) * e % geom % InvJacobian(i,j,k)
               U_x(1:nGradEqn,fi,fj) = U_x(1:nGradEqn,fi,fj) + w * unStar(1:nGradEqn,IX,i,j)
               U_y(1:nGradEqn,fi,fj) = U_y(1:nGradEqn,fi,fj) + w * unStar(1:nGradEqn,IY,i,j)
               U_z(1:nGradEqn,fi,fj) = U_z(1:nGradEqn,fi,fj) + w * unStar(1:nGradEqn,IZ,i,j)
            end do
         end do                 ; end do
         end associate

      end subroutine BR2_ComputeGradientFaceIntegrals
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     Face node (i,j) of the node (a,b) of the element face: the inverse of leftIndexes2Right for side 2
!     Assumes a p-conforming face: the element face nodes (a,b), in 0:e % Nxyz, are also face nodes,
!     in 0:Nf (Nf = NfLeft = NfRight). BR2_CheckConformingFaces stops the run otherwise.
!     ---------------------------------------------------------------------------------------------------
      subroutine BR2_FaceIndexes(side, rotation, Nf, a, b, i, j)
         !$acc routine seq
         implicit none
         integer, intent(in)  :: side, rotation
         integer, intent(in)  :: Nf(2)      ! Face polynomial orders (NfRight)
         integer, intent(in)  :: a, b
         integer, intent(out) :: i, j

         if (side == 1) then
            i = a ; j = b
            return
         end if

         select case (rotation)
         case (0)
            i = a           ; j = b
         case (1)
            i = b           ; j = Nf(2) - a
         case (2)
            i = Nf(1) - a   ; j = Nf(2) - b
         case (3)
            i = Nf(1) - b   ; j = a
         case (4)
            i = b           ; j = a
         case (5)
            i = Nf(1) - a   ; j = b
         case (6)
            i = Nf(1) - b   ; j = Nf(2) - a
         case default       ! 7
            i = a           ; j = Nf(2) - b
         end select

      end subroutine BR2_FaceIndexes
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine BR2_GradientInterfaceSolution(self, f, nEqn, nGradEqn, gradVars)
         !$acc routine vector
!
!        ************************************************
!           The BR2 is written in strong form, since it
!           is more efficient for the interpolation to
!           boundaries of the local gradients. Hence,
!           the numerical flux is compensated with the
!           interior solution to yield the interface
!           jumps:
!              U_x += -0.5\int_{S} [[u]]\tau ds
!
!           We compute here the interface fluxes:
!              unStar = 0.5*(u(2) - u(1)) n dS = -0.5*[[u]]dS
!           with n the normal from side 1 to side 2. It
!           is the same for both sides (factor 1), and
!           it is added (BR2_ComputeGradientFaceIntegrals)
!           Note: horses3d stores the opposite sign and
!           subtracts it.
!        ************************************************
!
         use Physics  
         use ElementClass
         use FaceClass
         implicit none  
!
!        ---------
!        Arguments
!        ---------
!
         type(BassiRebay2_t),   intent(in)  :: self
         type(Face)                       :: f
         integer, intent(in)              :: nEqn, nGradEqn
         integer, intent(in)              :: gradVars
!
!        ---------------
!        Local variables
!        ---------------
!
         integer       :: i,j,eq
         real(kind=RP) :: UL(nGradEqn), UR(nGradEqn)
         real(kind=RP) :: uStar


         !$acc loop vector collapse(2) private(UL, UR, uStar)
         do j = 0, f % Nf(2)  ; do i = 0, f % Nf(1)
#ifdef MULTIPHASE
            call GradientVariables_Selector(gradVars, nEqn, nGradEqn, f % storage(1) % Q(:,i,j), UL, f % storage(1) % rho(i,j), f % storage(1) % mu(1,i,j))
            call GradientVariables_Selector(gradVars, nEqn, nGradEqn, f % storage(2) % Q(:,i,j), UR, f % storage(2) % rho(i,j), f % storage(2) % mu(1,i,j))
#else
            call GradientVariables_Selector(gradVars, nEqn, nGradEqn, f % storage(1) % Q(:,i,j), UL, 0.0_RP, 0.0_RP)
            call GradientVariables_Selector(gradVars, nEqn, nGradEqn, f % storage(2) % Q(:,i,j), UR, 0.0_RP, 0.0_RP)
#endif

            !$acc loop seq
            do eq =1, nGradEqn
               uStar = 0.5_RP * (UR(eq) - UL(eq)) * f % geom % jacobian(i,j)

               f % storage(1) % unStar(eq,IX,i,j) = uStar * f % geom % normal(IX,i,j)
               f % storage(1) % unStar(eq,IY,i,j) = uStar * f % geom % normal(IY,i,j)
               f % storage(1) % unStar(eq,IZ,i,j) = uStar * f % geom % normal(IZ,i,j)
            enddo
         end do               ; end do
      
         call Face_ProjectGradientFluxToElements(f, nGradEqn, f % storage(1) % unStar, 1,1)
         call Face_ProjectGradientFluxToElements(f, nGradEqn, f % storage(1) % unStar, 2,1)

      end subroutine BR2_GradientInterfaceSolution   

      subroutine BR2_GradientInterfaceSolutionMPI(self, f, nEqn, nGradEqn, gradVars)
         !$acc routine vector
         use Physics  
         use ElementClass
         use FaceClass
         implicit none  
!
!        ---------
!        Arguments
!        ---------
!
         type(BassiRebay2_t),   intent(in)  :: self
         type(Face)                       :: f
         integer, intent(in)              :: nEqn, nGradEqn
         integer, intent(in)              :: gradVars
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP) :: UL(nGradEqn), UR(nGradEqn)
         real(kind=RP) :: Uhat(nGradEqn)

         integer       :: i,j, maxId, Sidearray
         
         !$acc loop vector collapse(2) private(UL, UR, Uhat)
         do j = 0, f % Nf(2)  ; do i = 0, f % Nf(1)
#ifdef MULTIPHASE
            call GradientVariables_Selector(gradVars, nEqn, nGradEqn, f % storage(1) % Q(:,i,j), UL, f % storage(1) % rho(i,j), f % storage(1) % mu(1,i,j))
            call GradientVariables_Selector(gradVars, nEqn, nGradEqn, f % storage(2) % Q(:,i,j), UR, f % storage(2) % rho(i,j), f % storage(2) % mu(1,i,j))
#else
            call GradientVariables_Selector(gradVars, nEqn, nGradEqn, f % storage(1) % Q(:,i,j), UL, 0.0_RP, 0.0_RP)
            call GradientVariables_Selector(gradVars, nEqn, nGradEqn, f % storage(2) % Q(:,i,j), UR, 0.0_RP, 0.0_RP)
#endif
   
            Uhat = 0.5_RP * (UR - UL) * f % geom % jacobian(i,j)
            f % storage(1) % unStar(:,IX,i,j) = Uhat * f % geom % normal(IX,i,j)
            f % storage(1) % unStar(:,IY,i,j) = Uhat * f % geom % normal(IY,i,j)
            f % storage(1) % unStar(:,IZ,i,j) = Uhat * f % geom % normal(IZ,i,j)
         end do               ; end do

         !Code to replace maxloc that is not supported 
         maxId=MAXVAL(f % elementIDs)
         do i=1,SIZE(f % elementIDs)
             if(f % elementIDs(i)==maxId)THEN
               Sidearray=i
                 exit
             endif
         end do
         call Face_ProjectGradientFluxToElements(f, nGradEqn, f % storage(1) % unStar, Sidearray,1)
         
      end subroutine BR2_GradientInterfaceSolutionMPI   

      subroutine BR2_GradientInterfaceSolutionBoundary(f, nEqn, nGradEqn, gradVars, time)
         !$acc routine vector
         use Physics
         use FaceClass
         implicit none
         type(Face)                       :: f
         integer,    intent(in)           :: nEqn
         integer,    intent(in)           :: nGradEqn
         integer,    intent(in)           :: gradVars
         real(kind=RP)                    :: time
!
!        ---------------
!        Local variables
!        ---------------
!
         integer       :: i,j,eq
         real(kind=RP) :: Uhat
         real(kind=RP) :: UL(NGRAD), UR(NGRAD)

         !$acc loop vector collapse(2) private(UL, UR, Uhat)
         do j = 0, f % Nf(2)  ; do i = 0, f % Nf(1)
!   
!           ---------------------------------------------
!           Gradient variables of the interior and the BC
!           ---------------------------------------------
!   
#ifdef MULTIPHASE
!           The chemical potential is taken from the interior (no jump at the boundary)
            call GradientVariables_Selector(gradVars, nEqn, nGradEqn, f % storage(1) % Q(:,i,j), UL, f % storage(1) % rho(i,j), f % storage(1) % mu(1,i,j))
            call GradientVariables_Selector(gradVars, nEqn, nGradEqn, f % storage(2) % Q(:,i,j), UR, f % storage(2) % rho(i,j), f % storage(1) % mu(1,i,j))
#else
            call GradientVariables_Selector(gradVars, nEqn, nGradEqn, f % storage(1) % Q(:,i,j), UL, 0.0_RP, 0.0_RP)
            call GradientVariables_Selector(gradVars, nEqn, nGradEqn, f % storage(2) % Q(:,i,j), UR, 0.0_RP, 0.0_RP)
#endif

!           The exterior state f % storage(2) % Q was set by the boundary conditions (FlowState)
!           at the beginning of the time derivative
            !$acc loop seq
            do eq =1, nGradEqn
               Uhat = 0.5_RP * (UR(eq) - UL(eq)) * f % geom % jacobian(i,j)

               f % storage(1) % unStar(eq,1,i,j) = Uhat * f % geom % normal(1,i,j)
               f % storage(1) % unStar(eq,2,i,j) = Uhat * f % geom % normal(2,i,j)
               f % storage(1) % unStar(eq,3,i,j) = Uhat * f % geom % normal(3,i,j)
            end do
            
         end do ; end do   
         
      end subroutine BR2_GradientInterfaceSolutionBoundary
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!
! This subroutine is divided in the new version.
!
!       subroutine BR2_ComputeInnerFluxes(self, nEqn, nGradEqn, EllipticFlux, GetViscosity, e, contravariantFlux )
!          use ElementClass
!          use PhysicsStorage
!          use Physics
!          implicit none
!          class(BassiRebay2_t) ,     intent (in) :: self
!          integer,                   intent(in)  :: nEqn, nGradEqn
!          procedure(EllipticFlux_f)              :: EllipticFlux
!          procedure(GetViscosity_f)              :: GetViscosity
!          type(Element)                          :: e
!          real(kind=RP)           , intent (out) :: contravariantFlux(1:nEqn, 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3), 1:NDIM)
! !
! !        ---------------
! !        Local variables
! !        ---------------
! !
!          real(kind=RP)       :: delta
!          real(kind=RP)       :: cartesianFlux(1:nEqn, 1:NDIM)
!          real(kind=RP)       :: mu(0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3))
!          real(kind=RP)       :: beta(0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3))
!          real(kind=RP)       :: kappa(0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3))
!          integer             :: i, j, k

! #if (!defined(CAHNHILLIARD))

! #if defined(NAVIERSTOKES) && (!(SPALARTALMARAS))
!          mu = e % storage % mu_ns(1,:,:,:)
!          kappa = e % storage % mu_ns(2,:,:,:)
!          beta  = 0.0_RP

! #elif defined(NAVIERSTOKES) && (SPALARTALMARAS)
!          mu    = e % storage % mu_ns(1,:,:,:)
!          kappa = e % storage % mu_ns(2,:,:,:)
!          beta  = e % storage % mu_ns(3,:,:,:)
! #elif defined(INCNS)
!          do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
!             call GetViscosity(e % storage % Q(INSRHO,i,j,k), mu(i,j,k))      
!          end do                ; end do                ; end do

!          kappa = 0.0_RP
!          beta  = 0.0_RP
! #endif

! #else /* !(defined(CAHNHILLIARD) */ 

! #if defined(NAVIERSTOKES)
!          do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
!             call GetViscosity(e % storage % c(1,i,j,k), mu(i,j,k))      
!          end do                ; end do                ; end do
!          kappa = 1.0_RP / ( thermodynamics % gammaMinus1 * &
!                                POW2( dimensionless % Mach) * dimensionless % Pr ) * mu

!          beta  = 0.0_RP
! #elif defined(INCNS)
!          do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
!             call GetViscosity(e % storage % c(1,i,j,k), mu(i,j,k))      
!          end do                ; end do                ; end do

!          kappa = 0.0_RP
!          beta  = 0.0_RP
! #endif
! #endif


!          do k = 0, e%Nxyz(3)   ; do j = 0, e%Nxyz(2) ; do i = 0, e%Nxyz(1)
!             call EllipticFlux(nEqn, nGradEqn, e % storage % Q(:,i,j,k), e % storage % U_x(:,i,j,k), &
!                               e % storage % U_y(:,i,j,k), e % storage % U_z(:,i,j,k), mu(i,j,k), beta(i,j,k), kappa(i,j,k), cartesianFlux )

!             contravariantFlux(:,i,j,k,IX) =     cartesianFlux(:,IX) * e % geom % jGradXi(IX,i,j,k)  &
!                                              +  cartesianFlux(:,IY) * e % geom % jGradXi(IY,i,j,k)  &
!                                              +  cartesianFlux(:,IZ) * e % geom % jGradXi(IZ,i,j,k)


!             contravariantFlux(:,i,j,k,IY) =     cartesianFlux(:,IX) * e % geom % jGradEta(IX,i,j,k)  &
!                                              +  cartesianFlux(:,IY) * e % geom % jGradEta(IY,i,j,k)  &
!                                              +  cartesianFlux(:,IZ) * e % geom % jGradEta(IZ,i,j,k)


!             contravariantFlux(:,i,j,k,IZ) =     cartesianFlux(:,IX) * e % geom % jGradZeta(IX,i,j,k)  &
!                                              +  cartesianFlux(:,IY) * e % geom % jGradZeta(IY,i,j,k)  &
!                                              +  cartesianFlux(:,IZ) * e % geom % jGradZeta(IZ,i,j,k)

!          end do               ; end do            ; end do

!       end subroutine BR2_ComputeInnerFluxes

      subroutine BR2_RiemannSolver ( self , nEqn, nGradEqn, EllipticFlux, f, QLeft , QRight , U_xLeft , U_yLeft , U_zLeft , U_xRight , U_yRight , U_zRight , &
                                           mu_left, mu_right, nHat , dWall, &
#ifdef MULTIPHASE
sigma, & 
#endif
flux )
         use SMConstants
         use PhysicsStorage
         use Physics
         use FaceClass
         implicit none
         class(BassiRebay2_t)            :: self
         integer,       intent(in)       :: nEqn
         integer,       intent(in)       :: nGradEqn
         procedure(EllipticFlux_f)       :: EllipticFlux
         class(Face),   intent(in)       :: f
         real(kind=RP), intent(in)       :: QLeft(nEqn)
         real(kind=RP), intent(in)       :: QRight(nEqn)
         real(kind=RP), intent(in)       :: U_xLeft(nGradEqn)
         real(kind=RP), intent(in)       :: U_yLeft(nGradEqn)
         real(kind=RP), intent(in)       :: U_zLeft(nGradEqn)
         real(kind=RP), intent(in)       :: U_xRight(nGradEqn)
         real(kind=RP), intent(in)       :: U_yRight(nGradEqn)
         real(kind=RP), intent(in)       :: U_zRight(nGradEqn)
         real(kind=RP), intent(in)       :: mu_left(3)
         real(kind=RP), intent(in)       :: mu_right(3)
         real(kind=RP), intent(in)       :: nHat(NDIM)
         real(kind=RP), intent(in)       :: dWall
#ifdef MULTIPHASE
         real(kind=RP), intent(in)       :: sigma(nEqn)
#endif
         real(kind=RP), intent(out)      :: flux(nEqn)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: Q(nEqn) , U_x(nGradEqn) , U_y(nGradEqn) , U_z(nGradEqn)
         real(kind=RP)     :: flux_vec(nEqn,NDIM), fL(nEqn,NDIM), fR(nEqn,NDIM)
         real(kind=RP)     :: sigma0

         call EllipticFlux(nEqn, nGradEqn, QLeft, U_xLeft, U_yLeft, U_zLeft, mu_left(1), mu_left(2), mu_left(3), fL)
         call EllipticFlux(nEqn, nGradEqn, QRight, U_xRight, U_yRight, U_zRight, mu_right(1), mu_right(2), mu_right(3), fR)

         flux_vec = 0.5_RP * (fL + fR)

         flux = flux_vec(:,IX) * nHat(IX) + flux_vec(:,IY) * nHat(IY) + flux_vec(:,IZ) * nHat(IZ) 

#ifdef MULTIPHASE
         sigma0 = 0.5_RP * self % sigma * (maxval(f % Nf))*(maxval(f % Nf)+1) / f % geom % h
         flux = flux - sigma0 * sigma * (QLeft-QRight)
#endif

      end subroutine BR2_RiemannSolver
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     -----------------------------------------------------------------------------
!     Jacobians of the BR2 viscous face flux, F* = 1/2 (Fv(q⁺,∇q⁺) + Fv(q⁻,∇q⁻))·n,
!     with respect to the face values of q and ∇q of each side (as IP, without the
!     penalty term):
!     -> f % storage(side) % dFv_dGradQF(:,:,:,i,j): dF*/d∇q (Cartesian ∇q components)
!     -> f % storage(side) % dFStar_dqF (:,:,i,j)  : the viscous part is subtracted
!     The dependence of the face gradients on the jump of q (eta * r_f([[q]])) is added
!     in the analytical Jacobian (AnalyticalJacobian: AddBR2FaceLiftingJacobian)
!     -----------------------------------------------------------------------------
#if defined(NAVIERSTOKES) && !(SPALARTALMARAS)
      subroutine BR2_RiemannSolver_Jacobians( self, f)
         use FaceClass
         use Utilities, only: dot_product
         use Physics
         use PhysicsStorage
         implicit none
         !--------------------------------------------
         class(BassiRebay2_t), intent(in)    :: self
         type(Face)          , intent(inout) :: f
         !--------------------------------------------
         real(kind=RP), dimension(NCONS,NCONS,NDIM,NDIM) :: df_dgradq   ! Cartesian Jacobian tensor
         real(kind=RP), dimension(NCONS,NCONS,NDIM)      :: dfdq_
         integer :: i, j, n, m, side
         !--------------------------------------------

         do side = 1, 2
            do j = 0, f % Nf(2) ; do i = 0, f % Nf(1)
               associate( Q             => f % storage(side) % Q  (:,i,j)          , &
                          U_x           => f % storage(side) % U_x(:,i,j)          , &
                          U_y           => f % storage(side) % U_y(:,i,j)          , &
                          U_z           => f % storage(side) % U_z(:,i,j)          , &
                          nHat          => f % geom % normal(:,i,j)                , &
                          dFStar_dq     => f % storage(side) % dFStar_dqF(:,:,i,j) , &
                          dF_dGradQ_out => f % storage(side) % dFv_dGradQF(:,:,:,i,j) )

               call ViscousJacobian(Q, U_x, U_y, U_z, df_dgradq, dfdq_)

               dF_dGradQ_out = 0._RP
               do m = 1, NDIM ; do n = 1, NDIM
                  dF_dGradQ_out(:,:,n) = dF_dGradQ_out(:,:,n) + df_dgradq(:,:,n,m) * nHat(m)
               end do          ; end do

!              Multiply by 1/2 (average) and the surface jacobian
               dF_dGradQ_out = dF_dGradQ_out * 0.5_RP * f % geom % jacobian(i,j)
               dFStar_dq     = dFStar_dq - 0.5_RP * f % geom % jacobian(i,j) * dot_product( dfdq_, nHat )
               end associate
            end do              ; end do
         end do

      end subroutine BR2_RiemannSolver_Jacobians
#endif
end module EllipticBR2
