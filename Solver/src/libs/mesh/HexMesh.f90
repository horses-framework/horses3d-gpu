#include "Includes.h"
MODULE HexMeshClass
      use Utilities                       , only: toLower, almostEqual, AlmostEqualRelax
      use SMConstants
      USE MeshTypes
      USE NodeClass
      USE ElementClass
      USE FaceClass
      use FacePatchClass
      USE TransfiniteMapClass
      use SharedBCModule
      use ElementConnectivityDefinitions
      use ZoneClass                       , only: Zone_t, ConstructZones, ReassignZones
      use PhysicsStorage
      use NodalStorageClass
      use MPI_Process_Info
      use MPI_Face_Class
      use FluidData
      use StorageClass
      use FileReadingUtilities            , only: RemovePath, getFileName
      use FTValueDictionaryClass          , only: FTValueDictionary
      use SolutionFile
      !use BoundaryConditions,               only: BCs
      use IntegerDataLinkedList           , only: IntegerDataLinkedList_t
      use PartitionedMeshClass            , only: mpi_partition
      use IBMClass
      use VariableConversion
#if defined(NAVIERSTOKES)
      use WallDistance
#endif
#ifdef _HAS_MPI_
      use mpi
#endif
      IMPLICIT NONE

      private
      public      HexMesh
      public      Neighbor_t, NUM_OF_NEIGHBORS

      public      GetOriginalNumberOfFaces
      public      ConstructFaces, ConstructPeriodicFaces
      public      DeletePeriodicMinusFaces, GetElementsFaceIDs
      public      no_of_stats_variables, no_of_reynolds_variables, no_of_favre_variables, no_of_sgs_variables
      public      HexMesh_ProlongSolToFaces, HexMesh_ProlongGradientsToFaces
      public      HexMesh_UpdateMPIFacesSolution, HexMesh_UpdateMPIFacesGradients
      public      HexMesh_GatherMPIFacesSolution, HexMesh_GatherMPIFacesGradients
      public      HexMesh_ComputeLocalGradient
!
!
!     -----------------------------------------------------------------------
!     Uniform-grid spatial index for fast point-in-element queries.
!     Built once (lazy) the first time FindPointWithCoords is called without
!     a hint that succeeds.  Each cell stores a list of element IDs whose
!     linearised bounding box overlaps it; a probe query only visits the
!     ~3×3×3 = 27 cells surrounding the probe instead of all N_elem.
!     -----------------------------------------------------------------------
!
      type :: MeshSGCell_t
         integer              :: n   = 0
         integer, allocatable :: eID(:)
      end type MeshSGCell_t

      type :: MeshSpatialGrid_t
         logical :: built = .false.
         integer :: ncx, ncy, ncz
         real(kind=RP) :: xmin(3), dx(3)
         type(MeshSGCell_t), allocatable :: cells(:,:,:)
!        Per-element rejection box used before Newton solves (see HexMesh_BuildSpatialGrid)
         real(kind=RP), allocatable :: boxLo(:,:), boxHi(:,:)
      end type MeshSpatialGrid_t

!     ---------------
!     Mesh definition
!     ---------------
!
      type HexMesh
         integer                                   :: numberOfFaces
         integer                                   :: nodeType
         integer                                   :: no_of_elements
         integer                                   :: no_of_allElements
         integer                                   :: no_of_faces
         integer                                   :: dt_restriction = DT_FIXED     ! Time step restriction of last step (DT_FIXED -initial value-, DT_DIFF or DT_CONV)
         integer      , dimension(:), allocatable  :: Nx, Ny, Nz
         integer                                   :: NDOF
         integer,                     allocatable  :: faces_interior(:)
         integer,                     allocatable  :: faces_mpi(:)
         integer,                     allocatable  :: faces_boundary(:)
         integer,                     allocatable  :: elements_sequential(:)
         integer,                     allocatable  :: elements_mpi(:)
         integer, allocatable                      :: HOPRnodeIDs(:)
         character(len=LINE_LENGTH)                :: meshFileName
         type(SolutionStorage_t)                   :: storage              ! Here the solution and its derivative are stored
#if defined(NAVIERSTOKES) && defined(_OPENACC)
!        Contiguous device storage. Element fields are views of these arrays on the GPU.
         integer, allocatable                       :: nodeOffset(:)
         real(kind=RP), allocatable                 :: volumeQ(:,:), volumeQDot(:,:), volumeGrad(:,:,:)
         real(kind=RP), allocatable                 :: volumeMu(:,:), volumeJa(:,:,:), volumeFlux(:,:)
         real(kind=RP), allocatable                 :: volumeG(:,:), volumeSource(:,:), volumeInvJac(:)
#endif
         type(Node)   , dimension(:), allocatable  :: nodes
         type(Face)   , dimension(:), allocatable  :: faces
         type(Element), dimension(:), allocatable  :: elements
         type(MPI_FacesSet_t)                      :: MPIfaces
         type(IBM_type)                            :: IBM
         type(Zone_t), dimension(:), allocatable   :: zones
         type(MeshSpatialGrid_t)                   :: sgrid
         logical                                   :: child       = .FALSE.         ! Is this a (multigrid) child mesh? default .FALSE.
         logical                                   :: meshIs2D    = .FALSE.         ! Is this a 2D mesh? default .FALSE.
         integer                                   :: dir2D       = 0               ! If it is in fact a 2D mesh, dir 2D stores the global direction IX, IY or IZ
         integer                                   :: dir2D_ctrl  = 0               ! dir2D as in the control file
         logical                                   :: anisotropic = .FALSE.         ! Is the mesh composed by elements with anisotropic polynomial orders? default false
         logical                                   :: uniformOrder = .FALSE.       ! Same order in each direction across all local elements
         logical                                   :: ignoreBCnonConformities = .FALSE.
         integer,                     allocatable  :: HO_Elements(:)           !List of elements with polynomial order greater than 1
         integer,                     allocatable  :: LO_Elements(:)           !List of elements with polynomial order less or equal than 1
         integer,                     allocatable  :: HO_FacesInterior(:)      !List of interior faces with polynomial order greater than 1
         integer,                     allocatable  :: HO_FacesBoundary(:)      !List of boundary faces with polynomial order greater than 1
         integer,                     allocatable  :: HO_ElementsMPI(:)        !List of MPI elements with polynomial order greater than 1
         integer,                     allocatable  :: HO_ElementsSequential(:) !List of sequential elements with polynomial order greater than 1
         contains
            procedure :: destruct                      => HexMesh_Destruct
            procedure :: Describe                      => HexMesh_Describe
            procedure :: DescribePartition             => DescribeMeshPartition
            procedure :: AllocateStorage               => HexMesh_AllocateStorage
            procedure :: CreateDeviceData              => HexMesh_CreateDeviceData
            procedure :: ExitDeviceData                => HexMesh_ExitDeviceData
            procedure :: UpdateHostData                => HexMesh_UpdateHostData
            procedure :: UpdateDeviceSolution          => HexMesh_UpdateDeviceSolution
            procedure :: UpdateFacesHostData           => HexMesh_UpdateFacesHostData
            procedure :: UpdateHostStatistics          => HexMesh_UpdateHostStatistics
            procedure :: ConstructZones                => HexMesh_ConstructZones
            procedure :: DefineAsBoundaryFaces         => HexMesh_DefineAsBoundaryFaces
            procedure :: CheckIfMeshIs2D               => HexMesh_CheckIfMeshIs2D
            procedure :: CorrectOrderFor2DMesh         => HexMesh_CorrectOrderFor2DMesh
            procedure :: SetConnectivitiesAndLinkFaces => HexMesh_SetConnectivitiesAndLinkFaces
            procedure :: UpdateFacesWithPartition      => HexMesh_UpdateFacesWithPartition
            procedure :: ConstructGeometry             => HexMesh_ConstructGeometry
            procedure :: ProlongSolutionToFaces        => HexMesh_ProlongSolutionToFaces
            !procedure :: ProlongGradientsToFaces       => HexMesh_ProlongGradientsToFaces
            procedure :: PrepareForIO                  => HexMesh_PrepareForIO
            procedure :: Export                        => HexMesh_Export
            procedure :: ExportOrders                  => HexMesh_ExportOrders
            procedure :: ExportBoundaryMesh            => HexMesh_ExportBoundaryMesh
            procedure :: SaveSolution                  => HexMesh_SaveSolution
            procedure :: SaveLambVector                => HexMesh_SaveLambVector
            procedure :: findElementsInsideCube        => HexMesh_findElementsInsideCube
            procedure :: pAdapt                        => HexMesh_pAdapt
            procedure :: pAdapt_MPI                    => HexMesh_pAdapt_MPI
            procedure :: UpdateHOArrays                => HexMesh_UpdateHOArrays
#if defined(NAVIERSTOKES) || defined(INCNS)
            procedure :: SaveStatistics                => HexMesh_SaveStatistics
            procedure :: ResetStatistics               => HexMesh_ResetStatistics
#endif
            procedure :: LoadSolution                  => HexMesh_LoadSolution
            procedure :: LoadSolutionForRestart        => HexMesh_LoadSolutionForRestart
            procedure :: WriteCoordFile
#if defined(ACOUSTIC)
            procedure :: SetUniformBaseFlow            => HexMesh_SetUniformBaseFlow
            ! procedure :: LoadBaseFlowSolution          => HexMesh_LoadBaseFlowSolution
            procedure :: ProlongBaseSolutionToFaces    => HexMesh_ProlongBaseSolutionToFaces
            procedure :: UpdateMPIFacesBaseSolution    => HexMesh_UpdateMPIFacesBaseSolution
            procedure :: GatherMPIFacesBaseSolution    => HexMesh_GatherMPIFacesBaseSolution
#endif
            procedure :: UpdateMPIFacesPolynomial      => HexMesh_UpdateMPIFacesPolynomial
            !procedure :: UpdateMPIFacesSolution        => HexMesh_UpdateMPIFacesSolution
            !procedure :: UpdateMPIFacesGradients       => HexMesh_UpdateMPIFacesGradients
            procedure :: UpdateMPIFacesAviscflux       => HexMesh_UpdateMPIFacesAviscflux
            !procedure :: GatherMPIFacesSolution        => HexMesh_GatherMPIFacesSolution
            !procedure :: GatherMPIFacesGradients       => HexMesh_GatherMPIFacesGradients
            procedure :: GatherMPIFacesAviscFlux       => HexMesh_GatherMPIFacesAviscFlux
            procedure :: FindPointWithCoords           => HexMesh_FindPointWithCoords
            procedure :: FindPointWithCoordsInNeighbors=> HexMesh_FindPointWithCoordsInNeighbors
            procedure :: BuildSpatialGrid              => HexMesh_BuildSpatialGrid
            procedure :: ComputeWallDistances          => HexMesh_ComputeWallDistances
            procedure :: ConformingOnZone              => HexMesh_ConformingOnZone
            procedure :: SetStorageToEqn               => HexMesh_SetStorageToEqn
#if defined(INCNS) && defined(CAHNHILLIARD)
            procedure :: ConvertDensityToPhaseFIeld    => HexMesh_ConvertDensityToPhaseField
            procedure :: ConvertPhaseFieldToDensity    => HexMesh_ConvertPhaseFieldToDensity
#endif
            !procedure :: ConvertGradientVariables      => HexMesh_ConvertGradientVariables
            procedure :: copy                          => HexMesh_Assign
            generic   :: assignment(=)                 => copy
      end type HexMesh

      integer, parameter :: NUM_OF_NEIGHBORS = 6 ! Hardcoded: Hexahedral conforming meshes
      integer            :: no_of_stats_variables
      integer            :: no_of_reynolds_variables = 0
      integer            :: no_of_favre_variables    = 0
      integer            :: no_of_sgs_variables      = 0   ! LES SGS block: <rho k_sgs>, <mu_sgs>

      TYPE Neighbor_t         ! added to introduce colored computation of numerical Jacobian (is this the best place to define this type??) - only usable for conforming meshes
         INTEGER :: elmnt(NUM_OF_NEIGHBORS+1) ! "7" hardcoded for 3D hexahedrals in conforming meshes (the last one is itself)... This definition must change if the code is expected to be more general
      END TYPE Neighbor_t
!
      abstract interface
      pure subroutine HyperbolicFlux0D_f(Q, F, rho_)
         !$acc routine seq
         use SMConstants
         use PhysicsStorage
         implicit none
         real(kind=RP), intent(in)           :: Q(1:NCONS     )
         real(kind=RP), intent(out)          :: F(1:NCONS, 1:NDIM)
         real(kind=RP), intent(in), optional :: rho_
      end subroutine HyperbolicFlux0D_f
   end interface
!     ========
      CONTAINS
!     ========
!
!     -----------
!     Destructors
!     -----------
!
!////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE HexMesh_Destruct( self )
         IMPLICIT NONE
         CLASS(HexMesh) :: self
         integer :: fID
         
         safedeallocate (self % Nx)
         safedeallocate (self % Ny)
         safedeallocate (self % Nz)
!
!        -----
!        Nodes
!        -----
!
         call self % nodes % destruct
         DEALLOCATE( self % nodes )
         safedeallocate (self % HOPRnodeIDs)
!
!        --------
!        Elements
!        --------
!
         call self % elements % destruct
         DEALLOCATE( self % elements )
!
!        -----
!        Faces
!        -----
!
         do fID=1, size(self % faces)
            call self % faces(fID) % Destruct
         end do
         DEALLOCATE( self % faces )
!
!        -----
!        Zones
!        -----
!
         if (allocated(self % zones)) DEALLOCATE( self % zones )
!
!        ----------------
!        Solution storage
!        ----------------
!
         call self % storage % destruct

         safedeallocate(self % elements_sequential)
         safedeallocate(self % elements_mpi)
         safedeallocate(self % faces_interior)
         safedeallocate(self % faces_mpi)
         safedeallocate(self % faces_boundary)

         safedeallocate(self % HO_Elements)
         safedeallocate(self % LO_Elements)
         safedeallocate(self % HO_FacesInterior)
         safedeallocate(self % HO_FacesBoundary)
         safedeallocate(self % HO_ElementsMPI)
         safedeallocate(self % HO_ElementsSequential)
!
!        ---------
!        MPI faces
!        ---------
!
         call DestructMPIFaces(self % MPIfaces)
!
!        ----------------
!        IBM storage
!        ----------------
!
         if( self% IBM% active ) then
            if( self% child ) then
               call self% IBM% destruct( .true. )
            else
               call self% IBM% destruct( .false. )
            end if
         end if
         
      END SUBROUTINE HexMesh_Destruct
!
!     -------------
!     Print methods
!     -------------
!
!////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE PrintMesh( self )
      IMPLICIT NONE
      TYPE(HexMesh) :: self
      INTEGER ::  k

      PRINT *, "Nodes..."
      DO k = 1, SIZE(self % nodes)
         CALL PrintNode( self % nodes(k), k )
      END DO
      PRINT *, "Elements..."
      DO k = 1, SIZE(self % elements)
         CALL PrintElement( self % elements(k), k )
      END DO
      PRINT *, "Faces..."
      DO k = 1, SIZE(self % faces)
         CALL  self % faces(k) % Print
      END DO

      END SUBROUTINE PrintMesh
!
!////////////////////////////////////////////////////////////////////////
!
      integer function GetOriginalNumberOfFaces(self)
         USE FTMultiIndexTableClass
         USE FTValueClass

         IMPLICIT NONE
         TYPE(HexMesh) :: self

         INTEGER                 :: eID, faceNumber
         INTEGER                 :: faceID
         INTEGER                 :: nodeIDs(8), faceNodeIDs(4), j

         CLASS(FTMultiIndexTable), POINTER  :: table
         CLASS(FTObject), POINTER :: obj
         CLASS(FTValue) , POINTER :: v

         ALLOCATE(table)
         CALL table % initWithSize( SIZE( self % nodes) )

         GetOriginalNumberOfFaces = 0
         DO eID = 1, SIZE( self % elements )

            nodeIDs = self % elements(eID) % nodeIDs
            DO faceNumber = 1, 6
               DO j = 1, 4
                  faceNodeIDs(j) = nodeIDs(localFaceNode(j,faceNumber))
               END DO

               IF (.not. table % containsKeys(faceNodeIDs) )     THEN
                  GetOriginalNumberOfFaces = GetOriginalNumberOfFaces + 1

                  ALLOCATE(v)
                  CALL v % initWithValue(GetOriginalNumberOfFaces)
                  obj => v
                  CALL table % addObjectForKeys(obj,faceNodeIDs)
                  CALL release(v)
               END IF
            END DO
         END DO

         CALL release(table)

      end function GetOriginalNumberOfFaces

      SUBROUTINE ConstructFaces( self, success )
!
!     -------------------------------------------------------------
!     Go through the elements and find the unique faces in the mesh
!     -------------------------------------------------------------
!
         use IntegerArrayLinkedListTable
         IMPLICIT NONE
         TYPE(HexMesh) :: self
         LOGICAL       :: success

         INTEGER                 :: eID, faceNumber
         INTEGER                 :: faceID
         INTEGER                 :: nodeIDs(8), faceNodeIDs(4), j
         type(Table_t)           :: table

         table = Table_t(size(self % nodes))

         self % numberOfFaces = 0
         DO eID = 1, SIZE( self % elements )

            nodeIDs = self % elements(eID) % nodeIDs
            DO faceNumber = 1, 6
               DO j = 1, 4
                  faceNodeIDs(j) = nodeIDs(localFaceNode(j,faceNumber))
               END DO

               faceID = table % ContainsEntry(faceNodeIDs)
               IF ( faceID .ne. 0 )     THEN
!
!                 --------------------------------------------------------------
!                 Add this element to the slave side of the face associated with
!                 these nodes.
!                 --------------------------------------------------------------
!
                  self % faces(faceID) % elementIDs(2)  = eID
                  self % faces(faceID) % elementSide(2) = faceNumber
                  self % faces(faceID) % FaceType       = HMESH_INTERIOR
                  self % faces(faceID) % rotation       = faceRotation(masterNodeIDs = self % faces(faceID) % nodeIDs, &
                                                                       slaveNodeIDs  = faceNodeIDs                      )
               ELSE
!
!                 ------------------
!                 Construct new face
!                 ------------------
!
                  self % numberOfFaces = self % numberOfFaces + 1

                  IF(self % numberOfFaces > SIZE(self % faces))     THEN

                     call table % Destruct
                     PRINT *, "Too many faces for # of elements:", self % numberOfFaces, " vs ", SIZE(self % faces)
                     success = .FALSE.
                     RETURN
                  END IF

                  CALL self % faces(self % numberOfFaces) % Construct(ID  = self % numberOfFaces, &
                                                                      nodeIDs = faceNodeIDs, &
                                                                      elementID = eID,       &
                                                                      side = faceNumber)

                  self % faces(self % numberOfFaces) % boundaryName = &
                           self % elements(eID) % boundaryName(faceNumber)
!
!                 ----------------------------------------------
!                 Mark which face is associated with these nodes
!                 ----------------------------------------------
!
                  call table % AddEntry(faceNodeIDs)
               END IF
            END DO

         END DO

         call table % Destruct

      END SUBROUTINE ConstructFaces

      subroutine GetElementsFaceIDs(self)
         implicit none
         type(HexMesh), intent(inout)  :: self
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: fID, eL, eR, e, side

         do fID = 1, size(self % faces)
            select case (self % faces(fID) % faceType)
            case (HMESH_INTERIOR)
               eL = self % faces(fID) % elementIDs(1)
               eR = self % faces(fID) % elementIDs(2)

               self % elements(eL) % faceIDs(self % faces(fID) % elementSide(1)) = fID
               self % elements(eR) % faceIDs(self % faces(fID) % elementSide(2)) = fID
               self % elements(eL) % faceSide(self % faces(fID) % elementSide(1)) = 1
               self % elements(eR) % faceSide(self % faces(fID) % elementSide(2)) = 2

            case (HMESH_BOUNDARY)
               eL = self % faces(fID) % elementIDs(1)
               self % elements(eL) % faceIDs(self % faces(fID) % elementSide(1)) = fID
               self % elements(eL) % faceSide(self % faces(fID) % elementSide(1)) = 1

            case (HMESH_MPI)
               side = maxloc(self % faces(fID) % elementIDs, 1)

               e = self % faces(fID) % elementIDs(side)
               self % elements(e) % faceIDs(self % faces(fID) % elementSide(side)) = fID
               self % elements(e) % faceSide(self % faces(fID) % elementSide(side)) = side
               self % elements(e) % hasSharedFaces = .true.

            case (HMESH_UNDEFINED)
               eL = self % faces(fID) % elementIDs(1)
               self % elements(eL) % faceIDs(self % faces(fID) % elementSide(1)) = fID
               self % elements(eL) % faceSide(self % faces(fID) % elementSide(1)) = 1

            end select
         end do

      end subroutine GetElementsFaceIDs
!
!////////////////////////////////////////////////////////////////////////
!
!
!---------------------------------------------------------------------
!! Element faces can be rotated with respect to each other. Orientation
!! gives the relative orientation of the master (1) face to the
!! slave (2) face . In this routine,
!! orientation is measured in 90 degree increments:
!!                   rotation angle = orientation*pi/2
!!
!! As an example, faceRotation = 1 <=> rotating master by 90 deg.
!
      INTEGER pure FUNCTION faceRotation(masterNodeIDs, slaveNodeIDs)
         IMPLICIT NONE
         INTEGER, DIMENSION(4), intent(in) :: masterNodeIDs, slaveNodeIDs !< Node IDs
!
!        ---------------
!        Local variables
!        ---------------
!
         integer, dimension(4), parameter :: NEXTNODE = (/2,3,4,1/)
         INTEGER :: j
!
!        Rotate until both first nodes match (each j corresponds to a 90deg rotation)
!        -----------------------------------
         DO j = 1, 4
            IF(masterNodeIDs(1) == slaveNodeIDs(j)) EXIT
         END DO
!
!        Check whether the orientation is same or opposite
!        -------------------------------------------------
         if ( masterNodeIDS(2) == slaveNodeIDs(NEXTNODE(j)) ) then
            faceRotation = j - 1
         else
            faceRotation = j + 3
         end if

      END FUNCTION faceRotation
!
!////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE ConstructPeriodicFaces(self, useRelaxTol)
      USE Physics
      IMPLICIT NONE
!
!-------------------------------------------------------------------
! This subroutine looks for periodic boundary conditions. If they
! are found, periodic+ face is set as an interior face. The slave
! face is the periodic- face and will be deleted in the following
! step.
!-------------------------------------------------------------------
!
!
!--------------------
! External variables
!--------------------
!
      TYPE(HexMesh)              :: self
      LOGICAL, intent(in)        :: useRelaxTol

!
!--------------------
! Local variables
!--------------------
!
!
      REAL(KIND=RP)              :: x1(NDIM), x2(NDIM), edge_length(4), min_edge_length
      LOGICAL                    :: master_matched(4), slave_matched(4), success, found
      INTEGER                    :: coord, slaveNodeIDs(4), localCoord

      INTEGER                    :: i,j,k,l
      integer                    :: zIDplus, zIDMinus, iFace, jFace
      character(len=LINE_LENGTH) :: associatedBname
      real(kind=RP)              :: printAngle       ! Magnitude of the rotary angle, for the summary
      integer                    :: ierr
!
      printAngle = 0.0_RP
!
!     --------------------------------------------
!     Loop to find faces with the label "periodic"
!     --------------------------------------------
!
!     -----------------------------
!     Loop zones with BC "periodic"
!     -----------------------------
!

      do zIDPlus = 1, size(self % zones)
!
!        Cycle if the zone is not periodic
!        ---------------------------------
         !if ( trim(BCs(zIDPlus) % bc % bcType) .ne. "periodic") cycle 
         if (self % zones(zIDPlus) % zoneBCName .ne.  "periodic") cycle 
!
!        Cycle if the zone has already marked to be deleted
!        --------------------------------------------------
         if ( self % zones(zIDPlus) % toBeDeleted ) cycle
!
!        Reset the coordinate (changes when changing zones)
!        --------------------------------------------------
         coord = 0
         if (rotationParams % periodicEnabled) coord = RotationAxisIndex()
!
!        Get the marker of the associated zone
!        -------------------------------------
         found = .false.
         do zIDMinus = 1, size(self % zones)
            !call BCs(zIDPlus) % bc % GetPeriodicPair(associatedBname)
            associatedBname = self % zones(zIDPlus) % assocPeriodZone
            if ( trim(associatedBname) .eq. trim(self % zones(zIDMinus) % Name) ) then
               found = .true.
               self % zones(zIDMinus) % toBeDeleted = .true.
               exit
            end if
         end do

         if ( .not. found ) then
            print*, 'coupled boundary "',trim(associatedBname),' for boundary "',trim(self % zones(zIDPlus) % Name),'" not found.'
            errorMessage(STD_OUT)
            error stop
         end if
!
!        Loop faces in the periodic+ zone
!        --------------------------------
ploop:   do iFace = 1, self % zones(zIDPlus) % no_of_faces
!
!           Get the face ID
!           ---------------
            i = self % zones(zIDPlus) % faces(iFace)
!
!           Consider only HMESH_UNDEFINED faces
!           -----------------------------------
            if ( (self % faces(i) % faceType .ne. HMESH_UNDEFINED)) cycle ploop
!
!           Loop faces in the periodic- zone
!           --------------------------------
mloop:      do jFace = 1, self % zones(zIDMinus) % no_of_faces
!
!              Get the face ID
!              ---------------
               j = self % zones(zIDMinus) % faces(jFace)
!
!              Consider only HMESH_UNDEFINED faces
!              -----------------------------------
               if ( (self % faces(j) % faceType .ne. HMESH_UNDEFINED)) cycle mloop
!
!              ----------------------------------------------------------------------------------------
!              The index i is a periodic+ face
!              The index j is a periodic- face
!              We are looking for couples of periodic+ and periodic- faces where 2 of the 3 coordinates
!              in all the corners are shared. The non-shared coordinate has to be always the same one.
!              ---------------------------------------------------------------------------------------
!
               master_matched(:)   = .FALSE.     ! True if the master corner finds a partner
               slave_matched(:)    = .FALSE.     ! True if the slave corner finds a partner

               ! compute minimum edge length to make matching tolerance relative to element size. Assumes that the periodic
               ! coordinate of all the nodes not vary significativelly compared to the other two coordinates.
               if (useRelaxTol) then
                   edge_length(1)=NORM2(self % nodes(self % faces(i) % nodeIDs(1)) % x - self % nodes(self % faces(i) % nodeIDs(2)) % x)
                   edge_length(2)=NORM2(self % nodes(self % faces(i) % nodeIDs(2)) % x - self % nodes(self % faces(i) % nodeIDs(3)) % x)
                   edge_length(3)=NORM2(self % nodes(self % faces(i) % nodeIDs(3)) % x - self % nodes(self % faces(i) % nodeIDs(4)) % x)
                   edge_length(4)=NORM2(self % nodes(self % faces(i) % nodeIDs(4)) % x - self % nodes(self % faces(i) % nodeIDs(1)) % x)
                   min_edge_length=minval(edge_length)
               end if

               if ( coord .eq. 0 ) then
!
!                 Check all coordinates
!                 ---------------------
                  do localCoord = 1, 3
                     master_matched = .false.
                     slave_matched = .false.
mastercoord:         DO k = 1, 4
                        x1 = self%nodes(self%faces(i)%nodeIDs(k))%x
slavecoord:             DO l = 1, 4
                           IF (.NOT.slave_matched(l)) THEN
                              x2 = self%nodes(self%faces(j)%nodeIDs(l))%x
                              IF (useRelaxTol) THEN
                                  CALL CompareTwoNodesRelax(x1, x2, master_matched(k), localCoord, min_edge_length)
                              ELSE
                                  CALL CompareTwoNodes(x1, x2, master_matched(k), localCoord)
                              END IF
                              IF (master_matched(k)) THEN
                                 slave_matched(l) = .TRUE.
                                 EXIT  slavecoord
                              ENDIF
                           ENDIF
                        ENDDO    slavecoord
                        IF (.NOT.master_matched(k)) EXIT mastercoord
                     ENDDO mastercoord

                     if ( all(master_matched) ) exit
                  end do

               else
!
!                 Check only the shared coordinates
!                 ---------------------------------
                  DO k = 1, 4
                     x1 = self%nodes(self%faces(i)%nodeIDs(k))%x
                     DO l = 1, 4
                        IF (.NOT.slave_matched(l)) THEN
                           x2 = self%nodes(self%faces(j)%nodeIDs(l))%x
                           IF (rotationParams % periodicEnabled) THEN
                               IF (useRelaxTol) THEN
                                  CALL CompareTwoNodesRevolRelax(x1, x2, master_matched(k), coord, rotationParams % center, min_edge_length)
                               ELSE
                                  CALL CompareTwoNodesRevol(x1, x2, master_matched(k), coord, rotationParams % center)
                               END IF
                           ELSE
                               IF (useRelaxTol) THEN
                                  CALL CompareTwoNodesRelax(x1, x2, master_matched(k), coord, min_edge_length)
                               ELSE
                                  CALL CompareTwoNodes(x1, x2, master_matched(k), coord)
                               END IF
                           END IF
                           IF (master_matched(k)) THEN
                              slave_matched(l) = .TRUE.
                              EXIT
                           ENDIF
                        ENDIF
                     ENDDO
                     IF (.NOT.master_matched(k)) EXIT
                  ENDDO

               end if

               IF ( all(master_matched) ) THEN
                  if ( coord .eq. 0 ) coord = localCoord
                  self % faces(i) % boundaryName   = emptyBCName
                  self % faces(i) % elementIDs(2)  = self % faces(j) % elementIDs(1)
                  self % faces(i) % elementSide(2) = self % faces(j) % elementSide(1)
                  self % faces(i) % FaceType       = HMESH_INTERIOR
                  if (rotationParams % periodicEnabled) then
!                    Angle that rotates face i (kept, side 1) onto face j (side 2), from the face centroids:
!                    each pair keeps its own sign, and a centroid is never on the rotation axis
                     x1 = 0.0_RP
                     x2 = 0.0_RP
                     do k = 1, 4
                        x1 = x1 + 0.25_RP * self % nodes(self % faces(i) % nodeIDs(k)) % x
                        x2 = x2 + 0.25_RP * self % nodes(self % faces(j) % nodeIDs(k)) % x
                     end do
                     self % faces(i) % rotaryAngle = SectorAngle(x1, x2)
                     printAngle = abs(self % faces(i) % rotaryAngle)
                  end if
                  self % elements(self % faces(i) % elementIDs(1)) % boundaryName(self % faces(i) % elementSide(1)) = emptyBCName
                  self % elements(self % faces(i) % elementIDs(2)) % boundaryName(self % faces(i) % elementSide(2)) = emptyBCName
!
!                 To obtain the face rotation, we traduce the right element node IDs to the left
!                 ------------------------------------------------------------------------------
                  do k = 1, 4
                     x1 = self % nodes ( self % faces(i) % nodeIDs(k)) % x
                     do l = 1, 4
                        x2 = self % nodes ( self % faces(j) % nodeIDs(l) ) % x
                        IF (rotationParams % periodicEnabled) THEN
                            IF (useRelaxTol) THEN
                               CALL CompareTwoNodesRevolRelax(x1, x2, success, coord, rotationParams % center, min_edge_length)
                            ELSE
                               CALL CompareTwoNodesRevol(x1, x2, success, coord, rotationParams % center)
                            END IF
                        ELSE
                            IF (useRelaxTol) THEN
                               CALL CompareTwoNodesRelax(x1, x2, success, coord, min_edge_length)
                            ELSE
                               CALL CompareTwoNodes(x1, x2, success, coord)
                            END IF
                        END IF
                        if ( success ) then
                           slaveNodeIDs(l) = self % faces(i) % nodeIDs(k)
                        end if
                     end do
                  end do
                  self % faces(i) % rotation = faceRotation(self % faces(i) % nodeIDs, &
                                                            slaveNodeIDs)
                  cycle ploop

               ENDIF
            end do   mloop ! periodic- faces
!
!           If the code arrives here, the periodic+ face was not able to find a partner
!           ---------------------------------------------------------------------------
            print*, "When constructing periodic boundary conditions,"
            write(STD_OUT,'(A,I0,A,I0,A,I0)') "Face ",i," in zone ",zIDPlus, &
                  " was not able to find a partner. Element: ", self % faces(i) % elementIDs(1)
            errorMessage(STD_OUT)
            error stop

            end do   ploop    ! periodic+ faces
         end do               ! periodic+ zones

         if ( MPI_Process % isRoot .and. useRelaxTol) print *, "Success: when matching all periodic boundary conditions with relaxed comparison"
         if ( MPI_Process % isRoot .and. rotationParams % periodicEnabled) then
            write(STD_OUT,'(A,3(ES10.3,A),I0)') "Success: revolution periodic matching with center [", &
                                                 rotationParams % center(1), ", ", &
                                                 rotationParams % center(2), ", ", &
                                                 rotationParams % center(3), "] and axis ", coord
            if (printAngle > 0.0_RP) then
               write(STD_OUT,'(A,F8.3,A)') "         Periodic sector angle: ", &
                                            printAngle * 180.0_RP / PI, " degrees"
            end if
         end if

      END SUBROUTINE ConstructPeriodicFaces
!
!////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE CompareTwoNodes(x1, x2, success, coord)
      IMPLICIT NONE
!
!-------------------------------------------------------------------
! Comparison of two nodes. If two of the three coordinates are the
! same, there is success. If there is success, the coordinate which
! is not the same is saved. If the initial value of coord is not 0,
! only that coordinate is checked.
!-------------------------------------------------------------------
!
!
!     --------------------
!     External variables
!     --------------------
!
      REAL(KIND=RP) :: x1(3)
      REAL(KIND=RP) :: x2(3)
      LOGICAL       :: success
      INTEGER       :: coord
!
!     --------------------
!     Local variables
!     --------------------
!
      INTEGER :: i
      INTEGER :: counter

      counter = 0

      IF (coord == 0) THEN

         DO i = 1,3
            IF ( AlmostEqual( x1(i), x2(i) ) ) THEN
               counter = counter + 1
            ELSE
               coord = i
            ENDIF
         ENDDO

         IF (counter.ge.2) THEN
            success = .TRUE.
         ELSE
            success = .FALSE.
         ENDIF

      ELSE

         DO i = 1,3
            IF (i /= coord) THEN
               IF ( AlmostEqual( x1(i), x2(i) ) ) THEN
                  counter = counter + 1
               ENDIF
            ENDIF
         ENDDO

         IF (counter.ge.2) THEN
            success = .TRUE.
         ELSE
            success = .FALSE.
         ENDIF

      ENDIF


      END SUBROUTINE CompareTwoNodes
!
!////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE CompareTwoNodesRelax(x1, x2, success, coord, min_edge_length)
      IMPLICIT NONE
!
!-------------------------------------------------------------------
! Similar to CompareTwoNodes, but the comparison of the two nodes
! is done relaxed by the minimum edge length
!-------------------------------------------------------------------
!     --------------------
!     External variables
!     --------------------
!
      REAL(KIND=RP) :: x1(3)
      REAL(KIND=RP) :: x2(3)
      REAL(KIND=RP) :: min_edge_length
      LOGICAL       :: success
      INTEGER       :: coord
!
!     --------------------
!     Local variables
!     --------------------
!
      INTEGER :: i
      INTEGER :: counter

      counter = 0

      IF (coord == 0) THEN

         DO i = 1,3
            IF ( AlmostEqualRelax( x1(i), x2(i) , min_edge_length ) ) THEN
               counter = counter + 1
            ELSE
               coord = i
            ENDIF
         ENDDO

         IF (counter.ge.2) THEN
            success = .TRUE.
         ELSE
            success = .FALSE.
         ENDIF

      ELSE

         DO i = 1,3
            IF (i /= coord) THEN
               IF ( AlmostEqualRelax( x1(i), x2(i) , min_edge_length ) ) THEN
                  counter = counter + 1
               ENDIF
            ENDIF
         ENDDO

         IF (counter.ge.2) THEN
            success = .TRUE.
         ELSE
            success = .FALSE.
         ENDIF

      ENDIF

      END SUBROUTINE CompareTwoNodesRelax
!
!////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE DeletePeriodicminusfaces(self)
      use MPI_Face_Class
      IMPLICIT NONE
!
!-------------------------------------------------------------------
! This subroutine looks for periodic boundary conditions. If they
! are found, periodic+ face is set as an interior face. The slave
! face is the periodic- face and will be deleted in the following
! step.
!-------------------------------------------------------------------
!
!
!     --------------------
!     External variables
!     --------------------
!
      TYPE(HexMesh) :: self
!
!     --------------------
!     Local variables
!     --------------------
!
      TYPE(Face),ALLOCATABLE  :: dummy_faces(:)
      INTEGER                 :: i, domain
      INTEGER                 :: iFace, numberOfFaces
      character(len=LINE_LENGTH)    :: bName
      integer                 :: newFaceID(self % numberOfFaces)
!
!     This first loop marks which faces will not be deleted
!     -----------------------------------------------------
      newFaceID = -1
      iFace = 0
      ALLOCATE( dummy_faces(self % numberOfFaces) )
      DO i = 1, self%numberOfFaces
         if ( self % faces(i) % faceType .ne. HMESH_UNDEFINED ) then
            iFace = iFace + 1
            dummy_faces(iFace) = self%faces(i)
            dummy_faces(iFace) % ID = iFace
            newFaceID(i) = iFace
         elseif (.not. self % zones(self % faces(i) % zone) % toBeDeleted) then
            iFace = iFace + 1
            dummy_faces(iFace) = self%faces(i)
            dummy_faces(iFace) % ID = iFace
            newFaceID(i) = iFace
         ENDIF
      ENDDO

      numberOfFaces = iFace

      DEALLOCATE(self%faces)
      ALLOCATE(self%faces(numberOfFaces))

      self%numberOfFaces = numberOfFaces

      DO i = 1, self%numberOfFaces
         self%faces(i) = dummy_faces(i)
      ENDDO
!
!     Update MPI face IDs
!     -------------------
      if ( (MPI_Process % doMPIAction) .and. self % MPIfaces % Constructed ) then
         do domain = 1, MPI_Process % nProcs
            do iFace = 1, self % MPIfaces % faces(domain) % no_of_faces
               self % MPIfaces % faces(domain) % faceIDs(iFace) = newFaceID(self % MPIfaces % faces(domain) % faceIDs(iFace))
            end do
         end do
      end if
!
!     Reassign zones
!     -----------------
      CALL ReassignZones(self % faces, self % zones)

      END SUBROUTINE DeletePeriodicminusfaces
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine HexMesh_ProlongSolutionToFaces(self, nEqn, HO_Elements)
         implicit none
         class(HexMesh),    intent(inout) :: self
         integer,           intent(in)    :: nEqn
         logical, optional, intent(in)    :: HO_Elements
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: fIDs(6)
         integer  :: eID, i
         logical :: HOElements

         if (present(HO_Elements)) then
            HOElements = HO_Elements
         else
            HOElements = .false.
         end if

         if (HOElements) then
!$omp do schedule(runtime) private(eID, fIDs)
            do i = 1, size(self % HO_Elements)
               eID = self % HO_Elements(i)
               fIDs = self % elements(eID) % faceIDs
            !   call self % elements(eID) % ProlongSolutionToFaces(nEqn, &
            !                                                      self % faces(fIDs(1)),&
            !                                                      self % faces(fIDs(2)),&
            !                                                      self % faces(fIDs(3)),&
            !                                                      self % faces(fIDs(4)),&
            !                                                      self % faces(fIDs(5)),&
            !                                                      self % faces(fIDs(6)) )
            end do
!$omp end do
         else
!$omp do schedule(runtime) private(fIDs)
            do eID = 1, size(self % elements)
               fIDs = self % elements(eID) % faceIDs
            !   call self % elements(eID) % ProlongSolutionToFaces(nEqn, &
            !                                                      self % faces(fIDs(1)),&
            !                                                      self % faces(fIDs(2)),&
            !                                                      self % faces(fIDs(3)),&
            !                                                      self % faces(fIDs(4)),&
            !                                                      self % faces(fIDs(5)),&
            !                                                      self % faces(fIDs(6)) )
            end do
!$omp end do
         end if
      end subroutine HexMesh_ProlongSolutionToFaces

      subroutine HexMesh_ProlongSolToFaces(self, nEqn)
         implicit none
         type(HexMesh),   intent(inout)  :: self
         integer,          intent(in)     :: nEqn
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: eID, fID, fids(6)

         select case ( self %nodeType )
         case(1) !Gauss

!$omp do schedule(runtime)
!$acc parallel loop gang collapse(2) present(self) num_gangs(size(self % elements)) vector_length(32) async(1)
         do eID = 1, size(self % elements)
            do fID = 1, 6
            call HexElement_ProlongSolToFaces(self % elements(eID), nEqn, self % faces(self % elements(eID) % faceIDs(fID)), fID)                        
         end do ; end do
!$acc end parallel loop
!$omp end do

         case(2) !Gauss-Lobatto

!$omp do schedule(runtime)
#if defined(_OPENACC) && defined(NAVIERSTOKES)
!$acc parallel loop gang collapse(2) vector_length(32) present(self) async(1)
#else
!$acc parallel loop gang collapse(2) present(self) num_gangs(size(self % elements)) vector_length(32) async(1)  
#endif
         do eID = 1, size(self % elements)
            do fID = 1, 6
#if defined(_OPENACC) && defined(NAVIERSTOKES)
               call CopyLobattoFace(self % elements(eID), self % faces(self % elements(eID) % faceIDs(fID)), fID, nEqn, .false.)
#else
            call HexElement_ProlongSolToFaces_GL(self % elements(eID), nEqn, self % faces(self % elements(eID) % faceIDs(fID)), fID)                        
#endif
         end do ; end do
!$acc end parallel loop
!$omp end do

         end select

      end subroutine HexMesh_ProlongSolToFaces
!
!////////////////////////////////////////////////////////////////////////
!
#if defined(_OPENACC) && defined(NAVIERSTOKES)
      subroutine CopyLobattoFace(e, f, localFace, nEqn, gradients)
         !$acc routine vector
         type(Element), intent(in) :: e
         type(Face), intent(inout) :: f
         integer, intent(in) :: localFace, nEqn
         logical, intent(in) :: gradients
         integer :: side, nx, ny, i, j, eq, u, v, x, y, z

         side = e % faceSide(localFace)
         nx = merge(f % NfLeft(1), f % NfRight(1), side == 1)
         ny = merge(f % NfLeft(2), f % NfRight(2), side == 1)
         !$acc loop vector collapse(3) private(u,v,x,y,z)
         do j = 0, ny ; do i = 0, nx ; do eq = 1, nEqn
            u = i
            v = j
            if (side == 2 .and. f % rotation /= 0) then
               call leftIndexes2Right(i, j, nx, ny, f % rotation, u, v)
            end if
            select case (localFace)
            case (EFRONT, EBACK)
               x = u
               y = merge(0, e % Nxyz(2), localFace == EFRONT)
               z = v
            case (EBOTTOM, ETOP)
               x = u
               y = v
               z = merge(0, e % Nxyz(3), localFace == EBOTTOM)
            case (ELEFT, ERIGHT)
               x = merge(0, e % Nxyz(1), localFace == ELEFT)
               y = u
               z = v
            end select

            ! A 2D MPI face can retain order one along a collapsed element axis.
            x = min(x, e % Nxyz(1))
            y = min(y, e % Nxyz(2))
            z = min(z, e % Nxyz(3))

            if (gradients) then
               f % storage(side) % U_x(eq,i,j)   = e % storage % U_x(eq,x,y,z)
               f % storage(side) % U_y(eq,i,j)   = e % storage % U_y(eq,x,y,z)
               f % storage(side) % U_z(eq,i,j)   = e % storage % U_z(eq,x,y,z)
            else
               f % storage(side) % Q(eq,i,j) = e % storage % Q(eq,x,y,z)
            end if
         end do ; end do ; end do
      end subroutine CopyLobattoFace
#endif

      subroutine HexMesh_ProlongGradientsToFaces(self, size_element_list, element_list, nGradEqn)
         implicit none
         type(HexMesh),   intent(inout)   :: self
         integer,          intent(in)     :: nGradEqn
         integer,          intent(in)     :: size_element_list
         integer,          intent(in)     :: element_list(size_element_list)
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: iEl, eID, fID, fIDs(6), i, j, k, eq

         select case ( self %nodeType )
         case(1) !Gauss

!$acc parallel loop gang num_gangs(size_element_list) collapse(2) present(self, element_list) private(fIDs) async(1)
!$omp do schedule(runtime) private(eID)
         do iEl = 1, size_element_list
            do fid = 1,6
               eID = element_list(iEl)
               fIDs = self % elements(eID) % faceIDs
               call HexElement_ProlongGradientsToFaces(self % elements(eID), nGradEqn, &
                                                       self % faces(fIDs(fid)), &
                                                       self % elements(eID) % storage % U_x,fid, 1)

               call HexElement_ProlongGradientsToFaces(self % elements(eID), nGradEqn, &
                                                       self % faces(fIDs(fid)), &
                                                       self % elements(eID) % storage % U_y,fid, 2)

               call HexElement_ProlongGradientsToFaces(self % elements(eID), nGradEqn, &
                                                       self % faces(fIDs(fid)), &
                                                       self % elements(eID) % storage % U_z,fid, 3)
         end do ; enddo 
!$acc end parallel loop
!$omp end do

         case(2) !Gauss-Lobatto
#if defined(_OPENACC) && defined(NAVIERSTOKES)
!$omp do schedule(runtime) private(eID)
         !$acc parallel loop gang collapse(2) vector_length(32) present(self,element_list) async(1)
         do iEl = 1, size_element_list
            do fID = 1, 6
               eID = element_list(iEl)
               call CopyLobattoFace(self % elements(eID), self % faces(self % elements(eID) % faceIDs(fID)), fID, nGradEqn, .true.)
            end do
         end do
         !$acc end parallel loop
!$omp end do
#else

!$omp do schedule(runtime)
!$acc parallel loop gang collapse(2) num_gangs(size(self % elements)) vector_length(32) present(self,element_list) async(1)
         do iEl = 1, size_element_list
            do fID = 1, 6
               eID = element_list(iEl)
               call HexElement_ProlongGradientsToFaces_GL(self % elements(eID), nGradEqn, &
                                                          self % faces(self % elements(eID) % faceIDs(fID)), &
                                                          self % elements(eID) % storage % U_x, fID,1)                        
         end do ; end do
!$acc end parallel loop
!$omp end do

!$omp do schedule(runtime)
!$acc parallel loop gang collapse(2) num_gangs(size(self % elements)) vector_length(32) present(self,element_list) async(1) 
         do iEl = 1, size_element_list
            do fID = 1, 6
               eID = element_list(iEl)
               call HexElement_ProlongGradientsToFaces_GL(self % elements(eID), nGradEqn, &
                                                          self % faces(self % elements(eID) % faceIDs(fID)), &
                                                          self % elements(eID) % storage % U_y, fID,2)                        
         end do ; end do
!$acc end parallel loop
!$omp end do
         
!$omp do schedule(runtime)
!$acc parallel loop gang collapse(2) num_gangs(size(self % elements)) vector_length(32) present(self,element_list) async(1) 
         do iEl = 1, size_element_list
            do fID = 1, 6
               eID = element_list(iEl)
               call HexElement_ProlongGradientsToFaces_GL(self % elements(eID), nGradEqn, &
                                                          self % faces(self % elements(eID) % faceIDs(fID)), &
                                                          self % elements(eID) % storage % U_z, fID,3)                        
         end do ; end do
!$acc end parallel loop
!$omp end do
#endif
         end select

      end subroutine HexMesh_ProlongGradientsToFaces
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     ------------------------------------------------------------------------------------
!     HexMesh_UpdateMPIFacesPolynomial:
!        Send the face polynomial orders to the duplicate faces in the neighbor partitions
!        The information sent per face is:
!              [fNxi, fNeta, eNxi, eNeta, eNzeta, eGlobID],
!        where:
!           fNxi:    Polynomial order 1 for neighbor face
!           fNeta:   Polynomial order 2 for neighbor face
!           eNxi:    Polynomial order 1 for neighbor element
!           eNeta:   Polynomial order 2 for neighbor element
!           eNzeta:  Polynomial order 3 for neighbor element
!           eGlobID: Global ID of neighbor element
!     ------------------------------------------------------------------------------------
      subroutine HexMesh_UpdateMPIFacesPolynomial(self)
         use MPI_Face_Class
         implicit none
         !-arguments----------------------------------------------------------
         class(HexMesh)         :: self
#ifdef _HAS_MPI_
         !-local-variables----------------------------------------------------
         integer            :: mpifID, fID, thisSide, domain
         integer            :: i, j, counter
         integer            :: eIDmax
         !--------------------------------------------------------------------

         if ( .not. MPI_Process % doMPIAction ) return
!
!        ***************************
!        Perform the receive request
!        ***************************
!
         do domain = 1, MPI_Process % nProcs
            call self % MPIfaces % faces(domain) % RecvN(domain)
         end do
!
!        *************
!        Send solution
!        *************
!
         do domain = 1, MPI_Process % nProcs
!
!           ---------------
!           Gather solution
!           ---------------
!
            counter = 1
            if ( self % MPIfaces % faces(domain) % no_of_faces .eq. 0 ) cycle
            do mpifID = 1, self % MPIfaces % faces(domain) % no_of_faces
               fID = self % MPIfaces % faces(domain) % faceIDs(mpifID)
               thisSide = self % MPIfaces % faces(domain) % elementSide(mpifID)
               eIDmax = maxval(self % faces(fID) % elementIDs)   ! plain integer: nvfortran 26.3 ICEs on the expression inside the associate (MPI builds)
               associate( f => self % faces(fID))
               associate( e => self % elements(eIDmax) )


               self % MPIfaces % faces(domain) % Nsend(counter:counter+1  ) = e % Nxyz(axisMap(:,f % elementSide(thisSide)))
               self % MPIfaces % faces(domain) % Nsend(counter+2:counter+4) = e % Nxyz
               self % MPIfaces % faces(domain) % Nsend(counter+5)           = e % globID

               counter = counter + 6

               end associate
               end associate
            end do
!
!           -------------
!           Send solution
!           -------------
!
            call self % MPIfaces % faces(domain) % SendN(domain)
         end do
#endif
      end subroutine HexMesh_UpdateMPIFacesPolynomial
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine HexMesh_UpdateMPIFacesSolution(self, nEqn)
         use MPI_Face_Class
         implicit none
         type(HexMesh), intent(inout)  :: self
         integer,       intent(in)     :: nEqn
#ifdef _HAS_MPI_
!
!        ---------------
!        Local variables
!        ---------------
!
         integer            :: mpifID, fID, thisSide, domain
         integer            :: i, j, linear_idx, offset
         integer  :: ierr, dummyreq

         if ( .not. MPI_Process % doMPIAction ) return
!
!        ***************************
!        Perform the receive request
!        ***************************
!
!
!        *************
!        Send solution
!        *************
!
         do domain = 1, MPI_Process % nProcs
!
!           ---------------
!           Gather solution
!           ---------------
!
            if ( self % MPIfaces % faces(domain) % no_of_faces .eq. 0 ) cycle
!           Wait until the neighbour has received the previous Qsend before refilling it
            call mpi_wait(self % MPIfaces % faces(domain) % Qsend_req, MPI_STATUS_IGNORE, ierr)
            !$acc parallel loop gang present(self) copyin(nEqn) private(fID,thisSide,offset) wait(1)
            do mpifID = 1, self % MPIfaces % faces(domain) % no_of_faces
               fID = self % MPIfaces % faces(domain) % faceIDs(mpifID)
               thisSide = self % MPIfaces % faces(domain) % elementSide(mpifID)
               offset = nEqn * self % MPIfaces % faces(domain) % faceOffset(mpifID)
               !$acc loop vector collapse(2)
               do j = 0, self % faces(fID) % Nf(2)  ; do i = 0, self % faces(fID) % Nf(1)
                  linear_idx = offset + (j * (self % faces(fID) % Nf(1) + 1) + i) * nEqn + 1
                  self % MPIfaces % faces(domain) % Qsend(linear_idx:linear_idx+nEqn-1) = self % faces(fID) % storage(thisSide) % Q(1:nEqn,i,j)
               end do               ; end do
            end do
            !$acc end parallel loop

!
!           -------------
!           Send solution
!           -------------
!
            call self % MPIfaces % faces(domain) % RecvQ(domain, nEqn)
            call self % MPIfaces % faces(domain) % SendQ(domain, nEqn)

         end do

#endif
      end subroutine HexMesh_UpdateMPIFacesSolution

      subroutine HexMesh_UpdateMPIFacesGradients(self, nEqn)
         use MPI_Face_Class
         implicit none
         type(HexMesh), intent(inout)  :: self
         integer, intent(in) :: nEqn
#ifdef _HAS_MPI_
!
!        ---------------
!        Local variables
!        ---------------
!
         integer            :: mpifID, fID, thisSide, domain
         integer            :: i, j, offset, linear_idx_x, linear_idx_y, linear_idx_z, faceSize
         integer, parameter :: otherSide(2) = (/2,1/)
         integer  :: ierr, dummyreq

         if ( .not. MPI_Process % doMPIAction ) return
!
!        ***************************
!        Perform the receive request
!        ***************************
!
!
!        ***************
!        Gather gradients
!        ***************
!
         do domain = 1, MPI_Process % nProcs
            if ( self % MPIfaces % faces(domain) % no_of_faces .eq. 0 ) cycle
!           Wait until the neighbour has received the previous U_xyzsend before refilling it
            call mpi_wait(self % MPIfaces % faces(domain) % gradQsend_req, MPI_STATUS_IGNORE, ierr)
            !$acc parallel loop gang present(self) copyin(nEqn) wait(1)
            do mpifID = 1, self % MPIfaces % faces(domain) % no_of_faces
               fID = self % MPIfaces % faces(domain) % faceIDs(mpifID)
               thisSide = self % MPIfaces % faces(domain) % elementSide(mpifID)
               offset = NDIM * nEqn * self % MPIfaces % faces(domain) % faceOffset(mpifID)
               faceSize = (self % faces(fID) % Nf(2) + 1) * (self % faces(fID) % Nf(1) + 1) * nEqn  ! Total size of the face data block

               !$acc loop vector collapse(2)
               do j = 0, self % faces(fID) % Nf(2)  ; do i = 0, self % faces(fID) % Nf(1)      
                  linear_idx_x = offset + (j * (self % faces(fID) % Nf(1) + 1) + i) * nEqn + 1
                  self % MPIfaces % faces(domain) % U_xyzsend(linear_idx_x:linear_idx_x+nEqn-1) = self % faces(fID) % storage(thisSide) % U_x(1:nEqn,i,j)
               end do               ; end do

               !$acc loop vector collapse(2)
               do j = 0, self % faces(fID) % Nf(2)  ; do i = 0, self % faces(fID) % Nf(1)
                  linear_idx_y = offset + faceSize + (j * (self % faces(fID) % Nf(1) + 1) + i) * nEqn + 1
                  self % MPIfaces % faces(domain) % U_xyzsend(linear_idx_y:linear_idx_y+nEqn-1) = self % faces(fID) % storage(thisSide) % U_y(1:nEqn,i,j)
               end do               ; end do

               !$acc loop vector collapse(2)
               do j = 0, self % faces(fID) % Nf(2)  ; do i = 0, self % faces(fID) % Nf(1)
                  linear_idx_z = offset + 2 * faceSize + (j * (self % faces(fID) % Nf(1) + 1) + i) * nEqn + 1
                  self % MPIfaces % faces(domain) % U_xyzsend(linear_idx_z:linear_idx_z+nEqn-1) = self % faces(fID) % storage(thisSide) % U_z(1:nEqn,i,j)
               end do               ; end do
            end do
            !$acc end parallel loop

            call self % MPIfaces % faces(domain) % RecvU_xyz(domain, nEqn)
            call self % MPIfaces % faces(domain) % SendU_xyz(domain, nEqn)
         end do

#endif
      end subroutine HexMesh_UpdateMPIFacesGradients
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine HexMesh_UpdateMPIFacesAviscFlux(self, nEqn)
         use MPI_Face_Class
         implicit none
         class(HexMesh)         :: self
         integer,    intent(in) :: nEqn
#ifdef _HAS_MPI_
!
!        ---------------
!        Local variables
!        ---------------
!
         integer            :: mpifID, fID, thisSide, domain
         integer            :: i, j, counter
         integer            :: ierr
         integer, parameter :: otherSide(2) = (/2,1/)

         if ( .not. MPI_Process % doMPIAction ) return
!
!        ***************************
!        Perform the receive request
!        ***************************
!
         do domain = 1, MPI_Process % nProcs
            call self % MPIfaces % faces(domain) % RecvAviscFlux(domain, nEqn)
         end do
!
!        The send buffer is packed on the host: wait for SC_ProlongAviscFluxToFaces
!        (queue 1) and copy each MPI face's local side back, one update per face below.
!        HexMesh_UpdateMPIFacesGradients packs on the device; the AV could do the same.
         !$acc wait(1)
!
!        ***********
!        Send H flux
!        ***********
!
         do domain = 1, MPI_Process % nProcs
!
!           ---------------
!           Gather solution
!           ---------------
!
            counter = 1
            if ( self % MPIfaces % faces(domain) % no_of_faces .eq. 0 ) cycle
!           Wait until the neighbour has received the previous AviscFluxSend before refilling it
            call mpi_wait(self % MPIfaces % faces(domain) % AviscFluxSend_req, MPI_STATUS_IGNORE, ierr)

            do mpifID = 1, self % MPIfaces % faces(domain) % no_of_faces
               fID = self % MPIfaces % faces(domain) % faceIDs(mpifID)
               thisSide = self % MPIfaces % faces(domain) % elementSide(mpifID)
               !$acc update self(self % faces(fID) % storage(thisSide) % AviscFlux)
               associate(f => self % faces(fID))
               do j = 0, f % Nf(2)  ; do i = 0, f % Nf(1)
                  self % MPIfaces % faces(domain) % AviscFluxSend(counter:counter+nEqn-1) = &
                     f % storage(thisSide) % AviscFlux(:,i,j)
                  counter = counter + nEqn
               end do               ; end do
               end associate
            end do
!
!           -------------
!           Send solution
!           -------------
!
            call self % MPIfaces % faces(domain) % SendAviscFlux(domain, nEqn)
         end do
#endif
      end subroutine HexMesh_UpdateMPIFacesAviscFlux
!
!////////////////////////////////////////////////////////////////////////
!
#if defined(ACOUSTIC)
      subroutine HexMesh_UpdateMPIFacesBaseSolution(self, nEqn)
         use MPI_Face_Class
         implicit none
         class(HexMesh)         :: self
         integer,    intent(in) :: nEqn
#ifdef _HAS_MPI_
!
!        ---------------
!        Local variables
!        ---------------
!
         integer            :: mpifID, fID, thisSide, domain
         integer            :: i, j, counter
         integer            :: ierr
         integer, parameter :: otherSide(2) = (/2,1/)

         if ( .not. MPI_Process % doMPIAction ) return
!
!        ***************************
!        Perform the receive request
!        ***************************
!
         do domain = 1, MPI_Process % nProcs
            call self % MPIfaces % faces(domain) % RecvQ(domain, nEqn)
         end do
!
!        *************
!        Send solution
!        *************
!
         do domain = 1, MPI_Process % nProcs
!
!           ---------------
!           Gather solution
!           ---------------
!
            counter = 1
            if ( self % MPIfaces % faces(domain) % no_of_faces .eq. 0 ) cycle
!           Qsend is shared with the solution exchange: wait before refilling it
            call mpi_wait(self % MPIfaces % faces(domain) % Qsend_req, MPI_STATUS_IGNORE, ierr)

            do mpifID = 1, self % MPIfaces % faces(domain) % no_of_faces
               fID = self % MPIfaces % faces(domain) % faceIDs(mpifID)
               thisSide = self % MPIfaces % faces(domain) % elementSide(mpifID)
               associate(f => self % faces(fID))
               do j = 0, f % Nf(2)  ; do i = 0, f % Nf(1)
                  self % MPIfaces % faces(domain) % Qsend(counter:counter+nEqn-1) = f % storage(thisSide) % Qbase(:,i,j)
                  counter = counter + nEqn
               end do               ; end do
               end associate
            end do
!
!           -------------
!           Send solution
!           -------------
!
            call self % MPIfaces % faces(domain) % SendQ(domain, nEqn)
         end do
#endif
      end subroutine HexMesh_UpdateMPIFacesBaseSolution
#endif
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine HexMesh_GatherMPIFacesSolution(self, nEqn)
         implicit none
         type(HexMesh), intent(inout)  :: self
         integer, intent(in) :: nEqn
#ifdef _HAS_MPI_
!
!        ---------------
!        Local variables
!        ---------------
!
         integer            :: mpifID, fID, thisSide, domain
         integer            :: i, j, linear_idx, offset
         integer, parameter :: otherSide(2) = (/2,1/)

         if ( .not. MPI_Process % doMPIAction ) return
!
!        ***************
!        Gather solution
!        ***************
!
         do domain = 1, MPI_Process % nProcs
!
!           **************************************
!           Wait until messages have been received
!           **************************************
!
            if ( self % MPIfaces % faces(domain) % no_of_faces .eq. 0 ) cycle
            call self % MPIfaces % faces(domain) % WaitForSolution

            !$acc parallel loop gang present(self) copyin(nEqn)
            do mpifID = 1, self % MPIfaces % faces(domain) % no_of_faces
               fID = self % MPIfaces % faces(domain) % faceIDs(mpifID)
               thisSide = self % MPIfaces % faces(domain) % elementSide(mpifID)
               offset = nEqn * self % MPIfaces % faces(domain) % faceOffset(mpifID)
               !$acc loop vector collapse(2)
               do j = 0, self % faces(fID) % Nf(2)  ; do i = 0, self % faces(fID) % Nf(1)
                  linear_idx = offset + (j * (self % faces(fID) % Nf(1) + 1) + i) * nEqn + 1
                  self % faces(fID) % storage(otherSide(thisSide)) % Q(1:nEqn,i,j) = self % MPIfaces % faces(domain) % Qrecv(linear_idx:linear_idx+nEqn-1)
               end do               ; end do
            end do
            !$acc end parallel loop
         end do
#endif
      end subroutine HexMesh_GatherMPIFacesSolution

      subroutine HexMesh_GatherMPIFacesGradients(self, nEqn)
         implicit none
         type(HexMesh), intent(inout)  :: self
         integer, intent(in)           :: nEqn
#ifdef _HAS_MPI_
!
!        ---------------
!        Local variables
!        ---------------
!
         integer            :: mpifID, fID, thisSide, domain
         integer            :: i, j, offset, linear_idx_x, linear_idx_y, linear_idx_z, faceSize
         integer, parameter :: otherSide(2) = (/2,1/)

         if ( .not. MPI_Process % doMPIAction ) return
!
!        ***************
!        Gather solution
!        ***************
!

         do domain = 1, MPI_Process % nProcs

            if ( self % MPIfaces % faces(domain) % no_of_faces .eq. 0 ) cycle
!
!           **************************************
!           Wait until messages have been received
!           **************************************
!
            call self % MPIfaces % faces(domain) % WaitForGradients
         end do

         do domain = 1, MPI_Process % nProcs

            if ( self % MPIfaces % faces(domain) % no_of_faces .eq. 0 ) cycle

!
!           **************************************
!           Wait until messages have been received
!           **************************************
!
!            call self % MPIfaces % faces(domain) % WaitForGradients

            !$acc parallel loop gang present(self)
            do mpifID = 1, self % MPIfaces % faces(domain) % no_of_faces
               fID = self % MPIfaces % faces(domain) % faceIDs(mpifID)
               thisSide = self % MPIfaces % faces(domain) % elementSide(mpifID)
               offset = NDIM * nEqn * self % MPIfaces % faces(domain) % faceOffset(mpifID)
               faceSize = (self % faces(fID) % Nf(2) + 1) * (self % faces(fID) % Nf(1) + 1) * nEqn  ! Total size of the face data block

               !$acc loop vector collapse(2)
               do j = 0, self % faces(fID) % Nf(2)  ; do i = 0, self % faces(fID) % Nf(1)
                  linear_idx_x = offset + (j * (self % faces(fID) % Nf(1) + 1) + i) * nEqn + 1
                  self % faces(fID) % storage(otherSide(thisSide)) % U_x(1:nEqn,i,j) = self % MPIfaces % faces(domain) % U_xyzrecv(linear_idx_x:linear_idx_x+nEqn-1)
               end do               ; end do
               !$acc loop vector collapse(2)
               do j = 0, self % faces(fID) % Nf(2)  ; do i = 0, self % faces(fID) % Nf(1)
                  linear_idx_y = offset + faceSize + (j * (self % faces(fID) % Nf(1) + 1) + i) * nEqn + 1
                  self % faces(fID) % storage(otherSide(thisSide)) % U_y(1:nEqn,i,j) = self % MPIfaces % faces(domain) % U_xyzrecv(linear_idx_y:linear_idx_y+nEqn-1)
               end do               ; end do
               !$acc loop vector collapse(2)
               do j = 0, self % faces(fID) % Nf(2)  ; do i = 0, self % faces(fID) % Nf(1)
                  linear_idx_z = offset + 2 * faceSize + (j * (self % faces(fID) % Nf(1) + 1) + i) * nEqn + 1
                  self % faces(fID) % storage(otherSide(thisSide)) % U_z(1:nEqn,i,j) = self % MPIfaces % faces(domain) % U_xyzrecv(linear_idx_z:linear_idx_z+nEqn-1)
               end do               ; end do
            end do
            !$acc end parallel loop
         end do
#endif
      end subroutine HexMesh_GatherMPIFacesGradients
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine HexMesh_GatherMPIFacesAviscflux(self, nEqn)
         implicit none
         class(HexMesh)      :: self
         integer, intent(in) :: nEqn
#ifdef _HAS_MPI_
!
!        ---------------
!        Local variables
!        ---------------
!
         integer            :: mpifID, fID, thisSide, domain
         integer            :: i, j, counter
         integer, parameter :: otherSide(2) = [2, 1]

         if ( .not. MPI_Process % doMPIAction ) return
!
!        ***************
!        Gather solution
!        ***************
!
         do domain = 1, MPI_Process % nProcs
            
            if ( self % MPIfaces % faces(domain) % no_of_faces .eq. 0 ) cycle

!
!           **************************************
!           Wait until messages have been received
!           **************************************
!
            call self % MPIfaces % faces(domain) % WaitForAviscflux

            counter = 1
            do mpifID = 1, self % MPIfaces % faces(domain) % no_of_faces
               fID = self % MPIfaces % faces(domain) % faceIDs(mpifID)
               thisSide = self % MPIfaces % faces(domain) % elementSide(mpifID)
               associate(f => self % faces(fID))
               do j = 0, f % Nf(2)  ; do i = 0, f % Nf(1)
                  f % storage(otherSide(thisSide)) % Aviscflux(:,i,j) = &
                     self % MPIfaces % faces(domain) % AviscfluxRecv(counter:counter+nEqn-1)
                  counter = counter + nEqn
               end do               ; end do
               end associate
!
!              Unpacked on the host: the received side goes to the device face by face
               !$acc update device(self % faces(fID) % storage(otherSide(thisSide)) % AviscFlux)
            end do
         end do
#endif
      end subroutine HexMesh_GatherMPIFacesAviscflux
!
!////////////////////////////////////////////////////////////////////////
!
#if defined(ACOUSTIC)
      subroutine HexMesh_GatherMPIFacesBaseSolution(self, nEqn)
         implicit none
         class(HexMesh)    :: self
         integer, intent(in) :: nEqn
#ifdef _HAS_MPI_
!
!        ---------------
!        Local variables
!        ---------------
!
         integer            :: mpifID, fID, thisSide, domain
         integer            :: i, j, counter
         integer, parameter :: otherSide(2) = (/2,1/)

         if ( .not. MPI_Process % doMPIAction ) return
!
!        ***************
!        Gather solution
!        ***************
!
         do domain = 1, MPI_Process % nProcs

            if ( self % MPIfaces % faces(domain) % no_of_faces .eq. 0 ) cycle

!
!           **************************************
!           Wait until messages have been received
!           **************************************
!
            call self % MPIfaces % faces(domain) % WaitForSolution

            counter = 1
            do mpifID = 1, self % MPIfaces % faces(domain) % no_of_faces
               fID = self % MPIfaces % faces(domain) % faceIDs(mpifID)
               thisSide = self % MPIfaces % faces(domain) % elementSide(mpifID)
               associate(f => self % faces(fID))
               do j = 0, f % Nf(2)  ; do i = 0, f % Nf(1)
                  f % storage(otherSide(thisSide)) % Qbase(:,i,j) = self % MPIfaces % faces(domain) % Qrecv(counter:counter+nEqn-1)
                  counter = counter + nEqn
               end do               ; end do
               end associate
            end do
         end do
#endif
      end subroutine HexMesh_GatherMPIFacesBaseSolution
#endif
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine HexMesh_PrepareForIO(self)
         implicit none
         class(HexMesh)    :: self
!
!        ---------------
!        Local variables
!        ---------------
!
         integer              :: ierr, eID
         integer, allocatable :: elementSizes(:)
         integer, allocatable :: allElementSizes(:)
         integer, allocatable :: allElementsOffset(:)
!
!        Get each element size
!        ---------------------
         allocate(elementSizes(self % no_of_allElements))

         elementSizes = 0     ! Default value 0 to use allreduce with SUM
         do eID = 1, self % no_of_elements
            associate(e => self % elements(eID))
            elementSizes(e % globID) = product( e % Nxyz + 1)
            end associate
         end do
!
!        Gather the rest of the mesh values if it is a partition
!        -------------------------------------------------------
         allocate(allElementSizes(self % no_of_allElements))

         allElementSizes = 0
         if ( (MPI_Process % doMPIAction) ) then
#ifdef _HAS_MPI_
            call mpi_allreduce(elementSizes, allElementSizes, &
                               self % no_of_allElements, MPI_INT, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
         else
            allElementSizes = elementSizes

         end if
!
!        Get all elements offset: the accumulation of allElementSizes
!        -----------------------
         allocate(allElementsOffset(self % no_of_allElements))

         allElementsOffset(1) = 0
         do eID = 2, self % no_of_allElements
            allElementsOffset(eID) = allElementsOffset(eID-1) + allElementSizes(eID-1)
         end do
!
!        Assign the results to the elements
!        ----------------------------------
         do eID = 1, self % no_of_elements
            associate(e => self % elements(eID))
            e % offsetIO = allElementsOffset(e % globID)
            end associate
         end do
!
!        Free memory
!        -----------
         deallocate(elementSizes, allElementSizes, allElementsOffset)

      end subroutine HexMesh_PrepareForIO
!
!////////////////////////////////////////////////////////////////////////
!
!     --------------------------------------------------------------------
!     This subroutine describes the loaded mesh
!     --------------------------------------------------------------------
      SUBROUTINE HexMesh_Describe( self , fileName, bFaceOrder )
      USE Headers
      IMPLICIT NONE
      !-arguments------------------------------------------
      CLASS(HexMesh)      :: self
      CHARACTER(LEN=*)    :: fileName
      integer, intent(in) :: bFaceOrder
      !-local-variables------------------------------------
      integer           :: ierr
      integer           :: zoneID
      integer           :: no_of_bdry_faces
      integer           :: no_of_faces
      integer, allocatable :: facesPerZone(:)
      character(len=LINE_LENGTH) :: str
      !----------------------------------------------------

      allocate ( facesPerZone(size(self % zones)) )

!     Gather information
!     ------------------

      if (  MPI_Process % doMPIAction ) then
#ifdef _HAS_MPI_
         do zoneID = 1, size(self % zones)
            call mpi_reduce ( self % zones(zoneID) % no_of_faces, facesPerZone(zoneID) , 1, MPI_INTEGER, MPI_SUM, 0, MPI_COMM_WORLD, ierr )
         end do

         no_of_bdry_faces = sum(facesPerZone)
         no_of_faces      = (6*self % no_of_allElements + no_of_bdry_faces)/2
#endif
      else
         do zoneID = 1, size(self % zones)
            facesPerZone(zoneID) = self % zones(zoneID) % no_of_faces
         end do

         no_of_bdry_faces = sum(facesPerZone)
         no_of_faces = size ( self % faces )
      end if


!     Describe the mesh
!     -----------------

      if ( .not. MPI_Process % isRoot ) return

      write(STD_OUT,'(/)')
      call Section_Header("Mesh information")
      write(STD_OUT,'(/)')

      call SubSection_Header('Mesh file "' // trim(fileName) // '".')

      write(STD_OUT,'(30X,A,A28,I10)') "->" , "Number of elements: " , self % no_of_allElements
      write(STD_OUT,'(30X,A,A28,I10)') "->" , "Number of faces: " , no_of_faces

      write(STD_OUT,'(30X,A,A28,I10)') "->" , "Number of boundary faces: " , no_of_bdry_faces
      write(STD_OUT,'(30X,A,A28,I10)') "->" , "Order of curved faces: " , bFaceOrder
      write(STD_OUT,'(30X,A,A28,L10)') "->" , "2D extruded mesh: " , self % meshIs2D

      END SUBROUTINE HexMesh_Describe
!
!////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE DescribeMeshPartition( self )
      USE Headers
      use PartitionedMeshClass
      IMPLICIT NONE
!
!--------------------------------------------------------------------
!  This subroutine describes the loaded mesh partition
!--------------------------------------------------------------------
!
!
!     ------------------
!     External variables
!     ------------------
!
      CLASS(HexMesh)    :: self
#ifdef _HAS_MPI_
!
!     ---------------
!     Local variables
!     ---------------
!
      INTEGER           :: fID, zoneID, rank, ierr
      INTEGER           :: no_of_bdryfaces, no_of_mpifaces
      integer           :: no_of_elementsP(MPI_Process % nProcs)
      integer           :: no_of_facesP(MPI_Process % nProcs)
      integer           :: no_of_bfacesP(MPI_Process % nProcs)
      integer           :: no_of_mpifacesP(MPI_Process % nProcs)
	  integer           :: no_of_mpiSuggest(2)
	  real(KIND=RP)     :: maxRatio_mpifacesShared
      character(len=64) :: partitionID

      if ( .not. MPI_Process % doMPIAction ) return

      no_of_bdryfaces = 0
      no_of_mpifaces  = 0

      do fID = 1 , size ( self % faces )
         if ( self % faces(fID) % faceType .eq. HMESH_BOUNDARY) then
            no_of_bdryfaces = no_of_bdryfaces + 1
         elseif ( self % faces(fID) % faceType .eq. HMESH_MPI ) then
            no_of_mpifaces = no_of_mpifaces + 1
         end if
      end do
!
!     Share all quantities to the root process
!     ----------------------------------------
      call mpi_gather(size(self % elements) , 1 , MPI_INT , no_of_elementsP , 1 , MPI_INT , 0 , MPI_COMM_WORLD , ierr)
      call mpi_gather(size(self % faces)    , 1 , MPI_INT , no_of_facesP    , 1 , MPI_INT , 0 , MPI_COMM_WORLD , ierr)
      call mpi_gather(no_of_bdryfaces       , 1 , MPI_INT , no_of_bfacesP   , 1 , MPI_INT , 0 , MPI_COMM_WORLD , ierr)
      call mpi_gather(no_of_mpifaces        , 1 , MPI_INT , no_of_mpifacesP , 1 , MPI_INT , 0 , MPI_COMM_WORLD , ierr)

      if ( .not. MPI_Process % isRoot ) return

      write(STD_OUT,'(/)')
      call Section_Header("Mesh partitions")
      write(STD_OUT,'(/)')

      write(STD_OUT,'(10X,A21)', advance='no') "Partitioning method: "

      select case (MPI_Partitioning)
         case (METIS_PARTITIONING)
            write(STD_OUT,'(A)') 'METIS'
         case (SFC_PARTITIONING)
            write(STD_OUT,'(A)') 'Space-filling curve'
      end select
      write(STD_OUT,*)

      write(STD_OUT,'(10X,A25,L1)') "Partitioning from files: ", mpi_partition % read_from_file
      write(STD_OUT,*)

      do rank = 1, MPI_Process % nProcs

         write(partitionID,'(A,I0)') "Partition ", rank
         call SubSection_Header(trim(partitionID))

         write(STD_OUT,'(30X,A,A28,I10)') "->" , "Number of elements: " , no_of_elementsP(rank)
         write(STD_OUT,'(30X,A,A28,I10)') "->" , "Number of faces: " , no_of_facesP(rank)
         write(STD_OUT,'(30X,A,A28,I10)') "->" , "Number of boundary faces: " , no_of_bfacesP(rank)
         write(STD_OUT,'(30X,A,A28,I10)') "->" , "Number of mpi faces: " , no_of_mpifacesP(rank)

      end do
	  
	  maxRatio_mpifacesShared = maxval(REAL(no_of_mpifacesP)/REAL(no_of_facesP))
	  no_of_mpiSuggest(1) = FLOOR(0.4*MPI_Process % nProcs/(maxRatio_mpifacesShared))
	  no_of_mpiSuggest(2) = CEILING(0.6*MPI_Process % nProcs/(maxRatio_mpifacesShared))
	  
	  write(STD_OUT,'(/)')
	  call SubSection_Header("MPI Suggestion: ")
	  
	  if (self % NDOF.gt.5000000) then
		  write(STD_OUT,'(30X,A,A28,F4.2)') "->" , "Max mpi faces ratio: " ,maxRatio_mpifacesShared
		  write(STD_OUT,'(30X,A,A28,A10)')  "->" , "Optimum mpi faces ratio: " ,"0.4-0.6"
		  write(STD_OUT,'(30X,A,A28,I4,A3,I4)')"->" , "Suggested number of mpi: ",no_of_mpiSuggest(1)," - ", no_of_mpiSuggest(2)
      else 
	      write(STD_OUT,'(30X,A,A28,A28)') "->" , "NDOF < 5000000 : " ,"Maximize number of OpenMP"
	  end if 
	  
#endif

      END SUBROUTINE DescribeMeshPartition

!
!////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE WriteCoordFile(self,nEqn, FileName)
         USE PhysicsStorage
         IMPLICIT NONE
!
!        -----------------------------------------------------------------
!        This subroutine writes a *.coo file containing all the mesh nodes
!        that can be used for eigenvalue analysis using the TAUev code
!        -----------------------------------------------------------------
!
         !--------------------------------------------------------
         CLASS(HexMesh)       :: self        !<  this mesh
         integer              :: nEqn
         CHARACTER(len=*)     :: FileName    !<  ...
         !--------------------------------------------------------
         INTEGER              :: NumOfElem
         INTEGER              :: i, j, k, el, Nx, Ny, Nz, ndof, cooh
         !--------------------------------------------------------

         NumOfElem = SIZE(self % elements)
!
!        ------------------------------------------------------------------------
!        Determine the number of degrees of freedom
!           TODO: Move this to another place if needed in other parts of the code
!        ------------------------------------------------------------------------
!
         ndof = 0
         DO el = 1, NumOfElem
            Nx = self % elements(el) % Nxyz(1)
            Ny = self % elements(el) % Nxyz(2)
            Nz = self % elements(el) % Nxyz(3)
            ndof = ndof + (Nx + 1)*(Ny + 1)*(Nz + 1)*nEqn
         END DO

         OPEN(newunit=cooh, file=FileName, action='WRITE')

         WRITE(cooh,*) ndof, ndim   ! defined in PhysicsStorage
         DO el = 1, NumOfElem
            Nx = self % elements(el) % Nxyz(1)
            Ny = self % elements(el) % Nxyz(2)
            Nz = self % elements(el) % Nxyz(3)
            DO k = 0, Nz
               DO j = 0, Ny
                  DO i = 0, Nx
                     WRITE(cooh,*) self % elements(el) % geom % x(1,i,j,k), &
                                   self % elements(el) % geom % x(2,i,j,k), &
                                   self % elements(el) % geom % x(3,i,j,k)
                  END DO
               END DO
            END DO
         END DO

         CLOSE(cooh)

      END SUBROUTINE WriteCoordFile
!
!//////////////////////////////////////////////////////////////////////////////
!
!     This subroutine checks if the mesh is a 2D extruded mesh and gets the 2D direction
!     in the local frame for each element
!     --------------------------------------------------------------------
!
!//////////////////////////////////////////////////////////////////////////////
!
      subroutine HexMesh_CheckIfMeshIs2D(self)
         implicit none
         !-arguments---------------------------------------
         class(HexMesh),   intent(inout) :: self
         !-local-variables---------------------------------
         integer  :: eID, nID, no_of_orientedNodes
         integer  :: dir
         integer  :: ierr                             ! Error for MPI calls
         integer  :: face1Nodes(NODES_PER_FACE)
         integer  :: face2Nodes(NODES_PER_FACE)
         integer  :: no_of_orientedElems(NDIM)
         logical  :: meshExtrudedIn(NDIM)
         logical  :: meshExtrudedInLocal(NDIM)
         real(kind=RP)  :: xNodesF1(NDIM,NODES_PER_FACE)
         real(kind=RP)  :: xNodesF2(NDIM,NODES_PER_FACE)
         real(kind=RP)  :: dx(NDIM,NODES_PER_FACE)
         real(kind=RP), parameter   :: d2D(NDIM,NDIM) = reshape(  (/1._RP, 0._RP, 0._RP, &
                                                                    0._RP, 1._RP, 0._RP, &
                                                                    0._RP, 0._RP, 1._RP /) , (/3,3/) )
         !-------------------------------------------------

         no_of_orientedElems = 0

         elem_loop: do eID = 1, self % no_of_elements
            associate(e => self % elements(eID))
!
!           *****************************************
!           Check if the direction is xi (Left,Right)
!           *****************************************
!
!           Get both face node IDs
!           ----------------------
            face1Nodes = e % nodeIDs(localFaceNode(:, ELEFT))
            face2Nodes = e % nodeIDs(localFaceNode(:, ERIGHT))
!
!           Get the nodes coordinates
!           -------------------------
            do nID = 1, NODES_PER_FACE
               xNodesF1(:,nID) = self % nodes(face1Nodes(nID)) % x
               xNodesF2(:,nID) = self % nodes(face2Nodes(nID)) % x

            end do
!
!           Compute the delta x vectors
!           ---------------------------
            dx = xNodesF2 - xNodesF1
!
!           Normalize!
!           ----------
            do nID = 1, NODES_PER_FACE
               dx(:,nID) = dx(:,nID) / norm2( dx(:,nID) )
            end do
!
!           Check how many delta x vectors are parallel to the the x, y or z axis
!           ---------------------------------------------------------------

            do dir = 1, NDIM
               no_of_orientedNodes = 0
               do nID = 1, NODES_PER_FACE
                  if ( almostEqual(abs(dot_product(dx(:,nID),d2D(:,dir))),1.0_RP) ) then
                     no_of_orientedNodes = no_of_orientedNodes + 1
                  end if
               end do

               if ( no_of_orientedNodes .eq. 4 ) then
!
!                 This is (at least one of) the 2D direction(s)
!                 ---------------------------------------------
                  e % dir2D = IX
                  no_of_orientedElems(dir) = no_of_orientedElems(dir) + 1
                  e % globDir(dir) = IX

               end if
            end do

!
!           *****************************************
!           Check if the direction is eta (Front,Back)
!           *****************************************
!
!           Get both face node IDs
!           ----------------------
            face1Nodes = e % nodeIDs(localFaceNode(:, EFRONT))
            face2Nodes = e % nodeIDs(localFaceNode(:, EBACK))
!
!           Get the nodes coordinates
!           -------------------------
            do nID = 1, NODES_PER_FACE
               xNodesF1(:,nID) = self % nodes(face1Nodes(nID)) % x
               xNodesF2(:,nID) = self % nodes(face2Nodes(nID)) % x
            end do
!
!           Compute the delta x vectors
!           ---------------------------
            dx = xNodesF2 - xNodesF1
!
!           Normalize!
!           ----------
            do nID = 1, NODES_PER_FACE
               dx(:,nID) = dx(:,nID) / norm2( dx(:,nID) )
            end do
!
!           Check how many delta x vectors are parallel to the 2D direction
!           ---------------------------------------------------------------
            do dir = 1, NDIM
               no_of_orientedNodes = 0
               do nID = 1, NODES_PER_FACE
                  if ( almostEqual(abs(dot_product(dx(:,nID),d2D(:,dir))),1.0_RP) ) then
                     no_of_orientedNodes = no_of_orientedNodes + 1
                  end if
               end do

               if ( no_of_orientedNodes .eq. 4 ) then
!
!                 This is (at least one of) the 2D direction(s)
!                 ---------------------------------------------
                  if (e % dir2D == IX) then
                     e % dir2D = IXY
                  else
                     e % dir2D = IY
                  end if
                  no_of_orientedElems(dir) = no_of_orientedElems(dir) + 1
                  e % globDir(dir) = IY

               end if

            end do
!
!           *****************************************
!           Check if the direction is zeta (Bottom,Top)
!           *****************************************
!
!           Get both face node IDs
!           ----------------------
            face1Nodes = e % nodeIDs(localFaceNode(:, EBOTTOM))
            face2Nodes = e % nodeIDs(localFaceNode(:, ETOP))
!
!           Get the nodes coordinates
!           -------------------------
            do nID = 1, NODES_PER_FACE
               xNodesF1(:,nID) = self % nodes(face1Nodes(nID)) % x
               xNodesF2(:,nID) = self % nodes(face2Nodes(nID)) % x
            end do
!
!           Compute the delta x vectors
!           ---------------------------
            dx = xNodesF2 - xNodesF1
!
!           Normalize!
!           ----------
            do nID = 1, NODES_PER_FACE
               dx(:,nID) = dx(:,nID) / norm2( dx(:,nID) )
            end do
!
!           Check how many delta x vectors are parallel to the 2D direction
!           ---------------------------------------------------------------
            do dir = 1, NDIM
               no_of_orientedNodes = 0
               do nID = 1, NODES_PER_FACE
                  if ( almostEqual(abs(dot_product(dx(:,nID),d2D(:,dir))),1.0_RP) ) then
                     no_of_orientedNodes = no_of_orientedNodes + 1
                  end if
               end do

               if ( no_of_orientedNodes .eq. 4 ) then
!
!                 This is (at least one of) the 2D direction(s)
!                 ---------------------------------------------
                  select case (e % dir2D)
                     case (IX)
                        e % dir2D = IXZ
                     case (IY)
                        e % dir2D = IYZ
                     case (IXY)
                        e % dir2D = IXYZ
                     case default
                        e % dir2D = IZ
                  end select

                  no_of_orientedElems(dir) = no_of_orientedElems(dir) + 1
                  e % globDir(dir) = IZ

               end if
            end do

            end associate
         end do elem_loop

         meshExtrudedIn = ( no_of_orientedElems == self % no_of_elements )

!        MPI communication
!        -----------------
#if _HAS_MPI_
         if ( MPI_Process % doMPIAction ) then
            meshExtrudedInLocal = meshExtrudedIn
            call mpi_allreduce ( meshExtrudedInLocal, meshExtrudedIn, NDIM, MPI_LOGICAL, MPI_LAND, MPI_COMM_WORLD, ierr )
         end if
#endif

         if ( any(meshExtrudedIn) ) then
            self % meshIs2D = .TRUE.

            if ( all(meshExtrudedIn) ) then
               self % dir2D = IXYZ
            elseif ( meshExtrudedIn(IX) .and. meshExtrudedIn(IY) ) then
               self % dir2D = IXY
            elseif ( meshExtrudedIn(IX) .and. meshExtrudedIn(IZ) ) then
               self % dir2D = IXZ
            elseif ( meshExtrudedIn(IY) .and. meshExtrudedIn(IZ) ) then
               self % dir2D = IYZ
            elseif ( meshExtrudedIn(IX) ) then
               self % dir2D = IX
            elseif ( meshExtrudedIn(IY) ) then
               self % dir2D = IY
            elseif ( meshExtrudedIn(IZ) ) then
               self % dir2D = IZ
            end if
         end if

      end subroutine HexMesh_CheckIfMeshIs2D
!
!//////////////////////////////////////////////////////////////////////////////
!
!     If the mesh is a 2D extruded mesh, this subroutine sets the polynomial order
!     to zero in the corresponding direction (HexMesh_CheckIfMeshIs2D must have been called beforehand)
!     --------------------------------------------------------------------
!
!//////////////////////////////////////////////////////////////////////////////
!
      subroutine HexMesh_CorrectOrderFor2DMesh(self, dir2D,order_)
         implicit none
         class(HexMesh),   intent(inout) :: self
         integer,          intent(in)    :: dir2D
         integer, intent(in), optional   :: order_
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: eID, nID, no_of_orientedNodes, order
         integer  :: face1Nodes(NODES_PER_FACE)
         integer  :: face2Nodes(NODES_PER_FACE)
         logical  :: rightDir
         real(kind=RP)  :: d2D(NDIM)
         real(kind=RP)  :: xNodesF1(NDIM,NODES_PER_FACE)
         real(kind=RP)  :: xNodesF2(NDIM,NODES_PER_FACE)
         real(kind=RP)  :: dx(NDIM,NODES_PER_FACE)

         if ( present(order_) ) then
            order = order_
         else
            order = 0
         end if

         if (self % meshIs2D) then
            select case (dir2D)
               case (IX)
                  rightDir = any (self % dir2D == [IX, IXY, IXZ, IXYZ] )
               case (IY)
                  rightDir = any (self % dir2D == [IY, IXY, IYZ, IXYZ] )
               case (IZ)
                  rightDir = any (self % dir2D == [IZ, IXZ, IYZ, IXYZ] )
            end select
            if (.not. rightDir) then
               print*, "The mesh does not seem to be 2D for the selected direction"
               errorMessage(STD_OUT)
               return
            end if
         else
            print*, "The mesh does not seem to be 2D"
            errorMessage(STD_OUT)
         end if

         do eID = 1, self % no_of_elements
            associate(e => self % elements(eID))

            select case (e % globDir(dir2D))
               case (IX)
                  e % Nxyz(1) = order
                  self % Nx(eID) = order
               case (IY)
                  e % Nxyz(2) = order
                  self % Ny(eID) = order
               case (IZ)
                  e % Nxyz(3) = order
                  self % Nz(eID) = order
            end select

            end associate
         end do

      end subroutine HexMesh_CorrectOrderFor2DMesh
!
!////////////////////////////////////////////////////////////////////////
!
!        Set element connectivities
!        --------------------------
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine HexMesh_SetConnectivitiesAndLinkFaces(self,nodes,facesList)
         implicit none
         !-arguments----------------------------------------------------
         class(HexMesh), target, intent(inout) :: self
         integer               , intent(in)    :: nodes
         integer, optional     , intent(in)    :: facesList(:)
         !-local-variables----------------------------------------------
         integer  :: fID, SideL, SideR, side, counter
         integer  :: NelL(2), NelR(2)    ! Polynomial orders on left and right of a face
         integer  :: Nel(2,2)            ! Polynomial orders on left and right of a face - for MPI
         integer  :: globID
         integer  :: Nxyz(NDIM)
         integer  :: domain, MPI_NDOFS(MPI_Process % nProcs), mpifID
         integer  :: num_of_Faces, ii
         integer  :: eIDmax
         integer, parameter :: other(2) = [2, 1]
         !--------------------------------------------------------------

         if ( present(facesList) ) then
            num_of_Faces = size(facesList)
         else
            num_of_Faces = size(self % faces)
         end if
!
!        ---------------------------------------------------------------------------
!        Send polynomial orders across MPI faces
!           -> Currently doing for all MPI faces (not taking into account facesList)
!        ---------------------------------------------------------------------------
!
         if (mpi_partition % Constructed) call self % UpdateMPIFacesPolynomial
!
!        ------------------------
!        Link faces with elements
!        ------------------------
!
         do ii = 1, num_of_Faces

            if ( present(facesList) ) then
               fID = facesList(ii)
            else
               fID = ii
            end if
            associate (  f => self % faces(fID)   )

            select case (f % faceType)
            case (HMESH_INTERIOR)
               associate(eL => self % elements(f % elementIDs(1)), &
                         eR => self % elements(f % elementIDs(2))   )
!
!              Get polynomial orders of elements
!              ---------------------------------
               NelL = eL % Nxyz(axisMap(:, f % elementSide(1)))
               NelR = eR % Nxyz(axisMap(:, f % elementSide(2)))
!
!              Fill connectivity of element type
!              ---------------------------------
               SideL = f % elementSide(1)
               SideR = f % elementSide(2)
!
!              Construct connectivity
!              ----------------------
               eL % NumberOfConnections(SideL) = 1
               call eL % Connection(SideL) % Construct(eR % GlobID, eR % Nxyz)

               eR % NumberOfConnections(SideR) = 1
               call eR % Connection(SideR) % Construct(eL % GlobID, eL % Nxyz)
               end associate

               call f % LinkWithElements(NelL, NelR, nodes)

            case (HMESH_BOUNDARY)
               associate(eL => self % elements(f % elementIDs(1)))
!
!              Get polynomial orders of elements
!              ---------------------------------
               NelL = eL % Nxyz(axisMap(:, f % elementSide(1)))
               NelR = NelL

               ! Default NumberOfConnections = 0
               end associate

               call f % LinkWithElements(NelL, NelR, nodes)

!           case (HMESH_MPI): Do nothing. MPI faces are constructed in the next step.

            end select


            end associate
         end do
!
!        -----------------------------------------------
!        Gather faces polynomial and link MPI faces
!        -> All, not only the faces included in faceList
!        -----------------------------------------------
!
#ifdef _HAS_MPI_
         if ( MPI_Process % doMPIAction .and. mpi_partition % Constructed  )  then

            do domain = 1, MPI_Process % nProcs
!
!              Wait until messages have been received
!              --------------------------------------
!
               call self % MPIfaces % faces(domain) % WaitForN

               counter = 1
               do mpifID = 1, self % MPIfaces % faces(domain) % no_of_faces
                  fID  = self % MPIfaces % faces(domain) % faceIDs(mpifID)
                  side = self % MPIfaces % faces(domain) % elementSide(mpifID)   ! face side 1/2

                  eIDmax = maxval(self % faces(fID) % elementIDs)   ! plain integer: nvfortran 26.3 ICEs on the expression inside the associate (MPI builds)
                  associate( f => self % faces(fID) )
                  associate( e => self % elements(eIDmax) )

                  sideL = f % elementSide(side)                                  ! element side 1/2/3/4/5/6

                  Nel(:,      side ) = e % Nxyz(axisMap(:,sideL))
                  Nel(:,other(side)) = self % MPIfaces % faces(domain) % Nrecv(counter:counter+1)

                  call f % LinkWithElements(Nel(:,1), Nel(:,2), nodes)

                  Nxyz   = self % MPIfaces % faces(domain) % Nrecv(counter+2:counter+4)
                  globID = self % MPIfaces % faces(domain) % Nrecv(counter+5)

                  e % NumberOfConnections (sideL) = 1
                  call e % Connection(sideL) % construct (globID,Nxyz)
                  counter = counter + 6

                  end associate
                  end associate
               end do
            end do
         end if
#endif
!
!        --------------------------
!        Allocate MPI Faces storage
!           TODO: This can be optimized when facesList is present
!        --------------------------
!
         if ( MPI_Process % doMPIAction ) then
            if ( .not. allocated(self % MPIfaces % faces) ) return
#if _HAS_MPI_
            MPI_NDOFS = 0

            do domain = 1, MPI_Process % nProcs
               do mpifID = 1, self % MPIfaces % faces(domain) % no_of_faces
                  fID = self % MPIfaces % faces(domain) % faceIDs(mpifID)
                  associate( fc => self % faces(fID) )
                  self % MPIfaces % faces(domain) % faceOffset(mpifID) = MPI_NDOFS(domain)
                  MPI_NDOFS(domain) = MPI_NDOFS(domain) + product(fc % Nf + 1)
                  end associate
               end do
            end do

#if defined(NAVIERSTOKES)
            call ConstructMPIFacesStorage(self % MPIfaces, NCONS, NGRAD, MPI_NDOFS)
#elif defined(INCNS)
            call ConstructMPIFacesStorage(self % MPIfaces, NCONS, NCONS, MPI_NDOFS)
#elif defined(MULTIPHASE)
            call ConstructMPIFacesStorage(self % MPIfaces, NCONS, NCONS, MPI_NDOFS)
#elif defined(CAHNHILLIARD)
            call ConstructMPIFacesStorage(self % MPIfaces, NCOMP, NCOMP, MPI_NDOFS)
#elif defined(ACOUSTIC)
            call ConstructMPIFacesStorage(self % MPIfaces, NCONS, NCONS, MPI_NDOFS)
#endif
#endif
         end if

      end subroutine HexMesh_SetConnectivitiesAndLinkFaces
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine HexMesh_UpdateFacesWithPartition(self, partition, nAllElems, global2LocalIDs)
!
!        **************************************************
!        This subroutine casts HMESH_UNDEFINED faces which
!        are a partition boundary face as HMESH_MPI
!        **************************************************
!
         use PartitionedMeshClass
         implicit none
         class(HexMesh)    :: self
         class(PartitionedMesh_t),  intent(in)  :: partition
         integer,                   intent(in)  :: nAllElems
         integer,                   intent(in)  :: global2LocalIDs(nAllElems)
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: k, eID, bFace, side, eSide, fID, domain, counter
         integer  :: no_of_mpifaces(MPI_Process % nProcs)
         integer, parameter  :: otherSide(2) = (/2,1/)
         integer, parameter  :: invRot(1:4,0:7) = reshape( (/ 1, 2, 3, 4, &
                                                              4, 1, 2, 3, &
                                                              3, 4, 1, 2, &
                                                              2, 3, 4, 1, &
                                                              1, 4, 3, 2, &
                                                              2, 1, 4, 3, &
                                                              3, 2, 1, 4, &
                                                              4, 3, 2, 1 /), (/4,8/) )
!
!        First get how many faces are shared with each other partition
!        -------------------------------------------------------------
         no_of_mpifaces = 0
         do bFace = 1, partition % no_of_mpifaces
            domain = partition % mpiface_sharedDomain(bFace)
            no_of_mpifaces(domain) = no_of_mpifaces(domain) + 1
         end do
!
!        ---------------
!        Allocate memory
!        ---------------
!
         do domain = 1, MPI_Process % nProcs
            if ( no_of_mpifaces(domain) .ne. 0 ) then
               call self % MPIfaces % faces(domain) % Construct(no_of_mpifaces(domain))
            end if
         end do
!
!        -------------
!        Assign values
!        -------------
!
         no_of_mpifaces = 0
         do bFace = 1, partition % no_of_mpifaces
!
!           Gather the face, and the relative position w.r.t. its element
!           -------------------------------------------------------------
            eID = global2LocalIDs(partition % mpiface_elements(bFace))
            side = partition % element_mpifaceSide(bFace)
            eSide = partition % mpiface_elementSide(bFace)
            fID = self % elements(eID) % faceIDs(side)
!
!           Change the face to a HMESH_MPI
!           ------------------------------
            associate(f => self % faces(fID))
            f % faceType = HMESH_MPI
            f % rotation = partition % mpiface_rotation(bFace)
            f % elementIDs(eSide) = eID
            f % elementIDs(otherSide(eSide)) = HMESH_NONE   ! This makes sense since elementIDs are in local numbering...
            f % elementSide(eSide) = side
            f % elementSide(otherSide(eSide)) = partition % element_mpifaceSideOther(bFace)
!
!           Restore the rotary angle that was packed in
!           GetPartitionBoundaryFaces and communicated via MPI.
!           -----------------------------------------------------------------
            f % rotaryAngle = partition % mpiface_rotaryAngle(bFace)

            if (eSide == RIGHT) f % nodeIDs = f % nodeIDs (invRot (:,f % rotation) )
            end associate

            self % elements(eID) % faceSide(side) = eSide

!
!           Create MPI Face
!           ---------------
            domain = partition % mpiface_sharedDomain(bFace)
            no_of_mpifaces(domain) = no_of_mpifaces(domain) + 1
            self % MPIfaces % faces(domain) % faceIDs(no_of_mpifaces(domain)) = fID
            self % MPIfaces % faces(domain) % elementSide(no_of_mpifaces(domain)) = eSide

         end do

      end subroutine HexMesh_UpdateFacesWithPartition
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     -----------------------------------------------------------------------------
!     Construct geometry of faces and elements
!     -> This routine guarantees that the mapping is subparametric or isoparametric
!     -> TODO: Additional considerations are needed for p-nonconforming representations with inner curved faces
!     -----------------------------------------------------------------------------
      subroutine HexMesh_ConstructGeometry(self, facesList, elementList)
         implicit none
         !--------------------------------
         class(HexMesh)    , intent(inout) :: self
         integer, optional , intent(in)    :: facesList(:)
         integer, optional , intent(in)    :: elementList(:)
         !--------------------------------
         integer                       :: num_of_elements, num_of_faces
         integer                       :: i, ii
         integer                       :: fID, eID                        ! Face and element counters
         integer                       :: eIDLeft, eIDRight, e            ! Element IDs on left and right of a face
         integer                       :: SideIDL, SideIDR, side          ! Side of elements on left and right of a face
         integer                       :: buffer                          ! A temporal variable
         integer                       :: NSurfL(2), NSurfR(2), NSurf(2)  ! Polynomial order the face was constructef with
         integer                       :: Nelf(2), Nel(2), rot
         integer                       :: CLN(2)                          ! Chebyshev-Lobatto face orders
         REAL(KIND=RP)                 :: corners(NDIM,NODES_PER_ELEMENT) ! Variable just for initializing purposes
         real(kind=RP)   , allocatable :: faceCL(:,:,:)                   ! Coordinates of the Chebyshev-Lobatto nodes on the face
         type(SurfInfo_t), allocatable :: SurfInfo(:)                     ! Local copy of surf info that can be modified
         type(TransfiniteHexMap), pointer :: hexMap, hex8Map, genHexMap
         !--------------------------------
         logical                    :: isConforming   ! Is the representation conforming on a boundary?
         integer                    :: zoneID, zonefID, nZones
         integer, allocatable       :: bfOrder_local(:)  ! Polynomial order on a zone (partition wise)
         integer, allocatable       :: bfOrder(:)        ! Polynomial order on a zone (global)
         integer                    :: ierr              ! Error for MPI calls
         integer                    :: thisSide          ! The side of the MPI face that corresponds to current partition
         !--------------------------------

         corners = 0._RP

         if ( present(elementList) ) then
            num_of_elements = size(elementList)
         else
            num_of_elements = size(self % elements)
         end if
         if ( present(facesList) ) then
            num_of_faces = size(facesList)
         else
            num_of_faces = size(self % faces)
         end if

!
!        Generate a local copy of SurfInfo
!        ---------------------------------
         allocate ( SurfInfo(self % no_of_elements) )
         do ii=1, num_of_elements
            if ( present(elementList) ) then
               eID = elementList(ii)
            else
               eID = ii
            end if

            SurfInfo(eID) = self % elements(eID) % SurfInfo
         end do
!
!        ***********************************************************************
!        Find the polynomial order of the boundaries for 3D nonconforming meshes
!        -> In 3D meshes we force all the faces on a boundary to be mapped with the
!           same polynomial order, in order to have "water-tight" meshes. This condition
!           can be sometimes too strict...
!        -> When the representation is p-nonconforming on a boundary, the mapping
!           must be of order P <= min(N)/2. This is the general sufficient condition.
!        *************************************************************1**********
!
         if (self % anisotropic .and. (.not. self % meshIs2D) ) then
            nZones = size(self % zones)
            allocate ( bfOrder (nZones) )
            bfOrder = huge(bfOrder) ! Initialize to a big number

            do zoneID=1, nZones
               if (self % zones(zoneID) % no_of_faces == 0 ) cycle

!              Get the minimum polynomial order in this zone
!              ---------------------------------------------
               do zonefID = 1, self % zones(zoneID) % no_of_faces
                  fID = self % zones(zoneID) % faces(zonefID)

                  associate( f => self % faces(fID) )
                  bfOrder(zoneID) = min(bfOrder(zoneID),f % NfLeft(1),f % NfLeft(2))
                  end associate
               end do

!           MPI communication
!           -----------------
#if _HAS_MPI_
            end do

            if ( MPI_Process % doMPIAction ) then
               allocate ( bfOrder_local(nZones) )
               bfOrder_local = bfOrder
               call mpi_allreduce ( bfOrder_local, bfOrder, nZones, MPI_INTEGER, MPI_MIN, MPI_COMM_WORLD, ierr )
               deallocate ( bfOrder_local )
            end if

            do zoneID=1, nZones
#endif

!              Select the BC poynomial order
!              -----------------------------

               if ( self % ConformingOnZone(zoneID) .or. self % ignoreBCnonConformities) then
                  !bfOrder(zoneID) = bfOrder(zoneID)
               else
                  bfOrder(zoneID) = bfOrder(zoneID)/2
                  if ( bfOrder(zoneID) < 1 ) then
                     write(STD_OUT,*) 'ERROR :: The chosen polynomial orders are too low to represent the boundaries accurately'
                     write(STD_OUT,*) '      :: Nonconforming representations on boundaries need N>=2'
                     error stop
                  end if
               end if

               call NodalStorage (bfOrder(zoneID)) % construct (self % nodeType, bfOrder(zoneID))

            end do
         end if
!
!        **************************************************************
!        Check surfaces' integrity and adapt them to the solution order
!        **************************************************************
!
         do ii=1, num_of_faces
            if ( present(facesList) ) then
               fID = facesList(ii)
            else
               fID = ii
            end if
            associate( f => self % faces(fID) )

!
!           Check if the surfaces description in mesh file is consistent
!           ------------------------------------------------------------
            select case (f % faceType)

            case (HMESH_INTERIOR)
               eIDLeft  = f % elementIDs(1)
               SideIDL  = f % elementSide(1)
               NSurfL   = SurfInfo(eIDLeft) % facePatches(SideIDL) % noOfKnots - 1

               eIDRight = f % elementIDs(2)
               SideIDR  = f % elementSide(2)
               NSurfR   = SurfInfo(eIDRight) % facePatches(SideIDR) % noOfKnots - 1

!              If both surfaces are of order 1.. There's no need to continue analyzing face
!              ----------------------------------------------------------------------------
               if     ((SurfInfo(eIDLeft)  % IsHex8) .and. (SurfInfo(eIDRight) % IsHex8)) then
                  cycle
               elseif ((SurfInfo(eIDLeft)  % IsHex8) .and. all(NSurfR == 1) ) then
                  cycle
               elseif ((SurfInfo(eIDRight) % IsHex8) .and. all(NSurfL == 1) ) then
                  cycle
               elseif (all(NSurfL == 1) .and. all(NSurfR == 1) ) then
                  cycle
               elseif (any(NSurfL /= NSurfR)) then ! Only works for mesh files with isotropic boundary orders
                  write(STD_OUT,*) 'WARNING: Curved face definitions in mesh are not consistent.'
                  write(STD_OUT,*) '   Face:    ', fID
                  write(STD_OUT,*) '   Elements:', f % elementIDs
                  write(STD_OUT,*) '   N Left:  ', SurfInfo(eIDLeft)  % facePatches(SideIDL) % noOfKnots - 1
                  write(STD_OUT,*) '   N Right: ', SurfInfo(eIDRight) % facePatches(SideIDR) % noOfKnots - 1
               end if

               CLN(1) = min(f % NfLeft(1),f % NfRight(1))
               CLN(2) = min(f % NfLeft(2),f % NfRight(2))
!
!              Adapt the curved face order to the polynomial order
!              ---------------------------------------------------
               if ( any(CLN < NSurfL) ) then
                  allocate(faceCL(1:3,CLN(1)+1,CLN(2)+1))
                  call ProjectFaceToNewPoints(SurfInfo(eIDLeft) % facePatches(SideIDL), CLN(1), NodalStorage(CLN(1)) % xCGL, &
                                                                                        CLN(2), NodalStorage(CLN(2)) % xCGL, faceCL)
                  call SurfInfo(eIDLeft) % facePatches(SideIDL) % Destruct()
                  call SurfInfo(eIDLeft) % facePatches(SideIDL) % Construct(NodalStorage(CLN(1)) % xCGL, &
                                                                            NodalStorage(CLN(2)) % xCGL,faceCL)
                  deallocate(faceCL)
               end if

               select case ( f % rotation )
               case ( 1, 3, 4, 6 ) ! Local x and y axis are perpendicular
                  if (CLN(1) /= CLN(2)) then
                     buffer = CLN(1)
                     CLN(1) = CLN(2)
                     CLN(2) = buffer
                  end if
               end select

               if ( any(CLN < NSurfR) ) then       ! TODO JMT: I have added this.. is correct?      
                  allocate(faceCL(1:3,CLN(1)+1,CLN(2)+1))
                  call ProjectFaceToNewPoints(SurfInfo(eIDRight) % facePatches(SideIDR), CLN(1), NodalStorage(CLN(1)) % xCGL, &
                                                                                         CLN(2), NodalStorage(CLN(2)) % xCGL, faceCL)
                  call SurfInfo(eIDRight) % facePatches(SideIDR) % Destruct()
                  call SurfInfo(eIDRight) % facePatches(SideIDR) % Construct(NodalStorage(CLN(1)) % xCGL,&
                                                                             NodalStorage(CLN(2)) % xCGL,faceCL)
                  deallocate(faceCL)
               end if

            case (HMESH_BOUNDARY)
               eIDLeft  = f % elementIDs(1)
               SideIDL  = f % elementSide(1)
               NSurfL   = SurfInfo(eIDLeft)  % facePatches(SideIDL) % noOfKnots - 1

               if     (SurfInfo(eIDLeft) % IsHex8 .or. all(NSurfL == 1)) cycle

               if (self % anisotropic  .and. (.not. self % meshIs2D) ) then
                  CLN = bfOrder(f % zone)
               else
                  CLN(1) = f % NfLeft(1)
                  CLN(2) = f % NfLeft(2)
               end if
!
!              Adapt the curved face order to the polynomial order
!              ---------------------------------------------------
               if ( any(CLN < NSurfL) ) then
                  allocate(faceCL(1:3,CLN(1)+1,CLN(2)+1))
                  call ProjectFaceToNewPoints(SurfInfo(eIDLeft) % facePatches(SideIDL), CLN(1), NodalStorage(CLN(1)) % xCGL, &
                                                                                        CLN(2), NodalStorage(CLN(2)) % xCGL, faceCL)
                  call SurfInfo(eIDLeft) % facePatches(SideIDL) % Destruct()
                  call SurfInfo(eIDLeft) % facePatches(SideIDL) % Construct(NodalStorage(CLN(1)) % xCGL, &
                                                                            NodalStorage(CLN(2)) % xCGL,faceCL)
                  deallocate(faceCL)
               end if

            case (HMESH_MPI)
               eID = maxval(f % elementIDs)
               thisSide = maxloc(f % elementIDs, dim=1)
               side = f % elementSide(thisSide)
               NSurf = SurfInfo(eID) % facePatches(side) % noOfKnots - 1

               if ( SurfInfo(eID) % IsHex8 .or. all(NSurf == 1) ) cycle

               if (self % elements(eID) % faceSide(side) == LEFT) then
                  CLN(1) = f % NfLeft(1)  ! TODO in MPI faces, p-adaption has  
                  CLN(2) = f % NfLeft(2)  ! not been accounted yet.  
               else
                  CLN(1) = f % NfRight(1)  ! TODO in MPI faces, p-adaption has  
                  CLN(2) = f % NfRight(2)  ! not been accounted yet.  
               end if

               if ( side .eq. 2 ) then    ! Right faces need to be rotated
                  select case ( f % rotation )
                  case ( 1, 3, 4, 6 ) ! Local x and y axis are perpendicular  ! TODO this is correct? 
                     if (CLN(1) /= CLN(2)) then
                        buffer = CLN(1)
                        CLN(1) = CLN(2)
                        CLN(2) = buffer
                     end if
                  end select
               end if

               if ( any(CLN < NSurf) ) then
                  allocate(faceCL(1:3,CLN(1)+1,CLN(2)+1))
                  call ProjectFaceToNewPoints(SurfInfo(eID) % facePatches(side), CLN(1), NodalStorage(CLN(1)) % xCGL, &
                                                                                 CLN(2), NodalStorage(CLN(2)) % xCGL, faceCL)
                  call SurfInfo(eID) % facePatches(side) % Destruct()
                  call SurfInfo(eID) % facePatches(side) % Construct(NodalStorage(CLN(1)) % xCGL, &
                                                                     NodalStorage(CLN(2)) % xCGL,faceCL)
                  deallocate(faceCL)
               end if
            end select
            end associate
         end do
         safedeallocate (bfOrder)

!
!        ----------------------------
!        Construct elements' geometry
!        ----------------------------
!
         allocate(hex8Map)
         call hex8Map % constructWithCorners(corners)
         allocate(genHexMap)

         do ii=1, num_of_elements
            if ( present(elementList) ) then
               eID = elementList(ii)
            else
               eID = ii
            end if

            if (SurfInfo(eID) % IsHex8) then
               call hex8Map % setCorners(SurfInfo(eID) % corners)
               hexMap => hex8Map
            else
               CALL genHexMap % destruct()
               CALL genHexMap % constructWithFaces(SurfInfo(eID) % facePatches)

               hexMap => genHexMap
            end if

            call self % elements(eID) % ConstructGeometry (hexMap)

         end do
!
!        -------------------------
!        Construct faces' geometry
!        -------------------------
!
         do ii=1, num_of_faces
            if ( present(facesList) ) then
               fID = facesList(ii)
            else
               fID = ii
            end if

            associate(f => self % faces(fID))
            select case(f % faceType)
            case(HMESH_INTERIOR, HMESH_BOUNDARY)
               associate(eL => self % elements(f % elementIDs(1)))
               allocate(f % geom)
               call f % geom % construct(f % Nf, f % NelLeft, f % NfLeft, eL % Nxyz, &
                                         NodalStorage(f % Nf), NodalStorage(eL % Nxyz), &
                                         eL % geom, eL % hexMap, f % elementSide(1), &
                                         f % projectionType(1), 1, 0 )
               end associate

            case(HMESH_MPI)
               side = maxloc(f % elementIDs, dim=1)

               select case (side)
               case(1)
                  Nel = f % NelLeft
                  Nelf = f % NfLeft
                  rot = 0

               case(2)
                  Nel = f % NelRight
                  Nelf = f % NfRight
                  rot = f % rotation

               end select

               associate(e => self % elements(f % elementIDs(side)))
               allocate(f % geom)
               call f % geom % construct(f % Nf, Nelf, Nel, e % Nxyz, &
                                         NodalStorage(f % Nf), NodalStorage(e % Nxyz), &
                                         e % geom, e % hexMap, f % elementSide(side), &
                                         f % projectionType(side), side, rot)

               end associate

            end select
            end associate

         end do
!
!        ------------------------------------------------------
!        Compute the faces minimum orthogonal distance estimate
!        ------------------------------------------------------
!
         do ii = 1, num_of_faces
            if ( present(facesList) ) then
               fID = facesList(ii)
            else
               fID = ii
            end if
            associate(f => self % faces(fID))
            select case(f % faceType)
            case(HMESH_INTERIOR)
               f % geom % h = min(minval(self % elements(f % elementIDs(1)) % geom % jacobian), &
                                  minval(self % elements(f % elementIDs(2)) % geom % jacobian)) &
                        / maxval(f % geom % jacobian)
            case(HMESH_BOUNDARY)
               f % geom % h = minval(self % elements(f % elementIDs(1)) % geom % jacobian) &
                        / maxval(f % geom % jacobian)
            case(HMESH_MPI)
               f % geom % h = minval(self % elements(maxval(f % elementIDs)) % geom % jacobian) &
                        / maxval(f % geom % jacobian)
            end select
            end associate
         end do

         if ( MPI_Process % doMPIAction ) then
            call CommunicateMPIFaceMinimumDistance(self)
         end if

!
!        ---------
!        Finish up
!        ---------
!
         deallocate (SurfInfo)
         CALL hex8Map % destruct()
         DEALLOCATE(hex8Map)
         CALL genHexMap % destruct()
         DEALLOCATE(genHexMap)

         call self % BuildSpatialGrid

      end subroutine HexMesh_ConstructGeometry

      subroutine CommunicateMPIFaceMinimumDistance(self)
         implicit none
         class(HexMesh) :: self
!
!        ---------------
!        Local variables
!        ---------------
!
#ifdef _HAS_MPI_
         integer  :: no_of_max_faces, i, fID, mpifID, ierr
         real(kind=RP), allocatable  :: hsend(:,:)
         real(kind=RP), allocatable  :: hrecv(:,:)
         integer  :: sendReq(MPI_Process % nProcs)
         integer  :: recvReq(MPI_Process % nProcs)
         integer  :: sendSt(MPI_STATUS_SIZE, MPI_Process % nProcs)
         integer  :: recvSt(MPI_STATUS_SIZE, MPI_Process % nProcs)

         if ( .not. self % MPIfaces % Constructed ) return
!
!        Get the maximum number of faces
!        -------------------------------
         no_of_max_faces = 0
         do i = 1, MPI_Process % nProcs
            no_of_max_faces = max(no_of_max_faces, self % MPIfaces % faces(i) % no_of_faces)
         end do
!
!        Allocate an array to store the distances
!        ----------------------------------------
         allocate(hsend(no_of_max_faces, MPI_Process % nProcs))
         allocate(hrecv(no_of_max_faces, MPI_Process % nProcs))
!
!        Perform the receive calls
!        -------------------------
         do i = 1, MPI_Process % nProcs
            if ( self % MPIfaces % faces(i) % no_of_faces .le. 0 ) then
               recvReq(i) = MPI_REQUEST_NULL
               cycle

            end if

            call mpi_irecv(hrecv(:,i), self % MPIfaces % faces(i) % no_of_faces, MPI_DOUBLE, i-1, MPI_ANY_TAG, &
                           MPI_COMM_WORLD, recvReq(i), ierr)

         end do

!
!        Gather the distances to send
!        ------------------------------
         do i = 1, MPI_Process % nProcs
            if ( self % MPIfaces % faces(i) % no_of_faces .le. 0 ) cycle

            do mpifID = 1, self % MPIfaces % faces(i) % no_of_faces
               fID = self % MPIfaces % faces(i) % faceIDs(mpifID)
               hsend(mpifID,i) = self % faces(fID) % geom % h
            end do
         end do
!
!        Send the distances
!        ------------------
         do i = 1, MPI_Process % nProcs
            if ( self % MPIfaces % faces(i) % no_of_faces .le. 0 ) then
               sendReq(i) = MPI_REQUEST_NULL
               cycle

            end if

            call mpi_isend(hsend(:,i), self % MPIfaces % faces(i) % no_of_faces, MPI_DOUBLE, i-1, DEFAULT_TAG, &
                           MPI_COMM_WORLD, sendReq(i), ierr)

         end do

         call mpi_waitall(MPI_Process % nProcs, recvReq, recvSt, ierr)
!
!        Collect the distances
!        ---------------------
         do i = 1, MPI_Process % nProcs
            if ( self % MPIfaces % faces(i) % no_of_faces .le. 0 ) cycle

            do mpifID = 1, self % MPIfaces % faces(i) % no_of_faces
               fID = self % MPIfaces % faces(i) % faceIDs(mpifID)
               self % faces(fID) % geom % h = min(self % faces(fID) % geom % h, hrecv(mpifID,i))
            end do
         end do

         call mpi_waitall(MPI_Process % nProcs, sendReq, sendSt, ierr)

         deallocate(hsend, hrecv)

#endif
      end subroutine CommunicateMPIFaceMinimumDistance

      subroutine HexMesh_DefineAsBoundaryFaces(self)
         implicit none
         class(HexMesh) :: self
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: fID

         do fID = 1, size(self % faces)
            if ( self % faces(fID) % faceType .eq. HMESH_UNDEFINED ) then
               if ( trim(self % faces(fID) % boundaryName) .ne. emptyBCName ) then
                  self % faces(fID) % faceType = HMESH_BOUNDARY
               end if
            end if
         end do

      end subroutine HexMesh_DefineAsBoundaryFaces
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     ---------------------------
!     Export mesh to a hmesh file
!     ---------------------------
      subroutine HexMesh_Export(self, fileName)
         use SolutionFile
         use MPI_Process_Info
         implicit none
         class(HexMesh),   intent(in)     :: self
         character(len=*), intent(in)     :: fileName
!
!        ---------------
!        Local variables
!        ---------------
!
         integer                       :: fid, eID
         integer(kind=AddrInt)         :: pos
         character(len=LINE_LENGTH)    :: meshName
         real(kind=RP), parameter      :: refs(NO_OF_SAVED_REFS) = 0.0_RP

!
!        Create file: it will be contained in ./MESH
!        -------------------------------------------
         meshName = "./MESH/" // trim(removePath(getFileName(fileName))) // ".hmesh"
         call CreateNewSolutionFile( trim(meshName), MESH_FILE, self % nodeType, &
                                     self % no_of_allElements, 0, 0.0_RP, refs)
!
!        Introduce all element nodal coordinates
!        ---------------------------------------
         fID = putSolutionFileInWriteDataMode(trim(meshName))
         do eID = 1, self % no_of_elements
            associate(e => self % elements(eID))
            pos = POS_INIT_DATA + (e % globID-1)*5_AddrInt*SIZEOF_INT + 3_AddrInt*e % offsetIO*SIZEOF_RP
            call writeArray(fID, e % geom % x(:,0:e%Nxyz(1),0:e%Nxyz(2),0:e%Nxyz(3))*Lref, position=pos)
            end associate
         end do
         close(fid)
!
!        Close the file
!        --------------
         call SealSolutionFile(trim(meshName))

      end subroutine HexMesh_Export
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine HexMesh_ExportBoundaryMesh(self,fileName)
         implicit none
         !-arguments--------------------------------
         class(HexMesh),   intent(in)     :: self
         character(len=*), intent(in)     :: fileName          !<  Name of file containing polynomial orders to initialize
         !-local-variables--------------------------
         integer                          :: fd       ! File unit
         integer                          :: zoneID, zfID, fID
         character(len=LINE_LENGTH)       :: bMeshName
         !------------------------------------------


!
!        Create file: it will be contained in ./MESH
!        -------------------------------------------
         bMeshName = "./MESH/" // trim(removePath(getFileName(fileName))) // ".bmesh"

         open( newunit = fd , file = trim(bMeshName), action = 'write')

!
!        Write file
!        ----------
         write(fd,*) size (self % zones)

         do zoneID = 1, size (self % zones)

            write (fd,*) self % zones(zoneID) % Name
            write (fd,*) self % zones(zoneID) % no_of_faces

            do zfID=1, self % zones(zoneID) % no_of_faces
               fID = self % zones(zoneID) % faces(zFID)
               write(fd,'(I8)',advance='no') self % faces(fID) % elementIDs(1)
            end do
            write(fd,*)

            do zfID=1, self % zones(zoneID) % no_of_faces
               fID = self % zones(zoneID) % faces(zFID)
               write(fd,'(I8)',advance='no') self % faces(fID) % elementSide(1)
            end do
            write(fd,*)

         end do

         close (fd)
      end subroutine HexMesh_ExportBoundaryMesh

!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     ----------------------------
!     Export mesh orders to a file
!     ----------------------------
      subroutine HexMesh_ExportOrders(self,fileName)
         implicit none
         !------------------------------------------
         class(HexMesh),   intent(in)     :: self
         character(len=*), intent(in)     :: fileName          !<  Name of file containing polynomial orders to initialize
         !--local-variables-------------------------
         integer                          :: fd       ! File unit
         integer                          :: k
         character(len=LINE_LENGTH)       :: OrderFileName
         !--local-MPI-variables---------------------
         integer                          :: Nx(self % no_of_elements), total_Nx(self % no_of_allElements)
         integer                          :: Ny(self % no_of_elements), total_Ny(self % no_of_allElements)
         integer                          :: Nz(self % no_of_elements), total_Nz(self % no_of_allElements)
         integer                          :: globIDs(self % no_of_elements), all_globIDs(self % no_of_allElements), all_globIDs_copy(self % no_of_allElements)
         integer                          :: displ(MPI_Process % nProcs), no_of_elements_array(MPI_Process % nProcs)
         integer                          :: zID, eID, ierr

      if (  MPI_Process % doMPIAction ) then
#ifdef _HAS_MPI_
!
!        Share info with other processes
!        -------------------------------

         call mpi_allgather(self % no_of_elements, 1, MPI_INT, no_of_elements_array, 1, MPI_INT, MPI_COMM_WORLD, ierr)
!
!        Compute the displacements
!        -------------------------
         displ(1) = 0
         do zID = 1, MPI_Process % nProcs-1
            displ(zID+1) = displ(zID) + no_of_elements_array(zID)
         end do
!
!        Get global element IDs in all partitions
!        -----------------------------------------
         do eID=1, self % no_of_elements
            globIDs(eID) = self % elements(eID) % globID
         end do

         call mpi_allgatherv(globIDs, self % no_of_elements, MPI_INT, all_globIDs, no_of_elements_array , displ, MPI_INT, MPI_COMM_WORLD, ierr)
         all_globIDs_copy(:) = all_globIDs(:)
!
!        Get polynomial order in all partitions
!        ----------------------------------------
         do eID = 1, self % no_of_elements
            Nx(eID) = self % elements(eID) % Nxyz(1)
            Ny(eID) = self % elements(eID) % Nxyz(2)
            Nz(eID) = self % elements(eID) % Nxyz(3)
         enddo

         call mpi_allgatherv(Nx, self % no_of_elements, MPI_INT, total_Nx, no_of_elements_array, displ, MPI_INT, MPI_COMM_WORLD, ierr)

         call mpi_allgatherv(Ny, self % no_of_elements, MPI_INT, total_Ny, no_of_elements_array, displ, MPI_INT, MPI_COMM_WORLD, ierr)

         call mpi_allgatherv(Nz, self % no_of_elements, MPI_INT, total_Nz, no_of_elements_array, displ, MPI_INT, MPI_COMM_WORLD, ierr)

!
!        Reorganize polynomial order
!        ----------------------
         call QsortWithFriend(all_globIDs, total_Nx)
         all_globIDs(:) = all_globIDs_copy(:)

         call QsortWithFriend(all_globIDs, total_Ny)
         all_globIDs(:) = all_globIDs_copy(:)

         call QsortWithFriend(all_globIDs, total_Nz)
!
!        Create file: it will be contained in ./MESH
!        -------------------------------------------
         if ( MPI_Process % isRoot ) then
            OrderFileName = "./MESH/" // trim(removePath(getFileName(fileName))) // ".omesh"
            open( newunit = fd , FILE = TRIM(OrderFileName), ACTION = 'write')

            write(fd,*) self % no_of_allElements

            do k=1, self % no_of_allElements
               write(fd,*) total_Nx(k), total_Ny(k), total_Nz(k)
            end do

            close (fd)
         end if
#endif
      else
         OrderFileName = "./MESH/" // trim(removePath(getFileName(fileName))) // ".omesh"
         open( newunit = fd , FILE = TRIM(OrderFileName), ACTION = 'write')

         write(fd,*) self % no_of_elements

         do k=1, self % no_of_elements
            write(fd,*) self % elements(k) % Nxyz
         end do

         close (fd)

      end if

      end subroutine HexMesh_ExportOrders
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!
!     ************************************************************************
!           Save solution subroutine for the Navier-Stokes solver. It saves
!        the state vector (Q), and optionally the gradients.
!     ************************************************************************
!
     subroutine HexMesh_SaveSolution(self, iter, time, name, saveGradients, saveSensor_, saveLES_)
         use SolutionFile
         use MPI_Process_Info
         implicit none
         class(HexMesh)                         :: self
         integer,             intent(in)        :: iter
         real(kind=RP),       intent(in)        :: time
         character(len=*),    intent(in)        :: name
         logical,             intent(in)        :: saveGradients
         logical, optional,   intent(in)        :: saveSensor_
         logical, optional,   intent(in)        :: saveLES_
!
!        ---------------
!        Local variables
!        ---------------
!
         integer                          :: fid, eID, padding, nLES
         integer(kind=AddrInt)            :: pos
         real(kind=RP)                    :: refs(NO_OF_SAVED_REFS)
         real(kind=RP), allocatable       :: Q(:,:,:,:)
         logical                          :: saveSensor, saveLES
#if (!defined(NAVIERSTOKES) || !defined(INCNS))
         logical                          :: computeGradients = .true.
#endif
!
!        Gather reference quantities
!        ---------------------------
#if defined(NAVIERSTOKES)
         refs(GAMMA_REF) = thermodynamics % gamma
         refs(RGAS_REF)  = thermodynamics % R
         refs(RHO_REF)   = refValues      % rho
         refs(V_REF)     = refValues      % V
         refs(T_REF)     = refValues      % T
         refs(MACH_REF)  = dimensionless  % Mach
#elif defined(INCNS)
         refs(GAMMA_REF) = 0.0_RP
         refs(RGAS_REF)  = 0.0_RP
         refs(RHO_REF)   = refValues      % rho
         refs(V_REF)     = refValues      % V
         refs(T_REF)     = 0.0_RP
         refs(MACH_REF)  = 0.0_RP
#elif defined(ACOUSTIC)
         refs(GAMMA_REF) = thermodynamics % gamma
         refs(RGAS_REF)  = thermodynamics % R
         refs(RHO_REF)   = refValues      % rho
         refs(V_REF)     = refValues      % V
         refs(T_REF)     = refValues      % T
         refs(MACH_REF)  = dimensionless  % Mach
#else
         refs = 0.0_RP
#endif
!
!        Update the host data from the GPU
!        ---------------------------------
#ifdef _OPENACC
         call self % UpdateHostData()
#endif
!
!        Create new file
!        ---------------
         if (present(saveSensor_)) then
            saveSensor = saveSensor_
         else
            saveSensor = .false.
         end if
         if (present(saveLES_)) then
            saveLES = saveLES_
         else
            saveLES = .false.
         end if

         if (saveGradients .and. computeGradients) then
            if (saveSensor) then
               call CreateNewSolutionFile(trim(name), SOLUTION_AND_GRADIENTS_AND_SENSOR_FILE, &
                                          self % nodeType, self % no_of_allElements, iter, time, refs)
            else
               call CreateNewSolutionFile(trim(name), SOLUTION_AND_GRADIENTS_FILE, &
                                          self % nodeType, self % no_of_allElements, iter, time, refs)
            end if
            padding = NCONS + 3*NGRAD
         else
            if (saveSensor) then
               call CreateNewSolutionFile(trim(name), SOLUTION_AND_SENSOR_FILE, self % nodeType, &
                                          self % no_of_allElements, iter, time, refs)
            else
               call CreateNewSolutionFile(trim(name), SOLUTION_FILE, self % nodeType, &
                                          self % no_of_allElements, iter, time, refs)
            end if
            padding = NCONS
         end if

!
!        LES block (mu, mu_sgs, L_s), only written by the Navier-Stokes solver
!        ---------------------------------------------------------------------
         nLES = 0
#if defined(NAVIERSTOKES) && (!(SPALARTALMARAS))
         if (saveLES) nLES = NO_OF_LES_VARS
#endif
         padding = padding + nLES
!
!        Write arrays
!        ------------
         fID = putSolutionFileInWriteDataMode(trim(name))
         do eID = 1, self % no_of_elements
            associate( e => self % elements(eID) )

            allocate(Q(NCONS, 0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3)))
#ifdef FLOW
            Q(1:NCONS,:,:,:)  = e % storage % Q
#ifdef MULTIPHASE
            Q(IMP,:,:,:) = e % storage % Q(IMP,:,:,:) + e % storage % Q(IMC,:,:,:)*e % storage % mu(1,:,:,:)
#endif
#endif
#if (defined(CAHNHILLIARD) && (!defined(FLOW)))
            Q(NCONS,:,:,:) = e % storage % c(1,:,:,:)
#endif

            pos = POS_INIT_DATA + (e % globID-1)*5_AddrInt*SIZEOF_INT + 1_AddrInt*padding*e % offsetIO * SIZEOF_RP
            if (saveSensor) pos = pos + (e % globID - 1) * SIZEOF_RP
            call writeArray(fid, Q, position=pos)

            deallocate(Q)
            if ( saveGradients .and. computeGradients ) then

               allocate(Q(NGRAD,0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3)))

#ifdef FLOW
               Q(1:NCONS,:,:,:) = e % storage % U_x
#endif
#if (defined(CAHNHILLIARD) && (!defined(FLOW)))
               Q(NGRAD,:,:,:) = e % storage % c_x(1,:,:,:)
#endif
               write(fid) Q

#ifdef FLOW
               Q(1:NCONS,:,:,:) = e % storage % U_y
#endif
#if (defined(CAHNHILLIARD) && (!defined(FLOW)))
               Q(NGRAD,:,:,:) = e % storage % c_y(1,:,:,:)
#endif
               write(fid) Q

#ifdef FLOW
               Q(1:NCONS,:,:,:) = e % storage % U_z
#endif
#if (defined(CAHNHILLIARD) && (!defined(FLOW)))
               Q(NGRAD,:,:,:) = e % storage % c_z(1,:,:,:)
#endif
               write(fid) Q

               deallocate(Q)
            end if

            if (saveSensor) then
               write(fid) e % storage % sensor
            end if

#if defined(NAVIERSTOKES) && (!(SPALARTALMARAS))
            if (nLES > 0) then
               allocate(Q(1,0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3)))
               Q(1,:,:,:) = e % storage % mu_NS(1,:,:,:) ! total viscosity = mu + mu_sgs
               write(fid) Q
               Q(1,:,:,:) = e % storage % mu_turb_NS(:,:,:) !mu_sgs
               write(fid) Q
               Q(1,:,:,:) = e % storage % LS_NS(:,:,:)   ! SGS length scale L_s
               write(fid) Q
               deallocate(Q)
            end if
#endif

            end associate
         end do
         close(fid)
!
!        Close the file
!        --------------
         call SealSolutionFile(trim(name))

      end subroutine HexMesh_SaveSolution

      subroutine HexMesh_SaveLambVector(self, iter, time, name, controlVariables)
         use mainKeywordsModule, only: saveLambVectorKey, saveLambVectorDivergenceKey, LambVectorCubeKey
         use FileReadingUtilities, only: GetRealArrayFromString
         implicit none
         class(HexMesh)                         :: self
         integer,             intent(in)        :: iter
         real(kind=RP),       intent(in)        :: time
         character(len=*),    intent(in)        :: name
         TYPE(FTValueDictionary), optional, intent(in)    :: controlVariables

         ! Local variables
         real(rp) :: cubeCoords(6) ! [x0, x1, y0, y1, z0, z1]
         logical  :: saveLamb, saveDivergence

         saveLamb       = .true.
         saveDivergence = .false.
         if ( present(controlVariables) ) then
            saveLamb       = controlVariables % logicalValueForKey(saveLambVectorKey)
            saveDivergence = controlVariables % logicalValueForKey(saveLambVectorDivergenceKey)
         end if
         if ( .not. (saveLamb .or. saveDivergence) ) return

#if !(defined(NAVIERSTOKES) || defined(INCNS) || defined(MULTIPHASE))
         print *, "The Lamb vector and its divergence can only be saved with the NS, NSSA, iNS and MU solvers."
         errorMessage(STD_OUT)
         error stop
#else
         call self % UpdateHostData()

         if ( present(controlVariables) .and. controlVariables % containsKey(LambVectorCubeKey)) then
            ! Read cube coordinates
            cubeCoords = GetRealArrayFromString( controlVariables % StringValueForKey(LambVectorCubeKey,requestedLength = LINE_LENGTH))
            if (size(cubeCoords) .ne. 6) then
               print *, "ERROR: size(cubeCoords) != 6"
               print *, "Cube coordinates read: ", cubeCoords
               print *, "[x0, x1, y0, y1, z0, z1] is expected."
               error stop
            end if
            call HexMesh_SaveLambVector_subregion(self, iter, time, name, cubeCoords, saveLamb, saveDivergence)
         else
            call HexMesh_SaveLambVector_all(self, iter, time, name, saveLamb, saveDivergence)
         end if
#endif

      end subroutine HexMesh_SaveLambVector

#if defined(NAVIERSTOKES) || defined(INCNS) || defined(MULTIPHASE)

      subroutine HexMesh_SaveLambVector_all(self, iter, time, name, saveLamb, saveDivergence)
         use SolutionFile
         use MPI_Process_Info
         use MappedGeometryClass, only: vCross, ComputeVorticity
#if (defined(NAVIERSTOKES) && !(defined(SPALARTALMARAS)) )
         use VariableConversion_NS, only: getVelocityGradients_STATE, Pressure
#elif (defined(NAVIERSTOKES) && (defined(SPALARTALMARAS)) )
         use VariableConversion_NSSA, only: getVelocityGradients_STATE, Pressure
#elif defined(INCNS)
         use VariableConversion_iNS, only: getVelocityGradients
#elif defined(MULTIPHASE)
         use VariableConversion_MU, only: getVelocityGradients
         use FluidData_MU, only: dimensionless
#endif
         implicit none
         class(HexMesh)                         :: self
         integer,             intent(in)        :: iter
         real(kind=RP),       intent(in)        :: time
         character(len=*),    intent(in)        :: name
         logical,             intent(in)        :: saveLamb, saveDivergence
!
!        ---------------
!        Local variables
!        ---------------
!
         integer                          :: fid, fidDiv, eID
         integer(kind=AddrInt)            :: pos, posDiv
         character(len=LINE_LENGTH)       :: fileName, fileNameDiv
         real(kind=RP)                    :: refs(NO_OF_SAVED_REFS)
         real(kind=RP), allocatable       :: Q(:,:,:,:), divLamb(:,:,:,:)
         integer                          :: i, j, k
         real(kind=RP), dimension(NDIM)   :: vorticity, velocity, LambVector
         real(kind=RP), dimension(NDIM)   :: gradvel_x, gradvel_y, gradvel_z
!
!        Gather reference quantities
!        ---------------------------
#if defined(NAVIERSTOKES)
         refs(GAMMA_REF) = thermodynamics % gamma
         refs(RGAS_REF)  = thermodynamics % R
         refs(RHO_REF)   = refValues      % rho
         refs(V_REF)     = refValues      % V
         refs(T_REF)     = refValues      % T
         refs(MACH_REF)  = dimensionless  % Mach
#elif defined(INCNS)
         refs(GAMMA_REF) = 0.0_RP
         refs(RGAS_REF)  = 0.0_RP
         refs(RHO_REF)   = refValues      % rho
         refs(V_REF)     = refValues      % V
         refs(T_REF)     = 0.0_RP
         refs(MACH_REF)  = 0.0_RP
#else
         refs = 0.0_RP
#endif
!
!        Create new file
!        ---------------
         if (saveLamb) then
            WRITE(filename,'(2A,I10.10,A)')  TRIM(getFileName(name)),'_',iter,'.Lamb.hsol'
            call CreateNewSolutionFile(trim(filename), SOLUTION_FILE, self % nodeType, &
                                       self % no_of_allElements, iter, time, refs)
            fID = putSolutionFileInWriteDataMode(trim(filename))
         end if
         if (saveDivergence) then
            WRITE(fileNameDiv,'(2A,I10.10,A)')  TRIM(getFileName(name)),'_',iter,'.divLamb.hsol'
            call CreateNewSolutionFile(trim(fileNameDiv), SOLUTION_FILE, self % nodeType, &
                                       self % no_of_allElements, iter, time, refs)
            fidDiv = putSolutionFileInWriteDataMode(trim(fileNameDiv))
         end if
!
!        Write arrays
!        ------------
         do eID = 1, self % no_of_elements
            associate( e => self % elements(eID) )
               pos = POS_INIT_DATA + (e % globID-1)*5_AddrInt*SIZEOF_INT + 1_AddrInt*NDIM*e % offsetIO*SIZEOF_RP
               posDiv = POS_INIT_DATA + (e % globID-1)*5_AddrInt*SIZEOF_INT + 1_AddrInt*e % offsetIO*SIZEOF_RP
               allocate(Q(NDIM, 0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3)))

               do k = 0, e % Nxyz(3)   ; do j = 0, e % Nxyz(2)    ; do i = 0, e % Nxyz(1)
#if defined(NAVIERSTOKES)
                  call getVelocityGradients_State(e % storage % Q(:,i,j,k), e % storage % U_x(:,i,j,k), e % storage % U_y(:,i,j,k), e % storage % U_z(:,i,j,k), gradvel_x, gradvel_y, gradvel_z)
                  velocity = e % storage % Q(IRHOU:IRHOW,i,j,k) / e % storage % Q(IRHO,i,j,k)
#elif defined(INCNS)
                  call getVelocityGradients(e % storage % Q(:,i,j,k), e % storage % U_x(:,i,j,k), e % storage % U_y(:,i,j,k), e % storage % U_z(:,i,j,k), gradvel_x, gradvel_y, gradvel_z)                  
                  velocity = e % storage % Q(INSRHOU:INSRHOW,i,j,k) / e % storage % Q(INSRHO,i,j,k)
#elif defined(MULTIPHASE)
                  call getVelocityGradients(e % storage % Q(:,i,j,k), e % storage % U_x(:,i,j,k), e % storage % U_y(:,i,j,k), e % storage % U_z(:,i,j,k), dimensionless, gradvel_x, gradvel_y, gradvel_z)
                  e % storage % rho(i,j,k) = dimensionless % rho(2) + (dimensionless % rho(1)-dimensionless % rho(2)) * e % storage % Q(IMC,i,j,k)
                  e % storage % rho(i,j,k) = min(max(e % storage % rho(i,j,k), dimensionless % rho_min),dimensionless % rho_max)
                  velocity = e % storage % Q(IMSQRHOU:IMSQRHOW,i,j,k) / sqrt( e % storage % rho(i,j,k) )
#endif
                  call ComputeVorticity(gradvel_x, gradvel_y, gradvel_z, vorticity)                  
                  call vCross(velocity, vorticity, LambVector)
                  Q(:,i,j,k) = LambVector
               end do                  ; end do                   ; end do

               if (saveLamb) call writeArray(fid, Q, position=pos)

               if (saveDivergence) then
                  allocate(divLamb(1, 0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3)))
                  call ComputeLambVectorDivergence(e, Q, divLamb)
                  call writeArray(fidDiv, divLamb, position=posDiv)
                  deallocate(divLamb)
               end if

               deallocate(Q)
            end associate
         end do
!
!        Close the files
!        ---------------
         if (saveLamb) then
            close(fid)
            call SealSolutionFile(trim(filename))
         end if

         if (saveDivergence) then
            close(fidDiv)
            call SealSolutionFile(trim(fileNameDiv))
         end if

      end subroutine HexMesh_SaveLambVector_all

      subroutine HexMesh_SaveLambVector_subregion(self, iter, time, name, cubeCoords, saveLamb, saveDivergence)
         use SolutionFile
         use MPI_Process_Info
         use MappedGeometryClass, only: vCross, ComputeVorticity
#if (defined(NAVIERSTOKES) && !(defined(SPALARTALMARAS)) )
         use VariableConversion_NS, only: getVelocityGradients_STATE, Pressure
#elif (defined(NAVIERSTOKES) && (defined(SPALARTALMARAS)) )
         use VariableConversion_NSSA, only: getVelocityGradients_STATE, Pressure
#elif defined(INCNS)
         use VariableConversion_iNS, only: getVelocityGradients
#elif defined(MULTIPHASE)
         use VariableConversion_MU, only: getVelocityGradients
         use FluidData_MU, only: dimensionless
#endif
         implicit none
         class(HexMesh)                         :: self
         integer,             intent(in)        :: iter
         real(kind=RP),       intent(in)        :: time
         character(len=*),    intent(in)        :: name
         real(rp),            intent(in)        :: cubeCoords(6) ! [x0, x1, y0, y1, z0, z1]
         logical,             intent(in)        :: saveLamb, saveDivergence

!
!        ---------------
!        Local variables
!        ---------------
!
         integer                          :: fid, fidDiv, eID, ierr
         integer(kind=AddrInt)            :: pos, posDiv
         character(len=LINE_LENGTH)       :: fileName, fileNameDiv
         real(kind=RP)                    :: refs(NO_OF_SAVED_REFS)
         real(kind=RP), allocatable       :: Q(:,:,:,:), divLamb(:,:,:,:)
         integer                          :: i, j, k
         real(kind=RP), dimension(NDIM)   :: vorticity, velocity, LambVector
         real(kind=RP), dimension(NDIM)   :: gradvel_x, gradvel_y, gradvel_z

         integer :: local_dofs, global_dofs_offset, all_elements_inside, n_elements_before
         integer, allocatable :: elementsInside(:)

         !
         ! Compute the elements inside the region (cube)
         !
         call self % findElementsInsideCube(cubeCoords, elementsInside)
         !
         ! Compute offset
         !
         local_dofs = 0
         do eID = 1, size(elementsInside)
            associate(e => self % elements(elementsInside(eID)))
            local_dofs = local_dofs + product( e % Nxyz + 1)
            end associate
         end do
         global_dofs_offset = 0
         all_elements_inside = size(elementsInside)
         n_elements_before = 0
         if ( MPI_Process % doMPIAction ) then
#ifdef _HAS_MPI_
            call mpi_exscan(local_dofs, global_dofs_offset, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD, ierr)
            call mpi_exscan(size(elementsInside), n_elements_before, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD, ierr)
            call mpi_allreduce(size(elementsInside), all_elements_inside, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD, ierr)
#endif
         end if
         if ( MPI_Process % isRoot ) then
            global_dofs_offset = 0
            n_elements_before = 0
         end if
         !
         ! Write the file
         !
         ! Gather reference quantities
#if defined(NAVIERSTOKES)
         refs(GAMMA_REF) = thermodynamics % gamma
         refs(RGAS_REF)  = thermodynamics % R
         refs(RHO_REF)   = refValues      % rho
         refs(V_REF)     = refValues      % V
         refs(T_REF)     = refValues      % T
         refs(MACH_REF)  = dimensionless  % Mach
#elif defined(INCNS)
         refs(GAMMA_REF) = 0.0_RP
         refs(RGAS_REF)  = 0.0_RP
         refs(RHO_REF)   = refValues      % rho
         refs(V_REF)     = refValues      % V
         refs(T_REF)     = 0.0_RP
         refs(MACH_REF)  = 0.0_RP
#else
         refs = 0.0_RP
#endif
         ! Create new file
         if (saveLamb) then
            WRITE(filename,'(2A,I10.10,A)')  TRIM(getFileName(name)),'_',iter,'.Lamb.hsol'
            call CreateNewSolutionFile(trim(filename), SOLUTION_FILE, self % nodeType, &
                                       all_elements_inside, iter, time, refs)
            fID = putSolutionFileInWriteDataMode(trim(filename))
         end if
         if (saveDivergence) then
            WRITE(fileNameDiv,'(2A,I10.10,A)')  TRIM(getFileName(name)),'_',iter,'.divLamb.hsol'
            call CreateNewSolutionFile(trim(fileNameDiv), SOLUTION_FILE, self % nodeType, &
                                       all_elements_inside, iter, time, refs)
            fidDiv = putSolutionFileInWriteDataMode(trim(fileNameDiv))
         end if

         ! Write array to file
         do eID = 1, size(elementsInside)
            associate( e => self % elements(elementsInside(eID)) )
               pos = POS_INIT_DATA + n_elements_before*5_AddrInt*SIZEOF_INT + 1_AddrInt*global_dofs_offset*NDIM*SIZEOF_RP
               posDiv = POS_INIT_DATA + n_elements_before*5_AddrInt*SIZEOF_INT + 1_AddrInt*global_dofs_offset*SIZEOF_RP
               n_elements_before  = n_elements_before + 1
               global_dofs_offset = global_dofs_offset + product(e % Nxyz + 1)

               ! Write the Lamb vector
               allocate(Q(NDIM, 0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3)))
               do k = 0, e % Nxyz(3)   ; do j = 0, e % Nxyz(2)    ; do i = 0, e % Nxyz(1)
#if defined(NAVIERSTOKES)
                  call getVelocityGradients_State(e % storage % Q(:,i,j,k), e % storage % U_x(:,i,j,k), e % storage % U_y(:,i,j,k), e % storage % U_z(:,i,j,k), gradvel_x, gradvel_y, gradvel_z)
                  velocity = e % storage % Q(IRHOU:IRHOW,i,j,k) / e % storage % Q(IRHO,i,j,k)
#elif defined(INCNS)
                  call getVelocityGradients(e % storage % Q(:,i,j,k), e % storage % U_x(:,i,j,k), e % storage % U_y(:,i,j,k), e % storage % U_z(:,i,j,k), gradvel_x, gradvel_y, gradvel_z)                  
                  velocity = e % storage % Q(INSRHOU:INSRHOW,i,j,k) / e % storage % Q(INSRHO,i,j,k)
#elif defined(MULTIPHASE)
                  call getVelocityGradients(e % storage % Q(:,i,j,k), e % storage % U_x(:,i,j,k), e % storage % U_y(:,i,j,k), e % storage % U_z(:,i,j,k), dimensionless, gradvel_x, gradvel_y, gradvel_z)
                  e % storage % rho(i,j,k) = dimensionless % rho(2) + (dimensionless % rho(1)-dimensionless % rho(2)) * e % storage % Q(IMC,i,j,k)
                  e % storage % rho(i,j,k) = min(max(e % storage % rho(i,j,k), dimensionless % rho_min),dimensionless % rho_max)
                  velocity = e % storage % Q(IMSQRHOU:IMSQRHOW,i,j,k) / sqrt( e % storage % rho(i,j,k) )
#endif
                  call ComputeVorticity(gradvel_x, gradvel_y, gradvel_z, vorticity)                  
                  call vCross(velocity, vorticity, LambVector)
                  Q(:,i,j,k) = LambVector
               end do                  ; end do                   ; end do

               if (saveLamb) call writeArray(fid, Q, position=pos)
               if (saveDivergence) then
                  allocate(divLamb(1, 0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3)))
                  call ComputeLambVectorDivergence(e, Q, divLamb)
                  call writeArray(fidDiv, divLamb, position=posDiv)
                  deallocate(divLamb)
               end if
               deallocate(Q)
            end associate
         end do
         ! Close the files
         if (saveLamb) then
            close(fid)
            call SealSolutionFile(trim(filename))
         end if

         if (saveDivergence) then
            close(fidDiv)
            call SealSolutionFile(trim(fileNameDiv))
         end if

      end subroutine HexMesh_SaveLambVector_subregion
#endif

      subroutine ComputeLambVectorDivergence(e, L, divL)
!
!        Element-local divergence, same chain rule as HexElement_ComputeLocalGradient:
!           div(L) = (1/J) \sum_i Ja^i \cdot \partial L / \partial \xi^i
!        It is discontinuous across element interfaces.
!
         implicit none
         type(Element), intent(in)  :: e
         real(kind=RP), intent(in)  :: L(1:, 0:, 0:, 0:)
         real(kind=RP), intent(out) :: divL(1:, 0:, 0:, 0:)
!
!        ---------------
!        Local variables
!        ---------------
!
         integer        :: i, j, k, m
         real(kind=RP)  :: L_xi(NDIM), L_eta(NDIM), L_zeta(NDIM)

         associate( N => e % Nxyz, &
                    D_xi   => NodalStorage(e % Nxyz(1)) % D, &
                    D_eta  => NodalStorage(e % Nxyz(2)) % D, &
                    D_zeta => NodalStorage(e % Nxyz(3)) % D )

         do k = 0, N(3) ; do j = 0, N(2) ; do i = 0, N(1)
            L_xi = 0.0_RP
            do m = 0, N(1)
               L_xi = L_xi + L(:,m,j,k) * D_xi(i,m)
            end do

            L_eta = 0.0_RP
            do m = 0, N(2)
               L_eta = L_eta + L(:,i,m,k) * D_eta(j,m)
            end do

            L_zeta = 0.0_RP
            do m = 0, N(3)
               L_zeta = L_zeta + L(:,i,j,m) * D_zeta(k,m)
            end do

            divL(1,i,j,k) = (  dot_product(e % geom % jGradXi(:,i,j,k),   L_xi)   &
                             + dot_product(e % geom % jGradEta(:,i,j,k),  L_eta)  &
                             + dot_product(e % geom % jGradZeta(:,i,j,k), L_zeta) ) &
                            * e % geom % InvJacobian(i,j,k)
         end do         ; end do         ; end do

         end associate

      end subroutine ComputeLambVectorDivergence

#if defined(NAVIERSTOKES)
      subroutine HexMesh_SaveStatistics(self, iter, time, name, saveGradients)
         use SolutionFile
         implicit none
         class(HexMesh),      intent(in)        :: self
         integer,             intent(in)        :: iter
         real(kind=RP),       intent(in)        :: time
         character(len=*),    intent(in)        :: name
         logical,             intent(in)        :: saveGradients
!
!        ---------------
!        Local variables
!        ---------------
!
         integer                          :: fid, eID
         integer                          :: no_stat_s
         integer(kind=AddrInt)            :: pos
         real(kind=RP)                    :: refs(NO_OF_SAVED_REFS) 
         real(kind=RP), allocatable       :: Q(:,:,:,:)
!
!        Gather reference quantities
!        ---------------------------
         refs(GAMMA_REF) = thermodynamics % gamma
         refs(RGAS_REF)  = thermodynamics % R
         refs(RHO_REF)   = refValues      % rho
         refs(V_REF)     = refValues      % V
         refs(T_REF)     = refValues      % T
         refs(MACH_REF)  = dimensionless  % Mach

!
!        Update the host data from the GPU
!        ---------------------------------
#ifdef _OPENACC
         call self % UpdateHostStatistics()
#endif
!        Create new file
!        ---------------
         call CreateNewSolutionFile(trim(name),STATS_FILE, self % nodeType, self % no_of_allElements, iter, time, refs)
!
!        Write arrays
!        ------------
         fID = putSolutionFileInWriteDataMode(trim(name))
         do eID = 1, self % no_of_elements
            associate( e => self % elements(eID) )
            pos = POS_INIT_DATA + (e % globID-1)*5_AddrInt*SIZEOF_INT + 1_AddrInt*no_of_stats_variables*e % offsetIO*SIZEOF_RP
            no_stat_s = no_of_reynolds_variables
            if (no_stat_s > 0) then
               call writeArray(fid, e % storage % stats % data(1:no_stat_s,:,:,:), position=pos)
            end if
            allocate(Q(NCONS, 0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3)))
            Q(1:NCONS,:,:,:) = e % storage % stats % data(no_stat_s+1:no_stat_s+NCONS,:,:,:)
            if (no_stat_s == 0) then
               call writeArray(fid, Q, position=pos)
            else
               write(fid) Q
            end if
            deallocate(Q)
            if (no_of_favre_variables > 0) then
               allocate(Q(no_of_favre_variables, 0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3)))
               Q(1:no_of_favre_variables,:,:,:) = e % storage % stats % data(no_stat_s+NCONS+1:no_stat_s+NCONS+no_of_favre_variables,:,:,:)
               write(fid) Q
               deallocate(Q)
            end if
            if ( saveGradients .and. computeGradients ) then
               allocate(Q(NGRAD,0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3)))
               ! UX
               Q(1:NGRAD,:,:,:) = e % storage % stats % data(no_stat_s+NCONS+no_of_favre_variables+1:no_stat_s+NCONS+no_of_favre_variables+NGRAD,:,:,:)
               write(fid) Q
               ! UY
               Q(1:NGRAD,:,:,:) = e % storage % stats % data(no_stat_s+NCONS+no_of_favre_variables+1+NGRAD:no_stat_s+NCONS+no_of_favre_variables+2*NGRAD,:,:,:)
               write(fid) Q
               ! UZ
               Q(1:NGRAD,:,:,:) = e % storage % stats % data(no_stat_s+NCONS+no_of_favre_variables+1+2*NGRAD:no_stat_s+NCONS+no_of_favre_variables+3*NGRAD,:,:,:)
               write(fid) Q
               deallocate(Q)
            end if
!           LES SGS block, stored last in data (after the gradient slots, if allocated)
            if (no_of_sgs_variables > 0) then
               write(fid) e % storage % stats % data(no_of_stats_variables-no_of_sgs_variables+1:no_of_stats_variables,:,:,:)
            end if
            end associate
         end do
         close(fid)
!
!        Close the file
!        --------------
         call SealSolutionFile(trim(name))

      end subroutine HexMesh_SaveStatistics

#endif

#if defined(INCNS)
      subroutine HexMesh_SaveStatistics(self, iter, time, name, saveGradients)
         use SolutionFile
         implicit none
         class(HexMesh),      intent(in)        :: self
         integer,             intent(in)        :: iter
         real(kind=RP),       intent(in)        :: time
         character(len=*),    intent(in)        :: name
         logical,             intent(in)        :: saveGradients
!
!        ---------------
!        Local variables
!        ---------------
!
         integer                          :: fid, eID
         integer                          :: no_stat_s
         integer(kind=AddrInt)            :: pos
         real(kind=RP)                    :: refs(NO_OF_SAVED_REFS) 
         real(kind=RP), allocatable       :: Q(:,:,:,:)
!
!        Gather reference quantities (//# I COPIED THESE VERBATIM. Do I reaaly need these?)
!        ---------------------------

         refs(GAMMA_REF) = 0.0_RP
         refs(RGAS_REF)  = 0.0_RP
         refs(RHO_REF)   = refValues      % rho
         refs(V_REF)     = refValues      % V
         refs(T_REF)     = 0.0_RP
         refs(MACH_REF)  = 0.0_RP

!
!        Update the host data from the GPU
!        ---------------------------------
#ifdef _OPENACC
         call self % UpdateHostStatistics()
#endif
!        Create new file
!        ---------------
         call CreateNewSolutionFile(trim(name),STATS_FILE, self % nodeType, self % no_of_allElements, iter, time, refs)
!
!        Write arrays
!        ------------
         fID = putSolutionFileInWriteDataMode(trim(name))
         do eID = 1, self % no_of_elements
            associate( e => self % elements(eID) )
            pos = POS_INIT_DATA + (e % globID-1)*5_AddrInt*SIZEOF_INT + no_of_stats_variables*e % offsetIO*SIZEOF_RP
            no_stat_s = no_of_reynolds_variables
            if (no_stat_s > 0) then
               call writeArray(fid, e % storage % stats % data(1:no_stat_s,:,:,:), position=pos)
            end if
            allocate(Q(NCONS, 0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3)))
            Q(1:NCONS,:,:,:) = e % storage % stats % data(no_stat_s+1:no_stat_s+NCONS,:,:,:)
            if (no_stat_s == 0) then
               call writeArray(fid, Q, position=pos)
            else
               write(fid) Q
            end if
            deallocate(Q)
            if (no_of_favre_variables > 0) then
               allocate(Q(no_of_favre_variables, 0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3)))
               Q(1:no_of_favre_variables,:,:,:) = e % storage % stats % data(no_stat_s+NCONS+1:no_stat_s+NCONS+no_of_favre_variables,:,:,:)
               write(fid) Q
               deallocate(Q)
            end if
            if ( saveGradients .and. computeGradients ) then
               allocate(Q(NGRAD,0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3)))
               ! UX
               Q(1:NGRAD,:,:,:) = e % storage % stats % data(no_stat_s+NCONS+no_of_favre_variables+1:no_stat_s+NCONS+no_of_favre_variables+NGRAD,:,:,:)
               write(fid) Q
               ! UY
               Q(1:NGRAD,:,:,:) = e % storage % stats % data(no_stat_s+NCONS+no_of_favre_variables+1+NGRAD:no_stat_s+NCONS+no_of_favre_variables+2*NGRAD,:,:,:)
               write(fid) Q
               ! UZ
               Q(1:NGRAD,:,:,:) = e % storage % stats % data(no_stat_s+NCONS+no_of_favre_variables+1+2*NGRAD:no_stat_s+NCONS+no_of_favre_variables+3*NGRAD,:,:,:)
               write(fid) Q
               deallocate(Q)
            end if
!           LES SGS block, stored last in data (after the gradient slots, if allocated)
            if (no_of_sgs_variables > 0) then
               write(fid) e % storage % stats % data(no_of_stats_variables-no_of_sgs_variables+1:no_of_stats_variables,:,:,:)
            end if
            end associate
         end do
         close(fid)
!
!        Close the file
!        --------------
         call SealSolutionFile(trim(name))

      end subroutine HexMesh_SaveStatistics

#endif

#if defined(NAVIERSTOKES) || defined(INCNS)

      subroutine HexMesh_ResetStatistics(self)
         implicit none
         class(HexMesh)       :: self
!
!        ---------------
!        Local variables
!        ---------------
!
         integer     :: eID
         !$acc kernels present(self)
         do eID = 1, self % no_of_elements
            self % elements(eID) % storage % stats % data = 0.0_RP
         end do
         !$acc end kernels

      end subroutine HexMesh_ResetStatistics
#endif
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     -----------------------------------------------------------------------------------
!     Subroutine to load a solution for restart using the information in the control file
!     -----------------------------------------------------------------------------------
      subroutine HexMesh_LoadSolutionForRestart( self, controlVariables, initial_iteration, initial_time, loadFromNSSA )
         use mainKeywordsModule, only: restartFileNameKey
         use FileReaders       , only: ReadOrderFile
         implicit none
         !-arguments-----------------------------------------------
         class(HexMesh)                       :: self
         type(FTValueDictionary), intent(in)  :: controlVariables
         logical                , intent(in)  :: loadFromNSSA
         integer                , intent(out) :: initial_iteration
         real(kind=RP)          , intent(out) :: initial_time
         !-local-variables-----------------------------------------
         character(len=LINE_LENGTH)           :: fileName
         character(len=LINE_LENGTH)           :: orderFileName
         integer, allocatable                 :: Nx(:), Ny(:), Nz(:)
         type(HexMesh), target                :: auxMesh
         integer                              :: NDOF, eID
         logical                              :: with_gradients
#if (!defined(NAVIERSTOKES)) || (!defined(INCNS)) || (!defined(MULTIPHASE))
         logical                          :: computeGradients = .true.
#endif
         !---------------------------------------------------------

         fileName = controlVariables % stringValueForKey(restartFileNameKey,requestedLength = LINE_LENGTH)

!
!        *****************************************************
!        The restart polynomial orders are different to self's
!        *****************************************************
!
         if ( controlVariables % containsKey("restart polorder")        .or. &
              controlVariables % containsKey("restart polorder file") ) then


!           Read the polynomial order of the solution to be loaded
!           ------------------------------------------------------

            if ( controlVariables % containsKey("restart polorder") ) then
               allocate ( Nx(self % no_of_allElements) , Ny(self % no_of_allElements) , Nz(self % no_of_allElements) )
               Nx = controlVariables % integerValueForKey ("restart polorder")
               Ny = Nx
               Nz = Nx
            elseif ( controlVariables % containsKey("restart polorder file") ) then
               orderFileName = controlVariables % stringValueForKey("restart polorder file",requestedLength = LINE_LENGTH)
               call ReadOrderFile(trim(orderFileName), Nx, Ny, Nz)
            end if

            if ( controlVariables % containsKey("restart nodetype") ) then
               select case ( trim(controlVariables % stringValueForKey("restart nodetype",requestedLength = LINE_LENGTH)) )
               case("Gauss")
                  auxMesh % nodeType = 1
               case("Gauss-Lobatto")
                  auxMesh % nodeType = 2
               end select
            else
               auxMesh % nodeType = self % nodeType
            end if
!
!           Construct an auxiliary mesh to read the solution
!           -----------------------------------------------

            auxMesh % no_of_elements = self % no_of_elements
            auxMesh % no_of_allElements = self % no_of_allElements
            allocate ( auxMesh % elements (self % no_of_elements) )
            allocate ( auxMesh % Nx (self % no_of_elements) )
            allocate ( auxMesh % Ny (self % no_of_elements) )
            allocate ( auxMesh % Nz (self % no_of_elements) )

            NDOF = 0
            do eID = 1, self % no_of_elements
               associate ( e_aux => auxMesh % elements(eID), &
                           e     =>    self % elements(eID) )
               auxMesh % Nx(eID) = Nx (e % globID)
               auxMesh % Ny(eID) = Ny (e % globID)
               auxMesh % Nz(eID) = Nz (e % globID)
               e_aux % globID = e % globID
               e_aux % Nxyz = [Nx(e % globID) , Ny(e % globID) , Nz(e % globID)]
               NDOF = NDOF + (Nx(e % globID) + 1) * (Ny(e % globID) + 1) * (Nz(e % globID) + 1)               ! TODO: change for new NDOF             
               end associate
            end do

            call auxMesh % PrepareForIO
            call auxMesh % AllocateStorage (NDOF, controlVariables,computeGradients,.FALSE.)
            call auxMesh % storage % pointStorage
            do eID = 1, auxMesh % no_of_elements
               auxMesh % elements(eID) % storage => auxMesh % storage % elements(eID)
            end do

!           Read the solution in the auxiliary mesh and interpolate to current mesh
!           ----------------------------------------------------------------------

            call auxMesh % LoadSolution ( fileName, initial_iteration, initial_time , with_gradients, loadFromNSSA=loadFromNSSA )
            do eID=1, self % no_of_elements
               call auxMesh % storage % elements (eID) % InterpolateSolution (self % storage % elements(eID), auxMesh % nodeType , with_gradients)
            end do

!           Clean up
!           --------

            do eID = 1, auxMesh % no_of_elements
               call auxMesh % elements(eID) % storage % destruct
            end do
            call auxMesh % storage % destruct
            deallocate (auxMesh % elements)

            if ( controlVariables % containsKey("get discretization error of") ) call GetDiscretizationError(self,controlVariables)
!
!        *****************************************************
!        The restart polynomial orders are the same as in self
!        *****************************************************
!
         else
            call self % LoadSolution ( fileName, initial_iteration, initial_time, loadFromNSSA=loadFromNSSA )
         end if

      end subroutine HexMesh_LoadSolutionForRestart
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     ----------------------------------------------
!     Subroutine to load a solution (*.hsol) in self
!     ----------------------------------------------
      subroutine HexMesh_LoadSolution( self, fileName, initial_iteration, initial_time , with_gradients, loadFromNSSA)
         IMPLICIT NONE
         CLASS(HexMesh)                  :: self
         character(len=*)                :: fileName
         integer           , intent(out) :: initial_iteration
         real(kind=RP)     , intent(out) :: initial_time
         logical, optional , intent(out) :: with_gradients
         logical, optional , intent(in)  :: loadFromNSSA

!
!        ---------------
!        Local variables
!        ---------------
!
         INTEGER                        :: fID, eID, fileType, no_of_elements, flag, nodetype
         integer                        :: padding, nLES
         integer(kind=AddrInt)          :: pos, fsize_bytes
         integer                        :: Nxp1, Nyp1, Nzp1, no_of_eqs, array_rank, expectedNoEqs
         real(kind=RP), allocatable     :: Q(:,:,:,:)
         character(len=SOLFILE_STR_LEN) :: rstName
         logical                        :: gradients
         logical                        :: NS_from_NSSA
         logical                        :: has_sensor

         gradients = .FALSE.
         has_sensor = .FALSE.
         if (present(loadFromNSSA)) then
             NS_from_NSSA = loadFromNSSA
         else
             NS_from_NSSA = .FALSE.
         end if 
         expectedNoEqs = NCONS
!
!        Get the file title
!        ------------------
         rstName = getSolutionFileName(trim(fileName))
!
!        Get the file type
!        -----------------
         fileType = getSolutionFileType(trim(fileName))

         select case (fileType)
         case(MESH_FILE)
            print*, "The selected restart file is a mesh file"
            errorMessage(STD_OUT)
            error stop

         case(SOLUTION_FILE)
            padding = 1*NCONS

         case(SOLUTION_AND_SENSOR_FILE)
            padding = 1*NCONS
            has_sensor = .TRUE.

         case(SOLUTION_AND_GRADIENTS_FILE)
            padding = NCONS + 3 * NGRAD
            gradients = .TRUE.

         case(SOLUTION_AND_GRADIENTS_AND_SENSOR_FILE)
            padding = NCONS + 3 * NGRAD
            gradients = .TRUE.
            has_sensor = .TRUE.

         case(STATS_FILE)
            print*, "The selected restart file is a statistics file"
            errorMessage(STD_OUT)
            error stop
         case default
            print*, "Unknown restart file format"
            errorMessage(STD_OUT)
            error stop
         end select
         if (NS_from_NSSA) then
             expectedNoEqs = NCONS + 1
             if (gradients) then
                 ! add 1 as NNSA has one more NCONS, and 3 as has one more NGRAD, the whole will be padding = (NCONS + 1) + 3*(NGRAD+1)
                 padding = padding + 1 + 3
             else
                 padding = padding + 1
             end if
         end if
!
!        LES block ("save les with solution"), not recorded in the file type: found from the layout
!        ------------------------------------------------------------------------------------------
         nLES = getSolutionFileNoOfLESVars(trim(fileName), padding, merge(1, 0, has_sensor))
         if ( nLES .lt. 0 ) then
            write(STD_OUT,'(A,A,A)') 'Error reading restart: could not determine the layout of "', trim(fileName), '".'
            errorMessage(STD_OUT)
            error stop
         end if
         padding = padding + nLES
!
!        Get the node type
!        -----------------
         nodeType = getSolutionFileNodeType(trim(fileName))

         if ( nodeType .ne. self % nodeType ) then
            print*, "WARNING: Solution file uses a different discretization nodes than the mesh."
            print*, "Add restart polorder = (Pol order in your restart file) in the control file if you want interpolation routines to be used."
            print*, "If restart polorder is not specified the values in the original set of nodes are loaded into the new nodes without interpolation."
            errorMessage(STD_OUT)
         end if
!
!        Read the number of elements
!        ---------------------------
         no_of_elements = getSolutionFileNoOfElements(trim(fileName))

         if ( no_of_elements .ne. self % no_of_allElements ) then
            write(STD_OUT,'(A,A)') "The number of elements stored in the restart file ", &
                                   "do not match that of the mesh file"
            errorMessage(STD_OUT)
            error stop
         end if
!
!        Read the initial iteration and time
!        -----------------------------------
         call getSolutionFileTimeAndITeration(trim(fileName), initial_iteration, initial_time)
!
!        Read the terminator indicator
!        -----------------------------
         flag = getSolutionFileDataInitFlag(trim(fileName))

         if ( flag .ne. BEGINNING_DATA ) then
            print*, "Beginning data flag was not found in the file."
            errorMessage(STD_OUT)
            error stop
         end if
!
!        Read elements data
!        ------------------
         fID = putSolutionFileInReadDataMode(trim(fileName))
!
!        Get file size for position validation
!        -------------------------------------
         inquire(unit=fID, size=fsize_bytes)
         do eID = 1, size(self % elements)
            associate( e => self % elements(eID) )
            pos = POS_INIT_DATA  + (e % globID - 1_AddrInt) * 5_AddrInt * SIZEOF_INT   + 1_AddrInt * padding * e % offsetIO * SIZEOF_RP
            if (has_sensor) pos = pos + (e % globID - 1_AddrInt) * SIZEOF_RP
!
!           Guard: POS must be >= 1 and must not exceed the file size
!           --------------------------------------------------------
            if (pos < 1_AddrInt) then
               write(STD_OUT,'(A, I0)') "Error reading restart: invalid POS=", pos
               error stop
            end if
            if (pos > fsize_bytes) then
               write(STD_OUT,'(A, I0, A, I0)') "Error reading restart: POS=", pos, " exceeds file size=", fsize_bytes
               error stop
            end if
            read(fID, pos=pos) array_rank
            read(fID) no_of_eqs, Nxp1, Nyp1, Nzp1
            if (      ((Nxp1-1) .ne. e % Nxyz(1)) &
                 .or. ((Nyp1-1) .ne. e % Nxyz(2)) &
                 .or. ((Nzp1-1) .ne. e % Nxyz(3)) &
                 .or. (no_of_eqs .ne. expectedNoEqs )       ) then
               write(STD_OUT,'(A,I0,A)') "Error reading restart file: wrong dimension for element "&
                                           ,eID,"."

               write(STD_OUT,'(A,I0,A,I0,A,I0,A)') "Element dimensions: ", e % Nxyz(1), &
                                                                     " ,", e % Nxyz(2), &
                                                                     " ,", e % Nxyz(3), &
                                                                     "."

               write(STD_OUT,'(A,I0,A,I0,A,I0,A)') "Restart dimensions: ", Nxp1-1, &
                                                                     " ,", Nyp1-1, &
                                                                     " ,", Nzp1-1, &
                                                                     "."

               errorMessage(STD_OUT)
               error stop
            end if

            allocate(Q(expectedNoEqs, 0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3)))
            read(fID) Q
#ifdef FLOW
            e % storage % QNS = Q(1:NCONS,:,:,:)
#endif
#if (defined(CAHNHILLIARD) && (!defined(FLOW)))
            e % storage % c(1,:,:,:) = Q(NCONS,:,:,:)
#endif

            deallocate(Q)

            if (gradients) then
               allocate(Q(NGRAD, 0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3)))
               read(fID) Q
#ifdef FLOW
               e % storage % U_x = Q(1:NCONS,:,:,:)
#endif
#if (defined(CAHNHILLIARD) && (!defined(FLOW)))
               e % storage % c_x(1,:,:,:) = Q(NGRAD,:,:,:)
#endif

               read(fID) Q
#ifdef FLOW
               e % storage % U_y = Q(1:NCONS,:,:,:)
#endif
#if (defined(CAHNHILLIARD) && (!defined(FLOW)))
               e % storage % c_y(1,:,:,:) = Q(NGRAD,:,:,:)
#endif
               read(fID) Q
#ifdef FLOW
               e % storage % U_z = Q(1:NCONS,:,:,:)
#endif
#if (defined(CAHNHILLIARD) && (!defined(FLOW)))
               e % storage % c_z(1,:,:,:) = Q(NGRAD,:,:,:)
#endif
               deallocate(Q)
            end if

            if (has_sensor) then
               read(fID) e % storage % sensor
            end if

           end associate
         end do
!
!        Close the file
!        --------------
         close(fID)

         if (present(with_gradients) ) with_gradients = gradients

      END SUBROUTINE HexMesh_LoadSolution
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
#if defined(ACOUSTIC)
    Subroutine HexMesh_SetUniformBaseFlow(self,Q_in)
        Implicit None
         CLASS(HexMesh)                  :: self
         real(kind=RP), dimension(1:NCONS), intent(in)  :: Q_in
!
!        ---------------
!        Local variables
!        ---------------
         INTEGER                        :: eID, eq

         do eID = 1, size(self % elements)
            do eq = 1,NCONS
                self % elements(eID) % storage % Qbase(eq,:,:,:) = Q_in(eq)
            end do
         end do
!
    End Subroutine HexMesh_SetUniformBaseFlow
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine HexMesh_ProlongBaseSolutionToFaces(self, nEqn)
         implicit none
         class(HexMesh),    intent(inout) :: self
         integer,           intent(in)    :: nEqn
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: fIDs(6)
         integer  :: eID, i

!$omp do schedule(runtime) private(fIDs)
         do eID = 1, size(self % elements)
            fIDs = self % elements(eID) % faceIDs
            call self % elements(eID) % ProlongBaseSolutionToFaces(nEqn, &
                                                                   self % faces(fIDs(1)),&
                                                                   self % faces(fIDs(2)),&
                                                                   self % faces(fIDs(3)),&
                                                                   self % faces(fIDs(4)),&
                                                                   self % faces(fIDs(5)),&
                                                                   self % faces(fIDs(6)) )
         end do
!$omp end do

      end subroutine HexMesh_ProlongBaseSolutionToFaces
#endif
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
   subroutine GetDiscretizationError(mesh,controlVariables)
      implicit none
      !----------------------------------------------
      type(HexMesh) :: mesh
      type(FTValueDictionary) :: controlVariables
      !----------------------------------------------
      character(len=LINE_LENGTH) :: fileName
      type(HexMesh)              :: refMesh
      integer       :: NDOF, eID
      integer       :: initial_iteration
      real(kind=RP) :: initial_time
      !----------------------------------------------

      fileName = controlVariables % stringValueForKey("get discretization error of",LINE_LENGTH)

!     Construct an auxiliary mesh to read the solution
!     -----------------------------------------------

      refMesh % nodeType = mesh % nodeType
      refMesh % no_of_elements = mesh % no_of_elements
      allocate ( refMesh % elements (mesh % no_of_elements) )

      NDOF = 0
      do eID = 1, mesh % no_of_elements
         associate ( e_aux => refMesh % elements(eID), &
                     e     =>    mesh % elements(eID) )
         e_aux % globID = e % globID
         e_aux % Nxyz = e % Nxyz
         NDOF = NDOF + product(e % Nxyz + 1)
         end associate
      end do

      call refMesh % PrepareForIO
      call refMesh % AllocateStorage (NDOF, controlVariables,.FALSE.)

!     Read the solution in the auxiliary mesh and interpolate to current mesh
!     ----------------------------------------------------------------------

      call refMesh % LoadSolution ( fileName, initial_iteration, initial_time )

      refMesh % storage % Q = mesh % storage % Q - refMesh % storage % Q

      print*, '|disc_error|∞ = ', maxval(abs(refMesh % storage % Q))
      print*, '|disc_error|² = ', norm2(refMesh % storage % Q)

      call refMesh % SaveSolution(0, 0._RP, 'RESULTS/DiscError.hsol', .FALSE.)

!           Clean up
!           --------

      do eID = 1, refMesh % no_of_elements
         call refMesh % elements(eID) % storage % destruct
      end do
      call refMesh % storage % destruct
      deallocate (refMesh % elements)

   end subroutine GetDiscretizationError
!
!////////////////////////////////////////////////////////////////////////
!
!        AUXILIARY SUBROUTINES
!        --------------------
!
!////////////////////////////////////////////////////////////////////////
!
      logical function HexMesh_FindPointWithCoords(self, x, eID, xi, optionalElements, eID_hint)
         implicit none
         class(HexMesh), intent(in)         :: self
         real(kind=RP),    intent(in)       :: x(NDIM)
         integer,          intent(out)      :: eID
         real(kind=RP),    intent(out)      :: xi(NDIM)
         integer, optional,intent(in)       :: optionalElements(:)
         integer, optional,intent(in)       :: eID_hint
!
!        ---------------
!        Local variables
!        ---------------
!
         integer     :: op_eID, hint
         integer     :: zoneID, fID
         logical     :: success

         HexMesh_FindPointWithCoords = .false.
!
!        Try local search from hint element first (for spatially ordered probe sets)
!        ---------------------------------------------------------------------------
         if ( present(eID_hint) ) then
            hint = eID_hint
            if ( hint >= 1 .and. hint <= self % no_of_elements ) then
               if ( self % FindPointWithCoordsInNeighbors(x, xi, hint, 2) ) then
                  eID = hint
                  HexMesh_FindPointWithCoords = .true.
                  return
               end if
            end if
         end if
!
!        Search in optionalElements (if present)
!        ---------------------------------------
         if ( present(optionalElements) ) then
            do op_eID = 1, size(optionalElements)
               if ( optionalElements(op_eID) .eq. -1 ) cycle
               associate(e => self % elements(optionalElements(op_eID)))
               success = e % FindPointWithCoords(x, self % dir2D_ctrl, xi)
               if ( success ) then
                  eID = optionalElements(op_eID)
                  HexMesh_FindPointWithCoords = .true.
                  return
               end if
               end associate
            end do
         end if
!
!        Search using spatial grid
!        -------------------------
         eID = 0
         block
            integer :: cx0, cy0, cz0, cx1, cy1, cz1, cx, cy, cz, k, cand
            integer :: ncx_loc, ncy_loc, ncz_loc
            ncx_loc = self % sgrid % ncx
            ncy_loc = self % sgrid % ncy
            ncz_loc = self % sgrid % ncz
            cx0 = max(1, int((x(1)-self%sgrid%xmin(1))/self%sgrid%dx(1)))
            cy0 = max(1, int((x(2)-self%sgrid%xmin(2))/self%sgrid%dx(2)))
            cz0 = max(1, int((x(3)-self%sgrid%xmin(3))/self%sgrid%dx(3)))
            cx1 = min(ncx_loc, cx0+1)
            cy1 = min(ncy_loc, cy0+1)
            cz1 = min(ncz_loc, cz0+1)
            cx0 = max(1, cx0-1)
            cy0 = max(1, cy0-1)
            cz0 = max(1, cz0-1)
            outer: do cz = cz0, cz1 ; do cy = cy0, cy1 ; do cx = cx0, cx1
               associate(cell => self % sgrid % cells(cx,cy,cz))
               do k = 1, cell % n
                  cand = cell % eID(k)
                  success = self % elements(cand) % FindPointInLinElement(x, self % nodes)
                  if ( success ) then
                     eID = cand
                     exit outer
                  end if
               end do
               end associate
            end do ; end do ; end do outer
         end block
!
!        If found in linear mesh, use FindPointWithCoords in that element and, if necessary, in neighbors...
!        ---------------------------------------------------------------------------------------------------
         if (eID >= 1 .and. eID <= self % no_of_elements) then
            success = self % FindPointWithCoordsInNeighbors(x, xi, eID, 2)
            if ( success ) then
               HexMesh_FindPointWithCoords = .true.
               return
            end if
         end if
!
!        As a last resource, search using FindPointWithCoords only in boundary elements.
!        This catches points inside curved boundary elements but outside their
!        linear (straight-sided) shape, which the linear search above misses.
!        In 3D, the per-element rejection box (built in BuildSpatialGrid from the
!        geometry nodes, curved interiors included) skips the Newton solve for
!        elements that cannot contain the point, so ranks that do not own the
!        point pay one cheap box test per boundary element instead of one Newton
!        solve. 2D meshes (dir2D_ctrl > 0) ignore one coordinate in the Newton
!        solve, so the box test is not applied there.
!        ------------------------------------------------------------------------------
         do zoneID=1, size(self % zones)
            do fID=1, self % zones(zoneID) % no_of_faces

               op_eID = self % faces ( self % zones(zoneID) % faces(fID) ) % elementIDs(1)
               if ( op_eID < 1 .or. op_eID > self % no_of_elements ) cycle

               if ( allocated(self % sgrid % boxLo) .and. self % dir2D_ctrl == 0 ) then
                  if ( any( x < self % sgrid % boxLo(:,op_eID) ) .or. &
                       any( x > self % sgrid % boxHi(:,op_eID) ) ) cycle
               end if

               success = self % elements (op_eID) % FindPointWithCoords(x, self % dir2D_ctrl, xi)
               if ( success ) then
                  eID = op_eID
                  HexMesh_FindPointWithCoords = .true.
                  return
               end if
            end do
         end do

      end function HexMesh_FindPointWithCoords
!
!////////////////////////////////////////////////////////////////////////
!
!     Build a uniform spatial grid index over the linearised element bounding
!     boxes.  Resolution: cbrt(N_elem) cells per side (capped at 200).
!     Called once lazily from FindPointWithCoords.
!
      subroutine HexMesh_BuildSpatialGrid(self)
         implicit none
         class(HexMesh), intent(inout) :: self
         integer  :: eID, i, ncx, ncy, ncz
         integer  :: ix0, iy0, iz0, ix1, iy1, iz1, ix, iy, iz
         real(kind=RP) :: xlo(3), xhi(3), glo(3), ghi(3), dx(3)
         real(kind=RP) :: cbrt_n

         if ( self % sgrid % built ) return

         cbrt_n = self % no_of_elements ** (1.0_RP/3.0_RP)
         ncx = min(200, max(1, nint(cbrt_n)))
         ncy = ncx
         ncz = ncx

!        Compute global bounding box from node coordinates
         glo = huge(1.0_RP)
         ghi = -huge(1.0_RP)
         do i = 1, size(self % nodes)
            glo = min(glo, self % nodes(i) % x)
            ghi = max(ghi, self % nodes(i) % x)
         end do
         dx = (ghi - glo) / real([ncx,ncy,ncz], RP)
         where (dx < tiny(1.0_RP)) dx = 1.0_RP

         self % sgrid % ncx   = ncx
         self % sgrid % ncy   = ncy
         self % sgrid % ncz   = ncz
         self % sgrid % xmin  = glo
         self % sgrid % dx    = dx
         allocate( self % sgrid % cells(ncx, ncy, ncz) )

!        Insert each element into every cell its bbox overlaps
         do eID = 1, self % no_of_elements
            xlo = huge(1.0_RP)
            xhi = -huge(1.0_RP)
            do i = 1, 8
               xlo = min(xlo, self % nodes(self % elements(eID) % nodeIDs(i)) % x)
               xhi = max(xhi, self % nodes(self % elements(eID) % nodeIDs(i)) % x)
            end do

            ix0 = max(1,   int((xlo(1)-glo(1))/dx(1)) + 1)
            iy0 = max(1,   int((xlo(2)-glo(2))/dx(2)) + 1)
            iz0 = max(1,   int((xlo(3)-glo(3))/dx(3)) + 1)
            ix1 = min(ncx, int((xhi(1)-glo(1))/dx(1)) + 1)
            iy1 = min(ncy, int((xhi(2)-glo(2))/dx(2)) + 1)
            iz1 = min(ncz, int((xhi(3)-glo(3))/dx(3)) + 1)

            do iz = iz0, iz1 ; do iy = iy0, iy1 ; do ix = ix0, ix1
               associate(cell => self % sgrid % cells(ix,iy,iz))
               cell % n = cell % n + 1
               if ( .not. allocated(cell % eID) ) then
                  allocate( cell % eID(4) )
               else if ( cell % n > size(cell % eID) ) then
                  block
                     integer, allocatable :: tmp(:)
                     allocate( tmp(size(cell%eID)*2) )
                     tmp(1:size(cell%eID)) = cell % eID
                     call move_alloc(tmp, cell % eID)
                  end block
               end if
               cell % eID(cell % n) = eID
               end associate
            end do ; end do ; end do
         end do

!
!        Per-element rejection box for the neighbour search. It spans the corner
!        nodes and every geometry node geom%x (the points that define the mapping
!        the Newton solve inverts, curved interiors included), enlarged by one
!        element size in each direction to cover the overshoot of the interpolating
!        polynomial between nodes. A point outside the box cannot be inside the
!        element, so the Newton solve is skipped.
!        -------------------------------------------------------------------------
         allocate( self % sgrid % boxLo(3, self % no_of_elements), &
                   self % sgrid % boxHi(3, self % no_of_elements) )
         do eID = 1, self % no_of_elements
            xlo =  huge(1.0_RP)
            xhi = -huge(1.0_RP)
            do i = 1, 8
               xlo = min(xlo, self % nodes(self % elements(eID) % nodeIDs(i)) % x)
               xhi = max(xhi, self % nodes(self % elements(eID) % nodeIDs(i)) % x)
            end do
            if ( allocated(self % elements(eID) % geom % x) ) then
               do i = 1, 3
                  xlo(i) = min(xlo(i), minval(self % elements(eID) % geom % x(i,:,:,:)))
                  xhi(i) = max(xhi(i), maxval(self % elements(eID) % geom % x(i,:,:,:)))
               end do
            end if
            self % sgrid % boxLo(:,eID) = xlo - (xhi - xlo)
            self % sgrid % boxHi(:,eID) = xhi + (xhi - xlo)
         end do

         self % sgrid % built = .true.

      end subroutine HexMesh_BuildSpatialGrid
!
!////////////////////////////////////////////////////////////////////////
!
!     ---------------------------------------------------------------------------------------------------------
!     HexMesh_FindPointWithCoordsInNeighbors:
!     This subroutine looks for a point (defined by coordinates) in the neighbor elements of a specific element
!     Note: For MPI, this routine ONLY checks in neighbors that are in the same partition...
!     ---------------------------------------------------------------------------------------------------------
      logical recursive function HexMesh_FindPointWithCoordsInNeighbors(self, x, xi, eID, depth)
         implicit none
         !-arguments--------------------------------------------------
         class(HexMesh), intent(in)     :: self
         real(kind=RP) , intent(in)     :: x(NDIM)
         real(kind=RP) , intent(out)    :: xi(NDIM)
         integer       , intent(inout)  :: eID
         integer       , intent(in)     :: depth
         !-local-variables--------------------------------------------
         logical :: success, mayContain
         integer :: fID, nID, new_eID
         !------------------------------------------------------------

         HexMesh_FindPointWithCoordsInNeighbors = .FALSE.
!
!        Cheap rejection before the Newton solve (box built in BuildSpatialGrid):
!        without it every failed lookup costs a Newton solve per visited neighbour,
!        which dominates the file-probe preprocessing time.
!        -----------------------------------------------------------------------
!        Not applied to 2D meshes: their Newton solve ignores the dir2D coordinate.
         if ( allocated(self % sgrid % boxLo) .and. self % dir2D_ctrl == 0 ) then
            mayContain = all( x .ge. self % sgrid % boxLo(:,eID) ) .and. &
                         all( x .le. self % sgrid % boxHi(:,eID) )
         else
            mayContain = .true.
         end if

         if ( mayContain ) then
            success = self % elements(eID) % FindPointWithCoords(x, self % dir2D_ctrl, xi)
            if ( success ) then
               HexMesh_FindPointWithCoordsInNeighbors = .TRUE.
               return
            end if
         end if

         if (depth > 1) then
            do fID=1, FACES_PER_ELEMENT
!
!              globID == 0 means this face has no neighbor at all (boundary
!              face, never passed through ConstructConnectivity, left at its
!              default). Must be skipped before indexing global2localeID,
!              which is only valid for globID >= 1.
!              -----------------------------------------------------------
               if (self % elements(eID) % Connection(fID) % globID <= 0) cycle

               new_eID = mpi_partition % global2localeID (self % elements(eID) % Connection(fID) % globID)
               if (new_eID == 0) cycle
               success = self % FindPointWithCoordsInNeighbors(x, xi, new_eID, depth-1)
               if ( success ) then
                  eID = new_eID
                  HexMesh_FindPointWithCoordsInNeighbors = .TRUE.
                  return
               end if

            end do
         end if

      end function HexMesh_FindPointWithCoordsInNeighbors
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine HexMesh_ComputeWallDistances(self,facesList,elementList)
         implicit none
         class(HexMesh), target            :: self
         integer, optional , intent(in)    :: facesList(:)
         integer, optional , intent(in)    :: elementList(:)
!
!        ---------------
!        Local variables
!        ---------------
!
         integer       :: eID, ii, i, no_of_wallDOFS, num_of_elems, num_of_faces
         real(kind=RP) :: minimumDistance
         real(kind=RP) :: xP(NDIM)
         real(kind=RP), allocatable    :: Xwall(:,:)
         real(kind=RP), allocatable    :: lower(:,:), upper(:,:)
#ifdef _OPENACC
         integer, parameter :: batchSize = 2048, blockSize = 64
         type :: WallNodes_t
            real(kind=RP), pointer :: x(:,:,:,:), dWall(:)
         end type WallNodes_t
         type(WallNodes_t), allocatable :: batch(:)
         integer :: nItems, nBlocks, start, finish
         real(kind=RP), allocatable :: sample(:,:)
#else
         integer, parameter :: leafSize = 32
         integer :: j, k, nBoxes
#endif
!
!        Gather all walls coordinates
!        ----------------------------
         call HexMesh_GatherAllWallCoordinates(self, no_of_wallDOFS, Xwall)

         if (no_of_wallDOFS > 0 .and. .not. self % IBM % active) then
#ifdef _OPENACC
!           Bound each group of wall nodes and keep one sample per box.
            nBlocks = (no_of_wallDOFS + blockSize - 1) / blockSize
            allocate(lower(NDIM,nBlocks), upper(NDIM,nBlocks), sample(NDIM,nBlocks))
            do i = 1, nBlocks
               start = (i-1)*blockSize + 1
               finish = min(i*blockSize, no_of_wallDOFS)
               lower(:,i) = minval(Xwall(:,start:finish), dim=2)
               upper(:,i) = maxval(Xwall(:,start:finish), dim=2)
               sample(:,i) = Xwall(:,start)
            end do
            !$acc enter data copyin(Xwall, lower, upper, sample)
            allocate(batch(batchSize))
            nItems = 0
#else
!           On the CPU, visit the nearest boxes first in a binary tree.
            nBoxes = 4*((no_of_wallDOFS + leafSize - 1)/leafSize)
            allocate(lower(NDIM,nBoxes), upper(NDIM,nBoxes))
            call BuildBoxes(1, 1, no_of_wallDOFS)
#endif
         end if
!
!        Get the minimum distance to each elements nodal degree of freedom
!        -----------------------------------------------------------------
         if ( present(elementList) ) then
            num_of_elems = size (elementList)
         else
            num_of_elems = self % no_of_elements
         end if
         do ii = 1, num_of_elems
            if ( present(elementList) ) then
               eID = elementList (ii)
            else
               eID = ii
            end if
            associate(e => self % elements(eID))
            allocate(e % geom % dWall(0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3)))
            if( self% IBM% active ) then
               allocate(e % geom % normal(NDIM, 0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3)))
               e % geom % dWall = huge(1.0_RP)
            else if (no_of_wallDOFS == 0) then
               e % geom % dWall = sqrt(huge(1.0_RP))
            else
#ifdef _OPENACC
!              In 2D, ignore any extra layer of geometry nodes on MPI elements.
               nItems = nItems + 1
               batch(nItems) % x => e % geom % x(:,0:e % Nxyz(1),0:e % Nxyz(2),0:e % Nxyz(3))
               batch(nItems) % dWall(1:size(e % geom % dWall)) => e % geom % dWall
               if (nItems == batchSize) call ComputeBatch()
#else
               do k = 0, e % Nxyz(3)   ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
                  xP = e % geom % x(:,i,j,k)

                  minimumDistance = HUGE(1.0_RP)
                  call ClosestWall(1, 1, no_of_wallDOFS)

                  e % geom % dWall(i,j,k) = sqrt(minimumDistance)

               end do                  ; end do                ; end do
#endif
            end if
            
            end associate
         end do
!
!        Get the minimum distance to each face nodal degree of freedom
!        -------------------------------------------------------------
         if ( present(facesList) ) then
            num_of_faces = size (facesList)
         else
            num_of_faces = size (self % faces)
         end if
         do ii = 1, num_of_faces
            if ( present(facesList) ) then
               eID = facesList (ii)
            else
               eID = ii
            end if

            associate(fe => self % faces(eID))
            allocate(fe % geom % dWall(0:fe % Nf(1), 0:fe % Nf(2)))
            if( self% IBM% active ) then
               fe % geom % dWall = huge(1.0_RP)
            else if (no_of_wallDOFS == 0) then
               fe % geom % dWall = sqrt(huge(1.0_RP))
            else
#ifdef _OPENACC
               nItems = nItems + 1
               batch(nItems) % x(1:NDIM,0:fe % Nf(1),0:fe % Nf(2),1:1) => fe % geom % x
               batch(nItems) % dWall(1:size(fe % geom % dWall)) => fe % geom % dWall
               if (nItems == batchSize) call ComputeBatch()
#else
               do j = 0, fe % Nf(2) ; do i = 0, fe % Nf(1)
                  xP = fe % geom % x(:,i,j)

                  minimumDistance = HUGE(1.0_RP)
                  call ClosestWall(1, 1, no_of_wallDOFS)

                  fe % geom % dWall(i,j) = sqrt(minimumDistance)

                end do                ; end do
#endif
            end if
            
            end associate
         end do

#ifdef _OPENACC
         if (allocated(batch)) then
            if (nItems > 0) call ComputeBatch()
            !$acc exit data delete(Xwall, lower, upper, sample)
         end if
#endif
         deallocate(Xwall)

      contains

#ifdef _OPENACC
         ! The explicit shape reads the active nodes in storage order without RESHAPE.
         subroutine PackPoints(coords, points)
            real(kind=RP), intent(out), contiguous :: points(:,:)
            real(kind=RP), intent(in)              :: coords(NDIM,size(points,2))
            points = coords
         end subroutine PackPoints

         ! One kernel per batch of elements and faces.
         subroutine ComputeBatch()
            integer :: id, p, wall, block, nPoints, offset(0:batchSize)
            real(kind=RP) :: bound, delta(NDIM)
            real(kind=RP), allocatable :: x(:,:), distance(:)

            offset(0) = 0
            do id = 1, nItems
               offset(id) = offset(id-1) + size(batch(id) % dWall)
            end do

            nPoints = offset(nItems)
            allocate(x(NDIM,nPoints), distance(nPoints))
            do id = 1, nItems
               call PackPoints(batch(id) % x, x(:,offset(id-1)+1:offset(id)))
            end do

            !$acc parallel loop gang vector_length(32) present(Xwall,lower,upper,sample) copyin(x) copyout(distance) &
            !$acc& private(xP,minimumDistance,bound)
            do p = 1, nPoints
               xP = x(:,p)
               ! The nearest sample bounds the squared distance from above.
               bound = huge(1.0_RP)
               !$acc loop vector reduction(min:bound)
               do block = 1, nBlocks
                  bound = min(bound, sum(POW2(xP - sample(:,block))))
               end do

               ! Only search boxes that could contain a closer point.
               minimumDistance = bound
               !$acc loop vector reduction(min:minimumDistance) private(delta,wall)
               do block = 1, nBlocks
                  delta = max(0.0_RP, lower(:,block) - xP, xP - upper(:,block))
                  if (sum(POW2(delta)) >= bound) cycle
                  !$acc loop seq
                  do wall = (block - 1)*blockSize + 1, min(block*blockSize,no_of_wallDOFS)
                     minimumDistance = min(minimumDistance, sum(POW2(xP - Xwall(:,wall))))
                  end do
               end do
               distance(p) = sqrt(minimumDistance)
            end do
            !$acc end parallel loop

            do id = 1, nItems
               batch(id) % dWall = distance(offset(id-1)+1:offset(id))
            end do
            nItems = 0
         end subroutine ComputeBatch
#else
         recursive subroutine BuildBoxes(box, first, last)
            integer, intent(in) :: box, first, last
            integer :: middle
            if (last-first < leafSize) then
               lower(:,box) = minval(Xwall(:,first:last), dim=2)
               upper(:,box) = maxval(Xwall(:,first:last), dim=2)
            else
               middle = (first+last)/2
               call BuildBoxes(2*box, first, middle)
               call BuildBoxes(2*box+1, middle+1, last)
               lower(:,box) = min(lower(:,2*box), lower(:,2*box+1))
               upper(:,box) = max(upper(:,2*box), upper(:,2*box+1))
            end if
         end subroutine BuildBoxes

         recursive subroutine ClosestWall(box, first, last)
            integer, intent(in) :: box, first, last
            integer :: middle, point
            real(kind=RP) :: left, right

            if (last-first < leafSize) then
               do point = first, last
                  minimumDistance = min(minimumDistance, sum(POW2(xP - Xwall(:,point))))
               end do
               return
            end if

            ! Visit the closer box first. Its result can exclude the other box.
            middle = (first+last)/2
            left  = sum(POW2(max(0.0_RP, lower(:,2*box)   - xP, xP - upper(:,2*box))))
            right = sum(POW2(max(0.0_RP, lower(:,2*box+1) - xP, xP - upper(:,2*box+1))))
            if (left <= right) then
               if (left  < minimumDistance) call ClosestWall(2*box, first, middle)
               if (right < minimumDistance) call ClosestWall(2*box+1, middle+1, last)
            else
               if (right < minimumDistance) call ClosestWall(2*box+1, middle+1, last)
               if (left  < minimumDistance) call ClosestWall(2*box, first, middle)
            end if
         end subroutine ClosestWall
#endif

      end subroutine HexMesh_ComputeWallDistances

      subroutine HexMesh_GatherAllWallCoordinates(self, no_of_wallDOFS, Xwall)
         implicit none
         class(HexMesh),              intent(in)  :: self
         integer,                     intent(out) :: no_of_wallDOFS
         real(kind=RP),  allocatable, intent(out) :: Xwall(:,:)
!
!        ---------------
!        Local variables
!        ---------------
!
         integer                    :: no_of_localWallDOFS
         integer                    :: no_of_wallDOFS_perProcess(MPI_Process % nProcs)
         integer                    :: displ(MPI_Process % nProcs)
         real(kind=RP), allocatable :: localXwall(:,:)
         integer                    :: zID, ierr, fID, zonefID, i, j, displacement

         no_of_localWallDOFS = 0
         do zID = 1, size(self % zones)
           !if ( (trim(BCs(zID) % bc % bcType) .ne. "noslipwall") ) then
            if ( (self % zones(zID) % zoneBCName) .ne. "noslipwall") then
               cycle
            end if

            do zonefID = 1, self % zones(zID) % no_of_faces
               fID = self % zones(zID) % faces(zonefID)
               no_of_localWallDOFS = no_of_localWallDOFS + product(self % faces(fID) % Nf + 1)
            end do
         end do
         allocate( localXwall(NDIM, no_of_localWallDOFS) )
!
!        Loop all faces to gather the local wall coordinates
!        ---------------------------------------------------
         no_of_localWallDOFS = 0
         do zID = 1, size(self % zones)
            !if ( (trim(BCs(zID) % bc % bcType) .ne. "noslipwall") ) then
            if ( (self % zones(zID) % zoneBCName) .ne. "noslipwall") then
               cycle
            end if

            do zonefID = 1, self % zones(zID) % no_of_faces
               fID = self % zones(zID) % faces(zonefID)
               associate( f => self % faces(fID) )
               do j = 0, f % Nf(2)  ; do i = 0, f % Nf(1)
                  no_of_localWalLDOFS = no_of_localWallDOFS + 1
                  localXWall(1:NDIM,no_of_localWallDOFS) = f % geom % x(1:NDIM,i,j)
               end do               ; end do
               end associate
            end do
         end do
!
!        ******************************************************************
!        MPI: To communicate each process walls, we use the allgatherv
!             function
!        ******************************************************************
!
         if ( MPI_Process % doMPIAction ) then
#ifdef _HAS_MPI_
!
!           Perform a reduction to how many walls are in each process
!           ---------------------------------------------------------
            call mpi_allgather(no_of_localWallDOFS, 1, MPI_INT, no_of_wallDOFS_perProcess, 1, MPI_INT, MPI_COMM_WORLD, ierr)
!
!           Compute the displacements
!           -------------------------
            displ(1) = 0
            do zID = 1, MPI_Process % nProcs - 1
               displ(zID+1) = displ(zID) + no_of_wallDOFS_perProcess(zID) * NDIM
            end do
!
!           Allocate the data
!           -----------------
            no_of_wallDOFS = sum(no_of_wallDOFS_perProcess)
            allocate( Xwall(NDIM, no_of_wallDOFS) )
!
!           Perform an allgatherv
!           ---------------------
            call mpi_allgatherv(localXwall, NDIM*no_of_localWallDOFS, MPI_DOUBLE, Xwall, NDIM*no_of_wallDOFS_perProcess, displ, MPI_DOUBLE, MPI_COMM_WORLD, ierr)
#endif
         else
            no_of_wallDOFS = no_of_localWallDOFS
            allocate( Xwall(NDIM, no_of_wallDOFS) )
            Xwall = localXwall
         end if

         deallocate(localXwall)

      end subroutine HexMesh_GatherAllWallCoordinates
!
!////////////////////////////////////////////////////////////////////////
!
!        CONSTRUCT ZONES
!        ---------------
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine HexMesh_ConstructZones( self )
      implicit none
      class(HexMesh)          :: self

      call ConstructZones ( self % faces , self % zones )

      end subroutine HexMesh_ConstructZones

!
!///////////////////////////////////////////////////////////////////////
!
!  HexMesh_AllocateStorage:
!  Allocates the storage for the simulation
!  -> Storage specific to the analytical Jacobian is constructed by the corresponding class (AnalyticalJacobian.f90)
!
   subroutine HexMesh_AllocateStorage(self,NDOF,controlVariables,computeGradients,Face_Storage)
      implicit none
      !-----------------------------------------------------------
      class(HexMesh), target                 :: self
      integer                 , intent(in)   :: NDOF
      class(FTValueDictionary), intent(in)   :: controlVariables
      logical                 , intent(in)   :: computeGradients
      logical, optional       , intent(in)   :: Face_Storage
      !-----------------------------------------------------------
      integer :: bdf_order, eID, fID, RKSteps_num
      logical :: Face_St, FaceComputeQdot
      character(len=LINE_LENGTH) :: time_int
      character(len=LINE_LENGTH) :: mg_smoother
      !-----------------------------------------------------------

      if ( present(Face_Storage) ) then
         Face_St = Face_Storage
      else
         Face_St = .TRUE.
      end if
      FaceComputeQdot = controlVariables % containsKey("acoustic analogy")

      time_int = controlVariables % stringValueForKey("time integration",LINE_LENGTH)
      call toLower (time_int)

      if     ( controlVariables % containsKey("bdf order")) then
         bdf_order = controlVariables % integerValueForKey("bdf order")
         RKSteps_num = 0
      elseif ( trim(time_int) == "fas" ) then
         bdf_order = -1
         RKSteps_num = 0
        if ( controlVariables % containsKey("mg smoother")) then
          mg_smoother = controlVariables % stringValueForKey("mg smoother",LINE_LENGTH)
          call toLower (mg_smoother)
          if ( (trim(mg_smoother) .eq. "irk") .or. (trim(mg_smoother) .eq. "birk5") &
            .or. (trim(mg_smoother) .eq. "ilu") .or. (trim(mg_smoother) .eq. "sgs") ) then
            bdf_order = 1
            RKSteps_num = 0
          end if
        end if
      elseif ( trim(time_int) == "imex" ) then
         bdf_order = 1
#ifdef MULTIPHASE
         RKSteps_num = 3
!         RKSteps_num = 0
#else
         RKSteps_num = 0
#endif
      elseif ( trim(time_int) == "rosenbrock" ) then
         bdf_order = 0
         RKSteps_num = 0
      else
         bdf_order = -1
         RKSteps_num = 0
      end if

#ifdef MULTIPHASE
      ! This is a fix to prevent a seg fault in debug mode
      ! implemented by g.rubio@upm.es 09/2023
      if ( trim(time_int) == "explicit" ) then
         bdf_order = 1  
         RKSteps_num = 0   
      endif  
#endif 
!     Construct global and elements' storage
!     --------------------------------------
      call self % storage % construct (NDOF, self % Nx, self % Ny, self % Nz, computeGradients, .FALSE., bdf_order, RKSteps_num )

!     Construct faces' storage
!     ------------------------
      if (Face_St) then
         do fID = 1, size(self % faces)
            associate ( f => self % faces(fID) )
            allocate(f % storage(2))
            call f % storage(1) % Construct(NDIM, f % Nf, f % NelLeft , computeGradients, .FALSE., FaceComputeQdot)
            call f % storage(2) % Construct(NDIM, f % Nf, f % NelRight, computeGradients, .FALSE., FaceComputeQdot)
            end associate
         end do
      end if

!     Point element storage
!     ---------------------
      DO eID = 1, SIZE(self % elements)
         associate (e => self % elements(eID))
         e % hn = (e % geom % Volume / product(e % Nxyz + 1)) ** (1.0_RP / 3.0_RP)  ! Also compute h/p here
         e % storage => self % storage % elements(eID)
         end associate
      END DO
#ifdef NAVIERSTOKES
!
!     Element AV flux: as large as contravariantFlux, so allocated in shock-capturing
!     runs only (the storage constructor does not see the control file). Its allocation
!     status is the "shock capturing on" flag of the data code (device data, storage
!     copy/reset, pAdapt). The small face AviscFlux is always allocated.
!     The literal is SC_KEY of ShockCapturingKeywords: keep the two in sync.
      if ( controlVariables % containsKey("enable shock-capturing") ) then
         if ( controlVariables % logicalValueForKey("enable shock-capturing") ) then
            do eID = 1, size(self % elements)
               associate (e => self % elements(eID))
               allocate(e % storage % AviscContravariantFlux(1:NCONS, 0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3), 1:NDIM))
               e % storage % AviscContravariantFlux = 0.0_RP
               end associate
            end do
         end if
      end if
#endif

   end subroutine HexMesh_AllocateStorage

#if defined(NAVIERSTOKES) && defined(_OPENACC)
   subroutine MapVolumeStorage(self, create)
      use openacc
      implicit none
      class(HexMesh) :: self
      logical, intent(in) :: create
      integer :: eID, offset, i, j, k, node

      if (create) then
         allocate(self % volumeQ(NCONS,0:self % NDOF-1), self % volumeQDot(NCONS,0:self % NDOF-1), &
                  self % volumeGrad(NGRAD,0:self % NDOF-1,NDIM), self % volumeMu(3,0:self % NDOF-1), &
                  self % volumeG(NCONS,0:self % NDOF-1), self % volumeSource(NCONS,0:self % NDOF-1), &
                  self % volumeInvJac(0:self % NDOF-1), &
                  self % volumeJa(NDIM,0:self % NDOF-1,NDIM), self % volumeFlux(NCONS,0:NDIM*self % NDOF-1))
         !$acc enter data create(self % volumeQ, self % volumeQDot, self % volumeGrad, &
         !$acc                   self % volumeG, self % volumeSource, self % volumeInvJac, &
         !$acc                   self % volumeMu, self % volumeJa, self % volumeFlux)
      end if

!     Keep the host layout. The existing copyin directives attach the element
!     descriptors to the mapped slices, including on mixed-order meshes.
      offset = 0
      do eID = 1, size(self % elements)
         if (create) self % nodeOffset(eID) = offset
         associate (s => self % elements(eID) % storage, g => self % elements(eID) % geom)
            call MapVolumeField(s % Q,      self % volumeQ(1,offset),       NCONS*s % NDOF)
            call MapVolumeField(s % QDot,   self % volumeQDot(1,offset),    NCONS*s % NDOF)
            call MapVolumeField(s % G_NS, self % volumeG(1,offset), NCONS*s % NDOF)
            call MapVolumeField(s % S_NS, self % volumeSource(1,offset), NCONS*s % NDOF)
            call MapVolumeField(s % U_x,    self % volumeGrad(1,offset,IX), NGRAD*s % NDOF)
            call MapVolumeField(s % U_y,    self % volumeGrad(1,offset,IY), NGRAD*s % NDOF)
            call MapVolumeField(s % U_z,    self % volumeGrad(1,offset,IZ), NGRAD*s % NDOF)
            call MapVolumeField(s % mu_NS,  self % volumeMu(1,offset),      3*s % NDOF)
            call MapVolumeField(s % contravariantFlux, self % volumeFlux(1,NDIM*offset), NCONS*NDIM*s % NDOF)

            if (size(g % InvJacobian) == s % NDOF) then
               call MapVolumeField(g % InvJacobian, self % volumeInvJac(offset), s % NDOF)
               call MapVolumeField(g % jGradXi,   self % volumeJa(1,offset,IX), NDIM*s % NDOF)
               call MapVolumeField(g % jGradEta,  self % volumeJa(1,offset,IY), NDIM*s % NDOF)
               call MapVolumeField(g % jGradZeta, self % volumeJa(1,offset,IZ), NDIM*s % NDOF)
            else if (create) then
!              The geometry of a 2D MPI element can retain an extra layer.
!              Copy the active nodes and let the regular copyin map the full geometry.
               node = offset
               associate (N => self % elements(eID) % Nxyz)
               do k = 0, N(3) ; do j = 0, N(2) ; do i = 0, N(1)
                  self % volumeInvJac(node)  = g % InvJacobian(i,j,k)
                  self % volumeJa(:,node,IX) = g % jGradXi(:,i,j,k)
                  self % volumeJa(:,node,IY) = g % jGradEta(:,i,j,k)
                  self % volumeJa(:,node,IZ) = g % jGradZeta(:,i,j,k)
                  node = node + 1
               end do ; end do ; end do
               end associate
               !$acc update device(self % volumeInvJac(offset:node-1), self % volumeJa(:,offset:node-1,IX), &
               !$acc               self % volumeJa(:,offset:node-1,IY), self % volumeJa(:,offset:node-1,IZ))
            end if
            offset = offset + s % NDOF
         end associate
      end do

      if (create) then
         !$acc enter data copyin(self % nodeOffset)
      else
         !$acc exit data delete(self % nodeOffset, self % volumeQ, self % volumeQDot, self % volumeGrad, &
         !$acc                  self % volumeG, self % volumeSource, self % volumeInvJac, &
         !$acc                  self % volumeMu, self % volumeJa, self % volumeFlux)
         deallocate(self % nodeOffset, self % volumeQ, self % volumeQDot, self % volumeGrad, &
                    self % volumeG, self % volumeSource, self % volumeInvJac, &
                    self % volumeMu, self % volumeJa, self % volumeFlux)
      end if

   contains
      subroutine MapVolumeField(field, first, n)
         integer, intent(in) :: n
         real(kind=RP)       :: field(n), first

         if (create) then
            call acc_map_data(field, acc_deviceptr(first), int(n,AddrInt)*SIZEOF_RP)
            !$acc update device(field)
         else
            call acc_unmap_data(field)
         end if
      end subroutine MapVolumeField
   end subroutine MapVolumeStorage
#endif

   subroutine HexMesh_CreateDeviceData(self)
      use Physics
#ifdef _OPENACC
      use cudafor
      use openacc
#endif
      implicit none
      !-----------------------------------------------------------
      class(HexMesh)                  :: self
      !-----------------------------------------------------------
      integer :: eID
      integer     :: i, j, k, iFace, fID, zoneID, nZones
#ifdef NAVIERSTOKES
      logical     :: scOnDevice
#endif
      !-----------------------------------------------------------
#ifdef _OPENACC
      integer(kind=cuda_count_kind) :: heapsize 
      integer(kind=cuda_count_kind) :: val
      integer :: Istat
      heapSize = 16_8*1024_8*1024_8  ! Example: 16 MB heap size
      istat = cudaDeviceGetLimit(val,cudaLimitMallocHeapSize)
      istat = cudaDeviceSetLimit(cudaLimitMallocHeapSize , heapsize)
#endif
 
      print*, "I allocate the device data"

#ifdef NAVIERSTOKES
!     Shock-capturing run: the element AV flux is allocated in all elements or in none
      scOnDevice = .false.
      if (size(self % elements) > 0) scOnDevice = allocated(self % elements(1) % storage % AviscContravariantFlux)
#endif

      !!$acc enter data copyin(self)
      !$acc update device(self)
      !$acc enter data copyin(self%storage)
      !$acc enter data copyin(self%elements)
      !$acc enter data copyin(self%no_of_elements)

#if defined(NAVIERSTOKES) && defined(_OPENACC)
      if (allocated(self % nodeOffset)) call MapVolumeStorage(self, .true.)
#endif

      DO eID = 1, SIZE(self % elements)
         !$acc enter data copyin(self % elements(eID))
         !$acc enter data copyin(self % elements(eID) % Nxyz)
         !$acc enter data copyin(self % elements(eID) % storage)
         if (allocated(self % elements(eID) % storage % stats % data)) then
            !$acc enter data copyin(self % elements(eID) % storage % stats)
            !$acc enter data copyin(self % elements(eID) % storage % stats % data)
         end if

         !$acc enter data copyin(self % elements(eID) % storage % Q)
         !$acc enter data copyin(self % elements(eID) % storage % QDot)
         !$acc enter data copyin(self % elements(eID) % storage % U_x)
         !$acc enter data copyin(self % elements(eID) % storage % U_y)
         !$acc enter data copyin(self % elements(eID) % storage % U_z)

         !$acc enter data copyin(self % elements(eID) % storage % rho)
         !$acc enter data copyin(self % elements(eID) % storage % G_NS)
         !$acc enter data copyin(self % elements(eID) % storage % contravariantFlux)

         !$acc enter data copyin(self % elements(eID) % storage % S_NS)
         !$acc enter data copyin(self % elements(eID) % storage % mu_ns)
         !$acc enter data copyin(self % elements(eID) % storage % mu_turb_NS)
         !$acc enter data copyin(self % elements(eID) % storage % LS_NS)
         !$acc enter data copyin(self % elements(eID) % geom)
         !$acc enter data copyin(self % elements(eID) % geom % x)
         !$acc enter data copyin(self % elements(eID) % geom % jGradXi)
         !$acc enter data copyin(self % elements(eID) % geom % jGradEta)
         !$acc enter data copyin(self % elements(eID) % geom % jGradZeta)
         !$acc enter data copyin(self % elements(eID) % geom % jacobian)
         !$acc enter data copyin(self % elements(eID) % geom % InvJacobian)
         !$acc enter data copyin(self % elements(eID) % geom % dWall)
         !$acc enter data copyin(self % elements(eID) % geom % Volume)
         !$acc enter data copyin(self % elements(eID) % geom % normal)

         !$acc enter data copyin(self % elements(eID) % faceIDs)
         !$acc enter data copyin(self % elements(eID) % faceSide)

         !$acc enter data copyin(self % elements(eID) % isInsideBody)
         !$acc enter data copyin(self % elements(eID) % STL)
#ifdef FLOW
         if (allocated(self % elements(eID) % storage % Q_grad)) then
            !$acc enter data copyin(self % elements(eID) % storage % Q_grad) ! Gradient variables to calculate the gradient
         end if
#endif
#ifdef NAVIERSTOKES
         if (allocated(self % elements(eID) % storage % AviscContravariantFlux)) then
            !$acc enter data copyin(self % elements(eID) % storage % AviscContravariantFlux) !Shock-capturing artificial viscous flux
         end if
#endif
#ifdef CAHNHILLIARD
         !$acc enter data copyin(self % elements(eID) % storage % c)     ! CHE concentration
         !$acc enter data copyin(self % elements(eID) % storage % cDot)  ! CHE concentration time derivative
         !$acc enter data copyin(self % elements(eID) % storage % c_x)   ! CHE concentration x-gradient
         !$acc enter data copyin(self % elements(eID) % storage % c_y)   ! CHE concentration y-gradient
         !$acc enter data copyin(self % elements(eID) % storage % c_z)   ! CHE concentration z-gradient
         !$acc enter data copyin(self % elements(eID) % storage % mu)    ! CHE chemical potential
         !$acc enter data copyin(self % elements(eID) % storage % mu_x)  ! CHE chemical potential x-gradient
         !$acc enter data copyin(self % elements(eID) % storage % mu_y)  ! CHE chemical potential y-gradient
         !$acc enter data copyin(self % elements(eID) % storage % mu_z)  ! CHE chemical potential z-gradient
         !$acc enter data copyin(self % elements(eID) % storage % v)     ! CHE flow field velocity
         !$acc enter data copyin(self % elements(eID) % storage % G_CH)  ! CHE auxiliary storage
#endif
#ifdef MULTIPHASE
      !$acc enter data copyin(self % elements(eID) % storage % invMa2)    ! Storage for the density*artificial compressibility factor
#endif

      ENDDO

      !$acc enter data copyin(self%nodes)
      !$acc enter data copyin(self%faces)

      !$acc enter data copyin(self % faces_interior ) 
      !$acc enter data copyin(self % faces_boundary )
      !$acc enter data copyin(self % elements_sequential )

      do iFace = 1, size(self % faces)
#if defined(_OPENACC) && defined(NAVIERSTOKES)
!        The device routines rotate face data but do not project it onto a mortar.
         if ( any(self % faces(iFace) % projectionType > 0) ) then
            write(STD_OUT,*) "ERROR. OpenACC requires matching tangential orders on face", iFace, &
                             self % faces(iFace) % NfLeft, self % faces(iFace) % NfRight
            errorMessage(STD_OUT)
            error stop
         end if
#endif
         !$acc enter data copyin(self % faces(iFace))
         !$acc enter data copyin(self % faces(iFace) % Nf)
         !$acc enter data copyin(self % faces(iFace) % NfRight)
         !$acc enter data copyin(self % faces(iFace) % rotation)
         !$acc enter data copyin(self % faces(iFace) % projectionType)
         !$acc enter data copyin(self % faces(iFace) % storage)

         !$acc enter data copyin(self % faces(iFace) % storage(1) % Q)
         !$acc enter data copyin(self % faces(iFace) % storage(2) % Q)
         !$acc enter data copyin(self % faces(iFace) % storage(1) % U_x)
         !$acc enter data copyin(self % faces(iFace) % storage(2) % U_x)
         !$acc enter data copyin(self % faces(iFace) % storage(1) % U_y)
         !$acc enter data copyin(self % faces(iFace) % storage(2) % U_y)
         !$acc enter data copyin(self % faces(iFace) % storage(1) % U_z)
         !$acc enter data copyin(self % faces(iFace) % storage(2) % U_z)

         !$acc enter data copyin(self % faces(iFace) % storage(1) % Q_aux)
         !$acc enter data copyin(self % faces(iFace) % storage(2) % Q_aux)
        
         !$acc enter data copyin(self % faces(iFace) % storage(1) % mu_NS)
         !$acc enter data copyin(self % faces(iFace) % storage(2) % mu_NS)
         !$acc enter data copyin(self % faces(iFace) % storage(1) % u_tau_NS)
         !$acc enter data copyin(self % faces(iFace) % storage(2) % u_tau_NS)
         !$acc enter data copyin(self % faces(iFace) % storage(1) % fStar)
         !$acc enter data copyin(self % faces(iFace) % storage(1) % unStar)
         !$acc enter data copyin(self % faces(iFace) % storage(2) % fStar)
         !$acc enter data copyin(self % faces(iFace) % storage(2) % unStar)
         !$acc enter data copyin(self % faces(iFace) % storage(1) % rho)
         !$acc enter data copyin(self % faces(iFace) % storage(2) % rho)
#ifdef NAVIERSTOKES
         if (scOnDevice) then
            !$acc enter data copyin(self % faces(iFace) % storage(1) % AviscFlux) !Shock-capturing artificial viscous flux
            !$acc enter data copyin(self % faces(iFace) % storage(2) % AviscFlux) !Shock-capturing artificial viscous flux
         end if
#endif
         !$acc enter data copyin(self % faces(iFace) % geom)
         !$acc enter data copyin(self % faces(iFace) % geom % x)
         !$acc enter data copyin(self % faces(iFace) % geom % h)
         !$acc enter data copyin(self % faces(iFace) % geom % normal)
         !$acc enter data copyin(self % faces(iFace) % geom % t1)
         !$acc enter data copyin(self % faces(iFace) % geom % t2)
         !$acc enter data copyin(self % faces(iFace) % geom % jacobian)
         !$acc enter data copyin(self % faces(iFace) % geom % dWall)
         !$acc enter data copyin(self % faces(iFace) % geom % Surface)
         
#ifdef CAHNHILLIARD
         !$acc enter data copyin(self % faces(iFace) % storage(1) % c)     ! CHE concentration
         !$acc enter data copyin(self % faces(iFace) % storage(2) % c)     ! CHE concentration
         !$acc enter data copyin(self % faces(iFace) % storage(1) % c_x)   ! CHE concentration x-gradient
         !$acc enter data copyin(self % faces(iFace) % storage(2) % c_x)   ! CHE concentration x-gradient
         !$acc enter data copyin(self % faces(iFace) % storage(1) % c_y)   ! CHE concentration y-gradient
         !$acc enter data copyin(self % faces(iFace) % storage(2) % c_y)   ! CHE concentration y-gradient
         !$acc enter data copyin(self % faces(iFace) % storage(1) % c_z)   ! CHE concentration z-gradient
         !$acc enter data copyin(self % faces(iFace) % storage(2) % c_z)   ! CHE concentration z-gradient
         !$acc enter data copyin(self % faces(iFace) % storage(1) % mu)    ! CHE chemical potential
         !$acc enter data copyin(self % faces(iFace) % storage(2) % mu)    ! CHE chemical potential
         !$acc enter data copyin(self % faces(iFace) % storage(1) % mu_x)  ! CHE chemical potential x-gradient
         !$acc enter data copyin(self % faces(iFace) % storage(2) % mu_x)  ! CHE chemical potential x-gradient
         !$acc enter data copyin(self % faces(iFace) % storage(1) % mu_y)  ! CHE chemical potential y-gradient
         !$acc enter data copyin(self % faces(iFace) % storage(2) % mu_y)  ! CHE chemical potential y-gradient
         !$acc enter data copyin(self % faces(iFace) % storage(1) % mu_z)  ! CHE chemical potential z-gradient
         !$acc enter data copyin(self % faces(iFace) % storage(2) % mu_z)  ! CHE chemical potential z-gradient
         !$acc enter data copyin(self % faces(iFace) % storage(1) % v)     ! CHE flow field velocity
         !$acc enter data copyin(self % faces(iFace) % storage(2) % v)     ! CHE flow field velocity
#endif

#ifdef MULTIPHASE
         !$acc enter data copyin(self % faces(iFace) % storage(1) % invMa2) ! Storage for the density*artificial compressibility factor
         !$acc enter data copyin(self % faces(iFace) % storage(2) % invMa2) ! Storage for the density*artificial compressibility factor
#endif
      enddo
      
      !$acc enter data copyin(self % zones)
      nZones = size(self % zones)
      do zoneID=1, nZones
         !$acc enter data copyin(self % zones(zoneID))
         !$acc enter data copyin(self % zones(zoneID) % no_of_faces)
         !$acc enter data copyin(self % zones(zoneID) % Name)
         !$acc enter data copyin(self % zones(zoneID) % faces)
         !$acc enter data copyin(self % zones(zoneID) % zoneBCType)
         !$acc enter data copyin(self % zones(zoneID) % zoneBCName)
         !$acc enter data copyin(self % zones(zoneID) % assocPeriodZone)
         !$acc enter data copyin(self % zones(zoneID) % marker)
         !$acc enter data copyin(self % zones(zoneID) % toBeDeleted)     
      enddo

!     Copy the whole NodalStorage array, then attach each constructed order's matrices.
!     Copying one element at a time leaves the device pointer NodalStorage attached to a
!     single element, so kernels could only index one order.
      !$acc enter data copyin(NodalStorage)
      DO i = lbound(NodalStorage,1), ubound(NodalStorage,1)
         if (.not. NodalStorage(i) % Constructed) cycle
         !$acc enter data copyin(NodalStorage(i) % hatD)
         if (allocated(NodalStorage(i) % sharpD)) then
            !$acc enter data copyin(NodalStorage(i) % sharpD)
         end if
         !$acc enter data copyin(NodalStorage(i) % D)
         !$acc enter data copyin(NodalStorage(i) % b)
         !$acc enter data copyin(NodalStorage(i) % v)
         !$acc enter data copyin(NodalStorage(i) % w)
         !$acc enter data copyin(NodalStorage(i) % x)
      END DO

#ifdef _HAS_MPI_
      !$acc enter data copyin(self % faces_mpi)
      !$acc enter data copyin(self % elements_mpi)
      call MPIFaces_CreateMPIFacesStorage(self % MPIfaces)
#endif
      print*, "I am done allocating the device data"
 
   end subroutine HexMesh_CreateDeviceData

   subroutine HexMesh_ExitDeviceData(self)
      use Physics
      implicit none
      !-----------------------------------------------------------
      class(HexMesh)                  :: self
      !-----------------------------------------------------------
      integer :: eID
      integer     :: i, j, k, iFace, fID, zoneID, nZones
#ifdef NAVIERSTOKES
      logical     :: scOnDevice
#endif
      !-----------------------------------------------------------

      print*, "I de-allocate the device data"

#ifdef NAVIERSTOKES
!     Shock-capturing run (see HexMesh_CreateDeviceData)
      scOnDevice = .false.
      if (size(self % elements) > 0) scOnDevice = allocated(self % elements(1) % storage % AviscContravariantFlux)
#endif

      DO eID = 1, SIZE(self % elements)
         !$acc exit data delete(self % elements(eID) % Nxyz)
         !$acc exit data delete(self % elements(eID) % storage % Q)
         !$acc exit data delete(self % elements(eID) % storage % rho)
         !$acc exit data delete(self % elements(eID) % storage % QDot)
         !$acc exit data delete(self % elements(eID) % storage % G_NS)
         !$acc exit data delete(self % elements(eID) % storage % contravariantFlux)
         !$acc exit data delete(self % elements(eID) % storage % U_x)
         !$acc exit data delete(self % elements(eID) % storage % U_y)
         !$acc exit data delete(self % elements(eID) % storage % U_z)
         !$acc exit data delete(self % elements(eID) % storage % mu_ns)
         !$acc exit data delete(self % elements(eID) % storage % mu_turb_NS)
         !$acc exit data delete(self % elements(eID) % storage % LS_NS)
         !$acc exit data delete(self % elements(eID) % storage % S_NS)
         if (allocated(self % elements(eID) % storage % stats % data)) then
            !$acc exit data delete(self % elements(eID) % storage % stats % data)
            !$acc exit data delete(self % elements(eID) % storage % stats)
         end if
         !$acc exit data delete(self % elements(eID) % geom % jGradXi)
         !$acc exit data delete(self % elements(eID) % geom % jGradEta)
         !$acc exit data delete(self % elements(eID) % geom % jGradZeta)
         !$acc exit data delete(self % elements(eID) % geom % jacobian)
         !$acc exit data delete(self % elements(eID) % geom % InvJacobian)
         !$acc exit data delete(self % elements(eID) % geom % dWall)
         !$acc exit data delete(self % elements(eID) % geom % Volume)
         !$acc exit data delete(self % elements(eID) % geom % x)
         !$acc exit data delete(self % elements(eID) % geom % normal)
         !$acc exit data delete(self % elements(eID) % isInsideBody)
         !$acc exit data delete(self % elements(eID) % STL)
         !$acc exit data delete(self % elements(eID) % faceIDs)
         !$acc exit data delete(self % elements(eID) % faceSide)
         !$acc exit data delete(self % elements(eID) % storage)
         !$acc exit data delete(self % elements(eID) % geom)
#ifdef FLOW
         if (allocated(self % elements(eID) % storage % Q_grad)) then
            !$acc exit data delete(self % elements(eID) % storage % Q_grad) ! Gradient variables to calculate the gradient
         end if
#endif
#ifdef NAVIERSTOKES
         if (allocated(self % elements(eID) % storage % AviscContravariantFlux)) then
            !$acc exit data delete(self % elements(eID) % storage % AviscContravariantFlux) !Shock-capturing artificial viscous flux
         end if
#endif
#ifdef CAHNHILLIARD
         !$acc exit data delete(self % elements(eID) % storage % c)     ! CHE concentration
         !$acc exit data delete(self % elements(eID) % storage % cDot)  ! CHE concentration time derivative
         !$acc exit data delete(self % elements(eID) % storage % c_x)   ! CHE concentration x-gradient
         !$acc exit data delete(self % elements(eID) % storage % c_y)   ! CHE concentration y-gradient
         !$acc exit data delete(self % elements(eID) % storage % c_z)   ! CHE concentration z-gradient
         !$acc exit data delete(self % elements(eID) % storage % mu)    ! CHE chemical potential
         !$acc exit data delete(self % elements(eID) % storage % mu_x)  ! CHE chemical potential x-gradient
         !$acc exit data delete(self % elements(eID) % storage % mu_y)  ! CHE chemical potential y-gradient
         !$acc exit data delete(self % elements(eID) % storage % mu_z)  ! CHE chemical potential z-gradient
         !$acc exit data delete(self % elements(eID) % storage % v)     ! CHE flow field velocity
         !$acc exit data delete(self % elements(eID) % storage % G_CH)  ! CHE auxiliary storage
#endif
#ifdef MULTIPHASE
         !$acc exit data delete(self % elements(eID) % storage % invMa2)    ! Storage for the density*artificial compressibility factor
#endif

         !$acc exit data delete(self % elements(eID))

      ENDDO
      !$acc exit data delete(self%no_of_elements)

      do iFace = 1, size(self % faces)
         !$acc exit data delete(self % faces(iFace) % Nf)
         !$acc exit data delete(self % faces(iFace) % NfRight)
         !$acc exit data delete(self % faces(iFace) % rotation)
         !$acc exit data delete(self % faces(iFace) % projectionType)
         !$acc exit data delete(self % faces(iFace) % storage(1) % Q)
         !$acc exit data delete(self % faces(iFace) % storage(2) % Q)
         !$acc exit data delete(self % faces(iFace) % storage(1) % Q_aux)
         !$acc exit data delete(self % faces(iFace) % storage(2) % Q_aux)
         !$acc exit data delete(self % faces(iFace) % storage(1) % U_x)
         !$acc exit data delete(self % faces(iFace) % storage(1) % U_y)
         !$acc exit data delete(self % faces(iFace) % storage(1) % U_z)
         !$acc exit data delete(self % faces(iFace) % storage(2) % U_x)
         !$acc exit data delete(self % faces(iFace) % storage(2) % U_y)
         !$acc exit data delete(self % faces(iFace) % storage(2) % U_z)
         !$acc exit data delete(self % faces(iFace) % storage(1) % mu_NS)
         !$acc exit data delete(self % faces(iFace) % storage(2) % mu_NS)
         !$acc exit data delete(self % faces(iFace) % storage(1) % u_tau_NS)
         !$acc exit data delete(self % faces(iFace) % storage(2) % u_tau_NS)
         !$acc exit data delete(self % faces(iFace) % storage(1) % fStar)
         !$acc exit data delete(self % faces(iFace) % storage(1) % unStar)
         !$acc exit data delete(self % faces(iFace) % storage(2) % fStar)
         !$acc exit data delete(self % faces(iFace) % storage(2) % unStar)
         !$acc exit data delete(self % faces(iFace) % storage(1) % rho)
         !$acc exit data delete(self % faces(iFace) % storage(2) % rho)
#ifdef NAVIERSTOKES
         if (scOnDevice) then
            !$acc exit data delete(self % faces(iFace) % storage(1) % AviscFlux) !Shock-capturing artificial viscous flux
            !$acc exit data delete(self % faces(iFace) % storage(2) % AviscFlux) !Shock-capturing artificial viscous flux
         end if
#endif
         !$acc exit data delete(self % faces(iFace) % storage)
         !$acc exit data delete(self % faces(iFace) % geom % x)
         !$acc exit data delete(self % faces(iFace) % geom % h)
         !$acc exit data delete(self % faces(iFace) % geom % normal)
         !$acc exit data delete(self % faces(iFace) % geom % t1)
         !$acc exit data delete(self % faces(iFace) % geom % t2)
         !$acc exit data delete(self % faces(iFace) % geom % jacobian)
         !$acc exit data delete(self % faces(iFace) % geom % dWall)
         !$acc exit data delete(self % faces(iFace) % geom % Surface)
         !$acc exit data delete(self % faces(iFace) % geom)
#ifdef CAHNHILLIARD
         !$acc exit data delete(self % faces(iFace) % storage(1) % c)     ! CHE concentration
         !$acc exit data delete(self % faces(iFace) % storage(2) % c)     ! CHE concentration
         !$acc exit data delete(self % faces(iFace) % storage(1) % c_x)   ! CHE concentration x-gradient
         !$acc exit data delete(self % faces(iFace) % storage(2) % c_x)   ! CHE concentration x-gradient
         !$acc exit data delete(self % faces(iFace) % storage(1) % c_y)   ! CHE concentration y-gradient
         !$acc exit data delete(self % faces(iFace) % storage(2) % c_y)   ! CHE concentration y-gradient
         !$acc exit data delete(self % faces(iFace) % storage(1) % c_z)   ! CHE concentration z-gradient
         !$acc exit data delete(self % faces(iFace) % storage(2) % c_z)   ! CHE concentration z-gradient
         !$acc exit data delete(self % faces(iFace) % storage(1) % mu)    ! CHE chemical potential
         !$acc exit data delete(self % faces(iFace) % storage(2) % mu)    ! CHE chemical potential
         !$acc exit data delete(self % faces(iFace) % storage(1) % mu_x)  ! CHE chemical potential x-gradient
         !$acc exit data delete(self % faces(iFace) % storage(2) % mu_x)  ! CHE chemical potential x-gradient
         !$acc exit data delete(self % faces(iFace) % storage(1) % mu_y)  ! CHE chemical potential y-gradient
         !$acc exit data delete(self % faces(iFace) % storage(2) % mu_y)  ! CHE chemical potential y-gradient
         !$acc exit data delete(self % faces(iFace) % storage(1) % mu_z)  ! CHE chemical potential z-gradient
         !$acc exit data delete(self % faces(iFace) % storage(2) % mu_z)  ! CHE chemical potential z-gradient
         !$acc exit data delete(self % faces(iFace) % storage(1) % v)     ! CHE flow field velocity
         !$acc exit data delete(self % faces(iFace) % storage(2) % v)     ! CHE flow field velocity
#endif
#ifdef MULTIPHASE
         !$acc exit data delete(self % faces(iFace) % storage(1) % invMa2) ! Storage for the density*artificial compressibility factor
         !$acc exit data delete(self % faces(iFace) % storage(2) % invMa2) ! Storage for the density*artificial compressibility factor
#endif
         !$acc exit data delete(self % faces(iFace))
      enddo
      
      nZones = size(self % zones)
      do zoneID=1, nZones
         !$acc exit data delete (self % zones(zoneID) % no_of_faces)
         !$acc exit data delete (self % zones(zoneID) % Name)
         !$acc exit data delete (self % zones(zoneID) % faces)
         !$acc exit data delete (self % zones(zoneID) % zoneBCType)
         !$acc exit data delete (self % zones(zoneID) % zoneBCName)
         !$acc exit data delete (self % zones(zoneID) % assocPeriodZone)
         !$acc exit data delete (self % zones(zoneID) % marker)
         !$acc exit data delete (self % zones(zoneID) % toBeDeleted)     
         !$acc exit data delete (self % zones(zoneID))
      enddo

      DO i = lbound(NodalStorage,1), ubound(NodalStorage,1)
         if (.not. NodalStorage(i) % Constructed) cycle
         !$acc exit data delete (NodalStorage(i) % hatD)
         if (allocated(NodalStorage(i) % sharpD)) then
            !$acc exit data delete (NodalStorage(i) % sharpD)
         end if
         !$acc exit data delete (NodalStorage(i) % D)
         !$acc exit data delete (NodalStorage(i) % b)
         !$acc exit data delete (NodalStorage(i) % v)
         !$acc exit data delete (NodalStorage(i) % w)
         !$acc exit data delete (NodalStorage(i) % x)
      END DO
      !$acc exit data delete (NodalStorage)

#ifdef _HAS_MPI_
      !$acc exit data delete (self % faces_mpi)
      !$acc exit data delete (self % elements_mpi)
      call MPIFaces_ExitMPIFacesStorage(self % MPIfaces)
#endif
      !$acc exit data delete(self % faces_interior ) 
      !$acc exit data delete(self % faces_boundary )
      !$acc exit data delete (self % elements_sequential )

#if defined(NAVIERSTOKES) && defined(_OPENACC)
      if (allocated(self % nodeOffset)) call MapVolumeStorage(self, .false.)
#endif

      !$acc exit data delete(self % nodes)
      !$acc exit data delete(self % faces)
      !$acc exit data delete (self % zones)
      !$acc exit data delete (self % storage)
      !$acc exit data delete (self % elements)
      !$acc exit data delete (self)

      print*, "I am done de-allocating the device data"
 
   end subroutine HexMesh_ExitDeviceData

   subroutine HexMesh_UpdateHostData(self)
      use Physics
      implicit none
      !-----------------------------------------------------------
      class(HexMesh)                  :: self
      !-----------------------------------------------------------
      integer :: eID
      !-----------------------------------------------------------

      !$acc wait

      do eID = 1, SIZE(self % elements)
         !$acc update self(self % elements(eID) % storage % Q)
         !$acc update self(self % elements(eID) % storage % U_x)
         !$acc update self(self % elements(eID) % storage % U_y)
         !$acc update self(self % elements(eID) % storage % U_z)
         !$acc update self(self % elements(eID) % storage % mu_ns)
         !$acc update self(self % elements(eID) % storage % mu_turb_NS)
         !$acc update self(self % elements(eID) % storage % LS_NS)
#ifdef CAHNHILLIARD
         !$acc update self(self % elements(eID) % storage % mu)
#endif
      enddo
      
      !$acc wait

   end subroutine HexMesh_UpdateHostData

   subroutine HexMesh_UpdateDeviceSolution(self)
!
!     -----------------------------------------------------------
!     Copy the host solution Q to the device, e.g. after it has
!     been modified on the host by a problem file. No-op in CPU
!     builds and before the device data has been created.
!     -----------------------------------------------------------
!
      implicit none
      !-----------------------------------------------------------
      class(HexMesh)                  :: self
      !-----------------------------------------------------------
      integer :: eID
      !-----------------------------------------------------------

      !$acc wait

      do eID = 1, SIZE(self % elements)
         !$acc update device(self % elements(eID) % storage % Q) if_present
      enddo

      !$acc wait

   end subroutine HexMesh_UpdateDeviceSolution

   subroutine HexMesh_UpdateFacesHostData(self)
      use Physics
      implicit none
      !-----------------------------------------------------------
      class(HexMesh)                  :: self
      !-----------------------------------------------------------
      integer :: fID
      !-----------------------------------------------------------

      !$acc wait

      do fID = 1, SIZE(self % faces)
         !$acc update self(self % faces(fID) % storage(1) % Q)
         !$acc update self(self % faces(fID) % storage(1) % Qdot)
         !$acc update self(self % faces(fID) % storage(2) % Q)
         !$acc update self(self % faces(fID) % storage(2) % Qdot)
#ifdef FLOW
         !$acc update self(self % faces(fID) % storage(1) % U_x)
         !$acc update self(self % faces(fID) % storage(1) % U_y)
         !$acc update self(self % faces(fID) % storage(1) % U_z)
         !$acc update self(self % faces(fID) % storage(2) % U_x)
         !$acc update self(self % faces(fID) % storage(2) % U_y)
         !$acc update self(self % faces(fID) % storage(2) % U_z)
#endif
#if defined(NAVIERSTOKES)
         !$acc update self(self % faces(fID) % storage(1) % u_tau_NS)
         !$acc update self(self % faces(fID) % storage(2) % u_tau_NS)
         !$acc update self(self % faces(fID) % storage(1) % mu_NS)
         !$acc update self(self % faces(fID) % storage(2) % mu_NS)
#endif
#ifdef CAHNHILLIARD
         !$acc update self(self % faces(fID) % storage(1) % mu)
         !$acc update self(self % faces(fID) % storage(2) % mu)
#endif
#if (defined(CAHNHILLIARD) && (!defined(FLOW)))
         !$acc update self(self % faces(fID) % storage(1) % c_x)
         !$acc update self(self % faces(fID) % storage(1) % c_y)
         !$acc update self(self % faces(fID) % storage(1) % c_z)
         !$acc update self(self % faces(fID) % storage(2) % c_x)
         !$acc update self(self % faces(fID) % storage(2) % c_y)
         !$acc update self(self % faces(fID) % storage(2) % c_z)
#endif

      enddo
      
      !$acc wait

   end subroutine HexMesh_UpdateFacesHostData

   subroutine HexMesh_UpdateHostStatistics(self)
      use Physics
      implicit none
      !-----------------------------------------------------------
      class(HexMesh)                  :: self
      !-----------------------------------------------------------
      integer :: eID
      !-----------------------------------------------------------
      !$acc wait

      do eID = 1, SIZE(self % elements)
            !$acc update self(self % elements(eID) % storage % stats % data)
      enddo
      
      !$acc wait

   end subroutine HexMesh_UpdateHostStatistics

   subroutine HexMesh_SetStorageToEqn(self, which)
      implicit none
      class(HexMesh), target :: self
      integer, intent(in)    :: which
!
!     ---------------
!     Local variables
!     ---------------
!
      integer  :: off, ns, c, mu, nssa, caa
      integer  :: eID, fID

      call GetStorageEquations(off, ns, c, mu, nssa, caa)


      if ( which .eq. ns .or. which .eq. nssa .or. which .eq. caa) then
#ifdef FLOW
         self % storage % Q => self % storage % QNS
         self % storage % QDot => self % storage % QDotNS
         self % storage % PrevQ(1:,1:) => self % storage % PrevQNS(1:,1:)

         do eID = 1, self % no_of_elements
            call self % elements(eID) % storage % SetStorageToNS
         end do

         do fID = 1, size(self % faces)
            call self % faces(fID) % storage(1) % SetStorageToNS
            call self % faces(fID) % storage(2) % SetStorageToNS
         end do  
#endif

      elseif ( which .eq. c ) then
#if defined(CAHNHILLIARD)
         self % storage % Q => self % storage % c
         self % storage % QDot => self % storage % cDot
         self % storage % PrevQ => self % storage % PrevC

         do eID = 1, self % no_of_elements
            call self % elements(eID) % storage % SetStorageToCH_c
         end do

         do fID = 1, size(self % faces)
            call self % faces(fID) % storage(1) % SetStorageToCH_c
            call self % faces(fID) % storage(2) % SetStorageToCH_c
         end do
#endif
      elseif ( which .eq. mu ) then
#if defined(CAHNHILLIARD)
         self % storage % Q => self % storage % c
         self % storage % QDot => self % storage % cDot
         self % storage % PrevQ => self % storage % PrevC

         do eID = 1, self % no_of_elements
            call self % elements(eID) % storage % SetStorageToCH_mu
         end do

         do fID = 1, size(self % faces)
            call self % faces(fID) % storage(1) % SetStorageToCH_mu
            call self % faces(fID) % storage(2) % SetStorageToCH_mu
         end do
#endif
      end if

   end subroutine HexMesh_SetStorageToEqn
!
!///////////////////////////////////////////////////////////////////////
!
!  ---------------------------------------------------------------
!  Checks if the representation is conforming on a zone (Boundary)
!  ---------------------------------------------------------------
   function HexMesh_ConformingOnZone (self,zoneID) result(conforming)
      implicit none
      !-----------------------------------------------------------
      class(HexMesh), intent(in) :: self
      integer       , intent(in) :: zoneID
      logical                    :: conforming
      !-----------------------------------------------------------
      integer :: fIdx   ! Local face index in zone
      integer :: fID    ! Face index
      integer :: eID    ! Element index
      integer :: eSide  ! Side of the element in contact with boundary
      integer :: nFace  ! Counter for neighbor faces
      !-----------------------------------------------------------

      if (zoneID < lbound(self % zones,1) .or. zoneID > ubound(self % zones,1) ) error stop 'HexMesh_ConformingOnZone :: Out of bounds'

      conforming = .TRUE.
      do fIdx = 1, self % zones(zoneID) % no_of_faces

         fID   = self % zones(zoneID) % faces(fIdx)
         eID   = self % faces(fID) % elementIDs(1)
         eSide = self % faces(fID) % elementSide(1)

         ! loop over the faces that are shared between boundary elements
         do nFace = 1, 4
            associate (f => self % faces ( self % elements(eID) % faceIDs (neighborFaces(nFace,eSide) ) ) )

            if (f % FaceType == HMESH_BOUNDARY) cycle

            if (any(f % NfLeft /= f % NfRight)) then
               conforming = .FALSE.
               return
            end if

            end associate
         end do

      end do

   end function
#if defined(INCNS) && defined(CAHNHILLIARD)
   subroutine HexMesh_ConvertDensityToPhaseField(self)
!
!     *************************************************************
!     Convert density to phase field only in element interior nodes
!     *************************************************************
!
      implicit none
      class(HexMesh),   intent(inout)  :: self
!
!     ---------------
!     Local variables
!     ---------------
!
      integer  :: eID, fID

      associate(rho1 => dimensionless % rho(1), &
                rho2 => dimensionless % rho(2))
      do eID = 1, self % no_of_elements
         associate(c => self % elements(eID) % storage % c, &
                   Q => self % elements(eID) % storage % QNS)
         c(1,:,:,:) = (-rho1 - rho2 + 2.0_RP * Q(INSRHO,:,:,:))/(rho2-rho1)
         end associate
      end do

      end associate
   end subroutine HexMesh_ConvertDensityToPhaseField

   subroutine HexMesh_ConvertPhaseFieldToDensity(self)
!
!     *************************************************************
!     Convert density to phase field only in element interior nodes
!     *************************************************************
!
      implicit none
      class(HexMesh),   intent(inout)  :: self
!
!     ---------------
!     Local variables
!     ---------------
!
      integer  :: eID, fID

      associate(rho1 => dimensionless % rho(1), &
                rho2 => dimensionless % rho(2))
      do eID = 1, self % no_of_elements
         associate(c => self % elements(eID) % storage % c, &
                   Q => self % elements(eID) % storage % QNS)
         Q(INSRHO,:,:,:) = 0.5_RP*(rho1*(1.0_RP-c(1,:,:,:)) + rho2*(1.0_RP + c(1,:,:,:)))
         end associate
      end do

      end associate

   end subroutine HexMesh_ConvertPhaseFieldToDensity
#endif
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!    subroutine HexMesh_ConvertGradientVariables(self, nEqn, nGradEqn)
!       USE Physics
!       USE VariableConversion
!       USE PhysicsStorage
!       implicit none
!       class(HexMesh),   intent(inout)  :: self
!       integer,          intent(in)     :: nEqn
!       integer,          intent(in)     :: nGradEqn
! !
! !     ---------------
! !     Local variables
! !     ---------------
! !
!       integer  :: fID, i, j

!       select case(grad_vars)
   
!       case(GRADVARS_STATE)

! !$omp do schedule(runtime) private(fID)
!          !$acc parallel loop gang present(self)
!          do fID = 1, size(self % faces)
!             !$acc loop collapse(2)
!             do j = 0, self % faces(fID) % Nf(2) ;  do i = 0, self % faces(fID) % Nf(1)
!                call NSGradientVariables_STATE(nEqn, nGradEqn, self % faces(fID) % storage(1) % Q(:,i,j), self % faces(fID) % storage(1) % Q_aux(:,i,j))
!                call NSGradientVariables_STATE(nEqn, nGradEqn, self % faces(fID) % storage(2) % Q(:,i,j), self % faces(fID) % storage(2) % Q_aux(:,i,j))   
!             enddo    ;     enddo
!          end do
!       !$acc end parallel loop
! !$omp end do 

!       case(GRADVARS_ENTROPY)

! !$omp do schedule(runtime) private(fID)
!          !$acc parallel loop gang present(self)
!          do fID = 1, size(self % faces)
!             !$acc loop collapse(2)
!             do j = 0, self % faces(fID) % Nf(2) ;  do i = 0, self % faces(fID) % Nf(1)
!                call NSGradientVariables_ENTROPY(nEqn, nGradEqn, self % faces(fID) % storage(1) % Q(:,i,j), self % faces(fID) % storage(1) % Q_aux(:,i,j))
!                call NSGradientVariables_ENTROPY(nEqn, nGradEqn, self % faces(fID) % storage(2) % Q(:,i,j), self % faces(fID) % storage(2) % Q_aux(:,i,j))   
!             enddo    ;     enddo
!          end do
!       !$acc end parallel loop
! !$omp end do 

!       case(GRADVARS_ENERGY)
! !$omp do schedule(runtime) private(fID)
!          !$acc parallel loop gang present(self)
!          do fID = 1, size(self % faces)
!             !$acc loop collapse(2)
!             do j = 0, self % faces(fID) % Nf(2) ;  do i = 0, self % faces(fID) % Nf(1)
!                call NSGradientVariables_ENERGY(nEqn, nGradEqn, self % faces(fID) % storage(1) % Q(:,i,j), self % faces(fID) % storage(1) % Q_aux(:,i,j))
!                call NSGradientVariables_ENERGY(nEqn, nGradEqn, self % faces(fID) % storage(2) % Q(:,i,j), self % faces(fID) % storage(2) % Q_aux(:,i,j))   
!             enddo    ;     enddo
!          end do
!          !$acc end parallel loop
! !$omp end do 

!       end select

!    end subroutine HexMesh_ConvertGradientVariables
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  --------------------------------------------------------
!  Adapts a mesh to new polynomial orders NNew
!  --------------------------------------------------------
subroutine HexMesh_pAdapt_MPI (self, NNew, controlVariables)
   implicit none
   !-arguments-----------------------------------------
   class(HexMesh), target  , intent(inout)   :: self
   integer                 , intent(in)      :: NNew(NDIM,self % no_of_elements)
   type(FTValueDictionary) , intent(in)      :: controlVariables
   !-local-variables-----------------------------------
   integer :: eID, fID, STLNum
   logical :: saveGradients, FaceComputeQdot
   logical :: analyticalJac   ! Do we need analytical Jacobian storage?
   type(Element)   , pointer :: e
   type(Face)      , pointer :: f
   real(kind=RP)             :: sensor_value

#if (!defined(NAVIERSTOKES) || !defined(INCNS))
   logical, parameter            :: computeGradients = .true.
#endif
   !---------------------------------------------------

!     **************************************
!     Check if resulting mesh is anisotropic
!     **************************************
   if ( maxval(NNew) /= minval(NNew) ) self % anisotropic = .TRUE.

   self % uniformOrder = .TRUE.
   self % NDOF = 0
   do eID=1, self % no_of_elements
      self % NDOF = self % NDOF + product( NNew(:,eID) + 1 )
      if (any(NNew(:,eID) /= NNew(:,1))) self % uniformOrder = .FALSE.
   end do

!     ********************
!     Some initializations
!     ********************
   saveGradients = controlVariables % logicalValueForKey("save gradients with solution")
   FaceComputeQdot = controlVariables % containsKey("acoustic analogy")
   analyticalJac  = self % storage % anJacobian

!     ************************
!     Clean IBM Mask
!     ************************
   if (self % IBM% active) then
      do STLNum = 1, self% IBM% NumOfSTL
         call self% IBM% CleanMask( self % elements, self % no_of_elements, STLNum )
      end do
   end if

!     *********************************************
!     Adapt individual elements (geometry excluded)
!     *********************************************
!$omp parallel do schedule(runtime) private(e)
   do eID=1, self % no_of_elements
      e => self % elements(eID)   ! Associate fails(!) here
      if ( all( e % Nxyz == NNew(:,eID)) ) then
         cycle
      else
         sensor_value = e % storage % sensor
         call e % pAdapt ( NNew(:,eID), self % nodeType, saveGradients, self % storage % prevSol_num )
         e % storage % sensor = sensor_value
!$omp critical
         self % Nx(eID) = NNew(1,eID)
         self % Ny(eID) = NNew(2,eID)
         self % Nz(eID) = NNew(3,eID)
!$omp end critical
      end if
   end do
!$omp end parallel do    

!     *************************
!     Adapt corresponding faces
!     *************************

!     Destruct faces storage
!     ----------------------
!$omp parallel do schedule(runtime) 
   do fID=1, self % no_of_faces  !Destruct All faces storage
      if (associated(self % faces(fID) % storage)) then
         call self % faces(fID) % storage % destruct
         deallocate(self % faces(fID) % storage)
         nullify(self % faces(fID) % storage)
      end if
   end do
!$omp end parallel do

!     Set connectivities
!     ------------------
   call self % SetConnectivitiesAndLinkFaces (self % nodeType)

!     Construct faces storage
!     -----------------------
!$omp parallel do schedule(runtime) private(f)
   do fID=1, self % no_of_faces  !Construct All faces storage
      f => self % faces( fID )
      allocate(f % storage(2))
      call f % storage(1) % Construct(NDIM, f % Nf, f % NelLeft , computeGradients, analyticalJac, FaceComputeQdot)
      call f % storage(2) % Construct(NDIM, f % Nf, f % NelRight, computeGradients, analyticalJac, FaceComputeQdot)
   end do
!$omp end parallel do

!     ********************
!     Reconstruct geometry
!     ********************

   !* 1. Adapted elements
   !* 2. Surrounding faces of adapted elements
   !* 3. Neighbor elements of adapted elements whose intermediate face's geometry was adapted
   !* 4. Faces and elements that share a boundary with a reconstructed face (3D non-conforming representations)

!     Destruct old
!     ------------
   do eID=1, self % no_of_elements
      call self % elements (eID) % geom % destruct
   end do
   
   do eID=1, self % no_of_elements 
      e => self % elements(eID)
      do fID=1, 6
         if (associated(self % faces( e % faceIDs(fID) ) % geom)) then
            call self % faces( e % faceIDs(fID) ) % geom % destruct
            deallocate(self % faces( e % faceIDs(fID) ) % geom)
            nullify(self % faces( e % faceIDs(fID) ) % geom)
         end if
      end do
   end do

!     Construct new
!     ------------

   call self % ConstructGeometry()

!     ************************
!     Construct IBM Mask
!     ************************
   if (self % IBM% active) then
!$omp parallel do schedule(runtime) private(e)
      do eID=1, self % no_of_elements
         e => self % elements(eID) 
         if (allocated(e% isInsideBody)) deallocate(e% isInsideBody)
         if (allocated(e% isForcingPoint)) deallocate(e% isForcingPoint)
         if (allocated(e% STL)) deallocate(e% STL)

         call e % ConstructIBM(e% Nxyz(1), e% Nxyz(2), e% Nxyz(3), self% IBM% NumOfSTL)
      end do
!$omp end parallel do 

      do STLNum = 1, self% IBM% NumOfSTL
         call self% IBM% build(self % elements, self % no_of_elements, self % NDOF, .false.)
      end do
   end if

#if defined(NAVIERSTOKES)
   call self % ComputeWallDistances()
#endif

!     *********
!     Finish up
!     *********
   call self % PrepareForIO
   nullify (e)
   nullify (f)

end subroutine HexMesh_pAdapt_MPI
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  ------------------------------------------------------------------------
!  Adapts a mesh to new polynomial orders NNew. 
!  Optimized version of HexMesh_Adapt_MPI, but this one does not work with MPI
!  This subroutine is required for pAdaptationClassTE
!  ------------------------------------------------------------------------
   subroutine HexMesh_pAdapt (self, NNew, controlVariables)
      implicit none
      !-arguments-----------------------------------------
      class(HexMesh), target  , intent(inout)   :: self
      integer                 , intent(in)      :: NNew(NDIM,self % no_of_elements)
      type(FTValueDictionary) , intent(in)      :: controlVariables
      !-local-variables-----------------------------------
      integer :: eID, fID, zoneID
      logical :: saveGradients, FaceComputeQdot
      logical :: analyticalJac   ! Do we need analytical Jacobian storage?
      type(IntegerDataLinkedList_t) :: elementList
      type(IntegerDataLinkedList_t) :: facesList
      type(IntegerDataLinkedList_t) :: zoneList
      integer         , allocatable :: zoneArray(:)
      integer         , allocatable :: facesArray(:)
      integer         , allocatable :: elementArray(:)
      type(Zone_t)    , pointer :: zone
      type(Element)   , pointer :: e
      type(Face)      , pointer :: f
#if (!defined(NAVIERSTOKES) || !(defined(INCNS)))
      logical, parameter            :: computeGradients = .true.
#endif
      !---------------------------------------------------

!     **************************************
!     Check if resulting mesh is anisotropic
!     **************************************
      if ( maxval(NNew) /= minval(NNew) ) self % anisotropic = .TRUE.

      self % uniformOrder = .TRUE.
      self % NDOF = 0
      do eID=1, self % no_of_elements
         self % NDOF = self % NDOF + product( NNew(:,eID) + 1 )
         if (any(NNew(:,eID) /= NNew(:,1))) self % uniformOrder = .FALSE.
      end do

!     ********************
!     Some initializations
!     ********************
      saveGradients = controlVariables % logicalValueForKey("save gradients with solution")
      FaceComputeQdot = controlVariables % containsKey("acoustic analogy")

      facesList      = IntegerDataLinkedList_t(.FALSE.)
      elementList    = IntegerDataLinkedList_t(.FALSE.)
      zoneList = IntegerDataLinkedList_t(.FALSE.)
      analyticalJac  = self % storage % anJacobian

!     *********************************************
!     Adapt individual elements (geometry excluded)
!     *********************************************
!$omp parallel do schedule(runtime) private(fID, e)
      do eID=1, self % no_of_elements
         e => self % elements(eID)   ! Associate fails(!) here
         if ( all( e % Nxyz == NNew(:,eID)) ) then
            cycle
         else
            call e % pAdapt ( NNew(:,eID), self % nodeType, saveGradients, self % storage % prevSol_num )
!$omp critical
            self % Nx(eID) = NNew(1,eID)
            self % Ny(eID) = NNew(2,eID)
            self % Nz(eID) = NNew(3,eID)
            call elementList % add (eID)
            do fID=1, 6
               call facesList   % add (e % faceIDs(fID))
               if (self % faces(e % faceIDs(fID)) % FaceType  /= HMESH_BOUNDARY) then
                  call elementList % add ( mpi_partition % global2localeID (e % Connection(fID) % globID) )
               end if
            end do
!$omp end critical

         end if
!~         end associate
      end do
!$omp end parallel do

      call facesList % ExportToArray(facesArray, .TRUE.)

!     *************************
!     Adapt corresponding faces
!     *************************

!     Destruct faces storage
!     ----------------------
!$omp parallel do schedule(runtime)
      do fID=1, size(facesArray)
         if (associated(self % faces( facesArray(fID) ) % storage)) then
            call self % faces( facesArray(fID) ) % storage % destruct
            deallocate(self % faces( facesArray(fID) ) % storage)
            nullify(self % faces( facesArray(fID) ) % storage)
         end if
      end do
!$omp end parallel do

!     Set connectivities
!     ------------------
      call self % SetConnectivitiesAndLinkFaces (self % nodeType, facesArray)

!     Construct faces storage
!     -----------------------
!$omp parallel do private(f) schedule(runtime)
      do fID=1, size(facesArray)
         f => self % faces( facesArray(fID) )  ! associate fails here in intel compilers
         allocate(f % storage(2))
         call f % storage(1) % Construct(NDIM, f % Nf, f % NelLeft , computeGradients, analyticalJac, FaceComputeQdot)
         call f % storage(2) % Construct(NDIM, f % Nf, f % NelRight, computeGradients, analyticalJac, FaceComputeQdot)
      end do
!$omp end parallel do

!     ********************
!     Reconstruct geometry
!     ********************

      !* 1. Adapted elements
      !* 2. Surrounding faces of adapted elements
      !* 3. Neighbor elements of adapted elements whose intermediate face's geometry was adapted
      !* 4. Faces and elements that share a boundary with a reconstructed face (3D non-conforming representations)


      if (self % anisotropic .and. (.not. self % meshIs2D) ) then

!        Check if any of the faces belongs to a boundary
!        -----------------------------------------------
         do fID=1, size(facesArray)
            associate (f => self % faces( facesArray(fID) ) )
            if ( f % FaceType == HMESH_BOUNDARY ) then
               call zoneList % add (f % zone)
            end if
            end associate
         end do

!        Add the corresponding faces and elements
!        ----------------------------------------
         call zoneList % ExportToArray (zoneArray)

         do zoneID=1, size(zoneArray)
            zone => self % zones( zoneArray(zoneID) )    ! Compiler bug(?): If zone was implemented as associate, gfortran would not compile
            do fID=1, zone % no_of_faces
               call facesList   % add ( zone % faces(fID) )
               call elementList % add ( self % faces(zone % faces(fID)) % elementIDs(1) )
            end do
         end do
         deallocate (zoneArray   )
      end if

      deallocate ( facesArray )

      call facesList   % ExportToArray(facesArray  , .TRUE.)
      call elementList % ExportToArray(elementArray, .TRUE.)

!     Destruct old
!     ------------
      do eID=1, size (elementArray)
         call self % elements (elementArray(eID)) % geom % destruct
      end do
      do fID=1, size (facesArray)
         if (associated(self % faces (facesArray(fID)) % geom)) then
            call self % faces (facesArray(fID)) % geom % destruct
            deallocate(self % faces (facesArray(fID)) % geom)
            nullify(self % faces (facesArray(fID)) % geom)
         end if
      end do

      call self % ConstructGeometry(facesArray, elementArray)

#if defined(NAVIERSTOKES)
      call self % ComputeWallDistances(facesArray, elementArray)
#endif

!     *********
!     Finish up
!     *********
      call self % PrepareForIO

      call facesList    % destruct
      call elementList  % destruct
      call zoneList     % destruct
      nullify (zone)
      nullify (e)
      nullify (f)
      deallocate (facesArray  )
      deallocate (elementArray)

   end subroutine HexMesh_pAdapt
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  HexMesh_Assign:
!  Subroutine to assign a HexMesh to another.
!  It turns out that an "impure" procedure with explicit OMP is more efficient than pure or elemental in this case.
!
   subroutine HexMesh_Assign (to, from)
      implicit none
      !-arguments----------------------------------------
      class(HexMesh), intent(inout), target :: to
      type (HexMesh), intent(in)    :: from
      !-local-variables----------------------------------
      integer :: eID
      !--------------------------------------------------
      to % numberOfFaces      = from % numberOfFaces
      to % nodeType           = from % nodeType
      to % no_of_elements     = from % no_of_elements
      to % no_of_allElements  = from % no_of_allElements
      to % dt_restriction     = from % dt_restriction
      to % NDOF               = from % NDOF

      to % meshFileName       = from % meshFileName
      to % meshIs2D           = from % meshIs2D
      to % dir2D              = from % dir2D

      to % anisotropic        = from % anisotropic
      to % uniformOrder       = from % uniformOrder
      to % child              = from % child
      to % ignoreBCnonConformities = from % child

      safedeallocate (to % Nx)
      allocate ( to % Nx ( size(from % Nx) ) )
      to % Nx = from % Nx

      safedeallocate (to % Ny)
      allocate ( to % Ny ( size(from % Ny) ) )
      to % Ny = from % Ny

      safedeallocate (to % Nz)
      allocate ( to % Nz ( size(from % Nz) ) )
      to % Nz = from % Nz

      to % storage = from % storage

      safedeallocate (to % nodes)
      allocate ( to % nodes ( size(from % nodes) ) )
!$omp parallel do schedule(runtime)
      do eID=1, size(from % nodes)
         to % nodes(eID) = from % nodes(eID)
      end do
!$omp end parallel do

      safedeallocate (to % faces)
      allocate ( to % faces ( size(from % faces) ) )
!$omp parallel do schedule(runtime)
      do eID=1, size(from % faces)
         to % faces(eID) = from % faces(eID)
      end do
!$omp end parallel do
      safedeallocate (to % elements)
      allocate ( to % elements ( size(from % elements) ) )
!$omp parallel do schedule(runtime)
      do eID=1, from % no_of_elements
         to % elements(eID) = from % elements(eID)
      end do
!$omp end parallel do

!
!     The copied request handles belong to "from": the copy must not wait on them
!
      call MPIFaces_WaitForSends(to % MPIfaces)
      to % MPIfaces = from % MPIfaces
      call MPIFaces_ResetRequests(to % MPIfaces)

      safedeallocate (to % zones)
      allocate ( to % zones ( size(from % zones) ) )
      to % zones = from % zones

!
!     Point elements' storage
!     -----------------------
!$omp parallel do schedule(runtime)
      do eID = 1, to % no_of_elements
         to % elements(eID) % storage => to % storage % elements(eID)
      end do
!$omp end parallel do

      safedeallocate(to % elements_sequential)
      safedeallocate(to % elements_mpi       )
      safedeallocate(to % faces_interior     )
      safedeallocate(to % faces_mpi          )
      safedeallocate(to % faces_boundary     )

      allocate(to % elements_sequential(size(from % elements_sequential)))
      allocate(to % elements_mpi       (size(from % elements_mpi       )))
      allocate(to % faces_interior     (size(from % faces_interior     )))
      allocate(to % faces_mpi          (size(from % faces_mpi          )))
      allocate(to % faces_boundary     (size(from % faces_boundary     )))

      to % elements_sequential = from % elements_sequential
      to % elements_mpi        = from % elements_mpi
      to % faces_interior      = from % faces_interior
      to % faces_mpi           = from % faces_mpi
      to % faces_boundary      = from % faces_boundary


   end subroutine HexMesh_Assign

   subroutine HexMesh_UpdateHOArrays(self)
      implicit none
      !-arguments-----------------------------------------
      class(HexMesh), target  , intent(inout)   :: self
      !-local-variables-----------------------------------
      type(IntegerDataLinkedList_t)         :: HO_elementList
      type(IntegerDataLinkedList_t)         :: LO_elementList
      type(IntegerDataLinkedList_t)         :: faceInteriorList
      type(IntegerDataLinkedList_t)         :: faceBoundaryList
      type(IntegerDataLinkedList_t)         :: elementMPIList
      type(IntegerDataLinkedList_t)         :: elementSequentialList
      integer                               :: eID, fID, face, i
      !--------------------------------------------------
      
      HO_elementList            = IntegerDataLinkedList_t(.FALSE.)
      LO_elementList            = IntegerDataLinkedList_t(.FALSE.)
      faceInteriorList          = IntegerDataLinkedList_t(.FALSE.)
      faceBoundaryList          = IntegerDataLinkedList_t(.FALSE.)
      elementMPIList            = IntegerDataLinkedList_t(.FALSE.)
      elementSequentialList     = IntegerDataLinkedList_t(.FALSE.)

      if( allocated(self % HO_Elements) ) then
         deallocate(self % HO_Elements)
      endif

      if ( allocated(self % LO_Elements)) then
         deallocate(self % LO_Elements)
      endif

      if( allocated(self % HO_FacesInterior) ) then
         deallocate(self % HO_FacesInterior)
      endif

      if( allocated(self % HO_FacesBoundary) ) then
         deallocate(self % HO_FacesBoundary)
      endif

      if( allocated(self % HO_ElementsSequential) ) then
         deallocate(self % HO_ElementsSequential)
      endif

      ! All elements and faces
      do eID=1, self % no_of_elements
         if ( maxval( self % elements(eID) % Nxyz) > 1 ) then
            call HO_elementList % add(eID)
            do fID=1, 6
               face = self % elements(eID) % faceIDs(fID)
               if (self % faces(face) % FaceType  /= HMESH_BOUNDARY) then
                  call faceInteriorList % add (face)
               else
                  call faceBoundaryList % add (face)
               end if
            end do
         else
            call LO_elementList % add(eID)
         endif
      end do

      ! Sequential elements
      do i=1, size(self % elements_sequential)
         eID = self % elements_sequential(i)
         if ( maxval( self % elements(eID) % Nxyz) > 1 ) then
            call elementSequentialList % add(eID)
         endif
      end do


      call HO_elementList        % ExportToArray(self % HO_Elements, .TRUE.)
      call LO_elementList        % ExportToArray(self % LO_Elements, .TRUE.)
      call faceInteriorList      % ExportToArray(self % HO_FacesInterior, .TRUE.)
      call faceBoundaryList      % ExportToArray(self % HO_FacesBoundary, .TRUE.)
      call elementSequentialList % ExportToArray(self % HO_ElementsSequential, .TRUE.)

      call HO_elementList        % destruct
      call LO_elementList        % destruct
      call faceInteriorList      % destruct
      call faceBoundaryList      % destruct
      call elementSequentialList % destruct

#ifdef _HAS_MPI_
      if ( MPI_Process % doMPIAction ) then
         if( allocated(self % HO_ElementsMPI) ) then
            deallocate(self % HO_ElementsMPI)
         endif

         do i=1, size(self % elements_mpi)
            eID = self % elements_mpi(i)
            if ( maxval( self % elements(eID) % Nxyz) > 1 ) then
               call elementMPIList % add(eID)
            endif
         end do

         call elementMPIList % ExportToArray(self % HO_ElementsMPI, .TRUE.)
      end if
#endif
call elementMPIList % destruct 

   end subroutine HexMesh_UpdateHOArrays

!
!////////////////////////////////////////////////////////////////////////
!
!     -----------------------------------------------------------------------------
!     Computes the local (element-wise) gradients of the gradient variables using
!     the DG differentiation matrix. The gradients are stored in U_x, U_y, U_z.
!
!        * gradVars = GRADVARS_STATE: the gradients of the first nGradEqn entries
!          of the state, Q, are computed directly (no conversion, no scratch).
!        * Otherwise: the state is first transformed into the requested gradient
!          variables (GradientVariables_Selector), which are stored in the
!          scratch array Q_grad, and the gradients of Q_grad are computed.
!     -----------------------------------------------------------------------------
!
   subroutine HexMesh_ComputeLocalGradient(self, nEqn, nGradEqn, gradVars)
      implicit none
      !-arguments-----------------------------------------
      type(HexMesh), intent(inout)   :: self
      integer,       intent(in)      :: nEqn
      integer,       intent(in)      :: nGradEqn
      integer,       intent(in)      :: gradVars
      !--------------------------------------------------

      if ( gradVars == GRADVARS_STATE ) then
         call HexMesh_ComputeLocalGradient_State(self, nGradEqn)
      else
         call HexMesh_ComputeLocalGradient_GradVars(self, nEqn, nGradEqn, gradVars)
      end if

   end subroutine HexMesh_ComputeLocalGradient

#if defined(NAVIERSTOKES) && defined(_OPENACC) && !defined(SPALARTALMARAS)
   subroutine ComputeLocalGradientFlat(mesh)
      implicit none
      type(HexMesh), intent(inout) :: mesh
      integer, parameter :: width = 128
      integer :: batch, eID, first, nx, ny, nz, plane, nPoints
      integer :: i, j, k, l, node, p, dir
      real(kind=RP) :: xi(NGRAD), eta(NGRAD), zeta(NGRAD), invJac

      batch = 1
      if (mesh % uniformOrder) batch = max(1, width / product(mesh % elements(1) % Nxyz + 1))

      !$acc parallel loop gang vector_length(width) present(mesh) async(1) private(first,nx,ny,nz,plane,nPoints)
      do eID = 1, size(mesh % elements), batch
         nx = mesh % elements(eID) % Nxyz(1)
         ny = mesh % elements(eID) % Nxyz(2)
         nz = mesh % elements(eID) % Nxyz(3)
         plane = (nx + 1)*(ny + 1)
         first = mesh % nodeOffset(eID)
         nPoints = plane*(nz + 1)*min(batch, size(mesh % elements) - eID + 1)

         !$acc loop vector private(i,j,k,node,xi,eta,zeta,invJac)
         do p = 0, nPoints - 1
            node = first + p
            i = mod(p, nx + 1)
            j = mod(p / (nx + 1), ny + 1)
            k = mod(p / plane, nz + 1)

            xi = 0.0_RP
            !$acc loop seq
            do l = 0, nx
               xi = xi + mesh % volumeQ(:,node+l-i) * NodalStorage(nx) % D(i,l)
            end do
            eta = 0.0_RP
            !$acc loop seq
            do l = 0, ny
               eta = eta + mesh % volumeQ(:,node+(l-j)*(nx+1)) * NodalStorage(ny) % D(j,l)
            end do
            zeta = 0.0_RP
            !$acc loop seq
            do l = 0, nz
               zeta = zeta + mesh % volumeQ(:,node+(l-k)*plane) * NodalStorage(nz) % D(k,l)
            end do
            invJac = mesh % volumeInvJac(node)
            !$acc loop seq
            do dir = 1, NDIM
               mesh % volumeGrad(:,node,dir) = (xi   * mesh % volumeJa(dir,node,IX) + &
                                                 eta  * mesh % volumeJa(dir,node,IY) + &
                                                 zeta * mesh % volumeJa(dir,node,IZ)) * invJac
            end do
         end do
      end do
      !$acc end parallel loop
   end subroutine ComputeLocalGradientFlat
#endif

   subroutine HexMesh_ComputeLocalGradient_State(self, nGradEqn)
      implicit none
      !-arguments-----------------------------------------
      type(HexMesh), intent(inout)   :: self
      integer,       intent(in)      :: nGradEqn
      !-local-variables-----------------------------------
      integer :: eID, nStored, width
      !--------------------------------------------------
      if ( size(self % elements) == 0 ) return
!
!     Number of variables stored in Q (e.g. the multiphase solver computes
!     the concentration gradient from the first entry of the flow state)
!     --------------------------------------------------------------------
#if defined(NAVIERSTOKES) && defined(_OPENACC) && !defined(SPALARTALMARAS)
      if (allocated(self % volumeInvJac) .and. nGradEqn == NGRAD) then
         call ComputeLocalGradientFlat(self)
         return
      end if
#endif
      nStored = size(self % elements(1) % storage % Q, 1)

#ifdef _OPENACC
      width = merge(32, 128, self % NDOF / size(self % elements) <= 27)
#endif
!$omp do schedule(runtime)
      !$acc parallel loop gang vector_length(width) present(self) async(1)
      do eID = 1 , size(self % elements)
         call HexElement_ComputeLocalGradient(self % elements(eID), nStored, nGradEqn, self % elements(eID) % storage % Q)
      end do
      !$acc end parallel loop
!$omp end do

   end subroutine HexMesh_ComputeLocalGradient_State

   subroutine HexMesh_ComputeLocalGradient_GradVars(self, nEqn, nGradEqn, gradVars)
      implicit none
      !-arguments-----------------------------------------
      type(HexMesh), intent(inout)   :: self
      integer,       intent(in)      :: nEqn
      integer,       intent(in)      :: nGradEqn
      integer,       intent(in)      :: gradVars
      !-local-variables-----------------------------------
      integer :: eID, i, j, k
      !--------------------------------------------------
#ifdef FLOW
      if ( nGradEqn /= NGRAD ) then
         write(STD_OUT,'(A,I0,A)') "Gradient variables are only available for the flow equations (nGradEqn = ", nGradEqn, ")."
         errorMessage(STD_OUT)
         error stop
      end if

!$omp do schedule(runtime)
      !$acc parallel loop gang vector_length(128) present(self) async(1)
      do eID = 1 , size(self % elements)
!
!        Transform the state into the gradient variables
!        -----------------------------------------------
         !$acc loop vector collapse(3)
         do k = 0, self % elements(eID) % Nxyz(3) ; do j = 0, self % elements(eID) % Nxyz(2) ; do i = 0, self % elements(eID) % Nxyz(1)
#ifdef MULTIPHASE
            call GradientVariables_Selector(gradVars, nEqn, NGRAD, self % elements(eID) % storage % Q(:,i,j,k), &
                                            self % elements(eID) % storage % Q_grad(:,i,j,k), &
                                            self % elements(eID) % storage % rho(i,j,k), &
                                            self % elements(eID) % storage % mu(1,i,j,k))
#else
            call GradientVariables_Selector(gradVars, nEqn, NGRAD, self % elements(eID) % storage % Q(:,i,j,k), &
                                            self % elements(eID) % storage % Q_grad(:,i,j,k), 0.0_RP, 0.0_RP)
#endif
         end do         ; end do         ; end do
!
!        Compute their gradients
!        -----------------------
         call HexElement_ComputeLocalGradient(self % elements(eID), NGRAD, NGRAD, self % elements(eID) % storage % Q_grad)
      end do
      !$acc end parallel loop
!$omp end do
#else
      write(STD_OUT,'(A)') "Gradient variables other than the state are only available for the flow equations."
      errorMessage(STD_OUT)
      error stop
#endif

   end subroutine HexMesh_ComputeLocalGradient_GradVars

   subroutine HexMesh_findElementsInsideCube(mesh, cubeCoords, array)
      use IntegerDataLinkedList
      implicit none
      class(HexMesh), intent(in) :: mesh
      real(rp), intent(in) :: cubeCoords(6) ! [x0, x1, y0, y1, z0, z1]
      integer, allocatable, intent(out) :: array(:)

      ! Local variables
      type(IntegerDataLinkedList_t) :: Data
      integer :: eID

      ! Find elements inside cube
      Data = IntegerDataLinkedList_t(.false.)
      do eID = 1, mesh % no_of_elements
         if (intersect(mesh % elements(eID) % surfInfo % corners, cubeCoords)) then
               call Data % Add(eID)
         end if
      end do
      call Data % ExportToArray(array)
      call Data % destruct

   end subroutine HexMesh_findElementsInsideCube

   logical function intersect(corners, cube)
      ! Returns true if the corners of the element are inside the cube.
      ! Curved elements are considered straight-sided.
      ! We define that the element intersects the cube if:
      ! any x-coordinate of the corners belongs to [x0, x1] AND
      ! any y-coordinate of the corners belongs to [y0, y1] AND
      ! any z-coordinate of the corners belongs to [z0, z1]
      use ElementConnectivityDefinitions, only: NODES_PER_ELEMENT
      implicit none
      real(kind=RP), intent(in)   :: corners(NDIM,NODES_PER_ELEMENT)
      real(kind=RP), intent(in)   :: cube(6) ! [x0, x1, y0, y1, z0, z1]

      ! Local variables
      logical :: isInside
      integer :: i

      isInside = .false.
      do i = 1, NODES_PER_ELEMENT
         if ((cube(1) <= corners(1,i)) .and. (corners(1,i) <= cube(2))) isInside = .true.
      end do
      if (.not. isInside) then
         intersect = .false.
         return
      end if

      isInside = .false.
      do i = 1, NODES_PER_ELEMENT
         if ((cube(3) <= corners(2,i)) .and. (corners(2,i) <= cube(4))) isInside = .true.
      end do
      if (.not. isInside) then
         intersect = .false.
         return
      end if

      isInside = .false.
      do i = 1, NODES_PER_ELEMENT
         if ((cube(5) <= corners(3,i)) .and. (corners(3,i) <= cube(6))) isInside = .true.
      end do
      if (.not. isInside) then
         intersect = .false.
         return
      end if
      ! At this point, isInside is true.
      intersect = .true.

   end function intersect

END MODULE HexMeshClass
