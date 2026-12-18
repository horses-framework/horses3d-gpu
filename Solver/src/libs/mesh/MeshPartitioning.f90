#include "Includes.h"
module MeshPartitioning
   use SMConstants
   use MeshTypes
   use HexMeshClass
   use PartitionedMeshClass
   use FileReadingUtilities            , only: RemovePath, getFileName

   private
   public   PerformMeshPartitioning, PerformMeshPartitioningInParallel, ReadMeshPartitioningFile

   contains
      subroutine PerformMeshPartitioning(mesh, no_of_allElements, no_of_domains, partitions, useWeights, Nx, Ny, Nz)
         implicit none
         type(HexMesh), intent(in)  :: mesh
         integer,       intent(in)  :: no_of_allElements
         integer,       intent(in)  :: no_of_domains
         type(PartitionedMesh_t)    :: partitions(no_of_domains)
         logical,       intent(in)  :: useWeights
         integer,       intent(in)  :: Nx(no_of_allElements), Ny(no_of_allElements), Nz(no_of_allElements)
!
!        ---------------
!        Local variables
!        ---------------
!
         integer               :: fID, domain
         integer               :: elementsDomain(no_of_allElements)
!
!        Initialize partitions
!        ---------------------
         do domain = 1, no_of_domains
            partitions(domain) = PartitionedMesh_t(domain)
         end do
!
!        Get each domain elements and nodes
!        ----------------------------------
         call GetElementsDomain(mesh, no_of_allElements, no_of_domains, elementsDomain, partitions, useWeights, Nx, Ny, Nz)
!
!        Get the partition boundary faces
!        --------------------------------
         call GetPartitionBoundaryFaces(mesh, no_of_domains, elementsDomain, partitions)

!
!        Export partitions file
!        ----------------------
         call CreatePartitioningFolder(no_of_domains)
         call WritePartitionsFile(mesh % meshFileName, mesh % no_of_elements, elementsDomain)
         do domain = 1, no_of_domains
            call WriteMeshPartitioningFile(mesh % meshFileName, no_of_domains, domain, partitions(domain), &
                                           allocated(mesh % HOPRnodeIDs))
         end do

      end subroutine PerformMeshPartitioning
!
!////////////////////////////////////////////////////////////////////////
!
!     -----------------------------------------------------------------------------
!     Mesh partitioning without reading the mesh in serial: each rank computes its
!     own partition (mpi_partition) reading only its part of the mesh file.
!     -> Only for HDF5 (HOPR) meshes and SFC partitioning
!     -> The partitioning information is written to files as in PerformMeshPartitioning
!     -----------------------------------------------------------------------------
      subroutine PerformMeshPartitioningInParallel(meshFileName, no_of_allElements, no_of_domains, useWeights, Nx, Ny, Nz, periodRelative)
         use MPI_Process_Info
         use Read_HDF5Mesh_HOPR, only: ConstructPartition_FromHDF5File
#ifdef _HAS_MPI_
         use mpi
#endif
         implicit none
         character(len=*), intent(in) :: meshFileName
         integer,          intent(in) :: no_of_allElements
         integer,          intent(in) :: no_of_domains
         logical,          intent(in) :: useWeights
         integer,          intent(in) :: Nx(no_of_allElements), Ny(no_of_allElements), Nz(no_of_allElements)
         logical,          intent(in) :: periodRelative
!
!        ---------------
!        Local variables
!        ---------------
!
         integer, allocatable :: elementsDomain(:)
         integer              :: ierr

         if (MPI_Partitioning /= SFC_PARTITIONING) then
            write(STD_OUT,*) 'ERROR :: The parallel mesh partitioning is only available for SFC partitioning.'
            error stop
         end if
!
         if (MPI_Process % isRoot) write(STD_OUT,'(/,5X,A)') "Partitioning mesh in parallel (SFC)..."
!
!        Get each domain elements (every rank computes the same SFC partitioning)
!        -------------------------------------------------------------------------
         allocate(elementsDomain(no_of_allElements))
         call GetSFCElementsPartition(no_of_domains, no_of_allElements, elementsDomain, useWeights, Nx, Ny, Nz)
!
!        Construct the partition of this rank
!        ------------------------------------
         mpi_partition = PartitionedMesh_t(MPI_Process % rank)
         call ConstructPartition_FromHDF5File(meshFileName, no_of_allElements, elementsDomain, periodRelative)
!
!        Export partitions files
!        -----------------------
         if (MPI_Process % isRoot) then
            call CreatePartitioningFolder(no_of_domains)
            call WritePartitionsFile(meshFileName, no_of_allElements, elementsDomain)
         end if
#ifdef _HAS_MPI_
         call mpi_barrier(MPI_COMM_WORLD, ierr)
#endif
         call WriteMeshPartitioningFile(meshFileName, no_of_domains, MPI_Process % rank + 1, mpi_partition, .true.)

         deallocate(elementsDomain)

      end subroutine PerformMeshPartitioningInParallel

      subroutine GetElementsDomain(mesh, no_of_allElements, no_of_domains, elementsDomain, partitions, useWeights, Nx, Ny, Nz)
         use IntegerDataLinkedList
         use MPI_Process_Info
         implicit none
         type(HexMesh), intent(in)              :: mesh
         integer,       intent(in)              :: no_of_allElements
         integer,       intent(in)              :: no_of_domains
         integer,       intent(out)             :: elementsDomain(mesh % no_of_elements)
         type(PartitionedMesh_t), intent(inout) :: partitions(no_of_domains)      
         logical,       intent(in)  :: useWeights
         integer,       intent(in)  :: Nx(no_of_allElements), Ny(no_of_allElements), Nz(no_of_allElements)
!
!        ---------------
!        Local variables
!        ---------------
!
         integer, allocatable :: nodesDomain(:)


         allocate(nodesDomain(size(mesh % nodes)))
!
!        **********************************************
!        Set which elements belong to each domain using
!        **********************************************
!
         select case (MPI_Partitioning)
!     
!           Space-filling curve partitioning
!           --------------------------------
            case (SFC_PARTITIONING)
               call GetSFCElementsPartition(no_of_domains, no_of_allElements, elementsDomain, useWeights, Nx, Ny, Nz)
!     
!           METIS partitioning
!           ------------------
            case (METIS_PARTITIONING)
               call GetMETISElementsPartition(mesh, no_of_domains, elementsDomain, nodesDomain, useWeights)
         end select
!
!        ****************************************
!        Get which nodes belong to each partition
!        ****************************************
!
         call GetNodesPartition(mesh, no_of_domains, elementsDomain, partitions)   

         deallocate(nodesDomain)   
         
      end subroutine GetElementsDomain

!
!////////////////////////////////////////////////////////////////////////
!
      subroutine GetNodesPartition(mesh, no_of_domains, elementsDomain, partitions)
         use Utilities, only: Qsort
         implicit none
     
         type(HexMesh), intent(in)              :: mesh
         integer,       intent(in)              :: no_of_domains
         integer,       intent(in)              :: elementsDomain(mesh%no_of_elements)
         type(PartitionedMesh_t), intent(inout) :: partitions(no_of_domains)
     
         integer              :: nvertex, i, j, k, ipoint, jpoint
         integer              :: idomain, npoints, ielem
         logical              :: isnewpoint, meshIsHOPR
         integer, allocatable :: points(:), HOPRpoints(:)
         logical, allocatable :: mask(:)  ! Mask array for node uniqueness
         integer              :: max_nodes
     
         nvertex = 8
         meshIsHOPR = allocated(mesh%HOPRnodeIDs)
         max_nodes = 0
         do ielem = 1, mesh%no_of_elements
            max_nodes = max(maxval(mesh%elements(ielem)%nodeIDs(:)), max_nodes)
         end do

         allocate(mask(max_nodes))  ! One-time allocation
     
         do idomain = 1, no_of_domains
             partitions(idomain)%no_of_elements = count(elementsDomain == idomain)
             allocate(partitions(idomain)%elementIDs(partitions(idomain)%no_of_elements))
             allocate(points(nvertex * partitions(idomain)%no_of_elements))
             points = 0
     
             if (meshIsHOPR) then
                 allocate(HOPRpoints(nvertex * partitions(idomain)%no_of_elements))
                 HOPRpoints = 0
             end if
     
             mask = .false.  ! Reset mask for new domain
             k = 0
             npoints = 0
             do ielem = 1, mesh%no_of_elements
                 if (elementsDomain(ielem) == idomain) then
                     k = k + 1
                     partitions(idomain)%elementIDs(k) = ielem
                     do j = 1, nvertex
                         jpoint = mesh%elements(ielem)%nodeIDs(j)
                         if (.not. mask(jpoint)) then
                             npoints = npoints + 1
                             points(npoints) = jpoint
                             mask(jpoint) = .true.
                             if (meshIsHOPR) HOPRpoints(npoints) = mesh%HOPRnodeIDs(jpoint)
                         end if
                     end do
                 end if
             end do
     
             allocate(partitions(idomain)%nodeIDs(npoints))
             partitions(idomain)%nodeIDs = points(1:npoints)
     
             if (meshIsHOPR) then
                 allocate(partitions(idomain)%HOPRnodeIDs(npoints))
                 partitions(idomain)%HOPRnodeIDs = HOPRpoints(1:npoints)
             end if
     
             if (.not. meshIsHOPR) call Qsort(partitions(idomain)%nodeIDs)
     
             partitions(idomain)%no_of_nodes = npoints
     
             deallocate(points)
             if (allocated(HOPRpoints)) deallocate(HOPRpoints)
         end do
     
         deallocate(mask)
     end subroutine GetNodesPartition
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine GetPartitionBoundaryFaces(mesh, no_of_domains, elementsDomain, partitions)
 
         implicit none
         type(HexMesh), intent(in)  :: mesh
         integer,       intent(in)  :: no_of_domains
         integer,       intent(in)  :: elementsDomain(mesh % no_of_elements)
         type(PartitionedMesh_t)    :: partitions(no_of_domains)
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: fID, eL, eR, dL, dR, domain
         integer  :: bfaceID(no_of_domains)
!
!        *******************************************
!        Get the number of boundary faces per domain 
!        *******************************************
!
         do fID = 1, size(mesh % faces)
            associate(f => mesh % faces(fID))
!
!           Cycle non-interior faces
!           ------------------------
            if ( f % faceType .ne. HMESH_INTERIOR ) cycle
!
!           Create references to left and right elements
!           --------------------------------------------
            associate( eL => mesh % elements(f % elementIDs(1)), &
                       eR => mesh % elements(f % elementIDs(2)))
!
!           Get each elements domain
!           ------------------------
            dL = elementsDomain(eL % eID)
            dR = elementsDomain(eR % eID)
!
!           Cycle if both elements belong to the same domain
!           ------------------------------------------------
            if ( dL .eq. dR ) cycle 
!
!           Otherwise, the face is a domain boundary face for domains dL and dR
!           -------------------------------------------------------------------
            partitions(dL) % no_of_mpifaces = partitions(dL) % no_of_mpifaces + 1
            partitions(dR) % no_of_mpifaces = partitions(dR) % no_of_mpifaces + 1

            end associate
            end associate
         end do
!
!        **************************************
!        Allocate boundary faces-related memory
!        **************************************
!
         do domain = 1, no_of_domains
            associate(nFaces => partitions(domain) % no_of_mpifaces)
            allocate(partitions(domain) % mpiface_elements(nFaces))
            allocate(partitions(domain) % element_mpifaceSide(nFaces))
            allocate(partitions(domain) % element_mpifaceSideOther(nFaces))
            allocate(partitions(domain) % mpiface_rotation(nFaces))
            allocate(partitions(domain) % mpiface_elementSide(nFaces))
            allocate(partitions(domain) % mpiface_sharedDomain(nFaces))
            allocate(partitions(domain) % mpiface_rotaryAngle(nFaces))
            end associate
         end do
!
!        ***************************
!        Get each boundary face data
!        ***************************
!
         bfaceID = 0
         do fID = 1, size(mesh % faces)
            associate(f => mesh % faces(fID))
!
!           Cycle non-interior faces
!           ------------------------
            if ( f % faceType .ne. HMESH_INTERIOR ) cycle
!
!           Create references to left and right elements
!           --------------------------------------------
            associate( eL => mesh % elements(f % elementIDs(1)), &
                       eR => mesh % elements(f % elementIDs(2)))
!
!           Get each elements domain
!           ------------------------
            dL = elementsDomain(eL % eID)
            dR = elementsDomain(eR % eID)
!
!           Cycle if both elements belong to the same domain
!           ------------------------------------------------
            if ( dL .eq. dR ) cycle 
!
!           Otherwise, the face is a domain boundary face for domains dL and dR
!           -------------------------------------------------------------------
            bfaceID(dL) = bfaceID(dL) + 1 
            bfaceID(dR) = bfaceID(dR) + 1 
!
!           Get the elements
!           ----------------
            partitions(dL) % mpiface_elements(bfaceID(dL)) = eL % eID
            partitions(dR) % mpiface_elements(bfaceID(dR)) = eR % eID
!
!           Get the face sides in the elements (current partition)
!           ------------------------------------------------------
            partitions(dL) % element_mpifaceSide(bfaceID(dL)) = f % elementSide(1)
            partitions(dR) % element_mpifaceSide(bfaceID(dR)) = f % elementSide(2)
!
!           Get the face sides in the elements (neighbor partition)
!           ------------------------------------------------------
            partitions(dL) % element_mpifaceSideOther(bfaceID(dL)) = f % elementSide(2)
            partitions(dR) % element_mpifaceSideOther(bfaceID(dR)) = f % elementSide(1)
!
!           Get the face rotation
!           ---------------------
            partitions(dL) % mpiface_rotation(bfaceID(dL)) = f % rotation 
            partitions(dR) % mpiface_rotation(bfaceID(dR)) = f % rotation 
!
!           Get the element face side
!           -------------------------
            partitions(dL) %  mpiface_elementSide(bfaceID(dL)) = 1
            partitions(dR) %  mpiface_elementSide(bfaceID(dR)) = 2
!
!           Get the shared domain
!           ---------------------
            partitions(dL) % mpiface_sharedDomain(bfaceID(dL)) = dR
            partitions(dR) % mpiface_sharedDomain(bfaceID(dR)) = dL
!
!           Get the rotary angle (0: not rotary periodic)
!           ---------------------------------------------
            partitions(dL) % mpiface_rotaryAngle(bfaceID(dL)) = f % rotaryAngle
            partitions(dR) % mpiface_rotaryAngle(bfaceID(dR)) = f % rotaryAngle

            end associate
            end associate
         end do

      end subroutine GetPartitionBoundaryFaces
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     --------------------------------
!     Space-filling curve partitioning
!     --------------------------------
      subroutine GetSFCElementsPartition(no_of_domains, no_of_allElements, elementsDomain, useWeights, Nx, Ny, Nz)
         implicit none
         !-arguments--------------------------------------------------
         integer, intent(in)    :: no_of_domains
         integer, intent(in)    :: no_of_allElements
         integer, intent(inout) :: elementsDomain(no_of_allElements)
         logical, intent(in)    :: useWeights
         integer, intent(in)    :: Nx(no_of_allElements), Ny(no_of_allElements), Nz(no_of_allElements)
         !-local-variables--------------------------------------------
         integer :: elems_per_domain(no_of_domains)
         integer :: biggerdomains
         integer :: first, last, domain
         integer :: ielem, ndof, max_dof, dof_in_domain
         integer :: dof_per_domain(no_of_domains), start_index(no_of_domains+1)
         logical                :: neddWeights
         integer, allocatable, target   :: weights(:)
         !------------------------------------------------------------

         neddWeights = .false.

         if (useWeights) then
             allocate(weights(no_of_allElements))
             do ielem=1,no_of_allElements
                 weights(ielem) = (Nx(ielem) + 1) * (Ny(ielem) + 1) * (Nz(ielem) + 1)
             end do
             if (maxval(weights) .eq. minval(weights)) then
                 neddWeights = .false.
                 deallocate(weights)
             else
                 neddWeights = .true.
                 ndof = sum(weights)
             endif
         end if 
         
         elems_per_domain = no_of_allElements / no_of_domains
         biggerdomains = mod(no_of_allElements,no_of_domains)
         elems_per_domain(1:biggerdomains) = elems_per_domain(1:biggerdomains) + 1
         
         first = 1
         do domain = 1, no_of_domains
            last = first + elems_per_domain(domain) - 1
            elementsDomain(first:last) = domain
            first = last + 1
         end do

         if (neddWeights) then

             max_dof = ndof / no_of_domains
             start_index = 1
             do domain = 1, no_of_domains
                 start_index(domain+1) = start_index(domain) + elems_per_domain(domain)
             end do

             do domain = 1, no_of_domains-1
                 if (start_index(domain) .ge. start_index(domain+1)) start_index(domain+1) = start_index(domain) + 1
                 dof_in_domain = sum(weights(start_index(domain):start_index(domain+1)))
                 do ielem=1,no_of_allElements
                     if (dof_in_domain .lt. max_dof) then
                         start_index(domain+1) = start_index(domain+1) + 1
                         dof_in_domain = sum(weights(start_index(domain):start_index(domain+1)))
                         if (abs(dof_in_domain-max_dof) .le. abs(dof_in_domain-max_dof+weights(start_index(domain+1)+1))) exit
                     else
                         start_index(domain+1) = start_index(domain+1) - 1
                         dof_in_domain = sum(weights(start_index(domain):start_index(domain+1)))
                         if (abs(dof_in_domain-max_dof) .le. abs(dof_in_domain-max_dof-weights(start_index(domain+1)-1))) exit
                     end if
                 end do
             end do

             dof_per_domain = 0
             do domain = 1, no_of_domains
                 dof_per_domain(domain) = sum(weights(start_index(domain):start_index(domain+1)-1))
             end do

             do domain = 1, no_of_domains
                elementsDomain(start_index(domain):start_index(domain+1)-1) = domain
             end do

         end if
         
      end subroutine GetSFCElementsPartition
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     ---------------------------------
!     Write the partitions' information
!     ---------------------------------
      subroutine WritePartitionsFile(meshFileName, no_of_elements, elementsDomain)
         implicit none
         !-arguments--------------------------------------------------
         character(len=*), intent(in)  :: meshFileName
         integer         , intent(in)  :: no_of_elements
         integer         , intent(in)  :: elementsDomain(no_of_elements)
         !-local-variables--------------------------------------------
         character(LINE_LENGTH)     :: pmeshName
         integer                    :: fID, eID
         !------------------------------------------------------------
         
         pmeshName = "./MESH/" // trim(removePath(getFileName(meshFileName))) // ".pmesh"
         
         open(newunit = fID, file=trim(pmeshName),action='write')
         
         write(fID,*) no_of_elements
         do eID = 1, no_of_elements
            write(fID,*) elementsDomain(eID)
         end do
            
         close(fID)
         
      end subroutine WritePartitionsFile

      ! Folder where the partitioning files are stored
      function PartitioningFolder(no_of_domains) result(path)
         implicit none
         integer, intent(in)    :: no_of_domains
         character(LINE_LENGTH) :: path

         write(path,'(A,I0,A)') "./MESH/partitioning_", no_of_domains, "_ranks/"
      end function PartitioningFolder

      ! Create the partitioning folder if not present (call it from one rank only)
      subroutine CreatePartitioningFolder(no_of_domains)
         implicit none
         integer, intent(in) :: no_of_domains

         call execute_command_line("mkdir -p " // trim(PartitioningFolder(no_of_domains)))
      end subroutine CreatePartitioningFolder

      ! This routine writes the file of one partition (in the MESH folder) containing all the
      ! mesh partitioning information. In the serial partitioning, the master rank calls it for 
      ! every partition. In the parallel partitioning, every rank writes its own partition.
      ! Currently, this is done in ASCII format...
      ! This could be improved by using the hdf5 library and using a single binary file.
      subroutine WriteMeshPartitioningFile(meshFileName, no_of_domains, pID, partition, meshIsHOPR)
         implicit none
         !-arguments--------------------------------------------------
         character(len=*),        intent(in) :: meshFileName
         integer,                 intent(in) :: no_of_domains
         integer,                 intent(in) :: pID
         type(PartitionedMesh_t), intent(in) :: partition
         logical,                 intent(in) :: meshIsHOPR
         !-local-variables--------------------------------------------
         character(LINE_LENGTH)     :: pmeshName
         character(LINE_LENGTH)     :: pID_ch
         integer                    :: fileID, eID, nID, fID
         !------------------------------------------------------------

         write(pID_ch, '(I0)') pID

         pmeshName = trim(PartitioningFolder(no_of_domains)) // trim(removePath(getFileName(meshFileName))) // "_" // trim(pID_ch) // ".partitioning"
         open(newunit = fileID, file=trim(pmeshName),action='write')
         
         write(fileID,*) no_of_domains, pID, MPI_Partitioning

         write(fileID,*) partition % no_of_nodes, partition % no_of_elements, partition % no_of_mpifaces
         ! Write nodeIDs
         do nID = 1, partition % no_of_nodes
            write(fileID,*) partition % nodeIDs(nID)
         end do
         ! Write elementIDs
         do eID = 1, partition % no_of_elements
            write(fileID,*) partition % elementIDs(eID)
         end do
         ! Write mpiface_elements
         do fID = 1, partition % no_of_mpifaces
            write(fileID,*) partition % mpiface_elements(fID)
         end do
         ! Write element_mpifaceSide
         do fID = 1, partition % no_of_mpifaces
            write(fileID,*) partition % element_mpifaceSide(fID)
         end do
         ! Write element_mpifaceSideOther
         do fID = 1, partition % no_of_mpifaces
            write(fileID,*) partition % element_mpifaceSideOther(fID)
         end do
         ! Write mpiface_rotation
         do fID = 1, partition % no_of_mpifaces
            write(fileID,*) partition % mpiface_rotation(fID)
         end do
         ! Write mpiface_elementSide
         do fID = 1, partition % no_of_mpifaces
            write(fileID,*) partition % mpiface_elementSide(fID)
         end do
         ! Write mpiface_sharedDomain
         do fID = 1, partition % no_of_mpifaces
            write(fileID,*) partition % mpiface_sharedDomain(fID)
         end do
         ! Write mpiface_rotaryAngle
         do fID = 1, partition % no_of_mpifaces
            write(fileID,*) partition % mpiface_rotaryAngle(fID)
         end do
         
         write(fileID,*) "meshIsHOPR", meshIsHOPR

         if (meshIsHOPR) then
            ! Write HOPRnodeIDs
            do nID = 1, partition % no_of_nodes
               write(fileID,*) partition % HOPRnodeIDs(nID)
            end do
         end if

         close(fileID)
            
      end subroutine WriteMeshPartitioningFile

      ! This routine reads the partitioning files (written by WriteMeshPartitioningFile) in 
      ! parallel (this routine is called by each rank independently and each rank reads in a 
      ! file). Currently, this is done in ASCII format.
      ! This could be improved by using the hdf5 library and using a single binary file.
      subroutine ReadMeshPartitioningFile(no_of_domains, meshFileName)
         use MPI_Process_Info
         use ReadMeshFile, only: MeshFileType
         implicit none
         !-arguments--------------------------------------------------
         !type(HexMesh), intent(in)  :: mesh
         integer,          intent(in)  :: no_of_domains
         character(len=*), intent(in)  :: meshFileName
         !-local-variables--------------------------------------------
         character(LINE_LENGTH)     :: pmeshName, path
         character(LINE_LENGTH)     :: pID_ch
         integer                    :: fileID, eID, pID, nID, fID
         integer                    :: no_of_domains_in, pID_in
         logical :: meshIsHOPR, fileExists, meshIsHOPR_in
         !------------------------------------------------------------
         
         meshIsHOPR = (MeshFileType(meshFileName) == HOPRMESH)

         pID = MPI_Process % rank + 1
         write(pID_ch, '(I0)') pID
         path = PartitioningFolder(no_of_domains)

         pmeshName = trim(path) // trim(removePath(getFileName(meshFileName))) // "_" // trim(pID_ch) // ".partitioning"
         ! Throw error if partitioning files do not exist
         inquire(file=trim(pmeshName), exist=fileExists)
         if (.not. fileExists) then
            error stop ':: Partitioning files not present'
         end if
         
         open(newunit = fileID, file=trim(pmeshName),action='read')
         
         ! Read in no_of_domains and pID and throw error if inconsistent
         read(fileID,*) no_of_domains_in, pID_in, MPI_Partitioning
         if ((no_of_domains_in /= no_of_domains) .or. (pID_in /= pID)) then
            error stop ':: Inconsistent partitioning files (no_of_domains or rank)'
         end if

         ! Read in the number of nodes, elements and MPI faces and allocate storage
         read(fileID,*) mpi_partition % no_of_nodes, mpi_partition % no_of_elements, mpi_partition % no_of_mpifaces
         allocate(mpi_partition % nodeIDs                   (mpi_partition % no_of_nodes   )) 
         allocate(mpi_partition % elementIDs                (mpi_partition % no_of_elements))
         allocate(mpi_partition % mpiface_elements          (mpi_partition % no_of_mpifaces))
         allocate(mpi_partition % element_mpifaceSide       (mpi_partition % no_of_mpifaces))
         allocate(mpi_partition % element_mpifaceSideOther  (mpi_partition % no_of_mpifaces))
         allocate(mpi_partition % mpiface_rotation          (mpi_partition % no_of_mpifaces))
         allocate(mpi_partition % mpiface_elementSide       (mpi_partition % no_of_mpifaces))
         allocate(mpi_partition % mpiface_sharedDomain      (mpi_partition % no_of_mpifaces))
         allocate(mpi_partition % mpiface_rotaryAngle  (mpi_partition % no_of_mpifaces))

         ! Read nodeIDs
         do nID = 1, mpi_partition % no_of_nodes
            read(fileID,*) mpi_partition % nodeIDs(nID)
         end do
         ! Read elementIDs
         do eID = 1, mpi_partition % no_of_elements
            read(fileID,*) mpi_partition % elementIDs(eID)
         end do
         ! Read mpiface_elements
         do fID = 1, mpi_partition % no_of_mpifaces
            read(fileID,*) mpi_partition % mpiface_elements(fID)
         end do
         ! Read element_mpifaceSide
         do fID = 1, mpi_partition % no_of_mpifaces
            read(fileID,*) mpi_partition % element_mpifaceSide(fID)
         end do

         ! Read element_mpifaceSideOther
         do fID = 1, mpi_partition % no_of_mpifaces
            read(fileID,*) mpi_partition % element_mpifaceSideOther(fID)
         end do

         ! Read mpiface_rotation
         do fID = 1, mpi_partition % no_of_mpifaces
            read(fileID,*) mpi_partition % mpiface_rotation(fID)
         end do

         ! Read mpiface_elementSide
         do fID = 1, mpi_partition % no_of_mpifaces
            read(fileID,*) mpi_partition % mpiface_elementSide(fID)
         end do

         ! Read mpiface_sharedDomain
         do fID = 1, mpi_partition % no_of_mpifaces
            read(fileID,*) mpi_partition % mpiface_sharedDomain(fID)
         end do

         ! Read mpiface_rotaryAngle
         do fID = 1, mpi_partition % no_of_mpifaces
            read(fileID,*) mpi_partition % mpiface_rotaryAngle(fID)
         end do
         
         ! Read HOPR part
         ! (throw error if no HOPR information is contained but it is needed!)
         read(fileID,*) pID_ch, meshIsHOPR_in ! pID_ch is used as a dummy variable
         if (meshIsHOPR .and. (.not. meshIsHOPR_in)) then
            error stop ":: Partitioning files should contain HOPR information and they don't"
         end if

         if (meshIsHOPR) then
            ! Read HOPRnodeIDs
            allocate(mpi_partition % HOPRnodeIDs(mpi_partition % no_of_nodes   )) 
            do nID = 1, mpi_partition % no_of_nodes
               read(fileID,*) mpi_partition % HOPRnodeIDs(nID)
            end do
         end if

         close(fileID)

         mpi_partition % Constructed = .true.
         mpi_partition % read_from_file = .true.
            
      end subroutine ReadMeshPartitioningFile
         
end module MeshPartitioning
