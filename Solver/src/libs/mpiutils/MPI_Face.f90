#include "Includes.h"
module MPI_Face_Class
   use SMConstants
   use MPI_Process_Info
#ifdef _HAS_MPI_
   use mpi
#endif
#ifdef _OPENACC
   use cudafor
   use openacc
#endif
   implicit none
   private
   public  MPI_FacesSet_t

   public  ConstructMPIFaces, DestructMPIFaces
   public  ConstructMPIFacesStorage, MPIFaces_CreateMPIFacesStorage, MPIFaces_ExitMPIFacesStorage
   public  MPIFaces_WaitForSends, MPIFaces_ResetRequests

   type MPI_Face_t
      integer                    :: nDOFs
      integer                    :: no_of_faces
      integer, allocatable       :: faceIDs(:)
      integer, allocatable       :: faceOffset(:)    ! Number of nodes on preceding faces to this neighbour
      integer, allocatable       :: elementSide(:)
      integer                    :: Nrecv_req
      integer                    :: Qrecv_req
      integer                    :: gradQrecv_req
      integer                    :: AviscFluxRecv_req
      integer                    :: Nsend_req          
      integer                    :: Qsend_req          
      integer                    :: gradQsend_req     
      integer                    :: AviscFluxSend_req  
      integer                    :: sizeQ
      integer                    :: sizeU_xyz
      integer                    :: sizeAviscFlux
      integer      , allocatable :: Nsend(:)          ! Information to send: [fNxi, fNeta, eNxi, eNeta, eNzeta, eGlobID]
      integer      , allocatable :: Nrecv(:)
      real(kind=RP), allocatable :: AviscFluxSend(:)
      real(kind=RP), allocatable :: AviscFluxRecv(:)
      ! We need to do this to make it easier for the compiler and MPI
      ! to do internode transfers in parallel with computation. If the 
      ! arrays are not pinned then we use pageable memory which makes 
      ! buffers. That means it is slower AND cant be processes in parallel
      ! with the computation.  
#ifdef _OPENACC
      real(kind=RP), allocatable, pinned :: Qsend(:)
      real(kind=RP), allocatable, pinned :: U_xyzsend(:)
      real(kind=RP), allocatable, pinned :: Qrecv(:)
      real(kind=RP), allocatable, pinned :: U_xyzrecv(:)
#else
      real(kind=RP), allocatable :: Qsend(:)
      real(kind=RP), allocatable :: U_xyzsend(:)
      real(kind=RP), allocatable :: Qrecv(:)
      real(kind=RP), allocatable :: U_xyzrecv(:)
#endif

      contains
         procedure   :: Construct        => MPI_Face_Construct
         procedure   :: Destruct         => MPI_Face_Destruct
         procedure   :: SendN            => MPI_Face_SendN
         procedure   :: RecvN            => MPI_Face_RecvN
         procedure   :: SendQ            => MPI_Face_SendQ
         procedure   :: RecvQ            => MPI_Face_RecvQ
         procedure   :: SendU_xyz        => MPI_Face_SendU_xyz
         procedure   :: RecvU_xyz        => MPI_Face_RecvU_xyz
         procedure   :: SendAviscFlux    => MPI_Face_SendAviscFlux
         procedure   :: RecvAviscFlux    => MPI_Face_RecvAviscFlux
         procedure   :: WaitForN         => MPI_Face_WaitForN
         procedure   :: WaitForSolution  => MPI_Face_WaitForSolution
         procedure   :: WaitForGradients => MPI_Face_WaitForGradients
         procedure   :: WaitForAviscFlux => MPI_Face_WaitForAviscFlux
   end type MPI_Face_t

   type MPI_FacesSet_t
      logical                          :: constructed = .false.
      type(MPI_Face_t), allocatable    :: faces(:)
   end type MPI_FacesSet_t

   interface MPI_Face_t
      module procedure Construct_MPI_Face
   end interface MPI_Face_t

   contains

      subroutine ConstructMPIFaces(facesSet)
         implicit none
         type(MPI_FacesSet_t)    :: facesSet
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: domain

         if ( MPI_Process % doMPIAction ) then
            allocate(facesSet % faces(MPI_Process % nProcs))

            do domain = 1, MPI_Process % nProcs
               facesSet % faces(domain) = MPI_Face_t()
            end do
         end if

         facesSet % constructed = .TRUE.

      end subroutine ConstructMPIFaces

      subroutine ConstructMPIFacesStorage(facesSet, NCONS, NGRAD, NDOFS)
!
!        ***************************************************
!           Allocates buffers to send and receive.
!           This subroutine is called from:
!               mesh % SetElementConnectivitiesAndLinkFaces
!        ***************************************************
!
         implicit none
         type(MPI_FacesSet_t)    :: facesSet
         integer, intent(in)     :: NCONS, NGRAD
         integer, intent(in)     :: NDOFS(MPI_Process % nProcs)
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: domain
!
!        The send buffers are reallocated below (e.g. after p-adaptation): complete pending sends first
!
         call MPIFaces_WaitForSends(facesSet)

         do domain = 1, MPI_Process % nProcs
            facesSet % faces(domain) % nDOFs         = NDOFS(domain)
            facesSet % faces(domain) % sizeQ         = NCONS * NDOFS(domain)
            facesSet % faces(domain) % sizeU_xyz     = NDIM * NGRAD * NDOFS(domain)
            facesSet % faces(domain) % sizeAviscFlux = NCONS * NDOFS(domain)

            if ( NDOFS(domain) .gt. 0 ) then
               safedeallocate(facesSet % faces(domain) % Qsend)
               safedeallocate(facesSet % faces(domain) % U_xyzsend)
               safedeallocate(facesSet % faces(domain) % Qrecv)
               safedeallocate(facesSet % faces(domain) % U_xyzrecv)
               safedeallocate(facesSet % faces(domain) % AviscFluxSend)
               safedeallocate(facesSet % faces(domain) % AviscFluxRecv)

               allocate( facesSet % faces(domain) % Qsend(NCONS * NDOFS(domain)) )
               allocate( facesSet % faces(domain) % U_xyzsend(NDIM * NGRAD * NDOFS(domain)) )
               allocate( facesSet % faces(domain) % Qrecv(NCONS * NDOFS(domain)) )
               allocate( facesSet % faces(domain) % U_xyzrecv(NDIM * NGRAD * NDOFS(domain)) )
               allocate( facesSet % faces(domain) % AviscFluxSend(NCONS * NDOFS(domain)) )
               allocate( facesSet % faces(domain) % AviscFluxRecv(NCONS * NDOFS(domain)) )
            end if
         end do

      end subroutine ConstructMPIFacesStorage

      subroutine MPIFaces_CreateMPIFacesStorage(facesSet)
         implicit none
         type(MPI_FacesSet_t)    :: facesSet
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: domain

         if ( MPI_Process % doMPIAction ) then
            !$acc enter data copyin(facesSet)
            !$acc enter data copyin(facesSet % faces)
            do domain = 1, MPI_Process % nProcs
                  !$acc enter data copyin(facesSet % faces(domain))
                  !$acc enter data copyin(facesSet % faces(domain) % faceIDs)
                  !$acc enter data copyin(facesSet % faces(domain) % elementSide)
               if ( facesSet % faces(domain) % nDOFs .gt. 0 ) then
                  !$acc enter data copyin(facesSet % faces(domain) % faceOffset)
                  !$acc enter data copyin(facesSet % faces(domain) % Qsend)
                  !$acc enter data copyin(facesSet % faces(domain) % U_xyzsend)
                  !$acc enter data copyin(facesSet % faces(domain) % Qrecv)
                  !$acc enter data copyin(facesSet % faces(domain) % U_xyzrecv)
                  !$acc enter data copyin(facesSet % faces(domain) % AviscFluxSend)
                  !$acc enter data copyin(facesSet % faces(domain) % AviscFluxRecv)
               end if
            end do
         end if
      end subroutine MPIFaces_CreateMPIFacesStorage
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     ---------------------------------------
!     Subroutine to send the polynomial order
!     ---------------------------------------
      subroutine MPI_Face_SendN(self, domain)
         implicit none
         !-arguments-----------------------------------------------
         class(MPI_Face_t)      :: self
         integer, intent(in)    :: domain
         !-local-variables-----------------------------------------
         integer  :: ierr, dummyreq
         !---------------------------------------------------------

#ifdef _HAS_MPI_
         if ( self % no_of_faces .gt. 0 ) then
            call mpi_isend(self % Nsend, 6 * self % no_of_faces, MPI_INT, domain-1, DEFAULT_TAG, &
                           MPI_COMM_WORLD, self % Nsend_req, ierr)
         end if
#endif

      end subroutine MPI_Face_SendN
!     ------------------------------------------
!     Subroutine to receive the polynomial order
!     ------------------------------------------
      subroutine MPI_Face_RecvN(self, domain)
         implicit none
         !-arguments-----------------------------------------------
         class(MPI_Face_t)      :: self
         integer, intent(in)    :: domain
         !-local-variables-----------------------------------------
         integer  :: ierr, dummyreq
         !---------------------------------------------------------
#ifdef _HAS_MPI_
         if ( self % no_of_faces .gt. 0 ) then
            call mpi_irecv(self % Nrecv, 6 * self % no_of_faces, MPI_INT, domain-1, MPI_ANY_TAG, &
                           MPI_COMM_WORLD, self % Nrecv_req, ierr)
         end if
#endif

      end subroutine MPI_Face_RecvN
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine MPI_Face_SendQ(self, domain, nEqn)
         implicit none
         class(MPI_Face_t)    :: self
         integer, intent(in)    :: domain
         integer,    intent(in) :: nEqn
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: ierr, dummyreq

#ifdef _HAS_MPI_
         if ( self % no_of_faces .gt. 0 ) then
            !$acc host_data use_device(self % Qsend)
            call mpi_isend(self % Qsend, nEqn * self % nDOFs, MPI_DOUBLE_PRECISION, domain-1, DEFAULT_TAG, &
                           MPI_COMM_WORLD, self % Qsend_req, ierr)
            !$acc end host_data 
         end if
#endif

      end subroutine MPI_Face_SendQ

      subroutine MPI_Face_RecvQ(self, domain, nEqn)
         implicit none
         class(MPI_Face_t)    :: self
         integer, intent(in)    :: domain
         integer,    intent(in) :: nEqn
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: ierr, dummyreq

#ifdef _HAS_MPI_
         if ( self % no_of_faces .gt. 0 ) then
            !$acc host_data use_device(self % Qrecv)
            call mpi_irecv(self % Qrecv, nEqn * self % nDOFs, MPI_DOUBLE_PRECISION, domain-1, MPI_ANY_TAG, &
                           MPI_COMM_WORLD, self % Qrecv_req, ierr)
            !$acc end host_data 
         end if
#endif

      end subroutine MPI_Face_RecvQ
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine MPI_Face_SendU_xyz(self, domain, nEqn)
         implicit none
         class(MPI_Face_t)    :: self
         integer, intent(in)  :: domain
         integer, intent(in)  :: nEqn
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: ierr, dummyreq

#ifdef _HAS_MPI_
         if ( self % no_of_faces .gt. 0 ) then
            !$acc host_data use_device(self % U_xyzsend)
            call mpi_isend(self % U_xyzsend, nEqn * NDIM * self % nDOFs, MPI_DOUBLE, domain-1, &
                           DEFAULT_TAG, MPI_COMM_WORLD, self % gradQsend_req, ierr)
            !$acc end host_data 
         end if
#endif

      end subroutine MPI_Face_SendU_xyz

      subroutine MPI_Face_RecvU_xyz(self, domain, nEqn)
         implicit none
         class(MPI_Face_t)    :: self
         integer, intent(in)  :: domain
         integer, intent(in)  :: nEqn
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: ierr, dummyreq

#ifdef _HAS_MPI_
         if ( self % no_of_faces .gt. 0 ) then
            !$acc host_data use_device(self % U_xyzrecv)
            call mpi_irecv(self % U_xyzrecv, nEqn * NDIM * self % nDOFs, MPI_DOUBLE, domain-1, &
                           DEFAULT_TAG, MPI_COMM_WORLD, self % gradQrecv_req, ierr)
            !$acc end host_data 
         end if
#endif

      end subroutine MPI_Face_RecvU_xyz
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine MPI_Face_SendAviscFlux(self, domain, nEqn)
         implicit none
         class(MPI_Face_t)      :: self
         integer, intent(in)    :: domain
         integer,    intent(in) :: nEqn
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: ierr, dummyreq

#ifdef _HAS_MPI_
         if ( self % no_of_faces .gt. 0 ) then
            call mpi_isend(self % AviscFluxSend, nEqn * self % nDOFs, MPI_DOUBLE, domain-1, &
                           DEFAULT_TAG, MPI_COMM_WORLD, self % AviscFluxSend_req, ierr)
         end if
#endif

      end subroutine MPI_Face_SendAviscFlux

      subroutine MPI_Face_RecvAviscFlux(self, domain, nEqn)
         implicit none
         class(MPI_Face_t)      :: self
         integer, intent(in)    :: domain
         integer,    intent(in) :: nEqn
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: ierr, dummyreq

#ifdef _HAS_MPI_
         if ( self % no_of_faces .gt. 0 ) then
            call mpi_irecv(self % AviscFluxRecv, nEqn * self % nDOFs, MPI_DOUBLE, domain-1, &
                           MPI_ANY_TAG, MPI_COMM_WORLD, self % AviscFluxRecv_req, ierr)
         end if
#endif

      end subroutine MPI_Face_RecvAviscFlux
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     -------------------------------------------
!     Wait until the polynomial order is received
!     -------------------------------------------
      subroutine MPI_Face_WaitForN(self)
         implicit none
         !-arguments-----------------------------------------------
         class(MPI_Face_t)    :: self
#ifdef _HAS_MPI_
         !-local-variables-----------------------------------------
         integer              :: ierr
         integer              :: status(MPI_STATUS_SIZE)
         !---------------------------------------------------------
         call mpi_wait(self % Nrecv_req, status, ierr)
!
!        Nsend is never refilled, but it must not be deallocated while in flight
!
         call mpi_wait(self % Nsend_req, status, ierr)
#endif

      end subroutine MPI_Face_WaitForN
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine MPI_Face_WaitForSolution(self)
         implicit none
         class(MPI_Face_t)    :: self
#ifdef _HAS_MPI_
!
!        ---------------
!        Local variables
!        ---------------
!
         integer              :: ierr
         integer              :: status(MPI_STATUS_SIZE)

!
!        -----------------------------------
!        Wait until the solution is received
!        -----------------------------------
!            
         call mpi_wait(self % Qrecv_req, status, ierr)
#endif

      end subroutine MPI_Face_WaitForSolution
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine MPI_Face_WaitForGradients(self)
         implicit none
         class(MPI_Face_t)    :: self
#ifdef _HAS_MPI_
!
!
!        ---------------
!        Local variables
!        ---------------
!
         integer              :: ierr, status(MPI_STATUS_SIZE)

!
!        ---------------------------------
!        Wait until gradients are received
!        --------------------------------
!
         call mpi_wait(self % gradQrecv_req, status, ierr)
#endif

      end subroutine MPI_Face_WaitForGradients
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine MPI_Face_WaitForAviscFlux(self)
         implicit none
         class(MPI_Face_t)    :: self
#ifdef _HAS_MPI_
!
!        ---------------
!        Local variables
!        ---------------
!
         integer              :: ierr
         integer              :: status(MPI_STATUS_SIZE)

!
!        -----------------------------------
!        Wait until the solution is received
!        -----------------------------------
!
         call mpi_wait(self % AviscFluxRecv_req, status, ierr)
#endif

      end subroutine MPI_Face_WaitForAviscFlux
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine DestructMPIFaces(facesSet)
         implicit none
         type(MPI_FacesSet_t)    :: facesSet
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: domain

         if ( MPI_Process % doMPIAction ) then
            if ( .not. allocated(facesSet % faces) ) return
!
!           Complete pending sends before their buffers are deallocated
!
            call MPIFaces_WaitForSends(facesSet)

            do domain = 1, MPI_Process % nProcs
               call facesSet % faces(domain) % Destruct()
            end do
            safedeallocate(facesSet % faces)
         end if

      end subroutine DestructMPIFaces
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine MPIFaces_WaitForSends(facesSet)
!
!        ***************************************************************
!           Completes the sends still in flight after the last exchange,
!           so that the send buffers can be freed or reallocated.
!        ***************************************************************
!
         implicit none
         type(MPI_FacesSet_t)    :: facesSet
#ifdef _HAS_MPI_
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: domain, ierr
         integer  :: reqs(4)

         if ( .not. MPI_Process % doMPIAction ) return
         if ( .not. allocated(facesSet % faces) ) return

         do domain = 1, MPI_Process % nProcs
            associate ( f => facesSet % faces(domain) )
            reqs = [f % Nsend_req, f % Qsend_req, f % gradQsend_req, f % AviscFluxSend_req]
            call mpi_waitall(4, reqs, MPI_STATUSES_IGNORE, ierr)
            f % Nsend_req         = MPI_REQUEST_NULL
            f % Qsend_req         = MPI_REQUEST_NULL
            f % gradQsend_req     = MPI_REQUEST_NULL
            f % AviscFluxSend_req = MPI_REQUEST_NULL
            end associate
         end do
#endif

      end subroutine MPIFaces_WaitForSends
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine MPIFaces_ResetRequests(facesSet)
!
!        ***************************************************************
!           Sets all request handles to MPI_REQUEST_NULL. Used on a copy
!           of an MPI_FacesSet_t: the requests belong to the source, and
!           the copy must not wait on (and thereby release) them.
!        ***************************************************************
!
         implicit none
         type(MPI_FacesSet_t)    :: facesSet
#ifdef _HAS_MPI_
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: domain

         if ( .not. allocated(facesSet % faces) ) return

         do domain = 1, size(facesSet % faces)
            facesSet % faces(domain) % Nrecv_req          = MPI_REQUEST_NULL
            facesSet % faces(domain) % Qrecv_req          = MPI_REQUEST_NULL
            facesSet % faces(domain) % gradQrecv_req      = MPI_REQUEST_NULL
            facesSet % faces(domain) % AviscFluxRecv_req  = MPI_REQUEST_NULL
            facesSet % faces(domain) % Nsend_req          = MPI_REQUEST_NULL
            facesSet % faces(domain) % Qsend_req          = MPI_REQUEST_NULL
            facesSet % faces(domain) % gradQsend_req      = MPI_REQUEST_NULL
            facesSet % faces(domain) % AviscFluxSend_req  = MPI_REQUEST_NULL
         end do
#endif

      end subroutine MPIFaces_ResetRequests

      type(MPI_Face_t) function Construct_MPI_Face()
         implicit none

         call MPI_Face_Destruct(Construct_MPI_Face)

      end function Construct_MPI_Face

      subroutine MPI_Face_Construct(self, no_of_faces)
         implicit none
         class(MPI_Face_t) :: self
         integer, intent(in)  :: no_of_faces

         self % no_of_faces = no_of_faces
         allocate(self % faceIDs(no_of_faces))
         allocate(self % faceOffset(no_of_faces))
         allocate(self % elementSide(no_of_faces))

         allocate( self % Nsend(6 * no_of_faces) )
         allocate( self % Nrecv(6 * no_of_faces) )

         self % faceIDs       = -1
         self % elementSide   = -1
#ifdef _HAS_MPI_
         self % Nrecv_req          = MPI_REQUEST_NULL
         self % Qrecv_req          = MPI_REQUEST_NULL
         self % gradQrecv_req      = MPI_REQUEST_NULL
         self % AviscFluxRecv_req  = MPI_REQUEST_NULL
         self % Nsend_req          = MPI_REQUEST_NULL
         self % Qsend_req          = MPI_REQUEST_NULL
         self % gradQsend_req      = MPI_REQUEST_NULL
         self % AviscFluxSend_req  = MPI_REQUEST_NULL
#endif

      end subroutine MPI_Face_Construct

      subroutine MPI_Face_Destruct(self)
         implicit none
         class(MPI_Face_t) :: self

         self % no_of_faces = 0
         safedeallocate(self % faceIDs)
         safedeallocate(self % faceOffset)
         safedeallocate(self % elementSide)
         safedeallocate(self % Nsend)
         safedeallocate(self % Nrecv)
         safedeallocate(self % Qsend)
         safedeallocate(self % U_xyzsend)
         safedeallocate(self % Qrecv)
         safedeallocate(self % U_xyzrecv)
         safedeallocate(self % AviscFluxSend)
         safedeallocate(self % AviscFluxRecv)
#ifdef _HAS_MPI_
         self % Nrecv_req          = MPI_REQUEST_NULL
         self % Qrecv_req          = MPI_REQUEST_NULL
         self % gradQrecv_req      = MPI_REQUEST_NULL
         self % AviscFluxRecv_req  = MPI_REQUEST_NULL
         self % Nsend_req          = MPI_REQUEST_NULL
         self % Qsend_req          = MPI_REQUEST_NULL
         self % gradQsend_req      = MPI_REQUEST_NULL
         self % AviscFluxSend_req  = MPI_REQUEST_NULL
#endif

      end subroutine MPI_Face_Destruct
      
      subroutine MPIFaces_ExitMPIFacesStorage(facesSet)
         implicit none
         type(MPI_FacesSet_t)    :: facesSet
!
!        ---------------
!        Local variables
!        ---------------
!
         integer  :: domain

         if ( MPI_Process % doMPIAction ) then
!
!           Pending sends may still read the device buffers: complete them before deleting
!
            call MPIFaces_WaitForSends(facesSet)

            do domain = 1, MPI_Process % nProcs
               if ( facesSet % faces(domain) % nDOFs .gt. 0 ) then
                  !$acc exit data delete(facesSet % faces(domain) % faceIDs)
                  !$acc exit data delete(facesSet % faces(domain) % faceOffset)
                  !$acc exit data delete(facesSet % faces(domain) % elementSide)
                  !$acc exit data delete(facesSet % faces(domain) % nDOFs)
                  !$acc exit data delete(facesSet % faces(domain) % no_of_faces)
                  !$acc exit data delete(facesSet % faces(domain) % sizeQ)
                  !$acc exit data delete(facesSet % faces(domain) % sizeU_xyz)
                  !$acc exit data delete(facesSet % faces(domain) % sizeAviscFlux)
                  !$acc exit data delete(facesSet % faces(domain) % Qsend)
                  !$acc exit data delete(facesSet % faces(domain) % U_xyzsend)
                  !$acc exit data delete(facesSet % faces(domain) % Qrecv)
                  !$acc exit data delete(facesSet % faces(domain) % Qrecv_req)
                  !$acc exit data delete(facesSet % faces(domain) % U_xyzrecv)
                  !$acc exit data delete(facesSet % faces(domain) % gradQrecv_req)
                  !$acc exit data delete(facesSet % faces(domain) % AviscFluxSend)
                  !$acc exit data delete(facesSet % faces(domain) % AviscFluxRecv)
                  !$acc exit data delete(facesSet % faces(domain) % AviscFluxRecv_req)
                  !$acc exit data delete(facesSet % faces(domain))
               end if
            end do
         end if
      end subroutine MPIFaces_ExitMPIFacesStorage

end module MPI_Face_Class