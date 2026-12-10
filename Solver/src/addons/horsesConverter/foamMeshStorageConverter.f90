!
!/////////////////////////////////////////////////////////////////////////////////////////////////////////
!   HORSES3D to Foam Result - foamMeshStorage Module
!
!      This module convert Horses3D mesh storage to foamMesh Storage
!
!/////////////////////////////////////////////////////////////////////////////////////////////////////////
!
#include "Includes.h"
MODULE foamMeshStorageConverter
    USE SMConstants
    USE Storage
    IMPLICIT NONE
	
	
    !
    TYPE foamFaces_t
        INTEGER                     :: facePoints    (4)
        INTEGER                     :: faceOwner
        INTEGER                     :: faceNeighbour
        INTEGER                     :: faceBoundary
	    LOGICAL                     :: master
    END TYPE foamFaces_t
    !
    TYPE foamBoundaries_t
        INTEGER                     :: faceStart
        INTEGER                     :: nFace
        TYPE(foamFaces_t)           ,ALLOCATABLE    :: faceBoundaries(:)
    END TYPE foamBoundaries_t
	!
	TYPE horsesPoints_t
		INTEGER                     :: ID_OLD			  ! Old Point ID 		- start from 0
		INTEGER						:: ID_NEW			  ! New Point ID for OF - start from 0
		INTEGER						:: copyID      		  ! Old ID of points with identical location
		INTEGER						:: eID				  ! ID of element this point represented
		INTEGER						:: i				  ! i N(1) of ID of element this point represented
		INTEGER						:: j				  ! j N(2) of ID of element this point represented
		INTEGER						:: k				  ! k N(3) of ID of element this point represented
		LOGICAL                     :: master			  ! if .true. than this is the master
		LOGICAL                     :: edgeline
		LOGICAL                     :: boundary
		LOGICAL                     :: internal
    END TYPE horsesPoints_t
    !
    TYPE foamMesh_t
        INTEGER                     :: nCells
        INTEGER                     :: Nout(3)
        INTEGER                     :: nPoints
		INTEGER                     :: nPointsMultiple
		INTEGER                     :: nPointsUnique
        INTEGER                     :: nFacesShared
        INTEGER                     :: nFacesUnshared
		INTEGER                     :: nMultipleFaces
        INTEGER                     :: nFacesBoundaries
		TYPE(horsesPoints_t)        ,ALLOCATABLE    :: horsesPoints(:) 
        TYPE(foamFaces_t)           ,ALLOCATABLE    :: faceUnshared(:)
        TYPE(foamFaces_t)           ,ALLOCATABLE    :: faceShared(:)
        TYPE(foamBoundaries_t)      ,ALLOCATABLE    :: boundaries(:)
        CONTAINS
            PROCEDURE   :: Construct     => constructMeshFaces
    END TYPE foamMesh_t
	!

!
!     ========
      CONTAINS
!     ========
!
!
!////////////////////////////////////////////////////////////////////////
!   This subroutine construct faces for foam Mesh format with derived type: foamMesh_t with input type Mesh_t
!
        SUBROUTINE constructMeshFaces(self, mesh)
            IMPLICIT NONE
            CLASS(foamMesh_t)                        :: self
            TYPE(Mesh_t),       INTENT(INOUT)        :: mesh
!
!        ---------------
!        Local variables
!        ---------------
!
            INTEGER         :: eID, eID1, eIDf  ! Spectral (not finite) element counter
            INTEGER         :: i,j,k,l,i2,j2,k2
            INTEGER         :: pointID, pointID1, pointIDs          ! Finite Points counter
            INTEGER         :: N(3)
            INTEGER         :: faceUnsharedCount, faceSharedCount, faceBoundaryCount
            INTEGER         :: nFacesBoundary, nFacesBoundaries, nBoundaryEdgePoints, nElementCopy
			INTEGER         :: nCounter, nMultiplePoints, nMultiplePointsEdge
			LOGICAL         :: first
			REAL(KIND=RP)   :: x(3)
			REAL(KIND=RP)   :: tol
            INTEGER , ALLOCATABLE, DIMENSION(:,:,:)    :: CellPoints
            INTEGER , ALLOCATABLE, DIMENSION(:,:)      :: boundarySet
            INTEGER , ALLOCATABLE, DIMENSION(:)        :: nBoundariesOfElement, lastBoundary
            INTEGER         :: elemID
            INTEGER         :: bFirst, bLast
            INTEGER , ALLOCATABLE, DIMENSION(:)        :: boundaryFace, multiplePoints, multiplePointsEdge

			write(STD_OUT,'(15X,A,A)') ""
			write(STD_OUT,'(15X,A,A)') "Construct foamMesh Storage:"
			write(STD_OUT,'(15X,A,A)') "--------------------------"
			write(STD_OUT,'(20X,A,A)') "->  ", "Start Construct ..."
			
			tol =1.0e-10_RP

            self % Nout=mesh % elements(1) % Nout
            N = self % Nout
            self % nCells   = mesh % no_of_elements * ((N(1))*(N(2))*(N(3)))
            self % nPoints  = mesh % no_of_elements * ((N(1)+1)*(N(2)+1)*(N(3)+1))
			self % nPointsUnique = self % nPoints
            self % nFacesShared = mesh % no_of_elements * ((N(1)**2)*(N(1)-1)+(N(2)**2)*(N(2)-1)+(N(3)**2)*(N(3)-1))

            faceSharedCount  =0
            faceUnsharedCount=0
            faceBoundaryCount=0
            nFacesBoundaries =0
!
!        Calculate the number of FE Faces on each Boundary -- Tested and Reliable
!        ------------------------------------------------------------------
           ASSOCIATE ( e => mesh % boundaries)
           ! Number of different boundaries each element belongs to (one pass, O(number of boundary faces))
           ALLOCATE(nBoundariesOfElement(mesh % no_of_elements), lastBoundary(mesh % no_of_elements))
           nBoundariesOfElement = 0
           lastBoundary = 0
           DO k=1, size(e)
           	DO l=1, e(k) % no_of_faces
           		elemID = e(k) % elements(l)
           		IF (lastBoundary(elemID) .ne. k) THEN
           			lastBoundary(elemID) = k
           			nBoundariesOfElement(elemID) = nBoundariesOfElement(elemID) + 1
           		END IF
           	END DO
           END DO
           ALLOCATE( self % boundaries(size(e)))
           DO i=1, size(e)
                nFacesBoundary=0
                DO j=1, e(i) % no_of_faces
                    SELECT CASE(e(i) % elementSides(j))
                        CASE(1,2)
                            nFacesBoundary = nFacesBoundary + N(1)*N(3)
                        CASE(3,5)
                            nFacesBoundary = nFacesBoundary + N(1)*N(2)
                        CASE(4,6)
                            nFacesBoundary = nFacesBoundary + N(2)*N(3)
                    END SELECT
					! Number of OTHER boundaries containing this element (at most 3 are distinguished)
					nElementCopy = min(3, nBoundariesOfElement(e(i) % elements(j)) - 1)
					e(i) % edgeDomain (j)   = .false.
					e(i) % cornerDomain (j) = .false.
					IF(nElementCopy.ge.2) e(i) % edgeDomain (j)   = .true.
					IF(nElementCopy.ge.3) e(i) % cornerDomain (j) = .true.
                 END DO
                 nFacesBoundaries=nFacesBoundaries+nFacesBoundary
                 ALLOCATE(self % boundaries(i) % faceBoundaries (nFacesBoundary))
            END DO
            DEALLOCATE(nBoundariesOfElement, lastBoundary)
            END ASSOCIATE
            self % nFacesBoundaries = nFacesBoundaries
            self % boundaries(:) % nFace = 0
!
!        Store the number of Faces Unshared without boundary - Tested
!        --------------------------------------------
             self % nFacesUnshared   = (mesh % no_of_elements *2*(N(1)*N(2)+N(2)*N(3)+N(3)*N(1)))-nFacesBoundaries
!
!        Allocate point, faceUnshared and face shared
!        --------------------------------------------
            ALLOCATE (self % faceUnshared (1:self % nFacesUnshared),self % faceShared (1:self % nFacesShared))
            ALLOCATE(CellPoints(0:N(1),0:N(2),0:N(3)))
!
!        Construct Spectral Boundaries Array -- Tested and Reliable
!        ----------------------------------------------------------
            CALL constructSpectralBoundariesArray(mesh, boundarySet)
!
!        Assign FE faces for shared and unshared without boundary  to foamMesh; Store points into horsesPoints
!        -----------------------------------------------------------------------------------------------------
			write(STD_OUT,'(20X,A,A)') "->  ", "Construct all points storage ..."
			ALLOCATE (self % horsesPoints (self % nPoints))
			nMultiplePoints=0
			nMultiplePointsEdge=0
            bFirst = 1
            DO eID = 1 , size(mesh % elements)

                pointID=((N(1)+1)*(N(2)+1)*(N(3)+1))*(eID-1)           ! FE Point ID after eID
!
!               Assign points at Spectral Element eID for FE faces extraction and store Point into horsesPoints
!               -----------------------------------------------------------------------------------------------
                DO k = 0, N(3) ; DO j = 0, N(2) ; DO i = 0, N(1)
                    CellPoints(i,j,k)=pointID
                    pointID=pointID+1
					ASSOCIATE(p =>self % horsesPoints (pointID))
					p % ID_OLD = pointID-1
					p % eID    = eID
					p % i      = i 
					p % j      = j
					p % k      = k 
					p % master = .true.            ! Update later if .false.
					p % copyID = pointID
					p % edgeline = .false.
					p % boundary = .false.
					p % internal = .true.
					if (((k.eq.0).or.(k.eq.N(3))).and.((j.eq.0).or.(j.eq.N(2))))  p % edgeline = .true.
					if (((k.eq.0).or.(k.eq.N(3))).and.((i.eq.0).or.(i.eq.N(1))))  p % edgeline = .true.
					if (((j.eq.0).or.(j.eq.N(2))).and.((i.eq.0).or.(i.eq.N(1))))  p % edgeline = .true.
					if ((k.eq.0).or.(k.eq.N(3)).or.(j.eq.0).or.(j.eq.N(2)).or.(i.eq.0).or.(i.eq.N(1)))  p % internal = .false.
					
					if ((.not. p % internal).and.(.not.p%edgeline)) nMultiplePoints=nMultiplePoints+1
					if (p % edgeline) nMultiplePointsEdge = nMultiplePointsEdge+1

					END ASSOCIATE
                END DO                ; END DO                ; END DO
!
!               Assign Boundary Faces from single Spectral Element eID into Finite Elements -- Tested
!               -------------------------------------------------------------------------------------------
                ! boundarySet is sorted by cell: the faces of element eID are consecutive (moving pointer, O(1) amortised)
                DO WHILE ((bFirst .le. size(boundarySet,2)))
                    IF (boundarySet(1,bFirst) .ge. (eID-1)) EXIT
                    bFirst = bFirst + 1
                END DO
                bLast = bFirst
                DO WHILE ((bLast .le. size(boundarySet,2)))
                    IF (boundarySet(1,bLast) .ne. (eID-1)) EXIT
                    bLast = bLast + 1
                END DO
                CALL finiteElementBoundariesFace (N, eID, bLast-bFirst, boundarySet(:,bFirst:bLast-1), boundaryFace)
!
!               Assign Faces from single Spectral Element eID into Finite Elements -- Tested
!               -------------------------------------------------------------------------------------------
                CALL finiteElementFacesSet(CellPoints, N, eID, boundaryFace, faceSharedCount, faceUnsharedCount, self)
            END DO
!
!           Assign boundary faces of all FE cell into foamMesh based on its boundary type -- Tested
!           ---------------------------------------------------------------------------------------
			write(STD_OUT,'(20X,A,A)') "->  ", "Construct boundaries ..."
            DO i=1,size(self % boundaries)
                IF (i.EQ.1) THEN
                    self % boundaries(i) % faceStart = size(self % faceShared) + size(self % faceUnshared)
                ELSE
                    self % boundaries(i) % faceStart = self % boundaries(i-1) % faceStart +self % boundaries(i-1) % nFace
                END IF
				DO j=1, self % boundaries(i) % nFace
					DO k=1,4
						self % horsesPoints (self % boundaries(i) % faceBoundaries(j) % facePoints (k) +1) % boundary = .true.
					END DO 
				END DO 
            END DO
!
!           Create a simple list of MultiplePoints
!           ------------------------------------------------	
			ALLOCATE(multiplePoints(nMultiplePoints))
			ALLOCATE(multiplePointsEdge(nMultiplePointsEdge))
			
			multiplePoints=0
			nMultiplePoints=0
			multiplePointsEdge=0
			nMultiplePointsEdge=0
			DO i=1, self % nPoints
				ASSOCIATE(p =>self % horsesPoints (i))
				if ((.not.p % internal).and.(.not.p % boundary).and.(.not.p % edgeline)) then
					nMultiplePoints=nMultiplePoints+1
					multiplePoints(nMultiplePoints)=i
				end if 
				if (p%edgeline) then
					nMultiplePointsEdge=nMultiplePointsEdge+1
					multiplePointsEdge(nMultiplePointsEdge)=i
				end if 
				END ASSOCIATE
			END DO 
!
!           Correct the number point with identical location
!           ------------------------------------------------
			write(STD_OUT,'(20X,A,A)') "->  ", "Looping to correct number point with identical location ..."
			write(STD_OUT,'(25X,A,I10,A)') "->  ", nMultiplePoints, " points on element faces"
			CALL mergeCoincidentPoints(self, mesh, multiplePoints, nMultiplePoints, tol)
			write(STD_OUT,'(25X,A,I10,A)') "->  ", nMultiplePointsEdge, " points on element edges and corners"
			CALL mergeCoincidentPoints(self, mesh, multiplePointsEdge, nMultiplePointsEdge, tol)
			DEALLOCATE(multiplePoints, multiplePointsEdge)

			CALL updatePointID(self, mesh)
		
			CALL detectMultipleFaces(self)

			
			write(STD_OUT,'(20X,A,A)') "->  ", "Finish constructing foamMesh storage"
			write(STD_OUT,'(15X,A,A)') ""
			

        END SUBROUTINE constructMeshFaces
		
		subroutine updatePointID(self, mesh)
            IMPLICIT NONE
			CLASS(foamMesh_t)                                ,INTENT(INOUT):: self
			TYPE(Mesh_t),       INTENT(INOUT)       :: mesh
!
!        ---------------
!        Local variables
!        ---------------
!
            INTEGER         :: eID, eID1, eIDf  ! Spectral (not finite) element counter
            INTEGER         :: i,j,k,l
            INTEGER         :: pointID       ! Finite Points counter
			INTEGER         :: nCounter
			REAL(KIND=RP)   :: x(3), tol
			
			tol = 1.0e-10_RP

!
!           Detect CopyID of multiple points, master/slave, and assign the associated new ID
!           --------------------------------------------------------------------------------
			write(STD_OUT,'(20X,A,A)') "->  ", "Assign new ID for master points ..."
			pointID = -1                                 ! New Point ID - start from 0
			i = 1
			self % nPointsUnique =0
			DO i=1, self % nPoints
				if (.not. self % horsesPoints (i) % master) cycle
				pointID=pointID+1											! Cannot parallel
				self % nPointsUnique = self % nPointsUnique+1				! Cannot parallel
				ASSOCIATE(p =>self % horsesPoints (i))
				p % ID_NEW = pointID                                           
				END ASSOCIATE
			END DO 
			write(STD_OUT,'(20X,A,A)') "->  ", "Assign new ID for copied points ..."
			
!$omp parallel shared(self)
!$omp do schedule(runtime) 			
			DO i=1, self % nPoints
				if (self % horsesPoints (i) % master) cycle
				ASSOCIATE(p =>self % horsesPoints (i))
				p % ID_NEW = self % horsesPoints (p % copyID) % ID_NEW
				END ASSOCIATE
			END DO 
!$omp end do
!$omp end parallel		
			

!
!           Update Point ID on Face Shared and Boudaries (straight as no double face)
!           -------------------------------------------------------------------------

			write(STD_OUT,'(20X,A,A)') "->  ", "Update PointID on faces ..."


!$omp parallel shared(self)
!$omp do schedule(runtime) private(j)
			DO i=1, self % nFacesShared
				ASSOCIATE(f =>self % faceShared (i))
				DO j=1,4
					f % facePoints(j) = self % horsesPoints (f % facePoints(j)+1) % ID_NEW
				END DO 
				END ASSOCIATE
			END DO 
!$omp end do
!$omp do schedule(runtime) private(j,k)
			DO i=1, size(self % boundaries)
				DO j=1, size(self % boundaries(i) % faceBoundaries)
				ASSOCIATE(f =>self % boundaries(i) % faceBoundaries(j))
					DO k=1,4
						f % facePoints(k) = self % horsesPoints (f % facePoints(k)+1) % ID_NEW
					END DO 
				END ASSOCIATE
				END DO 
			END DO 
!$omp end do
!$omp do schedule(runtime) private(j)
			DO i=1, self % nFacesUnshared
				ASSOCIATE(f =>self % faceUnshared (i))
				DO j=1,4
					f % facePoints(j) = self % horsesPoints (f % facePoints(j)+1) % ID_NEW
				END DO 
				f % master = .true.
				END ASSOCIATE
			END DO 		

!$omp end do
!$omp end parallel			
			
		end subroutine
		
		subroutine detectMultipleFaces(self)
            IMPLICIT NONE
			CLASS(foamMesh_t)                                ,INTENT(INOUT):: self
!
!        ---------------
!        Local variables
!        ---------------
!
            INTEGER         :: i,j,k,l,t,u,g1,n
			LOGICAL 		:: match
            INTEGER(KIND=8), ALLOCATABLE :: key(:), keyT(:)
            INTEGER        , ALLOCATABLE :: perm(:), permT(:)

!
!           Detect double faces on Face Unshared, assign neighbour
!           ------------------------------------------------------
			write(STD_OUT,'(20X,A,A)') "->  ", "Detect multiple faces ..."
			self % nMultipleFaces = self % nFacesUnshared/2                    ! Faces should either shared or on boundary
            n = self % nFacesUnshared
            ALLOCATE(key(n), keyT(n), perm(n), permT(n))
!           Faces with the same 4 points have the same (min point, max point): sort by that key, then
!           only the faces of each group (a few) are compared
            DO i=1, n
                key(i)  = INT(MINVAL(self % faceUnshared(i) % facePoints),8)*4294967296_8 + INT(MAXVAL(self % faceUnshared(i) % facePoints),8)
                perm(i) = i
            END DO
            CALL sortIndexByKey(n, key, perm, keyT, permT)
            i = 1
            DO WHILE (i .le. n)
                g1 = i
                DO WHILE (g1 .lt. n)
                    IF (key(g1+1) .ne. key(i)) EXIT
                    g1 = g1 + 1
                END DO
                DO t = i+1, g1                                              ! members of the group are in ascending face ID
                    j = perm(t)
                    IF (.not. self % faceUnshared (j) % master) CYCLE
                    DO u = i, t-1
                        k = perm(u)
                        IF (.not. self % faceUnshared (k) % master) CYCLE
                        match = .true.
                        DO l=1,3,2                                          ! Only need to check 2 points opposite to each other
                            IF (.not. ANY(self % faceUnshared(k) % facePoints == self % faceUnshared(j) % facePoints(l))) match = .false.
                        END DO
                        IF (match) THEN                                      ! Master is Face with lower Face ID
                            self % faceUnshared(k) % faceNeighbour = self % faceUnshared(j) % faceOwner
                            self % faceUnshared(j) % faceNeighbour = self % faceUnshared(k) % faceOwner
                            self % faceUnshared(j) % master = .false.
                            EXIT
                        END IF
                    END DO
                END DO
                i = g1 + 1
            END DO
            DEALLOCATE(key, keyT, perm, permT)

		end subroutine
!
!////////////////////////////////////////////////////////////////////////
!   This subroutine handle one spectral element´s nodes and construct the foamMesh faces
!
!
        SUBROUTINE finiteElementFacesSet(CellPoints,N,eID,boundaryFace, faceSharedCount, faceUnsharedCount, self)
            IMPLICIT NONE
            INTEGER                                         ,INTENT(IN)   :: N(3)
            INTEGER     ,DIMENSION(0:N(1),0:N(2),0:N(3))    ,INTENT(IN)   :: CellPoints
            INTEGER                                         ,INTENT(IN)   :: eID
            INTEGER                                         ,INTENT(INOUT):: faceUnsharedCount
            INTEGER                                         ,INTENT(INOUT):: faceSharedCount
            INTEGER     ,DIMENSION(1:6*N(1)*N(2)*N(3))      ,INTENT(IN)   :: boundaryFace
            CLASS(foamMesh_t)                                ,INTENT(INOUT):: self
!
!        ---------------
!        Local variables
!        ---------------
!
            INTEGER         :: i,j,k
            INTEGER         :: feID,feIDstart,faceSharedStart, faceUnsharedStart, nUnsharedCount
            INTEGER         :: nStart, nEnd
            INTEGER         ,DIMENSION(1:2,1:2,1:2)                 ::  PointSet
            INTEGER         ,DIMENSION(1:7,1:6*N(1)*N(2)*N(3))      ::  FaceSet
            INTEGER         ,DIMENSION(1:7,1:(N(1)**2)*(N(1)-1)+(N(2)**2)*(N(2)-1)+(N(3)**2)*(N(3)-1))      &
                                          ::  FaceSetShared
            INTEGER         ,DIMENSION(1:7,1:(2*(N(1)*N(2)+N(2)*N(3)+N(3)*N(1))))  &
                                          :: FaceSetUnshared


            feID              =(eID-1)*N(1)*N(2)*N(3)
            feIDstart         = feID
            faceSharedStart   = ((N(1)**2)*(N(1)-1)+(N(2)**2)*(N(2)-1)+(N(3)**2)*(N(3)-1))*(eID-1)
            faceUnsharedStart = 2*(N(1)*N(2)+N(2)*N(3)+N(3)*N(1))*(eID-1)

            DO k=0,N(3)-1
                DO j=0,N(2)-1
                    DO i=0,N(1)-1
                        feID    =feID+1
                        nStart  =(feID-1)*6+1-feIDstart*6
                        nEnd    =(feID-1)*6+6-feIDstart*6
                        PointSet(:,:,:)=CellPoints(i:i+1,j:j+1,k:k+1)
                        FaceSet(1:4,nStart:nEnd)=facePointsOrder(PointSet)
                        FaceSet(5,nStart:nEnd)=feID-1
                        FaceSet(6,nStart:nEnd)=0
                        FaceSet(7,nStart:nEnd)=0
                    END DO
                END DO
            END DO

!
!        Assign Boundary ID to FE faces
!        --------------------------------------------
            FaceSet(7,:)=boundaryFace(:)
!
!        Sort array from min to max at 1st point
!        --------------------------------------------
            CALL sortItegerArrayMinMax(SHAPE(FaceSet), FaceSet, 1, 0)
!
!        Search for double faces, assign neighbour, and construct the FaceSetShared
!        --------------------------------------------
            CALL assignNeighbour(N,SHAPE(FaceSet) , FaceSet, FaceSetShared, FaceSetUnshared)
!
!        Sort array from min to max at boundary ID
!        --------------------------------------------
            CALL sortItegerArrayMinMax(SHAPE(FaceSetUnshared), FaceSetUnshared, 7, 0)
!
!
!        --------------------------------------------
            nUnsharedCount=0
            DO i=1, 2*(N(1)*N(2)+N(2)*N(3)+N(3)*N(1))
                IF (FaceSetUnshared(7,i).EQ.0) THEN
                    nUnsharedCount=nUnsharedCount+1
                ELSE IF (FaceSetUnshared(7,i).GT.0) THEN
                    ASSOCIATE(e => self % boundaries(FaceSetUnshared(7,i)))
                        e % nFace = e % nFace + 1
                        e % faceBoundaries (e % nFace) % facePoints     =  FaceSetUnshared(1:4,i)
                        e % faceBoundaries (e % nFace) % faceOwner      =  FaceSetUnshared(5,i)
                        e % faceBoundaries (e % nFace) % faceNeighbour  =  FaceSetUnshared(6,i)
                        e % faceBoundaries (e % nFace) % faceBoundary   =  FaceSetUnshared(7,i)
						e % faceBoundaries (e % nFace) % master         = .true.
                    END ASSOCIATE
                END IF
            END DO
!
!        Assign Shared Faces
!        --------------------------------------------
            DO i=1,((N(1)**2)*(N(1)-1)+(N(2)**2)*(N(2)-1)+(N(3)**2)*(N(3)-1))
                faceSharedCount=faceSharedCount+1
                self % faceShared(faceSharedCount) % facePoints     = FaceSetShared(1:4,i)
                self % faceShared(faceSharedCount) % faceOwner      = FaceSetShared(5,i)
                self % faceShared(faceSharedCount) % faceNeighbour  = FaceSetShared(6,i)
                self % faceShared(faceSharedCount) % faceBoundary   = FaceSetShared(7,i)
				self % faceShared(faceSharedCount) % master         = .true.
            END DO
!
!        Assign Unshared Faces
!        --------------------------------------------
            DO i=1,nUnsharedCount
                faceUnsharedCount=faceUnsharedCount+1
                self % faceUnshared(faceUnsharedCount) % facePoints     = FaceSetUnshared(1:4,i)
                self % faceUnshared(faceUnsharedCount) % faceOwner      = FaceSetUnshared(5,i)
                self % faceUnshared(faceUnsharedCount) % faceNeighbour  = FaceSetUnshared(6,i)
                self % faceUnshared(faceUnsharedCount) % faceBoundary   = FaceSetUnshared(7,i)
				self % faceUnshared(faceUnsharedCount) % master         = .true.
            END DO

        END SUBROUTINE finiteElementFacesSet
!
!////////////////////////////////////////////////////////////////////////
!
! Given a set of points ID of a Hexa element, this function return the 6 set of faces construct from Point ID
! Point order pointing to the element center, modified from original horses2foam
!
        FUNCTION facePointsOrder(CellPoints) RESULT (FaceSet)
            IMPLICIT NONE
            INTEGER   ,DIMENSION(1:2,1:2,1:2)   ,INTENT(IN)     ::  CellPoints
            INTEGER   ,DIMENSION(1:4,1:6)                       ::  FaceSet
!
!        ---------------
!        Local variables
!        ---------------
!
!           Assign Face : Order follows horses .bmesh file

            FaceSet(1,1)=CellPoints(1,1,1)
            FaceSet(2,1)=CellPoints(2,1,1)
            FaceSet(3,1)=CellPoints(2,1,2)
            FaceSet(4,1)=CellPoints(1,1,2)

            FaceSet(1,2)=CellPoints(1,2,1)
            FaceSet(2,2)=CellPoints(1,2,2)
            FaceSet(3,2)=CellPoints(2,2,2)
            FaceSet(4,2)=CellPoints(2,2,1)

            FaceSet(1,3)=CellPoints(1,1,1)
            FaceSet(2,3)=CellPoints(1,2,1)
            FaceSet(3,3)=CellPoints(2,2,1)
            FaceSet(4,3)=CellPoints(2,1,1)

            FaceSet(1,4)=CellPoints(2,1,1)
            FaceSet(2,4)=CellPoints(2,2,1)
            FaceSet(3,4)=CellPoints(2,2,2)
            FaceSet(4,4)=CellPoints(2,1,2)

            FaceSet(1,5)=CellPoints(1,1,2)
            FaceSet(2,5)=CellPoints(2,1,2)
            FaceSet(3,5)=CellPoints(2,2,2)
            FaceSet(4,5)=CellPoints(1,2,2)

            FaceSet(1,6)=CellPoints(1,1,1)
            FaceSet(2,6)=CellPoints(1,1,2)
            FaceSet(3,6)=CellPoints(1,2,2)
            FaceSet(4,6)=CellPoints(1,2,1)

        END FUNCTION facePointsOrder
!
!////////////////////////////////////////////////////////////////////////
!
! This Recursive Subroutine sort Integer ArraySet at nColumn from its Minimum to Maximum Value
! When call for the first time k must be set to 0 -- WARNING DO NOT USE FOR HUGE ARRAY
!
        SUBROUTINE sortItegerArrayMinMax(sizeArray, ArraySet, nColumn, k)
!
!       Sort the columns of ArraySet by increasing value of row nColumn.
!       Stable (columns with equal key keep their order), O(n log n), not recursive.
!       k is kept for compatibility with the previous interface and is ignored.
!
            IMPLICIT NONE
            INTEGER         ,DIMENSION(2)                               ,INTENT(IN)       :: sizeArray
            INTEGER         ,DIMENSION(1:sizeArray(1),1:sizeArray(2))   ,INTENT(INOUT)    :: ArraySet
            INTEGER                                                     ,INTENT(IN)       :: nColumn
            INTEGER                                                     ,INTENT(IN)       :: k
!
!        ---------------
!        Local variables
!        ---------------
!
            INTEGER         ,DIMENSION(1:sizeArray(1))  :: BufferSet
            INTEGER         ,ALLOCATABLE                :: idx(:), tmp(:)
            INTEGER         ,ALLOCATABLE                :: sorted(:,:)
            INTEGER                                     :: n, i, j, t, lo, mid, hi, width

            n = sizeArray(2)
            IF (n .lt. 2) RETURN

            IF (n .le. 32) THEN
!              Small arrays (e.g. the faces of one element): insertion sort
               DO i=2,n
                  BufferSet(:) = ArraySet(:,i)
                  j = i - 1
                  DO WHILE (j .ge. 1)
                     IF (ArraySet(nColumn,j) .le. BufferSet(nColumn)) EXIT
                     ArraySet(:,j+1) = ArraySet(:,j)
                     j = j - 1
                  END DO
                  ArraySet(:,j+1) = BufferSet(:)
               END DO
               RETURN
            END IF
!
!           Bottom-up merge sort of the column indices
!
            ALLOCATE(idx(n), tmp(n))
            DO i=1,n
               idx(i) = i
            END DO
            width = 1
            DO WHILE (width .lt. n)
               DO lo=1,n,2*width
                  mid = min(lo+width-1, n)
                  hi  = min(lo+2*width-1, n)
                  i = lo
                  j = mid + 1
                  t = lo
                  DO WHILE ((i .le. mid) .and. (j .le. hi))
                     IF (ArraySet(nColumn,idx(j)) .lt. ArraySet(nColumn,idx(i))) THEN
                        tmp(t) = idx(j)
                        j = j + 1
                     ELSE
                        tmp(t) = idx(i)
                        i = i + 1
                     END IF
                     t = t + 1
                  END DO
                  DO WHILE (i .le. mid)
                     tmp(t) = idx(i)
                     i = i + 1
                     t = t + 1
                  END DO
                  DO WHILE (j .le. hi)
                     tmp(t) = idx(j)
                     j = j + 1
                     t = t + 1
                  END DO
               END DO
               idx(1:n) = tmp(1:n)
               width = 2*width
            END DO

            ALLOCATE(sorted(sizeArray(1),n))
            DO i=1,n
               sorted(:,i) = ArraySet(:,idx(i))
            END DO
            ArraySet = sorted
            DEALLOCATE(idx, tmp, sorted)

        END SUBROUTINE sortItegerArrayMinMax
!
!////////////////////////////////////////////////////////////////////////
!
! This Subroutine assign Neighbour cell to the 1st face which are used by 2 cell
!
        SUBROUTINE assignNeighbour(N,sizeArray, FaceSet, FaceSetShared, FaceSetUnshared)
            IMPLICIT NONE
            INTEGER                                                     ,INTENT(IN)     :: N(3)
            INTEGER         ,DIMENSION(2)                               ,INTENT(IN)     :: sizeArray
            INTEGER         ,DIMENSION(1:sizeArray(1),1:sizeArray(2))   ,INTENT(INOUT)  :: FaceSet
            INTEGER         ,DIMENSION(1:sizeArray(1),1:(N(1)**2)*(N(1)-1)+(N(2)**2)*(N(2)-1)+(N(3)**2)*(N(3)-1))  &
                    ,INTENT(OUT)    :: FaceSetShared
            INTEGER         ,DIMENSION(1:sizeArray(1),1:2*(N(1)*N(2)+N(2)*N(3)+N(3)*N(1)))  &
                    ,INTENT(OUT)    :: FaceSetUnshared
!
!        ---------------
!        Local variables
!        ---------------
!
            INTEGER         :: i,j,k
            k=0
!
!        ---------------
!        Search for double face (1st and 3rd Point Identical) -> Assign neighbour cell to both
!        ---------------
!
            DO i=1,sizeArray(2)-5
                DO j=1,5
                    IF ((FaceSet(1,i).EQ.FaceSet(1,i+j)).AND.(FaceSet(3,i).EQ.FaceSet(3,i+j))) THEN
                        k=k+1
                        FaceSet(6,i)=FaceSet(5,i+j)             ! Assign Neighbour both
                        FaceSet(6,i+j)=1                        ! Assign 1 to prevent error on unshared face filter
                        FaceSetShared(:,k)=FaceSet(:,i)         ! Store the first
                        EXIT
                    END IF
                END DO
            END DO

            k=0
            DO i=1,sizeArray(2)
                IF (FaceSet(6,i).EQ.0) THEN
                    k=k+1
                    FaceSetUnshared(:,k)=FaceSet(:,i)
                END IF
            END DO
        END SUBROUTINE assignNeighbour
!
!//////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
! This Subroutine rearrange Boundary Set from spectra mesh boundary into array [CellID, elementSide, boundaryID]
! The array is sorted from low to high Cell ID
!
        SUBROUTINE constructSpectralBoundariesArray(mesh, boundarySet)
            IMPLICIT NONE
            CLASS(Mesh_t)                                        ,INTENT(IN)     :: mesh
            INTEGER   , ALLOCATABLE, DIMENSION(:,:)  ,INTENT(OUT)    :: boundarySet
!
!        ---------------
!        Local variables
!        ---------------
!
            INTEGER         :: i,j,k=0
            INTEGER         :: nFacesTotal
!
!        ---------------
!        Construct Array for Spectral Boundary and sort the Cell from low to high value
!        ---------------
!
            nFacesTotal=SUM(mesh % boundaries (:) % no_of_faces)
            ALLOCATE(boundarySet(1:3,1:nFacesTotal))

            DO i=1, size(mesh % boundaries)
                DO j=1, mesh % boundaries(i) % no_of_faces
                    k=k+1
                    boundarySet(1,k)= (mesh % boundaries(i) % elements(j)) - 1  ! foam Cell start from 0
                    boundarySet(2,k)= mesh % boundaries(i) % elementSides(j)    ! face Side
                    boundarySet(3,k)= i                                         ! boundaryID
                END DO
            END DO

!        Sorting Cell Value
!        ---------------
            CALL sortItegerArrayMinMax(SHAPE(boundarySet), boundarySet, 1, 0)

        END SUBROUTINE constructSpectralBoundariesArray
!
!//////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
! This Subroutine rearrange Boundary Set from spectra mesh boundary into array [CellID, elementSide, boundaryID]
! The array is sorted from low to high Cell ID
!
        SUBROUTINE finiteElementBoundariesFace (N, eID, sizeBoundary, boundarySet, boundaryFace)
            IMPLICIT NONE

            INTEGER                                  ,INTENT(IN)    :: N(3)
            INTEGER                                  ,INTENT(IN)    :: eID
            INTEGER                                  ,INTENT(IN)    :: sizeBoundary
            INTEGER   ,DIMENSION(3,sizeBoundary)     ,INTENT(IN)    :: boundarySet
            INTEGER   ,ALLOCATABLE  , DIMENSION(:)   ,INTENT(OUT)   :: boundaryFace
!
!        ---------------
!        Local variables
!        ---------------
!
            INTEGER         :: i,j,k
            INTEGER         :: nStart, nEnd

            ALLOCATE (boundaryFace(1:6*N(1)*N(2)*N(3)))
            nStart = 1
            boundaryFace(:)=0               ! Fill 0
            DO i=1, sizeBoundary
                SELECT CASE(boundarySet(2,nStart+i-1))
                    CASE(1)
                        DO j=1, N(3)
                            DO k=1,N(1)
                                boundaryFace((((j-1)*N(1)*N(2)+k)-1)*6+1)=boundarySet(3,nStart+i-1)
                            END DO
                        END DO
                    CASE(2)
                        DO j=1, N(3)
                            DO k=1,N(1)
                                boundaryFace((((j)*N(1)*N(2)-N(1)+k)-1)*6+2)=boundarySet(3,nStart+i-1)
                            END DO
                        END DO
                    CASE(3)
                        DO j=1, N(1)*N(2)
                            boundaryFace((j-1)*6+3)=boundarySet(3,nStart+i-1)
                        END DO
                    CASE(4)
                        DO j=N(1), (N(1)*N(2)*N(3)), N(1)
                            boundaryFace((j-1)*6+4)=boundarySet(3,nStart+i-1)
                        END DO
                    CASE(5)
                        DO j=(N(1)*N(2)*N(3))-(N(1)*N(2))+1, (N(1)*N(2)*N(3))
                            boundaryFace((j-1)*6+5)=boundarySet(3,nStart+i-1)
                        END DO
                    CASE(6)
                        DO j=1, (N(1)*N(2)*N(3)), N(1)
                            boundaryFace((j-1)*6+6)=boundarySet(3,nStart+i-1)
                        END DO
                 END SELECT
            END DO

        END SUBROUTINE finiteElementBoundariesFace
!
!
!////////////////////////////////////////////////////////////////////////
!
!   Stable merge sort of perm(1:n) by key(1:n) (keys are moved together with the indexes)
!
        SUBROUTINE sortIndexByKey(n, key, perm, keyT, permT)
            IMPLICIT NONE
            INTEGER        , INTENT(IN)    :: n
            INTEGER(KIND=8), INTENT(INOUT) :: key(n), keyT(n)
            INTEGER        , INTENT(INOUT) :: perm(n), permT(n)
            INTEGER :: width, lo, mid, hi, i, j, k

            width = 1
            DO WHILE (width .lt. n)
                lo = 1
                DO WHILE (lo .le. n)
                    mid = MIN(lo+width-1, n)
                    hi  = MIN(lo+2*width-1, n)
                    i = lo ; j = mid+1 ; k = lo
                    DO WHILE ((i .le. mid) .and. (j .le. hi))
                        IF (key(j) .lt. key(i)) THEN
                            keyT(k) = key(j) ; permT(k) = perm(j) ; j = j+1
                        ELSE
                            keyT(k) = key(i) ; permT(k) = perm(i) ; i = i+1
                        END IF
                        k = k+1
                    END DO
                    DO WHILE (i .le. mid)
                        keyT(k) = key(i) ; permT(k) = perm(i) ; i = i+1 ; k = k+1
                    END DO
                    DO WHILE (j .le. hi)
                        keyT(k) = key(j) ; permT(k) = perm(j) ; j = j+1 ; k = k+1
                    END DO
                    lo = lo + 2*width
                END DO
                key(1:n) = keyT(1:n) ; perm(1:n) = permT(1:n)
                width = width*2
            END DO
        END SUBROUTINE sortIndexByKey
!
!////////////////////////////////////////////////////////////////////////
!
!   Points of list(:) with the same location (max-norm distance <= tol) share the lowest point ID as master.
!   The points are grouped by a hash of their grid cell (cell size 1e-6); two grids shifted by half a cell are used
!   so that two points closer than tol always fall in the same cell in at least one of them.
!   Cost: O(n log n) instead of searching around each point.
!
        SUBROUTINE mergeCoincidentPoints(self, mesh, list, nList, tol)
            IMPLICIT NONE
            CLASS(foamMesh_t)                       :: self
            TYPE(Mesh_t)   , INTENT(IN)             :: mesh
            INTEGER        , INTENT(IN)             :: nList
            INTEGER        , INTENT(IN)             :: list(nList)
            REAL(KIND=RP)  , INTENT(IN)             :: tol
!
            INTEGER                      :: pass, i, t, s, a, b, g1, pa
            INTEGER        , ALLOCATABLE :: perm(:), permT(:)
            INTEGER(KIND=8), ALLOCATABLE :: key(:), keyT(:)
            INTEGER(KIND=8)              :: ic(3)
            REAL(KIND=RP)                :: x(3), xa(3), shift(3)
            REAL(KIND=RP)  , PARAMETER   :: h = 1.0e-6_RP

            IF (nList .le. 0) RETURN
            ALLOCATE(key(nList), keyT(nList), perm(nList), permT(nList))

            DO pass = 0, 7
                shift = 0.0_RP
                IF (BTEST(pass,0)) shift(1) = 0.5_RP
                IF (BTEST(pass,1)) shift(2) = 0.5_RP
                IF (BTEST(pass,2)) shift(3) = 0.5_RP
                DO i = 1, nList
                    pa = list(i)
                    x  = mesh % elements (self % horsesPoints(pa) % eID) % xOut (:, self % horsesPoints(pa) % i, self % horsesPoints(pa) % j, self % horsesPoints(pa) % k)
                    ic = FLOOR(x/h + shift, KIND=8)
                    key(i)  = ic(1)*73856093_8 + ic(2)*19349663_8 + ic(3)*83492791_8
                    perm(i) = i
                END DO
                CALL sortIndexByKey(nList, key, perm, keyT, permT)

                i = 1
                DO WHILE (i .le. nList)
                    g1 = i
                    DO WHILE (g1 .lt. nList)
                        IF (key(g1+1) .ne. key(i)) EXIT
                        g1 = g1 + 1
                    END DO
                    DO t = i+1, g1                                          ! members of a group are in ascending point ID
                        b = list(perm(t))
                        IF (.not. self % horsesPoints(b) % master) CYCLE
                        x = mesh % elements (self % horsesPoints(b) % eID) % xOut (:, self % horsesPoints(b) % i, self % horsesPoints(b) % j, self % horsesPoints(b) % k)
                        DO s = i, t-1
                            a  = list(perm(s))
                            xa = mesh % elements (self % horsesPoints(a) % eID) % xOut (:, self % horsesPoints(a) % i, self % horsesPoints(a) % j, self % horsesPoints(a) % k)
                            IF (MAXVAL(ABS(xa-x)) .le. tol) THEN
                                IF (self % horsesPoints(a) % master) THEN
                                    self % horsesPoints(b) % copyID = a
                                ELSE
                                    self % horsesPoints(b) % copyID = self % horsesPoints(a) % copyID
                                END IF
                                self % horsesPoints(b) % master = .false.
                                EXIT
                            END IF
                        END DO
                    END DO
                    i = g1 + 1
                END DO
            END DO
!
!           copyID must point to a master: resolve chains (copyID < point ID, points visited in ascending order)
!           ------------------------------------------------------------------------------------------------
            DO i = 1, nList
                pa = list(i)
                IF (.not. self % horsesPoints(pa) % master) THEN
                    self % horsesPoints(pa) % copyID = self % horsesPoints( self % horsesPoints(pa) % copyID ) % copyID
                END IF
            END DO
            DEALLOCATE(key, keyT, perm, permT)
        END SUBROUTINE mergeCoincidentPoints
!
END MODULE foamMeshStorageConverter
!
!////////////////////////////////////////////// END OF FILE //////////////////////////////////////////////
!
