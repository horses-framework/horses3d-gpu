!
! ////////////////////////////////////////////////////////////////////
! HORSES3D Converter
!     Main program horsesConverter
!
!      This module convert VTK results from OpenFOAM to horses3d .hsol (identical nodes)
!
!/////////////////////////////////////////////////////////////////////////////////////////////////////////
!
#include "Includes.h"
MODULE convertVTK2Horses
    USE SMConstants
    USE InterpolationMatrices
    USE SharedSpectralBasis
    USE foamCreateMeshFileConverter
    USE Storage
    USE NodalStorageClass
	use SolutionFile
	use PhysicsStorage
	use foamResultVTKStorageConverter
	use PolynomialInterpAndDerivsModule
	use convertSolution	
	INTEGER, PARAMETER :: KD_LEAF = 8
!
!     ========
      CONTAINS
!     ========
!
!
!////////////////////////////////////////////////////////////////////////
!
        SUBROUTINE convertOFVTK2Horses (meshName, boundaryFile, Nout,  VTKfile, Ref)
            IMPLICIT NONE
            CHARACTER(LEN=LINE_LENGTH), INTENT(IN)     :: meshName
			CHARACTER(LEN=LINE_LENGTH), INTENT(IN)     :: boundaryFile
			INTEGER, INTENT(IN)     				   :: Nout(NDIM)
			CHARACTER(LEN=LINE_LENGTH), INTENT(IN)     :: VTKfile
			REAL (KIND=RP)            , INTENT(IN)     :: Ref(4)

!
!        ---------------
!        Local variables
!        ---------------
!
            type(Mesh_t), target                       :: mesh
			type(VTKResult_t)                          :: vtkResult
			type(element_t), pointer      			   :: e => null()										 
            integer                                    :: eID, pointID
            real(kind=RP)                              :: x(NDIM)
			real(kind=RP)                              :: xi(0:Nout(1)), eta(0:Nout(2)), zeta(0:Nout(3))
            integer                                    :: i, j, k, fid, iSol, counter, nPrint, nNow, nOutTol, nPts
			integer                       			   :: pos, pos2
			character(len=LINE_LENGTH) 				   :: dir, time
			real(kind=RP), parameter   				   :: TOL = 0.0001_RP
			real(kind=RP)                                              :: MAX_ERR = 0_RP
			real(kind=RP)                              :: bestErr
			integer, allocatable                       :: perm(:)
			logical                                                    :: OutofTol=.false.	 
			
!
!  		Write Header Log
!  		------------------------	
			write(STD_OUT,'(A,A)') "/*-------------------------------------- HORSES3D - FOAM FILE --------------------------------------*\"
			write(STD_OUT,'(A,A)') "####################################################################################################"
			write(STD_OUT,'(A,A)') "#                                                                                                  #"
			write(STD_OUT,'(A,A)') "#            HORSES3D High-Order (DG) Spectral Element Sequential Navier-Stokes Solver             #"
			write(STD_OUT,'(A,A)') "#                            Convert Foam VTK result to HORSES3D                                   #"
			write(STD_OUT,'(A,A)') "#                                                                                                  #"
			write(STD_OUT,'(A,A)') "####################################################################################################"
			write(STD_OUT,'(A,A)') "\*--------------------------------------------------------------------------------------------------*/"
			write(STD_OUT,'(A,A)') "\*     Note: -VTK file must containts Points location, variables (rho p U) as Points Data (ASCII)   */"
			write(STD_OUT,'(A,A)') "\*           -Foam mesh (polyMesh) must originated from horsesMesh2OF convertion (Horses Mesh)      */"
			write(STD_OUT,'(A,A)') "\*           -Mesh and polynomial must be identical with horsesMesh2OF                              */"
			write(STD_OUT,'(A,A)') "\*--------------------------------------------------------------------------------------------------*/"
			write(STD_OUT,'(A,A)') "\*Require Input: Mesh Filename 1, Boundary Filename 1, Polynomial Order, VTK file                   */"
			write(STD_OUT,'(A,A)') "\*               Reynolds Number, Mach Number, Reference pressure (Pa), Reference temperature (K)   */"
			write(STD_OUT,'(A,A)') "\*--------------------------------------------------------------------------------------------------*/"
!
!        	Describe Input
!        	--------------
			write(STD_OUT,'(/)')
			write(STD_OUT,'(10X,A,A)') "Input Control File:"
			write(STD_OUT,'(10X,A,A)') "-------------------"
			write(STD_OUT,'(30X,A,A30,A30)') "->","Task: ", "OF2Horses"
			write(STD_OUT,'(30X,A,A30,A30)') "->","Mesh Filename 1: ", trim(meshName)
			write(STD_OUT,'(30X,A,A30,A30)') "->","Boundary Filename 1: ", trim(boundaryFile)
			write(STD_OUT,'(30X,A,A30,I5,I5,I5)') "->","Polynomial Mesh: ", Nout(1), Nout(2), Nout(3)	
			write(STD_OUT,'(30X,A,A30,A30)') "->","Discretization nodes: ", "Gauss-Lobatto"		
			write(STD_OUT,'(30X,A,A30,A30)') "->","VTK File: ", trim(VTKfile)
			write(STD_OUT,'(30X,A,A30,F9.1)') "->","Reynolds Number: ", Ref(1)
			write(STD_OUT,'(30X,A,A30,F6.4)') "->","Mach Number: ", Ref(2)
			write(STD_OUT,'(30X,A,A30,F8.1)') "->","Reference pressure (Pa): ", Ref(3)
			write(STD_OUT,'(30X,A,A30,F6.2)') "->","Reference temperature (K): ", Ref(4)
			
			boundaryFileName=boundaryFile
			hasBoundaries=.true.

!
!        Read the mesh and solution data
!        -------------------------------
			call VTKresult % Construct(VTKfile, Ref)
!
!        Read the mesh and solution data
!        -------------------------------
			call mesh % ReadMesh(meshName)
!
!        Create GaussLobatto Nodes-Nout order
!        ------------------------------------	
			 call addNewSpectralBasis(spA, Nout, GAUSSLOBATTO) ! must be Gauss Lobatto
			 xi   = spA(Nout(1))% x
			 eta  = spA(Nout(2)) % x
			 zeta = spA(Nout(3)) % x
!
!        Write each element zone
!        -----------------------
         do eID = 1, mesh % no_of_elements
            e => mesh % elements(eID) 
			
            e % Nout = Nout
!
!           Construct spectral basis for both mesh and solution
!           ---------------------------------------------------
            call addNewSpectralBasis(spA, e % Nmesh, mesh % nodeType)
!
!           Construct interpolation matrices for the mesh
!           ---------------------------------------------
            call addNewInterpolationMatrix(Tset, e % Nmesh(1), spA(e % Nmesh(1)), e % Nout(1), xi)
            call addNewInterpolationMatrix(Tset, e % Nmesh(2), spA(e % Nmesh(2)), e % Nout(2), eta)     
            call addNewInterpolationMatrix(Tset, e % Nmesh(3), spA(e % Nmesh(3)), e % Nout(3), zeta)       
!
!           Perform interpolation
!           ---------------------

            call ProjectStoragePoints(e, Tset(e % Nout(1), e % Nmesh(1)) % T, &
                                                    Tset(e % Nout(2), e % Nmesh(2)) % T, &
                                                    Tset(e % Nout(3), e % Nmesh(3)) % T)
         end do
!
!        Fill Data
!        -------------------------------
!
!        Get the solution file type
!        --------------------------
		 mesh % nodeType     = GAUSSLOBATTO 
         mesh % hasTimeDeriv = .false.
         mesh % isStatistics = .false.
         mesh % hasGradients = .false.
         mesh % hasSensor    = .false.
		 mesh % time         = 0_RP
		 
		 mesh % refs (GAMMA_REF) = 1.4_RP
		 mesh % refs (RGAS_REF) = 287.15_RP
		 mesh % refs (V_REF) = VTKresult % VRef
		 mesh % refs (RHO_REF) = VTKresult % rhoRef
		 mesh % refs (T_REF) = VTKresult % TRef
		 mesh % refs (MACH_REF) = VTKresult % Mach
!
!        Transfer Data
!        -------------
		 write(STD_OUT,'(/)') 
		 write(STD_OUT,'(10X,A,A)') "Transfering VTK Result to .hsol:"
		 write(STD_OUT,'(10X,A,A)') "-------------------------------"
         write(STD_OUT,'(30X,A,A30,ES10.3)') "->","Time: ", mesh % time
         write(STD_OUT,'(30X,A,A30,F7.3)') "->","Reference velocity: ", mesh % refs(V_REF)
         write(STD_OUT,'(30X,A,A30,F7.3)') "->","Reference density: ", mesh % refs(RHO_REF)
         write(STD_OUT,'(30X,A,A30,F7.3)') "->","Reference Temperature: ", mesh % refs(T_REF)
         write(STD_OUT,'(30X,A,A30,F7.3)') "->","Reference Mach number: ", mesh % refs(MACH_REF)

		 write(STD_OUT,'(30X,A,A)') "->  ","Building search tree of VTK points"
		 nPts = VTKresult % nPoints
		 allocate(perm(nPts))
		 do i = 1, nPts
			perm(i) = i
		 end do
		 call buildKDTree(perm, VTKresult % x % data, 1, nPts, 0)

		 write(STD_OUT,'(30X,A,A30)') "->","Looking for element points: "
		 counter=0
		 nOutTol=0
		 nPrint = max(1, int(mesh % no_of_elements/10))
!        Each node of the horses mesh takes the data of the closest VTK point (max-norm distance).
!        The tree is only read inside the parallel region; MAX_ERR and nOutTol are reductions.
!$omp parallel default(private) shared(mesh, VTKresult, perm, counter, nPrint, nPts, OutofTol) reduction(max:MAX_ERR) reduction(+:nOutTol)
!$omp do schedule(dynamic,256)
		 DO eID=1, mesh % no_of_elements
!$omp atomic capture
			counter = counter + 1
			nNow = counter
!$omp end atomic
			IF (mod(nNow,nPrint).eq.0)then
!$omp critical (progressOF2Horses)
				write(STD_OUT,'(25X,A,A,I10,A,I10,A)') "->  ","Looping Elements: ", nNow," of ", mesh % no_of_elements
!$omp end critical (progressOF2Horses)
			END IF

			e => mesh % elements(eID) 
			allocate( e % Qout(1:5,0:e % Nout(1),0:e % Nout(2),0:e % Nout(3)) )
			e % Qout=0.0_RP
			DO k = 0, e % Nout(3) ; DO j = 0, e % Nout(2) ; DO i = 0, e % Nout(1)
				x= e % xOut (:,i,j,k)
				bestErr = huge(1.0_RP)
				pointID = 1
				call nearestKDTree(perm, VTKresult % x % data, 1, nPts, 0, x, bestErr, pointID)
				e % Qout(1:5,i,j,k)=VTKresult % Q(1:5,pointID)
				if (bestErr.gt.TOL) then
					nOutTol = nOutTol + 1
					if (bestErr.gt.MAX_ERR) MAX_ERR=bestErr
!$omp critical (outOfTolWarning)
					if (.not.OutofTol) then
						write(STD_OUT,'(10X,A)')"WARNING - Outside tolerance - closest point selected"
						write(STD_OUT,'(10X,A)')"CHECK   - Mesh and polynomial used in horsesMesh2OF and OF2Horses"
						OutofTol=.true.
					end if
!$omp end critical (outOfTolWarning)
				end if
			end do               ; end do                ; end do
		 END DO 
!$omp end do
!$omp end parallel
		deallocate(perm)

		if (OutofTol) then
			write(STD_OUT,'(10X,A,F10.6)')"Default tolerance for nodes= ", TOL
			write(STD_OUT,'(10X,A,F10.6)')"Maximum error due to unmatch location= ", MAX_ERR
			write(STD_OUT,'(10X,A,I12)')"Number of nodes outside tolerance= ", nOutTol
		end if
!
!        	Write Solution of VTK result to .hsol
!        	-------------------------------------	
			call saveSolution(mesh, 0, mesh % time, "Result_OF.hsol", .false.)		
			
			write(STD_OUT,'(/)')
			write(STD_OUT,'(10X,A,A)') "Finish - OF2Horses"
			write(STD_OUT,'(10X,A,A)') "------------------"
			
			nullify(e)
        END SUBROUTINE convertOFVTK2Horses

!
!////////////////////////////////////////////////////////////////////////
!
!     ---------------------------------------------------------------------
!     Implicit kd-tree on a permutation of the points: perm(lo:hi) is split
!     at its median (perm(mid)) along axis mod(depth,3)+1. Used to find the
!     closest point in max-norm (Chebyshev) distance.
!     ---------------------------------------------------------------------
      RECURSIVE SUBROUTINE buildKDTree(perm, pts, lo, hi, depth)
         IMPLICIT NONE
         INTEGER      , INTENT(INOUT) :: perm(:)
         REAL(KIND=RP), INTENT(IN)    :: pts(:,:)
         INTEGER      , INTENT(IN)    :: lo, hi, depth
         INTEGER                      :: axis, mid

         IF (hi-lo+1 .le. KD_LEAF) RETURN
         axis = mod(depth,3)+1
         mid  = (lo+hi)/2
         CALL selectKthKD(perm, pts, axis, lo, hi, mid)
         CALL buildKDTree(perm, pts, lo, mid-1, depth+1)
         CALL buildKDTree(perm, pts, mid+1, hi, depth+1)
      END SUBROUTINE buildKDTree
!
!     Quickselect (Hoare): afterwards perm(mid) holds the k-th coordinate along axis,
!     perm(lo:mid-1) are <= and perm(mid+1:hi) are >=
      SUBROUTINE selectKthKD(perm, pts, axis, lo, hi, k)
         IMPLICIT NONE
         INTEGER      , INTENT(INOUT) :: perm(:)
         REAL(KIND=RP), INTENT(IN)    :: pts(:,:)
         INTEGER      , INTENT(IN)    :: axis, lo, hi, k
         INTEGER                      :: l, r, i, j, t
         REAL(KIND=RP)                :: pivot

         l = lo
         r = hi
         DO WHILE (l .lt. r)
            pivot = pts(axis, perm((l+r)/2))
            i = l
            j = r
            DO
               DO WHILE (pts(axis,perm(i)) .lt. pivot)
                  i = i + 1
               END DO
               DO WHILE (pts(axis,perm(j)) .gt. pivot)
                  j = j - 1
               END DO
               IF (i .le. j) THEN
                  t = perm(i) ; perm(i) = perm(j) ; perm(j) = t
                  i = i + 1
                  j = j - 1
               END IF
               IF (i .gt. j) EXIT
            END DO
            IF (k .le. j) THEN
               r = j
            ELSE IF (k .ge. i) THEN
               l = i
            ELSE
               EXIT
            END IF
         END DO
      END SUBROUTINE selectKthKD
!
!     Closest point to x: on entry best is an upper bound of the distance (e.g. huge)
      RECURSIVE SUBROUTINE nearestKDTree(perm, pts, lo, hi, depth, x, best, bestID)
         IMPLICIT NONE
         INTEGER      , INTENT(IN)    :: perm(:)
         REAL(KIND=RP), INTENT(IN)    :: pts(:,:)
         INTEGER      , INTENT(IN)    :: lo, hi, depth
         REAL(KIND=RP), INTENT(IN)    :: x(3)
         REAL(KIND=RP), INTENT(INOUT) :: best
         INTEGER      , INTENT(INOUT) :: bestID
         INTEGER                      :: axis, mid, ii, pID
         REAL(KIND=RP)                :: d, diff

         IF (hi-lo+1 .le. KD_LEAF) THEN
            DO ii = lo, hi
               d = maxval(abs(pts(1:3,perm(ii)) - x))
               IF (d .lt. best) THEN
                  best   = d
                  bestID = perm(ii)
               END IF
            END DO
            RETURN
         END IF

         axis = mod(depth,3)+1
         mid  = (lo+hi)/2
         pID  = perm(mid)
         d    = maxval(abs(pts(1:3,pID) - x))
         IF (d .lt. best) THEN
            best   = d
            bestID = pID
         END IF

         diff = x(axis) - pts(axis,pID)
         IF (diff .lt. 0.0_RP) THEN
            CALL nearestKDTree(perm, pts, lo, mid-1, depth+1, x, best, bestID)
            IF (-diff .lt. best) CALL nearestKDTree(perm, pts, mid+1, hi, depth+1, x, best, bestID)
         ELSE
            CALL nearestKDTree(perm, pts, mid+1, hi, depth+1, x, best, bestID)
            IF (diff .lt. best) CALL nearestKDTree(perm, pts, lo, mid-1, depth+1, x, best, bestID)
         END IF
      END SUBROUTINE nearestKDTree


END MODULE convertVTK2Horses
