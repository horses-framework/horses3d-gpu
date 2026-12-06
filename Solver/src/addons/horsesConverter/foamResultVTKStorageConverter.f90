!
!/////////////////////////////////////////////////////////////////////////////////////////////////////////
!   HORSES3D to Foam Result - foamMeshStorage Module
!
!      This module convert Horses3D mesh storage to foamMesh Storage
!
!/////////////////////////////////////////////////////////////////////////////////////////////////////////
!
#include "Includes.h"
MODULE foamResultVTKStorageConverter
    USE SMConstants
    IMPLICIT NONE
	
	
	TYPE VTK1D_t
		REAL(KIND=RP),ALLOCATABLE   :: data(:)
	END TYPE VTK1D_t
		
	TYPE VTK2D_t
		REAL(KIND=RP),ALLOCATABLE   :: data(:,:)
	END TYPE VTK2D_t
	
    !
    TYPE VTKResult_t
		CHARACTER(len=LINE_LENGTH)  :: resultName
        INTEGER                     :: nPoints
		TYPE(VTK2D_t)           	:: x
		TYPE(VTK2D_t)				:: U
		TYPE(VTK1D_t)           	:: p
        TYPE(VTK1D_t)           	:: rho
		REAL(KIND=RP),ALLOCATABLE   :: Q(:,:)			!Q(1:5, nPoints) 
		REAL(KIND=RP)               :: Re				!Reynolds Number
		REAL(KIND=RP)               :: Mach				!Mach Number
        REAL(KIND=RP)               :: rhoRef
		REAL(KIND=RP)               :: VRef
        REAL(KIND=RP)               :: pRef
        REAL(KIND=RP)               :: TRef
		contains
		PROCEDURE   :: Construct     => constructVTKResult
    END TYPE VTKResult_t
    !

!
!     ========
      CONTAINS
!     ========
!
!
!////////////////////////////////////////////////////////////////////////
!     This subroutine construct VTKResult from VTKfile 
!
      SUBROUTINE constructVTKResult(self, VTKfile, Ref)
		IMPLICIT NONE
		CLASS(VTKResult_t)               :: self
		CHARACTER(len=*), INTENT(in)     :: VTKfile
		REAL(KIND=RP)   , INTENT(in)     :: Ref(4)
		
!
!        	---------------
!        	Local variables
!        	---------------
!
		integer :: fid, flag, ist, cStart, cEnd, cDot
		integer	:: i, j, k, ii, jj, nData
		CHARACTER(LEN=LINE_LENGTH)  :: inputLine, input
		REAL(KIND=RP)               :: R, gamma, pRefInv, a, vrefInv, rhoInv
		
		R=287.15_RP
		gamma = 1.4_RP 
		
		
		
		self % resultName = trim(VTKfile)
		self % Re		  = Ref(1)
		self % Mach       = Ref(2)
		self % pRef       = Ref(3)
		self % TRef       = Ref(4)
		IF (self % pRef <= 0.0_RP .or. self % TRef <= 0.0_RP .or. self % Mach <= 0.0_RP) THEN
		   write(STD_OUT,'(A)') "ERROR: Mach Number, Reference pressure (Pa) and Reference temperature (K) must be > 0 in the control file."
		   write(STD_OUT,'(A)') "       (the reference density, speed of sound and velocity used to non-dimensionalise are derived from them)"
		   CALL EXIT(1)
		END IF
		
		write(STD_OUT,'(10X,A,A)') "Loading VTK Result File:"
		write(STD_OUT,'(10X,A,A)') "---------------------"
		write(STD_OUT,'(30X,A,A30,A)') "->","VTK File: ", trim(VTKfile)	
		
!
!       Open file
!       ---------
		i = len_trim(VTKfile)
		if (i.ge.4) then
			if ((VTKfile(i-3:i).eq.".vtm").or.(VTKfile(i-3:i).eq.".vtu")) call vtkFormatError("XML file ("//VTKfile(i-3:i)//")")
		end if
		fid = putVTKFileInReadDataMode(VTKfile)

!
!       Get number of points
!       --------------------
		j=0
		 DO WHILE (j.eq.0)
			READ(fid,'(A132)',IOSTAT = ist) inputLine
			if (ist.ne.0) call vtkFormatError("keyword POINTS not found")
			IF (TRIM(ADJUSTL(inputLine(1:6)))=="POINTS") THEN
				cStart = INDEX(inputLine,'S')
				cEnd   = INDEX(inputLine, 'f', .true. )
				inputLine=TRIM(ADJUSTL(inputLine( cStart+1: cEnd-1 )))
				read (inputLine,'(I10)') self % nPoints ! Convert to Integer
				j=1
			END IF
		 END DO 
		
		 write(STD_OUT,'(30X,A,A30,I10)') "->","Number of Points: ", self % nPoints	

!
!        Read Points Location
!        --------------------
		 CALL read2DVTKData(self % x, fid, self % nPoints, 3)		
		 CALL vtkCheckPoints("after reading the points", self % x % data)
		 write(STD_OUT,'(30X,A,A30)') "->","Points data loaded"	
!
!        Read Data 
!        ---------			 
		 j=0
		 DO WHILE (j.eq.0)
			READ(fid,'(A132)',IOSTAT = ist) inputLine
			if (ist.ne.0) call vtkFormatError("keyword POINT_DATA not found")
			cEnd   = INDEX(inputLine,' ', .false. )
			inputLine=inputLine(1:cEnd-1)
			IF ((TRIM(ADJUSTL(inputLine))=="POINT_DATA")) THEN
				j=1
			end if 
		 END DO 
!
!        Obtain p, rho, and U from VTK Files Points data
!        -----------------------------------------------					 		 
		 DO i=1,3       
			j=0
			 DO WHILE (j.eq.0)
				READ(fid,'(A132)',IOSTAT = ist) inputLine
				cEnd   = INDEX(inputLine,' ', .false. )
				inputLine=inputLine(1:cEnd-1)
				IF (TRIM(ADJUSTL(inputLine))=="rho") THEN
					CALL read1DVTKData(self % rho, fid, self % nPoints)	
					write(STD_OUT,'(30X,A,A30)') "->","rho data loaded"	
					j=1
				ELSE IF (TRIM(ADJUSTL(inputLine))=="p") THEN
					CALL read1DVTKData(self % p, fid, self % nPoints)	
					write(STD_OUT,'(30X,A,A30)') "->","p data loaded"	
					j=1
				ELSE IF (TRIM(ADJUSTL(inputLine))=="U") THEN
					CALL read2DVTKData(self % U, fid, self % nPoints, 3)	
					write(STD_OUT,'(30X,A,A30)') "->","U data loaded"	
					j=1
				END IF 
				if (ist.gt.0) then
					write(STD_OUT,'(30X,A,A30)') "->","ERROR - Check Input File !!!"
				    call EXIT(0)
				else if (ist.lt.0) then 
					write(STD_OUT,'(30X,A,A30)') "->","ERROR - end of file reached. rho, p, or U might not in the files !!!"	
					call EXIT(0)
				end if 
			 END DO 
		  END DO 
!
!        Close file
!        ----------
		 close(fid)
		 
		 ! Normalized with reference values
		   self % rhoRef = self % pRef / (R * self % TRef)
		   rhoInv = 1_RP/self % rhoRef
		   a=sqrt(gamma* self%pRef /self % rhoRef)
		   self % VRef = self % Mach *a
		   vrefInv = 1_RP/self % VRef
		   pRefInv = 1_RP/(((self % Mach)**2) * gamma * self % rhoRef * R * self % TRef)
		   
		   self % rho % data = self % rho % data * rhoInv
		   self % U % data = self % U % data * vrefInv
		   self % p % data = self % p % data * pRefInv
		   
		   allocate(self % Q(1:5, self % nPoints))
		   
		   do i=1, self % nPoints
				self % Q(1,i) = self % rho % data(i)
				self % Q(2,i) = self % rho % data(i) * self % U % data(1,i) 
				self % Q(3,i) = self % rho % data(i) * self % U % data(2,i) 
				self % Q(4,i) = self % rho % data(i) * self % U % data(3,i) 
				self % Q(5,i) = self % p % data (i) / (gamma-1.0_RP) + 0.5_RP*(self % Q(2,i) * self % U % data(1,i) + self % Q(3,i) * self % U % data(2,i) & 
									+ self % Q(4,i) * self % U % data(3,i) )
		   end do 
		
		CALL vtkCheckPoints("end of the VTK loading", self % x % data)
		write(STD_OUT,'(10X,A,A)') "Finish Loading VTK Results"

      END SUBROUTINE constructVTKResult
!
!////////////////////////////////////////////////////////////////////////
!
!     --------------------------------------------
!     Abort with a message about the VTK format
!     --------------------------------------------
!     Debug: number of points with y < -1e-6 (there should be none in a half-model) and one sample point
      SUBROUTINE vtkCheckPoints(label, pts)
		IMPLICIT NONE
		CHARACTER(len=*), INTENT(in) :: label
		REAL(KIND=RP)   , INTENT(in) :: pts(:,:)
		write(STD_OUT,'(15X,A,A,A,I10,A,3ES13.5)') "check ", label, ": points with y<-1e-6 = ", count(pts(2,:).lt.-1.0e-6_RP), &
		                                           "; point 89212 = ", pts(:,min(89212,size(pts,2)))
      END SUBROUTINE vtkCheckPoints
!
!////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE vtkFormatError(what)
		IMPLICIT NONE
		CHARACTER(len=*), INTENT(in) :: what
		write(STD_OUT,'(10X,A,A)') "ERROR - Cannot read the VTK file: ", what
		write(STD_OUT,'(10X,A)')   "        It must be a legacy ASCII .vtk file with POINTS and POINT_DATA (rho, p, U)."
		write(STD_OUT,'(10X,A)')   "        OpenFOAM: foamToVTK -ascii (XML .vtm/.vtu files are not supported)."
		CALL EXIT(1)
      END SUBROUTINE vtkFormatError
!
!////////////////////////////////////////////////////////////////////////
!
!     ------------------------------------------------------
!     This routine open VTK file and put it in the read mode
!     ------------------------------------------------------
      FUNCTION putVTKFileInReadDataMode(VTKfile) RESULT (fid)
		IMPLICIT NONE
		CHARACTER(len=*), INTENT(in)     :: VTKfile
		INTEGER                          :: fid
!
!        Open file
!        ---------
         open(newunit=fid, file=trim(VTKfile), status="old", action="read", &  
                           form="formatted" , access="stream")
        END FUNCTION putVTKFileInReadDataMode
!
!     --------------------------------------
!     This routine read 1D data from VTK
!     --------------------------------------
      SUBROUTINE read1DVTKData(self, fid, nPoints)
		IMPLICIT NONE
		CLASS(VTK1D_t) 	   , INTENT(INOUT)		:: self
		INTEGER            , INTENT(IN)         :: fid
		INTEGER		       , INTENT(IN)         :: nPoints
!
!        	---------------
!        	Local variables
!        	---------------
!
		integer :: ist, cDot, j, k, ii, jj, nData, cEnd
		CHARACTER(LEN=LINE_LENGTH)  :: inputLine, input
		
		 ALLOCATE(self % data (nPoints))
!        List-directed read: independent of how many values the file writes on each line
		 READ(fid,*,IOSTAT = ist) (self % data(ii), ii=1,nPoints)
		 if (ist.ne.0) call vtkFormatError("cannot read the data (truncated file or unexpected format)")
		END SUBROUTINE read1DVTKData
!
!     --------------------------------------
!     This routine read 2D data from VTK
!     --------------------------------------
      SUBROUTINE read2DVTKData(self, fid, nPoints, nsize)
		IMPLICIT NONE
		CLASS(VTK2D_t) 	   , INTENT(INOUT)		:: self
		INTEGER            , INTENT(IN)         :: fid
		INTEGER		       , INTENT(IN)         :: nPoints
		INTEGER		       , INTENT(IN)         :: nsize
!
!        	---------------
!        	Local variables
!        	---------------
!
		 integer :: ist, cDot, j, k, ii, jj, nData, cEnd
		 CHARACTER(LEN=LINE_LENGTH)  :: inputLine, input
		
		 ALLOCATE(self % data (nsize, nPoints))
!        List-directed read: independent of how many values the file writes on each line
		 READ(fid,*,IOSTAT = ist) ((self % data(ii,jj), ii=1,nsize), jj=1,nPoints)
		 if (ist.ne.0) call vtkFormatError("cannot read the data (truncated file or unexpected format)")
		END SUBROUTINE read2DVTKData
!
END MODULE foamResultVTKStorageConverter
!
!////////////////////////////////////////////// END OF FILE //////////////////////////////////////////////
!
