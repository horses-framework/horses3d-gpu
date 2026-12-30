#include "Includes.h"
module Storage
   use SMConstants
   use PhysicsStorage
   use SolutionFile
   use VariableConversion
   implicit none

   private
   public Mesh_t, Element_t, Boundary_t
   public NVARS, NGRADVARS, hasMPIranks, hasBoundaries, isOldStats
   public partitionFileName, boundaryFileName, flowEq
   public gradVarsOfSolution, SetGradientVariablesOfSolution
   public NFAVRE_VARS, statsHasFavre, statsHasGrads, NSTATS_GRAD_VARS, NSGS_VARS, statsHasSGS
   public hasExtraGradients, hasMu_NS, hasUt_NS, hasUTauVec_NS, hasWallY, NSTAT, hasMu_sgs
   public hasKsgs, lesFlagGiven, turbFlagGiven, lesModelName, lesConstant, SetLESModelForSolution

   integer                          :: NVARS, NGRADVARS
   logical                          :: hasMPIranks, hasBoundaries, isOldStats
   logical                          :: hasExtraGradients = .false.
   logical                          :: hasUt_NS = .false.
   logical                          :: hasUTauVec_NS = .false.
   logical                          :: hasMu_NS = .false.
   logical                          :: hasWallY     = .false.
   logical                          :: hasMu_sgs = .false.
   logical                          :: hasKsgs   = .false.   ! k_sgs = (mu_sgs/(rho L_s))^2 can be computed
   logical                          :: lesFlagGiven = .false. ! LES block requested by "additional variables = les"
   logical                          :: turbFlagGiven = .false. ! Block requested by "additional variables = turb"
!  LES model of the simulation, only used with solution files that do not store L_s (older files)
   character(len=LINE_LENGTH)       :: lesModelName = ""
   real(kind=RP)                    :: lesConstant  = -1.0_RP
   character(len=LINE_LENGTH)       :: boundaryFileName, partitionFileName, flowEq
   integer                          :: gradVarsOfSolution = GRADVARS_STATE   ! Gradient variables of the saved gradients
   integer                          :: NSTAT = 9
   integer, parameter               :: NFAVRE_VARS = 6
   logical                          :: statsHasFavre = .false.
   logical                          :: statsHasGrads = .false.   ! Statistics file stores the mean gradients
   integer, parameter               :: NSGS_VARS = 3             ! LES SGS block: <k_sgs>, <rho k_sgs>, <mu_sgs>
   logical                          :: statsHasSGS   = .false.   ! Statistics file stores the LES SGS block
   integer, parameter               :: NSTATS_GRAD_VARS = 9      ! Mean velocity gradient components exported
   integer, parameter               :: MAX_N_LES = 40            ! Max. polynomial order for the element volume (L_s)

   type Element_t
!                                /* Mesh quantities */
      integer                    :: eID
      integer                    :: Nmesh(NDIM)
      integer                    :: mpi_rank = 0
      real(kind=RP), pointer     :: x(:,:,:,:) => null()
!                                /* Solution quantities */
      integer                    :: Nsol(NDIM)
      real(kind=RP), pointer     :: Q(:,:,:,:) => null()
      real(kind=RP), pointer     :: QDot(:,:,:,:) => null()
      real(kind=RP), pointer     :: U_x(:,:,:,:) => null()
      real(kind=RP), pointer     :: U_y(:,:,:,:) => null()
      real(kind=RP), pointer     :: U_z(:,:,:,:) => null()
      real(kind=RP), pointer     :: Q_x(:,:,:,:) => null()
      real(kind=RP), pointer     :: Q_y(:,:,:,:) => null()
      real(kind=RP), pointer     :: Q_z(:,:,:,:) => null()
      real(kind=RP), pointer     :: mu_NS(:,:,:,:) => null()
      real(kind=RP), pointer     :: ut_NS(:,:,:,:) => null()
      real(kind=RP), pointer     :: u_tau_vec_NS(:,:,:,:) => null()
      real(kind=RP), pointer     :: wallY(:,:,:,:) => null()
      real(kind=RP), pointer     :: mu_sgs(:,:,:,:) => null()
      real(kind=RP), pointer     :: ksgs(:,:,:,:) => null()    ! LES SGS kinetic energy (instantaneous)
      real(kind=RP), pointer     :: stats(:,:,:,:) => null()
      real(kind=RP), pointer     :: favre(:,:,:,:) => null()
      real(kind=RP), pointer     :: sgs(:,:,:,:) => null()     ! LES SGS statistics (NSGS_VARS)
      real(kind=RP)              :: sensor
!                                /* Output quantities */
      integer                    :: Nout(NDIM)
      real(kind=RP), pointer     :: xOut(:,:,:,:) => null()
      real(kind=RP), pointer     :: Qout(:,:,:,:) => null()
      real(kind=RP), pointer     :: QDot_out(:,:,:,:) => null()
      real(kind=RP), pointer     :: U_xout(:,:,:,:) => null()
      real(kind=RP), pointer     :: U_yout(:,:,:,:) => null()
      real(kind=RP), pointer     :: U_zout(:,:,:,:) => null()
      real(kind=RP), pointer     :: mu_NSout(:,:,:,:) => null()
      real(kind=RP), pointer     :: ut_NSout(:,:,:,:) => null()
      real(kind=RP), pointer     :: u_tau_vec_NSout(:,:,:,:) => null()
      real(kind=RP), pointer     :: wallYout(:,:,:,:) => null()
      real(kind=RP), pointer     :: mu_sgsout(:,:,:,:) => null()
      real(kind=RP), pointer     :: ksgsout(:,:,:,:) => null()
      real(kind=RP), pointer     :: statsout(:,:,:,:) => null()
      real(kind=RP), pointer     :: favreout(:,:,:,:) => null()
      real(kind=RP), pointer     :: sgsout(:,:,:,:) => null()

      real(kind=RP), allocatable :: outputVars(:,:,:,:)
   end type Element_t

   type Boundary_t
      character(len=LINE_LENGTH) :: Name
      integer                    :: no_of_faces
      integer, allocatable       :: elements(:)
      integer, allocatable       :: elementSides(:)
	  logical, allocatable       :: cornerDomain(:)
	  logical, allocatable       :: edgeDomain(:)	
   end type Boundary_t

   type Mesh_t
      integer  :: no_of_elements
      integer  :: nodeType
	  real (kind=RP) 	:: time
      type(Element_t),   allocatable    :: elements(:)
      type(Boundary_t),  allocatable    :: boundaries(:)
      character(len=LINE_LENGTH) :: meshName
      character(len=LINE_LENGTH) :: solutionName
      real(kind=RP)              :: refs(NO_OF_SAVED_REFS)
      logical                    :: hasGradients
      logical                    :: hasSensor
      logical                    :: isSurface
      logical                    :: hasTimeDeriv
      logical                    :: isStatistics
      logical                    :: is2D
      contains
         procedure   :: ReadMesh     => Mesh_ReadMesh
         procedure   :: ReadSolution => Mesh_ReadSolution
   end type Mesh_t

   contains
      subroutine Mesh_ReadMesh(self,meshName)
         use Headers
         implicit none
         class(Mesh_t)         :: self
         character(len=*), intent(in)     :: meshName
!
!        ---------------
!        Local variables
!        ---------------
!
         integer, dimension(:), allocatable     :: arrayDimensions
         integer                                :: fileType, dimensionsSize
         integer                                :: fid, eID, i, pos
         character(len=1024)                    :: msg

         self % meshName = trim(meshName)
!
!        Get mesh node type and type of file
!        -----------------------------------
         self % nodeType = getSolutionFileNodeType(meshName)
         fileType = getSolutionFileType(meshName)
!
!        Get number of elements
!        ----------------------
         self % no_of_elements = getSolutionFileNoOfElements(meshName)
!
!        Allocate elements
!        -----------------
         allocate(self % elements(self % no_of_elements))
!
!        Allocate dimension based on type of file
!        ----------------------------------------
         select case (fileType)
         case (ZONE_MESH_FILE)
             dimensionsSize = 3
         case default
             dimensionsSize = 4
         end select

         allocate(arrayDimensions(dimensionsSize))
!
!        Read coordinates
!        ----------------
         fid = putSolutionFileInReadDataMode(meshName)

         self % is2D = .false.
         do eID = 1, self % no_of_elements
            associate ( e => self % elements(eID) )
            e % eID = eID

            call getSolutionFileArrayDimensions(fid,arrayDimensions)
!
!           Allocate memory for the coordinates
!           -----------------------------------
            ! e % Nmesh(1:3) = arrayDimensions(2:4) - 1
            e % Nmesh(1:dimensionsSize-1) = arrayDimensions(2:dimensionsSize) - 1
!           Use a 0 index for the case of a surface mesh
            if (dimensionsSize .eq. 3) then
               e % Nmesh(3) = 0
            end if
            if (e % Nmesh(3) .eq. 0) then
               self % is2D = .true.
            end if
            allocate( e % x(NDIM,0:e % Nmesh(1),0:e % Nmesh(2),0:e % Nmesh(3)) )
!
!           Read data
!           ---------
            read(fid) e % x

            end associate
         end do
!
!        Close file
!        ----------
         close(fid)

!        Read boundary file (if present)
!        -------------------------------
         if (hasBoundaries) then
               call readBoundaryFile(self % boundaries)
         end if
    
!        Read mpi ranks (if present)
!        ---------------------------
         if (hasMPIranks) then
               call readPartitionFile(self)
         end if
!
!        Describe the mesh
!        -----------------
		 write(STD_OUT,'(/)')
         write(STD_OUT,'(10X,A,A)') "Loading Mesh File:"
         write(STD_OUT,'(10X,A,A)') "-----------------"
         write(msg,'(A,A,A)') 'Mesh file "',trim(meshName),'":'
         call SubSection_Header(trim(msg))

         write(STD_OUT,'(30X,A,A30,I0)') "->", "Number of elements: ", self % no_of_elements
         select case ( self % nodeType )
         case(1)
            write(STD_OUT,'(30X,A,A30,A)') "->","Discretization nodes: ","Gauss"
         case(2)
            write(STD_OUT,'(30X,A,A30,A)') "->","Discretization nodes: ","Gauss-Lobatto"
         end select

!
!        Describe the boundaries
!        -----------------
         if (hasBoundaries) then
             write(msg,'(A,A,A)') 'Boundary file "',trim(boundaryFileName),'":'
             write(STD_OUT,'(/)')
             call SubSection_Header(trim(msg))
             write(STD_OUT,'(30X,A,A30,I0)') "->","Number of Boundaries: ", size(self % boundaries)

         end if

      end subroutine Mesh_ReadMesh

      subroutine Mesh_ReadSolution(self,solutionName)
         use Headers
         implicit none
         class(Mesh_t)         :: self
         character(len=*), intent(in)     :: solutionName
!
!        ---------------
!        Local variables
!        ---------------
!
         integer                        :: no_of_elements
         integer, allocatable           :: arrayDimensions(:)
         integer                        :: fileType, dimensionsSize
         integer                        :: fid, eID, pos
         integer                        :: i,j,k
         integer                        :: iter
         real(kind=RP)                  :: time
         real(kind=RP), allocatable     :: Qdot(:,:,:,:)
         character(len=1024)  :: msg
         logical              :: statsHasReynolds
         integer                        :: nLES
         real(kind=RP), allocatable     :: LS(:,:,:,:)
         real(kind=RP)                  :: LSfactor

         self % solutionName = trim(solutionName)
		 write(STD_OUT,'(10X,A,A)') "Loading Solution File:"
         write(STD_OUT,'(10X,A,A)') "---------------------"
		 write(STD_OUT,'(30X,A,A30,A)') "->","Solution File: ", trim(solutionName)													  
!
!        Get the solution file type
!        --------------------------
         self % hasTimeDeriv = .false.
         self % isStatistics = .false.
         select case ( getSolutionFileType(trim(solutionName)) )

         case (SOLUTION_FILE)
            dimensionsSize = 4
            self % hasGradients = .false.
            self % hasSensor    = .false.

         case (SOLUTION_AND_GRADIENTS_FILE)
            dimensionsSize = 4
            self % hasGradients = .true.
            self % hasSensor    = .false.

         case (STATS_FILE)
            dimensionsSize = 4
            self % hasGradients = .false.
            self % hasSensor    = .false.
            self % isStatistics = .true.

         case (ZONE_SOLUTION_FILE)
            dimensionsSize = 3
            self % hasGradients = .false.
            self % hasSensor    = .false.

         case (ZONE_SOLUTION_AND_DOT_FILE)
            dimensionsSize = 3
            self % hasGradients = .false.
            self % hasSensor    = .false.
            self % hasTimeDeriv = .true.

         case (SOLUTION_AND_SENSOR_FILE)
            dimensionsSize = 4
            self % hasGradients = .false.
            self % hasSensor    = .true.

         case (SOLUTION_AND_GRADIENTS_AND_SENSOR_FILE)
            dimensionsSize = 4
            self % hasGradients = .true.
            self % hasSensor    = .true.

         case default
            print*, "File expected to be a solution file"
            errorMessage(STD_OUT)
            error stop
         end select

         self % isSurface = (dimensionsSize .eq. 3)

         if ( self % isStatistics .and. hasExtraGradients ) then
            write(STD_OUT,'(30X,A)') "-> WARNING: 'has gradients = .true.' ignored for statistics files (detected from the file)."
         end if
         self % hasGradients = self % hasGradients .or. (hasExtraGradients .and. .not. self % isStatistics)
!
!        Get node type
!        -------------
         if ( getSolutionFileNodeType(solutionName) .ne. self % nodeType ) then
            print*, "Solution and Mesh node type differs"
            errorMessage(STD_OUT)
            error stop
         end if
!
!        Get number of elements
!        ----------------------
         no_of_elements = getSolutionFileNoOfElements(solutionName)
         if ( self % no_of_elements .ne. no_of_elements ) then
            write(STD_OUT,'(30X,A,I0,A,I0,A)') "The number of elements in the mesh (",self % no_of_elements,&
                                           ") differs to that of the solution (",no_of_elements,")."
            errorMessage(STD_OUT)
            error stop
         end if
         allocate(arrayDimensions(dimensionsSize))
!
!        Get time and iteration
!        ----------------------
         call getSolutionFileTimeAndIteration(trim(solutionName),iter,self % time)
!
!        Read reference values
!        ---------------------
         self % refs = getSolutionFileReferenceValues(trim(solutionName))
!
!        gamma and R for Pressure(Q) in the gradient-variable conversions
!        ----------------------------------------------------------------
!        (horses2plt does not construct the NS physics; files without gamma skip this)
         if (self % refs(GAMMA_REF) > 1.0_RP) call SetThermodynamicsFromRefs(self % refs)
!
!        Read coordinates
!        ----------------
         fid = putSolutionFileInReadDataMode(solutionName)

      
         statsHasGrads    = .false.
         statsHasFavre    = .false.
         statsHasSGS      = .false.
         statsHasReynolds = .true.
         if ( self % isStatistics ) then
            NSTAT = 9
            if ( .not. isOldStats ) then
!              Which blocks the file stores: [Reynolds] Q [Favre] [gradients] [SGS]
               call getNVARS(0, .true.)
               call getStatsFileLayout(solutionName, NSTAT, NVARS, NFAVRE_VARS, NVARS, NSGS_VARS, &
                                       statsHasReynolds, statsHasFavre, statsHasGrads, statsHasSGS)
               if ( .not. statsHasReynolds ) NSTAT = 0
            end if
         end if

         if ( .not. isOldStats ) then
         ! if ( .not. self % isStatistics ) then
            do eID = 1, self % no_of_elements
               associate ( e => self % elements(eID) )
               call getSolutionFileArrayDimensions(fid,arrayDimensions)

               call getNVARS(arrayDimensions(1), self % isStatistics)
               if ( eID .eq. 1 ) call DetectLESBlock()
!   
               ! e % Nsol(1:3) = arrayDimensions(2:4) - 1
               e % Nsol(1:dimensionsSize-1) = arrayDimensions(2:dimensionsSize) - 1
               if (dimensionsSize .eq. 3) e % Nsol(3) = 0
!   
!
!              Allocate memory for the statistics (Reynolds averages)
!              -------------------------------------------------------
               if (self % isStatistics .and. NSTAT .gt. 0) then
                  allocate( e % stats(1:NSTAT,0:e % Nsol(1), 0:e % Nsol(2), 0:e % Nsol(3)) )
                  read(fid) e % stats
               end if
!
!              Allocate memory for the coordinates
!              -----------------------------------            
               allocate( e % Q(1:NVARS,0:e % Nsol(1),0:e % Nsol(2),0:e % Nsol(3)) )
!
!              Read data
!              ---------
               read(fid) e % Q

!              For stats files: Favre and gradient records after Q
               if ( self % isStatistics ) then
                  if ( statsHasFavre ) then
                     allocate( e % favre(1:NFAVRE_VARS, 0:e%Nsol(1), 0:e%Nsol(2), 0:e%Nsol(3)) )
                     read(fid) e % favre
                  end if
                  if ( statsHasGrads ) then
!
!                    Mean gradients of the gradient variables, <dU/dx>, <dU/dy>, <dU/dz>
!                    --------------------------------------------------------------------
                     allocate( e % Q_x(1:NVARS, 0:e%Nsol(1), 0:e%Nsol(2), 0:e%Nsol(3)) )
                     allocate( e % Q_y(1:NVARS, 0:e%Nsol(1), 0:e%Nsol(2), 0:e%Nsol(3)) )
                     allocate( e % Q_z(1:NVARS, 0:e%Nsol(1), 0:e%Nsol(2), 0:e%Nsol(3)) )
                     read(fid) e % Q_x
                     read(fid) e % Q_y
                     read(fid) e % Q_z
!
!                    Mean velocity gradients, from the mean conservative variables and the mean
!                    gradients. Exact with the state (conservative) gradient variables, as the
!                    gradient is linear: it gives the gradient of <rho*u_i>/<rho>.
!                    ---------------------------------------------------------------------------
                     if ( NVARS .ge. 5 ) then
                        call set_getVelocityGradients(gradVarsOfSolution)
                        allocate( e % U_x(1:NDIM, 0:e%Nsol(1), 0:e%Nsol(2), 0:e%Nsol(3)) )
                        allocate( e % U_y(1:NDIM, 0:e%Nsol(1), 0:e%Nsol(2), 0:e%Nsol(3)) )
                        allocate( e % U_z(1:NDIM, 0:e%Nsol(1), 0:e%Nsol(2), 0:e%Nsol(3)) )
                        do k = 0, e % Nsol(3) ; do j = 0, e % Nsol(2) ; do i = 0, e % Nsol(1)
                           call getVelocityGradients(e % Q(:,i,j,k), e % Q_x(1:5,i,j,k), e % Q_y(1:5,i,j,k), e % Q_z(1:5,i,j,k), &
                                                     e % U_x(:,i,j,k), e % U_y(:,i,j,k), e % U_z(:,i,j,k) )
                        end do               ; end do                ; end do
                     end if
                     deallocate( e % Q_x, e % Q_y, e % Q_z )
                  end if
                  if ( statsHasSGS ) then
                     allocate( e % sgs(1:NSGS_VARS, 0:e%Nsol(1), 0:e%Nsol(2), 0:e%Nsol(3)) )
                     read(fid) e % sgs
                  end if
               end if

              ! Qdot goes before gradients when present
              ! for now is not saved anywhere, just to be able to read gradients
               if (self % hasTimeDeriv) then
                   allocate( Qdot(1:NVARS,0:e % Nsol(1),0:e % Nsol(2),0:e % Nsol(3)) )
                   read(fid) Qdot
                   deallocate(Qdot)
               end if

               if ( self % hasGradients .and. .not. self % isStatistics ) then
!
!                 Allocate memory for the gradients
!                 ---------------------------------
                  allocate( e % Q_x(1:NVARS,0:e % Nsol(1),0:e % Nsol(2),0:e % Nsol(3)) ) ! TODO: Allocate depending on physics
                  allocate( e % Q_y(1:NVARS,0:e % Nsol(1),0:e % Nsol(2),0:e % Nsol(3)) )
                  allocate( e % Q_z(1:NVARS,0:e % Nsol(1),0:e % Nsol(2),0:e % Nsol(3)) )

                  allocate( e % U_x(1:NGRADVARS,0:e % Nsol(1),0:e % Nsol(2),0:e % Nsol(3)) )
                  allocate( e % U_y(1:NGRADVARS,0:e % Nsol(1),0:e % Nsol(2),0:e % Nsol(3)) )
                  allocate( e % U_z(1:NGRADVARS,0:e % Nsol(1),0:e % Nsol(2),0:e % Nsol(3)) )
!
!                 Read data
!                 ---------
                  read(fid) e % Q_x
                  read(fid) e % Q_y
                  read(fid) e % Q_z

!                 Call set_getVelocityGradients to make the pointer to the actual subroutine, is needed only for the NS.
!                 The saved gradients are those of the gradient variables used by the solver (--gradient-variables)
!                 ----------------------------------------------------------------------------------------------------
                  call set_getVelocityGradients(gradVarsOfSolution)

                  ! Following block works for NS, CH, NSCH and iNS .... but not iNSCH: change 5 by 6 to use iNSCH (NS won't work)
                  if (NVARS .ge. 5) then
                     do k = 0,e % Nsol(3) ; do j = 0, e % Nsol(2) ; do i = 0, e % Nsol(1)
                        call getVelocityGradients(e % Q(:,i,j,k), e % Q_x(1:5,i,j,k), e % Q_y(1:5,i,j,k), e % Q_z(1:5,i,j,k), &
                                                  e % U_x(1:3,i,j,k), e % U_y(1:3,i,j,k), e % U_z(1:3,i,j,k) )
                     end do               ; end do                ; end do
                     !if (NVARS == 6) then
                     !   e % U_x(6,:,:,:) = e % Q_x(6,:,:,:)
                     !   e % U_y(6,:,:,:) = e % Q_y(6,:,:,:)
                     !   e % U_z(6,:,:,:) = e % Q_z(6,:,:,:)
                     !end if
                  else
                     e % U_x = e % Q_x(1:NGRADVARS,:,:,:)
                     e % U_y = e % Q_y(1:NGRADVARS,:,:,:)
                     e % U_z = e % Q_z(1:NGRADVARS,:,:,:)
                  end if

               end if
               if (self % hasSensor) then
                   read(fid) e % sensor
               end if

               if (hasUt_NS) then
                   allocate( e % ut_NS(1,0:e % Nsol(1),0:e % Nsol(2),0:e % Nsol(3)) )
                   read(fid) e % ut_NS
               end if

               if (hasUTauVec_NS) then
                   allocate( e % u_tau_vec_NS(NDIM,0:e % Nsol(1),0:e % Nsol(2),0:e % Nsol(3)) )
                   read(fid) e % u_tau_vec_NS
               end if

               if (hasMu_NS) then
                   allocate( e % mu_NS(1,0:e % Nsol(1),0:e % Nsol(2),0:e % Nsol(3)) )
                   read(fid) e % mu_NS
               end if 

               if (hasWallY) then
                   allocate( e % wallY(1,0:e % Nsol(1),0:e % Nsol(2),0:e % Nsol(3)) )
                   read(fid) e % wallY
               end if 

               if (hasMu_sgs) then
                   allocate( e % mu_sgs(1,0:e % Nsol(1),0:e % Nsol(2),0:e % Nsol(3)) )
                   read(fid) e % mu_sgs
               end if
!
!              SGS length scale L_s: stored in the file (NO_OF_LES_VARS), or rebuilt from the
!              LES model given by the user for older files: L_s = C*Delta (sqrt(C)*Delta for
!              Vreman), with Delta = (V/prod(N+1))^(1/3) as in the solver (no wall model).
!              ------------------------------------------------------------------------------
               if (hasKsgs) then
                   allocate( LS(1,0:e % Nsol(1),0:e % Nsol(2),0:e % Nsol(3)) )
                   if ( nLES .eq. NO_OF_LES_VARS ) then
                      read(fid) LS
                   else
                      LS = LSfactor * ( ElementVolume(e, self % nodeType) / product(e % Nsol + 1) ) ** (1.0_RP/3.0_RP)
                   end if
                   allocate( e % ksgs(1,0:e % Nsol(1),0:e % Nsol(2),0:e % Nsol(3)) )
                   where ( LS(1,:,:,:) > 0.0_RP )
                      e % ksgs(1,:,:,:) = ( e % mu_sgs(1,:,:,:) / ( e % Q(IRHO,:,:,:) * LS(1,:,:,:) ) )**2
                   elsewhere
                      e % ksgs(1,:,:,:) = 0.0_RP
                   end where
                   deallocate(LS)
               end if

               end associate
            end do

         else

            do eID = 1, self % no_of_elements
               associate ( e => self % elements(eID) )
               call getSolutionFileArrayDimensions(fid,arrayDimensions)
!
!              Allocate memory for the statistics
!              ----------------------------------
               e % Nsol(1:3) = arrayDimensions(2:4) - 1
               allocate( e % stats(1:NSTAT,0:e % Nsol(1), 0:e % Nsol(2), 0:e % Nsol(3)) )
!
!              Read data
!              ---------
               read(fid) e % stats
               end associate
            end do
         end if
!
!        Close file
!        ----------
         close(fid)

!        Read mpi ranks (if present)
!        ---------------------------
         if (hasMPIranks) then
               call readPartitionFile(self)
         end if
         
!
!        Describe the solution
!        ---------------------
         write(msg,'(A,A,A)') 'Solution file "',trim(solutionName),'":'
         write(STD_OUT,'(/)')
         call SubSection_Header(trim(msg))

         if ( self % isStatistics ) then
            write(STD_OUT,'(30X,A,A30)') "->","File is statistics file."

         else
            if ( self % hasGradients ) then
               write(STD_OUT,'(30X,A,A40,A)') "->","Solution file contains gradients: ", "yes"
               select case (gradVarsOfSolution)
               case (GRADVARS_STATE)
                  write(STD_OUT,'(30X,A,A40,A)') "->","Gradient variables: ", "State (conserved)"
               case (GRADVARS_ENTROPY)
                  write(STD_OUT,'(30X,A,A40,A)') "->","Gradient variables: ", "Entropy"
               case (GRADVARS_ENERGY)
                  write(STD_OUT,'(30X,A,A40,A)') "->","Gradient variables: ", "Energy"
               end select
               write(STD_OUT,'(30X,A)') "WARNING: must match the 'gradient variables' used to run the simulation, or postprocessed gradients will be wrong."
            else
               write(STD_OUT,'(30X,A,A40,A)') "->","Solution file contains gradients: ", "no"
            end if
            if ( hasMu_sgs ) then
               write(STD_OUT,'(30X,A,A40,A)') "->","Solution file contains LES data: ", "yes"
               if ( nLES .eq. NO_OF_LES_VARS ) then
                  write(STD_OUT,'(30X,A,A40,A)') "->","SGS length scale L_s: ", "from file"
               else if ( hasKsgs ) then
                  write(STD_OUT,'(30X,A,A40,A,A,ES10.3)') "->","SGS length scale L_s: ", "rebuilt, ", &
                                                          trim(lesModelName)//", C=", lesConstant
                  write(STD_OUT,'(30X,A)') "WARNING: L_s rebuilt without the wall model: ksgs is approximate near walls."
               else
                  write(STD_OUT,'(30X,A,A40,A)') "->","SGS length scale L_s: ", &
                                                 "not stored (set 'les model' and 'les constant' for ksgs)"
               end if
            end if
         end if

         write(STD_OUT,'(30X,A,A30,I0)') "->","Iteration: ", iter
         write(STD_OUT,'(30X,A,A30,ES10.3)') "->","Time: ", self % time
         write(STD_OUT,'(30X,A,A30,F7.3)') "->","Reference velocity: ", self % refs(V_REF)
         write(STD_OUT,'(30X,A,A30,F7.3)') "->","Reference density: ", self % refs(RHO_REF)
         write(STD_OUT,'(30X,A,A30,F7.3)') "->","Reference Temperature: ", self % refs(T_REF)
         write(STD_OUT,'(30X,A,A30,F7.3)') "->","Reference Mach number: ", self % refs(MACH_REF)

      contains
!
!        LES block of the solution files ("save les with solution"): [mu, mu_sgs] in older
!        files, [mu, mu_sgs, L_s] now. The file type does not record it, so it is found from
!        the file layout. With the blocks of other branches (u_tau, turb), it is still taken
!        from "additional variables".
!        ----------------------------------------------------------------------------------
         subroutine DetectLESBlock()
            integer :: nPerNode

            nLES = 0
            hasKsgs = .false.
!           Each file of the conversion starts from "additional variables": a previous LES
!           solution file must not leave the viscosity blocks set for the next file
            hasMu_NS  = turbFlagGiven .or. lesFlagGiven
            hasMu_sgs = lesFlagGiven
            if ( self % isStatistics ) then
!              Statistics files never store the viscosity blocks
               hasMu_NS  = .false.
               hasMu_sgs = .false.
            end if
            if ( self % isStatistics .or. self % isSurface .or. self % hasTimeDeriv ) return

            if ( hasUt_NS .or. hasUTauVec_NS .or. hasWallY ) then
               if ( hasMu_sgs ) nLES = NO_OF_LES_VARS_OLD
            else
               nPerNode = NVARS
               if ( self % hasGradients ) nPerNode = 4 * NVARS
               nLES = getSolutionFileNoOfLESVars(trim(solutionName), nPerNode, merge(1, 0, self % hasSensor))
               if ( nLES .lt. 0 ) then
!                 Unknown layout: keep what "additional variables" says
                  nLES = merge(NO_OF_LES_VARS_OLD, 0, lesFlagGiven)
               else if ( lesFlagGiven .and. nLES .eq. 0 ) then
                  write(STD_OUT,'(30X,A)') "WARNING: 'additional variables = les' given, but the file has no LES data."
               end if
               hasMu_NS  = ( nLES .gt. 0 )
               hasMu_sgs = ( nLES .gt. 0 )
            end if

            if ( nLES .eq. NO_OF_LES_VARS ) then
               hasKsgs = .true.
            else if ( nLES .eq. NO_OF_LES_VARS_OLD .and. lesConstant .gt. 0.0_RP ) then
               select case ( trim(lesModelName) )
               case ( "smagorinsky", "wale" )
                  LSfactor = lesConstant
                  hasKsgs  = .true.
               case ( "vreman" )
                  LSfactor = sqrt(lesConstant)
                  hasKsgs  = .true.
               end select
            end if

         end subroutine DetectLESBlock

      end subroutine Mesh_ReadSolution
!
!/////////////////////////////////////////////////////////////////////////////////////////
!
      real(kind=RP) function ElementVolume(e, nodeType) result(vol)
!
!        Element volume, V = sum_ijk w_i w_j w_k J_ijk, with the Jacobian of the mapping
!        built from the mesh nodes (the solver computes the volume the same way).
!
         use NodalStorageClass, only: NodalStorage_t
         implicit none
         type(Element_t), intent(in) :: e
         integer,         intent(in) :: nodeType
         type(NodalStorage_t), allocatable, save :: spA(:)
         integer        :: i, j, k, l, d
         real(kind=RP)  :: dx(NDIM,NDIM)

         if ( .not. allocated(spA) ) allocate( spA(0:MAX_N_LES) )
         do d = 1, NDIM
            if ( e % Nmesh(d) .gt. MAX_N_LES ) then
               write(STD_OUT,'(A,I0)') "ElementVolume: polynomial order above ", MAX_N_LES
               error stop
            end if
            if ( .not. spA(e % Nmesh(d)) % Constructed ) call spA(e % Nmesh(d)) % construct(nodeType, e % Nmesh(d))
         end do

         vol = 0.0_RP
         associate ( sx => spA(e % Nmesh(1)), sy => spA(e % Nmesh(2)), sz => spA(e % Nmesh(3)) )
         do k = 0, e % Nmesh(3) ; do j = 0, e % Nmesh(2) ; do i = 0, e % Nmesh(1)
            dx = 0.0_RP
            do l = 0, e % Nmesh(1)
               dx(:,1) = dx(:,1) + sx % D(i,l) * e % x(:,l,j,k)
            end do
            do l = 0, e % Nmesh(2)
               dx(:,2) = dx(:,2) + sy % D(j,l) * e % x(:,i,l,k)
            end do
            do l = 0, e % Nmesh(3)
               dx(:,3) = dx(:,3) + sz % D(k,l) * e % x(:,i,j,l)
            end do
            vol = vol + sx % w(i) * sy % w(j) * sz % w(k) * &
                        ( dx(1,1)*(dx(2,2)*dx(3,3) - dx(3,2)*dx(2,3)) &
                        - dx(1,2)*(dx(2,1)*dx(3,3) - dx(3,1)*dx(2,3)) &
                        + dx(1,3)*(dx(2,1)*dx(3,2) - dx(3,1)*dx(2,2)) )
         end do                 ; end do                 ; end do
         end associate

      end function ElementVolume
!
!/////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine SetLESModelForSolution(modelName, constant)
!
!        LES model and constant of the simulation ("les model", "les constant"), to rebuild
!        L_s for solution files that store only mu_sgs.
!
         use Utilities, only: toLower
         implicit none
         character(len=*), intent(in) :: modelName
         real(kind=RP),    intent(in) :: constant

         lesModelName = adjustl(modelName)
         call toLower(lesModelName)
         lesConstant  = constant
         select case ( trim(lesModelName) )
         case ( "smagorinsky", "wale", "vreman" )
         case default
            write(STD_OUT,'(A,A,A)') "Unknown LES model '", trim(modelName), "': use smagorinsky, wale or vreman."
            errorMessage(STD_OUT)
            error stop
         end select
         if ( constant .le. 0.0_RP ) then
            write(STD_OUT,'(A)') "The LES constant must be positive."
            errorMessage(STD_OUT)
            error stop
         end if

      end subroutine SetLESModelForSolution
      
      
      subroutine readPartitionFile(self)
         implicit none

         !-arguments-----------------------------------------------
         class(Mesh_t)   , intent(inout)  :: self

         !-local-variables-----------------------------------------
         integer                    :: pos, nelem, eID, fID
         !---------------------------------------------------------

         open(newunit = fID, file=trim(partitionFileName),action='read')

            read(fID,*) nelem

            do eID = 1, nelem
               read(fID,*) self % elements(eID) % mpi_rank
            end do

         close(fID)
      end subroutine readPartitionFile
      
      subroutine readBoundaryFile(boundaries)
         implicit none
         !-arguments-----------------------------------------------
         type(Boundary_t), allocatable, intent(inout)  :: boundaries(:)

         !-local-variables-----------------------------------------
         integer                    :: pos, fd, no_of_boundaries,bID
         !---------------------------------------------------------

         open(newunit = fd, file=trim(boundaryFileName),action='read')

            read(fd,*) no_of_boundaries
            allocate ( boundaries(no_of_boundaries) )

            do bID = 1, no_of_boundaries

               read(fd,*) boundaries(bID) % Name
               read(fd,*) boundaries(bID) % no_of_faces

               allocate ( boundaries(bID) % elements    (boundaries(bID) % no_of_faces) )
               allocate ( boundaries(bID) % elementSides(boundaries(bID) % no_of_faces) )
			   allocate ( boundaries(bID) % cornerDomain(boundaries(bID) % no_of_faces) )
			   allocate ( boundaries(bID) % edgeDomain  (boundaries(bID) % no_of_faces) )

               read(fd,*) boundaries(bID) % elements
               read(fd,*) boundaries(bID) % elementSides
            end do

         close(fd)

      end subroutine readBoundaryFile

      Subroutine getNVARS(originalDim, useFlowEq)
!     *****************************************************
!     get NVARS from the hsol array size
!     in case that the array size is not NCONS in horses3d
!     such as the stats, use the definitions from physics.
!     *****************************************************
          implicit none
          integer, intent(in)           :: originalDim
          logical, intent(in)           :: useFlowEq

      NVARS = originalDim

      ! use simple hardcoded values taken from physics.
      ! todo: link from horses3d code
      if (useFlowEq) then
          select case (trim(flowEq))
              case ("ns")
                  NVARS = 5
              case ("nssa")
                  NVARS = 6
              case ("ins")
                  NVARS = 5
              case ("ch")
                  NVARS = 1
              case ("mu")
                  NVARS = 5
              case default
                  NVARS = 5
          end select
      end if

      NGRADVARS = NVARS
      select case(NVARS)
      case(1)      ; NGRADVARS = 1
      case(6)      ; NGRADVARS = 3
      case default ; NGRADVARS = 3
      end select
          
      End Subroutine getNVARS
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine SetGradientVariablesOfSolution(gradVarsName)
!
!        **********************************************************
!        Sets the gradient variables of the gradients stored in the
!        solution file: "state", "entropy" or "energy".
!        **********************************************************
!
!        Sets both gradVarsOfSolution and the physics grad_vars, so that they cannot
!        disagree.
!
         use Utilities, only: toLower
         implicit none
         character(len=*), intent(in) :: gradVarsName
         character(len=LINE_LENGTH)   :: name

         name = gradVarsName
         call toLower(name)

         select case (trim(name))
         case ("state")
            gradVarsOfSolution = GRADVARS_STATE
         case ("entropy")
            gradVarsOfSolution = GRADVARS_ENTROPY
         case ("energy")
            gradVarsOfSolution = GRADVARS_ENERGY
         case default
            write(STD_OUT,'(A,A,A)') 'Gradient variables "', trim(gradVarsName), '" not recognized.'
            write(STD_OUT,'(A)') "Options:"
            write(STD_OUT,'(A)') "   * state"
            write(STD_OUT,'(A)') "   * entropy"
            write(STD_OUT,'(A)') "   * energy"
            errorMessage(STD_OUT)
            error stop
         end select

         call SetGradientVariables(gradVarsOfSolution)

      end subroutine SetGradientVariablesOfSolution
!
!////////////////////////////////////////////////////////////////////////
!
      subroutine SetThermodynamicsFromRefs(refs)
!        *************************************************************
!        Thermodynamics from the reference values of a solution file,
!        as in PhysicsStorage_NS (ThermodynamicsAir)
!        *************************************************************
!        Positional components: name, R, gamma, sqrtGamma, gammaMinus1, ..., cp, cv, bulk viscosity ratio
         use FluidData, only: Thermodynamics_t, SetThermodynamics
         implicit none
         real(kind=RP), intent(in) :: refs(NO_OF_SAVED_REFS)
         type(Thermodynamics_t)    :: thermo
         real(kind=RP)             :: g, R

         g = refs(GAMMA_REF)
         R = refs(RGAS_REF)
         thermo = Thermodynamics_t("From solution file", R, g, sqrt(g), g - 1.0_RP,  &
                                   (g - 1.0_RP) / 2.0_RP, (g + 1.0_RP) / 2.0_RP,       &
                                   (g - 1.0_RP) / (2.0_RP * sqrt(g)),                  &
                                   (g - 1.0_RP) / (2.0_RP * g), 2.0_RP / (g + 1.0_RP), &
                                   1.0_RP / (g - 1.0_RP), 1.0_RP / g, g / (g - 1.0_RP),&
                                   R * g / (g - 1.0_RP), R / (g - 1.0_RP), 0.0_RP)
         call SetThermodynamics(thermo)

      end subroutine SetThermodynamicsFromRefs
end module Storage