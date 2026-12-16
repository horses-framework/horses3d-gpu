!
!   Module for integrating in time using the Backward Differentiation Formulas (BDF)
!
!////////////////////////////////////////////////////////////////////////
MODULE BDFTimeIntegrator
   use SMConstants
   USE PhysicsStorage
   use HexMeshClass
   USE LinearSolverClass
   USE CSRMatrixClass
   USE FTValueDictionaryClass
   use TimeIntegratorDefinitions
   use GenericLinSolverClass     , only: LTS_invw, LTS_invwElem, LMP_a, LMP_b, LMP_c
#if defined(SPALARTALMARAS)
   use FluidData_NSSA            , only: thermodynamics, dimensionless
#endif
   use MatrixClass
   use DGSEMClass
   use StorageClass              , only: SolutionStorage_t
   use StopwatchClass            , only: Stopwatch
   use Utilities                 , only: AlmostEqual, toLower
   use MPI_Process_Info          , only: MPI_Process
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
#ifdef _HAS_MPI_
   use mpi
#endif
   implicit none
   
   PRIVATE                          
   PUBLIC BDFIntegrator_t, TakeBDFStep, ComputeRHS, UpdateNewtonSol, BDF_SetPreviousSolution, bdf_order, BDF_MatrixShift, BDF_SetOrder
   public BDFCoeff, BDFInitialiseQ
   
!
!  ********************
!  BDF integrator class
!  ********************
   type BDFIntegrator_t
      
      class(GenericLinSolver_t), allocatable :: linsolver     !  Linear solver
      integer                                :: maxLinSolIter
      real(kind=RP)                          :: firstNorm
      real(kind=RP)                          :: NewtonFactor
      real(kind=RP)                          :: LinSolTolFactor
      integer                                :: StepsForJac   !· Maximum number of steps that should be taken for computing a new Jacobian matrix
      integer                                :: StepsSinceJac !  
      integer                                :: MaxNewtonIter
      logical                                :: JacByConv     !· .TRUE. if the Jacobian must be computed only when the convergence is bad
      logical                                :: TimeAccurate  !· .TRUE. if this is a time-accurate simulation
      logical                                :: UserNewtonTol !· .TRUE. if the newton tolerance is specified by the user
      real(kind=RP)                          :: NewtonTol     !  Specified Newton tolerance
      real(kind=RP)                          :: inner_dt   
!
!     Switched evolution relaxation (SER) for steady-state pseudo-transient continuation
!     ----------------------------------------------------------------------------------
      logical                                :: SER = .FALSE.       !· .TRUE. if dt is set by SER ("implicit ser")
      real(kind=RP)                          :: ser_dt  = -1.0_RP   !  Current pseudo time step
      real(kind=RP)                          :: ser_res = -1.0_RP   !  Residual norm of the current solution
      real(kind=RP), allocatable             :: ser_resRef(:)       !  Initial L2 residual of each equation (scaling)
      real(kind=RP)                          :: ser_dtMin, ser_dtMax, ser_exponent, ser_maxGrowth, ser_minGrowth, ser_rejectFactor
      integer                                :: ser_maxRejections
      logical                                :: LTS = .FALSE.       !· local time stepping ("implicit lts"): dt is a CFL number
      integer                                :: ser_jacEvery = 1    !  "ser jacobian every": Jacobian recomputed every n accepted steps (and after a rejection)
      logical                                :: LMP = .FALSE.       !· low-Mach preconditioning of the pseudo time derivative
      real(kind=RP)                          :: lmp_Mcut = -1.0_RP  !  cut-off Mach number (default: free-stream Mach)
      integer                                :: ser_stepsSinceJac = huge(1)
      real(kind=RP)                          :: lts_dcfl = 1.0_RP   !  diffusive/advective CFL ratio for the element time steps
      
      contains
         procedure :: construct => ConstructBDFIntegrator
         procedure :: destruct  => DestructBDFIntegrator
         procedure :: TakeStep  => TakeBDFStep
   end type BDFIntegrator_t
   
!
!  Module variables
!  ----------------
   
   logical       :: computeA = .TRUE.  ! Compute Jacobian? (only valid if it is meant to be computed according to the convergence)
   logical       :: Adaptive_dt = .TRUE.
   ! integer       :: bdf_order       ! BDF order specified by user
   integer       :: order           ! BDF order to be used
   integer       :: StepsTaken = 0

!
!  BDF coefficients for constant time-step
!  ---------------------------------------
   real(kind=RP), parameter :: BDFCoeff(6,5) = &
!                    a_1             a_2     a_3           a_4             a_5          a_6
         reshape( (/ 1.0_RP        , -1._RP, 0._RP       , 0._RP         , 0._RP      , 0._RP        ,  &   ! BDF1
                     1.5_RP        , -2._RP, 0.5_RP      , 0._RP         , 0._RP      , 0._RP        ,  &   ! BDF2
                     11._RP/6_RP   , -3._RP, 3._RP/2._RP , -1._RP/3._RP  , 0._RP      , 0._RP        ,  &   ! BDF3
                     25._RP/12_RP  , -4._RP, 3._RP       , -4._RP/3._RP  , 1._RP/4._RP, 0._RP        ,  &   ! BDF4
                     137._RP/60_RP , -5._RP, 5._RP       , -10._RP/3._RP , 5._RP/4._RP, -1._RP/5._RP /) &   ! BDF5
                                                                                                      , (/6,5/) )
   integer, parameter :: MAX_ORDER_CONS_DT = 5
   
!
!  Default parameters for Newton iterative procedure
!  -------------------------------------------------
   real(kind=RP), parameter   :: NEWTON_MIN_CONVRATE = 0.1_RP     ! Minimum convergence rate for Newton method... If newton loop convergence rate passes this value, inner_dt is decreased
   real(kind=RP), parameter   :: NEWTON_MAX_CONVRATE = 1.7_RP     ! Maximum convergence rate for Newton method... If newton loop convergence rate passes this value, inner_dt is increased
   real(kind=RP), parameter   :: NEWTON_TOL_DEFAULT  = 1.e-6_RP   ! Default convergence tolerance
   integer      , parameter   :: MAX_NEWTON_ITER = 30          ! If newton iter reaches this limit, this iteration is marked as  not converged 
   integer      , parameter   :: LIM_NEWTON_ITER = 12          ! If Newton converges but this limit is reached, jacobian matrix will be recomputed
   real(kind=RP), parameter   :: LINSOL_MAX_TOL  = 1.e-1_RP    ! Upper bound of the linear solver tolerance in the Newton loop
   real(kind=RP), parameter   :: SER_INEXACT_ACCEPT = 0.5_RP   ! SER: accept an unconverged linear solve if the residual drops below this ratio
   logical                    :: PRINT_NEWTON_INFO
!  "linsolver rel tol" (> 0): fixed relative tolerance of the linear solver in every Newton
!  iteration, instead of norm * LinSolTolFactor**newtonit (which mixes an absolute residual norm
!  with a relative tolerance and oversolves the linear systems as the steady residual decreases)
   real(kind=RP)              :: LinSolRelTol = -1.0_RP
!  Newton update limiting (physical realizability, Ceze & Fidkowski): the update is scaled with
!  alpha <= 1 so that the relative change of rho and rhoE is at most "newton update limit" at every
!  node (<= 0: off). lastAlpha is the last alpha (SER does not grow dt when alpha < 1).
   real(kind=RP)              :: UpdateLimit = -1.0_RP
   real(kind=RP)              :: lastAlpha   = 1.0_RP
   
contains
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!  
   subroutine ConstructBDFIntegrator(this,controlVariables,sem)
      implicit none
      !--------------------------------------------------------
      class(BDFIntegrator_t) , intent(inout) :: this
      type(FTValueDictionary), intent(in)    :: controlVariables
      type(DGSem)            , intent(in)    :: sem
      !--------------------------------------------------------
      integer :: DimPrb, globalDimPrb
      character(len=LINE_LENGTH) :: simulationType
      !--------------------------------------------------------
      
!
!     Get general definitions
!     -----------------------

      Adaptive_dt = controlVariables % logicalValueForKey("implicit adaptive dt")
      this % JacByConv = controlVariables % LogicalValueForKey("jacobian by convergence")
      simulationType = controlVariables % StringValueForKey("simulation type",LINE_LENGTH)
      call toLower(simulationType)
      if (simulationType == 'time-accurate') then
         this % TimeAccurate = .TRUE.
      else
         this % TimeAccurate = .FALSE.
      end if
      
      if (controlVariables % containsKey("newton max iter")) then
         this % MaxNewtonIter = controlVariables % integerValueForKey("newton max iter")
      else
         this % MaxNewtonIter = MAX_NEWTON_ITER
      end if
      
      if (controlVariables % containsKey("linsolver max iter")) then
         this % maxLinSolIter = controlVariables % integerValueForKey("linsolver max iter")
      else
         this % maxLinSolIter = 500
      end if

      if (controlVariables % containsKey("newton first norm")) then
         this % firstNorm = controlVariables % doublePrecisionValueForKey("newton first norm")
      else
         this % firstNorm = 2.d-1
      end if

      if (controlVariables % containsKey("newton factor")) then
         this % NewtonFactor = controlVariables % doublePrecisionValueForKey("newton factor")
      else
         this % NewtonFactor = 1e-3_RP
      end if

      LinSolRelTol = -1.0_RP
      if (controlVariables % containsKey("linsolver rel tol")) then
         LinSolRelTol = controlVariables % doublePrecisionValueForKey("linsolver rel tol")
      end if
      UpdateLimit = -1.0_RP
      if ( controlVariables % containsKey("newton update limit") ) then
         UpdateLimit = controlVariables % doublePrecisionValueForKey("newton update limit")
      end if

      if (controlVariables % containsKey("linsolver tol factor")) then
         this % LinSolTolFactor = controlVariables % doublePrecisionValueForKey("linsolver tol factor")
      else
         this % LinSolTolFactor = 0.5_RP
      end if

      PRINT_NEWTON_INFO = controlVariables % logicalValueForKey("print newton info") .and. MPI_Process % isRoot

      if (controlVariables % containsKey("newton tolerance")) then
         this % UserNewtonTol = .TRUE.
         this % NewtonTol = controlVariables % doublePrecisionValueForKey("newton tolerance")
      else
         this % UserNewtonTol = .FALSE.
         this % NewtonTol = NEWTON_TOL_DEFAULT
      end if
      
      this % StepsForJac = controlVariables % integerValueForKey("compute jacobian every")
!
!     Switched evolution relaxation (steady state only)
!     -------------------------------------------------
!        dt_{n+1} = dt_n * min( max growth, (R_n / R_{n+1})**exponent ), clipped to [dt min, dt max].
!        A step is rejected (the solution is restored and dt halved) if the linear solver does not
!        converge, the update is not finite, or the residual grows more than "ser reject factor".
!        If the residual did not grow, dt grows at least by "ser min growth" (default 1: pure SER),
!        so that dt recovers after a cut even if the residual decreases slowly.
!        R is the RMS over the equations of the L2 norm of each equation's residual, scaled with
!        its value at the first step. The initial dt is "dt".
      this % SER = controlVariables % logicalValueForKey("implicit ser")
      if (this % SER) then
         if (this % TimeAccurate) error stop ':: "implicit ser" is only valid for steady-state simulations'
         if (Adaptive_dt)         error stop ':: "implicit ser" and "implicit adaptive dt" cannot be used together'
         if (.not. controlVariables % containsKey("dt")) error stop ':: "implicit ser" needs the initial "dt"'
         this % ser_dtMin         = controlVariables % getValueOrDefault("ser dt min", 1.0e-3_RP * controlVariables % doublePrecisionValueForKey("dt"))
         this % ser_dtMax         = controlVariables % getValueOrDefault("ser dt max", huge(1.0_RP))
         this % ser_exponent      = controlVariables % getValueOrDefault("ser exponent", 1.0_RP)
         this % ser_maxGrowth     = controlVariables % getValueOrDefault("ser max growth", 2.0_RP)
         this % ser_minGrowth     = controlVariables % getValueOrDefault("ser min growth", 1.0_RP)
         this % ser_rejectFactor  = controlVariables % getValueOrDefault("ser reject factor", 2.0_RP)
         this % ser_maxRejections = controlVariables % getValueOrDefault("ser max rejections", 10)
!
!        Local time stepping: element pseudo time step = dt * (max. explicit dt of the element at
!        CFL 1, with "lts dcfl ratio" times that CFL for the viscous limit). dt is then a CFL number.
         this % LTS = controlVariables % getValueOrDefault("implicit lts", .FALSE.)
         this % ser_jacEvery = controlVariables % getValueOrDefault("ser jacobian every", 1)
         this % LMP = controlVariables % getValueOrDefault("pseudo-time preconditioning", .FALSE.)
         this % lmp_Mcut = controlVariables % getValueOrDefault("lmp mach cut", -1.0_RP)
         this % lts_dcfl = controlVariables % getValueOrDefault("lts dcfl ratio", 1.0_RP)
      end if
!
!     Setup linear solver
!     -------------------
      DimPrb = sem % NDOF * NCONS
      globalDimPrb = sem % totalNDOF * NCONS
      
      select case ( trim(controlVariables % StringValueForKey("linear solver",LINE_LENGTH)) )
         case('petsc')
            allocate (PetscKspLinearSolver_t :: this % linsolver)
         case('pardiso')
            allocate (MKLPardisoSolver_t     :: this % linsolver)
         case('matrix-free smooth')
            allocate (MatFreeSmooth_t        :: this % linsolver)
         case('matrix-free gmres')
            allocate (MatFreeGMRES_t         :: this % linsolver)
         case('smooth')
            allocate (IterativeSolver_t      :: this % linsolver)
         case('multigrid')
            allocate (LinearMultigridSolver_t      :: this % linsolver)
         case('static-condensation')
            allocate (StaticCondSolver_t     :: this % linsolver)
         case default
            write(STD_OUT,*) "Keyword 'linear solver' missing... Using PETSc as default"
            allocate (PetscKspLinearSolver_t :: this % linsolver)
      end select
      
      call this % linsolver % construct (DimPrb,globalDimPrb,NCONS,controlVariables,sem,BDF_MatrixShift)             !Constructs linear solver 
      
!
!     Setup BDF methods
!     -----------------
      call BDF_SetOrder( controlVariables % integerValueForKey("bdf order") )
      
      ! Check that the BDF order is consistent
      if (this % SER .and. bdf_order /= 1) error stop ':: "implicit ser" needs "bdf order" = 1'
      if (bdf_order > 1) then
         if ( (.not. controlVariables % containsKey("dt") ) .or. Adaptive_dt) then
            error stop ':: "bdf order">1 is only valid with fixed time-step sizes'
         end if
      end if
      
!     Create Stopwatch for solving
!     ----------------------------
      call Stopwatch % CreateNewEvent("BDF Newton-Solve")
      
   end subroutine ConstructBDFIntegrator
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!   
   subroutine DestructBDFIntegrator(this)
      implicit none
      !--------------------------------------------------------
      class(BDFIntegrator_t), intent(inout) :: this
      !--------------------------------------------------------
      
      call this % linsolver % destroy
      deallocate (this % linsolver)
      
   end subroutine DestructBDFIntegrator
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!   
   subroutine TakeBDFStep (this, sem, t , dt, ComputeTimeDerivative)
      implicit none
      !----------------------------------------------------------------------
      class(BDFIntegrator_t), intent(inout) :: this
      type(DGSem),                  INTENT(inout)           :: sem                  !<>DGSem class with solution storage 
      real(kind=RP),                INTENT(in)              :: t                    !< Time at the beginning of time step
      real(kind=RP),                INTENT(in)              :: dt                   !< Initial (outer) time step (the subroutine can use a smaller one depending on convergence)
      procedure(ComputeTimeDerivative_f)                            :: ComputeTimeDerivative
      !----------------------------------------------------------------------
      
      real(kind=RP) :: time               ! Time at the beginning of each inner(!) time step
      integer                                               :: k, newtonit
      
      real(kind=RP)                                         :: ConvRate
      logical                                               :: CONVERGED
      !----------------------------------------------------------------------
      
      if (this % SER) then
         call SER_TakeStep(this, sem, t, dt, ComputeTimeDerivative)
         return
      end if
      
      if ((.not. this % TimeAccurate) .and. (.not. this % UserNewtonTol)) then
         this % NewtonTol = sem % MaxResidual* this % NewtonFactor
      end if
      
      !**************************
      ! If the Jacobian must only be computed sometimes
      if (this % JacByConv) then
         if ( (.not. computeA) .and. (.not. AlmostEqual (this % inner_dt,dt) ) ) then
            call this % linsolver % ReSetOperatorDt(this % inner_dt)
         end if
      end if
      ! 
      !**************************
      
      this % inner_dt = dt            ! first inner_dt is the outer step dt 
      time = t
      
      call sem % mesh % storage % local2GlobalQ(sem % NDOF)
!
!     ********************
!     Sub-time-step solver
!     ********************
      do
         
!        Set previous solution for inner time-step
!        -----------------------------------------
         
         call BDF_SetPreviousSolution(sem % mesh % storage)
         
!        Perform Newton iterative procedure
!        ----------------------------------
         
         if (computeA) then
            this % StepsSinceJac = 0
         else
            this % StepsSinceJac = this % StepsSinceJac + 1
            if (this % StepsSinceJac == this % StepsForJac) then
               computeA = .TRUE.
               this % StepsSinceJac = 0
            end if
         end if
         call NewtonSolve(sem, time+this % inner_dt, this % inner_dt, this % linsolver, this % NewtonTol, this % MaxNewtonIter, this % maxLinSolIter, this % firstNorm, this % LinSolTolFactor, &
                          this % JacByConv,ConvRate, newtonit,CONVERGED, ComputeTimeDerivative)
         
!        Actions if Newton converged
!        ***************************
         if (CONVERGED) then
            time = time + this % inner_dt
            
!           Check convergence to know if the Jacobian must be computed
!           ----------------------------------------------------------
            if (this % JacByConv .and. (newtonit > LIM_NEWTON_ITER) ) then   !Recomputes jacobian Matrix if convergence rate is poor
               if (PRINT_NEWTON_INFO) then
                  write(STD_OUT,*) "Convergence rate is poor, Jacobian matrix will be computed in next iteration..."
               end if
               computeA = .TRUE.                                        
            end if
            
!           Check if the sub time-stepping is done
!           --------------------------------------
            if (ABS((time)-(t+dt)) < 10 * EPSILON(1._RP)) then       ! If outer t+dt is reached, the time integration is done
               exit                                            
            end if
            
!           Increase dt if good convergence in previous step
!           ------------------------------------------------
            if (Adaptive_dt .and. ConvRate > NEWTON_MAX_CONVRATE) then
               this % inner_dt = this % inner_dt * 2.0_RP
               if (this % JacByConv)  call this % linsolver % ReSetOperatorDt(this % inner_dt)    ! Resets the operator with the new dt
               
               if (PRINT_NEWTON_INFO) write(*,*) "Increasing  dt  = ", this % inner_dt
            end if
            
!           Adjust dt to prevent sub time-stepping to be be greater than outer Dt 
!           ---------------------------------------------------------------------
            if ( time+this % inner_dt > t + dt) then  ! Adjusts inner dt to achieve exact outer Dt in the last substep
               this % inner_dt = t + dt - time
               if (this % JacByConv)  call this % linsolver % ReSetOperatorDt(this % inner_dt)    ! Resets the operator with the new dt
               
               if (PRINT_NEWTON_INFO) write(*,*) "Adjusting dt = ", this % inner_dt
            end if
         
!        Actions if Newton did not converge
!        **********************************
         else
            
!           Reduce dt is allowed
!           --------------------
            if (Adaptive_dt) then
               this % inner_dt = this % inner_dt / 2._RP
               if (this % JacByConv)  call this % linsolver % ReSetOperatorDt(this % inner_dt)    ! Resets the operator with the new dt
               
               sem % mesh % storage % Q = sem % mesh % storage % PrevQ(:, sem % mesh % storage % prevSol_index(1))  ! restores Q in sem to begin a new newton iteration
                 
               if (PRINT_NEWTON_INFO) write(*,*) "Newton loop did not converge, trying a smaller dt = ", this % inner_dt
               
!           Warn if dt cannot be changed
!           ----------------------------
            else
               if (this % TimeAccurate) then
                  error stop 'Newton loop did not converge. Consider using a smaller dt or "implicit adaptive dt = .TRUE."'
               else
                  if (MPI_Process % isRoot) write(STD_OUT,*) 'WARNING: Newton loop did not converge.'
                  exit
               end if
            end if
         end if
      
      end do
 
      if (PRINT_NEWTON_INFO) write(*,'(A10,f5.2)') "ConvRate: ", ConvRate
      
      !**************************
      ! for computing sometimes
      if (this % JacByConv .AND. ConvRate <0.65_RP ) then
         computeA = .TRUE.
      end if
      ! for computing sometimes
      !**************************
      
!~       if (MAXVAL(maxResidual) > sem % maxResidual) computeA = .TRUE.
      
      call sem % mesh % storage % global2LocalQ
      call sem % mesh % storage % global2LocalQdot
      
   end subroutine TakeBDFStep
!
!/////////////////////////////////////////////////////////////////////////////////////////////////
!
!  ----------------------------------------------------------------------------------
!  Pseudo-transient step with switched evolution relaxation (SER) and step rejection.
!  The outer dt is only used as the initial pseudo time step.
!  ----------------------------------------------------------------------------------
   subroutine SER_TakeStep(this, sem, t, dt, ComputeTimeDerivative)
      implicit none
      !----------------------------------------------------------------------
      class(BDFIntegrator_t), intent(inout) :: this
      type(DGSem),            intent(inout) :: sem
      real(kind=RP),          intent(in)    :: t
      real(kind=RP),          intent(in)    :: dt
      procedure(ComputeTimeDerivative_f)    :: ComputeTimeDerivative
      !----------------------------------------------------------------------
      integer                    :: attempt, newtonit
      real(kind=RP)              :: ConvRate, res_new, xnorm, factor
      logical                    :: CONVERGED, accepted, jacThisStep
      character(len=LINE_LENGTH) :: reason
      !----------------------------------------------------------------------

      if (this % ser_dt <= 0.0_RP) this % ser_dt = dt

      if (.not. this % UserNewtonTol) this % NewtonTol = sem % MaxResidual * this % NewtonFactor

      call sem % mesh % storage % local2GlobalQ(sem % NDOF)
      if (this % ser_res < 0.0_RP) this % ser_res = SER_ResidualNorm(this, sem, t, ComputeTimeDerivative)

      if (this % LTS) call LTS_SetWeights(this, sem)
      if (this % LMP) call LMP_Set(this, sem)

      do attempt = 1, this % ser_maxRejections + 1

         lastAlpha = 1.0_RP
         call BDF_SetPreviousSolution(sem % mesh % storage, NotANewStep = (attempt > 1))
!        Jacobian lagging: keep the Jacobian of a previous step (only the shift changes) except
!        every ser_jacEvery steps, after a rejection, and with local time stepping (new weights)
!        (a rejected step restarts from the same state: its Jacobian is reused if it was computed
!        in the first attempt; with "ser jacobian every" = 1 this saves one Jacobian per rejection)
         if (attempt == 1) then
            computeA = (this % ser_stepsSinceJac >= this % ser_jacEvery - 1) .or. this % LTS
            jacThisStep = computeA
         else
            computeA = .not. jacThisStep
            jacThisStep = .TRUE.
         end if
         if (computeA) then
            this % ser_stepsSinceJac = 0
         else if (attempt == 1) then
            this % ser_stepsSinceJac = this % ser_stepsSinceJac + 1
         end if
         call NewtonSolve(sem, t + this % ser_dt, this % ser_dt, this % linsolver, this % NewtonTol, this % MaxNewtonIter, &
                          this % maxLinSolIter, this % firstNorm, this % LinSolTolFactor, this % JacByConv, ConvRate, newtonit, &
                          CONVERGED, ComputeTimeDerivative)

         xnorm   = this % linsolver % Getxnorm('infinity')
         res_new = SER_ResidualNorm(this, sem, t + this % ser_dt, ComputeTimeDerivative)

         accepted = .TRUE.
         if ( (.not. this % linsolver % converged) .and. &
              .not. (ieee_is_finite(res_new) .and. res_new <= SER_INEXACT_ACCEPT * this % ser_res) ) then
!           An unconverged linear solve is still an inexact Newton step: keep it if it reduced the residual
!           (near round-off the relative tolerance min(0.5 |F|, 0.1) cannot be met and every step would be rejected)
            accepted = .FALSE. ; reason = 'linear solver did not converge'
         else if ( ieee_is_nan(xnorm) .or. (.not. ieee_is_finite(xnorm)) ) then
            accepted = .FALSE. ; reason = 'non-finite update'
         else if ( ieee_is_nan(res_new) .or. (.not. ieee_is_finite(res_new)) ) then
            accepted = .FALSE. ; reason = 'non-finite residual'
         else if (res_new > this % ser_rejectFactor * this % ser_res) then
            accepted = .FALSE. ; reason = 'residual increased'
         end if
         if (accepted) exit

         if ( (attempt > this % ser_maxRejections) .or. (this % ser_dt <= this % ser_dtMin) ) then
            if (MPI_Process % isRoot) write(STD_OUT,'(A,ES10.3,3A)') ' SER WARNING: step accepted at dt = ', this % ser_dt, &
                                                                     ' although ', trim(reason), ' (dt min or max rejections reached)'
            exit
         end if

         sem % mesh % storage % Q = sem % mesh % storage % PrevQ(:, sem % mesh % storage % prevSol_index(1))
         if (MPI_Process % isRoot) write(STD_OUT,'(3A,ES10.3,A,ES10.3)') ' SER: step rejected (', trim(reason), &
                                                                        '), residual ratio ', res_new / this % ser_res, &
                                                                        '. New dt = ', max(0.5_RP * this % ser_dt, this % ser_dtMin)
         this % ser_dt = max(0.5_RP * this % ser_dt, this % ser_dtMin)
      end do

      if (accepted) then
         factor = min( this % ser_maxGrowth, (this % ser_res / res_new) ** this % ser_exponent )
         if (res_new <= this % ser_res) factor = max(factor, this % ser_minGrowth)
         if (lastAlpha < 1.0_RP) factor = min(factor, max(lastAlpha, 0.5_RP))   ! limited update: do not grow
      else
         factor = 1.0_RP
      end if
      factor = max(factor, 0.1_RP)
      if (MPI_Process % isRoot) write(STD_OUT,'(A,ES10.3,A,ES10.3,A,ES10.3)') ' SER: step dt = ', this % ser_dt, &
                                                                             ', residual = ', res_new, ', next dt = ', &
                                                                             min( max(this % ser_dt * factor, this % ser_dtMin), this % ser_dtMax)
      this % ser_dt  = min( max(this % ser_dt * factor, this % ser_dtMin), this % ser_dtMax)
      this % ser_res = res_new

      call sem % mesh % storage % global2LocalQ
      call sem % mesh % storage % global2LocalQdot

   end subroutine SER_TakeStep
!
!/////////////////////////////////////////////////////////////////////////////////////////////////
!
!  SER residual norm: RMS over the equations of the L2 norm of each equation's residual, scaled with
!  its first value (floored at 1e-6 times the largest one, so that residuals that are zero up to
!  round-off, e.g. the spanwise momentum in 2D, do not drive dt). It leaves Qdot of the solution in
!  the local and global storage.
   subroutine LTS_SetWeights(this, sem)
!     Element weights of the local pseudo time step (see "implicit lts"), from the current solution
      implicit none
      class(BDFIntegrator_t), intent(inout) :: this
      type(DGSem),            intent(inout) :: sem
      real(kind=RP), allocatable :: dtVec(:)
      real(kind=RP)              :: dtmin
      integer                    :: eID, first, n
      allocate(dtVec(size(sem % mesh % elements)))
      call sem % mesh % storage % global2LocalQ
      call MaxTimeStep(self=sem, cfl=1.0_RP, dcfl=this % lts_dcfl, MaxDt=dtmin, MaxDtVec=dtVec)
      if (.not. allocated(LTS_invwElem)) allocate(LTS_invwElem(size(dtVec)))
      if (.not. allocated(LTS_invw))     allocate(LTS_invw(NCONS * sem % NDOF))
      LTS_invwElem = 1.0_RP / dtVec
      first = 1
      do eID = 1, size(sem % mesh % elements)
         n = NCONS * sem % mesh % elements(eID) % storage % NDOF
         LTS_invw(first:first+n-1) = LTS_invwElem(eID)
         first = first + n
      end do
   end subroutine LTS_SetWeights
!
   subroutine LMP_Set(this, sem)
!     Low-Mach (Turkel) preconditioning of the pseudo time derivative, from the current solution:
!     M_n = I + (1/eps - 1) a b^T, eps = min(1, max(M_loc^2, Mcut^2)), a = [1,u,v,w,H,theta]/c^2,
!     b = dp/dQ = (gamma-1) [|u|^2/2, -u, -v, -w, 1, 0]. Only the pseudo-time path changes.
      implicit none
      class(BDFIntegrator_t), intent(inout) :: this
      type(DGSem),            intent(inout) :: sem
#if defined(SPALARTALMARAS)
      integer       :: n, i0, nn
      real(kind=RP) :: Q(NCONS), rho, u(3), q2, p, c2, H, eps, Mcut, gm1
      nn = sem % NDOF
      if (.not. allocated(LMP_c)) allocate(LMP_a(NCONS*nn), LMP_b(NCONS*nn), LMP_c(nn))
      Mcut = this % lmp_Mcut ; if (Mcut <= 0.0_RP) Mcut = dimensionless % Mach
      gm1  = thermodynamics % gamma - 1.0_RP
      do n = 1, nn
         i0  = (n-1) * NCONS
         Q   = sem % mesh % storage % Q(i0+1:i0+NCONS)
         rho = Q(IRHO) ; u = Q(IRHOU:IRHOW) / rho ; q2 = sum(u**2)
         p   = gm1 * (Q(IRHOE) - 0.5_RP * rho * q2)
         c2  = thermodynamics % gamma * p / rho
         H   = (Q(IRHOE) + p) / rho
         eps = min(1.0_RP, max(q2 / c2, Mcut**2))
         LMP_c(n) = 1.0_RP / eps - 1.0_RP
         LMP_a(i0+1:i0+NCONS) = [1.0_RP, u(1), u(2), u(3), H, Q(IRHOTHETA)/rho] / c2
         LMP_b(i0+1:i0+NCONS) = gm1 * [0.5_RP*q2, -u(1), -u(2), -u(3), 1.0_RP, 0.0_RP]
      end do
#else
      error stop '"pseudo-time preconditioning" is only implemented for NSSA'
#endif
   end subroutine LMP_Set
!
   function SER_ResidualNorm(this, sem, t, ComputeTimeDerivative) result(res)
      implicit none
      !----------------------------------------------------------------------
      class(BDFIntegrator_t), intent(inout) :: this
      type(DGSem),            intent(inout) :: sem
      real(kind=RP),          intent(in)    :: t
      procedure(ComputeTimeDerivative_f)    :: ComputeTimeDerivative
      real(kind=RP)                         :: res
      !----------------------------------------------------------------------
      integer       :: i, ierr
      real(kind=RP) :: locSq(NCONS), globSq(NCONS)
      !----------------------------------------------------------------------

      call sem % mesh % storage % global2LocalQ
      call ComputeTimeDerivative( sem % mesh, sem % particles, t, CTD_IGNORE_MODE)
      call sem % mesh % storage % local2GlobalQdot(sem % NDOF)

      locSq = 0.0_RP
      do i = 1, NCONS * sem % NDOF
         locSq(mod(i-1, NCONS) + 1) = locSq(mod(i-1, NCONS) + 1) + sem % mesh % storage % Qdot(i) ** 2
      end do
      globSq = locSq
#ifdef _HAS_MPI_
      if (MPI_Process % doMPIAction) then
         call mpi_allreduce(locSq, globSq, NCONS, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, ierr)
      end if
#endif
      globSq = sqrt(globSq)

      if (.not. allocated(this % ser_resRef)) then
         allocate(this % ser_resRef(NCONS))
         this % ser_resRef = max(globSq, 1.0e-6_RP * maxval(globSq), tiny(1.0_RP))
      end if

      res = sqrt( sum( (globSq / this % ser_resRef) ** 2 ) / NCONS )

   end function SER_ResidualNorm
!
!/////////////////////////////////////////////////////////////////////////////////////////////////
!
!  -------------------------------------------------------------
!  Routine for performing a nonlinear Newton iterative procedure
!  -> This can be taken out of the BDFTimeIntegrator if needed
!        (but careful with Adaptive_dt and the Newton vars)
!  -------------------------------------------------------------
   subroutine NewtonSolve(sem, t, dt, linsolver, NEWTON_TOLERANCE, MaxNewtonIter, maxLinSolIter, firstNorm, LinSolTolFactor, JacByConv,ConvRate, niter,CONVERGED, ComputeTimeDerivative)
      implicit none
      !----------------------------------------------------------------------
      type(DGSem),                  intent(inout)           :: sem
      real(kind=RP),                intent(in)              :: t
      real(kind=RP),                intent(in)              :: dt              !< Inner dt
      class(GenericLinSolver_t),    intent(inout)           :: linsolver       !Linear operator is calculate outside this subroutine
      real(kind=RP),                intent(in)              :: NEWTON_TOLERANCE
      integer,                      intent(in)              :: MaxNewtonIter
      integer,                      intent(in)              :: maxLinSolIter
      real(kind=RP),                intent(in)              :: firstNorm
      real(kind=RP),                intent(in)              :: LinSolTolFactor
      logical,                      intent(in)              :: JacByConv         !< Must the Jacobian be computed for bad convergence? if .false., the Jacobian is computed at the beginning of every newton it
      real(kind=RP),                intent(out)             :: ConvRate
      integer,                      intent(out)             :: niter
      logical,                      intent(out)             :: CONVERGED   
      procedure(ComputeTimeDerivative_f)                    :: ComputeTimeDerivative
      !----------------------------------------------------------------------           
      integer              :: newtonit
      real(kind=RP)        :: norm, norm_old, rel_tol
      real(kind=RP)        :: linsolver_tol
      logical      , save  :: isfirst = .TRUE.
      real(kind=RP), save  :: norm1
      !----------------------------------------------------------------------
      
!
!     Initializations
!     ---------------
      
      if (isfirst) then
         norm = firstNorm  ! A value to define the initial linsolver_tol
         isfirst = .FALSE.
      else
         norm = norm1
      end if

      norm_old = -1.0_RP  !Must be initialized to -1 to avoid bad things in the first newton iter
      ConvRate = 1.0_RP
   
      if (PRINT_NEWTON_INFO) then
         write(*, "(A9,1X,A18,1X,A18,1X,A15,1X,A12,1X,A18)") "Newton it", "Newton abs_err", "Newton rel_err", "LinSolverErr", "# ksp iter", "Iter wall time (s)"
      end if
!
!     Newton loop
!     -----------
      DO newtonit = 1, MaxNewtonIter
         
         linsolver_tol = norm * ( LinSolTolFactor**(newtonit) )   ! Use another expression? 0.25?                   ! Nastase approach ("High-order discontinuous Galerkin methods using an hp-multigrid approach")
         linsolver_tol = min(linsolver_tol, LINSOL_MAX_TOL)       ! Iterative solvers use it as a relative tolerance: always reduce the residual
         if ( LinSolRelTol > 0.0_RP ) linsolver_tol = LinSolRelTol
         ! linsolver_tol = 1e-12
         
         call ComputeRHS(sem, t, dt, linsolver, ComputeTimeDerivative )               ! Computes b (RHS) and stores it into linsolver
         
         call Stopwatch % Start("BDF Newton-Solve")
         call linsolver%solve( nEqn=NCONS, nGradEqn=NGRAD, tol = linsolver_tol, maxiter=maxLinSolIter, time= t, dt=dt, &
                              ComputeTimeDerivative = ComputeTimeDerivative, computeA = computeA)        ! Solve (J-I/dt)·x = (Q_r- U_n)/dt - Qdot_r
         call Stopwatch % Pause("BDF Newton-Solve")

         ! print *, " Solver time: ", Stopwatch % lastelapsedtime("BDF Newton-Solve")
         ! error stop "DONE"
         
         if (.NOT. linsolver%converged) then
            if (Adaptive_dt) then                           ! If linsolver did not converge, return converged=false
               converged = .FALSE.
               return
            else if (PRINT_NEWTON_INFO) then
               write(STD_OUT,'(A)') ' WARNING: linear solver did not converge. Using the inexact Newton update.'
            end if
         end if
         
         norm = linsolver%Getxnorm('infinity')
         
!        Never apply a non-finite update
!        -------------------------------
         if ( ieee_is_nan(norm) .or. (.not. ieee_is_finite(norm)) ) then
            if (PRINT_NEWTON_INFO) write(STD_OUT,'(A)') ' WARNING: non-finite Newton update. The update is not applied.'
            niter = newtonit
            converged = .FALSE.
            return
         end if
         
         if (UpdateLimit > 0.0_RP) then
            call UpdateNewtonSol_Limited(sem, linsolver, UpdateLimit, lastAlpha)
         else
            call UpdateNewtonSol(sem, linsolver)                    ! Q_r+1 = Q_r + x
         end if
         
!        Sometimes, iterative methods take 0 iterations because of a high initial linsolver_tol
!        -> In such cases, here norm = 0 even though that's not true. As a workaround we take the residual norm
!        ------------------------------------------------------------------------------------------------------
         if ( AlmostEqual(norm,0._RP) ) then
            norm = linsolver%Getrnorm()
         end if
         
         if (norm_old > 0._RP) then
            ConvRate = ConvRate + (LOG10(norm_old/norm)-ConvRate)/newtonit 
         end if
         norm_old = norm
         niter = newtonit
         if (newtonit == 1) then
            norm1 = norm
            rel_tol = norm1 * NEWTON_TOLERANCE
         end if
         if (PRINT_NEWTON_INFO) then
            write(*, "(I9,1X,ES18.3,1X,ES18.3,1X,ES15.3,1X,I12,1X,F18.5)")newtonit, norm, norm/norm1, linsolver%Getrnorm(),&
                                                      linsolver%niter, Stopwatch % lastElapsedTime("BDF Newton-Solve")
         end if
         
         if (ConvRate < NEWTON_MIN_CONVRATE .OR. newtonit == MaxNewtonIter) then
            if (PRINT_NEWTON_INFO) write(STD_OUT,*) 'ConvRate: ', ConvRate
            converged = .FALSE.
            return
         end if
        
         if (norm < max(rel_tol,NEWTON_TOLERANCE)) then ! Careful: this may not be appropriate for unsteady simulations
            converged = .TRUE. 
            return
         end if
         
      end do
   
   end subroutine NewtonSolve
!  
!/////////////////////////////////////////////////////////////////////////////////////////////////
!
   subroutine ComputeRHS(sem, t, dt, linsolver, ComputeTimeDerivative )
      implicit none
      !----------------------------------------------------------------
      type(DGSem),                intent(inout)    :: sem
      real(kind=RP),              intent(in)       :: t
      real(kind=RP),              intent(in)       :: dt
      class(GenericLinSolver_t),  intent (inout)   :: linsolver
      procedure(ComputeTimeDerivative_f)                   :: ComputeTimeDerivative
      !----------------------------------------------------------------
      real(kind=RP)                                :: value
      real(kind=RP)  :: RHS(NCONS*sem % NDOF)
      !----------------------------------------------------------------
      
      call sem % mesh % storage % global2LocalQ
      call ComputeTimeDerivative( sem % mesh, sem % particles, t, CTD_IGNORE_MODE)
      call sem % mesh % storage % local2GlobalQdot(sem % NDOF)
      
      RHS = BDF_GetRHS(sem % mesh % storage, dt)
      
      call linsolver % SetRHS(RHS)
      
      call linsolver % AssemblyRHS     ! b must be assembled before using
   end subroutine ComputeRHS
!  
!/////////////////////////////////////////////////////////////////////////////////////////////////
!  
   subroutine UpdateNewtonSol_Limited(sem, linsolver, limit, alpha)
!     Q = Q + alpha x, alpha = min(1, limit / max relative change of rho and rhoE)
      type(DGSem),                     intent(inout)    :: sem
      class(GenericLinSolver_t),       intent(inout)    :: linsolver
      real(kind=RP),                   intent(in)       :: limit
      real(kind=RP),                   intent(out)      :: alpha
      real(kind=RP), allocatable :: x(:)
      real(kind=RP)              :: rmax, glob
      integer                    :: i, n, ierr
      x = linsolver % GetX()
      n = size(x) / NCONS
      rmax = 0.0_RP
#if defined(NAVIERSTOKES)
      do i = 0, n-1
         rmax = max(rmax, abs(x(i*NCONS+IRHO )) / abs(sem % mesh % storage % Q(i*NCONS+IRHO )), &
                          abs(x(i*NCONS+IRHOE)) / abs(sem % mesh % storage % Q(i*NCONS+IRHOE)))
      end do
#endif
      glob = rmax
#ifdef _HAS_MPI_
      if (MPI_Process % doMPIAction) call mpi_allreduce(rmax, glob, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD, ierr)
#endif
      alpha = 1.0_RP
      if (glob > limit) alpha = limit / glob
      if ( (alpha < 1.0_RP) .and. MPI_Process % isRoot ) write(STD_OUT,'(A,ES10.3)') ' Newton update limited, alpha = ', alpha
      sem % mesh % storage % Q = sem % mesh % storage % Q + alpha * x
   end subroutine UpdateNewtonSol_Limited
!
   subroutine UpdateNewtonSol(sem, linsolver)

      type(DGSem),                     intent(inout)    :: sem
      class(GenericLinSolver_t),       intent(inout)    :: linsolver
      
      sem % mesh % storage % Q = sem % mesh % storage % Q  + linsolver % GetX()
      
   end subroutine UpdateNewtonSol
!
!////////////////////////////////////////////////////////////////////////////////////////////
!  TODO: Move from here....
   subroutine WriteEigenFiles(Mat,sem,FileName)
      IMPLICIT NONE
!
!     -----------------------------------------------------------
!     Writes files for performing eigenvalue analysis using TAUev
!        This only works for isotropic order meshes.........................TODO: Change that
!     -----------------------------------------------------------
!
      type(csrMat_t)    :: Mat      !< Jacobian matrix
      type(DGSem)       :: sem      !< DGSem class containing mesh
      character(len=*)  :: FileName !< ...
!     -----------------------------------------------------------
      integer           :: fd
!     -----------------------------------------------------------
      
      ! .frm file
      OPEN(newunit=fd, file=TRIM(FileName)//'.frm', action='write')
         write(fd,*)
         write(fd,*) SIZE(Mat % Values), SIZE(Mat % Rows)-1, 1, NCONS, 1
         write(fd,*) sem % mesh % elements(1) % Nxyz(1), SIZE(sem % mesh % elements)
      CLOSE (fd)
      
      ! .amg file
      call Mat % Visualize(TRIM(FileName)//'.amg',FirstRow=.FALSE.)
      
      ! .coo file
      call sem % mesh % WriteCoordFile(NCONS, TRIM(FileName)//'.coo')
      
      
   end subroutine WriteEigenFiles
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
   subroutine BDF_SetOrder(order)
      implicit none
      !------------------------------------------------------
      integer, intent(in) :: order
      !------------------------------------------------------
      
      if (order > MAX_ORDER_CONS_DT) then
         write(STD_OUT,*) 'WARNING :: Maximum BDF order for constant time-step is 5. Using 1 by default.'
         bdf_order = 1
      else
         bdf_order = order
      end if
      
   end subroutine BDF_SetOrder
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
   subroutine BDF_SetPreviousSolution(storage,NotANewStep)
      implicit none
      !------------------------------------------------------
      type(SolutionStorage_t), intent(inout) :: storage
      logical, optional :: NotANewStep
      !------------------------------------------------------
      integer :: i      ! Counter
      !------------------------------------------------------
      
      if (present(NotANewStep)) then
         if (.not. NotANewStep) StepsTaken = StepsTaken + 1
      else
         StepsTaken = StepsTaken + 1
      end if
      
      order = min(StepsTaken, bdf_order)
      
      call storage % SetGlobalPrevQ(storage % Q)
   end subroutine BDF_SetPreviousSolution
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
   function BDF_MatrixShift(dt) result(Ashift)
      implicit none
      !------------------------------------------------------
      real(kind=RP), intent(in) :: dt
      real(kind=RP)             :: Ashift
      !------------------------------------------------------
      
      Ashift = -BDFCoeff(1,order)/dt
      
   end function BDF_MatrixShift
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
   function BDF_GetRHS(storage,dt) result(RHS)
      implicit none
      !------------------------------------------------------
      type(SolutionStorage_t), intent(in) :: storage
      real(kind=RP)          , intent(in) :: dt
      real(kind=RP)                       :: RHS(size(storage % Q))
      !------------------------------------------------------
      integer :: k
      real(kind=RP) :: invdt
      !------------------------------------------------------
      
      invdt = 1._RP/dt
      
      RHS = storage % Q * BDFCoeff(1,order)*invdt
      
      do k=1, order
         RHS = RHS + BDFCoeff(k+1,order) * storage % PrevQ(:,storage % prevSol_index(k)) * invdt
      end do
      if (allocated(LTS_invw)) RHS = RHS * LTS_invw     ! local time stepping
      RHS = RHS - storage % Qdot
      
   end function BDF_GetRHS
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
   subroutine BDFInitialiseQ(mesh)
      implicit none
!-----Arguments-----------------------------------------------------------
      type(HexMesh)                                        :: mesh
!-----Local-Variables-----------------------------------------------------
      integer :: i, id
!-------------------------------------------------------------------------
      
      do i = 1, bdf_order
!$omp parallel do schedule(runtime)
         do id = 1, SIZE( mesh % elements )
            mesh % elements(id) % storage % prevQ(i) % Q = mesh % elements(id) % storage % Q
         end do ! id
!$omp end parallel do
      end do
      
   end subroutine BDFInitialiseQ
!
!///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
!
END MODULE BDFTimeIntegrator