#include "Includes.h"
module RiemannSolvers_NSKeywordsModule

     integer,                       parameter :: KEYWORD_LENGTH           = 132
     character(len=KEYWORD_LENGTH), parameter :: RIEMANN_SOLVER_NAME_KEY  = "riemann solver"
     character(len=KEYWORD_LENGTH), parameter :: LAMBDA_STABILIZATION_KEY = "lambda stabilization"
     character(len=KEYWORD_LENGTH), parameter :: AVG_NAME_KEY             = "averaging"
     character(len=KEYWORD_LENGTH), parameter :: AVG_SERIES_ORDER_KEY     = "averaging series order"
!
!    --------------------------
!    Riemann solver definitions
!    --------------------------
     character(len=KEYWORD_LENGTH), parameter :: RIEMANN_CENTRAL_NAME    = "central"
     character(len=KEYWORD_LENGTH), parameter :: RIEMANN_ROE_NAME        = "roe"
     character(len=KEYWORD_LENGTH), parameter :: RIEMANN_RUSANOV_NAME    = "rusanov"
     character(len=KEYWORD_LENGTH), parameter :: RIEMANN_LXF_NAME        = "lax-friedrichs"
     character(len=KEYWORD_LENGTH), parameter :: RIEMANN_STDROE_NAME     = "standard roe"
     character(len=KEYWORD_LENGTH), parameter :: RIEMANN_ROEPIKE_NAME    = "roe-pike"
     character(len=KEYWORD_LENGTH), parameter :: RIEMANN_LOWDISSROE_NAME = "low dissipation roe"
     character(len=KEYWORD_LENGTH), parameter :: RIEMANN_MATRIXDISS_NAME = "matrix dissipation"
     character(len=KEYWORD_LENGTH), parameter :: RIEMANN_VISCOUSNS_NAME  = "viscous ns"
     character(len=KEYWORD_LENGTH), parameter :: RIEMANN_UDISS_NAME      = "u-diss"

     enum, bind(C)
        enumerator :: RIEMANN_ROE = 1, RIEMANN_LXF, RIEMANN_RUSANOV
        enumerator :: RIEMANN_STDROE, RIEMANN_CENTRAL, RIEMANN_ROEPIKE
        enumerator :: RIEMANN_LOWDISSROE, RIEMANN_VISCOUSNS, RIEMANN_MATRIXDISS
        enumerator :: RIEMANN_UDISS
     end enum
     !$acc declare copyin(RIEMANN_ROE,RIEMANN_LXF,RIEMANN_RUSANOV,RIEMANN_STDROE,RIEMANN_CENTRAL,RIEMANN_ROEPIKE,RIEMANN_LOWDISSROE,RIEMANN_VISCOUSNS,RIEMANN_MATRIXDISS,RIEMANN_UDISS)
!
!    -----------------------------
!    Available averaging functions
!    -----------------------------
!
     character(len=KEYWORD_LENGTH), parameter :: STANDARD_AVG_NAME      = "standard"
     character(len=KEYWORD_LENGTH), parameter :: MORINISHI_AVG_NAME     = "morinishi"
     character(len=KEYWORD_LENGTH), parameter :: DUCROS_AVG_NAME        = "ducros"
     character(len=KEYWORD_LENGTH), parameter :: KENNEDYGRUBER_AVG_NAME = "kennedy-gruber"
     character(len=KEYWORD_LENGTH), parameter :: PIROZZOLI_AVG_NAME     = "pirozzoli"
     character(len=KEYWORD_LENGTH), parameter :: ENTROPYCONS_AVG_NAME   = "entropy conserving"
     character(len=KEYWORD_LENGTH), parameter :: CHANDRASEKAR_AVG_NAME  = "chandrasekar"
!
!    Kinetic energy and pressure equilibrium preserving, see KEPEP_NormalFlux (DMC: De Michele-Coppola)
     character(len=KEYWORD_LENGTH), parameter :: RANOCHA_AVG_NAME            = "ranocha"
     character(len=KEYWORD_LENGTH), parameter :: SHIMA_AVG_NAME              = "shima"
     character(len=KEYWORD_LENGTH), parameter :: DMC_AVG_NAME                = "de michele-coppola"
     character(len=KEYWORD_LENGTH), parameter :: DMC_HARMONIC_AVG_NAME       = "de michele-coppola harmonic"
     character(len=KEYWORD_LENGTH), parameter :: DMC_GEOMETRIC_AVG_NAME      = "de michele-coppola geometric"
     character(len=KEYWORD_LENGTH), parameter :: PIROZZOLI_HARMONIC_AVG_NAME = "pirozzoli harmonic"
!
!    Truncation order of the series in the DMC and DMC harmonic averages
     integer, parameter :: DEFAULT_AVG_SERIES_ORDER = 2
     integer, parameter :: MAX_AVG_SERIES_ORDER     = 20

     enum, bind(C)
        enumerator :: STANDARD_AVG = 1, MORINISHI_AVG
        enumerator :: DUCROS_AVG, KENNEDYGRUBER_AVG
        enumerator :: PIROZZOLI_AVG, ENTROPYCONS_AVG
        enumerator :: CHANDRASEKAR_AVG
        enumerator :: RANOCHA_AVG, SHIMA_AVG
        enumerator :: DMC_AVG, DMC_HARMONIC_AVG, DMC_GEOMETRIC_AVG
        enumerator :: PIROZZOLI_HARMONIC_AVG
     end enum
     !$acc declare copyin(STANDARD_AVG, MORINISHI_AVG, DUCROS_AVG, KENNEDYGRUBER_AVG, PIROZZOLI_AVG, ENTROPYCONS_AVG, CHANDRASEKAR_AVG)
     !$acc declare copyin(RANOCHA_AVG, SHIMA_AVG, DMC_AVG, DMC_HARMONIC_AVG, DMC_GEOMETRIC_AVG, PIROZZOLI_HARMONIC_AVG)

end module RiemannSolvers_NSKeywordsModule
!
!////////////////////////////////////////////////////////////////////////
!
module RiemannSolvers_NS
   use SMConstants
   use Physics_NS
   use PhysicsStorage_NS
   use VariableConversion_NS
   use FluidData_NS
   use RotationData

   implicit none

   private
   public whichAverage, whichRiemannSolver
   public SetRiemannSolver, DescribeRiemannSolver
   public AveragedStates, TwoPointFlux, RiemannSolver_dFdQ, TwoPointFlux_Selector
   public KEPEP_TwoPointFlux
   public RiemannSolver_Selector
   public RiemannSolverRotref_Selector, TwoPointFluxRotref_Selector
   public CheckRotrefSupport

   abstract interface
      !subroutine RiemannSolverFCN(Nx, Ny, QLeft, QRight, nHat, t1, t2, flux)
      !   !$acc routine vector
      !   implicit none
      !   integer , intent(in)            :: Nx, Ny
      !   real(kind=RP), intent(in)       :: QLeft(1:NCONS, 0:Nx, 0:Ny)
      !   real(kind=RP), intent(in)       :: QRight(1:NCONS, 0:Nx, 0:Ny)
      !   real(kind=RP), intent(in)       :: nHat(1:NDIM, 0:Nx, 0:Ny), t1(NDIM, 0:Nx, 0:Ny), t2(NDIM, 0:Nx, 0:Ny)
      !   real(kind=RP), intent(out)      :: flux(1:NCONS, 0:Nx, 0:Ny)
      !end subroutine RiemannSolverFCN
      subroutine AveragedStatesFCN(QLeft, QRight, pL, pR, invRhoL, invRhoR, flux)
         use SMConstants
         use PhysicsStorage_NS
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: pL, pR
         real(kind=RP), intent(in)       :: invRhoL, invRhoR
         real(kind=RP), intent(out)      :: flux(1:NCONS)
      end subroutine AveragedStatesFCN
      subroutine TwoPointFluxFCN(QLeft, QRight, JaL, JaR, fSharp)
         use SMConstants
         use PhysicsStorage_NS
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: JaL(1:NDIM)
         real(kind=RP), intent(in)       :: JaR(1:NDIM)
         real(kind=RP), intent(out)      :: fSharp(NCONS)
      end subroutine TwoPointFluxFCN
      subroutine TwoPointFluxRotrefFCN(QLeft, QRight, xL, xR, JaL, JaR, omega, x0, fSharp)
         use SMConstants
         use PhysicsStorage_NS
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: xL(1:NDIM)
         real(kind=RP), intent(in)       :: xR(1:NDIM)
         real(kind=RP), intent(in)       :: JaL(1:NDIM)
         real(kind=RP), intent(in)       :: JaR(1:NDIM)
         real(kind=RP), intent(in)       :: omega(1:NDIM)
         real(kind=RP), intent(in)       :: x0(1:NDIM)
         real(kind=RP), intent(out)      :: fSharp(NCONS)
      end subroutine TwoPointFluxRotrefFCN
      subroutine RiemannSolver_dFdQFCN(ql, qr, nHat, dfdq_num, side)
         use SMConstants
         use PhysicsStorage_NS
         real(kind=RP), intent (in)  :: ql(NCONS)                 !<  Current solution on the left
         real(kind=RP), intent (in)  :: qr(NCONS)                 !<  Current solution on the right
         real(kind=RP), intent (in)  :: nHat(NDIM)                !<  Normal vector
         real(kind=RP), intent(out)  :: dfdq_num(NCONS,NCONS)     !>  Numerical flux Jacobian
         integer      , intent (in)  :: side
      end subroutine RiemannSolver_dFdQFCN
   end interface

   !procedure(RiemannSolverFCN),      protected, pointer  :: RiemannSolver      => NULL()
   procedure(AveragedStatesFCN),     protected, pointer  :: AveragedStates     => NULL()
   procedure(TwoPointFluxFCN),       protected, pointer  :: TwoPointFlux       => NULL()
   procedure(RiemannSolver_dFdQFCN), protected, pointer  :: RiemannSolver_dFdQ => NULL()

   integer :: whichRiemannSolver = -1
   !$acc declare create(whichRiemannSolver)
   integer :: whichAverage = -1
   !$acc declare create(whichAverage)
   integer :: averagingSeriesOrder = 2
   !$acc declare create(averagingSeriesOrder)
   real(RP)           :: lambdaStab = 1.0_RP
   !$acc declare copyin(lambdaStab)
!
!  ========
   contains
!  ========
!
      subroutine SetRiemannSolver(controlVariables)
!
!        -------
!        Modules
!        -------
         use Utilities, only: toLower
         use FTValueDictionaryClass
         use RiemannSolvers_NSKeywordsModule
         use MPI_Process_Info
!
!        ---------
!        Interface
!        ---------
         type(FTValueDictionary), intent(in) :: controlVariables
!
!        ---------------
!        Local variables
!        ---------------
         character(len=KEYWORD_LENGTH) :: keyword


         RiemannSolver_dFdQ => BaseClass_RiemannSolver_dFdQ
!
!        ---------------------------------------------
!        Choose the Riemann solver (by default is Roe)
!        ---------------------------------------------
         if (controlVariables % containsKey(RIEMANN_SOLVER_NAME_KEY)) then

            keyword = controlVariables % stringValueForKey(RIEMANN_SOLVER_NAME_KEY, KEYWORD_LENGTH)
            call toLower(keyword)

            select case (keyword)
            case (RIEMANN_ROE_NAME)
               !RiemannSolver => RoeRiemannSolver
               whichRiemannSolver = RIEMANN_ROE

            case (RIEMANN_LXF_NAME)
               !RiemannSolver => LxFRiemannSolver
               RiemannSolver_dFdQ => LxFRiemannSolver_dFdQ
               whichRiemannSolver = RIEMANN_LXF

            case (RIEMANN_RUSANOV_NAME)
              !RiemannSolver => RusanovRiemannSolver
               whichRiemannSolver = RIEMANN_RUSANOV

            case (RIEMANN_STDROE_NAME)
              !RiemannSolver => StdRoeRiemannSolver
               whichRiemannSolver = RIEMANN_STDROE

            case (RIEMANN_CENTRAL_NAME)
               !RiemannSolver => CentralRiemannSolver
               whichRiemannSolver = RIEMANN_CENTRAL

            case (RIEMANN_ROEPIKE_NAME)
               !RiemannSolver => RoePikeRiemannSolver
               whichRiemannSolver = RIEMANN_ROEPIKE

            case (RIEMANN_LOWDISSROE_NAME)
               !RiemannSolver => LowDissipationRoeRiemannSolver
               whichRiemannSolver = RIEMANN_LOWDISSROE

            case (RIEMANN_MATRIXDISS_NAME)
               !RiemannSolver => MatrixDissipationRiemannSolver
               whichRiemannSolver = RIEMANN_MATRIXDISS

            case (RIEMANN_VISCOUSNS_NAME)
               !RiemannSolver => ViscousNSRiemannSolver
               whichRiemannSolver = RIEMANN_VISCOUSNS

            case (RIEMANN_UDISS_NAME)
              !RiemannSolver => u_dissRiemannSolver
               whichRiemannSolver = RIEMANN_UDISS

            case default
               print*, "Riemann Solver not recognized."
               errorMessage(STD_OUT)
               error stop

            end select

         else
!
!           Select Roe by default
!           ---------------------
            !RiemannSolver => RoeRiemannSolver
            whichRiemannSolver = RIEMANN_ROE

         end if
!
!        --------------------
!        Lambda stabilization
!        --------------------
         if (controlVariables % containsKey(LAMBDA_STABILIZATION_KEY)) then
            lambdaStab = controlVariables % doublePrecisionValueForKey(LAMBDA_STABILIZATION_KEY)

         else
!
!           By default, lambda is 1 (full upwind stabilization)
!           ---------------------------------------------------
            lambdaStab = 1.0_RP

         end if
!
!        If central fluxes are used, set lambdaStab to zero
!        --------------------------------------------------
         if (whichRiemannSolver .eq. RIEMANN_CENTRAL) lambdaStab = 0.0_RP
         !$acc update device(lambdaStab)

!
!        ----------------------------
!        Set up an averaging function
!        ----------------------------
         if (controlVariables % containsKey(AVG_NAME_KEY)) then

            keyword = controlVariables % stringValueForKey(AVG_NAME_KEY, KEYWORD_LENGTH)
            call toLower(keyword)

            select case (keyword)
            case (STANDARD_AVG_NAME)
               AveragedStates => StandardAverage
               TwoPointFlux => StandardDG_TwoPointFlux
               whichAverage = STANDARD_AVG

            case (DUCROS_AVG_NAME)
               AveragedStates => DucrosAverage
               TwoPointFlux => Ducros_TwoPointFlux
               whichAverage = DUCROS_AVG

            case (MORINISHI_AVG_NAME)
               AveragedStates => MorinishiAverage
               TwoPointFlux => Morinishi_TwoPointFlux
               whichAverage = MORINISHI_AVG

            case (PIROZZOLI_AVG_NAME)
               AveragedStates => PirozzoliAverage
               TwoPointFlux => Pirozzoli_TwoPointFlux
               whichAverage = PIROZZOLI_AVG

            case (KENNEDYGRUBER_AVG_NAME)
               AveragedStates => KennedyGruberAverage
               TwoPointFlux => KennedyGruber_TwoPointFlux
               whichAverage = KENNEDYGRUBER_AVG

            case (ENTROPYCONS_AVG_NAME)
               AveragedStates => EntropyConservingAverage
               TwoPointFlux => EntropyConserving_TwoPointFlux
               whichAverage = ENTROPYCONS_AVG

            case (CHANDRASEKAR_AVG_NAME)
               AveragedStates => ChandrasekarAverage
               TwoPointFlux => Chandrasekar_TwoPointFlux
               whichAverage = CHANDRASEKAR_AVG

            case (RANOCHA_AVG_NAME)
               AveragedStates => AveragedState_Selector
               TwoPointFlux => TwoPointFlux_Selector
               whichAverage = RANOCHA_AVG

            case (SHIMA_AVG_NAME)
               AveragedStates => AveragedState_Selector
               TwoPointFlux => TwoPointFlux_Selector
               whichAverage = SHIMA_AVG

            case (DMC_AVG_NAME)
               AveragedStates => AveragedState_Selector
               TwoPointFlux => TwoPointFlux_Selector
               whichAverage = DMC_AVG

            case (DMC_HARMONIC_AVG_NAME)
               AveragedStates => AveragedState_Selector
               TwoPointFlux => TwoPointFlux_Selector
               whichAverage = DMC_HARMONIC_AVG

            case (DMC_GEOMETRIC_AVG_NAME)
               AveragedStates => AveragedState_Selector
               TwoPointFlux => TwoPointFlux_Selector
               whichAverage = DMC_GEOMETRIC_AVG

            case (PIROZZOLI_HARMONIC_AVG_NAME)
               AveragedStates => AveragedState_Selector
               TwoPointFlux => TwoPointFlux_Selector
               whichAverage = PIROZZOLI_HARMONIC_AVG

            case default
               print*, "Averaging not recognized."
               errorMessage(STD_OUT)
               error stop

            end select

         else
!
!           Select standard by default
!           --------------------------
            AveragedStates => StandardAverage
            TwoPointFlux => StandardDG_TwoPointFlux
            whichAverage = STANDARD_AVG

         end if
!
!        ------------------------------------------------------------------
!        Truncation order of the series used by the De Michele-Coppola ones
!        ------------------------------------------------------------------
         averagingSeriesOrder = DEFAULT_AVG_SERIES_ORDER

         if (controlVariables % containsKey(AVG_SERIES_ORDER_KEY)) then
            averagingSeriesOrder = controlVariables % integerValueForKey(AVG_SERIES_ORDER_KEY)
!
!           Text and decimals are read as huge(1), so they stop here too
!           ------------------------------------------------------------
            if (averagingSeriesOrder .lt. 0 .or. averagingSeriesOrder .gt. MAX_AVG_SERIES_ORDER) then
               print*, "The averaging series order must be an integer between 0 and", MAX_AVG_SERIES_ORDER
               errorMessage(STD_OUT)
               error stop
            end if

            select case (whichAverage)
            case (DMC_AVG, DMC_HARMONIC_AVG)
            case default
               if (MPI_Process % isRoot) write(STD_OUT,'(5X,A)') &
                  "WARNING: 'averaging series order' has no effect with this averaging function."
            end select

         end if

         !$acc update device(whichAverage)
         !$acc update device(averagingSeriesOrder)
         !$acc update device(whichRiemannSolver)

         call CheckRotrefSupport(controlVariables, checkAverage = .false.)

      end subroutine SetRiemannSolver

      subroutine CheckRotrefSupport(controlVariables, checkAverage)
         use FTValueDictionaryClass
         use RiemannSolvers_NSKeywordsModule
         implicit none
         type(FTValueDictionary), intent(in) :: controlVariables
         logical,                 intent(in) :: checkAverage

         if (.not. controlVariables % containsKey("srf enabled")) return
         if (.not. controlVariables % logicalValueForKey("srf enabled")) return

         select case (whichRiemannSolver)
         case (RIEMANN_CENTRAL, RIEMANN_LXF, RIEMANN_ROE)
         case default
            print*, "Rotating reference frame: the Riemann solver must be central, lax-friedrichs or roe."
            errorMessage(STD_OUT)
            error stop
         end select

         if (.not. checkAverage .and. whichRiemannSolver /= RIEMANN_CENTRAL) return

         select case (whichAverage)
         case (STANDARD_AVG, KENNEDYGRUBER_AVG, CHANDRASEKAR_AVG)
         case default
            print*, "Rotating reference frame (split form or central Riemann solver): the averaging must be standard, kennedy-gruber or chandrasekar."
            errorMessage(STD_OUT)
            error stop
         end select

      end subroutine CheckRotrefSupport

      subroutine DescribeRiemannSolver
!
!        -------
!        Modules
!        -------
         use RiemannSolvers_NSKeywordsModule


         select case (whichAverage)
         case (STANDARD_AVG)
            write(STD_OUT,'(30X,A,A30,A)') "->","Averaging function: ","Standard"

         case (MORINISHI_AVG)
            write(STD_OUT,'(30X,A,A30,A)') "->","Averaging function: ","Morinishi"

         case (DUCROS_AVG)
            write(STD_OUT,'(30X,A,A30,A)') "->","Averaging function: ","Ducros"

         case (KENNEDYGRUBER_AVG)
            write(STD_OUT,'(30X,A,A30,A)') "->","Averaging function: ","Kennedy-Gruber"

         case (PIROZZOLI_AVG)
            write(STD_OUT,'(30X,A,A30,A)') "->","Averaging function: ","Pirozzoli"

         case (ENTROPYCONS_AVG)
            write(STD_OUT,'(30X,A,A30,A)') "->","Averaging function: ","Entropy conserving"

         case (CHANDRASEKAR_AVG)
            write(STD_OUT,'(30X,A,A30,A)') "->","Averaging function: ","Chandrasekar"

         case (RANOCHA_AVG)
            write(STD_OUT,'(30X,A,A30,A)') "->","Averaging function: ","Ranocha"

         case (SHIMA_AVG)
            write(STD_OUT,'(30X,A,A30,A)') "->","Averaging function: ","Shima"

         case (DMC_AVG)
            write(STD_OUT,'(30X,A,A30,A)') "->","Averaging function: ","De Michele-Coppola"
            write(STD_OUT,'(30X,A,A30,I0)') "->","Averaging series order: ", averagingSeriesOrder

         case (DMC_HARMONIC_AVG)
            write(STD_OUT,'(30X,A,A30,A)') "->","Averaging function: ","De Michele-Coppola (harmonic)"
            write(STD_OUT,'(30X,A,A30,I0)') "->","Averaging series order: ", averagingSeriesOrder

         case (DMC_GEOMETRIC_AVG)
            write(STD_OUT,'(30X,A,A30,A)') "->","Averaging function: ","De Michele-Coppola (geometric)"

         case (PIROZZOLI_HARMONIC_AVG)
            write(STD_OUT,'(30X,A,A30,A)') "->","Averaging function: ","Pirozzoli (harmonic)"

         end select

         select case (whichRiemannSolver)
         case (RIEMANN_ROE)
            write(STD_OUT,'(30X,A,A30,A)') "->","Riemann solver: ","Roe"

         case (RIEMANN_LXF)
            write(STD_OUT,'(30X,A,A30,A)') "->","Riemann solver: ","Lax-Friedrichs"

         case (RIEMANN_RUSANOV)
            write(STD_OUT,'(30X,A,A30,A)') "->","Riemann solver: ","Rusanov"

         case (RIEMANN_STDROE)
            write(STD_OUT,'(30X,A,A30,A)') "->","Riemann solver: ","Standard Roe"

         case (RIEMANN_CENTRAL)
            write(STD_OUT,'(30X,A,A30,A)') "->","Riemann solver: ","Central"

         case (RIEMANN_ROEPIKE)
            write(STD_OUT,'(30X,A,A30,A)') "->","Riemann solver: ","Roe-Pike"

         case (RIEMANN_MATRIXDISS)
            write(STD_OUT,'(30X,A,A30,A)') "->","Riemann solver: ","Matrix dissipation"

         case (RIEMANN_LOWDISSROE)
            write(STD_OUT,'(30X,A,A30,A)') "->","Riemann solver: ","Low dissipation Roe"

         case (RIEMANN_UDISS)
            write(STD_OUT,'(30X,A,A30,A)') "->","Riemann solver: ","u-diss"

         case (RIEMANN_VISCOUSNS)
            write(STD_OUT,'(30X,A,A30,A)') "->","Riemann solver: ","Viscous NS"

         end select

         write(STD_OUT,'(30X,A,A30,F10.3)') "->","Lambda stabilization: ", lambdaStab

      end subroutine DescribeRiemannSolver

      subroutine AveragedState_Selector(QLeft,QRight, pL, pR, invRhoL, invRhoR, flux)
         !$acc routine seq
         use RiemannSolvers_NSKeywordsModule
         implicit none 

         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: pL, pR
         real(kind=RP), intent(in)       :: invRhoL, invRhoR
         real(kind=RP), intent(out)      :: flux(1:NCONS)

         select case (whichAverage)
         case (STANDARD_AVG)
            call StandardAverage(QLeft,QRight, pL, pR, invRhoL, invRhoR, flux)
         
         case (MORINISHI_AVG)
            call MorinishiAverage(QLeft,QRight, pL, pR, invRhoL, invRhoR, flux)
         
         case (DUCROS_AVG)
            call DucrosAverage(QLeft,QRight, pL, pR, invRhoL, invRhoR, flux)
         
         case (KENNEDYGRUBER_AVG)
            call KennedyGruberAverage(QLeft,QRight, pL, pR, invRhoL, invRhoR, flux)
         
         case (PIROZZOLI_AVG)
            call PirozzoliAverage(QLeft,QRight, pL, pR, invRhoL, invRhoR, flux)

         case (ENTROPYCONS_AVG)
            call EntropyConservingAverage(QLeft,QRight, pL, pR, invRhoL, invRhoR, flux)

         case (CHANDRASEKAR_AVG)
            call ChandrasekarAverage(QLeft,QRight, pL, pR, invRhoL, invRhoR, flux)

         case (RANOCHA_AVG, SHIMA_AVG, DMC_AVG, &
               DMC_HARMONIC_AVG, DMC_GEOMETRIC_AVG, PIROZZOLI_HARMONIC_AVG)
            call KEPEPAverage(whichAverage, QLeft,QRight, pL, pR, invRhoL, invRhoR, flux)

         case default
!           Average without implementation: device code cannot stop, so make it evident
            flux = huge(1.0_RP)
         end select
         
      end subroutine AveragedState_Selector

      subroutine RiemannSolver_Selector(Nx, Ny, QLeft, QRight, nHat, t1, t2, flux)
         !$acc routine vector
         use RiemannSolvers_NSKeywordsModule
         implicit none 
         integer , intent(in)            :: Nx, Ny
         real(kind=RP), intent(in)       :: QLeft(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: QRight(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: nHat(1:NDIM, 0:Nx, 0:Ny), t1(NDIM, 0:Nx, 0:Ny), t2(NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(inout)    :: flux(1:NCONS, 0:Nx, 0:Ny)

         select case (whichRiemannSolver)
         case (RIEMANN_ROE)
            call RoeRiemannSolver(Nx, Ny, QLeft, QRight, nHat, t1, t2, flux)

         case (RIEMANN_LXF)
            call LxFRiemannSolver(Nx, Ny, QLeft, QRight, nHat, t1, t2, flux)

         case (RIEMANN_RUSANOV)
            call RusanovRiemannSolver(Nx, Ny, QLeft, QRight, nHat, t1, t2, flux)

         case (RIEMANN_STDROE)
            call StdRoeRiemannSolver(Nx, Ny, QLeft, QRight, nHat, t1, t2, flux)

         case (RIEMANN_CENTRAL)
           call CentralRiemannSolver(Nx, Ny, QLeft, QRight, nHat, t1, t2, flux)

         case (RIEMANN_ROEPIKE)
            call RoePikeRiemannSolver(Nx, Ny, QLeft, QRight, nHat, t1, t2, flux)

         case (RIEMANN_MATRIXDISS)
            call MatrixDissipationRiemannSolver(Nx, Ny, QLeft, QRight, nHat, t1, t2, flux)

         case (RIEMANN_LOWDISSROE)
            call LowDissipationRoeRiemannSolver(Nx, Ny, QLeft, QRight, nHat, t1, t2, flux)

         case (RIEMANN_UDISS)
            call u_dissRiemannSolver(Nx, Ny, QLeft, QRight, nHat, t1, t2, flux)

         case (RIEMANN_VISCOUSNS)
            call ViscousNSRiemannSolver(Nx, Ny, QLeft, QRight, nHat, t1, t2, flux)

         end select
         
      end subroutine RiemannSolver_Selector
      
      subroutine TwoPointFlux_Selector(QL,QR,JaL,JaR,fSharp)
         !$acc routine seq
         use RiemannSolvers_NSKeywordsModule
         implicit none 

         real(kind=RP), intent(in)       :: QL(1:NCONS)
         real(kind=RP), intent(in)       :: QR(1:NCONS)
         real(kind=RP), intent(in)       :: JaL(1:NDIM)
         real(kind=RP), intent(in)       :: JaR(1:NDIM)
         real(kind=RP), intent(out)      :: fSharp(NCONS)

         select case (whichAverage)
         case (STANDARD_AVG)
            call StandardDG_TwoPointFlux(QL,QR,JaL,JaR,fSharp)
         
         case (MORINISHI_AVG)
            call Morinishi_TwoPointFlux(QL,QR,JaL,JaR,fSharp)
         
         case (DUCROS_AVG)
            call Ducros_TwoPointFlux(QL,QR,JaL,JaR,fSharp)
         
         case (KENNEDYGRUBER_AVG)
            call KennedyGruber_TwoPointFlux(QL,QR,JaL,JaR,fSharp)
         
         case (PIROZZOLI_AVG)
            call Pirozzoli_TwoPointFlux(QL,QR,JaL,JaR,fSharp)

         case (ENTROPYCONS_AVG)
            call EntropyConserving_TwoPointFlux(QL,QR,JaL,JaR,fSharp)

         case (CHANDRASEKAR_AVG)
            call Chandrasekar_TwoPointFlux(QL,QR,JaL,JaR,fSharp)

         case (RANOCHA_AVG, SHIMA_AVG, DMC_AVG, &
               DMC_HARMONIC_AVG, DMC_GEOMETRIC_AVG, PIROZZOLI_HARMONIC_AVG)
            call KEPEP_TwoPointFlux(whichAverage, QL,QR,JaL,JaR,fSharp)

         case default
!           Average without implementation: device code cannot stop, so make it evident
            fSharp = huge(1.0_RP)
         end select
         
      end subroutine TwoPointFlux_Selector

      subroutine RiemannSolverRotref_Selector(Nx, Ny, QLeft, QRight, nHat, t1, t2, x, omega, x0, flux)
         !$acc routine vector
         use RiemannSolvers_NSKeywordsModule
         implicit none
         integer, intent(in)        :: Nx, Ny
         real(kind=RP), intent(in)  :: QLeft(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)  :: QRight(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)  :: nHat(1:NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)  :: t1(1:NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)  :: t2(1:NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)  :: x(1:NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)  :: omega(1:NDIM)
         real(kind=RP), intent(in)  :: x0(1:NDIM)
         real(kind=RP), intent(out) :: flux(1:NCONS, 0:Nx, 0:Ny)

         select case (whichRiemannSolver)
         case (RIEMANN_CENTRAL)
            call CentralRiemannSolver_Rotref(Nx, Ny, QLeft, QRight, nHat, t1, t2, x, omega, x0, flux)
         case (RIEMANN_LXF)
            call LxFRiemannSolver_Rotref(Nx, Ny, QLeft, QRight, nHat, t1, t2, x, omega, x0, flux)
         case (RIEMANN_ROE)
            call RoeRiemannSolver_Rotref(Nx, Ny, QLeft, QRight, nHat, t1, t2, x, omega, x0, flux)
         end select

      end subroutine RiemannSolverRotref_Selector

      subroutine TwoPointFluxRotref_Selector(QL, QR, xL, xR, JaL, JaR, omega, x0, fSharp)
         !$acc routine seq
         use RiemannSolvers_NSKeywordsModule
         implicit none
         real(kind=RP), intent(in)  :: QL(1:NCONS)
         real(kind=RP), intent(in)  :: QR(1:NCONS)
         real(kind=RP), intent(in)  :: xL(1:NDIM)
         real(kind=RP), intent(in)  :: xR(1:NDIM)
         real(kind=RP), intent(in)  :: JaL(1:NDIM)
         real(kind=RP), intent(in)  :: JaR(1:NDIM)
         real(kind=RP), intent(in)  :: omega(1:NDIM)
         real(kind=RP), intent(in)  :: x0(1:NDIM)
         real(kind=RP), intent(out) :: fSharp(NCONS)

         select case (whichAverage)
         case (STANDARD_AVG)
            call StandardDG_TwoPointFlux_Rotref(QL, QR, xL, xR, JaL, JaR, omega, x0, fSharp)
         case (KENNEDYGRUBER_AVG)
            call KennedyGruber_TwoPointFlux_Rotref(QL, QR, xL, xR, JaL, JaR, omega, x0, fSharp)
         case (CHANDRASEKAR_AVG)
            call Chandrasekar_TwoPointFlux_Rotref(QL, QR, xL, xR, JaL, JaR, omega, x0, fSharp)
         end select

      end subroutine TwoPointFluxRotref_Selector

      subroutine AveragedStateRotref_Selector(QLeft, QRight, pL, pR, invRhoL, invRhoR, omega_x_r, x0, flux)
         !$acc routine seq
         use RiemannSolvers_NSKeywordsModule
         implicit none
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: pL, pR
         real(kind=RP), intent(in)       :: invRhoL, invRhoR
         real(kind=RP), intent(in)       :: omega_x_r(1:NDIM)
         real(kind=RP), intent(in)       :: x0(1:NDIM)
         real(kind=RP), intent(out)      :: flux(1:NCONS)

         select case (whichAverage)
         case (STANDARD_AVG)
            call StandardAverage_Rotref(QLeft, QRight, pL, pR, invRhoL, invRhoR, omega_x_r, x0, flux)
         case (KENNEDYGRUBER_AVG)
            call KennedyGruberAverage_Rotref(QLeft, QRight, pL, pR, invRhoL, invRhoR, omega_x_r, x0, flux)
         case (CHANDRASEKAR_AVG)
            call ChandrasekarAverage_Rotref(QLeft, QRight, pL, pR, invRhoL, invRhoR, omega_x_r, x0, flux)
         end select

      end subroutine AveragedStateRotref_Selector

!
!///////////////////////////////////////////////////////////////////////////////////////////
!
!        Riemann solvers
!        ---------------
!
!///////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine BaseClass_RiemannSolver_dFdQ(ql,qr,nHat,dfdq_num,side)
         implicit none
         !--------------------------------------------
         real(kind=RP), intent (in)  :: ql(NCONS)                 !<  Current solution on the left
         real(kind=RP), intent (in)  :: qr(NCONS)                 !<  Current solution on the right
         real(kind=RP), intent (in)  :: nHat(NDIM)                !<  Normal vector
         real(kind=RP), intent(out)  :: dfdq_num(NCONS,NCONS)     !>  Numerical flux Jacobian
         integer      , intent (in)  :: side                      !<  Either LEFT or RIGHT
         !--------------------------------------------

         error stop 'Requested Riemann solver not implemented for implicit time-integration'
      end subroutine BaseClass_RiemannSolver_dFdQ

      subroutine CentralRiemannSolver(Nx, Ny, QLeft, QRight, nHat, t1, t2, flux)
         !$acc routine vector
         implicit none
         integer , intent(in)            :: Nx, Ny
         real(kind=RP), intent(in)       :: QLeft(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: QRight(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: nHat(1:NDIM, 0:Nx, 0:Ny), t1(NDIM, 0:Nx, 0:Ny), t2(NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(inout)    :: flux(1:NCONS, 0:Nx, 0:Ny)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP) :: rhoL, rhouL, rhovL, rhowL, rhoeL, pL, rhoV2L
         real(kind=RP) :: rhoR, rhouR, rhovR, rhowR, rhoeR, pR, rhoV2R
         real(kind=RP) :: invRhoL, invRhoR
         real(kind=RP) :: QLRot(5), QRRot(5), flux_rot(5)
         integer :: i,j
!
!        Rotate the variables to the face local frame using normal and tangent vectors
!        -----------------------------------------------------------------------------

         !$acc loop vector collapse(2) private(QLRot, QRRot, flux_rot)
         do j = 0, Ny ; do i = 0, Nx  
         
            rhoL = QLeft(1,i,j)          
            rhoR = QRight(1,i,j)
            invRhoL = 1.0_RP / rhoL      
            invRhoR = 1.0_RP / rhoR

            rhouL = QLeft(2,i,j) * nHat(1,i,j) + QLeft(3,i,j) * nHat(2,i,j) + QLeft(4,i,j) * nHat(3,i,j)
            rhovL = QLeft(2,i,j) * t1(1,i,j)   + QLeft(3,i,j) * t1(2,i,j)   + QLeft(4,i,j) * t1(3,i,j)
            rhowL = QLeft(2,i,j) * t2(1,i,j)   + QLeft(3,i,j) * t2(2,i,j)   + QLeft(4,i,j) * t2(3,i,j)

            rhouR = QRight(2,i,j) * nHat(1,i,j) + QRight(3,i,j) * nHat(2,i,j) + QRight(4,i,j) * nHat(3,i,j)
            rhovR = QRight(2,i,j) * t1(1,i,j)   + QRight(3,i,j) * t1(2,i,j)   + QRight(4,i,j) * t1(3,i,j)
            rhowR = QRight(2,i,j) * t2(1,i,j)   + QRight(3,i,j) * t2(2,i,j)   + QRight(4,i,j) * t2(3,i,j)

            rhoeL = QLeft(5,i,j) ; rhoeR = QRight(5,i,j)

            rhoV2L = (POW2(rhouL) + POW2(rhovL) + POW2(rhowL)) * invRhoL
            rhoV2R = (POW2(rhouR) + POW2(rhovR) + POW2(rhowR)) * invRhoR

            pL = thermodynamics % GammaMinus1 * (rhoeL - 0.5_RP * rhoV2L)
            pR = thermodynamics % GammaMinus1 * (rhoeR - 0.5_RP * rhoV2R)
!
!           Perform the average using the averaging function
!           ------------------------------------------------
            QLRot = (/ rhoL, rhouL, rhovL, rhowL, rhoeL /)
            QRRot = (/ rhoR, rhouR, rhovR, rhowR, rhoeR /)

            call AveragedState_Selector(QLRot, QRRot, pL, pR, invRhoL, invRhoR, flux_rot)
!
!           ************************************************
!           Return momentum equations to the cartesian frame
!           ************************************************
!
            flux(1,i,j) = flux_rot(1)
            flux(5,i,j) = flux_rot(5)

            flux(2,i,j) = nHat(1,i,j)*flux_rot(2) + t1(1,i,j)*flux_rot(3) + t2(1,i,j)*flux_rot(4)
            flux(3,i,j) = nHat(2,i,j)*flux_rot(2) + t1(2,i,j)*flux_rot(3) + t2(2,i,j)*flux_rot(4)
            flux(4,i,j) = nHat(3,i,j)*flux_rot(2) + t1(3,i,j)*flux_rot(3) + t2(3,i,j)*flux_rot(4)  
   
         enddo ; enddo

      end subroutine CentralRiemannSolver

      subroutine StdRoeRiemannSolver(Nx, Ny, QLeft, QRight, nHat, t1, t2, flux)
         use RiemannSolvers_NSKeywordsModule
         !$acc routine vector
         implicit none
         integer , intent(in)            :: Nx, Ny
         real(kind=RP), intent(in)       :: QLeft(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: QRight(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: nHat(1:NDIM, 0:Nx, 0:Ny), t1(NDIM, 0:Nx, 0:Ny), t2(NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(out)      :: flux(1:NCONS, 0:Nx, 0:Ny)
!
!        ---------------
!        Local variables
!        ---------------
!
         integer        :: i, j, l
         real(kind=RP)  :: QLRot(5), QRRot(5), VL(NPRIM), VR(NPRIM), aL, aR
         real(kind=RP)  :: dQ(5), lambda(5), K(5,5), V2abs, alpha(5), dLambda
         real(kind=RP)  :: rho, u, v, w, V2, H, a
         real(kind=RP)  :: stab(5)     ! Careful with this variable
         real(kind=RP)  :: flux_rot(5)     

!
!        ********************
!        Perform the rotation
!        ********************
!
         !$acc loop vector collapse(2) private(QLRot, QRRot, VL, VR, dQ, lambda, K, alpha, stab, flux_rot)
         do j = 0, Ny ; do i = 0, Nx  
         
         QLRot(1) = QLeft(1,i,j)  ; QRRot(1) = QRight(1,i,j)

         QLRot(2) = QLeft (2,i,j) * nHat(1,i,j) + QLeft (3,i,j) * nHat(2,i,j) + QLeft (4,i,j) * nHat(3,i,j)
         QRRot(2) = QRight(2,i,j) * nHat(1,i,j) + QRight(3,i,j) * nHat(2,i,j) + QRight(4,i,j) * nHat(3,i,j)

         QLRot(3) = QLeft(2,i,j)  * t1(1,i,j) + QLeft(3,i,j)  * t1(2,i,j) + QLeft(4,i,j)  * t1(3,i,j)
         QRRot(3) = QRight(2,i,j) * t1(1,i,j) + QRight(3,i,j) * t1(2,i,j) + QRight(4,i,j) * t1(3,i,j)

         QLRot(4) = QLeft(2,i,j)  * t2(1,i,j) + QLeft(3,i,j)  * t2(2,i,j) + QLeft(4,i,j)  * t2(3,i,j)
         QRRot(4) = QRight(2,i,j) * t2(1,i,j) + QRight(3,i,j) * t2(2,i,j) + QRight(4,i,j) * t2(3,i,j)

         QLRot(5) = QLeft(5,i,j) ; QRRot(5) = QRight(5,i,j)
!
!        ***************************
!        Compute primitive variables
!        ***************************
!
         call getPrimitiveVariables(QLRot, VL)
         call getPrimitiveVariables(QRRot, VR)

         aL = sqrt(VL(IPA2))  ; aR = sqrt(VR(IPA2))
!
!        *********************
!        Compute Roe variables: [rho, u, v, w, H, a]
!        *********************
!
         call getRoeVariables(QLRot, QRRot, VL, VR, rho, u, v, w, V2, H, a)
!
!        Eigenvalues
!        -----------
         lambda(1)   = u-a
         lambda(2:4) = u
         lambda(5)   = u+a
!
!        Eigenvectors
!        ------------
         K(:,1) = (/ 1.0_RP, u-a, v, w, H-u*a /)
         K(:,2) = (/ 1.0_RP, u, v, w, 0.5_RP*V2 /)
         K(:,3) = (/ 0.0_RP, 0.0_RP, 1.0_RP, 0.0_RP, v /)
         K(:,4) = (/ 0.0_RP, 0.0_RP, 0.0_RP, 1.0_RP, w /)
         K(:,5) = (/ 1.0_RP, u+a, v, w, H+u*a /)
!
!        Projections
!        -----------
         dQ = QRRot - QLRot

         alpha(3) = dQ(3) - v * dQ(1)  ; alpha(4) = dQ(4) - w * dQ(1)

         dQ(5) = dQ(5) - alpha(3) * v - alpha(4) * w

         alpha(2) = thermodynamics % gammaMinus1 * ( dQ(1)*(H - u*u) + u * dQ(2) - dQ(5) ) / (POW2(a))
         alpha(1) = 0.5_RP * (dQ(1)*lambda(5) - dQ(2) - a*alpha(2)) / a
         alpha(5) = dQ(1) - alpha(1) - alpha(2)
!
!        **********************
!        Perform an entropy fix. Here we use Van Leer's modification of Harten's entropy fix, derived
!        in: A. Harten, "High resolution schemes for hyperbolic conservation laws". To recover the
!        Harten entropy fix, set dLambda to 0.5
!        **********************
!
!        Wave #1
!        -------
         dLambda = max((VR(IPU)-aR) - (VL(IPU)-aL), 0.0_RP)
         if ( abs(lambda(1)) .ge. 2.0_RP * dLambda ) then
            lambda(1) = abs(lambda(1))

         else
            lambda(1) = POW2(lambda(1)) / (4.0_RP * dLambda) + dLambda

         end if
!
!        Wave #5
!        -------
         dLambda = max((VR(IPU)+aR) - (VL(IPU)+aL), 0.0_RP)
         if ( abs(lambda(5)) .ge. 2.0_RP * dLambda ) then
            lambda(5) = abs(lambda(5))

         else
            lambda(5) = POW2(lambda(5)) / (4.0_RP * dLambda) + dLambda

         end if

!
!        ****************
!        Compute the flux
!        ****************
!
!        Perform the average using the averaging function
!        ------------------------------------------------
         call AveragedState_Selector(QLRot, QRRot, VL(IPP), VR(IPP), VL(IPIRHO), VR(IPIRHO), flux_rot(:))

!
!        Compute the Roe stabilization
!        -----------------------------
         select case (whichAverage)
         case(SHIMA_AVG, DMC_AVG, DMC_HARMONIC_AVG, DMC_GEOMETRIC_AVG, PIROZZOLI_HARMONIC_AVG)
!
!           Same correction as for PI and KG, but with the largest acoustic eigenvalue, |u|+a
!           (Chandrashekar 2013, arXiv 1209.4994, Eq. 6.6). With u+a, the flux would depend on
!           which side of the face is the left one
!           ----------------------------------------------------------------------------------
            lambda(1) = max(lambda(1), lambda(5))
            lambda(5) = lambda(1)

         case(PIROZZOLI_AVG, KENNEDYGRUBER_AVG)
!
!           ***************************************************************************
!           Eigenvalue matrix is corrected for PI and KG variants, see Winters et. al.
!           "A comparative study on polynomial dealiasing and split form discontinuous
!           Galerkin schemes for under-resolved turbulence computations"
!           ***************************************************************************
!
            lambda(1) = lambda(5)
         end select

         stab = 0.0_RP
         do l = 1, 5
            stab = stab + 0.5_RP * alpha(l) * abs(lambda(l)) * K(:,l)
         end do
!
!        Compute the flux: apply the lambda stabilization here.
!        ----------------
         flux_rot(:) = flux_rot(:) - lambdaStab * stab

         flux(1,i,j) = flux_rot(1)
         flux(5,i,j) = flux_rot(5)
!
!        ************************************************
!        Return momentum equations to the cartesian frame
!        ************************************************
!
         flux(2,i,j) = nHat(1,i,j)*flux_rot(2) + t1(1,i,j)*flux_rot(3) + t2(1,i,j)*flux_rot(4)
         flux(3,i,j) = nHat(2,i,j)*flux_rot(2) + t1(2,i,j)*flux_rot(3) + t2(2,i,j)*flux_rot(4)
         flux(4,i,j) = nHat(3,i,j)*flux_rot(2) + t1(3,i,j)*flux_rot(3) + t2(3,i,j)*flux_rot(4)  
      
      enddo ; enddo
        
      end subroutine StdRoeRiemannSolver

      subroutine MatrixDissipationRiemannSolver(Nx, Ny, QLeft, QRight, nHat, t1, t2, flux)
         use RiemannSolvers_NSKeywordsModule
         use Utilities, only: logarithmicMean
         !$acc routine vector
         implicit none
         integer , intent(in)            :: Nx, Ny
         real(kind=RP), intent(in)       :: QLeft(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: QRight(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: nHat(1:NDIM, 0:Nx, 0:Ny), t1(NDIM, 0:Nx, 0:Ny), t2(NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(out)      :: flux(1:NCONS, 0:Nx, 0:Ny)
!
!        ---------------
!        Local variables
!        ---------------
!
         integer        :: i, j, k, l, m, n
         real(kind=RP)  :: QLRot(5), QRRot(5), betaL, betaR
         real(kind=RP)  :: EVL(5), EVR(5)
         real(kind=RP)  :: dQ(5)
         real(kind=RP)  :: a_bar, h_bar
         real(kind=RP)  :: R1(5,5), T(5), Lambda(5)
         real(kind=RP)  :: proj(5)        
         real(kind=RP)  :: stab(5)
         real(kind=RP)  :: flux_rot(5)
         real(kind=RP)  :: rhoLogMean, betaLogMean, pMean, uMean, vMean, wMean, V2abs
         real(kind=RP)  :: uL, vL, wL, uR, vR, wR, vtotL, vtotR, pL, pR
         real(kind=RP)  :: invRhoL, invRhoR

!
!        ********************
!        Perform the rotation
!        ********************
!
         !$acc loop vector collapse(2) private(QLRot, QRRot, EVL, EVR, dQ, R1, T, Lambda, stab, flux_rot, proj)
         do j = 0, Ny
         do i = 0, Nx

         QLRot(1) = QLeft(1,i,j)  ; QRRot(1) = QRight(1,i,j)

         QLRot(2) = QLeft (2,i,j) * nHat(1,i,j) + QLeft (3,i,j) * nHat(2,i,j) + QLeft (4,i,j) * nHat(3,i,j)
         QRRot(2) = QRight(2,i,j) * nHat(1,i,j) + QRight(3,i,j) * nHat(2,i,j) + QRight(4,i,j) * nHat(3,i,j)

         QLRot(3) = QLeft(2,i,j)  * t1(1,i,j) + QLeft(3,i,j)  * t1(2,i,j) + QLeft(4,i,j)  * t1(3,i,j)
         QRRot(3) = QRight(2,i,j) * t1(1,i,j) + QRight(3,i,j) * t1(2,i,j) + QRight(4,i,j) * t1(3,i,j)

         QLRot(4) = QLeft(2,i,j)  * t2(1,i,j) + QLeft(3,i,j)  * t2(2,i,j) + QLeft(4,i,j)  * t2(3,i,j)
         QRRot(4) = QRight(2,i,j) * t2(1,i,j) + QRight(3,i,j) * t2(2,i,j) + QRight(4,i,j) * t2(3,i,j)

         QLRot(5) = QLeft(5,i,j) ; QRRot(5) = QRight(5,i,j)
!
!        *************************
!        Compute Entropy variables
!        *************************
!
         call NSGradientVariables_ENTROPY(NCONS,NGRAD,QLRot,EVL)
         call NSGradientVariables_ENTROPY(NCONS,NGRAD,QRRot,EVR)

         invRhoL = 1.0_RP / QLRot(IRHO) ; invRhoR = 1.0_RP / QRRot(IRHO)
         uL      = QLRot(IRHOU)*invRhoL ; uR      = QRRot(IRHOU)*invRhoR
         vL      = QLRot(IRHOV)*invRhoL ; vR      = QRRot(IRHOV)*invRhoR
         wL      = QLRot(IRHOW)*invRhoL ; wR      = QRRot(IRHOW)*invRhoR
         vtotL   = uL*uL + vL*vL + wL*wL; vtotR   = uR*uR + vR*vR + wR*wR

         pL      = thermodynamics % gammaMinus1 * (QLRot(IRHOE)-0.5_RP*QLRot(IRHO)*vtotL)
         pR      = thermodynamics % gammaMinus1 * (QRRot(IRHOE)-0.5_RP*QRRot(IRHO)*vtotR)

         betaL   = -0.5_RP*EVL(IRHOE) ; betaR = -0.5_RP*EVR(IRHOE)

         call logarithmicMean(betaL      , betaR      , betaLogMean)
         call logarithmicMean(QLRot(IRHO), QRRot(IRHO), rhoLogMean)

         pMean = 0.5_RP*(QLRot(IRHO)+QRRot(IRHO))/(betaL + betaR)
         a_bar = sqrt(thermodynamics % gamma * pMean / rhoLogMean)
         uMean = AVERAGE(uL, uR)
         vMean = AVERAGE(vL, vR)
         wMean = AVERAGE(wL, wR)
         v2Abs =   2.0_RP * ( POW2(uMean) + POW2(vMean) + POW2(wMean) )      &
                 - 0.5_RP * ( vtotL + vtotR )

         h_bar = 0.5_RP * ( thermodynamics % GammaDivGammaMinus1 / betaLogMean + v2Abs )
!
!        ***********************
!        Compute the eigenvalues
!        ***********************
!
         lambda(1)   = abs(uMean - a_bar)
         lambda(2:4) = abs(uMean        )
         lambda(5)   = abs(uMean + a_bar)
!
!        Eigenvectors
!        ------------
         R1(:, 1) = (/ 1.0_RP, uMean-a_bar, vMean , wMean , h_bar-uMean*a_bar/)
         R1(:, 2) = (/ 1.0_RP, uMean      , vMean , wMean , 0.5_RP*V2abs     /)
         R1(:, 3) = (/ 0.0_RP, 0.0_RP     , 1.0_RP, 0.0_RP, vMean            /)
         R1(:, 4) = (/ 0.0_RP, 0.0_RP     , 0.0_RP, 1.0_RP, wMean            /)
         R1(:, 5) = (/ 1.0_RP, uMean+a_bar, vMean , wMean , h_bar+uMean*a_bar/)
!
!        Intensities
!        -----------
         T(1) = 0.5_RP * rhoLogMean * thermodynamics % invGamma
         T(2) = 2.0_RP * thermodynamics % gammaMinus1Div2g * rhoLogMean
         T(3) = pMean
         T(4) = pMean
         T(5) = T(1)
!
!        ****************
!        Compute the flux
!        ****************
!
!        Perform the average using the averaging function
!        ------------------------------------------------
         call AveragedState_Selector(QLRot, QRRot, pL, pR, invRhoL, invRhoR, flux_rot)
!
!        Compute the Roe stabilization
!        -----------------------------
         select case (whichAverage)
         case(SHIMA_AVG, DMC_AVG, DMC_HARMONIC_AVG, DMC_GEOMETRIC_AVG, PIROZZOLI_HARMONIC_AVG)
!
!           Same correction as for PI and KG, but with the largest acoustic eigenvalue, |u|+a
!           (Chandrashekar 2013, arXiv 1209.4994, Eq. 6.6). With u+a, the flux would depend on
!           which side of the face is the left one
!           ----------------------------------------------------------------------------------
            lambda(1) = max(lambda(1), lambda(5))
            lambda(5) = lambda(1)

         case(PIROZZOLI_AVG, KENNEDYGRUBER_AVG)
!
!           ***************************************************************************
!           Eigenvalue matrix is corrected for PI and KG variants, see Winters et. al.
!           "A comparative study on polynomial dealiasing and split form discontinuous
!           Galerkin schemes for under-resolved turbulence computations"
!           ***************************************************************************
!
            lambda(1) = lambda(5)
         end select

!       this reduces flops 
         do m = 1, 5
            proj(m) = 0.0_RP
            do n = 1, 5
               proj(m) = proj(m) + R1(n,m) * (EVR(n) - EVL(n))
            end do
         end do

         stab = 0.0_RP
         do l = 1, 5
            do m = 1, 5
               stab(l) = stab(l) + 0.5_RP * R1(l,m) * lambda(m) * T(m) * proj(m)
            end do
         end do
!
!        Compute the flux: apply the lambda stabilization here.
!        ----------------
         flux_rot = flux_rot - lambdaStab * stab
!
!        ************************************************
!        Return momentum equations to the cartesian frame
!        ************************************************
!
         flux(1,i,j) = flux_rot(1)
         flux(5,i,j) = flux_rot(5)
         flux(2,i,j) = nHat(1,i,j)*flux_rot(2) + t1(1,i,j)*flux_rot(3) + t2(1,i,j)*flux_rot(4)
         flux(3,i,j) = nHat(2,i,j)*flux_rot(2) + t1(2,i,j)*flux_rot(3) + t2(2,i,j)*flux_rot(4)
         flux(4,i,j) = nHat(3,i,j)*flux_rot(2) + t1(3,i,j)*flux_rot(3) + t2(3,i,j)*flux_rot(4)

         enddo
         enddo

      end subroutine MatrixDissipationRiemannSolver

      subroutine RoePikeRiemannSolver(Nx, Ny, QLeft, QRight, nHat, t1, t2, flux)
         use RiemannSolvers_NSKeywordsModule
         !$acc routine vector
         implicit none
         integer , intent(in)            :: Nx, Ny
         real(kind=RP), intent(in)       :: QLeft(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: QRight(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: nHat(1:NDIM, 0:Nx, 0:Ny), t1(NDIM, 0:Nx, 0:Ny), t2(NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(out)      :: flux(1:NCONS, 0:Nx, 0:Ny)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)  :: QLRot(5), QRRot(5), VL(NPRIM), VR(NPRIM), aL, aR, flux_rot(5)
         real(kind=RP)  :: dQ(5), lambda(5), K(5,5), V2abs, alpha(5), dLambda
         real(kind=RP)  :: rho, u, v, w, V2, H, a
         real(kind=RP)  :: stab(5)
         integer :: i,j,l
!
!        ********************
!        Perform the rotation
!        ********************
!
         !$acc loop vector collapse(2) private(QLRot, QRRot, VL, VR, dQ, lambda, K, alpha, stab, flux_rot)
         do j = 0, Ny
         do i = 0, Nx  
         
         QLRot(1) = QLeft(1,i,j)  ; QRRot(1) = QRight(1,i,j)

         QLRot(2) = QLeft (2,i,j) * nHat(1,i,j) + QLeft (3,i,j) * nHat(2,i,j) + QLeft (4,i,j) * nHat(3,i,j)
         QRRot(2) = QRight(2,i,j) * nHat(1,i,j) + QRight(3,i,j) * nHat(2,i,j) + QRight(4,i,j) * nHat(3,i,j)

         QLRot(3) = QLeft(2,i,j)  * t1(1,i,j) + QLeft(3,i,j)  * t1(2,i,j) + QLeft(4,i,j)  * t1(3,i,j)
         QRRot(3) = QRight(2,i,j) * t1(1,i,j) + QRight(3,i,j) * t1(2,i,j) + QRight(4,i,j) * t1(3,i,j)

         QLRot(4) = QLeft(2,i,j)  * t2(1,i,j) + QLeft(3,i,j)  * t2(2,i,j) + QLeft(4,i,j)  * t2(3,i,j)
         QRRot(4) = QRight(2,i,j) * t2(1,i,j) + QRight(3,i,j) * t2(2,i,j) + QRight(4,i,j) * t2(3,i,j)

         QLRot(5) = QLeft(5,i,j) ; QRRot(5) = QRight(5,i,j)
!
!        ***************************
!        Compute primitive variables
!        ***************************
!
         call getPrimitiveVariables(QLRot, VL)
         call getPrimitiveVariables(QRRot, VR)

         aL = sqrt(VL(IPA2))  ; aR = sqrt(VR(IPA2))
!
!        *********************
!        Compute Roe variables: [rho, u, v, w, H, a]
!        *********************
!
         call getRoeVariables(QLRot, QRRot, VL, VR, rho, u, v, w, V2, H, a)
!
!        Eigenvalues
!        -----------
         lambda(1)   = u-a
         lambda(2:4) = u
         lambda(5)   = u+a
!
!        Eigenvectors
!        ------------
         K(:,1) = (/ 1.0_RP, u-a, v, w, H-u*a /)
         K(:,2) = (/ 1.0_RP, u, v, w, 0.5_RP*V2 /)
         K(:,3) = (/ 0.0_RP, 0.0_RP, 1.0_RP, 0.0_RP, v /)
         K(:,4) = (/ 0.0_RP, 0.0_RP, 0.0_RP, 1.0_RP, w /)
         K(:,5) = (/ 1.0_RP, u+a, v, w, H+u*a /)
!
!        Projections
!        -----------
         alpha(1) = ((VR(IPP)-VL(IPP)) - rho * a * (VR(IPU)-VL(IPU)))/(2.0_RP * a * a)
         alpha(2) = (QRight(IRHO,i,j)-QLeft(IRHO,i,j)) - (VR(IPP)-VL(IPP))/(a*a)
         alpha(3) = rho * (VR(IPV)-VL(IPV))
         alpha(4) = rho * (VR(IPW)-VL(IPW))
         alpha(5) = ((VR(IPP)-VL(IPP)) + rho * a * (VR(IPU)-VL(IPU)))/(2.0_RP * a * a)
!
!        **********************
!        Perform an entropy fix. Here we use Van Leer's modification of Harten's entropy fix, derived
!        in: A. Harten, "High resolution schemes for hyperbolic conservation laws". To recover the
!        Harten entropy fix, set dLambda to 0.5
!        **********************
!
!        Wave #1
!        -------
         dLambda = max((VR(IPU)-aR) - (VL(IPU)-aL), 0.0_RP)
         if ( abs(lambda(1)) .ge. 2.0_RP * dLambda ) then
            lambda(1) = abs(lambda(1))

         else
            lambda(1) = POW2(lambda(1)) / (4.0_RP * dLambda) + dLambda

         end if
!
!        Wave #5
!        -------
         dLambda = max((VR(IPU)+aR) - (VL(IPU)+aL), 0.0_RP)
         if ( abs(lambda(5)) .ge. 2.0_RP * dLambda ) then
            lambda(5) = abs(lambda(5))

         else
            lambda(5) = POW2(lambda(5)) / (4.0_RP * dLambda) + dLambda

         end if
!
!        ****************
!        Compute the flux
!        ****************
!
!        Perform the average using the averaging function
!        ------------------------------------------------
         call AveragedState_Selector(QLRot, QRRot, VL(IPP), VR(IPP), VL(IPIRHO), VR(IPIRHO), flux_rot)

!
!        Compute the Roe stabilization
!        -----------------------------
         select case (whichAverage)
         case(SHIMA_AVG, DMC_AVG, DMC_HARMONIC_AVG, DMC_GEOMETRIC_AVG, PIROZZOLI_HARMONIC_AVG)
!
!           Same correction as for PI and KG, but with the largest acoustic eigenvalue, |u|+a
!           (Chandrashekar 2013, arXiv 1209.4994, Eq. 6.6). With u+a, the flux would depend on
!           which side of the face is the left one
!           ----------------------------------------------------------------------------------
            lambda(1) = max(lambda(1), lambda(5))
            lambda(5) = lambda(1)

         case(PIROZZOLI_AVG, KENNEDYGRUBER_AVG)
!
!           ***************************************************************************
!           Eigenvalue matrix is corrected for PI and KG variants, see Winters et. al.
!           "A comparative study on polynomial dealiasing and split form discontinuous
!           Galerkin schemes for under-resolved turbulence computations"
!           ***************************************************************************
!
            lambda(1) = lambda(5)
         end select

         stab = 0.0_RP
         do l = 1, 5
            stab = stab + 0.5_RP * alpha(l) * abs(lambda(l)) * K(:,l)
         end do
!
!        Compute the flux: apply the lambda stabilization here.
!        ----------------
         flux_rot = flux_rot - lambdaStab * stab
!
!        ************************************************
!        Return momentum equations to the cartesian frame
!        ************************************************
!
         flux(1,i,j) = flux_rot(1)
         flux(5,i,j) = flux_rot(5)
         flux(2,i,j) = nHat(1,i,j)*flux_rot(2) + t1(1,i,j)*flux_rot(3) + t2(1,i,j)*flux_rot(4)
         flux(3,i,j) = nHat(2,i,j)*flux_rot(2) + t1(2,i,j)*flux_rot(3) + t2(2,i,j)*flux_rot(4)
         flux(4,i,j) = nHat(3,i,j)*flux_rot(2) + t1(3,i,j)*flux_rot(3) + t2(3,i,j)*flux_rot(4)
               
         enddo
         enddo
      end subroutine RoePikeRiemannSolver

      subroutine LowDissipationRoeRiemannSolver(Nx, Ny, QLeft, QRight, nHat, t1, t2, flux)
!
!        ***********************************************************************
!           This version, presented by Oßwald et. al. [*], is a modification of
!           Roe-Pike solver, decreasing the velocity jumps intensity for low
!           Mach numbers. Normal velocities are scaled such that
!                         du <- z*du
!           where z tends to zero as the Mach number tends to zero. Precisely:
!                         z = min(1, max(ML, MR))
!
!           These normal velocities are just scaled to compute Roe dissipation's
!           intensities (alpha coefficients), not the fluxes (as in the original
!           Low dissipation method by Thornber et. al.)
!
!           * Oßwald et. al. L2Roe: a low dissipation version of Roe’s a
!              pproximate Riemann solver for low Mach numbers
!        ***********************************************************************
!
         use RiemannSolvers_NSKeywordsModule
         !$acc routine vector
         implicit none
         integer , intent(in)            :: Nx, Ny
         real(kind=RP), intent(in)       :: QLeft(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: QRight(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: nHat(1:NDIM, 0:Nx, 0:Ny), t1(NDIM, 0:Nx, 0:Ny), t2(NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(out)      :: flux(1:NCONS, 0:Nx, 0:Ny)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)  :: rhoL, rhouL, rhovL, rhowL, rhoeL, pL, rhoHL, rhoV2L, ML
         real(kind=RP)  :: rhoR, rhouR, rhovR, rhowR, rhoeR, pR, rhoHR, rhoV2R, MR
         real(kind=RP)  :: uL, vL, wL, uR, vR, wR, aL, aR, dLambda, z, du, dv, dw
         real(kind=RP)  :: dp
         real(kind=RP)  :: QLRot(5), QRRot(5)
         real(kind=RP)  :: sqrtRhoL, sqrtRhoR, invSumSqrtRhoLR
         real(kind=RP)  :: invSqrtRhoL, invSqrtRhoR, invRhoL, invRhoR
         real(kind=RP)  :: rho, u, v, w, H, a, dQ(5), lambda(5), K(5,5), V2abs, alpha(5)
         real(kind=RP)  :: stab(5), flux_rot(5)
         integer :: i,j,l
!
!        Rotate the variables to the face local frame using normal and tangent vectors
!        -----------------------------------------------------------------------------

         !$acc loop vector collapse(2) private(QLRot, QRRot, dQ, lambda, K, alpha, stab, flux_rot)
         do j = 0, Ny
         do i = 0, Nx    
         
         rhoL = QLeft(1,i,j)                  ; rhoR = QRight(1,i,j)
         invRhoL = 1.0_RP/ rhoL           ; invRhoR = 1.0_RP / rhoR
         sqrtRhoL = sqrt(rhoL)            ; sqrtRhoR = sqrt(rhoR)
         invSqrtRhoL = 1.0_RP / sqrtRhoL  ; invSqrtRhoR = 1.0_RP / sqrtRhoR
         invSumSqrtRhoLR = 1.0_RP / (sqrtRhoL + sqrtRhoR)

         rhouL = QLeft (2,i,j) * nHat(1,i,j) + QLeft (3,i,j) * nHat(2,i,j) + QLeft (4,i,j) * nHat(3,i,j)
         rhouR = QRight(2,i,j) * nHat(1,i,j) + QRight(3,i,j) * nHat(2,i,j) + QRight(4,i,j) * nHat(3,i,j)

         rhovL = QLeft(2,i,j)  * t1(1,i,j) + QLeft(3,i,j)  * t1(2,i,j) + QLeft(4,i,j)  * t1(3,i,j)
         rhovR = QRight(2,i,j) * t1(1,i,j) + QRight(3,i,j) * t1(2,i,j) + QRight(4,i,j) * t1(3,i,j)

         rhowL = QLeft(2,i,j)  * t2(1,i,j) + QLeft(3,i,j)  * t2(2,i,j) + QLeft(4,i,j)  * t2(3,i,j)
         rhowR = QRight(2,i,j) * t2(1,i,j) + QRight(3,i,j) * t2(2,i,j) + QRight(4,i,j) * t2(3,i,j)

         rhoeL = QLeft(5,i,j) ; rhoeR = QRight(5,i,j)

         uL = rhouL * invRhoL    ; uR = rhouR * invRhoR
         vL = rhovL * invRhoL    ; vR = rhovR * invRhoR
         wL = rhowL * invRhoL    ; wR = rhowR * invRhoR

         rhoV2L = (POW2(uL) + POW2(vL) + POW2(wL)) * rhoL
         rhoV2R = (POW2(uR) + POW2(vR) + POW2(wR)) * rhoR
!
!        Compute the enthalpy: here defined as rhoH = gogm1 p + 0.5 rho V^2
!        --------------------
         rhoHL = thermodynamics % gamma*rhoeL - 0.5_RP*thermodynamics % gammaMinus1*rhoV2L
         rhoHR = thermodynamics % gamma*rhoeR - 0.5_RP*thermodynamics % gammaMinus1*rhoV2R

         pL = thermodynamics % gammaMinus1 * (rhoeL - 0.5_RP * rhoV2L)
         pR = thermodynamics % gammaMinus1 * (rhoeR - 0.5_RP * rhoV2R)

         aL = sqrt(thermodynamics % gamma * pL * invRhoL)
         aR = sqrt(thermodynamics % gamma * pR * invRhoR)
!
!        Compute Roe - Pike variables
!        ----------------------------
         rho = sqrtRhoL * sqrtRhoR
         u = (invSqrtRhoL * rhouL + invSqrtRhoR * rhouR) * invSumSqrtRhoLR
         v = (invSqrtRhoL * rhovL + invSqrtRhoR * rhovR) * invSumSqrtRhoLR
         w = (invSqrtRhoL * rhowL + invSqrtRhoR * rhowR) * invSumSqrtRhoLR
         H = (invSqrtRhoL * rhoHL + invSqrtRhoR * rhoHR) * invSumSqrtRhoLR
         V2abs = POW2(u) + POW2(v) + POW2(w)
         a = sqrt(thermodynamics % gammaMinus1*(H - 0.5_RP*V2abs))
!
!        Eigenvalues
!        -----------
         lambda(1)   = u-a
         lambda(2:4) = u
         lambda(5)   = u+a
!
!        Eigenvectors
!        ------------
         K(:,1) = (/ 1.0_RP, u-a, v, w, H-u*a /)
         K(:,2) = (/ 1.0_RP, u, v, w, 0.5_RP*V2abs /)
         K(:,3) = (/ 0.0_RP, 0.0_RP, 1.0_RP, 0.0_RP, v /)
         K(:,4) = (/ 0.0_RP, 0.0_RP, 0.0_RP, 1.0_RP, w /)
         K(:,5) = (/ 1.0_RP, u+a, v, w, H+u*a /)
!
!        Projections
!        -----------
!
!        ----------------------------------------------------------------------------
!        Low dissipation Roe-Pike Riemann solver: Reduce the dissipation associated
!        to the jump in normal velocity. See Obwald et. al. L2Roe: a low dissipation
!        version of Roe’s approximate Riemann solver for low Mach numbers
!        ----------------------------------------------------------------------------

         ML = abs(uL) / aL    ; MR = abs(uR) / aR
         z  = min(1.0_RP, max(ML,MR))

         du = z * (uR - uL)
         dv = z * (vR - vL)
         dw = z * (wR - wL)
         dp = pR - pL

         alpha(1) = (dp - rho * a * du)/(2.0_RP * a * a)
         alpha(2) = (rhoR-rhoL) - dp/(a*a)
         alpha(3) = rho * dv
         alpha(4) = rho * dw
         alpha(5) = (dp + rho * a * du)/(2.0_RP * a * a)
!
!        **********************
!        Perform an entropy fix. Here we use Van Leer's modification of Harten's entropy fix, derived
!        in: A. Harten, "High resolution schemes for hyperbolic conservation laws". To recover the
!        Harten entropy fix, set dLambda to 0.5
!        **********************
!
!        Wave #1
!        -------
         dLambda = max((uR-aR) - (uL-aL), 0.0_RP)
         if ( abs(lambda(1)) .ge. 2.0_RP * dLambda ) then
            lambda(1) = abs(lambda(1))

         else
            lambda(1) = POW2(lambda(1)) / (4.0_RP * dLambda) + dLambda

         end if
!
!        Wave #5
!        -------
         dLambda = max((uR+aR) - (uL+aL), 0.0_RP)
         if ( abs(lambda(5)) .ge. 2.0_RP * dLambda ) then
            lambda(5) = abs(lambda(5))

         else
            lambda(5) = POW2(lambda(5)) / (4.0_RP * dLambda) + dLambda

         end if
!
!        ****************
!        Compute the flux
!        ****************
!
!        Perform the average using the averaging function
!        ------------------------------------------------
         QLRot = (/ rhoL, rhouL, rhovL, rhowL, rhoeL /)
         QRRot = (/ rhoR, rhouR, rhovR, rhowR, rhoeR /)
         call AveragedState_Selector(QLRot, QRRot, pL, pR, invRhoL, invRhoR, flux_rot)
!
!        Compute the Roe stabilization
!        -----------------------------
         select case (whichAverage)
         case(SHIMA_AVG, DMC_AVG, DMC_HARMONIC_AVG, DMC_GEOMETRIC_AVG, PIROZZOLI_HARMONIC_AVG)
!
!           Same correction as for PI and KG, but with the largest acoustic eigenvalue, |u|+a
!           (Chandrashekar 2013, arXiv 1209.4994, Eq. 6.6). With u+a, the flux would depend on
!           which side of the face is the left one
!           ----------------------------------------------------------------------------------
            lambda(1) = max(lambda(1), lambda(5))
            lambda(5) = lambda(1)

         case(PIROZZOLI_AVG, KENNEDYGRUBER_AVG)
!
!           ***************************************************************************
!           Eigenvalue matrix is corrected for PI and KG variants, see Winters et. al.
!           "A comparative study on polynomial dealiasing and split form discontinuous
!           Galerkin schemes for under-resolved turbulence computations"
!           ***************************************************************************
!
            lambda(1) = lambda(5)
         end select

         stab = 0.0_RP
         do l = 1, 5
            stab = stab + 0.5_RP * alpha(l) * abs(lambda(l)) * K(:,l)
         end do
!
!        Compute the flux: apply the lambda stabilization here.
!        ----------------
         flux_rot = flux_rot - lambdaStab * stab
!
!        ************************************************
!        Return momentum equations to the cartesian frame
!        ************************************************
!
         flux(1,i,j) = flux_rot(1)
         flux(5,i,j) = flux_rot(5)
         flux(2,i,j) = nHat(1,i,j)*flux_rot(2) + t1(1,i,j)*flux_rot(3) + t2(1,i,j)*flux_rot(4)
         flux(3,i,j) = nHat(2,i,j)*flux_rot(2) + t1(2,i,j)*flux_rot(3) + t2(2,i,j)*flux_rot(4)
         flux(4,i,j) = nHat(3,i,j)*flux_rot(2) + t1(3,i,j)*flux_rot(3) + t2(3,i,j)*flux_rot(4)
         enddo
         enddo

      end subroutine LowDissipationRoeRiemannSolver

      subroutine ViscousNSRiemannSolver(Nx, Ny, QLeft, QRight, nHat, t1, t2, flux)
!
!        ***********************************************************************
!           This solver is designed such that it mimics the dissipation
!           introduced by compressible Navier-Stokes terms
!        ***********************************************************************
!
         use RiemannSolvers_NSKeywordsModule
         !$acc routine vector
         implicit none
         integer , intent(in)            :: Nx, Ny
         real(kind=RP), intent(in)       :: QLeft(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: QRight(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: nHat(1:NDIM, 0:Nx, 0:Ny), t1(NDIM, 0:Nx, 0:Ny), t2(NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(out)      :: flux(1:NCONS, 0:Nx, 0:Ny)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)  :: rhoL, rhouL, rhovL, rhowL, rhoeL, pL, rhoHL, rhoV2L, ML, TL
         real(kind=RP)  :: rhoR, rhouR, rhovR, rhowR, rhoeR, pR, rhoHR, rhoV2R, MR, TR
         real(kind=RP)  :: uL, vL, wL, uR, vR, wR, aL, aR, dLambda, z, du, dv, dw
         real(kind=RP)  :: dp
         real(kind=RP)  :: QLRot(5), QRRot(5)
         real(kind=RP)  :: sqrtRhoL, sqrtRhoR, invSumSqrtRhoLR
         real(kind=RP)  :: invSqrtRhoL, invSqrtRhoR, invRhoL, invRhoR
         real(kind=RP)  :: rho, u, v, w, H, a, lambda(5), V2abs, tau(3,3)
         real(kind=RP)  :: stab(5), kappa, flux_rot(5)
         real(kind=RP)  :: divV
         integer :: i,j
!
!        Rotate the variables to the face local frame using normal and tangent vectors
!        -----------------------------------------------------------------------------

         !$acc loop vector collapse(2) private(QLRot, QRRot, lambda, tau, stab, flux_rot)
         do j = 0, Ny
         do i = 0, Nx    

         rhoL = QLeft(1,i,j)                  
         rhoR = QRight(1,i,j)
         invRhoL = 1.0_RP / rhoL           
         invRhoR = 1.0_RP / rhoR
         sqrtRhoL = sqrt(rhoL)            
         sqrtRhoR = sqrt(rhoR)
         invSqrtRhoL = 1.0_RP / sqrtRhoL  
         invSqrtRhoR = 1.0_RP / sqrtRhoR
         invSumSqrtRhoLR = 1.0_RP / (sqrtRhoL + sqrtRhoR)

         rhouL = QLeft (2,i,j) * nHat(1,i,j) + QLeft (3,i,j) * nHat(2,i,j) + QLeft (4,i,j) * nHat(3,i,j)
         rhouR = QRight(2,i,j) * nHat(1,i,j) + QRight(3,i,j) * nHat(2,i,j) + QRight(4,i,j) * nHat(3,i,j)

         rhovL = QLeft(2,i,j)  * t1(1,i,j) + QLeft(3,i,j)  * t1(2,i,j) + QLeft(4,i,j)  * t1(3,i,j)
         rhovR = QRight(2,i,j) * t1(1,i,j) + QRight(3,i,j) * t1(2,i,j) + QRight(4,i,j) * t1(3,i,j)

         rhowL = QLeft(2,i,j)  * t2(1,i,j) + QLeft(3,i,j)  * t2(2,i,j) + QLeft(4,i,j)  * t2(3,i,j)
         rhowR = QRight(2,i,j) * t2(1,i,j) + QRight(3,i,j) * t2(2,i,j) + QRight(4,i,j) * t2(3,i,j)

         rhoeL = QLeft(5,i,j) ; rhoeR = QRight(5,i,j)

         uL = rhouL * invRhoL   
         uR = rhouR * invRhoR
         vL = rhovL * invRhoL    
         vR = rhovR * invRhoR
         wL = rhowL * invRhoL    
         wR = rhowR * invRhoR

         rhoV2L = (POW2(uL) + POW2(vL) + POW2(wL)) * rhoL
         rhoV2R = (POW2(uR) + POW2(vR) + POW2(wR)) * rhoR
!
!        Compute the enthalpy: here defined as rhoH = gogm1 p + 0.5 rho V^2
!        --------------------
         rhoHL = thermodynamics % gamma*rhoeL - 0.5_RP*thermodynamics % gammaMinus1*rhoV2L
         rhoHR = thermodynamics % gamma*rhoeR - 0.5_RP*thermodynamics % gammaMinus1*rhoV2R

         pL = thermodynamics % gammaMinus1 * (rhoeL - 0.5_RP * rhoV2L)
         pR = thermodynamics % gammaMinus1 * (rhoeR - 0.5_RP * rhoV2R)

         aL = sqrt(thermodynamics % gamma * pL * invRhoL)
         aR = sqrt(thermodynamics % gamma * pR * invRhoR)
!
!        Compute Roe - Pike variables
!        ----------------------------
         rho = sqrtRhoL * sqrtRhoR
         u = (invSqrtRhoL * rhouL + invSqrtRhoR * rhouR) * invSumSqrtRhoLR
         v = (invSqrtRhoL * rhovL + invSqrtRhoR * rhovR) * invSumSqrtRhoLR
         w = (invSqrtRhoL * rhowL + invSqrtRhoR * rhowR) * invSumSqrtRhoLR
         H = (invSqrtRhoL * rhoHL + invSqrtRhoR * rhoHR) * invSumSqrtRhoLR
         V2abs = POW2(u) + POW2(v) + POW2(w)
         a = sqrt(thermodynamics % gammaMinus1*(H - 0.5_RP*V2abs))
!
!        Eigenvalues
!        -----------
         lambda(1)   = u-a
         lambda(2:4) = u
         lambda(5)   = u+a
!
!        **********************
!        Perform an entropy fix. Here we use Van Leer's modification of Harten's entropy fix, derived
!        in: A. Harten, "High resolution schemes for hyperbolic conservation laws". To recover the
!        Harten entropy fix, set dLambda to 0.5
!        **********************
!
!        Wave #1
!        -------
         dLambda = max((uR-aR) - (uL-aL), 0.0_RP)
         if ( abs(lambda(1)) .ge. 2.0_RP * dLambda ) then
            lambda(1) = abs(lambda(1))

         else
            lambda(1) = POW2(lambda(1)) / (4.0_RP * dLambda) + dLambda

         end if
!
!        Wave #5
!        -------
         dLambda = max((uR+aR) - (uL+aL), 0.0_RP)
         if ( abs(lambda(5)) .ge. 2.0_RP * dLambda ) then
            lambda(5) = abs(lambda(5))

         else
            lambda(5) = POW2(lambda(5)) / (4.0_RP * dLambda) + dLambda

         end if
!
!        ****************
!        Compute the flux
!        ****************
!
!        Perform the average using the averaging function
!        ------------------------------------------------
         QLRot = (/ rhoL, rhouL, rhovL, rhowL, rhoeL /)
         QRRot = (/ rhoR, rhouR, rhovR, rhowR, rhoeR /)
         call AveragedState_Selector(QLRot, QRRot, pL, pR, invRhoL, invRhoR, flux(:,i,j))
!
!        Compute the stabilization
!        -------------------------
         select case (whichAverage)
         case(PIROZZOLI_AVG, KENNEDYGRUBER_AVG)
!
!           ***************************************************************************
!           Eigenvalue matrix is corrected for PI and KG variants, see Winters et. al.
!           "A comparative study on polynomial dealiasing and split form discontinuous
!           Galerkin schemes for under-resolved turbulence computations"
!           ***************************************************************************
!
            lambda(1) = lambda(5)
         end select
!
!        Use the non-rotated velocities
!        ------------------------------
         uL = QLeft(2,i,j) / QLeft(1,i,j)   ;     uR = QRight(2,i,j) / QRight(1,i,j)
         vL = QLeft(3,i,j) / QLeft(1,i,j)   ;     vR = QRight(3,i,j) / QRight(1,i,j)
         wL = QLeft(4,i,j) / QLeft(1,i,j)   ;     wR = QRight(4,i,j) / QRight(1,i,j)

         u = 0.5_RP * (uL + uR)
         v = 0.5_RP * (vL + vR)
         w = 0.5_RP * (wL + wR)

         divV = (uR-uL)*nHat(1,i,j) + (vR-vL)*nHat(2,i,j) + (wR-wL)*nHat(3,i,j)

         tau(1,1) = 2.0_RP * (uR-uL)*nHat(1,i,j) - (1.0_RP/3.0_RP) * divV
         tau(2,2) = 2.0_RP * (vR-vL)*nHat(2,i,j) - (1.0_RP/3.0_RP) * divV
         tau(3,3) = 2.0_RP * (wR-wL)*nHat(3,i,j) - (1.0_RP/3.0_RP) * divV

         tau(1,2) = (uR-uL)*nHat(2,i,j) + (vR-vL)*nHat(1,i,j)
         tau(1,3) = (uR-uL)*nHat(3,i,j) + (wR-wL)*nHat(1,i,j)
         tau(2,3) = (vR-vL)*nHat(3,i,j) + (wR-wL)*nHat(2,i,j)

         tau(2,1) = tau(1,2)
         tau(3,1) = tau(1,3)
         tau(3,2) = tau(2,3)
!
!        Compute thermal diffusivity
!        ---------------------------
         call getThermalConductivity(1.0_RP,3.0_RP / 4.0_RP, kappa)
         call equationOfState(pL, rhoL, TL)
         call equationOfState(pR, rhoR, TR)

         stab(1) = 0.0_RP
         stab(2) = maxval(abs(lambda)) * (tau(1,1)*nHat(1,i,j) + tau(1,2)*nHat(2,i,j) + tau(1,3)*nHat(3,i,j))
         stab(3) = maxval(abs(lambda)) * (tau(2,1)*nHat(1,i,j) + tau(2,2)*nHat(2,i,j) + tau(2,3)*nHat(3,i,j))
         stab(4) = maxval(abs(lambda)) * (tau(3,1)*nHat(1,i,j) + tau(3,2)*nHat(2,i,j) + tau(3,3)*nHat(3,i,j))
         stab(5) = maxval(abs(lambda)) *(( u * tau(1,1) + v*tau(1,2) + w*tau(1,3) ) * nHat(1,i,j) &
                                       + ( u * tau(2,1) + v*tau(2,2) + w*tau(2,3) ) * nHat(2,i,j) &
                                       + ( u * tau(3,1) + v*tau(3,2) + w*tau(3,3) ) * nHat(3,i,j) + kappa * (TR-TL))
!
!        ************************************************
!        Return momentum equations to the cartesian frame
!        ************************************************
!
         flux_rot    = flux(:,i,j)
         flux(2,i,j) = nHat(1,i,j)*flux_rot(2) + t1(1,i,j)*flux_rot(3) + t2(1,i,j)*flux_rot(4)
         flux(3,i,j) = nHat(2,i,j)*flux_rot(2) + t1(2,i,j)*flux_rot(3) + t2(2,i,j)*flux_rot(4)
         flux(4,i,j) = nHat(3,i,j)*flux_rot(2) + t1(3,i,j)*flux_rot(3) + t2(3,i,j)*flux_rot(4)

!
!        Compute the flux: apply the lambda stabilization here.
!        ----------------
         flux(:,i,j) = flux(:,i,j) - lambdaStab * stab

         enddo
         enddo
         
      end subroutine ViscousNSRiemannSolver
!
!////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE LxFRiemannSolver( Nx, Ny, QLeft, QRight, nHat, t1, t2, flux )
         !$acc routine vector
         implicit none!
!        ---------
!        Arguments
!        ---------
!
         integer , intent(in)            :: Nx, Ny
         real(kind=RP), intent(in)       :: QLeft(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: QRight(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: nHat(1:NDIM, 0:Nx, 0:Ny), t1(1:NDIM, 0:Nx, 0:Ny), t2(1:NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(inout)    :: flux(1:NCONS, 0:Nx, 0:Ny)
!
!        ---------------
!        Local Variables
!        ---------------
!
!
         real(kind=RP)  :: rhoL, rhouL, rhovL, rhowL, rhoeL, pL, aL, rhoV2L
         real(kind=RP)  :: rhoR, rhouR, rhovR, rhowR, rhoeR, pR, aR, rhoV2R
         real(kind=RP)  :: QLRot(5), QRRot(5), flux_rot(5)
         real(kind=RP)  :: invRhoL, invRhoR
         real(kind=RP)  :: lambda, stab(5)
         integer :: i,j
!
!        Rotate the variables to the face local frame using normal and tangent vectors
!        -----------------------------------------------------------------------------
         !$acc loop vector collapse(2) private(QLRot, QRRot, flux_rot, stab)
         do j = 0, Ny
         do i = 0, Nx    

            rhoL = QLeft(1,i,j)              
            rhoR = QRight(1,i,j)
            invRhoL = 1.0_RP/ rhoL           
            invRhoR = 1.0_RP/ rhoR

            rhouL = QLeft(2,i,j)  * nHat(1,i,j) + QLeft(3,i,j)  * nHat(2,i,j) + QLeft(4,i,j)  * nHat(3,i,j)
            rhouR = QRight(2,i,j) * nHat(1,i,j) + QRight(3,i,j) * nHat(2,i,j) + QRight(4,i,j) * nHat(3,i,j)

            rhovL = QLeft(2,i,j)  * t1(1,i,j) + QLeft(3,i,j)  * t1(2,i,j) + QLeft(4,i,j)  * t1(3,i,j)
            rhovR = QRight(2,i,j) * t1(1,i,j) + QRight(3,i,j) * t1(2,i,j) + QRight(4,i,j) * t1(3,i,j)

            rhowL = QLeft(2,i,j)  * t2(1,i,j) + QLeft(3,i,j)  * t2(2,i,j) + QLeft(4,i,j)  * t2(3,i,j)
            rhowR = QRight(2,i,j) * t2(1,i,j) + QRight(3,i,j) * t2(2,i,j) + QRight(4,i,j) * t2(3,i,j)

            rhoV2L = (POW2(rhouL) + POW2(rhovL) + POW2(rhowL)) * invRhoL
            rhoV2R = (POW2(rhouR) + POW2(rhovR) + POW2(rhowR)) * invRhoR

            rhoeL = QLeft(5,i,j) 
            rhoeR = QRight(5,i,j)

            pL = thermodynamics % gammaMinus1 * (rhoeL - 0.5_RP * rhoV2L)
            pR = thermodynamics % gammaMinus1 * (rhoeR - 0.5_RP * rhoV2R)

            aL = sqrt(thermodynamics % gamma * pL * invRhoL)
            aR = sqrt(thermodynamics % gamma * pR * invRhoR)
!
!        Eigenvalues: lambda = max(|uL|,|uR|) + max(aL,aR)
!        -----------
            !!!    lambda = max(abs(rhouL*invRhoL),abs(rhouR*invRhoR)) + max(aL, aR)   ! This is a more dissipative version (not consistent with the Jacobian below)
            lambda = max(abs(rhouL*invRhoL) + aL,abs(rhouR*invRhoR) + aR)
!
!        ****************
!        Compute the flux
!        ****************
!
!        Perform the average using the averaging function
!        ------------------------------------------------
            QLRot = (/ rhoL, rhouL, rhovL, rhowL, rhoeL /)
            QRRot = (/ rhoR, rhouR, rhovR, rhowR, rhoeR /)
            call AveragedState_Selector(QLRot, QRRot, pL, pR, invRhoL, invRhoR, flux_rot)
!
!        Compute the Lax-Friedrichs stabilization
!        ----------------------------------------
            stab = 0.5_RP * lambda * (QRRot - QLRot)
!
!        Compute the flux: apply the lambda stabilization here.
!        ----------------
            flux_rot = flux_rot - lambdaStab * stab
!
!        ************************************************
!        Return momentum equations to the cartesian frame
!        ************************************************
!
            flux(1,i,j) = flux_rot(1)
            flux(5,i,j) = flux_rot(5)

            flux(2,i,j) = nHat(1,i,j)*flux_rot(2) + t1(1,i,j)*flux_rot(3) + t2(1,i,j)*flux_rot(4)
            flux(3,i,j) = nHat(2,i,j)*flux_rot(2) + t1(2,i,j)*flux_rot(3) + t2(2,i,j)*flux_rot(4)
            flux(4,i,j) = nHat(3,i,j)*flux_rot(2) + t1(3,i,j)*flux_rot(3) + t2(3,i,j)*flux_rot(4)  

         enddo
         enddo 
         
      END SUBROUTINE LxFRiemannSolver

      SUBROUTINE u_dissRiemannSolver( Nx, Ny, QLeft, QRight, nHat, t1, t2, flux )
         !$acc routine vector
         implicit none
!
!        ---------
!        Arguments
!        ---------
!
         integer , intent(in)            :: Nx, Ny
         real(kind=RP), intent(in)       :: QLeft(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: QRight(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: nHat(1:NDIM, 0:Nx, 0:Ny), t1(NDIM, 0:Nx, 0:Ny), t2(NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(out)      :: flux(1:NCONS, 0:Nx, 0:Ny)
!
!        ---------------
!        Local Variables
!        ---------------
!
!
         real(kind=RP)  :: rhoL, rhouL, rhovL, rhowL, rhoeL, pL, aL, rhoV2L
         real(kind=RP)  :: rhoR, rhouR, rhovR, rhowR, rhoeR, pR, aR, rhoV2R
         real(kind=RP)  :: QLRot(5), QRRot(5)
         real(kind=RP)  :: invRhoL, invRhoR
         real(kind=RP)  :: lambda, stab(5), flux_rot(5)
         integer :: i,j
!
!        Rotate the variables to the face local frame using normal and tangent vectors
!        -----------------------------------------------------------------------------
         
         !$acc loop vector collapse(2) private(QLRot, QRRot, stab, flux_rot)
         do j = 0, Ny
         do i = 0, Nx     
         
         rhoL = QLeft(1,i,j)                  ; rhoR = QRight(1,i,j)
         invRhoL = 1.0_RP/ rhoL           ; invRhoR = 1.0_RP / rhoR

         rhouL = QLeft(2,i,j)  * nHat(1,i,j) + QLeft(3,i,j)  * nHat(2,i,j) + QLeft(4,i,j)  * nHat(3,i,j)
         rhouR = QRight(2,i,j) * nHat(1,i,j) + QRight(3,i,j) * nHat(2,i,j) + QRight(4,i,j) * nHat(3,i,j)

         rhovL = QLeft(2,i,j)  * t1(1,i,j) + QLeft(3,i,j)  * t1(2,i,j) + QLeft(4,i,j)  * t1(3,i,j)
         rhovR = QRight(2,i,j) * t1(1,i,j) + QRight(3,i,j) * t1(2,i,j) + QRight(4,i,j) * t1(3,i,j)

         rhowL = QLeft(2,i,j)  * t2(1,i,j) + QLeft(3,i,j)  * t2(2,i,j) + QLeft(4,i,j)  * t2(3,i,j)
         rhowR = QRight(2,i,j) * t2(1,i,j) + QRight(3,i,j) * t2(2,i,j) + QRight(4,i,j) * t2(3,i,j)

         rhoV2L = (POW2(rhouL) + POW2(rhovL) + POW2(rhowL)) * invRhoL
         rhoV2R = (POW2(rhouR) + POW2(rhovR) + POW2(rhowR)) * invRhoR

         rhoeL = QLeft(5,i,j) ; rhoeR = QRight(5,i,j)

         pL = thermodynamics % gammaMinus1 * (rhoeL - 0.5_RP * rhoV2L)
         pR = thermodynamics % gammaMinus1 * (rhoeR - 0.5_RP * rhoV2R)

         aL = sqrt(thermodynamics % gamma * pL * invRhoL)
         aR = sqrt(thermodynamics % gamma * pR * invRhoR)
!
!        Eigenvalues: lambda = max(|uL|,|uR|)
!        -----------
         lambda = max(abs(rhouL*invRhoL),abs(rhouR*invRhoR))
!
!        ****************
!        Compute the flux
!        ****************
!
!        Perform the average using the averaging function
!        ------------------------------------------------
         QLRot = (/ rhoL, rhouL, rhovL, rhowL, rhoeL /)
         QRRot = (/ rhoR, rhouR, rhovR, rhowR, rhoeR /)
         call AveragedState_Selector(QLRot, QRRot, pL, pR, invRhoL, invRhoR, flux_rot)
!
!        Compute the Lax-Friedrichs stabilization
!        ----------------------------------------
         stab = 0.5_RP * lambda * (QRRot - QLRot)
!
!        Compute the flux: apply the lambda stabilization here.
!        ----------------
         flux_rot = flux_rot - lambdaStab * stab
!
!        ************************************************
!        Return momentum equations to the cartesian frame
!        ************************************************
!
         flux(1,i,j) = flux_rot(1)
         flux(5,i,j) = flux_rot(5)
         flux(2,i,j) = nHat(1,i,j)*flux_rot(2) + t1(1,i,j)*flux_rot(3) + t2(1,i,j)*flux_rot(4)
         flux(3,i,j) = nHat(2,i,j)*flux_rot(2) + t1(2,i,j)*flux_rot(3) + t2(2,i,j)*flux_rot(4)
         flux(4,i,j) = nHat(3,i,j)*flux_rot(2) + t1(3,i,j)*flux_rot(3) + t2(3,i,j)*flux_rot(4)         
         enddo
         enddo

      END SUBROUTINE u_dissRiemannSolver

!
!     ////////////////////////////////////////////////////////////////////////////////////////
!
!     ---------------------------------------------
!     Jacobian of the Lax-Friedrichs numerical flux
!     ---------------------------------------------
      subroutine LxFRiemannSolver_dFdQ(ql,qr,nHat,dfdq_num,side)
         implicit none
         !--------------------------------------------
         real(kind=RP), intent (in)  :: ql(NCONS)                 !<  Current solution on the left
         real(kind=RP), intent (in)  :: qr(NCONS)                 !<  Current solution on the right
         real(kind=RP), intent (in)  :: nHat(NDIM)                !<  Normal vector
         real(kind=RP), intent(out)  :: dfdq_num(NCONS,NCONS)     !>  Numerical flux Jacobian
         integer      , intent (in)  :: side                      !<  Either LEFT or RIGHT
         !--------------------------------------------
         real(kind=RP), dimension(NCONS,NCONS) :: dfdq,dgdq,dhdq  ! Flux Jacobians in every direction
         real(kind=RP) :: lambda    ! Lax-Friedrichs constant (penalty term for jump)
         real(kind=RP) :: lambdaL   ! Lax-Friedrichs constant on the left
         real(kind=RP) :: lambdaR   ! Lax-Friedrichs constant on the right
         REAL(KIND=RP) :: ul, vl, wl, pL, velL, aL, srhoL, rhoV2L   ! Quantities on the left
         REAL(KIND=RP) :: ur, vr, wr, pR, velR, aR, srhoR, rhoV2R   ! Quantities on the right
         real(kind=RP) :: dvn_dq(NCONS)                  ! Derivative of the normal velocity
         real(kind=RP) :: da_dq (NCONS)                  ! Derivative of the speed of sound
         real(kind=RP) :: dlambda_dq     (1,NCONS)       ! Derivative of Lax-Friedrichs constant (row matrix)
         real(kind=RP) :: q_jump     (NCONS,1)           ! Solution jump (column matrix)
         real(kind=RP) :: lambdaTerm (NCONS,NCONS)       ! Matrix contribution of lambda terms
         integer       :: i                              ! Counter
         !--------------------------------------------

         srhoL = 1._RP / ql(IRHO)
         ul = ql(IRHOU) * srhoL
         vl = ql(IRHOV) * srhoL
         wl = ql(IRHOW) * srhoL
         rhoV2L = srhoL * (ql(IRHOU)**2 + ql(IRHOV)**2 + ql(IRHOW)**2)
         pL = thermodynamics % gammaMinus1 * (ql(IRHOE) - 0.5d0 * rhoV2L)

         srhoR = 1._RP / qr(IRHO)
         ur = qr(IRHOU) * srhoR
         vr = qr(IRHOV) * srhoR
         wr = qr(IRHOW) * srhoR
         rhoV2R = srhoR * (qr(IRHOU)**2 + qr(IRHOV)**2 + qr(IRHOW)**2)
         pR = thermodynamics % gammaMinus1 * (qr(IRHOE) - 0.5d0 * rhoV2R)

         velL = nHat(1)*ul + nHat(2)*vl + nHat(3)*wl
         velR = nHat(1)*ur + nHat(2)*vr + nHat(3)*wr
         aL = SQRT( thermodynamics % gamma*pL * srhoL )
         aR = SQRT( thermodynamics % gamma*pR * srhoR )

         lambdaL = abs(velL) + aL
         lambdaR = abs(velR) + aR
         lambda  = max(lambdaL,lambdaR)

!
!        Compute matricial terms depending on side
!        -----------------------------------------

         select case(side)
            case(LEFT)
               call InviscidJacobian(ql,dfdq,dgdq,dhdq)

               if (lambdaL .ge. lambdaR) then

                  dvn_dq = (/ -velL * srhoL, nHat(1) * srhoL, nHat(2) * srhoL, nHat(3) * srhoL, 0._RP /)
                  da_dq  = (/ ( rhoV2L -ql(IRHOE) )*srhoL**2 , -ul * srhoL , -vl * srhoL , -wl * srhoL , srhoL /) * &
                                                                                                thermodynamics % gamma * thermodynamics % gammaMinus1 / (2._RP * aL)
                  dlambda_dq(1,:) = sign(1._RP,velL) * dvn_dq + da_dq
                  q_jump    (:,1) = ql - qr

                  lambdaTerm = matmul(q_jump, dlambda_dq)
               else
                  lambdaTerm = 0._RP
               end if

               ! Shift with lambda
               do i = 1, NCONS
                  lambdaTerm(i,i) = lambdaTerm(i,i) + lambda
               end do

            case(RIGHT)
               call InviscidJacobian(qr,dfdq,dgdq,dhdq)

               if (lambdaR .gt. lambdaL) then

                  dvn_dq = (/ -velR * srhoR, nHat(1) * srhoR, nHat(2) * srhoR, nHat(3) * srhoR, 0._RP /)
                  da_dq  = (/ ( rhoV2R - qr(IRHOE) )*srhoR**2 , -ur * srhoR , -vr * srhoR , -wr * srhoR , srhoR /) * &
                                                                                                thermodynamics % gamma * thermodynamics % gammaMinus1 / (2._RP * aR)
                  dlambda_dq(1,:) = sign(1._RP,velR) * dvn_dq + da_dq
                  q_jump    (:,1) = ql - qr

                  lambdaTerm = matmul(q_jump, dlambda_dq)
               else
                  lambdaTerm = 0._RP
               end if

               ! Shift with lambda
               do i = 1, NCONS
                  lambdaTerm(i,i) = lambdaTerm(i,i) - lambda
               end do

            case default
               error stop 'LxFRiemannSolver_dFdQ: side must be LEFT or RIGHT'
         end select

!
!        Apply the lambda stabilization
!        ------------------------------
         lambdaTerm = lambdaTerm * lambdaStab

!
!        Finish up
!        ---------
         dfdq_num = 0.5_RP * (dfdq * nHat(1) + dgdq * nHat(2) + dhdq * nHat(3) + lambdaTerm)

      end subroutine LxFRiemannSolver_dFdQ
!
!     ////////////////////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE RoeRiemannSolver( Nx, Ny, QLeft, QRight, nHat, t1, t2, flux )
!
!        **************************************************************
!           This Roe Riemann solver implementation does not uses the
!           averaging function, nor the lambda stabilization
!        **************************************************************
!
         !$acc routine vector
         implicit none
!
!        ---------
!        Arguments
!        ---------
!
         integer , intent(in)            :: Nx, Ny
         real(kind=RP), intent(in)       :: QLeft(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: QRight(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: nHat(1:NDIM, 0:Nx, 0:Ny), t1(NDIM, 0:Nx, 0:Ny), t2(NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(out)      :: flux(1:NCONS, 0:Nx, 0:Ny)
!
!        ---------------
!        Local Variables
!        ---------------
!
!
         REAL(KIND=RP) :: rho , rhou , rhov , rhow  , rhoe
         REAL(KIND=RP) :: rhon, rhoun, rhovn, rhown , rhoen
         REAL(KIND=RP) :: ul  , vl   , wl   , pleft , ql  , hl  , betal
         REAL(KIND=RP) :: ur  , vr   , wr   , pright, qr  , hr  , betar
         REAL(KIND=RP) :: rtd , utd  , vtd  , wtd   , htd , atd2, atd, qtd
         REAL(KIND=RP) :: dw1 , sp1  , sp1m , hd1m  , eta1, udw1, rql
         REAL(KIND=RP) :: dw4 , sp4  , sp4p , hd4   , eta4, udw4, rqr
         REAL(KIND=RP)                   :: ds = 1.0_RP
         integer :: i,j

         !$acc loop vector collapse(2)
         do j = 0, Ny
         do i = 0, Nx  

         rho  = QLeft(1,i,j)
         rhou = QLeft(2,i,j)
         rhov = QLeft(3,i,j)
         rhow = QLeft(4,i,j)
         rhoe = QLeft(5,i,j)

         rhon  = QRight(1,i,j)
         rhoun = QRight(2,i,j)
         rhovn = QRight(3,i,j)
         rhown = QRight(4,i,j)
         rhoen = QRight(5,i,j)

         ul = rhou/rho
         vl = rhov/rho
         wl = rhow/rho
         pleft = (thermodynamics % gamma-1._RP)*(rhoe - 0.5_RP/rho*                        &
        &                           (rhou**2 + rhov**2 + rhow**2 ))
!
         ur = rhoun/rhon
         vr = rhovn/rhon
         wr = rhown/rhon
         pright = (thermodynamics % gamma-1._RP)*(rhoen - 0.5_RP/rhon*                    &
        &                           (rhoun**2 + rhovn**2+ rhown**2))
!
         ql = nHat(1,i,j)*ul + nHat(2,i,j)*vl + nHat(3,i,j)*wl
         qr = nHat(1,i,j)*ur + nHat(2,i,j)*vr + nHat(3,i,j)*wr
         hl = 0.5_RP*(ul*ul + vl*vl + wl*wl) +                               &
        &                 thermodynamics % gamma/(thermodynamics % gamma-1._RP)*pleft/rho
         hr = 0.5_RP*(ur*ur + vr*vr + wr*wr) +                               &
        &                  thermodynamics % gamma/(thermodynamics % gamma-1._RP)*pright/rhon
!
!        ---------------------
!        Square root averaging
!        ---------------------
!
         rtd = sqrt(rho*rhon)
         betal = rho/(rho + rtd)
         betar = 1._RP - betal
         utd = betal*ul + betar*ur
         vtd = betal*vl + betar*vr
         wtd = betal*wl + betar*wr
         htd = betal*hl + betar*hr
         atd2 = (thermodynamics % gamma -1._RP)*(htd - 0.5_RP*(utd*utd + vtd*vtd + wtd*wtd))
         atd = sqrt(atd2)
         qtd = utd*nHat(1,i,j) + vtd*nHat(2,i,j)  + wtd*nHat(3,i,j)
!
         IF(qtd >= 0.0_RP)     THEN

            dw1 = 0.5_RP*((pright - pleft)/atd2 - (qr - ql)*rtd/atd)
            sp1 = qtd - atd
            sp1m = min(sp1,0.0_RP)
            hd1m = ((thermodynamics % gamma+1._RP)/4._RP*atd/rtd)*dw1
            eta1 = max(-abs(sp1) - hd1m,0.0_RP)
            udw1 = dw1*(sp1m - 0.5_RP*eta1)
            rql = rho*ql
            flux(1,i,j) = ds*(rql + udw1)
            flux(2,i,j) = ds*(rql*ul + pleft*nHat(1,i,j) + udw1*(utd - atd*nHat(1,i,j)))
            flux(3,i,j) = ds*(rql*vl + pleft*nHat(2,i,j) + udw1*(vtd - atd*nHat(2,i,j)))
            flux(4,i,j) = ds*(rql*wl + pleft*nHat(3,i,j) + udw1*(wtd - atd*nHat(3,i,j)))
            flux(5,i,j) = ds*(rql*hl + udw1*(htd - qtd*atd))

         ELSE

            dw4 = 0.5_RP*((pright - pleft)/atd2 + (qr - ql)*rtd/atd)
            sp4 = qtd + atd
            sp4p = max(sp4,0.0_RP)
            hd4 = ((thermodynamics % gamma+1._RP)/4._RP*atd/rtd)*dw4
            eta4 = max(-abs(sp4) + hd4,0.0_RP)
            udw4 = dw4*(sp4p + 0.5_RP*eta4)
            rqr = rhon*qr
            flux(1,i,j) = ds*(rqr - udw4)
            flux(2,i,j) = ds*(rqr*ur + pright*nHat(1,i,j) - udw4*(utd + atd*nHat(1,i,j)))
            flux(3,i,j) = ds*(rqr*vr + pright*nHat(2,i,j) - udw4*(vtd + atd*nHat(2,i,j)))
            flux(4,i,j) = ds*(rqr*wr + pright*nHat(3,i,j) - udw4*(wtd + atd*nHat(3,i,j)))
            flux(5,i,j) = ds*(rqr*hr - udw4*(htd + qtd*atd))
         ENDIF

         enddo
         enddo

      END SUBROUTINE RoeRiemannSolver

!
!     ////////////////////////////////////////////////////////////////////////////////////////
!
      SUBROUTINE RusanovRiemannSolver( Nx, Ny, QLeft, QRight, nHat, t1, t2, flux )
         !$acc routine vector
         implicit none
!
!        ---------
!        Arguments
!        ---------
!
         integer , intent(in)            :: Nx, Ny
         real(kind=RP), intent(in)       :: QLeft(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: QRight(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: nHat(1:NDIM, 0:Nx, 0:Ny), t1(NDIM, 0:Nx, 0:Ny), t2(NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(out)      :: flux(1:NCONS, 0:Nx, 0:Ny)
!
!        ---------------
!        Local Variables
!        ---------------
!
!
         REAL(KIND=RP) :: rho , rhou , rhov , rhow  , rhoe
         REAL(KIND=RP) :: rhon, rhoun, rhovn, rhown , rhoen
         REAL(KIND=RP) :: ul  , vl   , wl   , pleft , ql  , hl  , betal, al, al2
         REAL(KIND=RP) :: ur  , vr   , wr   , pright, qr  , hr  , betar, ar, ar2
         REAL(KIND=RP) :: rtd , utd  , vtd  , wtd   , htd , atd2, atd, qtd
         REAL(KIND=RP) :: dw1 , sp1  , sp1m , hd1m  , eta1, udw1, rql
         REAL(KIND=RP) :: dw4 , sp4  , sp4p , hd4   , eta4, udw4, rqr
         REAL(KIND=RP)                   :: ds = 1.0_RP
         integer :: i,j

         REAL(KIND=RP) :: smax, smaxL, smaxR
         REAL(KIND=RP) :: Leigen(2), Reigen(2)

         !$acc loop vector collapse(2) private(Leigen, Reigen )
         do j = 0, Ny
         do i = 0, Nx   

         rho  = QLeft(1,i,j)
         rhou = QLeft(2,i,j)
         rhov = QLeft(3,i,j)
         rhow = QLeft(4,i,j)
         rhoe = QLeft(5,i,j)

         rhon  = QRight(1,i,j)
         rhoun = QRight(2,i,j)
         rhovn = QRight(3,i,j)
         rhown = QRight(4,i,j)
         rhoen = QRight(5,i,j)

         ul = rhou/rho
         vl = rhov/rho
         wl = rhow/rho
         pleft = (thermodynamics % gamma-1._RP)*(rhoe - 0.5_RP/rho*                        &
        &                           (rhou**2 + rhov**2 + rhow**2 ))
!
         ur = rhoun/rhon
         vr = rhovn/rhon
         wr = rhown/rhon
         pright = (thermodynamics % gamma-1._RP)*(rhoen - 0.5_RP/rhon*                    &
        &                           (rhoun**2 + rhovn**2+ rhown**2))
!
         ql = nHat(1,i,j)*ul + nHat(2,i,j)*vl + nHat(3,i,j)*wl
         qr = nHat(1,i,j)*ur + nHat(2,i,j)*vr + nHat(3,i,j)*wr
         hl = 0.5_RP*(ul*ul + vl*vl + wl*wl) +                               &
        &                 thermodynamics % gamma/(thermodynamics % gamma-1._RP)*pleft/rho
         hr = 0.5_RP*(ur*ur + vr*vr + wr*wr) +                               &
        &                  thermodynamics % gamma/(thermodynamics % gamma-1._RP)*pright/rhon
!
!        ---------------------
!        Square root averaging
!        ---------------------
!
         rtd = sqrt(rho*rhon)
         betal = rho/(rho + rtd)
         betar = 1._RP - betal
         utd = betal*ul + betar*ur
         vtd = betal*vl + betar*vr
         wtd = betal*wl + betar*wr
         htd = betal*hl + betar*hr
         atd2 = (thermodynamics % gamma-1._RP)*(htd - 0.5_RP*(utd*utd + vtd*vtd + wtd*wtd))
         atd = sqrt(atd2)
         qtd = utd*nHat(1,i,j) + vtd*nHat(2,i,j)  + wtd*nHat(3,i,j)
         !Rusanov
         ar2 = (thermodynamics % gamma-1.d0)*(hr - 0.5d0*(ur*ur + vr*vr + wr*wr))
         al2 = (thermodynamics % gamma-1.d0)*(hl - 0.5d0*(ul*ul + vl*vl + wl*wl))
         ar = sqrt(ar2)
         al = sqrt(al2)
!
         rql = rho*ql
         rqr = rhon*qr
         flux(1,i,j) = ds*(rql + rqr)
         flux(2,i,j) = ds*(rql*ul + pleft*nHat(1,i,j) + rqr*ur + pright*nHat(1,i,j))
         flux(3,i,j) = ds*(rql*vl + pleft*nHat(2,i,j) + rqr*vr + pright*nHat(2,i,j))
         flux(4,i,j) = ds*(rql*wl + pleft*nHat(3,i,j) + rqr*wr + pright*nHat(3,i,j))
         flux(5,i,j) = ds*(rql*hl + rqr*hr)

         smax = MAX(ar+ABS(qr),al+ABS(ql))

         flux(1,i,j) = (flux(1,i,j) - ds*smax*(QRight(1,i,j)-QLeft(1,i,j)))/2.d0
         flux(2,i,j) = (flux(2,i,j) - ds*smax*(QRight(2,i,j)-QLeft(2,i,j)))/2.d0
         flux(3,i,j) = (flux(3,i,j) - ds*smax*(QRight(3,i,j)-QLeft(3,i,j)))/2.d0
         flux(4,i,j) = (flux(4,i,j) - ds*smax*(QRight(4,i,j)-QLeft(4,i,j)))/2.d0
         flux(5,i,j) = (flux(5,i,j) - ds*smax*(QRight(5,i,j)-QLeft(5,i,j)))/2.d0
         enddo
         enddo

         RETURN

      END SUBROUTINE RusanovRiemannSolver
!
!////////////////////////////////////////////////////////////////////////////////////////////
!
!        Averaged states functions
!        -------------------------
!
!     To this averages, the states QLeft and QRight velocities have already been rotated,
!  so that only the first flux component has to be computed (Rotational invariance, see
!  E.F. Toro - Riemann solvers and numerical methods for fluid dynamics. Page 105).
!
!  Implemented two-point averages are:
!     -> Standard: Central fluxes
!     -> Ducros
!     -> Morinishi
!     -> Kennedy and Gruber
!     -> Pirozzoli
!     -> Entropy conserving
!     -> Chandrasekar
!     -> Ranocha, Shima, De Michele-Coppola and Pirozzoli harmonic, see KEPEP_NormalFlux
!
!////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine StandardAverage(QLeft, QRight, pL, pR, invRhoL, invRhoR, flux)
         !$acc routine seq
!
!        *********************************************************************
!           Computes the standard average of the two states:
!              F* = {{F}} = 0.5 * (FL + FR)
!
!           State vectors are rotated.
!        *********************************************************************
!
         implicit none
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: pL, pR
         real(kind=RP), intent(in)       :: invRhoL, invRhoR
         real(kind=RP), intent(out)      :: flux(1:NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: uL, vL, wL
         real(kind=RP)     :: uR, vR, wR

         uL = invRhoL * QLeft(IRHOU)      
         uR = invRhoR * QRight(IRHOU)
         vL = invRhoL * QLeft(IRHOV)      
         vR = invRhoR * QRight(IRHOV)
         wL = invRhoL * QLeft(IRHOW)      
         wR = invRhoR * QRight(IRHOW)
!
!        Compute the flux
!        ----------------
         flux(IRHO)  = 0.5_RP * ( QLeft(IRHOU) + QRight(IRHOU) )
         flux(IRHOU) = 0.5_RP * ( QLeft(IRHOU) * uL + QRight(IRHOU) * uR + pL + pR )
         flux(IRHOV) = 0.5_RP * ( QLeft(IRHOU) * vL + QRight(IRHOU) * vR )
         flux(IRHOW) = 0.5_RP * ( QLeft(IRHOU) * wL + QRight(IRHOU) * wR )
         flux(IRHOE) = 0.5_RP * ( uL*(QLeft(IRHOE) + pL) + uR*(QRight(IRHOE) + pR) )

      end subroutine StandardAverage

      subroutine DucrosAverage(QLeft, QRight, pL, pR, invRhoL, invRhoR, flux)
         !$acc routine seq
         implicit none
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: pL, pR
         real(kind=RP), intent(in)       :: invRhoL, invRhoR
         real(kind=RP), intent(out)      :: flux(1:NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: uL, vL, wL
         real(kind=RP)     :: uR, vR, wR

         uL = invRhoL * QLeft(IRHOU)      ; uR = invRhoR * QRight(IRHOU)
         vL = invRhoL * QLeft(IRHOV)      ; vR = invRhoR * QRight(IRHOV)
         wL = invRhoL * QLeft(IRHOW)      ; wR = invRhoR * QRight(IRHOW)
!
!        Compute the flux
!        ----------------
         flux(IRHO)  = 0.25_RP * ( QLeft(IRHO) + QRight(IRHO) ) * (uL + uR)
         flux(IRHOU) = 0.25_RP * ( QLeft(IRHOU) + QRight(IRHOU) ) * (uL + uR) + 0.5_RP * (pL + pR)
         flux(IRHOV) = 0.25_RP * ( QLeft(IRHOV) + QRight(IRHOV) ) * (uL + uR)
         flux(IRHOW) = 0.25_RP * ( QLeft(IRHOW) + QRight(IRHOW) ) * (uL + uR)
         flux(IRHOE) = 0.25_RP * ( QLeft(IRHOE) + pL + QRight(IRHOE) + pR ) * (uL + uR)

      end subroutine DucrosAverage

      subroutine MorinishiAverage(QLeft,QRight, pL, pR, invRhoL, invRhoR, flux)
         !$acc routine seq
         implicit none
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: pL, pR
         real(kind=RP), intent(in)       :: invRhoL, invRhoR
         real(kind=RP), intent(out)      :: flux(1:NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: uL, vL, wL, hL
         real(kind=RP)     :: uR, vR, wR, hR

         uL = invRhoL * QLeft(IRHOU)      ; uR = invRhoR * QRight(IRHOU)
         vL = invRhoL * QLeft(IRHOV)      ; vR = invRhoR * QRight(IRHOV)
         wL = invRhoL * QLeft(IRHOW)      ; wR = invRhoR * QRight(IRHOW)
!
!        Here the enthalpy does not contain the kinetic energy
!        -----------------------------------------------------
         hL = dimensionless % cp * pL  ; hR = dimensionless % cp * pR
!
!        Compute the flux
!        ----------------
         flux(IRHO)  = 0.5_RP * ( QLeft(IRHOU) + QRight(IRHOU) )
         flux(IRHOU) = 0.25_RP * ( QLeft(IRHOU) + QRight(IRHOU) ) * ( uL + uR ) + 0.5_RP * ( pL + pR )
         flux(IRHOV) = 0.25_RP * ( QLeft(IRHOU) + QRight(IRHOU) ) * ( vL + vR )
         flux(IRHOW) = 0.25_RP * ( QLeft(IRHOU) + QRight(IRHOU) ) * ( wL + wR )
         flux(IRHOE) = 0.5_RP * ( uL*hL + uR*hR) + 0.25_RP * ( QLeft(IRHOU)*uL + QRight(IRHOU)*uR ) * ( uL + uR ) &
                                                 + 0.25_RP * ( QLeft(IRHOU)*vL + QRight(IRHOU)*vR ) * ( vL + vR ) &
                                                 + 0.25_RP * ( QLeft(IRHOU)*wL + QRight(IRHOU)*wR ) * ( wL + wR ) &
                                                 - 0.25_RP * ( QLeft(IRHOU)*POW2(uL) + QRight(IRHOU)*POW2(uR)   ) &
                                                 - 0.25_RP * ( QLeft(IRHOU)*POW2(vL) + QRight(IRHOU)*POW2(vR)   ) &
                                                 - 0.25_RP * ( QLeft(IRHOU)*POW2(wL) + QRight(IRHOU)*POW2(wR)   )

      end subroutine MorinishiAverage

      subroutine KennedyGruberAverage(QLeft,QRight, pL, pR, invRhoL, invRhoR, flux)
         !$acc routine seq
         implicit none
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: pL, pR
         real(kind=RP), intent(in)       :: invRhoL, invRhoR
         real(kind=RP), intent(out)      :: flux(1:NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: uL, vL, wL
         real(kind=RP)     :: uR, vR, wR
         real(kind=RP)     :: rho, u, v, w, e, p

         uL = invRhoL * QLeft(IRHOU)      ; uR = invRhoR * QRight(IRHOU)
         vL = invRhoL * QLeft(IRHOV)      ; vR = invRhoR * QRight(IRHOV)
         wL = invRhoL * QLeft(IRHOW)      ; wR = invRhoR * QRight(IRHOW)
!
!        Compute KG averages
!        -------------------
         rho = 0.5_RP * (QLeft(IRHO) + QRight(IRHO))
         u   = 0.5_RP * (uL + uR)
         v   = 0.5_RP * (vL + vR)
         w   = 0.5_RP * (wL + wR)
         p   = 0.5_RP * (pL + pR)
         e   = 0.5_RP * (QLeft(IRHOE)*invRhoL + QRight(IRHOE)*invRhoR)
!
!        Compute the flux
!        ----------------
         flux(IRHO)  = rho * u
         flux(IRHOU) = rho * u * u + p
         flux(IRHOV) = rho * u * v
         flux(IRHOW) = rho * u * w
         flux(IRHOE) = rho * u * e + p * u

      end subroutine KennedyGruberAverage

      subroutine PirozzoliAverage(QLeft,QRight, pL, pR, invRhoL, invRhoR, flux)
         !$acc routine seq
         implicit none
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: pL, pR
         real(kind=RP), intent(in)       :: invRhoL, invRhoR
         real(kind=RP), intent(out)      :: flux(1:NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: uL, vL, wL
         real(kind=RP)     :: uR, vR, wR
         real(kind=RP)     :: rho, u, v, w, h, p

         uL = invRhoL * QLeft(IRHOU)      ; uR = invRhoR * QRight(IRHOU)
         vL = invRhoL * QLeft(IRHOV)      ; vR = invRhoR * QRight(IRHOV)
         wL = invRhoL * QLeft(IRHOW)      ; wR = invRhoR * QRight(IRHOW)

         rho = 0.5_RP * (QLeft(IRHO) + QRight(IRHO))
         u   = 0.5_RP * (uL + uR)
         v   = 0.5_RP * (vL + vR)
         w   = 0.5_RP * (wL + wR)
         p   = 0.5_RP * (pL + pR)
         h   = 0.5_RP * ((QLeft(IRHOE)+pL)*invRhoL + (QRight(IRHOE)+pR)*invRhoR)
!
!        Compute the flux
!        ----------------
         flux(IRHO)  = rho * u
         flux(IRHOU) = rho * u * u + p
         flux(IRHOV) = rho * u * v
         flux(IRHOW) = rho * u * w
         flux(IRHOE) = rho * u * h

      end subroutine PirozzoliAverage

      subroutine EntropyConservingAverage(QLeft,QRight, pL, pR, invRhoL, invRhoR, flux)
         !$acc routine seq
         use SMConstants
         use Utilities, only: logarithmicMean
         implicit none
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: pL, pR
         real(kind=RP), intent(in)       :: invRhoL, invRhoR
         real(kind=RP), intent(out)      :: flux(1:NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: rhoL, uL, vL, wL
         real(kind=RP)     :: rhoR, uR, vR, wR
         real(kind=RP)     :: rho, u, v, w, h, p, p2
         real(kind=RP)     :: zL(NCONS), zR(NCONS), zSum(NCONS), invZ1Sum
         real(kind=RP)     :: z5Log, z1Log

         rhoL = QLeft(IRHO)               ; rhoR = QRight(IRHO)
         uL = invRhoL * QLeft(IRHOU)      ; uR = invRhoR * QRight(IRHOU)
         vL = invRhoL * QLeft(IRHOV)      ; vR = invRhoR * QRight(IRHOV)
         wL = invRhoL * QLeft(IRHOW)      ; wR = invRhoR * QRight(IRHOW)
!
!        Compute Ismail and Roe parameter vector
!        ---------------------------------------
         zL(5) = sqrt(rhoL*pL)      ; zR(5) = sqrt(rhoR*pR)
         zL(1) = rhoL / zL(5)       ; zR(1) = rhoR / zR(5)
         zL(2) = zL(1) * uL         ; zR(2) = zR(1) * uR
         zL(3) = zL(1) * vL         ; zR(3) = zR(1) * vR
         zL(4) = zL(1) * wL         ; zR(4) = zR(1) * wR

         zSum = zL + zR
         invZ1Sum = 1.0_RP / zSum(1)

         call logarithmicMean(zL(1),zR(1), z1Log)
         call logarithmicMean(zL(5),zR(5), z5Log)

         rho = 0.5_RP * zSum(1) * z5Log
         u   = zSum(2) * invZ1Sum
         v   = zSum(3) * invZ1Sum
         w   = zSum(4) * invZ1Sum
         p   = zSum(5) * invZ1Sum
         p2  = (thermodynamics % gammaPlus1Div2 * z5Log / z1Log + thermodynamics % gammaMinus1Div2 * p) * thermodynamics % invGamma
         h   = thermodynamics % gammaDivGammaMinus1 * p2 / rho + 0.5_RP*(POW2(u) + POW2(v) + POW2(w))
!
!        Compute the flux
!        ----------------
         flux(IRHO)  = rho * u
         flux(IRHOU) = rho * u * u + p
         flux(IRHOV) = rho * u * v
         flux(IRHOW) = rho * u * w
         flux(IRHOE) = rho * u * h

      end subroutine EntropyConservingAverage

      subroutine ChandrasekarAverage(QLeft,QRight, pL, pR, invRhoL, invRhoR, flux)
         !$acc routine seq
         use SMConstants
         use Utilities, only: logarithmicMean
         implicit none
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: pL, pR
         real(kind=RP), intent(in)       :: invRhoL, invRhoR
         real(kind=RP), intent(out)      :: flux(1:NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: rhoL, uL, vL, wL, betaL
         real(kind=RP)     :: rhoR, uR, vR, wR, betaR
         real(kind=RP)     :: rho, u, v, w, h, p, betaLog

         rhoL = QLeft(IRHO)               ; rhoR = QRight(IRHO)
         uL = invRhoL * QLeft(IRHOU)      ; uR = invRhoR * QRight(IRHOU)
         vL = invRhoL * QLeft(IRHOV)      ; vR = invRhoR * QRight(IRHOV)
         wL = invRhoL * QLeft(IRHOW)      ; wR = invRhoR * QRight(IRHOW)
!
!        Compute Chandrasekar's variables
!        --------------------------------
         betaL = 0.5_RP * rhoL / pL    ; betaR = 0.5_RP * rhoR / pR
         call logarithmicMean(betaL, betaR, betaLog)

         call logarithmicMean(rhoL,rhoR,rho)
         u   = AVERAGE(uL, uR)
         v   = AVERAGE(vL, vR)
         w   = AVERAGE(wL, wR)
         p   = 0.5_RP * (rhoL + rhoR) / (betaL + betaR)
         h   =   0.5_RP/(betaLog*(thermodynamics % gammaMinus1)) &
               - 0.5_RP*AVERAGE(POW2(uL)+POW2(vL)+POW2(wL), POW2(uR)+POW2(vR)+POW2(wR)) &
               + p/rho + POW2(u) + POW2(v) + POW2(w)
!
!        Compute the flux
!        ----------------
         flux(IRHO)  = rho * u
         flux(IRHOU) = rho * u * u + p
         flux(IRHOV) = rho * u * v
         flux(IRHOW) = rho * u * w
         flux(IRHOE) = rho * u * h

      end subroutine ChandrasekarAverage

      subroutine KEPEPAverage(average, QLeft,QRight, pL, pR, invRhoL, invRhoR, flux)
         !$acc routine seq
         implicit none
         integer,       intent(in)       :: average
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: pL, pR
         real(kind=RP), intent(in)       :: invRhoL, invRhoR
         real(kind=RP), intent(out)      :: flux(1:NCONS)

         call KEPEP_NormalFlux(average, QLeft, QRight, pL, pR, invRhoL, invRhoR, 1.0_RP, 0.0_RP, 0.0_RP, flux)

      end subroutine KEPEPAverage
!
!///////////////////////////////////////////////////////////////////////
!
!        Volumetric two-point fluxes
!        ---------------------------
!///////////////////////////////////////////////////////////////////////
!
      subroutine StandardDG_TwoPointFlux(QL,QR,JaL,JaR, fSharp)
         !$acc routine seq
         use SMConstants
         use PhysicsStorage_NS
         implicit none
         real(kind=RP), intent(in)       :: QL(1:NCONS)
         real(kind=RP), intent(in)       :: QR(1:NCONS)
         real(kind=RP), intent(in)       :: JaL(1:NDIM)
         real(kind=RP), intent(in)       :: JaR(1:NDIM)
         real(kind=RP), intent(out)      :: fSharp(NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: invRhoL, uL, vL, wL, pL
         real(kind=RP)     :: invRhoR, uR, vR, wR, pR
         real(kind=RP)     :: Ja(1:NDIM)
         real(kind=RP)     :: f(NCONS), g(NCONS), h(NCONS)

         invRhoL = 1.0_RP / QL(IRHO)   ; invRhoR = 1.0_RP / QR(IRHO)
         uL = invRhoL * QL(IRHOU)      ; uR = invRhoR * QR(IRHOU)
         vL = invRhoL * QL(IRHOV)      ; vR = invRhoR * QR(IRHOV)
         wL = invRhoL * QL(IRHOW)      ; wR = invRhoR * QR(IRHOW)

         pL = thermodynamics % GammaMinus1 * ( QL(IRHOE) - 0.5_RP * (   QL(IRHOU) * uL &
                                                                      + QL(IRHOV) * vL &
                                                                      + QL(IRHOW) * wL ))

         pR = thermodynamics % GammaMinus1 * ( QR(IRHOE) - 0.5_RP * (   QR(IRHOU) * uR &
                                                                      + QR(IRHOV) * vR &
                                                                      + QR(IRHOW) * wR ))
!
!        Average metrics: (Note: Here all average (1/2)s are accounted later)
!        ---------------
         Ja = (JaL + JaR)
!
!        Compute the flux
!        ----------------
         f(IRHO)  = ( QL(IRHOU) + QR(IRHOU) )
         f(IRHOU) = ( QL(IRHOU) * uL + QR(IRHOU) * uR + pL + pR )
         f(IRHOV) = ( QL(IRHOU) * vL + QR(IRHOU) * vR )
         f(IRHOW) = ( QL(IRHOU) * wL + QR(IRHOU) * wR )
         f(IRHOE) = ( uL*(QL(IRHOE) + pL) + uR*(QR(IRHOE) + pR) )

         g(IRHO)  = (QL(IRHOV) + QR(IRHOV))
         g(IRHOU) = ( QL(IRHOV) * uL + QR(IRHOV) * uR )
         g(IRHOV) = ( QL(IRHOV) * vL + QR(IRHOV) * vR + pL + pR )
         g(IRHOW) = ( QL(IRHOV) * wL + QR(IRHOV) * wR )
         g(IRHOE) = ( vL*(QL(IRHOE) + pL) + vR*(QR(IRHOE) + pR) )

         h(IRHO)  = (QL(IRHOW) + QR(IRHOW))
         h(IRHOU) = (QL(IRHOW)*uL + QR(IRHOW)*uR)
         h(IRHOV) = (QL(IRHOW)*vL + QR(IRHOW)*vR)
         h(IRHOW) = (QL(IRHOW)*wL + QR(IRHOW)*wR + pL + pR)
         h(IRHOE) = ( wL*(QL(IRHOE) + pL) + wR*(QR(IRHOE) + pR) )
!
!        Compute the sharp flux: (And account for the (1/2)^2)
!        ----------------------
         fSharp = 0.25_RP * ( f*Ja(IX) + g*Ja(IY) + h*Ja(IZ) )

      end subroutine StandardDG_TwoPointFlux

      subroutine Morinishi_TwoPointFlux(QL,QR,JaL,JaR,fSharp)
         !$acc routine seq
         use SMConstants
         use PhysicsStorage_NS
         implicit none
         real(kind=RP), intent(in)       :: QL(1:NCONS)
         real(kind=RP), intent(in)       :: QR(1:NCONS)
         real(kind=RP), intent(in)       :: JaL(1:NDIM)
         real(kind=RP), intent(in)       :: JaR(1:NDIM)
         real(kind=RP), intent(out)      :: fSharp(NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: invRhoL, uL, vL, wL, pL, hL
         real(kind=RP)     :: invRhoR, uR, vR, wR, pR, hR
         real(kind=RP)     :: Ja(1:NDIM)
         real(kind=RP)     :: f(NCONS), g(NCONS), h(NCONS)

         invRhoL = 1.0_RP / QL(IRHO)   ; invRhoR = 1.0_RP / QR(IRHO)
         uL = invRhoL * QL(IRHOU)      ; uR = invRhoR * QR(IRHOU)
         vL = invRhoL * QL(IRHOV)      ; vR = invRhoR * QR(IRHOV)
         wL = invRhoL * QL(IRHOW)      ; wR = invRhoR * QR(IRHOW)

         pL = thermodynamics % GammaMinus1 * ( QL(IRHOE) - 0.5_RP * (   QL(IRHOU) * uL &
                                             + QL(IRHOV) * vL &
                                             + QL(IRHOW) * wL ))

         pR = thermodynamics % GammaMinus1 * ( QR(IRHOE) - 0.5_RP * (   QR(IRHOU) * uR &
                                             + QR(IRHOV) * vR &
                                             + QR(IRHOW) * wR ))
!
!        Here the enthalpy does not contain the kinetic energy
!        -----------------------------------------------------
         hL = dimensionless % cp * pL  ; hR = dimensionless % cp * pR
!
!        Average metrics
!        ---------------
         Ja = 0.5_RP * (JaL + JaR)
!
!        Compute the flux
!        ----------------
         f(IRHO)  = 0.5_RP * ( QL(IRHOU) + QR(IRHOU) )
         f(IRHOU) = 0.25_RP * ( QL(IRHOU) + QR(IRHOU) ) * ( uL + uR ) + 0.5_RP * ( pL + pR )
         f(IRHOV) = 0.25_RP * ( QL(IRHOU) + QR(IRHOU) ) * ( vL + vR )
         f(IRHOW) = 0.25_RP * ( QL(IRHOU) + QR(IRHOU) ) * ( wL + wR )
         f(IRHOE) = 0.5_RP * ( uL*hL + uR*hR) + 0.25_RP * ( QL(IRHOU)*uL + QR(IRHOU)*uR ) * ( uL + uR ) &
                                              + 0.25_RP * ( QL(IRHOU)*vL + QR(IRHOU)*vR ) * ( vL + vR ) &
                                              + 0.25_RP * ( QL(IRHOU)*wL + QR(IRHOU)*wR ) * ( wL + wR ) &
                                              - 0.25_RP * ( QL(IRHOU)*POW2(uL) + QR(IRHOU)*POW2(uR)   ) &
                                              - 0.25_RP * ( QL(IRHOU)*POW2(vL) + QR(IRHOU)*POW2(vR)   ) &
                                              - 0.25_RP * ( QL(IRHOU)*POW2(wL) + QR(IRHOU)*POW2(wR)   )

         g(IRHO)  = 0.5_RP * ( QL(IRHOV) + QR(IRHOV) )
         g(IRHOU) = 0.25_RP * ( QL(IRHOV) + QR(IRHOV) ) * ( uL + uR )
         g(IRHOV) = 0.25_RP * ( QL(IRHOV) + QR(IRHOV) ) * ( vL + vR ) + 0.5_RP * ( pL + pR )
         g(IRHOW) = 0.25_RP * ( QL(IRHOV) + QR(IRHOV) ) * ( wL + wR )
         g(IRHOE) = 0.5_RP * ( vL*hL + vR*hR) + 0.25_RP * ( QL(IRHOV)*uL + QR(IRHOV)*uR ) * ( uL + uR ) &
                                              + 0.25_RP * ( QL(IRHOV)*vL + QR(IRHOV)*vR ) * ( vL + vR ) &
                                              + 0.25_RP * ( QL(IRHOV)*wL + QR(IRHOV)*wR ) * ( wL + wR ) &
                                              - 0.25_RP * ( QL(IRHOV)*POW2(uL) + QR(IRHOV)*POW2(uR)   ) &
                                              - 0.25_RP * ( QL(IRHOV)*POW2(vL) + QR(IRHOV)*POW2(vR)   ) &
                                              - 0.25_RP * ( QL(IRHOV)*POW2(wL) + QR(IRHOV)*POW2(wR)   )

         h(IRHO)  = 0.5_RP * ( QL(IRHOW) + QR(IRHOW) )
         h(IRHOU) = 0.25_RP * ( QL(IRHOW) + QR(IRHOW) ) * ( uL + uR )
         h(IRHOV) = 0.25_RP * ( QL(IRHOW) + QR(IRHOW) ) * ( vL + vR )
         h(IRHOW) = 0.25_RP * ( QL(IRHOW) + QR(IRHOW) ) * ( wL + wR ) + 0.5_RP * ( pL + pR )
         h(IRHOE) = 0.5_RP * ( wL*hL + wR*hR) + 0.25_RP * ( QL(IRHOW)*uL + QR(IRHOW)*uR ) * ( uL + uR ) &
                                              + 0.25_RP * ( QL(IRHOW)*vL + QR(IRHOW)*vR ) * ( vL + vR ) &
                                              + 0.25_RP * ( QL(IRHOW)*wL + QR(IRHOW)*wR ) * ( wL + wR ) &
                                              - 0.25_RP * ( QL(IRHOW)*POW2(uL) + QR(IRHOW)*POW2(uR)   ) &
                                              - 0.25_RP * ( QL(IRHOW)*POW2(vL) + QR(IRHOW)*POW2(vR)   ) &
                                              - 0.25_RP * ( QL(IRHOW)*POW2(wL) + QR(IRHOW)*POW2(wR)   )
!
!        Compute the sharp flux
!        ----------------------
         fSharp = f*Ja(IX) + g*Ja(IY) + h*Ja(IZ)

      end subroutine Morinishi_TwoPointFlux

      subroutine Ducros_TwoPointFlux(QL,QR,JaL,JaR,fSharp)
         !$acc routine seq
         use SMConstants
         use PhysicsStorage_NS
         implicit none
         real(kind=RP), intent(in)       :: QL(1:NCONS)
         real(kind=RP), intent(in)       :: QR(1:NCONS)
         real(kind=RP), intent(in)       :: JaL(1:NDIM)
         real(kind=RP), intent(in)       :: JaR(1:NDIM)
         real(kind=RP), intent(out)      :: fSharp(NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: invRhoL, uL, vL, wL, pL
         real(kind=RP)     :: invRhoR, uR, vR, wR, pR
         real(kind=RP)     :: Ja(1:NDIM)
         real(kind=RP)     :: f(NCONS), g(NCONS), h(NCONS)

         invRhoL = 1.0_RP / QL(IRHO)   ; invRhoR = 1.0_RP / QR(IRHO)
         uL = invRhoL * QL(IRHOU)      ; uR = invRhoR * QR(IRHOU)
         vL = invRhoL * QL(IRHOV)      ; vR = invRhoR * QR(IRHOV)
         wL = invRhoL * QL(IRHOW)      ; wR = invRhoR * QR(IRHOW)

         pL = thermodynamics % GammaMinus1 * ( QL(IRHOE) - 0.5_RP * (   QL(IRHOU) * uL &
                                             + QL(IRHOV) * vL &
                                             + QL(IRHOW) * wL ))

         pR = thermodynamics % GammaMinus1 * ( QR(IRHOE) - 0.5_RP * (   QR(IRHOU) * uR &
                                             + QR(IRHOV) * vR &
                                             + QR(IRHOW) * wR ))
!
!        Average metrics
!        ---------------
         Ja = 0.5_RP * (JaL + JaR)
!
!        Compute the flux
!        ----------------
         f(IRHO)  = 0.25_RP * ( QL(IRHO) + QR(IRHO) ) * (uL + uR)
         f(IRHOU) = 0.25_RP * ( QL(IRHOU) + QR(IRHOU) ) * (uL + uR) + 0.5_RP * (pL + pR)
         f(IRHOV) = 0.25_RP * ( QL(IRHOV) + QR(IRHOV) ) * (uL + uR)
         f(IRHOW) = 0.25_RP * ( QL(IRHOW) + QR(IRHOW) ) * (uL + uR)
         f(IRHOE) = 0.25_RP * ( QL(IRHOE) + pL + QR(IRHOE) + pR ) * (uL + uR)

         g(IRHO)  = 0.25_RP * ( QL(IRHO) + QR(IRHO) ) * (vL + vR)
         g(IRHOU) = 0.25_RP * ( QL(IRHOU) + QR(IRHOU) ) * (vL + vR)
         g(IRHOV) = 0.25_RP * ( QL(IRHOV) + QR(IRHOV) ) * (vL + vR) + 0.5_RP * (pL + pR)
         g(IRHOW) = 0.25_RP * ( QL(IRHOW) + QR(IRHOW) ) * (vL + vR)
         g(IRHOE) = 0.25_RP * ( QL(IRHOE) + pL + QR(IRHOE) + pR ) * (vL + vR)

         h(IRHO)  = 0.25_RP * ( QL(IRHO) + QR(IRHO) ) * (wL + wR)
         h(IRHOU) = 0.25_RP * ( QL(IRHOU) + QR(IRHOU) ) * (wL + wR)
         h(IRHOV) = 0.25_RP * ( QL(IRHOV) + QR(IRHOV) ) * (wL + wR)
         h(IRHOW) = 0.25_RP * ( QL(IRHOW) + QR(IRHOW) ) * (wL + wR) + 0.5_RP * (pL + pR)
         h(IRHOE) = 0.25_RP * ( QL(IRHOE) + pL + QR(IRHOE) + pR ) * (wL + wR)
!
!        Compute the sharp flux
!        ----------------------
         fSharp = f*Ja(IX) + g*Ja(IY) + h*Ja(IZ)

      end subroutine Ducros_TwoPointFlux

      subroutine KennedyGruber_TwoPointFlux(QL,QR,JaL,JaR,fSharp)
         !$acc routine seq
         use SMConstants
         use PhysicsStorage_NS
         implicit none
         real(kind=RP), intent(in)       :: QL(1:NCONS)
         real(kind=RP), intent(in)       :: QR(1:NCONS)
         real(kind=RP), intent(in)       :: JaL(1:NDIM)
         real(kind=RP), intent(in)       :: JaR(1:NDIM)
         real(kind=RP), intent(out)      :: fSharp(NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: invRhoL, uL, vL, wL, pL
         real(kind=RP)     :: invRhoR, uR, vR, wR, pR
         real(kind=RP)     :: rho, u, v, w, e, p
         real(kind=RP)     :: Ja(1:NDIM)
         real(kind=RP)     :: f(NCONS), g(NCONS), h(NCONS)

         invRhoL = 1.0_RP / QL(IRHO)   ; invRhoR = 1.0_RP / QR(IRHO)
         uL = invRhoL * QL(IRHOU)      ; uR = invRhoR * QR(IRHOU)
         vL = invRhoL * QL(IRHOV)      ; vR = invRhoR * QR(IRHOV)
         wL = invRhoL * QL(IRHOW)      ; wR = invRhoR * QR(IRHOW)

         pL = thermodynamics % GammaMinus1 * ( QL(IRHOE) - 0.5_RP * (   QL(IRHOU) * uL &
                                             + QL(IRHOV) * vL &
                                             + QL(IRHOW) * wL ))

         pR = thermodynamics % GammaMinus1 * ( QR(IRHOE) - 0.5_RP * (   QR(IRHOU) * uR &
                                             + QR(IRHOV) * vR &
                                             + QR(IRHOW) * wR ))

         rho = 0.5_RP * (QL(IRHO) + QR(IRHO))
         u   = 0.5_RP * (uL + uR)
         v   = 0.5_RP * (vL + vR)
         w   = 0.5_RP * (wL + wR)
         p   = 0.5_RP * (pL + pR)
         e   = 0.5_RP * (QL(IRHOE)*invRhoL + QR(IRHOE)*invRhoR)
!
!        Average metrics
!        ---------------
         Ja = 0.5_RP * (JaL + JaR)
!
!        Compute the flux
!        ----------------
         f(IRHO)  = rho * u
         f(IRHOU) = rho * u * u + p
         f(IRHOV) = rho * u * v
         f(IRHOW) = rho * u * w
         f(IRHOE) = rho * u * e + p * u

         g(IRHO)  = rho * v
         g(IRHOU) = rho * v * u
         g(IRHOV) = rho * v * v + p
         g(IRHOW) = rho * v * w
         g(IRHOE) = rho * v * e + p * v

         h(IRHO)  = rho * w
         h(IRHOU) = rho * w * u
         h(IRHOV) = rho * w * v
         h(IRHOW) = rho * w * w + p
         h(IRHOE) = rho * w * e + p * w
!
!        Compute the sharp flux
!        ----------------------
         fSharp = f*Ja(IX) + g*Ja(IY) + h*Ja(IZ)

      end subroutine KennedyGruber_TwoPointFlux

      subroutine Pirozzoli_TwoPointFlux(QL,QR,JaL,JaR,fSharp)
         !$acc routine seq
         use SMConstants
         use PhysicsStorage_NS
         implicit none
         real(kind=RP), intent(in)       :: QL(1:NCONS)
         real(kind=RP), intent(in)       :: QR(1:NCONS)
         real(kind=RP), intent(in)       :: JaL(1:NDIM)
         real(kind=RP), intent(in)       :: JaR(1:NDIM)
         real(kind=RP), intent(out)      :: fSharp(NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: invRhoL, uL, vL, wL, pL
         real(kind=RP)     :: invRhoR, uR, vR, wR, pR
         real(kind=RP)     :: rho, u, v, w, h, p
         real(kind=RP)     :: Ja(1:NDIM)
         real(kind=RP)     :: ff(NCONS), gg(NCONS), hh(NCONS)

         invRhoL = 1.0_RP / QL(IRHO)   ; invRhoR = 1.0_RP / QR(IRHO)
         uL = invRhoL * QL(IRHOU)      ; uR = invRhoR * QR(IRHOU)
         vL = invRhoL * QL(IRHOV)      ; vR = invRhoR * QR(IRHOV)
         wL = invRhoL * QL(IRHOW)      ; wR = invRhoR * QR(IRHOW)

         pL = thermodynamics % GammaMinus1 * ( QL(IRHOE) - 0.5_RP * (   QL(IRHOU) * uL &
                                                                      + QL(IRHOV) * vL &
                                                                      + QL(IRHOW) * wL ))

         pR = thermodynamics % GammaMinus1 * ( QR(IRHOE) - 0.5_RP * (   QR(IRHOU) * uR &
                                                                      + QR(IRHOV) * vR &
                                                                      + QR(IRHOW) * wR ))

         rho = 0.5_RP * (QL(IRHO) + QR(IRHO))
         u   = 0.5_RP * (uL + uR)
         v   = 0.5_RP * (vL + vR)
         w   = 0.5_RP * (wL + wR)
         p   = 0.5_RP * (pL + pR)
         h   = 0.5_RP * ((QL(IRHOE)+pL)*invRhoL + (QR(IRHOE)+pR)*invRhoR)
!
!        Average metrics
!        ---------------
         Ja = 0.5_RP * (JaL + JaR)
!
!        Compute the flux
!        ----------------
         ff(IRHO)  = rho * u
         ff(IRHOU) = rho * u * u + p
         ff(IRHOV) = rho * u * v
         ff(IRHOW) = rho * u * w
         ff(IRHOE) = rho * u * h

         gg(IRHO)  = rho * v
         gg(IRHOU) = rho * v * u
         gg(IRHOV) = rho * v * v + p
         gg(IRHOW) = rho * v * w
         gg(IRHOE) = rho * v * h

         hh(IRHO)  = rho * w
         hh(IRHOU) = rho * w * u
         hh(IRHOV) = rho * w * v
         hh(IRHOW) = rho * w * w + p
         hh(IRHOE) = rho * w * h
!
!        Compute the sharp flux
!        ----------------------
         fSharp = ff*Ja(IX) + gg*Ja(IY) + hh*Ja(IZ)

      end subroutine Pirozzoli_TwoPointFlux

      subroutine EntropyConserving_TwoPointFlux(QL,QR,JaL,JaR,fSharp)
         !$acc routine seq

!
!        *******************************************************************
!           Entropy conserving split form by Ismail and Roe.
!           Parameter vector definition:
!
!           z1 = sqrt(rho / p)
!           z2 = z1 * u
!           z3 = z1 * v
!           z4 = z1 * w
!           z5 = sqrt(p rho)
!
!           Averaged states:
!
!           rho = {{z1}} {{z5:ln}}
!           u   = {{z2}} / {{z1}}
!           v   = {{z3}} / {{z1}}
!           w   = {{z4}} / {{z1}}
!           p   = {{z5}} / {{z1}}
!           h   = g*p2/(rho(g-1)) + 0.5*(u^2 + v^2 + w^2)
!
!           where
!           p2   = (g+1)/(2g) {{z5:ln}}/{{z1:ln}} + (g-1)/(2g){{z5}}/{{z1}}
!
!        *******************************************************************
!
         use SMConstants
         use PhysicsStorage_NS
         use Utilities, only: logarithmicMean
         implicit none
         real(kind=RP), intent(in)       :: QL(1:NCONS)
         real(kind=RP), intent(in)       :: QR(1:NCONS)
         real(kind=RP), intent(in)       :: JaL(1:NDIM)
         real(kind=RP), intent(in)       :: JaR(1:NDIM)
         real(kind=RP), intent(out)      :: fSharp(NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: invRhoL, rhoL, uL, vL, wL, pL
         real(kind=RP)     :: invRhoR, rhoR, uR, vR, wR, pR
         real(kind=RP)     :: rho, u, v, w, h, p, p2
         real(kind=RP)     :: Ja(1:NDIM)
         real(kind=RP)     :: zL(NCONS), zR(NCONS), zAv(NCONS), invZ1Sum
         real(kind=RP)     :: z5Log, z1Log, invZ1Av
         real(kind=RP)     :: ff(NCONS), gg(NCONS), hh(NCONS)

         invRhoL = 1.0_RP / QL(IRHO)   ; invRhoR = 1.0_RP / QR(IRHO)
         rhoL = QL(IRHO)               ; rhoR = QR(IRHO)
         uL = invRhoL * QL(IRHOU)      ; uR = invRhoR * QR(IRHOU)
         vL = invRhoL * QL(IRHOV)      ; vR = invRhoR * QR(IRHOV)
         wL = invRhoL * QL(IRHOW)      ; wR = invRhoR * QR(IRHOW)

         pL = thermodynamics % GammaMinus1 * ( QL(IRHOE) - 0.5_RP * (   QL(IRHOU) * uL &
                                                                      + QL(IRHOV) * vL &
                                                                      + QL(IRHOW) * wL ))

         pR = thermodynamics % GammaMinus1 * ( QR(IRHOE) - 0.5_RP * (   QR(IRHOU) * uR &
                                                                      + QR(IRHOV) * vR &
                                                                      + QR(IRHOW) * wR ))
!
!        Compute Ismail and Roe parameter vector
!        ---------------------------------------
         zL(5) = sqrt(rhoL*pL)      ; zR(5) = sqrt(rhoR*pR)
         zL(1) = rhoL / zL(5)       ; zR(1) = rhoR / zR(5)
         zL(2) = zL(1) * uL         ; zR(2) = zR(1) * uR
         zL(3) = zL(1) * vL         ; zR(3) = zR(1) * vR
         zL(4) = zL(1) * wL         ; zR(4) = zR(1) * wR

         zAv = 0.5_RP * (zL + zR)
         invZ1Av = 1.0_RP / zAv(1)

         call logarithmicMean(zL(1),zR(1), z1Log)
         call logarithmicMean(zL(5),zR(5), z5Log)

         rho = zAv(1) * z5Log
         u   = zAv(2) * invZ1Av
         v   = zAv(3) * invZ1Av
         w   = zAv(4) * invZ1Av
         p   = zAv(5) * invZ1Av
         p2  = (thermodynamics % gammaPlus1Div2 * z5Log / z1Log + thermodynamics % gammaMinus1Div2 * p) * thermodynamics % invGamma
         h   = thermodynamics % gammaDivGammaMinus1 * p2 / rho + 0.5_RP*(POW2(u) + POW2(v) + POW2(w))
!
!        Average metrics
!        ---------------
         Ja = 0.5_RP * (JaL + JaR)
!
!        Compute the flux
!        ----------------
         ff(IRHO)  = rho * u
         ff(IRHOU) = rho * u * u + p
         ff(IRHOV) = rho * u * v
         ff(IRHOW) = rho * u * w
         ff(IRHOE) = rho * u * h

         gg(IRHO)  = rho * v
         gg(IRHOU) = rho * v * u
         gg(IRHOV) = rho * v * v + p
         gg(IRHOW) = rho * v * w
         gg(IRHOE) = rho * v * h

         hh(IRHO)  = rho * w
         hh(IRHOU) = rho * w * u
         hh(IRHOV) = rho * w * v
         hh(IRHOW) = rho * w * w + p
         hh(IRHOE) = rho * w * h
!
!        Compute the sharp flux
!        ----------------------
         fSharp = ff*Ja(IX) + gg*Ja(IY) + hh*Ja(IZ)

      end subroutine EntropyConserving_TwoPointFlux

      subroutine Chandrasekar_TwoPointFlux(QL,QR,JaL,JaR,fSharp)
         !$acc routine seq
         use SMConstants
         use PhysicsStorage_NS
         use Utilities, only: logarithmicMean
         implicit none
         real(kind=RP), intent(in)       :: QL(1:NCONS)
         real(kind=RP), intent(in)       :: QR(1:NCONS)
         real(kind=RP), intent(in)       :: JaL(1:NDIM)
         real(kind=RP), intent(in)       :: JaR(1:NDIM)
         real(kind=RP), intent(out)      :: fSharp(NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: invRhoL, rhoL, uL, vL, wL, pL, betaL
         real(kind=RP)     :: invRhoR, rhoR, uR, vR, wR, pR, betaR
         real(kind=RP)     :: rho, u, v, w, h, p, betaLog
         real(kind=RP)     :: Ja(1:NDIM)
         real(kind=RP)     :: ff(NCONS), gg(NCONS), hh(NCONS)

         invRhoL = 1.0_RP / QL(IRHO)   ; invRhoR = 1.0_RP / QR(IRHO)
         rhoL = QL(IRHO)               ; rhoR = QR(IRHO)
         uL = invRhoL * QL(IRHOU)      ; uR = invRhoR * QR(IRHOU)
         vL = invRhoL * QL(IRHOV)      ; vR = invRhoR * QR(IRHOV)
         wL = invRhoL * QL(IRHOW)      ; wR = invRhoR * QR(IRHOW)

         pL = thermodynamics % GammaMinus1 * ( QL(IRHOE) - 0.5_RP * (   QL(IRHOU) * uL &
                                                                      + QL(IRHOV) * vL &
                                                                      + QL(IRHOW) * wL ))

         pR = thermodynamics % GammaMinus1 * ( QR(IRHOE) - 0.5_RP * (   QR(IRHOU) * uR &
                                                                      + QR(IRHOV) * vR &
                                                                      + QR(IRHOW) * wR ))
!
!        Compute Chandrasekar's variables
!        --------------------------------
         betaL = 0.5_RP * rhoL / pL    ; betaR = 0.5_RP * rhoR / pR
         call logarithmicMean(betaL, betaR, betaLog)

         call logarithmicMean(rhoL,rhoR,rho)
         u   = AVERAGE(uL, uR)
         v   = AVERAGE(vL, vR)
         w   = AVERAGE(wL, wR)
         p   = 0.5_RP * (rhoL + rhoR) / (betaL + betaR)
         h   =   0.5_RP/(betaLog*(thermodynamics % GammaMinus1)) &
               - 0.5_RP*AVERAGE(POW2(uL)+POW2(vL)+POW2(wL), POW2(uR)+POW2(vR)+POW2(wR)) &
               + p/rho + POW2(u) + POW2(v) + POW2(w)
!
!        Average metrics
!        ---------------
         Ja = 0.5_RP * (JaL + JaR)
!
!        Compute the flux
!        ----------------
         ff(IRHO)  = rho * u
         ff(IRHOU) = rho * u * u + p
         ff(IRHOV) = rho * u * v
         ff(IRHOW) = rho * u * w
         ff(IRHOE) = rho * u * h

         gg(IRHO)  = rho * v
         gg(IRHOU) = rho * v * u
         gg(IRHOV) = rho * v * v + p
         gg(IRHOW) = rho * v * w
         gg(IRHOE) = rho * v * h

         hh(IRHO)  = rho * w
         hh(IRHOU) = rho * w * u
         hh(IRHOV) = rho * w * v
         hh(IRHOW) = rho * w * w + p
         hh(IRHOE) = rho * w * h
!
!        Compute the sharp flux
!        ----------------------
         fSharp = ff*Ja(IX) + gg*Ja(IY) + hh*Ja(IZ)

      end subroutine Chandrasekar_TwoPointFlux

      subroutine KEPEP_TwoPointFlux(average, QL,QR,JaL,JaR,fSharp)
         !$acc routine seq
         implicit none
         integer,       intent(in)       :: average
         real(kind=RP), intent(in)       :: QL(1:NCONS)
         real(kind=RP), intent(in)       :: QR(1:NCONS)
         real(kind=RP), intent(in)       :: JaL(1:NDIM)
         real(kind=RP), intent(in)       :: JaR(1:NDIM)
         real(kind=RP), intent(out)      :: fSharp(NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: invRhoL, pL
         real(kind=RP)     :: invRhoR, pR

         invRhoL = 1.0_RP / QL(IRHO)   ; invRhoR = 1.0_RP / QR(IRHO)

         pL = thermodynamics % GammaMinus1 * ( QL(IRHOE) - 0.5_RP * invRhoL * (   POW2(QL(IRHOU)) &
                                                                                + POW2(QL(IRHOV)) &
                                                                                + POW2(QL(IRHOW)) ))

         pR = thermodynamics % GammaMinus1 * ( QR(IRHOE) - 0.5_RP * invRhoR * (   POW2(QR(IRHOU)) &
                                                                                + POW2(QR(IRHOV)) &
                                                                                + POW2(QR(IRHOW)) ))

         call KEPEP_NormalFlux(average, QL, QR, pL, pR, invRhoL, invRhoR, AVERAGE(JaL(IX), JaR(IX)), &
                               AVERAGE(JaL(IY), JaR(IY)), AVERAGE(JaL(IZ), JaR(IZ)), fSharp)

      end subroutine KEPEP_TwoPointFlux
!
!     ------------------------------------------------------------------------------------------
!     Kinetic energy and pressure equilibrium preserving fluxes in the direction n, which is
!     the averaged contravariant metric vector in the volume terms (not a unit vector). With
!     {{a}} = (aL+aR)/2, vn = v.n and e = p/((gamma-1)rho), they share the structure
!
!        mass:       f_rho = rho# {{vn}}
!        momentum:   f_rho {{v}} + {{p}} n
!        energy:     f_rho e# + f_rho (vL.vR)/2 + (pL vnR + pR vnL)/2
!
!     and differ in the means rho# and e#. With a^ = (aR-aL)/(aR+aL), a^H = 2 aL aR/(aL+aR),
!     S_N(x) = sum_{n=0}^N x^2n/(2n+1) and G_N(x) = sum_{n=0}^N x^2n:
!
!        average                        rho#                       e#
!        ranocha                        rho^log                    1/((gamma-1)(rho/p)^log)
!        shima                          {{rho}}                    {{p}}/((gamma-1){{rho}})
!        de michele-coppola             {{rho}}/S_N(rho^)          e^H S_N(e^)
!        de michele-coppola harmonic    rho^H G_N/S_N(rho^)        {{e}} S_N/G_N(e^)
!        de michele-coppola geometric   sqrt(rhoL rhoR)            sqrt(eL eR)
!        pirozzoli harmonic             rho^H                      energy flux f_rho {{H}} instead
!
!     Only ranocha conserves entropy. The first two De Michele-Coppola fluxes tend to it as N
!     grows, since a^log = {{a}}/S_inf(a^).
!
!     References:
!        Ranocha and Gassner 2021, arXiv:2009.13139, Eq. 14 (ranocha) and Eq. 36 (shima)
!        De Michele and Coppola 2023, arXiv:2307.10918, Eq. 13 (de michele-coppola) and Eq. 9
!           (geometric)
!        De Michele and Coppola 2024, arXiv:2407.03299, Eqs. 51-52 (harmonic) and Eq. 53
!           (pirozzoli harmonic). The definitions of a^ and a^H are those of the 2023 paper:
!           the ones printed in the preprint of 2024 miss a factor 1/2 and 2, respectively
!     ------------------------------------------------------------------------------------------
!
      subroutine KEPEP_NormalFlux(average, QL, QR, pL, pR, invRhoL, invRhoR, nx, ny, nz, flux)
         !$acc routine seq
         use RiemannSolvers_NSKeywordsModule
         use Utilities, only: logarithmicMeanRatio
         implicit none
         integer,       intent(in)       :: average
         real(kind=RP), intent(in)       :: QL(1:NCONS)
         real(kind=RP), intent(in)       :: QR(1:NCONS)
         real(kind=RP), intent(in)       :: pL, pR
         real(kind=RP), intent(in)       :: invRhoL, invRhoR
         real(kind=RP), intent(in)       :: nx, ny, nz
         real(kind=RP), intent(out)      :: flux(1:NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: rhoL, uL, vL, wL, vnL, eL
         real(kind=RP)     :: rhoR, uR, vR, wR, vnR, eR
         real(kind=RP)     :: rho, e, p, S, G

         rhoL = QL(IRHO)               ; rhoR = QR(IRHO)
         uL = invRhoL * QL(IRHOU)      ; uR = invRhoR * QR(IRHOU)
         vL = invRhoL * QL(IRHOV)      ; vR = invRhoR * QR(IRHOV)
         wL = invRhoL * QL(IRHOW)      ; wR = invRhoR * QR(IRHOW)
         vnL = uL*nx + vL*ny + wL*nz   ; vnR = uR*nx + vR*ny + wR*nz
         eL = pL * invRhoL * thermodynamics % invGammaMinus1
         eR = pR * invRhoR * thermodynamics % invGammaMinus1
         p  = AVERAGE(pL, pR)
!
!        Mean density and mean internal energy
!        -------------------------------------
         rho = AVERAGE(rhoL, rhoR)
         e   = 0.0_RP

         select case (average)
         case (RANOCHA_AVG)
            call logarithmicMeanRatio(rhoL, rhoR, S)
            rho = rho / S
            call logarithmicMeanRatio(eL, eR, S)
            e   = 2.0_RP * eL * eR / (eL + eR) * S

         case (SHIMA_AVG)
            e   = p * thermodynamics % invGammaMinus1 / rho

         case (DMC_AVG)
            call TruncatedMeanSeries(rhoL, rhoR, S, G)
            rho = rho / S
            call TruncatedMeanSeries(eL, eR, S, G)
            e   = 2.0_RP * eL * eR / (eL + eR) * S

         case (DMC_HARMONIC_AVG)
            call TruncatedMeanSeries(rhoL, rhoR, S, G)
            rho = rhoL * rhoR / rho * G / S
            call TruncatedMeanSeries(eL, eR, S, G)
            e   = AVERAGE(eL, eR) * S / G

         case (DMC_GEOMETRIC_AVG)
            rho = sqrt(rhoL * rhoR)
            e   = sqrt(eL * eR)

         case (PIROZZOLI_HARMONIC_AVG)
            rho = rhoL * rhoR / rho

         end select
!
!        Compute the flux
!        ----------------
         flux(IRHO)  = rho * AVERAGE(vnL, vnR)
         flux(IRHOU) = flux(IRHO) * AVERAGE(uL, uR) + p * nx
         flux(IRHOV) = flux(IRHO) * AVERAGE(vL, vR) + p * ny
         flux(IRHOW) = flux(IRHO) * AVERAGE(wL, wR) + p * nz

         if (average .eq. PIROZZOLI_HARMONIC_AVG) then
            flux(IRHOE) = flux(IRHO) * AVERAGE((QL(IRHOE) + pL)*invRhoL, (QR(IRHOE) + pR)*invRhoR)

         else
            flux(IRHOE) = flux(IRHO) * (e + 0.5_RP*(uL*uR + vL*vR + wL*wR)) + 0.5_RP*(pL*vnR + pR*vnL)

         end if

      end subroutine KEPEP_NormalFlux
!
!     ------------------------------------------------------------------------------
!     S = sum_{n=0}^N x^2n/(2n+1) and G = sum_{n=0}^N x^2n, with x = (aR-aL)/(aR+aL)
!     and N = averagingSeriesOrder
!     ------------------------------------------------------------------------------
!
      subroutine TruncatedMeanSeries(aL, aR, S, G)
         !$acc routine seq
         implicit none
         real(kind=RP), intent(in)  :: aL, aR
         real(kind=RP), intent(out) :: S, G
!
!        ---------------
!        Local variables
!        ---------------
!
         integer           :: n
         real(kind=RP)     :: x2

         x2 = POW2((aR - aL) / (aR + aL))
         S  = 1.0_RP / real(2*averagingSeriesOrder + 1, kind=RP)
         G  = 1.0_RP

         !$acc loop seq
         do n = averagingSeriesOrder - 1, 0, -1
            S = 1.0_RP / real(2*n + 1, kind=RP) + x2 * S
            G = 1.0_RP + x2 * G
         end do

      end subroutine TruncatedMeanSeries

      subroutine CentralRiemannSolver_Rotref(Nx, Ny, QLeft, QRight, nHat, t1, t2, x, omega, x0, flux)
         !$acc routine vector
         use SMConstants
         use PhysicsStorage_NS
         implicit none
         integer, intent(in)             :: Nx, Ny
         real(kind=RP), intent(in)       :: QLeft(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: QRight(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: nHat(1:NDIM, 0:Nx, 0:Ny), t1(NDIM, 0:Nx, 0:Ny), t2(NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: x(1:NDIM, 0:Nx, 0:Ny), omega(1:NDIM), x0(1:NDIM)
         real(kind=RP), intent(out)      :: flux(1:NCONS, 0:Nx, 0:Ny)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP) :: rhoL, rhouL, rhovL, rhowL, rhoeL, pL, rhoV2L
         real(kind=RP) :: rhoR, rhouR, rhovR, rhowR, rhoeR, pR, rhoV2R
         real(kind=RP) :: invRhoL, invRhoR
         real(kind=RP) :: QLRot(5), QRRot(5)
         real(kind=RP) :: omega_x_r(NDIM), omega_x_r_rot(NDIM)
         integer :: i,j
!
!        Rotate the variables to the face local frame using normal and tangent vectors
!        -----------------------------------------------------------------------------
         !$acc loop vector collapse(2) private(QLRot, QRRot, omega_x_r, omega_x_r_rot)
         do j = 0, Ny ; do i = 0, Nx

            rhoL = QLeft(1,i,j)
            rhoR = QRight(1,i,j)
            invRhoL = 1.0_RP / rhoL
            invRhoR = 1.0_RP / rhoR

            rhouL = QLeft(2,i,j) * nHat(1,i,j) + QLeft(3,i,j) * nHat(2,i,j) + QLeft(4,i,j) * nHat(3,i,j)
            rhovL = QLeft(2,i,j) * t1(1,i,j)   + QLeft(3,i,j) * t1(2,i,j)   + QLeft(4,i,j) * t1(3,i,j)
            rhowL = QLeft(2,i,j) * t2(1,i,j)   + QLeft(3,i,j) * t2(2,i,j)   + QLeft(4,i,j) * t2(3,i,j)

            rhouR = QRight(2,i,j) * nHat(1,i,j) + QRight(3,i,j) * nHat(2,i,j) + QRight(4,i,j) * nHat(3,i,j)
            rhovR = QRight(2,i,j) * t1(1,i,j)   + QRight(3,i,j) * t1(2,i,j)   + QRight(4,i,j) * t1(3,i,j)
            rhowR = QRight(2,i,j) * t2(1,i,j)   + QRight(3,i,j) * t2(2,i,j)   + QRight(4,i,j) * t2(3,i,j)

            rhoeL = QLeft(5,i,j)
            rhoeR = QRight(5,i,j)

            rhoV2L = (POW2(rhouL) + POW2(rhovL) + POW2(rhowL)) * invRhoL
            rhoV2R = (POW2(rhouR) + POW2(rhovR) + POW2(rhowR)) * invRhoR

            pL = thermodynamics % GammaMinus1 * (rhoeL - 0.5_RP * rhoV2L)
            pR = thermodynamics % GammaMinus1 * (rhoeR - 0.5_RP * rhoV2R)
!
!           Project omega x r into the face-aligned coordinate system
!           ---------------------------------------------------------
            omega_x_r = FrameVelocity(omega, x(:,i,j), x0)

            omega_x_r_rot(IX) = omega_x_r(IX)*nHat(IX,i,j) + omega_x_r(IY)*nHat(IY,i,j) + omega_x_r(IZ)*nHat(IZ,i,j)
            omega_x_r_rot(IY) = omega_x_r(IX)*t1(IX,i,j)   + omega_x_r(IY)*t1(IY,i,j)   + omega_x_r(IZ)*t1(IZ,i,j)
            omega_x_r_rot(IZ) = omega_x_r(IX)*t2(IX,i,j)   + omega_x_r(IY)*t2(IY,i,j)   + omega_x_r(IZ)*t2(IZ,i,j)
!
!           Perform the average using the averaging function
!           ------------------------------------------------
            QLRot = (/ rhoL, rhouL, rhovL, rhowL, rhoeL /)
            QRRot = (/ rhoR, rhouR, rhovR, rhowR, rhoeR /)
            call AveragedStateRotref_Selector(QLRot, QRRot, pL, pR, invRhoL, invRhoR, omega_x_r_rot, x0, flux(:,i,j))
!
!           ************************************************
!           Return momentum equations to the cartesian frame
!           ************************************************
!
            rhouL = flux(2,i,j)   ! reuse as temporaries for the rotated momentum flux
            rhovL = flux(3,i,j)
            rhowL = flux(4,i,j)

            flux(2,i,j) = nHat(1,i,j)*rhouL + t1(1,i,j)*rhovL + t2(1,i,j)*rhowL
            flux(3,i,j) = nHat(2,i,j)*rhouL + t1(2,i,j)*rhovL + t2(2,i,j)*rhowL
            flux(4,i,j) = nHat(3,i,j)*rhouL + t1(3,i,j)*rhovL + t2(3,i,j)*rhowL

         end do  ;  end do

      end subroutine CentralRiemannSolver_Rotref

      subroutine LxFRiemannSolver_Rotref(Nx, Ny, QLeft, QRight, nHat, t1, t2, x, omega, x0, flux)
         !$acc routine vector
         use Physics_NS, only: EulerFlux_Rotref
         implicit none
         integer, intent(in)        :: Nx, Ny
         real(kind=RP), intent(in)  :: QLeft(1:NCONS, 0:Nx, 0:Ny), QRight(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)  :: nHat(1:NDIM, 0:Nx, 0:Ny), t1(1:NDIM, 0:Nx, 0:Ny), t2(1:NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)  :: x(1:NDIM, 0:Nx, 0:Ny), omega(1:NDIM), x0(1:NDIM)
         real(kind=RP), intent(out) :: flux(1:NCONS, 0:Nx, 0:Ny)

         real(kind=RP) :: FL(NCONS,NDIM), FR(NCONS,NDIM)
         real(kind=RP) :: uL, uR, aL, aR, pL, pR, lambda
         real(kind=RP) :: omega_x_r(NDIM), u_abs_L(NDIM), u_abs_R(NDIM)
         integer :: i, j

         !$acc loop vector collapse(2) private(FL, FR, omega_x_r, u_abs_L, u_abs_R)
         do j = 0, Ny
         do i = 0, Nx

         omega_x_r = FrameVelocity(omega, x(:,i,j), x0)

         call EulerFlux_Rotref(QLeft(:,i,j), x(:,i,j), omega, x0, FL)
         call EulerFlux_Rotref(QRight(:,i,j), x(:,i,j), omega, x0, FR)

         u_abs_L = [QLeft(IRHOU,i,j), QLeft(IRHOV,i,j), QLeft(IRHOW,i,j)] / QLeft(IRHO,i,j)
         u_abs_R = [QRight(IRHOU,i,j), QRight(IRHOV,i,j), QRight(IRHOW,i,j)] / QRight(IRHO,i,j)

         uL = dot_product(u_abs_L - omega_x_r, nHat(:,i,j))
         uR = dot_product(u_abs_R - omega_x_r, nHat(:,i,j))

         pL = thermodynamics % gammaMinus1 * (QLeft(IRHOE,i,j) - 0.5_RP*QLeft(IRHO,i,j)*dot_product(u_abs_L, u_abs_L))
         pR = thermodynamics % gammaMinus1 * (QRight(IRHOE,i,j) - 0.5_RP*QRight(IRHO,i,j)*dot_product(u_abs_R, u_abs_R))

         aL = sqrt(thermodynamics % gamma*pL/QLeft(IRHO,i,j))
         aR = sqrt(thermodynamics % gamma*pR/QRight(IRHO,i,j))

         lambda = max(abs(uL) + aL, abs(uR) + aR)

         flux(:,i,j) = 0.5_RP*(FL(:,IX)*nHat(IX,i,j) + FL(:,IY)*nHat(IY,i,j) + FL(:,IZ)*nHat(IZ,i,j) + &
                               FR(:,IX)*nHat(IX,i,j) + FR(:,IY)*nHat(IY,i,j) + FR(:,IZ)*nHat(IZ,i,j) - &
                               lambda*(QRight(:,i,j) - QLeft(:,i,j)))

         enddo
         enddo
      end subroutine LxFRiemannSolver_Rotref

      subroutine RoeRiemannSolver_Rotref(Nx, Ny, QLeft, QRight, nHat, t1, t2, x, omega, x0, flux)
         !$acc routine vector
         implicit none
         integer, intent(in)             :: Nx, Ny
         real(kind=RP), intent(in)       :: QLeft(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: QRight(1:NCONS, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: nHat(1:NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: t1(1:NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: t2(1:NDIM, 0:Nx, 0:Ny)
         real(kind=RP), intent(in)       :: x(1:NDIM, 0:Nx, 0:Ny), omega(1:NDIM), x0(1:NDIM)
         real(kind=RP), intent(out)      :: flux(1:NCONS, 0:Nx, 0:Ny)

         REAL(KIND=RP) :: rho , rhou , rhov , rhow  , rhoe
         REAL(KIND=RP) :: rhon, rhoun, rhovn, rhown , rhoen
         REAL(KIND=RP) :: ul  , vl   , wl   , pleft , ql  , hl  , betal, qul
         REAL(KIND=RP) :: ur  , vr   , wr   , pright, qr  , hr  , betar, qur
         REAL(KIND=RP) :: rtd , utd_abs, vtd_abs, wtd_abs, utd_rel, vtd_rel, wtd_rel
         REAL(KIND=RP) :: htd , atd2, atd, qtd, qtd_abs
         REAL(KIND=RP) :: dw1 , sp1  , sp1m , hd1m  , eta1, udw1, rql
         REAL(KIND=RP) :: dw4 , sp4  , sp4p , hd4   , eta4, udw4, rqr
         REAL(KIND=RP) :: ds = 1.0_RP
         REAL(KIND=RP) :: omega_x_r(NDIM)
         integer :: i, j

         !$acc loop vector collapse(2) private(omega_x_r)
         do j = 0, Ny
         do i = 0, Nx

         omega_x_r = FrameVelocity(omega, x(:,i,j), x0)

         rho  = QLeft(1,i,j)
         rhou = QLeft(2,i,j)
         rhov = QLeft(3,i,j)
         rhow = QLeft(4,i,j)
         rhoe = QLeft(5,i,j)

         rhon  = QRight(1,i,j)
         rhoun = QRight(2,i,j)
         rhovn = QRight(3,i,j)
         rhown = QRight(4,i,j)
         rhoen = QRight(5,i,j)

         ul = rhou/rho
         vl = rhov/rho
         wl = rhow/rho
         pleft = (thermodynamics % gamma-1._RP)*(rhoe - 0.5_RP/rho*(rhou**2 + rhov**2 + rhow**2))

         ur = rhoun/rhon
         vr = rhovn/rhon
         wr = rhown/rhon
         pright = (thermodynamics % gamma-1._RP)*(rhoen - 0.5_RP/rhon*(rhoun**2 + rhovn**2 + rhown**2))

         ql = nHat(1,i,j)*(ul - omega_x_r(IX)) + nHat(2,i,j)*(vl - omega_x_r(IY)) + nHat(3,i,j)*(wl - omega_x_r(IZ))
         qr = nHat(1,i,j)*(ur - omega_x_r(IX)) + nHat(2,i,j)*(vr - omega_x_r(IY)) + nHat(3,i,j)*(wr - omega_x_r(IZ))
         qul = nHat(1,i,j)*ul + nHat(2,i,j)*vl + nHat(3,i,j)*wl
         qur = nHat(1,i,j)*ur + nHat(2,i,j)*vr + nHat(3,i,j)*wr
         hl = 0.5_RP*(ul*ul + vl*vl + wl*wl) + thermodynamics % gamma/(thermodynamics % gamma-1._RP)*pleft/rho
         hr = 0.5_RP*(ur*ur + vr*vr + wr*wr) + thermodynamics % gamma/(thermodynamics % gamma-1._RP)*pright/rhon

         rtd = sqrt(rho*rhon)
         betal = rho/(rho + rtd)
         betar = 1._RP - betal

         ! Averaged absolute velocities
         utd_abs = betal*ul + betar*ur
         vtd_abs = betal*vl + betar*vr
         wtd_abs = betal*wl + betar*wr

         ! Averaged relative velocities
         utd_rel = utd_abs - omega_x_r(IX)
         vtd_rel = vtd_abs - omega_x_r(IY)
         wtd_rel = wtd_abs - omega_x_r(IZ)

         htd = betal*hl + betar*hr
         atd2 = (thermodynamics % gamma-1._RP)*(htd - 0.5_RP*(utd_abs*utd_abs + vtd_abs*vtd_abs + wtd_abs*wtd_abs))
         atd = sqrt(atd2)
         qtd = utd_rel*nHat(1,i,j) + vtd_rel*nHat(2,i,j) + wtd_rel*nHat(3,i,j)
         qtd_abs = utd_abs*nHat(1,i,j) + vtd_abs*nHat(2,i,j) + wtd_abs*nHat(3,i,j)

         IF(qtd >= 0.0_RP) THEN
            dw1 = 0.5_RP*((pright - pleft)/atd2 - (qr - ql)*rtd/atd)
            sp1 = qtd - atd
            sp1m = min(sp1,0.0_RP)
            hd1m = ((thermodynamics % gamma+1._RP)/4._RP*atd/rtd)*dw1
            eta1 = max(-abs(sp1) - hd1m,0.0_RP)
            udw1 = dw1*(sp1m - 0.5_RP*eta1)
            rql = rho*ql
            flux(1,i,j) = ds*(rql + udw1)
            flux(2,i,j) = ds*(rql*ul + pleft*nHat(1,i,j) + udw1*(utd_abs - atd*nHat(1,i,j)))
            flux(3,i,j) = ds*(rql*vl + pleft*nHat(2,i,j) + udw1*(vtd_abs - atd*nHat(2,i,j)))
            flux(4,i,j) = ds*(rql*wl + pleft*nHat(3,i,j) + udw1*(wtd_abs - atd*nHat(3,i,j)))
            flux(5,i,j) = ds*(rhoe*ql + pleft*qul + udw1*(htd - qtd_abs*atd))
         ELSE
            dw4 = 0.5_RP*((pright - pleft)/atd2 + (qr - ql)*rtd/atd)
            sp4 = qtd + atd
            sp4p = max(sp4,0.0_RP)
            hd4 = ((thermodynamics % gamma+1._RP)/4._RP*atd/rtd)*dw4
            eta4 = max(-abs(sp4) + hd4,0.0_RP)
            udw4 = dw4*(sp4p + 0.5_RP*eta4)
            rqr = rhon*qr
            flux(1,i,j) = ds*(rqr - udw4)
            flux(2,i,j) = ds*(rqr*ur + pright*nHat(1,i,j) - udw4*(utd_abs + atd*nHat(1,i,j)))
            flux(3,i,j) = ds*(rqr*vr + pright*nHat(2,i,j) - udw4*(vtd_abs + atd*nHat(2,i,j)))
            flux(4,i,j) = ds*(rqr*wr + pright*nHat(3,i,j) - udw4*(wtd_abs + atd*nHat(3,i,j)))
            flux(5,i,j) = ds*(rhoen*qr + pright*qur - udw4*(htd + qtd_abs*atd))
         ENDIF

         enddo
         enddo

      end subroutine RoeRiemannSolver_Rotref

      subroutine StandardAverage_Rotref(QLeft, QRight, pL, pR, invRhoL, invRhoR, omega_x_r, x0, flux)
         !$acc routine seq
         implicit none
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: pL, pR
         real(kind=RP), intent(in)       :: invRhoL, invRhoR
         real(kind=RP), intent(in)       :: omega_x_r(1:NDIM)
         real(kind=RP), intent(in)       :: x0(1:NDIM)
         real(kind=RP), intent(out)      :: flux(1:NCONS)
         real(kind=RP)     :: uL, vL, wL, uL_r
         real(kind=RP)     :: uR, vR, wR, uR_r

         uL = invRhoL * QLeft(IRHOU)      ; uR = invRhoR * QRight(IRHOU)
         vL = invRhoL * QLeft(IRHOV)      ; vR = invRhoR * QRight(IRHOV)
         wL = invRhoL * QLeft(IRHOW)      ; wR = invRhoR * QRight(IRHOW)

         uL_r = uL - omega_x_r(IX)
         uR_r = uR - omega_x_r(IX)

         flux(IRHO)  = 0.5_RP * ( QLeft(IRHO) * uL_r + QRight(IRHO) * uR_r )
         flux(IRHOU) = 0.5_RP * ( QLeft(IRHO) * uL_r * uL + QRight(IRHO) * uR_r * uR + pL + pR )
         flux(IRHOV) = 0.5_RP * ( QLeft(IRHO) * uL_r * vL + QRight(IRHO) * uR_r * vR )
         flux(IRHOW) = 0.5_RP * ( QLeft(IRHO) * uL_r * wL + QRight(IRHO) * uR_r * wR )
         flux(IRHOE) = 0.5_RP * ( QLeft(IRHOE) * uL_r + pL * uL + QRight(IRHOE) * uR_r + pR * uR )

      end subroutine StandardAverage_Rotref

      subroutine KennedyGruberAverage_Rotref(QLeft, QRight, pL, pR, invRhoL, invRhoR, omega_x_r, x0, flux)
         !$acc routine seq
         implicit none
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: pL, pR
         real(kind=RP), intent(in)       :: invRhoL, invRhoR
         real(kind=RP), intent(in)       :: omega_x_r(1:NDIM)
         real(kind=RP), intent(in)       :: x0(1:NDIM)
         real(kind=RP), intent(out)      :: flux(1:NCONS)
         real(kind=RP)     :: uL, vL, wL
         real(kind=RP)     :: uR, vR, wR
         real(kind=RP)     :: rho, u, v, w, e, p, u_r

         uL = invRhoL * QLeft(IRHOU)      ; uR = invRhoR * QRight(IRHOU)
         vL = invRhoL * QLeft(IRHOV)      ; vR = invRhoR * QRight(IRHOV)
         wL = invRhoL * QLeft(IRHOW)      ; wR = invRhoR * QRight(IRHOW)

         rho = 0.5_RP * (QLeft(IRHO) + QRight(IRHO))
         u   = 0.5_RP * (uL + uR)
         v   = 0.5_RP * (vL + vR)
         w   = 0.5_RP * (wL + wR)
         p   = 0.5_RP * (pL + pR)
         e   = 0.5_RP * (QLeft(IRHOE)*invRhoL + QRight(IRHOE)*invRhoR)
         u_r = u - omega_x_r(IX)

         flux(IRHO)  = rho * u_r
         flux(IRHOU) = rho * u_r * u + p
         flux(IRHOV) = rho * u_r * v
         flux(IRHOW) = rho * u_r * w
         flux(IRHOE) = rho * u_r * e + p * u

      end subroutine KennedyGruberAverage_Rotref

      subroutine ChandrasekarAverage_Rotref(QLeft, QRight, pL, pR, invRhoL, invRhoR, omega_x_r, x0, flux)
         !$acc routine seq
         use SMConstants
         use Utilities, only: logarithmicMean
         implicit none
         real(kind=RP), intent(in)       :: QLeft(1:NCONS)
         real(kind=RP), intent(in)       :: QRight(1:NCONS)
         real(kind=RP), intent(in)       :: pL, pR
         real(kind=RP), intent(in)       :: invRhoL, invRhoR
         real(kind=RP), intent(in)       :: omega_x_r(1:NDIM)
         real(kind=RP), intent(in)       :: x0(1:NDIM)
         real(kind=RP), intent(out)      :: flux(1:NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: rhoL, uL, vL, wL, betaL
         real(kind=RP)     :: rhoR, uR, vR, wR, betaR
         real(kind=RP)     :: rho, u, v, w, h, p, betaLog
         real(kind=RP)     :: uL_r, uR_r, u_r

         rhoL = QLeft(IRHO)               ; rhoR = QRight(IRHO)
         uL = invRhoL * QLeft(IRHOU)      ; uR = invRhoR * QRight(IRHOU)
         vL = invRhoL * QLeft(IRHOV)      ; vR = invRhoR * QRight(IRHOV)
         wL = invRhoL * QLeft(IRHOW)      ; wR = invRhoR * QRight(IRHOW)
!
!        Compute relative velocities at left and right states
!        ----------------------------------------------------
         uL_r = uL - omega_x_r(IX)
         uR_r = uR - omega_x_r(IX)
!
!        Compute Chandrasekar's variables
!        --------------------------------
         betaL = 0.5_RP * rhoL / pL    ; betaR = 0.5_RP * rhoR / pR
         call logarithmicMean(betaL, betaR, betaLog)

         call logarithmicMean(rhoL,rhoR,rho)
         u   = AVERAGE(uL, uR)
         v   = AVERAGE(vL, vR)
         w   = AVERAGE(wL, wR)
         p   = 0.5_RP * (rhoL + rhoR) / (betaL + betaR)
         h   =   0.5_RP/(betaLog*(thermodynamics % GammaMinus1)) &
               - 0.5_RP*AVERAGE(POW2(uL)+POW2(vL)+POW2(wL), POW2(uR)+POW2(vR)+POW2(wR)) &
               + p/rho + POW2(u) + POW2(v) + POW2(w)

         u_r = AVERAGE(uL_r, uR_r)
!
!        Compute the flux
!        ----------------
         flux(IRHO)  = rho * u_r
         flux(IRHOU) = rho * u_r * u + p
         flux(IRHOV) = rho * u_r * v
         flux(IRHOW) = rho * u_r * w
         flux(IRHOE) = rho * u_r * h + p * omega_x_r(IX)

      end subroutine ChandrasekarAverage_Rotref

      subroutine StandardDG_TwoPointFlux_Rotref(QL, QR, xL, xR, JaL, JaR, omega, x0, fSharp)
         !$acc routine seq
         implicit none
         real(kind=RP), intent(in)  :: QL(NCONS), QR(NCONS)
         real(kind=RP), intent(in)  :: xL(NDIM), xR(NDIM)
         real(kind=RP), intent(in)  :: JaL(NDIM), JaR(NDIM)
         real(kind=RP), intent(in)  :: omega(NDIM), x0(NDIM)
         real(kind=RP), intent(out) :: fSharp(NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: invRhoL, uL, vL, wL, pL
         real(kind=RP)     :: invRhoR, uR, vR, wR, pR
         real(kind=RP)     :: uL_r, vL_r, wL_r, omega_x_Lr(NDIM)
         real(kind=RP)     :: uR_r, vR_r, wR_r, omega_x_Rr(NDIM)
         real(kind=RP)     :: xL_rel(NDIM), xR_rel(NDIM)
         real(kind=RP)     :: Ja(1:NDIM)
         real(kind=RP)     :: f(NCONS), g(NCONS), h(NCONS)

         invRhoL = 1.0_RP / QL(IRHO)   ; invRhoR = 1.0_RP / QR(IRHO)
         uL = invRhoL * QL(IRHOU)      ; uR = invRhoR * QR(IRHOU)
         vL = invRhoL * QL(IRHOV)      ; vR = invRhoR * QR(IRHOV)
         wL = invRhoL * QL(IRHOW)      ; wR = invRhoR * QR(IRHOW)

         pL = thermodynamics % GammaMinus1 * ( QL(IRHOE) - 0.5_RP * (QL(IRHOU) * uL + QL(IRHOV) * vL + QL(IRHOW) * wL ))
         pR = thermodynamics % GammaMinus1 * ( QR(IRHOE) - 0.5_RP * (QR(IRHOU) * uR + QR(IRHOV) * vR + QR(IRHOW) * wR ))
!
!        Average metrics: (Note: Here all average (1/2)s are accounted later)
!        ---------------
         Ja = (JaL + JaR)

         xL_rel = xL - x0
         xR_rel = xR - x0
         omega_x_Lr(IX) = omega(IY)*xL_rel(IZ) - omega(IZ)*xL_rel(IY)
         omega_x_Lr(IY) = omega(IZ)*xL_rel(IX) - omega(IX)*xL_rel(IZ)
         omega_x_Lr(IZ) = omega(IX)*xL_rel(IY) - omega(IY)*xL_rel(IX)

         omega_x_Rr(IX) = omega(IY)*xR_rel(IZ) - omega(IZ)*xR_rel(IY)
         omega_x_Rr(IY) = omega(IZ)*xR_rel(IX) - omega(IX)*xR_rel(IZ)
         omega_x_Rr(IZ) = omega(IX)*xR_rel(IY) - omega(IY)*xR_rel(IX)

         uL_r = uL - omega_x_Lr(IX)
         vL_r = vL - omega_x_Lr(IY)
         wL_r = wL - omega_x_Lr(IZ)
         uR_r = uR - omega_x_Rr(IX)
         vR_r = vR - omega_x_Rr(IY)
         wR_r = wR - omega_x_Rr(IZ)
!
!        Compute the flux
!        ----------------
         f(IRHO)  = ( QL(IRHO)  * uL_r                + QR(IRHO) * uR_r )
         f(IRHOU) = ( QL(IRHO)  * uL_r * uL + pL      + QR(IRHO) * uR_r * uR + pR )
         f(IRHOV) = ( QL(IRHO)  * uL_r * vL           + QR(IRHO) * uR_r * vR )
         f(IRHOW) = ( QL(IRHO)  * uL_r * wL           + QR(IRHO) * uR_r * wR )
         f(IRHOE) = ( QL(IRHOE) * uL_r      + pL* uL  + QR(IRHOE)* uR_r      + pR*uR )

         g(IRHO)  = ( QL(IRHO)  * vL_r                + QR(IRHO) * vR_r )
         g(IRHOU) = ( QL(IRHO)  * vL_r * uL           + QR(IRHO) * vR_r * uR )
         g(IRHOV) = ( QL(IRHO)  * vL_r * vL + pL      + QR(IRHO) * vR_r * vR + pR )
         g(IRHOW) = ( QL(IRHO)  * vL_r * wL           + QR(IRHO) * vR_r * wR )
         g(IRHOE) = ( QL(IRHOE) * vL_r      + pL* vL  + QR(IRHOE)* vR_r      + pR*vR )

         h(IRHO)  = ( QL(IRHO)  * wL_r                + QR(IRHO) * wR_r )
         h(IRHOU) = ( QL(IRHO)  * wL_r * uL           + QR(IRHO) * wR_r * uR )
         h(IRHOV) = ( QL(IRHO)  * wL_r * vL           + QR(IRHO) * wR_r * vR )
         h(IRHOW) = ( QL(IRHO)  * wL_r * wL + pL      + QR(IRHO) * wR_r * wR + pR )
         h(IRHOE) = ( QL(IRHOE) * wL_r      + pL* wL  + QR(IRHOE)* wR_r      + pR*wR )
!        Compute the sharp flux (And account for the (1/2)^2)
!        ----------------------
         fSharp = 0.25_RP * ( f*Ja(IX) + g*Ja(IY) + h*Ja(IZ) )
      end subroutine StandardDG_TwoPointFlux_Rotref

      subroutine KennedyGruber_TwoPointFlux_Rotref(QL, QR, xL, xR, JaL, JaR, omega, x0, fSharp)
         !$acc routine seq
         implicit none
         real(kind=RP), intent(in)  :: QL(NCONS), QR(NCONS)
         real(kind=RP), intent(in)  :: xL(NDIM), xR(NDIM)
         real(kind=RP), intent(in)  :: JaL(NDIM), JaR(NDIM)
         real(kind=RP), intent(in)  :: omega(NDIM), x0(NDIM)
         real(kind=RP), intent(out) :: fSharp(NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: invRhoL, uL, vL, wL, pL
         real(kind=RP)     :: invRhoR, uR, vR, wR, pR
         real(kind=RP)     :: rho, u, v, w, e, p
         real(kind=RP)     :: uL_r, vL_r, wL_r, omega_x_Lr(NDIM)
         real(kind=RP)     :: uR_r, vR_r, wR_r, omega_x_Rr(NDIM)
         real(kind=RP)     :: u_r, v_r, w_r
         real(kind=RP)     :: xL_rel(NDIM), xR_rel(NDIM)
         real(kind=RP)     :: Ja(1:NDIM)
         real(kind=RP)     :: f(NCONS), g(NCONS), h(NCONS)

         invRhoL = 1.0_RP / QL(IRHO)   ; invRhoR = 1.0_RP / QR(IRHO)
         uL = invRhoL * QL(IRHOU)      ; uR = invRhoR * QR(IRHOU)
         vL = invRhoL * QL(IRHOV)      ; vR = invRhoR * QR(IRHOV)
         wL = invRhoL * QL(IRHOW)      ; wR = invRhoR * QR(IRHOW)

         pL = thermodynamics % GammaMinus1 * ( QL(IRHOE) - 0.5_RP * (QL(IRHOU) * uL + QL(IRHOV) * vL + QL(IRHOW) * wL ))
         pR = thermodynamics % GammaMinus1 * ( QR(IRHOE) - 0.5_RP * (QR(IRHOU) * uR + QR(IRHOV) * vR + QR(IRHOW) * wR ))

         rho = 0.5_RP * (QL(IRHO) + QR(IRHO))
         u   = 0.5_RP * (uL + uR)
         v   = 0.5_RP * (vL + vR)
         w   = 0.5_RP * (wL + wR)
         p   = 0.5_RP * (pL + pR)
         e   = 0.5_RP * (QL(IRHOE)*invRhoL + QR(IRHOE)*invRhoR)
!
!        Average metrics
!        ---------------
         Ja = 0.5_RP*(JaL + JaR)
!
!        Compute omega x r
!        -----------------
         xL_rel = xL - x0
         xR_rel = xR - x0
         omega_x_Lr(IX) = omega(IY)*xL_rel(IZ) - omega(IZ)*xL_rel(IY)
         omega_x_Lr(IY) = omega(IZ)*xL_rel(IX) - omega(IX)*xL_rel(IZ)
         omega_x_Lr(IZ) = omega(IX)*xL_rel(IY) - omega(IY)*xL_rel(IX)

         omega_x_Rr(IX) = omega(IY)*xR_rel(IZ) - omega(IZ)*xR_rel(IY)
         omega_x_Rr(IY) = omega(IZ)*xR_rel(IX) - omega(IX)*xR_rel(IZ)
         omega_x_Rr(IZ) = omega(IX)*xR_rel(IY) - omega(IY)*xR_rel(IX)

         uL_r = uL - omega_x_Lr(IX)
         vL_r = vL - omega_x_Lr(IY)
         wL_r = wL - omega_x_Lr(IZ)

         uR_r = uR - omega_x_Rr(IX)
         vR_r = vR - omega_x_Rr(IY)
         wR_r = wR - omega_x_Rr(IZ)

         u_r = 0.5_RP * (uL_r + uR_r)
         v_r = 0.5_RP * (vL_r + vR_r)
         w_r = 0.5_RP * (wL_r + wR_r)
!
!        Compute the flux
!        ----------------
         f(IRHO)  = rho * u_r
         f(IRHOU) = rho * u_r * u + p
         f(IRHOV) = rho * u_r * v
         f(IRHOW) = rho * u_r * w
         f(IRHOE) = rho * u_r * e + p * u

         g(IRHO)  = rho * v_r
         g(IRHOU) = rho * v_r * u
         g(IRHOV) = rho * v_r * v + p
         g(IRHOW) = rho * v_r * w
         g(IRHOE) = rho * v_r * e + p * v

         h(IRHO)  = rho * w_r
         h(IRHOU) = rho * w_r * u
         h(IRHOV) = rho * w_r * v
         h(IRHOW) = rho * w_r * w + p
         h(IRHOE) = rho * w_r * e + p * w

         fSharp = f*Ja(IX) + g*Ja(IY) + h*Ja(IZ)
      end subroutine KennedyGruber_TwoPointFlux_Rotref

      subroutine Chandrasekar_TwoPointFlux_Rotref(QL, QR, xL, xR, JaL, JaR, omega, x0, fSharp)
         !$acc routine seq
         use SMConstants
         use PhysicsStorage_NS
         use Utilities, only: logarithmicMean
         implicit none
         real(kind=RP), intent(in)  :: QL(NCONS), QR(NCONS)
         real(kind=RP), intent(in)  :: xL(NDIM), xR(NDIM)
         real(kind=RP), intent(in)  :: JaL(NDIM), JaR(NDIM)
         real(kind=RP), intent(in)  :: omega(NDIM), x0(NDIM)
         real(kind=RP), intent(out) :: fSharp(NCONS)
!
!        ---------------
!        Local variables
!        ---------------
!
         real(kind=RP)     :: invRhoL, rhoL, uL, vL, wL, pL, betaL
         real(kind=RP)     :: invRhoR, rhoR, uR, vR, wR, pR, betaR
         real(kind=RP)     :: rho, u, v, w, h, p, betaLog
         real(kind=RP)     :: uL_r, vL_r, wL_r, omega_x_Lr(NDIM)
         real(kind=RP)     :: uR_r, vR_r, wR_r, omega_x_Rr(NDIM)
         real(kind=RP)     :: u_r, v_r, w_r
         real(kind=RP)     :: omega_x_r_avg(NDIM)
         real(kind=RP)     :: xL_rel(NDIM), xR_rel(NDIM)
         real(kind=RP)     :: Ja(1:NDIM)
         real(kind=RP)     :: ff(NCONS), gg(NCONS), hh(NCONS)

         invRhoL = 1.0_RP / QL(IRHO)   ; invRhoR = 1.0_RP / QR(IRHO)
         rhoL = QL(IRHO)               ; rhoR = QR(IRHO)
         uL = invRhoL * QL(IRHOU)      ; uR = invRhoR * QR(IRHOU)
         vL = invRhoL * QL(IRHOV)      ; vR = invRhoR * QR(IRHOV)
         wL = invRhoL * QL(IRHOW)      ; wR = invRhoR * QR(IRHOW)

         pL = thermodynamics % GammaMinus1 * ( QL(IRHOE) - 0.5_RP * (   QL(IRHOU) * uL &
                                                                      + QL(IRHOV) * vL &
                                                                      + QL(IRHOW) * wL ))

         pR = thermodynamics % GammaMinus1 * ( QR(IRHOE) - 0.5_RP * (   QR(IRHOU) * uR &
                                                                      + QR(IRHOV) * vR &
                                                                      + QR(IRHOW) * wR ))
!
!        Compute Chandrasekar's variables
!        --------------------------------
         betaL = 0.5_RP * rhoL / pL    ; betaR = 0.5_RP * rhoR / pR
         call logarithmicMean(betaL, betaR, betaLog)

         call logarithmicMean(rhoL,rhoR,rho)
         u   = AVERAGE(uL, uR)
         v   = AVERAGE(vL, vR)
         w   = AVERAGE(wL, wR)
         p   = 0.5_RP * (rhoL + rhoR) / (betaL + betaR)
         h   =   0.5_RP/(betaLog*(thermodynamics % GammaMinus1)) &
               - 0.5_RP*AVERAGE(POW2(uL)+POW2(vL)+POW2(wL), POW2(uR)+POW2(vR)+POW2(wR)) &
               + p/rho + POW2(u) + POW2(v) + POW2(w)
!
!        Average metrics
!        ---------------
         Ja = 0.5_RP * (JaL + JaR)
!
!        Compute omega x r
!        -----------------
         xL_rel = xL - x0
         xR_rel = xR - x0
         omega_x_Lr(IX) = omega(IY)*xL_rel(IZ) - omega(IZ)*xL_rel(IY)
         omega_x_Lr(IY) = omega(IZ)*xL_rel(IX) - omega(IX)*xL_rel(IZ)
         omega_x_Lr(IZ) = omega(IX)*xL_rel(IY) - omega(IY)*xL_rel(IX)

         omega_x_Rr(IX) = omega(IY)*xR_rel(IZ) - omega(IZ)*xR_rel(IY)
         omega_x_Rr(IY) = omega(IZ)*xR_rel(IX) - omega(IX)*xR_rel(IZ)
         omega_x_Rr(IZ) = omega(IX)*xR_rel(IY) - omega(IY)*xR_rel(IX)

         uL_r = uL - omega_x_Lr(IX)
         vL_r = vL - omega_x_Lr(IY)
         wL_r = wL - omega_x_Lr(IZ)

         uR_r = uR - omega_x_Rr(IX)
         vR_r = vR - omega_x_Rr(IY)
         wR_r = wR - omega_x_Rr(IZ)

         u_r = AVERAGE(uL_r, uR_r)
         v_r = AVERAGE(vL_r, vR_r)
         w_r = AVERAGE(wL_r, wR_r)

         omega_x_r_avg = 0.5_RP * (omega_x_Lr + omega_x_Rr)
!
!        Compute the flux
!        ----------------
         ff(IRHO)  = rho * u_r
         ff(IRHOU) = rho * u_r * u + p
         ff(IRHOV) = rho * u_r * v
         ff(IRHOW) = rho * u_r * w
         ff(IRHOE) = rho * u_r * h + p * omega_x_r_avg(IX)

         gg(IRHO)  = rho * v_r
         gg(IRHOU) = rho * v_r * u
         gg(IRHOV) = rho * v_r * v + p
         gg(IRHOW) = rho * v_r * w
         gg(IRHOE) = rho * v_r * h + p * omega_x_r_avg(IY)

         hh(IRHO)  = rho * w_r
         hh(IRHOU) = rho * w_r * u
         hh(IRHOV) = rho * w_r * v
         hh(IRHOW) = rho * w_r * w + p
         hh(IRHOE) = rho * w_r * h + p * omega_x_r_avg(IZ)
!
!        Compute the sharp flux
!        ----------------------
         fSharp = ff*Ja(IX) + gg*Ja(IY) + hh*Ja(IZ)

      end subroutine Chandrasekar_TwoPointFlux_Rotref

end module RiemannSolvers_NS
