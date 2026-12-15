#include "Includes.h"
module ShockCapturing
!
!  *****************************************************************************
!
!     Shock capturing: a sensor flags the troubled elements, and an artificial
!     viscosity (AV) is added to the Navier-Stokes fluxes of those elements.
!
!     Each element has a sensor value s (storage % sensor), updated once per step:
!        s <= 0      -> no artificial viscosity
!        0 < s < 1   -> region 1, "Shock first method"  (method1)
!        s >= 1      -> region 2, "Shock second method" (method2)
!     Each method is "non-filtered" (SC_NoSVV_t) or "SVV" (SC_SVV_t).
!
!     The AV has two implementations:
!     1) Host path: SC_viscosity -> method % Viscosity (polymorphic). Used only by
!        the isolated time derivative of the truncation-error estimates.
!     2) Device path: SC_ComputeElementAviscFlux (element AviscContravariantFlux)
!        and SC_ProlongAviscFluxToFaces (face AviscFlux). Used by the normal time
!        derivative, on the GPU and, without OpenACC, on the CPU.
!     OpenACC compute regions cannot call type-bound procedures, dispatch on
!     polymorphic objects or call procedure pointers, so the device path reads a
!     flat copy of the configuration (SCdev_*) and replaces each procedure
!     pointer by a select case on an integer.
!
!     Both paths must give the same arithmetic, with the sums in the same order:
!     a change to one needs the same change in the other.
!
!  *****************************************************************************
!
   use SMConstants,                only: RP, STD_OUT, LINE_LENGTH, NDIM, IX, IY, IZ
   use PhysicsStorage,             only: NCONS, NGRAD, flowIsNavierStokes
   use FluidData,                  only: dimensionless
   use Utilities,                  only: toLower
   use DGSEMClass,                 only: ComputeTimeDerivative_f, DGSem
   use HexMeshClass,               only: HexMesh
   use ElementClass,               only: Element, HexElement_ProlongAviscToFaces
#if !defined(SPALARTALMARAS)
   use LESModels,                  only: Smagorinsky_t, Smagorinsky_ComputeViscosity
#endif
   use SpectralVanishingViscosity, only: SVV, InitializeSVV, SVVdev_filter, SVVdev_kind, SVVdev_lowPass, &
                                         SVVdev_mu, SVVdev_diss, SVV_PHYS_ENERGY,                        &
                                         SVV_Hflux_0D, SVV_Flux_0D
   use DGIntegrals,                only: ScalarWeakIntegrals, ScalarStrongIntegrals
   use NodalStorageClass,          only: NodalStorage

   use ShockCapturingKeywords
   use SCsensorClass, only: SCsensor_t, Set_SCsensor, Destruct_SCsensor

   implicit none

   public :: Initialize_ShockCapturing
   public :: ShockCapturingDriver

   type ArtificialViscosity_t

      integer,  private :: region           !< Sensor region where it acts (1 or 2)
      integer,  private :: updateMethod     !< Method to compute the viscosity coefficient
      real(RP), private :: mu1              !< First viscosity parameter (low)
      real(RP), private :: alpha1           !< Second viscosity parameter (low)
      real(RP), private :: mu2              !< First viscosity parameter (high)
      real(RP), private :: alpha2           !< Second viscosity parameter (high)
      real(RP), private :: mu2alpha         !< Ratio alpha/mu
      logical,  private :: alphaIsPropToMu  !< .true. if alpha/mu is defined
#if !defined (SPALARTALMARAS)
      type(Smagorinsky_t), private :: Smagorinsky  !< For automatic viscosity
#endif

      contains

         procedure :: Initialize => AV_initialize
         procedure :: Viscosity  => AV_viscosity
         procedure :: Describe   => AV_describe

   end type ArtificialViscosity_t

   type SCdriver_t

      logical  :: isActive = .false.  !< On/Off flag

      type(SCsensor_t),             private              :: sensor   !< Sensor
      class(ArtificialViscosity_t), private, allocatable :: method1  !< First SC method
      class(ArtificialViscosity_t), private, allocatable :: method2  !< Second SC method

      contains

         procedure :: Detect           => SC_detect
         procedure :: ComputeViscosity => SC_viscosity
         procedure :: Describe         => SC_describe

         final :: SC_destruct

   end type SCdriver_t

   type, extends(ArtificialViscosity_t) :: SC_NoSVV_t

      integer,                                 private :: fluxType
      procedure(Viscous_Int), nopass, pointer, private :: ViscousFlux => null()

      contains

         procedure :: Initialize => NoSVV_initialize
         procedure :: Viscosity  => NoSVV_viscosity
         procedure :: Describe   => NoSVV_describe

         final :: NoSVV_destruct

   end type SC_NoSVV_t

   type, extends(ArtificialViscosity_t) :: SC_SVV_t

      real(RP), private :: sqrt_mu1
      real(RP), private :: sqrt_alpha1
      real(RP), private :: sqrt_mu2
      real(RP), private :: sqrt_alpha2
      real(RP), private :: sqrt_mu2alpha

      contains

         procedure :: Initialize => SVV_initialize
         procedure :: Viscosity  => SVV_viscosity
         procedure :: Describe   => SVV_describe

   end type SC_SVV_t
!
!  Interfaces
!  ----------
   abstract interface
      pure subroutine Viscous_Int(nEqn, nGradEqn, Q, Q_x, Q_y, Q_z, mu, beta, kappa, F)
         import RP, NDIM
         integer,       intent(in)  :: nEqn
         integer,       intent(in)  :: nGradEqn
         real(kind=RP), intent(in)  :: Q   (1:nEqn    )
         real(kind=RP), intent(in)  :: Q_x (1:nGradEqn)
         real(kind=RP), intent(in)  :: Q_y (1:nGradEqn)
         real(kind=RP), intent(in)  :: Q_z (1:nGradEqn)
         real(kind=RP), intent(in)  :: mu
         real(kind=RP), intent(in)  :: beta
         real(kind=RP), intent(in)  :: kappa
         real(kind=RP), intent(out) :: F(1:nEqn, 1:NDIM)
      end subroutine Viscous_Int
   end interface

   type(SCdriver_t), allocatable :: ShockCapturingDriver
!
!  Flat copy of the configuration for the device kernels, indexed by region r.
!  Written by NoSVV_initialize / SVV_initialize, pushed once by SC_SyncDeviceConfig.
!  SCdev_isActive gates the whole device path and is .false. for Euler flows, so
!  the call sites test it rather than ShockCapturingDriver % isActive.
!
!     SCdev_hasMethod(r)     : region r has a method (else: no viscosity there)
!     SCdev_update(r)        : how mu is computed (SC_CONST_ID, SC_SENSOR_ID, SC_SMAG_ID)
!     SCdev_fluxType(r)      : non-filtered flux (SC_PHYS_ID or SC_GP_ID)
!     SCdev_mu1/2(r)         : non-filtered viscosities (low / high end of the region)
!     SCdev_smagC/WallModel  : Smagorinsky constant and wall model (SC_SMAG_ID)
   logical  :: SCdev_isActive        = .false.
   logical  :: SCdev_hasMethod(2)    = .false.
   integer  :: SCdev_update(2)       = SC_CONST_ID
   integer  :: SCdev_fluxType(2)     = SC_PHYS_ID
   real(RP) :: SCdev_mu1(2)          = 0.0_RP
   real(RP) :: SCdev_mu2(2)          = 0.0_RP
   real(RP) :: SCdev_smagC(2)        = 0.0_RP
   integer  :: SCdev_smagWallModel(2) = 0
!
!  SVV only. The SVV flux is sqrt(D) * filter(sqrt(D) * grad U), hence the square roots.
!     SCdev_isSVV(r)         : region r uses SC_ComputeElementSVVFlux
!     SCdev_alphaPropMu(r)   : alpha is proportional to mu ("Shock alpha/mu" given)
!     SCdev_sqrtMu1/2(r)     : sqrt(mu1), sqrt(mu2)
!     SCdev_sqrtAlpha1/2(r)  : sqrt(alpha1), sqrt(alpha2) (when alpha is not prop. to mu)
!     SCdev_sqrtMu2Alpha(r)  : sqrt(alpha/mu)
   logical  :: SCdev_isSVV(2)        = .false.
   logical  :: SCdev_alphaPropMu(2)  = .false.
   real(RP) :: SCdev_sqrtMu1(2)      = 0.0_RP
   real(RP) :: SCdev_sqrtMu2(2)      = 0.0_RP
   real(RP) :: SCdev_sqrtAlpha1(2)   = 0.0_RP
   real(RP) :: SCdev_sqrtAlpha2(2)   = 0.0_RP
   real(RP) :: SCdev_sqrtMu2Alpha(2) = 0.0_RP
!
!  copyin: the defaults are on the device before SC_SyncDeviceConfig runs.
   !$acc declare copyin(SCdev_isActive)
   !$acc declare copyin(SCdev_hasMethod, SCdev_update, SCdev_fluxType)
   !$acc declare copyin(SCdev_mu1, SCdev_mu2, SCdev_smagC, SCdev_smagWallModel)
   !$acc declare copyin(SCdev_isSVV, SCdev_alphaPropMu, SCdev_sqrtMu1, SCdev_sqrtMu2)
   !$acc declare copyin(SCdev_sqrtAlpha1, SCdev_sqrtAlpha2, SCdev_sqrtMu2Alpha)

   public :: SCdev_isActive
   public :: SC_ComputeElementAviscFlux, SC_ProlongAviscFluxToFaces
   public :: SC_UpdateSensorOnDevice, SC_UpdateHostArtificialDiss, SC_FitToMesh, SC_CheckConformingFaces
!
!  ========
   contains
!  ========
!
!
!///////////////////////////////////////////////////////////////////////////////
!
!     Initializer
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine Initialize_ShockCapturing(self, controlVariables, sem, &
                                        TimeDerivative, TimeDerivativeIsolated)
!
!     -------
!     Modules
!     -------
      use FTValueDictionaryClass
!
!     ---------
!     Interface
!     ---------
      implicit none
      type(SCdriver_t), allocatable, intent(inout) :: self
      class(FTValueDictionary),      intent(in)    :: controlVariables
      class(DGSem),                  intent(inout) :: sem
      procedure(ComputeTimeDerivative_f)           :: TimeDerivative
      procedure(ComputeTimeDerivative_f)           :: TimeDerivativeIsolated
!
!     ---------------
!     Local variables
!     ---------------
      character(len=:), allocatable :: method
      integer                       :: minSteps

!
!     Check if shock-capturing is requested
!     -------------------------------------
      allocate(self)

      if (controlVariables % containsKey(SC_KEY)) then
         self % isActive = controlVariables % logicalValueForKey(SC_KEY)
      else
         self % isActive = .false.
      end if

      if (.not. self % isActive) then
!
!        Defaults to the device: SCdev_isActive = .false. turns the device path off
!        --------------------------------------------------------------------------
         call SC_SyncDeviceConfig(self)
         return
      end if
!
!     Shock-capturing methods
!     -----------------------
      if (controlVariables % containsKey(SC_METHOD1_KEY)) then
         method = controlVariables % stringValueForKey(SC_METHOD1_KEY, LINE_LENGTH)
      else
         method = SC_NO_VAL
      end if
      call toLower(method)

      select case (trim(method))
      case (SC_NOSVV_VAL)
         allocate(SC_NoSVV_t :: self % method1)

      case (SC_SVV_VAL)
         allocate(SC_SVV_t :: self % method1)

      case (SC_NO_VAL)
         safedeallocate(self % method1)

      case default
         write(STD_OUT,*) 'ERROR. Unavailable first shock-capturing method. Options are:'
         write(STD_OUT,*) '   * ', SC_NO_VAL
         write(STD_OUT,*) '   * ', SC_NOSVV_VAL
         write(STD_OUT,*) '   * ', SC_SVV_VAL
         error stop

      end select

      if (controlVariables % containsKey(SC_METHOD2_KEY)) then
         method = controlVariables % stringValueForKey(SC_METHOD2_KEY, LINE_LENGTH)
      else
         method = SC_NO_VAL
      end if
      call toLower(method)

      select case (trim(method))
      case (SC_NOSVV_VAL)
         allocate(SC_NoSVV_t :: self % method2)

      case (SC_SVV_VAL)
         allocate(SC_SVV_t :: self % method2)

      case (SC_NO_VAL)
         safedeallocate(self % method2)

      case default
         write(STD_OUT,*) 'ERROR. Unavailable second shock-capturing method. Options are:'
         write(STD_OUT,*) '   * ', SC_NO_VAL
         write(STD_OUT,*) '   * ', SC_NOSVV_VAL
         write(STD_OUT,*) '   * ', SC_SVV_VAL
         error stop

      end select
!
!     Initialize viscous and hyperbolic terms
!     ---------------------------------------
      if (allocated(self % method1)) call self % method1 % Initialize(controlVariables, sem % mesh, 1)
      if (allocated(self % method2)) call self % method2 % Initialize(controlVariables, sem % mesh, 2)
!
!     Sensor 'inertia'
!     ----------------
      if (controlVariables % containsKey(SC_SENSOR_INERTIA_KEY)) then
         minSteps = controlVariables % realValueForKey(SC_SENSOR_INERTIA_KEY)
         if (minSteps < 1) then
            write(STD_OUT,*) 'ERROR. Sensor inertia must be at least 1.'
            error stop
         end if
      else
         minSteps = 1
      end if
!
!     Construct sensor
!     ----------------
      call Set_SCsensor(self % sensor, controlVariables, sem, minSteps, &
                        TimeDerivative, TimeDerivativeIsolated)
!
!     Push the configuration to the device
!     ------------------------------------
      call SC_SyncDeviceConfig(self)

   end subroutine Initialize_ShockCapturing
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine SC_SyncDeviceConfig(self)
      implicit none
      type(SCdriver_t), intent(in) :: self

!
!     The AV is applied in Navier-Stokes flows only. With Euler the sensor still
!     runs (ShockCapturingDriver % isActive stays .true. and storage % sensor is
!     saved), but SCdev_isActive, which gates the AV itself, is .false.
      SCdev_isActive = self % isActive .and. flowIsNavierStokes

      !$acc update device(SCdev_isActive)
      !$acc update device(SCdev_hasMethod, SCdev_update, SCdev_fluxType)
      !$acc update device(SCdev_mu1, SCdev_mu2, SCdev_smagC, SCdev_smagWallModel)
      !$acc update device(SCdev_isSVV, SCdev_alphaPropMu, SCdev_sqrtMu1, SCdev_sqrtMu2)
      !$acc update device(SCdev_sqrtAlpha1, SCdev_sqrtAlpha2, SCdev_sqrtMu2Alpha)

   end subroutine SC_SyncDeviceConfig
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine SC_UpdateSensorOnDevice(mesh)
!
!     Host sensor values to the device, one update per element, since the element
!     storage is deep-copied element by element (HexMesh_CreateDeviceData)
!
      implicit none
      type(HexMesh), intent(in) :: mesh
      integer :: eID

      if (.not. SCdev_isActive) return

      do eID = 1, size(mesh % elements)
         !$acc update device(mesh % elements(eID) % storage % sensor) async(1)
      end do
      !$acc wait(1)

   end subroutine SC_UpdateSensorOnDevice
!
!///////////////////////////////////////////////////////////////////////////////
!
!     Base class
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine SC_detect(self, sem, t)
!
!     ---------
!     Interface
!     ---------
      implicit none
      class(SCdriver_t), intent(inout) :: self
      type(DGSem),       intent(inout) :: sem
      real(RP),          intent(in)    :: t

!
!     The sensor runs on the host
!     ---------------------------
!     Once per time step. The solution is copied to the host and storage % sensor
!     back; this copy is the main extra cost of shock capturing on the GPU.
      call sem % mesh % UpdateHostData()

      call self % sensor % Compute(sem, t)
      call SC_UpdateSensorOnDevice(sem % mesh)

   end subroutine SC_detect
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine SC_viscosity(self, mesh, e, SCflux)
!
!     ---------
!     Interface
!     ---------
      implicit none
      class(SCdriver_t), intent(in)    :: self
      type(HexMesh),     intent(inout) :: mesh
      type(Element),     intent(inout) :: e
      real(RP),          intent(out)   :: SCflux(1:NCONS,       &
                                                 0:e % Nxyz(1), &
                                                 0:e % Nxyz(2), &
                                                 0:e % Nxyz(3), &
                                                 1:NDIM)
!
!     ---------------
!     Local variables
!     ---------------
      real(RP) :: switch
      logical  :: updated

!
!     Host path. SC_ComputeElementAviscFlux makes the same region choice: keep both in sync.
      switch = e % storage % sensor
      updated = .false.

      if (switch >= 1.0_RP) then
         if (allocated(self % method2)) then
            call self % method2 % Viscosity(mesh, e, switch, SCflux)
            updated = .true.
         end if

      elseif (switch > 0.0_RP) then
         if (allocated(self % method1)) then
            call self % method1 % Viscosity(mesh, e, switch, SCflux)
            updated = .true.
         end if

      end if

      if (.not. updated) then
         SCflux = 0.0_RP
         e % storage % artificialDiss = 0.0_RP
      end if

   end subroutine SC_viscosity
!
!///////////////////////////////////////////////////////////////////////////////
!
   pure subroutine SC_ArtificialViscousFlux_0D(region, Q, Q_x, Q_y, Q_z, mu, beta, kappa, F)
!
!     Device version of the ViscousFlux pointer of SC_NoSVV_t: the same choice as
!     NoSVV_initialize, from (fluxType, grad_vars). Guermond-Popov exists for
!     entropy variables only (NoSVV_initialize stops otherwise).
!
      !$acc routine seq
      use Physics,        only: GuermondPopovFlux_ENTROPY, ViscousFlux_STATE, &
                                ViscousFlux_ENTROPY, ViscousFlux_ENERGY
      use PhysicsStorage, only: grad_vars, GRADVARS_ENTROPY, GRADVARS_ENERGY
      implicit none
      integer,       intent(in)  :: region
      real(kind=RP), intent(in)  :: Q   (1:NCONS)
      real(kind=RP), intent(in)  :: Q_x (1:NGRAD)
      real(kind=RP), intent(in)  :: Q_y (1:NGRAD)
      real(kind=RP), intent(in)  :: Q_z (1:NGRAD)
      real(kind=RP), intent(in)  :: mu, beta, kappa
      real(kind=RP), intent(out) :: F   (1:NCONS, 1:NDIM)

      select case (SCdev_fluxType(region))
      case (SC_GP_ID)
         call GuermondPopovFlux_ENTROPY(NCONS, NGRAD, Q, Q_x, Q_y, Q_z, mu, beta, kappa, F)
      case default
         select case (grad_vars)
         case (GRADVARS_ENTROPY)
            call ViscousFlux_ENTROPY(NCONS, NGRAD, Q, Q_x, Q_y, Q_z, mu, beta, kappa, F)
         case (GRADVARS_ENERGY)
            call ViscousFlux_ENERGY(NCONS, NGRAD, Q, Q_x, Q_y, Q_z, mu, beta, kappa, F)
         case default
            call ViscousFlux_STATE(NCONS, NGRAD, Q, Q_x, Q_y, Q_z, mu, beta, kappa, F)
         end select
      end select

   end subroutine SC_ArtificialViscousFlux_0D
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine SC_ComputeElementAviscFlux(e, eID)
!
!     Device version of SC_viscosity + NoSVV_viscosity for one element (SVV regions:
!     SC_ComputeElementSVVFlux). Writes e % storage % AviscContravariantFlux, the AV
!     flux in contravariant form (Ja^i . F). eID only indexes the SVV module scratch.
!
      !$acc routine vector
#if !defined (SPALARTALMARAS)
      use LESModels, only: Smagorinsky_ComputeViscosity
#endif
      implicit none
      type(Element), intent(inout) :: e
      integer,       intent(in)    :: eID
!
!     ---------------
!     Local variables
!     ---------------
      integer       :: i, j, k, eq, region
      real(kind=RP) :: switch, mu, kappa, delta
      real(kind=RP) :: smagLS   ! Smagorinsky length scale (returned, not used here)
      real(kind=RP) :: covariantFlux(1:NCONS, 1:NDIM)

      switch = e % storage % sensor
!
!     Pick the region exactly as SC_viscosity does
!     --------------------------------------------
      region = 0
      if (switch >= 1.0_RP) then
         if (SCdev_hasMethod(2)) region = 2
      elseif (switch > 0.0_RP) then
         if (SCdev_hasMethod(1)) region = 1
      end if

      if (region /= 0) then
         if (SCdev_isSVV(region)) then
            call SC_ComputeElementSVVFlux(e, eID, region, switch)
            return
         end if
      end if

      if (region == 0) then

         !$acc loop vector collapse(3)
         do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
            !$acc loop seq
            do eq = 1, NCONS
               e % storage % AviscContravariantFlux(eq,i,j,k,IX) = 0.0_RP
               e % storage % AviscContravariantFlux(eq,i,j,k,IY) = 0.0_RP
               e % storage % AviscContravariantFlux(eq,i,j,k,IZ) = 0.0_RP
            end do
         end do                ; end do                ; end do
         e % storage % artificialDiss = 0.0_RP
!        SVVdev_diss: copy of artificialDiss for the host monitors (SC_UpdateHostArtificialDiss)
         if (SCdev_isSVV(1)) SVVdev_diss(eID) = 0.0_RP

      else
!
!        Non-filtered method. artificialDiss is not written, on purpose: neither
!        does NoSVV_viscosity (it keeps the last SVV value, if any).
!        delta: Smagorinsky filter width, as in SVV_viscosity and the LES models.
         delta = ( e % geom % Volume                                            &
                 / real((e % Nxyz(1)+1)*(e % Nxyz(2)+1)*(e % Nxyz(3)+1), RP) )  &
                 ** (1.0_RP / 3.0_RP)
!
!     Viscosity and flux, node by node (same values as NoSVV_viscosity)
!     -----------------------------------------------------------------
      !$acc loop vector collapse(3) private(covariantFlux, mu, kappa, smagLS)
      do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)

         select case (SCdev_update(region))
         case (SC_SENSOR_ID)
            mu = (SCdev_mu1(region) * (1.0_RP-switch) + SCdev_mu2(region) * switch) * e % hn

#if !defined (SPALARTALMARAS)
         case (SC_SMAG_ID)
            call Smagorinsky_ComputeViscosity(delta, e % geom % dWall(i,j,k), &
                                              e % storage % Q(:,i,j,k),       &
                                              e % storage % U_x(:,i,j,k),     &
                                              e % storage % U_y(:,i,j,k),     &
                                              e % storage % U_z(:,i,j,k),     &
                                              mu,                             &
                                              SCdev_smagC(region),            &
                                              SCdev_smagWallModel(region),    &
                                              smagLS)
#endif

         case default   ! SC_CONST_ID
            if (switch >= 1.0_RP) then
               mu = SCdev_mu2(region) * e % hn
            else
               mu = SCdev_mu1(region) * e % hn
            end if

         end select

!
!        beta = 0: the non-filtered method has no alpha viscosity (TODO in NoSVV_viscosity).
!        covariantFlux is the Cartesian flux, named as in the host routine.
         kappa = dimensionless % mu_to_kappa * mu

         call SC_ArtificialViscousFlux_0D(region, e % storage % Q(:,i,j,k),   &
                                          e % storage % U_x(:,i,j,k),         &
                                          e % storage % U_y(:,i,j,k),         &
                                          e % storage % U_z(:,i,j,k),         &
                                          mu, 0.0_RP, kappa, covariantFlux)
!
!        Contravariant flux, F^i = Ja^i . F (same order of operations as NoSVV_viscosity)
         !$acc loop seq
         do eq = 1, NCONS
            e % storage % AviscContravariantFlux(eq,i,j,k,IX) =                       &
                 covariantFlux(eq,IX) * e % geom % jGradXi(IX,i,j,k)                  &
               + covariantFlux(eq,IY) * e % geom % jGradXi(IY,i,j,k)                  &
               + covariantFlux(eq,IZ) * e % geom % jGradXi(IZ,i,j,k)

            e % storage % AviscContravariantFlux(eq,i,j,k,IY) =                       &
                 covariantFlux(eq,IX) * e % geom % jGradEta(IX,i,j,k)                 &
               + covariantFlux(eq,IY) * e % geom % jGradEta(IY,i,j,k)                 &
               + covariantFlux(eq,IZ) * e % geom % jGradEta(IZ,i,j,k)

            e % storage % AviscContravariantFlux(eq,i,j,k,IZ) =                       &
                 covariantFlux(eq,IX) * e % geom % jGradZeta(IX,i,j,k)                &
               + covariantFlux(eq,IY) * e % geom % jGradZeta(IY,i,j,k)                &
               + covariantFlux(eq,IZ) * e % geom % jGradZeta(IZ,i,j,k)
         end do

      end do                ; end do                ; end do

      end if

   end subroutine SC_ComputeElementAviscFlux

!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine SC_ComputeElementSVVFlux(e, eID, region, switch)
!
!     Device version of SVV_viscosity + SVV % ComputeInnerFluxes for one element:
!        1. sqrt(mu), sqrt(alpha) at each node    (SC_SVVViscosity_0D)
!        2. H = sqrt(J) * Hflux(Q, grad U)        (SVV_Hflux_0D)
!        3. Hf = filter_zeta(filter_eta(filter_xi(H))), with SVVdev_filter(:,:,N)
!        4. low-pass filter type: Hf = H - Hf, so only the high modes are dissipated
!        5. F = sqrt(1/J) * SVV flux(Q, Hf)       (SVV_Flux_0D)
!        6. artificialDiss = sum over the nodes of w J (grad U . F)
!        7. contravariant flux, Ja^i . F
!     The sums run in the host order, so the flux matches to round-off; the
!     dissipation is an OpenACC reduction, in an order up to the compiler.
!
!     A device routine cannot allocate element-sized automatic arrays, and a filter
!     pass cannot work in place (lanes would read what other lanes write), so the
!     passes ping-pong between two element-sized buffers:
!        H -> contravariantFlux, xi -> AviscContravariantFlux, eta -> contravariantFlux,
!        zeta -> local Hf; the final flux overwrites AviscContravariantFlux.
!     contravariantFlux is free here: the volume routines run after this kernel and
!     write every node before reading it. SVVdev_mu keeps sqrt(mu), sqrt(alpha) from 1 to 5.
!     Local copies of Q and grad U (SC_SVVGetNode), and no USE: otherwise gfortran
!     makes a temporary, or saves the FP state, at every call.
!     e % Psvv (set by the host, never read) is not set here.
!
      !$acc routine vector
      implicit none
      type(Element), intent(inout) :: e
      integer,       intent(in)    :: eID
      integer,       intent(in)    :: region
      real(kind=RP), intent(in)    :: switch
!
!     ---------------
!     Local variables
!     ---------------
      integer       :: i, j, k, l, eq, dir, Nx, Ny, Nz, eqMin, eqMax
      real(kind=RP) :: delta, sqrt_mu, sqrt_alpha, sqrtJ, f, dissNode, SVV_diss
      real(kind=RP) :: Qn(1:NCONS), Uxn(1:NGRAD), Uyn(1:NGRAD), Uzn(1:NGRAD)
      real(kind=RP) :: H(1:NCONS, 1:NDIM)
      real(kind=RP) :: Hf(1:NCONS, 1:NDIM)
      real(kind=RP) :: cartesianFlux(1:NCONS, 1:NDIM)

      Nx = e % Nxyz(1) ; Ny = e % Nxyz(2) ; Nz = e % Nxyz(3)

      delta = ( e % geom % Volume / real((Nx+1)*(Ny+1)*(Nz+1), RP) ) ** (1.0_RP / 3.0_RP)
!
!     Variables entering the dissipation estimate (as SVV % entropy_indexes)
!     ----------------------------------------------------------------------
      if (SVVdev_kind == SVV_PHYS_ENERGY) then
         eqMin = 2 ; eqMax = 4
      else
         eqMin = 1 ; eqMax = 5
      end if
!
!     Steps 1-2: unfiltered H, scaled with sqrt(J), into contravariantFlux
!     --------------------------------------------------------------------
      !$acc loop vector collapse(3) private(Qn, Uxn, Uyn, Uzn, H, sqrt_mu, sqrt_alpha, sqrtJ)
      do k = 0, Nz ; do j = 0, Ny ; do i = 0, Nx
         call SC_SVVGetNode(e, i, j, k, Qn, Uxn, Uyn, Uzn)
         call SC_SVVViscosity_0D(region, switch, e % hn, delta, e % geom % dWall(i,j,k), &
                                 Qn, Uxn, Uyn, Uzn, sqrt_mu, sqrt_alpha)
         SVVdev_mu(1,i,j,k,eID) = sqrt_mu
         SVVdev_mu(2,i,j,k,eID) = sqrt_alpha
         call SVV_Hflux_0D(Qn, Uxn, Uyn, Uzn, sqrt_mu, sqrt_alpha, H(:,IX), H(:,IY), H(:,IZ))
         sqrtJ = sqrt(e % geom % jacobian(i,j,k))
         !$acc loop seq
         do dir = 1, NDIM
            !$acc loop seq
            do eq = 1, NCONS
               e % storage % contravariantFlux(eq,i,j,k,dir) = sqrtJ * H(eq,dir)
            end do
         end do
      end do       ; end do       ; end do
!
!     Filter in xi: contravariantFlux -> AviscContravariantFlux
!     ---------------------------------------------------------
      !$acc loop vector collapse(3) private(Hf, f)
      do k = 0, Nz ; do j = 0, Ny ; do i = 0, Nx
         Hf = 0.0_RP
         !$acc loop seq
         do l = 0, Nx
            f = SVVdev_filter(i,l,Nx)
            !$acc loop seq
            do dir = 1, NDIM
               !$acc loop seq
               do eq = 1, NCONS
                  Hf(eq,dir) = Hf(eq,dir) + f * e % storage % contravariantFlux(eq,l,j,k,dir)
               end do
            end do
         end do
         !$acc loop seq
         do dir = 1, NDIM
            !$acc loop seq
            do eq = 1, NCONS
               e % storage % AviscContravariantFlux(eq,i,j,k,dir) = Hf(eq,dir)
            end do
         end do
      end do       ; end do       ; end do
!
!     Filter in eta: AviscContravariantFlux -> contravariantFlux
!     ----------------------------------------------------------
      !$acc loop vector collapse(3) private(Hf, f)
      do k = 0, Nz ; do j = 0, Ny ; do i = 0, Nx
         Hf = 0.0_RP
         !$acc loop seq
         do l = 0, Ny
            f = SVVdev_filter(j,l,Ny)
            !$acc loop seq
            do dir = 1, NDIM
               !$acc loop seq
               do eq = 1, NCONS
                  Hf(eq,dir) = Hf(eq,dir) + f * e % storage % AviscContravariantFlux(eq,i,l,k,dir)
               end do
            end do
         end do
         !$acc loop seq
         do dir = 1, NDIM
            !$acc loop seq
            do eq = 1, NCONS
               e % storage % contravariantFlux(eq,i,j,k,dir) = Hf(eq,dir)
            end do
         end do
      end do       ; end do       ; end do
!
!     Filter in zeta (contravariantFlux -> local Hf), then steps 4-7 at the same node
!     -------------------------------------------------------------------------------
      SVV_diss = 0.0_RP
      !$acc loop vector collapse(3) reduction(+:SVV_diss) &
      !$acc private(Qn, Uxn, Uyn, Uzn, H, Hf, cartesianFlux, sqrt_mu, sqrt_alpha, sqrtJ, f, dissNode)
      do k = 0, Nz ; do j = 0, Ny ; do i = 0, Nx
         Hf = 0.0_RP
         !$acc loop seq
         do l = 0, Nz
            f = SVVdev_filter(k,l,Nz)
            !$acc loop seq
            do dir = 1, NDIM
               !$acc loop seq
               do eq = 1, NCONS
                  Hf(eq,dir) = Hf(eq,dir) + f * e % storage % contravariantFlux(eq,i,j,l,dir)
               end do
            end do
         end do

         call SC_SVVGetNode(e, i, j, k, Qn, Uxn, Uyn, Uzn)
         sqrt_mu    = SVVdev_mu(1,i,j,k,eID)
         sqrt_alpha = SVVdev_mu(2,i,j,k,eID)

!
!        Low-pass: H - filtered(H). H was overwritten by the eta pass, so it is
!        recomputed here (same values) rather than kept in a third buffer.
         if (SVVdev_lowPass) then
            call SVV_Hflux_0D(Qn, Uxn, Uyn, Uzn, sqrt_mu, sqrt_alpha, H(:,IX), H(:,IY), H(:,IZ))
            sqrtJ = sqrt(e % geom % jacobian(i,j,k))
            !$acc loop seq
            do dir = 1, NDIM
               !$acc loop seq
               do eq = 1, NCONS
                  Hf(eq,dir) = sqrtJ * H(eq,dir) - Hf(eq,dir)
               end do
            end do
         end if

         call SVV_Flux_0D(Qn, Hf(:,IX), Hf(:,IY), Hf(:,IZ), sqrt_mu, sqrt_alpha, cartesianFlux)

         sqrtJ = sqrt(e % geom % invJacobian(i,j,k))
         !$acc loop seq
         do dir = 1, NDIM
            !$acc loop seq
            do eq = 1, NCONS
               cartesianFlux(eq,dir) = sqrtJ * cartesianFlux(eq,dir)
            end do
         end do
!
!        Dissipation estimate, for the monitors: quadrature of grad U . F
!        ----------------------------------------------------------------
         dissNode = 0.0_RP
         !$acc loop seq
         do eq = eqMin, eqMax
            dissNode = dissNode + ( Uxn(eq) * cartesianFlux(eq,IX) &
                                  + Uyn(eq) * cartesianFlux(eq,IY) &
                                  + Uzn(eq) * cartesianFlux(eq,IZ) )
         end do
         SVV_diss = SVV_diss + NodalStorage(Nx) % w(i) * NodalStorage(Ny) % w(j) * NodalStorage(Nz) % w(k) &
                             * dissNode * e % geom % jacobian(i,j,k)
!
!        Contravariant flux
!        ------------------
         !$acc loop seq
         do eq = 1, NCONS
            e % storage % AviscContravariantFlux(eq,i,j,k,IX) =                       &
                 cartesianFlux(eq,IX) * e % geom % jGradXi(IX,i,j,k)                  &
               + cartesianFlux(eq,IY) * e % geom % jGradXi(IY,i,j,k)                  &
               + cartesianFlux(eq,IZ) * e % geom % jGradXi(IZ,i,j,k)

            e % storage % AviscContravariantFlux(eq,i,j,k,IY) =                       &
                 cartesianFlux(eq,IX) * e % geom % jGradEta(IX,i,j,k)                 &
               + cartesianFlux(eq,IY) * e % geom % jGradEta(IY,i,j,k)                 &
               + cartesianFlux(eq,IZ) * e % geom % jGradEta(IZ,i,j,k)

            e % storage % AviscContravariantFlux(eq,i,j,k,IZ) =                       &
                 cartesianFlux(eq,IX) * e % geom % jGradZeta(IX,i,j,k)                &
               + cartesianFlux(eq,IY) * e % geom % jGradZeta(IY,i,j,k)                &
               + cartesianFlux(eq,IZ) * e % geom % jGradZeta(IZ,i,j,k)
         end do

      end do       ; end do       ; end do

      e % storage % artificialDiss = SVV_diss
      SVVdev_diss(eID)             = SVV_diss

   end subroutine SC_ComputeElementSVVFlux
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine SC_SVVViscosity_0D(region, switch, hn, delta, dWall, Q, Ux, Uy, Uz, sqrt_mu, sqrt_alpha)
!
!     sqrt(mu) and sqrt(alpha) at one node, as in SVV_viscosity. With Smagorinsky,
!     salpha stays 0 but is not used: AV_initialize requires "Shock alpha/mu" then.
!     Smagorinsky_ComputeViscosity returns mu, hence the sqrt.
!
      !$acc routine seq
      implicit none
      integer,       intent(in)  :: region
      real(kind=RP), intent(in)  :: switch, hn, delta, dWall
      real(kind=RP), intent(in)  :: Q(1:NCONS), Ux(1:NGRAD), Uy(1:NGRAD), Uz(1:NGRAD)
      real(kind=RP), intent(out) :: sqrt_mu, sqrt_alpha
!
!     ---------------
!     Local variables
!     ---------------
      real(kind=RP) :: salpha
      real(kind=RP) :: smagLS   ! Smagorinsky length scale (returned, not used here)

      sqrt_mu = 0.0_RP
      salpha  = 0.0_RP

      select case (SCdev_update(region))
      case (SC_CONST_ID)
         if (switch >= 1.0_RP) then
            sqrt_mu = SCdev_sqrtMu2(region)    * hn
            salpha  = SCdev_sqrtAlpha2(region) * hn
         else
            sqrt_mu = SCdev_sqrtMu1(region)    * hn
            salpha  = SCdev_sqrtAlpha1(region) * hn
         end if

      case (SC_SENSOR_ID)
         sqrt_mu = (SCdev_sqrtMu1(region)    * (1.0_RP-switch) + SCdev_sqrtMu2(region)    * switch) * hn
         salpha  = (SCdev_sqrtAlpha1(region) * (1.0_RP-switch) + SCdev_sqrtAlpha2(region) * switch) * hn

#if !defined (SPALARTALMARAS)
      case (SC_SMAG_ID)
         call Smagorinsky_ComputeViscosity(delta, dWall, Q, Ux, Uy, Uz, sqrt_mu, &
                                           SCdev_smagC(region), SCdev_smagWallModel(region), smagLS)
         sqrt_mu = sqrt(sqrt_mu)
#endif

      end select

      if (SCdev_alphaPropMu(region)) then
         sqrt_alpha = SCdev_sqrtMu2Alpha(region) * sqrt_mu
      else
         sqrt_alpha = salpha
      end if

   end subroutine SC_SVVViscosity_0D
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine SC_SVVGetNode(e, i, j, k, Q, Ux, Uy, Uz)
!
!     Q and the gradients of node (i,j,k) as contiguous local arrays (see SC_ComputeElementSVVFlux)
!
      !$acc routine seq
      implicit none
      type(Element), intent(in)  :: e
      integer,       intent(in)  :: i, j, k
      real(kind=RP), intent(out) :: Q(1:NCONS), Ux(1:NGRAD), Uy(1:NGRAD), Uz(1:NGRAD)
      integer :: eq

      do eq = 1, NCONS
         Q(eq) = e % storage % Q(eq,i,j,k)
      end do
      do eq = 1, NGRAD
         Ux(eq) = e % storage % U_x(eq,i,j,k)
         Uy(eq) = e % storage % U_y(eq,i,j,k)
         Uz(eq) = e % storage % U_z(eq,i,j,k)
      end do

   end subroutine SC_SVVGetNode
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine SC_UpdateHostArtificialDiss(mesh)
!
!     SVV dissipation of each element to the host, for the monitors (GPU builds only).
!     HexMesh_UpdateHostData does not bring artificialDiss back, so the kernel also
!     writes SVVdev_diss(eID), which one update returns here. Called once per step,
!     before the monitors: the wait makes it a synchronization point.
!     SVVdev_diss is shared by all meshes and holds the values of the last one that
!     computed the AV. The truncation-error sensor's coarse mesh would overwrite
!     them, but that sensor does not run on the GPU (no device copy of its mesh).
!
      implicit none
      type(HexMesh), intent(inout) :: mesh
      integer :: eID

#ifdef _OPENACC
      if (.not. SCdev_isSVV(1)) return

      !$acc wait(1)
      !$acc update self(SVVdev_diss)
      do eID = 1, size(mesh % elements)
         mesh % elements(eID) % storage % artificialDiss = SVVdev_diss(eID)
      end do
#endif

   end subroutine SC_UpdateHostArtificialDiss
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine SC_FitToMesh(mesh)
!
!     Fit the order-dependent data (SVV only, SVV_FitDeviceData) to this mesh. The
!     orders change with p-adaptation and are lower on coarse meshes (truncation-error
!     sensor, multigrid), so this is called before each use instead of where they change.
!
      implicit none
      type(HexMesh), intent(in) :: mesh

      if (SCdev_isSVV(1)) call SVV % FitDeviceData(mesh)

   end subroutine SC_FitToMesh
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine SC_CheckConformingFaces(mesh)
!
!     Stop on p-nonconforming faces: the device path copies the AV flux to the face
!     nodes without projection (Face_AdaptAviscToFace), so it would be wrong and not
!     conservative there. Boundary faces have the element's order on both sides, MPI
!     faces the neighbour's; faces of meshes made 2D for MPI have order 1 on both.
!
      implicit none
      type(HexMesh), intent(in) :: mesh
      integer :: fID

      do fID = 1, size(mesh % faces)
         if (      any(mesh % faces(fID) % NfLeft  /= mesh % faces(fID) % Nf) &
              .or. any(mesh % faces(fID) % NfRight /= mesh % faces(fID) % Nf) ) then
            write(STD_OUT,'(A,I0,A,2(1X,I0),A,2(1X,I0),A,2(1X,I0),A)') &
               "ERROR. Shock capturing does not support p-nonconforming faces: face ", fID, &
               " has order", mesh % faces(fID) % Nf, " and element orders", mesh % faces(fID) % NfLeft, &
               " and", mesh % faces(fID) % NfRight, "."
            write(STD_OUT,'(A)') "       The artificial viscous flux is copied to the faces without projection."
            errorMessage(STD_OUT)
            error stop
         end if
      end do

   end subroutine SC_CheckConformingFaces
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine SC_ProlongAviscFluxToFaces(mesh)
!
!     Element AV flux to the faces, on the device. Handles rotated faces but not
!     p-nonconforming ones (as HexMesh_ProlongSolToFaces).
!     One gang per (element, local face fID = 1..6): each pair writes only its own
!     side of the face, so there is no race. MPI faces get the other side from the
!     neighbour rank. A face has at most (N+1)^2 nodes, hence the short vector length.
!
      implicit none
      type(HexMesh), intent(inout) :: mesh
      integer :: eID, fID

!$omp do schedule(runtime)
!$acc parallel loop gang collapse(2) present(mesh) num_gangs(size(mesh % elements)) vector_length(32) async(1)
      do eID = 1, size(mesh % elements)
         do fID = 1, 6
            call HexElement_ProlongAviscToFaces(mesh % elements(eID), NCONS,                        &
                                                mesh % faces(mesh % elements(eID) % faceIDs(fID)),  &
                                                mesh % elements(eID) % storage % AviscContravariantFlux, fID)
      end do ; end do
!$acc end parallel loop
!$omp end do

   end subroutine SC_ProlongAviscFluxToFaces
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine SC_describe(self)
!
!     -------
!     Modules
!     -------
      use MPI_Process_Info, only: MPI_Process
      use Headers,          only: Subsection_Header
!
!     ---------
!     Interface
!     ---------
      implicit none
      class(SCdriver_t), intent(in) :: self


      if (.not. MPI_Process % isRoot .or. .not. self % isActive) return

      write(STD_OUT, "(/)")
      call Subsection_Header("Shock-Capturing")

      call self % sensor % Describe()

      if (.not. flowIsNavierStokes) then
         write(STD_OUT,"(30X,A,A)") "->", " Euler flow: the sensor is computed, but no artificial viscosity is applied"
      end if

      if (allocated(self % method1)) then
         write(STD_OUT,*) ""
         write(STD_OUT,"(30X,A,A30)") "=>", "First method"
         call self % method1 % Describe()
      end if

      if (allocated(self % method2)) then
         write(STD_OUT,*) ""
         write(STD_OUT,"(30X,A,A30)") "=>", "Second method"
         call self % method2 % Describe()
      end if

   end subroutine SC_describe
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine SC_destruct(self)
!
!     ---------
!     Interface
!     ---------
      implicit none
      type(SCdriver_t), intent(inout) :: self


      self%isActive = .false.

      call Destruct_SCsensor(self % sensor)

      if (allocated(self % method1)) deallocate(self % method1)
      if (allocated(self % method2)) deallocate(self % method2)

   end subroutine SC_destruct
!
!///////////////////////////////////////////////////////////////////////////////
!
!     Shock-capturing methods base class
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine AV_initialize(self, controlVariables, mesh, region)
!
!     -------
!     Modules
!     -------
      use FTValueDictionaryClass
!
!     ---------
!     Interface
!     ---------
      implicit none
      class(ArtificialViscosity_t), intent(inout) :: self
      type(FTValueDictionary),      intent(in)    :: controlVariables
      type(HexMesh),                intent(inout) :: mesh
      integer,                      intent(in)    :: region
!
!     ---------------
!     Local variables
!     ---------------
      character(len=:), allocatable :: update

!
!     Viscosity values (mu and alpha)
!     -------------------------------
      if (region == 1) then

         if (controlVariables % containsKey(SC_MU1_KEY)) then
            self % mu1 = controlVariables % doublePrecisionValueForKey(SC_MU1_KEY)
         else
            self % mu1 = 0.0_RP
         end if

         if (controlVariables % containsKey(SC_MU2_KEY)) then
            self % mu2 = controlVariables % doublePrecisionValueForKey(SC_MU2_KEY)
         else
            self % mu2 = self % mu1
         end if

      else

         if (controlVariables % containsKey(SC_MU2_KEY)) then
            self % mu2 = controlVariables % doublePrecisionValueForKey(SC_MU2_KEY)
         else
            self % mu2 = 0.0_RP
         end if
         self % mu1 = self % mu2

      end if

      if (controlVariables % containsKey(SC_ALPHA_MU_KEY)) then

         self % alphaIsPropToMu = .true.
         self % mu2alpha        = controlVariables % doublePrecisionValueForKey(SC_ALPHA_MU_KEY)
         self % alpha1          = self % mu2alpha * self % mu1
         self % alpha2          = self % mu2alpha * self % mu2

      else

         self % alphaIsPropToMu = .false.

         if (region == 1) then

            if (controlVariables % containsKey(SC_ALPHA1_KEY)) then
               self % alpha1 = controlVariables % doublePrecisionValueForKey(SC_ALPHA1_KEY)
            else
               self % alpha1 = 0.0_RP
            end if

            if (controlVariables % containsKey(SC_ALPHA2_KEY)) then
               self % alpha2 = controlVariables % doublePrecisionValueForKey(SC_ALPHA2_KEY)
            else
               self % alpha2 = self % alpha1
            end if

         else

            if (controlVariables % containsKey(SC_ALPHA2_KEY)) then
               self % alpha2 = controlVariables % doublePrecisionValueForKey(SC_ALPHA2_KEY)
            else
               self % alpha2 = 0.0_RP
            end if
            self % alpha1 = self % alpha2

         end if

      end if
!
!     Viscosity update method
!     -----------------------
      if (region == 1) then

         if (controlVariables % containsKey(SC_UPDATE_KEY)) then
            update = controlVariables % StringValueForKey(SC_UPDATE_KEY, LINE_LENGTH)
            call toLower(update)

            select case (trim(update))
            case (SC_CONST_VAL)
               self % updateMethod = SC_CONST_ID

            case (SC_SENSOR_VAL)
               self % updateMethod = SC_SENSOR_ID

#if !defined (SPALARTALMARAS)
            case (SC_SMAG_VAL)

               self % updateMethod = SC_SMAG_ID
               if (.not. self % alphaIsPropToMu) then
                  write(STD_OUT,*) 'ERROR. Alpha must be proportional to mu when using shock-capturing with LES.'
                  error stop
               end if

               ! TODO: Use the default constructor
               self % Smagorinsky % active = .true.
               self % Smagorinsky % requiresWallDistances = .false.
               self % Smagorinsky % WallModel = 0  ! No wall model
               self % Smagorinsky % C = self % mu1
#endif

            case default
               write(STD_OUT,*) 'ERROR. Unavailable shock-capturing update strategy. Options are:'
               write(STD_OUT,*) '   * ', SC_CONST_VAL
               write(STD_OUT,*) '   * ', SC_SENSOR_VAL
#if !defined (SPALARTALMARAS)
               write(STD_OUT,*) '   * ', SC_SMAG_VAL
#endif
               error stop

            end select

         else
            self % updateMethod = SC_CONST_ID

         end if

      else

         self % updateMethod = SC_CONST_ID

      end if

   end subroutine AV_initialize
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine AV_viscosity(self, mesh, e, switch, SCflux)
!
!     ---------
!     Interface
!     ---------
      implicit none
      class(ArtificialViscosity_t), intent(in)    :: self
      type(HexMesh),                intent(inout) :: mesh
      type(Element),                intent(inout) :: e
      real(RP),                     intent(in)    :: switch
      real(RP),                     intent(out)   :: SCflux(1:NCONS,       &
                                                            0:e % Nxyz(1), &
                                                            0:e % Nxyz(2), &
                                                            0:e % Nxyz(3), &
                                                            1:NDIM)


      SCflux = 0.0_RP

   end subroutine AV_viscosity
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine AV_describe(self)
!
!     ---------
!     Interface
!     ---------
      implicit none
      class(ArtificialViscosity_t), intent(in) :: self

   end subroutine AV_describe
!
!///////////////////////////////////////////////////////////////////////////////
!
!     Simple artificial viscosity
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine NoSVV_initialize(self, controlVariables, mesh, region)
!
!     -------
!     Modules
!     -------
      use FTValueDictionaryClass
      use PhysicsStorage, only: grad_vars, GRADVARS_STATE, &
                                GRADVARS_ENTROPY, GRADVARS_ENERGY
      use Physics,        only: ViscousFlux_STATE, ViscousFlux_ENTROPY, &
                                ViscousFlux_ENERGY, GuermondPopovFlux_ENTROPY
!
!     ---------
!     Interface
!     ---------
      implicit none
      class(SC_NoSVV_t),       intent(inout) :: self
      type(FTValueDictionary), intent(in)    :: controlVariables
      type(HexMesh),           intent(inout) :: mesh
      integer,                 intent(in)    :: region
!
!     ---------------
!     Local variables
!     ---------------
      character(len=:), allocatable :: flux

!
!     Parent initializer
!     ------------------
      call self % ArtificialViscosity_t % Initialize(controlVariables, mesh, region)
      self % region = region
!
!     Set the flux type
!     -----------------
      if (region == 1 .and. controlVariables % containsKey(SC_VISC_FLUX1_KEY)) then
         flux = controlVariables % stringValueForKey(SC_VISC_FLUX1_KEY, LINE_LENGTH)
      elseif (region == 2 .and. controlVariables % containsKey(SC_VISC_FLUX2_KEY)) then
         flux = controlVariables % stringValueForKey(SC_VISC_FLUX2_KEY, LINE_LENGTH)
      else
         flux = SC_PHYS_VAL
      end if

      call toLower(flux)

      select case (trim(flux))
      case (SC_PHYS_VAL); self % fluxType = SC_PHYS_ID
      case (SC_GP_VAL);   self % fluxType = SC_GP_ID
      case default
         write(STD_OUT,'(A,I1,A)') 'ERROR. Artificial viscosity ', region, &
                                   ' not recognized. Options are:'
         write(STD_OUT,*) '   * ', SC_PHYS_VAL
         write(STD_OUT,*) '   * ', SC_GP_VAL
         error stop
      end select

      select case (self % fluxType)
      case (SC_PHYS_ID)
         select case (grad_vars)
         case (GRADVARS_STATE);   self % ViscousFlux => ViscousFlux_STATE
         case (GRADVARS_ENTROPY); self % ViscousFlux => ViscousFlux_ENTROPY
         case (GRADVARS_ENERGY);  self % ViscousFlux => ViscousFlux_ENERGY
         end select

      case (SC_GP_ID)
         select case (grad_vars)
         case (GRADVARS_ENTROPY); self % ViscousFlux => GuermondPopovFlux_ENTROPY
         case default
            write(STD_OUT,*) "ERROR. Guermond-Popov (2014) artificial ",  &
                              "viscosity is only configured for Entropy ", &
                              "gradient variables"
            error stop
         end select

      end select
!
!     Redundant with the select above, on purpose: SC_ArtificialViscousFlux_0D has
!     Guermond-Popov for entropy variables only. Lift it only with a new case there.
      if ( self % fluxType == SC_GP_ID .and. grad_vars /= GRADVARS_ENTROPY ) then
         write(STD_OUT,*) "ERROR. SC_ArtificialViscousFlux_0D has the Guermond-Popov (2014) ", &
                          "artificial viscosity for Entropy gradient variables only"
         error stop
      end if
!
!     Flat copy for the device kernels (see SCdev_*)
!     ----------------------------------------------
!     AV_initialize reads the update strategy for region 1 only: region 2 is always SC_CONST_ID.
      SCdev_hasMethod(region) = .true.
      SCdev_update(region)    = self % updateMethod
      SCdev_fluxType(region)  = self % fluxType
      SCdev_mu1(region)       = self % mu1
      SCdev_mu2(region)       = self % mu2
#if !defined (SPALARTALMARAS)
      SCdev_smagC(region)         = self % Smagorinsky % C
      SCdev_smagWallModel(region) = self % Smagorinsky % WallModel
#endif

   end subroutine NoSVV_initialize
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine NoSVV_viscosity(self, mesh, e, switch, SCflux)
!
!     --------------------------------------------------------------------------
!     TODO: Introduce alpha viscosity, which probably means reimplementing here
!           all the viscous fluxes of `Physics_NS`...
!     --------------------------------------------------------------------------
!
!     ---------
!     Interface
!     ---------
      implicit none
      class(SC_NoSVV_t), intent(in)    :: self
      type(HexMesh),     intent(inout) :: mesh
      type(Element),     intent(inout) :: e
      real(RP),          intent(in)    :: switch
      real(RP),          intent(out)   :: SCflux(1:NCONS,       &
                                                 0:e % Nxyz(1), &
                                                 0:e % Nxyz(2), &
                                                 0:e % Nxyz(3), &
                                                 1:NDIM)
!
!     ---------------
!     Local variables
!     ---------------
      integer  :: i
      integer  :: j
      integer  :: k
      integer  :: fIDs(6)
      real(RP) :: delta
      real(RP) :: kappa
      real(RP) :: smagLS   ! Smagorinsky length scale (returned, not used here)
      real(RP) :: mu(0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3))
      real(RP) :: covariantFlux(1:NCONS, 1:NDIM)


      if (switch > 0.0_RP) then
!
!        Compute viscosity
!        -----------------
         select case (self % updateMethod)
         case (SC_CONST_ID)
            mu = merge(self % mu2, self % mu1, switch >= 1.0_RP) * e % hn

         case (SC_SENSOR_ID)
            mu = (self % mu1 * (1.0_RP-switch) + self % mu2 * switch) * e % hn

#if !defined (SPALARTALMARAS)
         case (SC_SMAG_ID)

            delta = (e % geom % Volume / product(e % Nxyz + 1)) ** (1.0_RP / 3.0_RP)
            do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
               call Smagorinsky_ComputeViscosity(delta, e % geom % dWall(i,j,k), &
                                                 e % storage % Q(:,i,j,k),       &
                                                 e % storage % U_x(:,i,j,k),     &
                                                 e % storage % U_y(:,i,j,k),     &
                                                 e % storage % U_z(:,i,j,k),     &
                                                 mu(i,j,k),                      &
                                                 self % smagorinsky % C,            &
                                                 self % smagorinsky % WallModel, &
                                                 smagLS)
            end do                ; end do                ; end do
#endif

         end select
!
!        Compute the viscous flux
!        ------------------------
         do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)

            kappa = dimensionless % mu_to_kappa * mu(i,j,k)
            call self % ViscousFlux(NCONS, NGRAD, e % storage % Q(:,i,j,k), &
                                    e % storage % U_x(:,i,j,k),             &
                                    e % storage % U_y(:,i,j,k),             &
                                    e % storage % U_z(:,i,j,k),             &
                                    mu(i,j,k), 0.0_RP, kappa,               &
                                    covariantflux)

            SCflux(:,i,j,k,IX) = covariantFlux(:,IX) * e % geom % jGradXi(IX,i,j,k) &
                               + covariantFlux(:,IY) * e % geom % jGradXi(IY,i,j,k) &
                               + covariantFlux(:,IZ) * e % geom % jGradXi(IZ,i,j,k)


            SCflux(:,i,j,k,IY) = covariantFlux(:,IX) * e % geom % jGradEta(IX,i,j,k) &
                               + covariantFlux(:,IY) * e % geom % jGradEta(IY,i,j,k) &
                               + covariantFlux(:,IZ) * e % geom % jGradEta(IZ,i,j,k)


            SCflux(:,i,j,k,IZ) = covariantFlux(:,IX) * e % geom % jGradZeta(IX,i,j,k) &
                               + covariantFlux(:,IY) * e % geom % jGradZeta(IY,i,j,k) &
                               + covariantFlux(:,IZ) * e % geom % jGradZeta(IZ,i,j,k)

         end do                ; end do                ; end do

      else

         e % storage % artificialDiss = 0.0_RP
         SCflux = 0.0_RP

      end if
!
!     Project to faces
!     ----------------
      fIDs = e % faceIDs
      call e % ProlongAviscFluxToFaces(NCONS, SCflux, mesh % faces(fIDs(1)), &
                                                      mesh % faces(fIDs(2)), &
                                                      mesh % faces(fIDs(3)), &
                                                      mesh % faces(fIDs(4)), &
                                                      mesh % faces(fIDs(5)), &
                                                      mesh % faces(fIDs(6))  )

   end subroutine NoSVV_viscosity
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine NoSVV_describe(self)
!
!     -------
!     Modules
!     -------
      use MPI_Process_Info, only: MPI_Process
!
!     ---------
!     Interface
!     ---------
      implicit none
      class(SC_NoSVV_t), intent(in) :: self


      if (.not. MPI_Process % isRoot) return

      write(STD_OUT,"(30X,A,A30)", advance="no") "->", "Viscosity update method: "
      select case (self % updateMethod)
         case (SC_CONST_ID);  write(STD_OUT,"(A)") SC_CONST_VAL
         case (SC_SENSOR_ID); write(STD_OUT,"(A)") SC_SENSOR_VAL
         case (SC_SMAG_ID);   write(STD_OUT,"(A)") SC_SMAG_VAL
      end select

      if (self % updateMethod == SC_SMAG_ID) then
#if !defined (SPALARTALMARAS)
         write(STD_OUT,"(30X,A,A30,1pG10.3)") "->", "LES intensity (CS): ", self % Smagorinsky % C
#endif
      else
         if (self % region == 1) then
            write(STD_OUT,"(30X,A,A30,1pG10.3)") "->","Mu viscosity 1: ", self % mu1
            write(STD_OUT,"(30X,A,A30,1pG10.3)") "->","Mu viscosity 2: ", self % mu2
         else ! self % region == 2
            write(STD_OUT,"(30X,A,A30,1pG10.3)") "->","Mu viscosity: ", self % mu2
         end if
      end if

      if (self % alphaIsPropToMu) then
         write(STD_OUT,"(30X,A,A30,1pG10.3,A)") "->", "Alpha viscosity: ", self % mu2alpha, "x mu"
      else
         if (self % region == 1) then
            write(STD_OUT,"(30X,A,A30,1pG10.3)") "->","Alpha viscosity 1: ", self % alpha1
            write(STD_OUT,"(30X,A,A30,1pG10.3)") "->","Alpha viscosity 2: ", self % alpha2
         else ! self % region == 2
            write(STD_OUT,"(30X,A,A30,1pG10.3)") "->","Alpha viscosity: ", self % alpha2
         end if
      end if

      write(STD_OUT,"(30X,A,A30)", advance="no") "->", "Dissipation type: "
      select case (self % fluxType)
         case (SC_PHYS_ID); write(STD_OUT,"(A)") SC_PHYS_VAL
         case (SC_GP_ID);   write(STD_OUT,"(A)") SC_GP_VAL
      end select

   end subroutine NoSVV_describe
!
!///////////////////////////////////////////////////////////////////////////////
!
   pure subroutine NoSVV_destruct(self)
!
!     ---------
!     Interface
!     ---------
      implicit none
      type(SC_NoSVV_t), intent(inout) :: self


      if (associated(self % ViscousFlux)) nullify(self % ViscousFlux)

   end subroutine NoSVV_destruct
!
!///////////////////////////////////////////////////////////////////////////////
!
!     SVV filtered viscosity
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine SVV_initialize(self, controlVariables, mesh, region)
!
!     -------
!     Modules
!     -------
      use FTValueDictionaryClass
!
!     ---------
!     Interface
!     ---------
      implicit none
      class(SC_SVV_t),         intent(inout) :: self
      type(FTValueDictionary), intent(in)    :: controlVariables
      type(HexMesh),           intent(inout) :: mesh
      integer,                 intent(in)    :: region


      ! TODO: Implement it also for region 2, but SVV does not seem very useful there...
      ! It would also need a guarded second InitializeSVV call and the SCdev_isSVV(1) tests
      ! of the device path (SC_FitToMesh, SC_UpdateHostArtificialDiss, the region-0 zeroing).
      if (region == 2) then
         write(STD_OUT,*) "ERROR. SVV viscosity can be used only in the first region of the sensor."
         error stop
      end if
!
!     Parent initializer
!     ------------------
      call self % ArtificialViscosity_t % Initialize(controlVariables, mesh, region)
      self % region = region
!
!     Set the square root of the viscosities
!     --------------------------------------
      self % sqrt_mu1 = sqrt(self % mu1)
      self % sqrt_mu2 = sqrt(self % mu2)

      if (self % alphaIsPropToMu) then
         self % sqrt_mu2alpha = sqrt(self % mu2alpha)
      else
         self % sqrt_alpha1 = sqrt(self % alpha1)
         self % sqrt_alpha2 = sqrt(self % alpha2)
      end if
!
!     Start the SVV module
!     --------------------
!     (it also fills the device copy, SVVdev_*)
      call InitializeSVV(SVV, controlVariables, mesh)
!
!     Flat copy for the device kernels (see SCdev_*)
!     ----------------------------------------------
      SCdev_hasMethod(region)   = .true.
      SCdev_isSVV(region)       = .true.
      SCdev_update(region)      = self % updateMethod
      SCdev_sqrtMu1(region)     = self % sqrt_mu1
      SCdev_sqrtMu2(region)     = self % sqrt_mu2
      SCdev_alphaPropMu(region) = self % alphaIsPropToMu
      if (self % alphaIsPropToMu) then
         SCdev_sqrtMu2Alpha(region) = self % sqrt_mu2alpha
      else
         SCdev_sqrtAlpha1(region) = self % sqrt_alpha1
         SCdev_sqrtAlpha2(region) = self % sqrt_alpha2
      end if
#if !defined (SPALARTALMARAS)
      SCdev_smagC(region)         = self % Smagorinsky % C
      SCdev_smagWallModel(region) = self % Smagorinsky % WallModel
#endif

   end subroutine SVV_initialize
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine SVV_viscosity(self, mesh, e, switch, SCflux)
!
!     ---------
!     Interface
!     ---------
      implicit none
      class(SC_SVV_t), intent(in)    :: self
      type(HexMesh),   intent(inout) :: mesh
      type(Element),   intent(inout) :: e
      real(RP),        intent(in)    :: switch
      real(RP),        intent(out)   :: SCflux(1:NCONS,       &
                                               0:e % Nxyz(1), &
                                               0:e % Nxyz(2), &
                                               0:e % Nxyz(3), &
                                               1:NDIM)
!
!     ---------------
!     Local variables
!     ---------------
      integer  :: i
      integer  :: j
      integer  :: k
      integer  :: fIDs(6)
      real(RP) :: delta
      real(RP) :: salpha
      real(RP) :: smagLS   ! Smagorinsky length scale (returned, not used here)
      real(RP) :: sqrt_mu(0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3))
      real(RP) :: sqrt_alpha(0:e % Nxyz(1), 0:e % Nxyz(2), 0:e % Nxyz(3))


      if (switch > 0.0_RP) then
!
!        Compute viscosities
!        -------------------
         select case (self % updateMethod)
         case (SC_CONST_ID)
            sqrt_mu = merge(self % sqrt_mu2,    self % sqrt_mu1,    switch >= 1.0_RP) * e % hn
            salpha  = merge(self % sqrt_alpha2, self % sqrt_alpha1, switch >= 1.0_RP) * e % hn

         case (SC_SENSOR_ID)
            sqrt_mu = (self % sqrt_mu1 * (1.0_RP-switch) + self % sqrt_mu2 * switch) * e % hn
            salpha  = (self % sqrt_alpha1 * (1.0_RP-switch) + self % sqrt_alpha2 * switch) * e % hn

#if !defined (SPALARTALMARAS)
         case (SC_SMAG_ID)

            delta = (e % geom % Volume / product(e % Nxyz + 1)) ** (1.0_RP / 3.0_RP)
            do k = 0, e % Nxyz(3) ; do j = 0, e % Nxyz(2) ; do i = 0, e % Nxyz(1)
               call Smagorinsky_ComputeViscosity(delta, e % geom % dWall(i,j,k), &
                                                 e % storage % Q(:,i,j,k),       &
                                                 e % storage % U_x(:,i,j,k),     &
                                                 e % storage % U_y(:,i,j,k),     &
                                                 e % storage % U_z(:,i,j,k),     &
                                                 sqrt_mu(i,j,k),                 &
                                                 self % smagorinsky % C,         &
                                                 self % smagorinsky % WallModel, &
                                                 smagLS)
               sqrt_mu(i,j,k) = sqrt(sqrt_mu(i,j,k))
            end do                ; end do                ; end do
#endif

         end select

         if (self % alphaIsPropToMu) then
            sqrt_alpha = self % sqrt_mu2alpha * sqrt_mu
         else
            sqrt_alpha = salpha
         end if
!
!        Compute the viscous flux
!        ------------------------
         call SVV % ComputeInnerFluxes(e, sqrt_mu, sqrt_alpha, SCflux)

      else

         e % storage % artificialDiss = 0.0_RP
         SCflux = 0.0_RP

      end if
!
!     Project to faces
!     ----------------
      fIDs = e % faceIDs
      call e % ProlongAviscFluxToFaces(NCONS, SCflux, mesh % faces(fIDs(1)), &
                                                      mesh % faces(fIDs(2)), &
                                                      mesh % faces(fIDs(3)), &
                                                      mesh % faces(fIDs(4)), &
                                                      mesh % faces(fIDs(5)), &
                                                      mesh % faces(fIDs(6))  )

   end subroutine SVV_viscosity
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine SVV_describe(self)
!
!     -------
!     Modules
!     -------
      use MPI_Process_Info, only: MPI_Process
!
!     ---------
!     Interface
!     ---------
      implicit none
      class(SC_SVV_t), intent(in) :: self


      if (.not. MPI_Process % isRoot) return

      write(STD_OUT,"(30X,A,A30)", advance="no") "->", "Viscosity update method: "
      select case (self % updateMethod)
         case (SC_CONST_ID);  write(STD_OUT,"(A)") SC_CONST_VAL
         case (SC_SENSOR_ID); write(STD_OUT,"(A)") SC_SENSOR_VAL
         case (SC_SMAG_ID);   write(STD_OUT,"(A)") SC_SMAG_VAL
      end select

      if (self % updateMethod == SC_SMAG_ID) then
#if !defined (SPALARTALMARAS)
         write(STD_OUT,"(30X,A,A30,1pG10.3)") "->", "LES intensity (CS): ", self % Smagorinsky % C
#endif
      else
         if (self % region == 1) then
            write(STD_OUT,"(30X,A,A30,1pG10.3)") "->","Mu viscosity 1: ", self % mu1
            write(STD_OUT,"(30X,A,A30,1pG10.3)") "->","Mu viscosity 2: ", self % mu2
         else ! self % region == 2
            write(STD_OUT,"(30X,A,A30,1pG10.3)") "->","Mu viscosity: ", self % mu2
         end if
      end if

      if (self % alphaIsPropToMu) then
         write(STD_OUT,"(30X,A,A30,1pG10.3,A)") "->", "Alpha viscosity: ", self % mu2alpha, "x mu"
      else
         if (self % region == 1) then
            write(STD_OUT,"(30X,A,A30,1pG10.3)") "->","Alpha viscosity 1: ", self % alpha1
            write(STD_OUT,"(30X,A,A30,1pG10.3)") "->","Alpha viscosity 2: ", self % alpha2
         else ! self % region == 2
            write(STD_OUT,"(30X,A,A30,1pG10.3)") "->","Alpha viscosity: ", self % alpha2
         end if
      end if

      call SVV % Describe()

   end subroutine SVV_describe

end module ShockCapturing
