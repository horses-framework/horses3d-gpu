#include "Includes.h"
module ShockCapturing
!
!  *****************************************************************************
!
!     Shock capturing: a sensor flags the troubled elements, and an artificial
!     viscosity (AV) is added to the Navier-Stokes fluxes of those elements.
!
!     Sensor regions. Every element carries a sensor value s (storage % sensor),
!     computed once per time step by the sensor (SC_detect):
!        s <= 0      -> no artificial viscosity
!        0 < s < 1   -> region 1, "Shock first method"  (method1)
!        s >= 1      -> region 2, "Shock second method" (method2)
!     A region without a method adds no viscosity. Each method is either
!     "non-filtered" (SC_NoSVV_t: a viscous flux, physical or Guermond-Popov)
!     or "SVV" (SC_SVV_t: the same kind of flux, spectrally filtered).
!
!     Two implementations of the same artificial viscosity live in this module:
!
!     1) Host path (legacy): SC_viscosity -> method % Viscosity, polymorphic,
!        one element at a time, prolonging its own flux to the faces. Only the
!        isolated time derivative of the truncation-error estimates uses it
!        (TimeDerivative_StrongVolumetricContribution in the NS
!        SpatialDiscretization).
!
!     2) Device path: SC_ComputeElementAviscFlux (one element) and
!        SC_ProlongAviscFluxToFaces (all faces), called from
!        TimeDerivative_ComputeArtificialViscosity in the NS
!        SpatialDiscretization. This is the path of the normal time derivative.
!        It runs on the GPU with OpenACC and, since the OpenACC directives are
!        plain comments without OpenACC, it is also the CPU path.
!
!     Both paths must stay equivalent: the device path reproduces the host
!     arithmetic, with the sums in the same order, so that its results match
!     the host path (and legacy) to round-off. A change to one path needs the
!     same change in the other.
!
!     Why a second implementation: OpenACC compute regions cannot call
!     type-bound procedures, dispatch on polymorphic objects, or call procedure
!     pointers. The device path therefore reads a flat copy of the
!     configuration (the SCdev_* variables below, filled by the methods'
!     initializers and pushed by SC_SyncDeviceConfig), and replaces each
!     procedure pointer by a select case on an integer (SC_ArtificialViscousFlux_0D
!     here, SVV_Hflux_0D and SVV_Flux_0D in SpectralVanishingViscosity).
!
!     Data flow of the device path, every call of the time derivative:
!        element storage % AviscContravariantFlux   (SC_ComputeElementAviscFlux)
!          -> face storage(1:2) % AviscFlux         (SC_ProlongAviscFluxToFaces)
!          -> volume integral: contravariantFlux -= AviscContravariantFlux
!          -> face fluxes:     FStar -= 1/2 (AviscFlux(1) + AviscFlux(2))
!     storage % AviscContravariantFlux exists only in shock-capturing runs
!     (HexMesh_AllocateStorage), and so do the device copies of both arrays.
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
!  Flat copy of the configuration for the device kernels, indexed by region
!  (1: first method, 2: second method): polymorphic components and procedure
!  pointers cannot be used in OpenACC compute regions.
!
!  Who writes what:
!     * NoSVV_initialize and SVV_initialize fill the entries of their region,
!       with the same values their host object keeps (mu1, mu2, sqrt_mu1, ...).
!     * SC_SyncDeviceConfig sets SCdev_isActive and pushes everything to the
!       device, once, at the end of Initialize_ShockCapturing.
!  Nothing changes them afterwards, so the device copies never go stale.
!
!  SCdev_isActive is the switch of the whole device path: every call site in
!  the NS SpatialDiscretization (and the MPI exchanges of the AV flux) tests it,
!  instead of ShockCapturingDriver % isActive, because it is also .false. for
!  Euler flows (see SC_SyncDeviceConfig).
!
!     SCdev_hasMethod(r)     : region r has a method (else: no viscosity there)
!     SCdev_update(r)        : how mu is computed (SC_CONST_ID, SC_SENSOR_ID, SC_SMAG_ID)
!     SCdev_fluxType(r)      : non-filtered flux (SC_PHYS_ID or SC_GP_ID)
!     SCdev_mu1/2(r)         : non-filtered viscosities (low / high end of the region)
!     SCdev_smagC/WallModel  : Smagorinsky constant and wall model (SC_SMAG_ID)
!
   logical  :: SCdev_isActive        = .false.
   logical  :: SCdev_hasMethod(2)    = .false.
   integer  :: SCdev_update(2)       = SC_CONST_ID
   integer  :: SCdev_fluxType(2)     = SC_PHYS_ID
   real(RP) :: SCdev_mu1(2)          = 0.0_RP
   real(RP) :: SCdev_mu2(2)          = 0.0_RP
   real(RP) :: SCdev_smagC(2)        = 0.0_RP
   integer  :: SCdev_smagWallModel(2) = 0
!
!  SVV only (the filter itself is in SpectralVanishingViscosity). The SVV method
!  works with square roots of the viscosities, as SC_SVV_t does: the SVV flux is
!  built as sqrt(D) * filter(sqrt(D) * grad U), so each factor carries sqrt(mu).
!
!     SCdev_isSVV(r)         : region r uses SC_ComputeElementSVVFlux
!     SCdev_alphaPropMu(r)   : alpha = sqrt_mu2alpha * mu ("Shock alpha/mu" given)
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
!  copyin, so that the defaults are on the device before
!  Initialize_ShockCapturing pushes the configuration (SC_SyncDeviceConfig).
!  "declare" on module variables gives them a device copy for the whole run,
!  which routines with "acc routine" can read without a data clause.
!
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
!        Push the defaults to the device
!        -------------------------------
!        (SCdev_isActive = .false. switches the whole device path off, so no
!        other SCdev_* value is read in a run without shock capturing)
!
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
!     Flatten the configuration for the device
!     ----------------------------------------
!     The methods' initializers above have already written their SCdev_*
!     entries; this pushes them, after the sensor, which needs no device data.
!
      call SC_SyncDeviceConfig(self)

   end subroutine Initialize_ShockCapturing
!
!///////////////////////////////////////////////////////////////////////////////
!
   subroutine SC_SyncDeviceConfig(self)
!
!     Push the flat configuration, filled by the methods' initializers, to
!     the device
!
      implicit none
      type(SCdriver_t), intent(in) :: self

!
!     The artificial viscosity acts in Navier-Stokes flows only, as in legacy:
!     with Euler the sensor is computed, but nothing is applied
!     (legacy only added the AV inside "if (flowIsNavierStokes)" blocks, see
!     TimeDerivative_StrongVolumetricContribution). ShockCapturingDriver %
!     isActive stays .true. with Euler: the time integrator keeps calling the
!     sensor, and storage % sensor can still be saved with the solution.
!     SCdev_isActive is the flag that gates the AV itself.
!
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
!     The sensor is computed on the host
!
!     The sensor value is a scalar component of each element's storage, which
!     is deep-copied to the device element by element (HexMesh_CreateDeviceData),
!     so it is updated element by element too. The updates are queued on the
!     same async queue (1) as the kernels of the time derivative and waited
!     for here, so that the next time derivative reads the new sensor.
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
!     Called by the time integrator once per time step (and once before the
!     first step), not at every Runge-Kutta stage.
!     All the sensors (GMM, integral, modal, truncation error, ...) are host
!     code: UpdateHostData waits for the device and copies Q, its gradients and
!     the viscosities of every element to the host, the sensor writes
!     storage % sensor, and SC_UpdateSensorOnDevice sends it back. This copy is
!     the main extra cost of shock capturing on the GPU; moving the sensors to
!     the device would remove it. On CPU builds both copies do nothing.
!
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
!     Host path (legacy). Its region choice is reproduced by the device path in
!     SC_ComputeElementAviscFlux: keep both in sync.
!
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
!     Device version of the ViscousFlux procedure pointer of SC_NoSVV_t
!
!     NoSVV_initialize points the host pointer at one of these four fluxes from
!     (fluxType, grad_vars); this routine makes the same choice with a select
!     case at every node, since a procedure pointer cannot be called on the
!     device. The Guermond-Popov flux exists for entropy gradient variables
!     only: NoSVV_initialize stops for any other choice, so the default branch
!     of the outer select is always the physical flux.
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
!     Device version of SC_viscosity and NoSVV_viscosity for one element. The
!     flux is prolonged to the faces by SC_ProlongAviscFluxToFaces.
!
!     Launched with one gang per element by TimeDerivative_ComputeArtificialViscosity
!     ("acc routine vector": the loops over the nodes below are vector loops).
!     It writes e % storage % AviscContravariantFlux, the AV flux already in
!     contravariant form (multiplied by the metric terms Ja^i), which is what
!     the volume integrals and the face prolongation need.
!
!     Three outcomes, as in the host path:
!        region 0      : zero flux and zero dissipation (SC_viscosity's "not updated")
!        SVV region    : SC_ComputeElementSVVFlux (SVV_viscosity)
!        other region  : the non-filtered flux below (NoSVV_viscosity)
!
!     eID is needed only to index the per-element SVV scratch (SVVdev_mu,
!     SVVdev_diss), which lives in module arrays, not in the element.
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
!        SVVdev_diss is the copy of artificialDiss that SC_UpdateHostArtificialDiss
!        sends to the host for the monitors: it has to be zeroed as well
         if (SCdev_isSVV(1)) SVVdev_diss(eID) = 0.0_RP

      else
!
!        Non-filtered method. Note that artificialDiss is not written here:
!        NoSVV_viscosity does not write it either (it keeps the value of the
!        last SVV evaluation of the element, if any), and the monitors must see
!        the same value on both paths.
!
!        delta: filter width of the Smagorinsky update, (volume / nodes)^(1/3),
!        the same expression as SVV_viscosity and the LES models use
!
         delta = ( e % geom % Volume                                            &
                 / real((e % Nxyz(1)+1)*(e % Nxyz(2)+1)*(e % Nxyz(3)+1), RP) )  &
                 ** (1.0_RP / 3.0_RP)
!
!     Viscosity and flux, node by node
!     --------------------------------
!     mu scales with e % hn (element size over polynomial order), as on the
!     host. The three update strategies give the same values as
!     NoSVV_viscosity: "constant" (merge(mu2, mu1, s >= 1) there), "sensor"
!     (linear in s between mu1 and mu2) and "Smagorinsky" (LES viscosity). The
!     host computes mu for the whole element first and then the fluxes; here
!     both are done in the same node loop, which gives the same numbers.
!
      !$acc loop vector collapse(3) private(covariantFlux, mu, kappa)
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
                                              SCdev_smagWallModel(region))
#endif

         case default   ! SC_CONST_ID
            if (switch >= 1.0_RP) then
               mu = SCdev_mu2(region) * e % hn
            else
               mu = SCdev_mu1(region) * e % hn
            end if

         end select

!
!        Thermal conductivity from mu (constant Prandtl number), and no bulk
!        viscosity (beta = 0): the non-filtered method has no alpha viscosity,
!        see the TODO in NoSVV_viscosity. covariantFlux is the Cartesian flux,
!        named as in the host routine.
!
         kappa = dimensionless % mu_to_kappa * mu

         call SC_ArtificialViscousFlux_0D(region, e % storage % Q(:,i,j,k),   &
                                          e % storage % U_x(:,i,j,k),         &
                                          e % storage % U_y(:,i,j,k),         &
                                          e % storage % U_z(:,i,j,k),         &
                                          mu, 0.0_RP, kappa, covariantFlux)
!
!        Contravariant flux, F^i = Ja^i . F, in the same order of operations as
!        NoSVV_viscosity
!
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
!     Device version of SVV_viscosity for one element: H = sqrt(J) Hflux is
!     filtered in xi, eta and zeta, with contravariantFlux and AviscContravariantFlux
!     taking turns as scratch. Q and its gradients are copied to local arrays,
!     and there is no USE here: otherwise gfortran makes a temporary, or saves
!     the FP state, at every call.
!
!     It follows SVV_viscosity + SVV % ComputeInnerFluxes step by step:
!
!        1. sqrt(mu), sqrt(alpha) at each node    (SC_SVVViscosity_0D)
!        2. H = sqrt(J) * Hflux(Q, grad U)        (SVV_Hflux_0D)
!        3. Hf = filter_zeta(filter_eta(filter_xi(H))), with the 1D filter
!           matrix of each direction's order (SVVdev_filter(:,:,N))
!        4. low-pass filter type: Hf = H - Hf, so that only the high modes are
!           dissipated (the high-pass type filters them directly)
!        5. F = sqrt(1/J) * SVV flux(Q, Hf)       (SVV_Flux_0D)
!        6. artificialDiss = sum over the nodes of w J (grad U . F), over the
!           variables of SVV % entropy_indexes (eqMin:eqMax below)
!        7. contravariant flux, Ja^i . F
!
!     Every sum runs over the same index, in the same order, as on the host, so
!     the flux is the same to round-off. The dissipation is a reduction over
!     the nodes: with OpenACC its order is up to the compiler.
!
!     Memory: the host routine keeps nine element-sized temporaries (Hx..Hzf_aux).
!     A device routine cannot allocate element-sized automatic arrays per call,
!     so the filter passes ping-pong between two element-sized buffers instead:
!     H -> contravariantFlux, xi pass -> AviscContravariantFlux, eta pass ->
!     contravariantFlux, zeta pass -> local Hf, and the final flux overwrites
!     AviscContravariantFlux. Both have the shape (NCONS, 0:Nx, 0:Ny, 0:Nz, NDIM).
!     e % storage % contravariantFlux is free at this point: in the NS solver
!     only the two volume routines use it, they run after this kernel, and both
!     write every node before reading it. (It used to be a separate module
!     buffer, SVVdev_W, of the same size per element.)
!     SVVdev_mu keeps sqrt(mu) and sqrt(alpha) from step 1 for step 5.
!
!     The host routine also sets e % Psvv, which nothing reads; it is not set here.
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
!     Variables entering the dissipation estimate (SVV % entropy_indexes)
!     -------------------------------------------------------------------
!     InitializeSVV sets entropy_indexes = [2,3,4] for the physical dissipation
!     with energy variables (velocity gradients only) and [1,...,5] otherwise;
!     SVVdev_kind encodes the same choice.
!
      if (SVVdev_kind == SVV_PHYS_ENERGY) then
         eqMin = 2 ; eqMax = 4
      else
         eqMin = 1 ; eqMax = 5
      end if
!
!     Unfiltered H, scaled with sqrt(J)
!     ---------------------------------
!     (steps 1 and 2; H goes to contravariantFlux). Each pass below reads one buffer
!     and writes the other, so no vector lane reads a value that another lane
!     of the same pass is writing.
!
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
!     Filter in xi
!     ------------
!     contravariantFlux -> AviscContravariantFlux, used here as scratch
!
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
!     Filter in eta
!     -------------
!     AviscContravariantFlux -> contravariantFlux (H itself is no longer needed)
!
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
!     Filter in zeta, then the SVV flux
!     ---------------------------------
!     contravariantFlux -> local Hf, then steps 4 to 7 at the same node; the final
!     contravariant flux overwrites the scratch in AviscContravariantFlux,
!     which the eta pass has finished reading.
!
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
!        Low-pass filter: keep the high modes, H - filtered(H). The unfiltered H
!        was overwritten by the eta pass, so it is recomputed at this node
!        (same inputs, same values) instead of keeping a third element-sized
!        buffer.
!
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
!        Dissipation estimate
!        --------------------
!        Quadrature of grad U . F over the element, the value reported by the
!        "artificial dissipation" volume monitor (and added to the kinetic
!        energy and entropy rate monitors)
!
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
!     sqrt(mu) and sqrt(alpha) at one node, as in SVV_viscosity (alpha is zero
!     where SVV_viscosity leaves it undefined)
!
!     SVV_viscosity computes these for the whole element before filtering; the
!     values are the same. "Undefined": with the Smagorinsky update the host
!     never sets salpha, but AV_initialize requires "Shock alpha/mu" with
!     Smagorinsky, so sqrt_alpha comes from sqrt_mu and salpha is never used.
!     Smagorinsky_ComputeViscosity returns mu itself, hence the sqrt.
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
                                           SCdev_smagC(region), SCdev_smagWallModel(region))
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
!     Q and the gradients of node (i,j,k) as contiguous arrays
!
!     The 0D flux routines take explicit-shape arrays; passing the sections
!     e % storage % Q(:,i,j,k) directly can make gfortran build a temporary at
!     every call in this kernel (see SC_ComputeElementSVVFlux), so each node is
!     copied once and the local copies are reused by every call at that node.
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
!     SVV dissipation of each element back to the host, for the monitors.
!     Only GPU builds copy anything.
!
!     The kernel writes e % storage % artificialDiss in the device copy of each
!     element's storage, which HexMesh_UpdateHostData does not bring back. So
!     the kernel also writes SVVdev_diss(eID), a flat module array that one
!     update returns at once, and its values are copied into the host storage
!     here.
!
!     SVVdev_diss is shared by all meshes, so it holds the values of the last
!     mesh that computed the artificial viscosity. If another mesh computes it
!     after the last stage of the time step, the copy brings that mesh's values:
!     the coarse mesh of the truncation-error sensor does, with the non-isolated
!     time derivative (SC_detect runs after the step, before the monitors). On
!     CPU builds the kernel writes artificialDiss straight into each mesh's own
!     storage, so there is nothing to copy and the routine does nothing. GPU
!     builds need the copy; the truncation-error sensor does not run there (its
!     coarse mesh has no device copy).
!
!     Called by the time integrator right before the monitors are updated (only
!     the monitors read artificialDiss), not after every element flux
!     computation: the wait makes it a synchronization point with the device, and
!     once per step is enough. The kernel writes SVVdev_diss at every stage, so
!     the value copied is the one of the last stage.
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
!     Data that depends on the orders of the mesh: only SVV has some. The orders
!     change with p-adaptation, and are lower on the truncation-error sensor's
!     coarse mesh and on the multigrid levels.
!
!     The non-filtered method has no order-dependent data. SVV needs one 1D
!     filter matrix per polynomial order and per-element scratch sized for the
!     largest orders (SVV_FitDeviceData). Rather than hooking every place where
!     the orders change, this is called before each use: at the start of every
!     artificial-viscosity computation (TimeDerivative_ComputeArtificialViscosity)
!     and before the isolated time derivative, whose host path also reads the
!     SVV filters. It costs a few maxval and a loop over the orders when
!     nothing changed.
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
!     Stop on p-nonconforming faces
!
!     The device path copies each element's AV flux to the face nodes without
!     projecting it onto the face order (Face_AdaptAviscToFace, like
!     Face_AdaptSolToFace for the solution). On a face whose order differs from
!     an element's, the averaged flux would be silently wrong and no longer
!     conservative, so the run stops instead. The host path (isolated time
!     derivative) does project and does not need this.
!
!     A face is conforming when both sides have the face's order (NfLeft = Nf
!     and NfRight = Nf; boundary faces copy the element's order to both sides,
!     MPI faces get the neighbour's from the partition). The faces of meshes
!     made 2D for MPI are conforming in this sense (order 1 on both sides).
!     Called before each artificial-viscosity computation, on the host: a loop
!     of integer comparisons over the faces, which runs while the device works
!     through the kernels already queued.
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
!     Element AV flux to the faces, on the device. As HexMesh_ProlongSolToFaces,
!     it handles rotated faces but not p-nonconforming ones.
!
!     On the host path each method prolongs its own flux at the end of
!     % Viscosity (e % ProlongAviscFluxToFaces); here the prolongation is a
!     separate pass over all elements, launched after all the element fluxes
!     are computed (same async queue).
!
!     One iteration per (element, local face) pair; fID is the local face
!     index 1..6, and faceIDs(fID) the global face. Each pair writes only its
!     own side of the face (storage(faceSide)), so the two elements of an
!     interior face never write the same array: no race. Boundary faces get
!     side 1 only; MPI faces get the local side, and the other side arrives
!     through HexMesh_UpdateMPIFacesAviscFlux/GatherMPIFacesAviscFlux.
!     A face has at most (N+1)^2 nodes, hence the short vector length.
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
!     The flux kernel (SC_ArtificialViscousFlux_0D, CPU and GPU) has the
!     Guermond-Popov flux of entropy variables only, whatever the host pointer
!     ------------------------------------------------------------------------
!     Today the select above already stops in that case. This check is kept
!     separate on purpose: if the host select gains Guermond-Popov fluxes for
!     state or energy variables, the host path would accept them, but the
!     kernel would still silently use the entropy one. It must be lifted only
!     together with a new case in SC_ArtificialViscousFlux_0D.
!
      if ( self % fluxType == SC_GP_ID .and. grad_vars /= GRADVARS_ENTROPY ) then
         write(STD_OUT,*) "ERROR. SC_ArtificialViscousFlux_0D has the Guermond-Popov (2014) ", &
                          "artificial viscosity for Entropy gradient variables only"
         error stop
      end if
!
!     Flat copy for the device kernels (pushed by SC_SyncDeviceConfig)
!     ---------------------------------------------------------------
!     The same values the host object uses in NoSVV_viscosity. The flux is
!     stored as fluxType, not as the pointer: SC_ArtificialViscousFlux_0D
!     derives the same flux from (fluxType, grad_vars). AV_initialize reads the
!     update strategy for region 1 only; region 2 is always SC_CONST_ID. The
!     Smagorinsky values are read only with SC_SMAG_ID.
!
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
                                                 self % smagorinsky % WallModel)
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
!     (SVV is a single module object, shared by both regions if both use SVV.
!     InitializeSVV also fills its device copy: the filters, SVVdev_kind,
!     SVVdev_lowPass, and the per-element scratch sized for the current mesh.)
!
      call InitializeSVV(SVV, controlVariables, mesh)
!
!     Flat copy for the device kernels (pushed by SC_SyncDeviceConfig)
!     ---------------------------------------------------------------
!     The square roots this object computed above, read by SC_SVVViscosity_0D.
!     Only the alpha entries that apply are written; the others keep their
!     zero defaults and are never read.
!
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
                                                 self % smagorinsky % WallModel)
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
