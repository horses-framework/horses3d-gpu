#include "Includes.h"
!
!     GPU source term of a manufactured solution for the compressible NS
!     equations, enabled with "manufactured solution source = .true.":
!
!        rho = 1
!        u   =    sin(t) sin(pi x) cos(pi y) cos(pi z)
!        v   =    sin(t) cos(pi x) sin(pi y) cos(pi z)
!        w   = -2 sin(t) cos(pi x) cos(pi y) sin(pi z)
!        E   = |u|^2/2 + cos(t) sin(pi x) sin(pi y) sin(pi z)/4 + 5/2
!
!     The source is dq/dt + div F with the solver's viscous model (Sutherland's
!     law and its constants), generated with sympy.
!     The user source term of the ProblemFile cannot run on the device.
!
module MMSSource
#if defined(NAVIERSTOKES)
   use SMConstants
   use PhysicsStorage
   use FluidData, only: thermodynamics, dimensionless
   implicit none

   private
   public initializeMMSSource, mmsSourceTerm

   logical :: mmsIsActive = .false.

contains

   subroutine initializeMMSSource(controlVariables)
      use FTValueDictionaryClass
      use MPI_Process_Info
      use Headers
      implicit none
      type(FTValueDictionary), intent(in) :: controlVariables

      mmsIsActive = controlVariables % logicalValueForKey("manufactured solution source")
      if (.not. mmsIsActive) return

      if (.not. MPI_Process % isRoot) return
      call Subsection_Header("Manufactured solution")
      write(STD_OUT,'(30X,A,A28)') "->","MMS source term activated"
   end subroutine initializeMMSSource

   subroutine mmsSourceTerm(mesh, t)
!
!     Assigns S_NS instead of adding to it: S_NS is not reset in this path.
!
      use HexMeshClass
      implicit none
      type(HexMesh), intent(inout) :: mesh
      real(kind=RP), intent(in)    :: t
      integer :: eID, i, j, k

      if (.not. mmsIsActive) return

!$acc parallel loop gang present(mesh) async(1)
      do eID = 1, mesh % no_of_elements
         !$acc loop vector collapse(3)
         do k = 0, mesh % elements(eID) % Nxyz(3) ; do j = 0, mesh % elements(eID) % Nxyz(2) ; do i = 0, mesh % elements(eID) % Nxyz(1)
            call MMS_SourcePoint(mesh % elements(eID) % geom % x(:,i,j,k), t, mesh % elements(eID) % storage % S_NS(:,i,j,k))
         end do ; end do ; end do
      end do
!$acc end parallel loop
   end subroutine mmsSourceTerm

   subroutine MMS_SourcePoint(x, t, S)
      !$acc routine seq
      implicit none
      real(kind=RP), intent(in)  :: x(NDIM)
      real(kind=RP), intent(in)  :: t
      real(kind=RP), intent(out) :: S(NCONS)
      real(kind=RP) :: Pr, eta, gamma, gammaM2, r_suth, s_suth, cse0, cse1, cse2, cse3
      real(kind=RP) :: cse4, cse5, cse6, cse7, cse8, cse9, cse10, cse11, cse12, cse13
      real(kind=RP) :: cse14, cse15, cse16, cse17, cse18, cse19, cse20, cse21, cse22, cse23
      real(kind=RP) :: cse24, cse25, cse26, cse27, cse28, cse29, cse30, cse31, cse32, cse33
      real(kind=RP) :: cse34, cse35, cse36, cse37, cse38, cse39, cse40, cse41, cse42, cse43
      real(kind=RP) :: cse44, cse45, cse46, cse47, cse48, cse49, cse50, cse51, cse52, cse53
      real(kind=RP) :: cse54, cse55, cse56, cse57, cse58, cse59, cse60, cse61, cse62, cse63
      real(kind=RP) :: cse64, cse65, cse66, cse67, cse68, cse69, cse70, cse71, cse72, cse73
      real(kind=RP) :: cse74, cse75, cse76, cse77, cse78, cse79, cse80, cse81, cse82, cse83
      real(kind=RP) :: cse84, cse85, cse86, cse87, cse88, cse89, cse90, cse91, cse92, cse93
      real(kind=RP) :: cse94, cse95, cse96, cse97, cse98, cse99, cse100, cse101, cse102, cse103
      real(kind=RP) :: cse104
      Pr = dimensionless % Pr
      eta = dimensionless % mu
      gamma = thermodynamics % gamma
      gammaM2 = dimensionless % gammaM2
      r_suth = TemperatureReNormalization_Sutherland
      s_suth = S_div_TRef_Sutherland
      cse0 = cos(t)
      cse1 = PI*x(3)
      cse2 = cos(cse1)
      cse3 = cse0*cse2
      cse4 = PI*x(2)
      cse5 = cos(cse4)
      cse6 = PI*x(1)
      cse7 = sin(cse6)
      cse8 = cse5*cse7
      cse9 = cos(cse6)
      cse10 = 2*cse9
      cse11 = sin(t)
      cse12 = cse11**2
      cse13 = PI*cse12
      cse14 = cse5**2
      cse15 = sin(cse1)
      cse16 = cse15**2
      cse17 = cse14*cse16
      cse18 = cse11*cse2
      cse19 = cse18*cse8
      cse20 = cse0*cse15
      cse21 = (1.0d0/4.0d0)*cse20
      cse22 = sin(cse4)
      cse23 = cse22*cse7
      cse24 = cse21*cse23 + 5.0d0/2.0d0
      cse25 = gamma - 1
      cse26 = cse25*gammaM2*r_suth
      cse27 = cse24*cse26
      cse28 = cse27 + s_suth
      cse29 = PI**2*cse27**(3.0d0/2.0d0)*eta*(s_suth + 1)
      cse30 = cse29/cse28
      cse31 = 3*cse30
      cse32 = cse9**2
      cse33 = 1d0/cse24
      cse34 = cse32*cse33
      cse35 = cse22*cse5
      cse36 = cse11*cse15
      cse37 = cse30*cse36
      cse38 = cse3*cse37
      cse39 = cse35*cse38
      cse40 = cse7**2
      cse41 = cse33*cse40
      cse42 = cse26*cse29/cse28**2
      cse43 = cse32*cse42
      cse44 = cse3*cse36
      cse45 = cse35*cse44
      cse46 = (1.0d0/4.0d0)*cse42
      cse47 = cse2**2
      cse48 = cse14*cse47
      cse49 = cse7*cse9
      cse50 = cse13*cse49
      cse51 = cse22**2
      cse52 = cse47*cse51
      cse53 = cse22*cse9
      cse54 = PI*cse21
      cse55 = cse53*cse54
      cse56 = cse25*cse55 + cse48*cse50 - cse50*cse52
      cse57 = cse13*cse32
      cse58 = cse16*cse35*cse57
      cse59 = cse18*cse53
      cse60 = cse14*cse33
      cse61 = cse38*cse49
      cse62 = (3.0d0/8.0d0)*cse33
      cse63 = cse44*cse49
      cse64 = cse35*cse47
      cse65 = cse13*cse40
      cse66 = cse54*cse8
      cse67 = cse25*cse66 + cse57*cse64 - cse64*cse65
      cse68 = cse10*cse5
      cse69 = cse15*cse2
      cse70 = cse57*cse69
      cse71 = cse51*cse70
      cse72 = cse14*cse65*cse69
      cse73 = (3.0d0/4.0d0)*cse30
      cse74 = cse0*cse11
      cse75 = cse53*cse74*cse8
      cse76 = cse33*cse75
      cse77 = cse42*cse75
      cse78 = (1.0d0/4.0d0)*cse23
      cse79 = PI*cse3*cse78
      cse80 = 4*cse14*cse70 + cse25*cse79
      cse81 = cse40*cse48
      cse82 = cse32*cse74
      cse83 = 4*cse17
      cse84 = cse20*cse23
      cse85 = gamma/Pr
      cse86 = cse12*cse30
      cse87 = cse40*cse86
      cse88 = cse32*cse86
      cse89 = cse16*cse51
      cse90 = 12*cse88
      cse91 = cse0**2*cse85
      cse92 = cse52*cse91
      cse93 = (1.0d0/16.0d0)*cse42
      cse94 = cse40*cse93
      cse95 = cse17*cse91
      cse96 = cse89*cse91
      cse97 = cse0*cse15**3*cse23
      cse98 = cse12*cse43
      cse99 = cse22**3*cse47*cse7
      cse100 = cse22*cse48*cse7**3
      cse101 = cse48*cse84
      cse102 = (3.0d0/32.0d0)*cse30
      cse103 = cse102*cse41
      cse104 = cse20*cse62
      S(IRHO) = 0
      S(IRHOU) = cse10*cse13*cse17*cse7 + cse19*cse31 + cse3*cse8 - 3.0d0/ &
            4.0d0*cse34*cse39 + (3.0d0/8.0d0)*cse39*cse41 - cse40*cse45*cse46 &
            + (1.0d0/2.0d0)*cse43*cse45 + cse56
      S(IRHOV) = (1.0d0/2.0d0)*cse14*cse42*cse63 + cse3*cse53 + cse31*cse59 - &
            cse46*cse51*cse63 + cse51*cse61*cse62 + 2*cse58 - 3.0d0/4.0d0* &
            cse60*cse61 + cse67
      S(IRHOW) = -cse16*cse73*cse76 + (1.0d0/2.0d0)*cse16*cse77 - cse20*cse68 &
            + (3.0d0/2.0d0)*cse30*cse47*cse76 - 6*cse37*cse5*cse9 - cse47* &
            cse77 + 2*cse71 + 2*cse72 + cse80
      S(IRHOE) = cse100*cse104*cse86 - cse100*cse12*cse21*cse42 - 9.0d0/2.0d0* &
            cse101*cse33*cse88 + 3*cse101*cse98 - cse102*cse34*cse96 - cse103 &
            *cse92 - cse103*cse95 + cse104*cse88*cse99 - cse14*cse97*cse98 - &
            cse17*cse87 + cse17*cse90 + cse19*(-cse50*cse83 + cse55 + cse56) &
            - cse21*cse98*cse99 + cse32*cse93*cse96 - cse36*cse68*(-cse71 - &
            cse72 + cse79 + cse80) - cse36*cse78 - cse48*cse90 + cse52*cse82 &
            - 4*cse52*cse87 + 3*cse52*cse88 + cse59*(-4*cse58 + cse66 + cse67 &
            ) + (3.0d0/2.0d0)*cse60*cse88*cse97 + cse73*cse84*cse85 + cse74* &
            cse81 + 3*cse81*cse86 + cse82*cse83 - cse88*cse89 + cse92*cse94 + &
            cse94*cse95
   end subroutine MMS_SourcePoint
#endif
end module MMSSource
