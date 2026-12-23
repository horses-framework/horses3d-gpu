#include "Includes.h"
module DGIntegrals
   use SMConstants
   use ElementClass
   use PhysicsStorage
   use MeshTypes
   use NodalStorageClass, only: NodalStorage
   implicit none

   private

   public ScalarWeakIntegrals_t, VectorWeakIntegrals_t, ScalarStrongIntegrals_t
   public ScalarWeakIntegrals  , VectorWeakIntegrals  , ScalarStrongIntegrals

   public ScalarWeakIntegrals_StdVolumeGreen, ScalarWeakIntegrals_StdFace
   public VectorWeakIntegrals_StdFace
#if defined(NAVIERSTOKES)
   public   ScalarWeakIntegrals_SplitVolumeDivergence
#ifdef _OPENACC
   public   TimeDerivative_VolumetricContribution_Split_State
#endif
#endif


   type  ScalarWeakIntegrals_t
      contains
         procedure, nopass    :: StdVolumeGreen  => ScalarWeakIntegrals_StdVolumeGreen
         procedure, nopass    :: StdFace => ScalarWeakIntegrals_StdFace
#if defined(NAVIERSTOKES)
         procedure, nopass    :: SplitVolumeDivergence => ScalarWeakIntegrals_SplitVolumeDivergence
#endif
#if defined(NAVIERSTOKES) || defined(INCNS)
         procedure, nopass    :: TelescopicVolumeDivergence => ScalarWeakIntegrals_TelescopicVolumeDivergence
#endif
   end type ScalarWeakIntegrals_t

   type  VectorWeakIntegrals_t
      contains
         procedure, nopass    :: StdVolumeGreen  => VectorWeakIntegrals_StdVolumeGreen
         procedure, nopass    :: StdFace => VectorWeakIntegrals_StdFace
   end type VectorWeakIntegrals_t

   type  ScalarStrongIntegrals_t
      contains
         procedure, nopass    :: StdVolumeGreen  => ScalarStrongIntegrals_StdVolumeGreen
#if defined(NAVIERSTOKES) || defined(INCNS)
         procedure, nopass    :: SplitVolumeDivergence => ScalarStrongIntegrals_SplitVolumeDivergence
         procedure, nopass    :: TelescopicVolumeDivergence => ScalarStrongIntegrals_TelescopicVolumeDivergence
#endif
   end type ScalarStrongIntegrals_t

   type(ScalarWeakIntegrals_t)   :: ScalarWeakIntegrals
   type(VectorWeakIntegrals_t)   :: VectorWeakIntegrals
   type(ScalarStrongIntegrals_t) :: ScalarStrongIntegrals
!
!  ========
   contains
!  ========
!
!
!/////////////////////////////////////////////////////////////////////////////////////////////
!
!>       Weak integrals with scalar test function
!        ----------------------------------------
!/////////////////////////////////////////////////////////////////////////////////////////////
!
      subroutine ScalarWeakIntegrals_StdVolumeGreen( Nxyz, NEQ, F, volInt )
         !$acc routine vector
         implicit none
         integer,             intent(in)  :: Nxyz(3)
         integer,             intent(in)  :: NEQ
         real(kind=RP),       intent(in)  :: F     (1:NCONS, 0:Nxyz(1), 0:Nxyz(2), 0:Nxyz(3), 1:NDIM)
         real(kind=RP),    intent(inout)  :: volInt(1:NCONS, 0:Nxyz(1), 0:Nxyz(2), 0:Nxyz(3))
!
!        ---------------
!        Local variables
!        ---------------
!
         integer   :: i, j, k, l, eq
         real(kind=RP) :: r_volInt

         !$acc loop vector collapse(4) private(r_volInt)
          do k = 0, Nxyz(3) ; do j = 0, Nxyz(2) ; do i = 0, Nxyz(1) ; do eq = 1, NEQ
            ! volInt(eq,i,j,k) = 0.0_RP
            r_volInt = volInt(eq,i,j,k)
            
            !$acc loop seq 
            do l = 0, Nxyz(1)
               r_volInt = r_volInt + NodalStorage(Nxyz(1)) % hatD(i,l) * F(eq,l,j,k,IX)
            end do  
            
            !$acc loop seq 
            do l = 0, Nxyz(2)
               r_volInt = r_volInt + NodalStorage(Nxyz(2)) % hatD(j,l) * F(eq,i,l,k,IY)
            end do  
            
            !$acc loop seq 
            do l = 0, Nxyz(3)
               r_volInt = r_volInt + NodalStorage(Nxyz(3)) % hatD(k,l) * F(eq,i,j,l,IZ)
            end do             
            
            ! Write back to global memory
            volInt(eq,i,j,k) = r_volInt        
         end do ; end do ; end do ; end do

      end subroutine ScalarWeakIntegrals_StdVolumeGreen
!
!/////////////////////////////////////////////////////////////////////////////////
!
!>       Fused divergence: split-form (two-point) advective term
!>       computed on the fly, plus the standard weak-form (hatD) viscous
!>       term from a precomputed contravariant flux Fv. Register-accumulated
!>       per (i,j,k) point.
!>       WARNING: Not supported yet for INCNS
!
!/////////////////////////////////////////////////////////////////////////////////
!
#if defined(NAVIERSTOKES)
#ifdef _OPENACC
      subroutine TimeDerivative_VolumetricContribution_Split_State( mesh, average )
         use HexMeshClass, only: HexMesh
         use Physics, only: ViscousFlux_STATE
         implicit none
         type(HexMesh), intent(inout) :: mesh
         integer, value, intent(in)   :: average
!
         integer, parameter :: maxBatchNodes = 128
         integer       :: nElemPerGang
         integer       :: i, j, k, l, nodeR, row, stride, N, lane, ijk
         integer       :: firstElem, firstNode, nNodes, Nx, Ny, Nz
         integer       :: nodeL, dir, nBatch, nPoints
         logical       :: useCache
         real(kind=RP) :: state(1:NCONS,0:maxBatchNodes-1), metric(1:NDIM,1:NDIM,0:maxBatchNodes-1)
         real(kind=RP) :: Fv(1:NCONS,1:NDIM,0:maxBatchNodes-1)
         real(kind=RP) :: Q(1:NCONS), Q_x(1:NGRAD), Q_y(1:NGRAD), Q_z(1:NGRAD)
         real(kind=RP) :: mu, kappa, Ja(1:NDIM,1:NDIM), Flux(1:NCONS,1:NDIM)
         real(kind=RP) :: Fs(1:NCONS,0:maxBatchNodes-1), viscous(1:NCONS), r_QDot(1:NCONS)
!
!        Only elements with the same orders can share a gang.
!        ---------------------------------------------------
         nElemPerGang = 1
         if (mesh % uniformOrder) nElemPerGang = max(1, maxBatchNodes / product(mesh % elements(1) % Nxyz + 1))
!
         !$acc parallel present(mesh) vector_length(maxBatchNodes) num_gangs(9750) async(1)
         !$acc loop gang private(Nx, Ny, Nz, firstNode, nNodes, nPoints, nBatch, useCache, state, metric, Fv, Fs)
         do firstElem = 1, size(mesh % elements), nElemPerGang
            !$acc cache(state, metric, Fv, Fs)
            Nx = mesh % elements(firstElem) % Nxyz(IX)
            Ny = mesh % elements(firstElem) % Nxyz(IY)
            Nz = mesh % elements(firstElem) % Nxyz(IZ)
            firstNode = mesh % nodeOffset(firstElem)
            nNodes = (Nx+1)*(Ny+1)*(Nz+1)
            useCache = nNodes <= maxBatchNodes
            nBatch = min(nElemPerGang, size(mesh % elements) - firstElem + 1)
            nPoints = nBatch * nNodes
!
!           Compute the viscous flux in contravariant form
!           ----------------------------------------------
            !$acc loop vector private(ijk, Q, Q_x, Q_y, Q_z, mu, kappa, Flux, Ja, viscous)
            do nodeL = 0, nPoints - 1
               ijk = firstNode + nodeL
               Q     = mesh % volumeQ(:,ijk)
               Q_x   = mesh % volumeGrad(:,ijk,IX)
               Q_y   = mesh % volumeGrad(:,ijk,IY)
               Q_z   = mesh % volumeGrad(:,ijk,IZ)
               mu    = mesh % volumeMu(1,ijk)
               kappa = mesh % volumeMu(2,ijk)
               call ViscousFlux_STATE( NCONS, NGRAD, Q, Q_x, Q_y, Q_z, mu, 0.0_RP, kappa, Flux )

               Ja = mesh % volumeJa(:,ijk,:)
               if ( useCache ) then
                  state(:,nodeL)    = Q
                  metric(:,:,nodeL) = Ja
               end if

               !$acc loop seq
               do dir = 1, NDIM
                  viscous = - Flux(:,IX) * Ja(IX,dir) - Flux(:,IY) * Ja(IY,dir) - Flux(:,IZ) * Ja(IZ,dir)
                  if ( useCache ) then
                     Fv(:,dir,nodeL) = viscous
                  else
                     mesh % volumeFlux(:,NDIM*firstNode + (dir-1)*nNodes + nodeL) = viscous
                  end if
               end do
            end do
!
!           Accumulate the split divergence. Each lane owns one column of Fs.
!           -----------------------------------------------------------------
            !$acc loop vector private(i, j, k, nodeL, ijk, nodeR, row, stride, N, viscous, r_QDot)
            do lane = 0, min(nPoints, maxBatchNodes) - 1
               !$acc loop seq
               do nodeL = lane, nPoints - 1, maxBatchNodes
                  ijk = mod(nodeL,nNodes)
                  i   = mod(ijk,Nx+1)
                  ijk = ijk / (Nx+1)
                  j   = mod(ijk,Ny+1)
                  k   = ijk / (Ny+1)

                  r_QDot = 0.0_RP
                  !$acc loop seq
                  do dir = 1, NDIM
                     select case (dir)
                     case (IX) ; row = i ; N = Nx ; stride = 1
                     case (IY) ; row = j ; N = Ny ; stride = Nx+1
                     case (IZ) ; row = k ; N = Nz ; stride = (Nx+1)*(Ny+1)
                     end select

                     !$acc loop seq
                     do l = 0, N
                        nodeR = nodeL + (l-row)*stride
                        if ( useCache ) then
                           call SplitVolumeFlux( average, state(:,nodeL), state(:,nodeR), &
                                                 metric(:,dir,nodeL), metric(:,dir,nodeR), Fs(:,lane) )
                           viscous = Fv(:,dir,nodeR)
                        else
                           call SplitVolumeFlux( average, mesh % volumeQ(:,firstNode+nodeL), mesh % volumeQ(:,firstNode+nodeR), &
                                                 mesh % volumeJa(:,firstNode+nodeL,dir), &
                                                 mesh % volumeJa(:,firstNode+nodeR,dir), Fs(:,lane) )
                           viscous = mesh % volumeFlux(:,NDIM*firstNode + (dir-1)*nNodes + nodeR)
                        end if
                        r_QDot = r_QDot - NodalStorage(N) % sharpD(row,l) * Fs(:,lane) &
                                        + NodalStorage(N) % hatD(row,l)   * viscous
                     end do
                  end do
                  mesh % volumeQDot(:,firstNode+nodeL) = r_QDot
               end do
            end do
         end do
         !$acc end parallel
      end subroutine TimeDerivative_VolumetricContribution_Split_State
!
!/////////////////////////////////////////////////////////////////////////////////
!
#endif
      subroutine ScalarWeakIntegrals_SplitVolumeDivergence( e, Fv, QDot )
         !$acc routine vector
         use ElementClass
#if defined(SPALARTALMARAS)
#if defined(_OPENACC)
#error "Spalart-Allmaras (NSSA) is CPU only: the two-point fluxes of RiemannSolvers_NSSA are host routines and cannot be called from this device routine"
#endif
         use RiemannSolvers_NSSA, only: whichAverage
#else
         use RiemannSolvers_NS, only: whichAverage
#ifdef _OPENACC
         use RiemannSolvers_NSKeywordsModule
#endif
#endif
         implicit none
         type(Element), intent(in)    :: e
         real(kind=RP), intent(in)    :: Fv  (1:NCONS, 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3), 1:NDIM)
         real(kind=RP), intent(inout) :: QDot(1:NCONS, 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3))

#ifdef _OPENACC
!        Pass a constant averaging scheme so the compiler can resolve the
!        two-point flux before entering the quadrature loops.
         select case (whichAverage)
         case (STANDARD_AVG)
            call SplitVolume( e, Fv, QDot, STANDARD_AVG )
         case (MORINISHI_AVG)
            call SplitVolume( e, Fv, QDot, MORINISHI_AVG )
         case (DUCROS_AVG)
            call SplitVolume( e, Fv, QDot, DUCROS_AVG )
         case (KENNEDYGRUBER_AVG)
            call SplitVolume( e, Fv, QDot, KENNEDYGRUBER_AVG )
         case (PIROZZOLI_AVG)
            call SplitVolume( e, Fv, QDot, PIROZZOLI_AVG )
         case (ENTROPYCONS_AVG)
            call SplitVolume( e, Fv, QDot, ENTROPYCONS_AVG )
         case (CHANDRASEKAR_AVG)
            call SplitVolume( e, Fv, QDot, CHANDRASEKAR_AVG )
         end select
#else
         call SplitVolume( e, Fv, QDot, whichAverage )
#endif
      end subroutine ScalarWeakIntegrals_SplitVolumeDivergence
!
!/////////////////////////////////////////////////////////////////////////////////
!
      subroutine SplitVolume( e, Fv, QDot, average )
         !$acc routine vector
         implicit none
         type(Element), intent(in)    :: e
         real(kind=RP), intent(in)    :: Fv  (1:NCONS, 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3), 1:NDIM)
         real(kind=RP), intent(inout) :: QDot(1:NCONS, 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3))
         integer,       intent(in)    :: average
!
!        ---------------
!        Local variables
!        ---------------
!
         integer       :: i, j, k, l, eq, Nx, Ny, Nz, partner
         logical       :: endpoints
         real(kind=RP) :: Fs(1:NCONS)
         real(kind=RP) :: r_QDot(1:NCONS)

         Nx = e % Nxyz(1) ; Ny = e % Nxyz(2) ; Nz = e % Nxyz(3)

#ifdef _OPENACC
!        On a linear Lobatto element sharpD has a zero diagonal. Reuse the opposite
!        endpoint flux for both viscous updates and keep the original summation order.
         endpoints = Nx == 1 .and. Ny == 1 .and. Nz == 1
#else
         endpoints = .false.
#endif

         !$acc loop vector collapse(3) private(Fs, r_QDot, partner)
         do k = 0, Nz ; do j = 0, Ny ; do i = 0, Nx

            !$acc loop seq
            do eq = 1, NCONS
               r_QDot(eq) = QDot(eq,i,j,k)          ! single read from global memory
            end do

            ! xi
            !$acc loop seq
            do l = 0, Nx
               if (.not. endpoints .or. l == 0) then
                  partner = merge(1-i, l, endpoints)
                  call SplitVolumeFlux( average, e % storage % Q(:,i,j,k), e % storage % Q(:,partner,j,k), &
                                                 e % geom % jGradXi(:,i,j,k), e % geom % jGradXi(:,partner,j,k), Fs )
               end if
               !$acc loop seq
               do eq = 1, NCONS
                  r_QDot(eq) = r_QDot(eq) - NodalStorage(Nx) % sharpD(i,l) * Fs(eq) &
                                          + NodalStorage(Nx) % hatD(i,l)   * Fv(eq,l,j,k,IX)
               end do
            end do

            ! eta
            !$acc loop seq
            do l = 0, Ny
               if (.not. endpoints .or. l == 0) then
                  partner = merge(1-j, l, endpoints)
                  call SplitVolumeFlux( average, e % storage % Q(:,i,j,k), e % storage % Q(:,i,partner,k), &
                                                 e % geom % jGradEta(:,i,j,k), e % geom % jGradEta(:,i,partner,k), Fs )
               end if
               !$acc loop seq
               do eq = 1, NCONS
                  r_QDot(eq) = r_QDot(eq) - NodalStorage(Ny) % sharpD(j,l) * Fs(eq) &
                                          + NodalStorage(Ny) % hatD(j,l)   * Fv(eq,i,l,k,IY)
               end do
            end do

            ! zeta
            !$acc loop seq
            do l = 0, Nz
               if (.not. endpoints .or. l == 0) then
                  partner = merge(1-k, l, endpoints)
                  call SplitVolumeFlux( average, e % storage % Q(:,i,j,k), e % storage % Q(:,i,j,partner), &
                                                 e % geom % jGradZeta(:,i,j,k), e % geom % jGradZeta(:,i,j,partner), Fs )
               end if
               !$acc loop seq
               do eq = 1, NCONS
                  r_QDot(eq) = r_QDot(eq) - NodalStorage(Nz) % sharpD(k,l) * Fs(eq) &
                                          + NodalStorage(Nz) % hatD(k,l)   * Fv(eq,i,j,l,IZ)
               end do
            end do

            !$acc loop seq
            do eq = 1, NCONS
               QDot(eq,i,j,k) = r_QDot(eq)          ! single write back to global memory
            end do

         end do ; end do ; end do
      end subroutine SplitVolume
!
!/////////////////////////////////////////////////////////////////////////////////
!
      subroutine SplitVolumeFlux( average, QL, QR, JaL, JaR, Fs )
         !$acc routine seq
#if defined(SPALARTALMARAS)
         use RiemannSolvers_NSSA, only: TwoPointFlux_Selector
#else
         use RiemannSolvers_NS
         use RiemannSolvers_NSKeywordsModule
#endif
         implicit none
         integer,       intent(in)  :: average
         real(kind=RP), intent(in)  :: QL(NCONS), QR(NCONS), JaL(NDIM), JaR(NDIM)
         real(kind=RP), intent(out) :: Fs(NCONS)

#if defined(SPALARTALMARAS)
         call TwoPointFlux_Selector( QL, QR, JaL, JaR, Fs )
#else
         select case (average)
         case (STANDARD_AVG)
            call StandardDG_TwoPointFlux( QL, QR, JaL, JaR, Fs )
         case (MORINISHI_AVG)
            call Morinishi_TwoPointFlux( QL, QR, JaL, JaR, Fs )
         case (DUCROS_AVG)
            call Ducros_TwoPointFlux( QL, QR, JaL, JaR, Fs )
         case (KENNEDYGRUBER_AVG)
            call KennedyGruber_TwoPointFlux( QL, QR, JaL, JaR, Fs )
         case (PIROZZOLI_AVG)
            call Pirozzoli_TwoPointFlux( QL, QR, JaL, JaR, Fs )
         case (ENTROPYCONS_AVG)
            call EntropyConserving_TwoPointFlux( QL, QR, JaL, JaR, Fs )
         case (CHANDRASEKAR_AVG)
            call Chandrasekar_TwoPointFlux( QL, QR, JaL, JaR, Fs )
         end select
#endif
      end subroutine SplitVolumeFlux
#endif
#if defined(NAVIERSTOKES) || defined(INCNS)
!
!/////////////////////////////////////////////////////////////////////////////////
!
      function ScalarWeakIntegrals_TelescopicVolumeDivergence(e, Fx, Fy, Fz, Fv) result(volInt)
!
!        ---------
!        Interface
!        ---------
         implicit none
         class(Element), intent(in) :: e
         real(RP),       intent(in) :: Fx    (1:NCONS, 0:e%Nxyz(1)+1, 0:e%Nxyz(2), 0:e%Nxyz(3))
         real(RP),       intent(in) :: Fy    (1:NCONS, 0:e%Nxyz(2)+1, 0:e%Nxyz(1), 0:e%Nxyz(3))
         real(RP),       intent(in) :: Fz    (1:NCONS, 0:e%Nxyz(3)+1, 0:e%Nxyz(1), 0:e%Nxyz(2))
         real(RP),       intent(in) :: Fv    (1:NCONS, 0:e%Nxyz(1),   0:e%Nxyz(2), 0:e%Nxyz(3), 1:NDIM)
         real(RP)                   :: volInt(1:NCONS, 0:e%Nxyz(1),   0:e%Nxyz(2), 0:e%Nxyz(3))
!
!        ---------------
!        Local variables
!        ---------------
         integer :: i, j, k, l


         associate(Nx => e % Nxyz(1), &
                   Ny => e % Nxyz(2), &
                   Nz => e % Nxyz(3)  )
         associate(spAxi   => NodalStorage(Nx), &
                   spAeta  => NodalStorage(Ny), &
                   spAzeta => NodalStorage(Nz)  )

         volInt = 0.0_RP
!
!        Xi
!        --
         do k = 0, Nz ; do j = 0, Ny ; do i = 0, Nx
            volInt(:,i,j,k) = volInt(:,i,j,k) + (Fx(:,i+1,j,k)-Fx(:,i,j,k)) / spAxi % w(i)
         end do       ; end do       ; end do

         do k = 0, Nz ; do j = 0, Ny
            volInt(:,0,j,k)  = volInt(:,0,j,k)  + Fx(:,0,j,k)    / spAxi % w(0)
            volInt(:,Nx,j,k) = volInt(:,Nx,j,k) - Fx(:,Nx+1,j,k) / spAxi % w(Nx)
         end do       ; end do

         do k = 0, Nz ; do j = 0, Ny ; do l = 0, Nx ; do i = 0, Nx
            volInt(:,i,j,k) = volInt(:,i,j,k) + spAxi % hatD(i,l) * Fv(:,l,j,k,IX)
         end do       ; end do       ; end do       ; end do
!
!        Eta
!        ---
         do k = 0, Nz ; do i = 0, Nx ; do j = 0, Ny
            volInt(:,i,j,k) = volInt(:,i,j,k) + (Fy(:,j+1,i,k)-Fy(:,j,i,k)) / spAeta % w(j)
         end do       ; end do       ; end do

         do k = 0, Nz ; do i = 0, Nx
            volInt(:,i,0,k)  = volInt(:,i,0,k)  + Fy(:,0,i,k)    / spAeta % w(0)
            volInt(:,i,Ny,k) = volInt(:,i,Ny,k) - Fy(:,Ny+1,i,k) / spAeta % w(Ny)
         end do       ; end do

         do k = 0, Nz ; do l = 0, Ny ; do j = 0, Ny ; do i = 0, Nx
            volInt(:,i,j,k) = volInt(:,i,j,k) + spAeta % hatD(j,l) * Fv(:,i,l,k,IY)
         end do       ; end do       ; end do       ; end do
!
!        Zeta
!        ----
         do j = 0, Ny ; do i = 0, Nx ; do k = 0, Nz
            volInt(:,i,j,k) = volInt(:,i,j,k) + (Fz(:,k+1,i,j)-Fz(:,k,i,j)) / spAzeta % w(k)
         end do       ; end do       ; end do

         do j = 0, Ny ; do i = 0, Nx
            volInt(:,i,j,0)  = volInt(:,i,j,0)  + Fz(:,0,i,j)    / spAzeta % w(0)
            volInt(:,i,j,Nz) = volInt(:,i,j,Nz) - Fz(:,Nz+1,i,j) / spAzeta % w(Nz)
         end do       ; end do

         do l = 0, Nz ; do k = 0, Nz ; do j = 0, Ny ; do i = 0, Nx
            volInt(:,i,j,k) = volInt(:,i,j,k) + spAzeta % hatD(k,l) * Fv(:,i,j,l,IZ)
         end do       ; end do       ; end do       ; end do

         end associate
         end associate

      end function ScalarWeakIntegrals_TelescopicVolumeDivergence
#endif
!
!///////////////////////////////////////////////////////////////
!
      subroutine ScalarWeakIntegrals_StdFace(NEQ, e, F_FR, F_BK, F_BOT, F_R, F_T, F_L, sign, intFace)
         !$acc routine vector
         implicit none
         integer,             intent(in)     :: NEQ
         type(Element),       intent(in)     :: e
!        Face data keep the geometry orders when a solution axis is collapsed.
         real(kind=RP),       intent(in)     :: F_FR(1:NCONS,0:e % geom % Nx,0:*)
         real(kind=RP),       intent(in)     :: F_BK(1:NCONS,0:e % geom % Nx,0:*)
         real(kind=RP),       intent(in)     :: F_BOT(1:NCONS,0:e % geom % Nx,0:*)
         real(kind=RP),       intent(in)     :: F_R(1:NCONS,0:e % geom % Ny,0:*)
         real(kind=RP),       intent(in)     :: F_T(1:NCONS,0:e % geom % Nx,0:*)
         real(kind=RP),       intent(in)     :: F_L(1:NCONS,0:e % geom % Ny,0:*)
         integer,             intent(in)     :: sign
         real(kind=RP),      intent(inout)   :: intFace(1:NCONS, 0:e % Nxyz(1),0:e % Nxyz(2),0:e % Nxyz(3))
!
!        ---------------
!        Local variables
!        ---------------
!
         integer            :: iXi, iEta, iZeta,eq
  
         !$acc loop vector collapse(4)
         do iZeta = 0, e % Nxyz(3)
            do iEta = 0, e % Nxyz(2)
               do iXi = 0, e % Nxyz(1)
                  do eq = 1, NEQ
                     intFace(eq,iXi,iEta,iZeta) = intFace(eq,iXi,iEta,iZeta) + sign * ( &
                                                + F_L(eq, iEta, iZeta) * NodalStorage(e % Nxyz(1)) % b(iXi, LEFT)    &
                                                + F_R(eq, iEta, iZeta) * NodalStorage(e % Nxyz(1)) % b(iXi, RIGHT)   &
                                                + F_FR(eq, iXi, iZeta) * NodalStorage(e % Nxyz(2)) % b(iEta, LEFT)   &
                                                + F_BK(eq, iXi, iZeta) * NodalStorage(e % Nxyz(2)) % b(iEta, RIGHT)  &
                                                + F_BOT(eq, iXi, iEta) * NodalStorage(e % Nxyz(3)) % b(iZeta, LEFT)  &
                                                + F_T(eq, iXi, iEta)   * NodalStorage(e % Nxyz(3)) % b(iZeta, RIGHT) )
                  enddo
               end do                 
            end do                
         end do

      end subroutine ScalarWeakIntegrals_StdFace
!
!/////////////////////////////////////////////////////////////////////////////
!
!>       Weak integrals with vector test function
!        ----------------------------------------
!/////////////////////////////////////////////////////////////////////////////
!
      subroutine VectorWeakIntegrals_StdVolumeGreen( e, NEQ, U, volInt_x, volInt_y, volInt_z )
!
!        ***********************************************************************************
!              This integrals compute:
!
!                 volInt_d(i,j,k) =   (Ja^1_d)_{ijk}\sum_{m=0}^N \hat{D}_{im}U_{mjk}
!                                   + (Ja^2_d)_{ijk}\sum_{m=0}^N \hat{D}_{jm}U_{imk}
!                                   + (Ja^3_d)_{ijk}\sum_{m=0}^N \hat{D}_{km}U_{ijk}
!
!        ***********************************************************************************
!
         use ElementClass
         use Physics
         use PhysicsStorage
         implicit none
         class(Element),      intent(in)  :: e
         integer,             intent(in)  :: NEQ
         real(kind=RP),       intent(in)  :: U        (NEQ,0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3))
         real(kind=RP),       intent(out) :: volInt_x (NEQ,0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3))
         real(kind=RP),       intent(out) :: volInt_y (NEQ,0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3))
         real(kind=RP),       intent(out) :: volInt_z (NEQ,0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3))
!
!        ---------------
!        Local variables
!        ---------------
!
         integer        :: i,j,k,l
         real(kind=RP)  :: U_xi(NEQ,0:e % Nxyz(1), 0: e % Nxyz(2), 0: e % Nxyz(3))
         real(kind=RP)  :: U_eta(NEQ,0:e % Nxyz(1), 0: e % Nxyz(2), 0: e % Nxyz(3))
         real(kind=RP)  :: U_zeta(NEQ,0:e % Nxyz(1), 0: e % Nxyz(2), 0: e % Nxyz(3))

         associate(spAxi   => NodalStorage(e % Nxyz(1)), &
                   spAeta  => NodalStorage(e % Nxyz(2)), &
                   spAzeta => NodalStorage(e % Nxyz(3)) )

         volInt_x = 0.0_RP
         volInt_y = 0.0_RP
         volInt_z = 0.0_RP

#ifdef MULTIPHASE
         do k = 0, e%Nxyz(3)   ; do j = 0, e%Nxyz(2)    ; do l = 0, e%Nxyz(1) ; do i = 0, e%Nxyz(1)
            volInt_x(:,i,j,k) = volInt_x(:,i,j,k) + spAxi % hatD(i,l) * e % geom % jGradXi(IX,l,j,k) * U(:,l,j,k)
            volInt_y(:,i,j,k) = volInt_y(:,i,j,k) + spAxi % hatD(i,l) * e % geom % jGradXi(IY,l,j,k) * U(:,l,j,k)
            volInt_z(:,i,j,k) = volInt_z(:,i,j,k) + spAxi % hatD(i,l) * e % geom % jGradXi(IZ,l,j,k) * U(:,l,j,k)
         end do               ; end do                ; end do             ; end do

         do k = 0, e%Nxyz(3)   ; do l = 0, e%Nxyz(2) ; do j = 0, e%Nxyz(2)    ; do i = 0, e%Nxyz(1)
            volInt_x(:,i,j,k) = volInt_x(:,i,j,k) + spAeta % hatD(j,l) * e % geom % jGradEta(IX,i,l,k) * U(:,i,l,k)
            volInt_y(:,i,j,k) = volInt_y(:,i,j,k) + spAeta % hatD(j,l) * e % geom % jGradEta(IY,i,l,k) * U(:,i,l,k)
            volInt_z(:,i,j,k) = volInt_z(:,i,j,k) + spAeta % hatD(j,l) * e % geom % jGradEta(IZ,i,l,k) * U(:,i,l,k)
         end do               ; end do                ; end do    ; end do

         do l = 0, e%Nxyz(3) ; do k = 0, e%Nxyz(3)   ; do j = 0, e%Nxyz(2)    ; do i = 0, e%Nxyz(1)
            volInt_x(:,i,j,k) = volInt_x(:,i,j,k) + spAzeta % hatD(k,l) * e % geom % jGradZeta(IX,i,j,l) * U(:,i,j,l)
            volInt_y(:,i,j,k) = volInt_y(:,i,j,k) + spAzeta % hatD(k,l) * e % geom % jGradZeta(IY,i,j,l) * U(:,i,j,l)
            volInt_z(:,i,j,k) = volInt_z(:,i,j,k) + spAzeta % hatD(k,l) * e % geom % jGradZeta(IZ,i,j,l) * U(:,i,j,l)
         end do             ; end do               ; end do                ; end do
#else
         do k = 0, e%Nxyz(3)   ; do j = 0, e%Nxyz(2)    ; do l = 0, e%Nxyz(1) ; do i = 0, e%Nxyz(1)
            volInt_x(:,i,j,k) = volInt_x(:,i,j,k) + spAxi % hatD(i,l) * e % geom % jGradXi(IX,i,j,k) * U(:,l,j,k)
            volInt_y(:,i,j,k) = volInt_y(:,i,j,k) + spAxi % hatD(i,l) * e % geom % jGradXi(IY,i,j,k) * U(:,l,j,k)
            volInt_z(:,i,j,k) = volInt_z(:,i,j,k) + spAxi % hatD(i,l) * e % geom % jGradXi(IZ,i,j,k) * U(:,l,j,k)
         end do               ; end do                ; end do             ; end do

         do k = 0, e%Nxyz(3)   ; do l = 0, e%Nxyz(2) ; do j = 0, e%Nxyz(2)    ; do i = 0, e%Nxyz(1)
            volInt_x(:,i,j,k) = volInt_x(:,i,j,k) + spAeta % hatD(j,l) * e % geom % jGradEta(IX,i,j,k) * U(:,i,l,k)
            volInt_y(:,i,j,k) = volInt_y(:,i,j,k) + spAeta % hatD(j,l) * e % geom % jGradEta(IY,i,j,k) * U(:,i,l,k)
            volInt_z(:,i,j,k) = volInt_z(:,i,j,k) + spAeta % hatD(j,l) * e % geom % jGradEta(IZ,i,j,k) * U(:,i,l,k)
         end do               ; end do                ; end do    ; end do

         do l = 0, e%Nxyz(3) ; do k = 0, e%Nxyz(3)   ; do j = 0, e%Nxyz(2)    ; do i = 0, e%Nxyz(1)
            volInt_x(:,i,j,k) = volInt_x(:,i,j,k) + spAzeta % hatD(k,l) * e % geom % jGradZeta(IX,i,j,k) * U(:,i,j,l)
            volInt_y(:,i,j,k) = volInt_y(:,i,j,k) + spAzeta % hatD(k,l) * e % geom % jGradZeta(IY,i,j,k) * U(:,i,j,l)
            volInt_z(:,i,j,k) = volInt_z(:,i,j,k) + spAzeta % hatD(k,l) * e % geom % jGradZeta(IZ,i,j,k) * U(:,i,j,l)
         end do             ; end do               ; end do                ; end do

#endif


         end associate
      end subroutine VectorWeakIntegrals_StdVolumeGreen
!
!/////////////////////////////////////////////////////////////////////////////////
!
      subroutine VectorWeakIntegrals_StdFace( e, NEQ, HF, HBK, HBO, HR, HT, HL, faceInt_x, faceInt_y, faceInt_z)
         !$acc routine vector 
         use ElementClass
         use Physics
         use PhysicsStorage
         implicit none
         type(Element),  intent(in)  :: e
         integer,        intent(in)  :: NEQ
!        Face data keep the geometry orders when a solution axis is collapsed.
         real(kind=RP),  intent(in)  :: HF  (1:NCONS,NDIM, 0:e % geom % Nx, 0:*)
         real(kind=RP),  intent(in)  :: HBK (1:NCONS,NDIM, 0:e % geom % Nx, 0:*)
         real(kind=RP),  intent(in)  :: HBO (1:NCONS,NDIM, 0:e % geom % Nx, 0:*)
         real(kind=RP),  intent(in)  :: HR  (1:NCONS,NDIM, 0:e % geom % Ny, 0:*)
         real(kind=RP),  intent(in)  :: HT  (1:NCONS,NDIM, 0:e % geom % Nx, 0:*)
         real(kind=RP),  intent(in)  :: HL  (1:NCONS,NDIM, 0:e % geom % Ny, 0:*)
         real(kind=RP),  intent(inout) :: faceInt_x(1:NCONS, 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3))
         real(kind=RP),  intent(inout) :: faceInt_y(1:NCONS, 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3))
         real(kind=RP),  intent(inout) :: faceInt_z(1:NCONS, 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3))
!
!        ---------------
!        Local variables
!        ---------------
!
         integer        :: iVar, iXi, iEta, iZeta, eq
         real(kind=RP)  :: b_iXi_left,   b_iXi_Right
         real(kind=RP)  :: b_iEta_left,  b_iEta_Right
         real(kind=RP)  :: b_iZeta_left, b_iZeta_Right
         real(kind=RP)  :: inv_jac

         !$acc loop vector collapse(4)
         do iZeta = 0, e%Nxyz(3) ; do iEta = 0, e%Nxyz(2) ; do iXi = 0, e%Nxyz(1)  ; do eq = 1, NEQ           
            
            b_iXi_left = NodalStorage(e % Nxyz(1)) % b(iXi, LEFT)
            b_iXi_Right = NodalStorage(e % Nxyz(1)) % b(iXi, RIGHT)
            b_iEta_left = NodalStorage(e % Nxyz(2)) % b(iEta, LEFT)
            b_iEta_Right = NodalStorage(e % Nxyz(2)) % b(iEta, RIGHT)
            b_iZeta_left = NodalStorage(e % Nxyz(3)) % b(iZeta, LEFT)
            b_iZeta_Right = NodalStorage(e % Nxyz(3)) % b(iZeta, RIGHT)
            inv_jac = e % geom % InvJacobian(iXi,iEta,iZeta)

            faceInt_x(eq,iXi,iEta,iZeta) =  faceInt_x(eq,iXi,iEta,iZeta) &
                                             + (HL(eq, IX, iEta, iZeta)* b_iXi_left &
                                             + HR(eq,IX, iEta, iZeta)  * b_iXi_Right &
                                             + HF(eq,IX, iXi, iZeta)   * b_iEta_left &
                                             + HBK(eq,IX, iXi, iZeta)  * b_iEta_Right &
                                             + HBO(eq, IX, iXi, iEta)  * b_iZeta_left &
                                             + HT(eq, IX, iXi, iEta)   * b_iZeta_Right) &
                                             * inv_jac

            faceInt_y(eq,iXi,iEta,iZeta) =   faceInt_y(eq,iXi,iEta,iZeta) &
                                             + (HL(eq, IY, iEta, iZeta)* b_iXi_left &
                                             + HR(eq,IY, iEta, iZeta)  * b_iXi_Right &
                                             + HF(eq,IY, iXi, iZeta)   * b_iEta_left &
                                             + HBK(eq,IY, iXi, iZeta)  * b_iEta_Right &
                                             + HBO(eq, IY, iXi, iEta)  * b_iZeta_left &
                                             + HT(eq, IY, iXi, iEta)   * b_iZeta_Right) &
                                             * inv_jac

            faceInt_z(eq,iXi,iEta,iZeta) =   faceInt_z(eq,iXi,iEta,iZeta) &
                                             + (HL(eq, IZ, iEta, iZeta)* b_iXi_left &
                                             + HR(eq,IZ, iEta, iZeta)  * b_iXi_Right &
                                             + HF(eq,IZ, iXi, iZeta)   * b_iEta_left &
                                             + HBK(eq,IZ, iXi, iZeta)  * b_iEta_Right &
                                             + HBO(eq, IZ, iXi, iEta)  * b_iZeta_left &
                                             + HT(eq, IZ, iXi, iEta)   * b_iZeta_Right) &
                                             * inv_jac
            
      enddo  ;  end do ; end do ; end do
!
      end subroutine VectorWeakIntegrals_StdFace
!
!/////////////////////////////////////////////////////////////////////////////
!
!>       Strong integrals with scalar test function
!        ------------------------------------------
!/////////////////////////////////////////////////////////////////////////////
!
      function ScalarStrongIntegrals_StdVolumeGreen( e, NEQ, F ) result ( volInt )
         implicit none
         class(Element),      intent(in)  :: e
         integer,             intent(in)  :: NEQ
         real(kind=RP),       intent(in)  :: F     (1:NEQ, 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3), 1:NDIM )
         real(kind=RP)                    :: volInt(1:NEQ, 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3))
!
!        ---------------
!        Local variables
!        ---------------
!
         integer     :: i, j, k, l

         associate(spAxi   => NodalStorage(e % Nxyz(1)), &
                   spAeta  => NodalStorage(e % Nxyz(2)), &
                   spAzeta => NodalStorage(e % Nxyz(3)) )
         volInt = 0.0_RP

         do k = 0, e%Nxyz(3) ; do j = 0, e%Nxyz(2)   ; do l = 0, e%Nxyz(1) ; do i = 0, e%Nxyz(1)
            volInt(:,i,j,k) = volInt(:,i,j,k) + spAxi % D(i,l) * F(:,l,j,k,IX)
         end do             ; end do               ; end do             ; end do

         do k = 0, e%Nxyz(3) ; do l = 0, e%Nxyz(2) ; do j = 0, e%Nxyz(2)   ; do i = 0, e%Nxyz(1)
            volInt(:,i,j,k) = volInt(:,i,j,k) + spAeta % D(j,l) * F(:,i,l,k,IY)
         end do             ; end do               ; end do             ; end do

         do l = 0, e%Nxyz(3) ; do k = 0, e%Nxyz(3) ; do j = 0, e%Nxyz(2)   ; do i = 0, e%Nxyz(1)
            volInt(:,i,j,k) = volInt(:,i,j,k) + spAzeta % D(k,l) * F(:,i,j,l,IZ)
         end do             ; end do             ; end do               ; end do

         end associate
      end function ScalarStrongIntegrals_StdVolumeGreen
!
!/////////////////////////////////////////////////////////////////////////////////
!
#if defined(NAVIERSTOKES) || defined(INCNS)
      function ScalarStrongIntegrals_SplitVolumeDivergence( e, fSharp, gSharp, hSharp, Fv ) result ( volInt )
         implicit none
         class(Element), intent(in)  :: e
         real(kind=RP),  intent(in)  :: fSharp(1:NCONS, 0:e%Nxyz(1), 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3))
         real(kind=RP),  intent(in)  :: gSharp(1:NCONS, 0:e%Nxyz(2), 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3))
         real(kind=RP),  intent(in)  :: hSharp(1:NCONS, 0:e%Nxyz(3), 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3))
         real(kind=RP),  intent(in)  :: Fv(1:NCONS, 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3), 1:NDIM )
         real(kind=RP)               :: volInt(1:NCONS, 0:e%Nxyz(1), 0:e%Nxyz(2), 0:e%Nxyz(3))
!
!        ---------------
!        Local variables
!        ---------------
!
         integer :: i, j, k, l


         associate(spAxi   => NodalStorage(e % Nxyz(1)), &
                   spAeta  => NodalStorage(e % Nxyz(2)), &
                   spAzeta => NodalStorage(e % Nxyz(3)) )

         volInt = 0.0_RP

         do k = 0, e%Nxyz(3) ; do j = 0, e%Nxyz(2)   ; do l = 0, e%Nxyz(1) ; do i = 0, e%Nxyz(1)
            volInt(:,i,j,k) = volInt(:,i,j,k) + 2.0_RP * spAxi % D(i,l) * fSharp(:,l,i,j,k) &
                                              + spAxi % hatD(i,l) * Fv(:,l,j,k,IX)
         end do             ; end do               ; end do             ; end do

         do k = 0, e%Nxyz(3) ; do l = 0, e%Nxyz(2) ; do j = 0, e%Nxyz(2)   ; do i = 0, e%Nxyz(1)
            volInt(:,i,j,k) = volInt(:,i,j,k) + 2.0_RP * spAeta % D(j,l) * gSharp(:,l,i,j,k) &
                                              + spAeta % hatD(j,l) * Fv(:,i,l,k,IY)
         end do             ; end do               ; end do             ; end do

         do l = 0, e%Nxyz(3) ; do k = 0, e%Nxyz(3) ; do j = 0, e%Nxyz(2)   ; do i = 0, e%Nxyz(1)
            volInt(:,i,j,k) = volInt(:,i,j,k) + 2.0_RP * spAzeta % D(k,l) * hSharp(:,l,i,j,k) &
                                              + spAzeta % hatD(k,l) * Fv(:,i,j,l,IZ)
         end do             ; end do             ; end do               ; end do

         end associate

      end function ScalarStrongIntegrals_SplitVolumeDivergence
!
!/////////////////////////////////////////////////////////////////////////////////
!
      function ScalarStrongIntegrals_TelescopicVolumeDivergence(e, Fx, Fy, Fz, Fv) result(volInt)
!
!        ---------
!        Interface
!        ---------
         implicit none
         class(Element), intent(in) :: e
         real(RP),       intent(in) :: Fx    (1:NCONS, 0:e%Nxyz(1)+1, 0:e%Nxyz(2), 0:e%Nxyz(3))
         real(RP),       intent(in) :: Fy    (1:NCONS, 0:e%Nxyz(2)+1, 0:e%Nxyz(1), 0:e%Nxyz(3))
         real(RP),       intent(in) :: Fz    (1:NCONS, 0:e%Nxyz(3)+1, 0:e%Nxyz(1), 0:e%Nxyz(2))
         real(RP),       intent(in) :: Fv    (1:NCONS, 0:e%Nxyz(1),   0:e%Nxyz(2), 0:e%Nxyz(3), 1:NDIM)
         real(RP)                   :: volInt(1:NCONS, 0:e%Nxyz(1),   0:e%Nxyz(2), 0:e%Nxyz(3))
!
!        ---------------
!        Local variables
!        ---------------
         integer :: i, j, k, l


         associate(Nx => e % Nxyz(1), &
                   Ny => e % Nxyz(2), &
                   Nz => e % Nxyz(3)  )
         associate(spAxi   => NodalStorage(Nx), &
                   spAeta  => NodalStorage(Ny), &
                   spAzeta => NodalStorage(Nz)  )

         volInt = 0.0_RP
!
!        Xi
!        --
         do k = 0, Nz ; do j = 0, Ny ; do i = 0, Nx
            volInt(:,i,j,k) = volInt(:,i,j,k) + (Fx(:,i+1,j,k)-Fx(:,i,j,k)) / spAxi % w(i)
         end do       ; end do       ; end do

         do k = 0, Nz ; do j = 0, Ny ; do l = 0, Nx ; do i = 0, Nx
            volInt(:,i,j,k) = volInt(:,i,j,k) + spAxi % hatD(i,l) * Fv(:,l,j,k,IX)
         end do       ; end do       ; end do       ; end do
!
!        Eta
!        ---
         do k = 0, Nz ; do i = 0, Nx ; do j = 0, Ny
            volInt(:,i,j,k) = volInt(:,i,j,k) + (Fy(:,j+1,i,k)-Fy(:,j,i,k)) / spAeta % w(j)
         end do       ; end do       ; end do

         do k = 0, Nz ; do l = 0, Ny ; do j = 0, Ny ; do i = 0, Nx
            volInt(:,i,j,k) = volInt(:,i,j,k) + spAeta % hatD(j,l) * Fv(:,i,l,k,IY)
         end do       ; end do       ; end do       ; end do
!
!        Zeta
!        ----
         do j = 0, Ny ; do i = 0, Nx ; do k = 0, Nz
            volInt(:,i,j,k) = volInt(:,i,j,k) + (Fz(:,k+1,i,j)-Fz(:,k,i,j)) / spAzeta % w(k)
         end do       ; end do       ; end do

         do l = 0, Nz ; do k = 0, Nz ; do j = 0, Ny ; do i = 0, Nx
            volInt(:,i,j,k) = volInt(:,i,j,k) + spAzeta % hatD(k,l) * Fv(:,i,j,l,IZ)
         end do       ; end do       ; end do       ; end do

         end associate
         end associate

      end function ScalarStrongIntegrals_TelescopicVolumeDivergence
#endif

end module DGIntegrals
