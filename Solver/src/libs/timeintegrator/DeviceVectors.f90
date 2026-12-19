#include "Includes.h"
!
!//////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     Vector operations of the implicit solvers (BDF + matrix-free GMRES)
!     -------------------------------------------------------------------
!
!     The vectors of the implicit solvers (global Q, Qdot and PrevQ, the right-hand side and the
!     Krylov vectors) are kept on the device in OpenACC builds, so that a Newton/GMRES iteration
!     only calls device kernels (and ComputeTimeDerivative, which already runs on the device).
!
!     The operations are written as loops with OpenACC directives:
!        * OpenACC builds: the loops run on the device, on arrays that were placed there with
!          DevCreate (present clauses). The reductions are completed on the host with MPI.
!        * CPU builds: the directives are ignored and the loops perform the same floating-point
!          operations, in the same order, as the array syntax they replace (dot_product, sum,
!          matmul, ...). CPU results are thus unchanged bit for bit.
!
!     The explicit-shape dummies (x(n)) accept contiguous sections, e.g. a Krylov vector V(:,j).
!
!//////////////////////////////////////////////////////////////////////////////////////////////////////
!
module DeviceVectors
   use SMConstants      , only: RP
   use MPI_Process_Info , only: MPI_Process
   use HexMeshClass     , only: HexMesh
#if defined(_HAS_MPI_)
   use mpi
#endif
   implicit none

   private
   public DevCreate, DevDelete, DevUpdateHost, DevUpdateDevice
   public DevCopy, DevFill, DevAdd, DevSubFrom, DevSubScaled, DevDivide, DevDivideCopy
   public DevDot, DevL2Norm, DevInfNorm, DevLinComb
   public DevFDState, DevFDProduct, DevBDFRHS, DevBDFAddPrev
   public Local2GlobalQ_dev, Local2GlobalQdot_dev, Global2LocalQ_dev, Global2LocalQdot_dev

   interface DevCreate
      module procedure DevCreate_r1, DevCreate_r2
   end interface

   interface DevDelete
      module procedure DevDelete_r1, DevDelete_r2
   end interface

   interface DevUpdateHost
      module procedure DevUpdateHost_r1
   end interface

   interface DevUpdateDevice
      module procedure DevUpdateDevice_r1
   end interface
!
!  Offsets of the elements in the global vectors (0-based) and the size of the global vectors
!  ------------------------------------------------------------------------------------------
   integer, allocatable :: elemOffset(:)
   integer              :: globalSize = -1
   integer              :: offsetEqns = -1

contains
!
!//////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     Device memory management (no-ops in CPU builds)
!
!//////////////////////////////////////////////////////////////////////////////////////////////////////
!
   subroutine DevCreate_r1(x)
      implicit none
      real(kind=RP), intent(inout) :: x(:)
      !$acc enter data create(x)
   end subroutine DevCreate_r1

   subroutine DevCreate_r2(x)
      implicit none
      real(kind=RP), intent(inout) :: x(:,:)
      !$acc enter data create(x)
   end subroutine DevCreate_r2

   subroutine DevDelete_r1(x)
      implicit none
      real(kind=RP), intent(inout) :: x(:)
      !$acc exit data delete(x)
   end subroutine DevDelete_r1

   subroutine DevDelete_r2(x)
      implicit none
      real(kind=RP), intent(inout) :: x(:,:)
      !$acc exit data delete(x)
   end subroutine DevDelete_r2

   subroutine DevUpdateHost_r1(x)
      implicit none
      real(kind=RP), intent(inout) :: x(:)
      !$acc update self(x)
   end subroutine DevUpdateHost_r1

   subroutine DevUpdateDevice_r1(x)
      implicit none
      real(kind=RP), intent(inout) :: x(:)
      !$acc update device(x)
   end subroutine DevUpdateDevice_r1
!
!//////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     BLAS-1 like operations
!
!//////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  y = x
   subroutine DevCopy(n, x, y)
      implicit none
      integer      , intent(in)  :: n
      real(kind=RP), intent(in)  :: x(n)
      real(kind=RP), intent(out) :: y(n)
      integer :: i
      !$acc parallel loop present(x, y)
      do i = 1, n
         y(i) = x(i)
      end do
   end subroutine DevCopy

!  y = a
   subroutine DevFill(n, a, y)
      implicit none
      integer      , intent(in)  :: n
      real(kind=RP), intent(in)  :: a
      real(kind=RP), intent(out) :: y(n)
      integer :: i
      !$acc parallel loop present(y)
      do i = 1, n
         y(i) = a
      end do
   end subroutine DevFill

!  y = y + x
   subroutine DevAdd(n, x, y)
      implicit none
      integer      , intent(in)    :: n
      real(kind=RP), intent(in)    :: x(n)
      real(kind=RP), intent(inout) :: y(n)
      integer :: i
      !$acc parallel loop present(x, y)
      do i = 1, n
         y(i) = y(i) + x(i)
      end do
   end subroutine DevAdd

!  y = b - y
   subroutine DevSubFrom(n, b, y)
      implicit none
      integer      , intent(in)    :: n
      real(kind=RP), intent(in)    :: b(n)
      real(kind=RP), intent(inout) :: y(n)
      integer :: i
      !$acc parallel loop present(b, y)
      do i = 1, n
         y(i) = b(i) - y(i)
      end do
   end subroutine DevSubFrom

!  y = y - a*x
   subroutine DevSubScaled(n, a, x, y)
      implicit none
      integer      , intent(in)    :: n
      real(kind=RP), intent(in)    :: a
      real(kind=RP), intent(in)    :: x(n)
      real(kind=RP), intent(inout) :: y(n)
      integer :: i
      !$acc parallel loop present(x, y)
      do i = 1, n
         y(i) = y(i) - a * x(i)
      end do
   end subroutine DevSubScaled

!  x = x / a
   subroutine DevDivide(n, a, x)
      implicit none
      integer      , intent(in)    :: n
      real(kind=RP), intent(in)    :: a
      real(kind=RP), intent(inout) :: x(n)
      integer :: i
      !$acc parallel loop present(x)
      do i = 1, n
         x(i) = x(i) / a
      end do
   end subroutine DevDivide

!  y = x / a
   subroutine DevDivideCopy(n, a, x, y)
      implicit none
      integer      , intent(in)  :: n
      real(kind=RP), intent(in)  :: a
      real(kind=RP), intent(in)  :: x(n)
      real(kind=RP), intent(out) :: y(n)
      integer :: i
      !$acc parallel loop present(x, y)
      do i = 1, n
         y(i) = x(i) / a
      end do
   end subroutine DevDivideCopy
!
!  x = x0 + A(:,1:m) * c   (as x0 + matmul(A(:,1:m), c(1:m)))
!  ---------------------------------------------------------
   subroutine DevLinComb(n, m, x0, A, c, x)
      implicit none
      integer      , intent(in)  :: n, m
      real(kind=RP), intent(in)  :: x0(n)
      real(kind=RP), intent(in)  :: A(n,m)
      real(kind=RP), intent(in)  :: c(m)
      real(kind=RP), intent(out) :: x(n)
      integer       :: i, k
      real(kind=RP) :: s

      if (m < 1) then
         call DevCopy(n, x0, x)
         return
      end if

      !$acc parallel loop present(x0, A, x) copyin(c(1:m)) private(s)
      do i = 1, n
         s = 0.0_RP
         !$acc loop seq
         do k = 1, m
            s = s + A(i,k) * c(k)
         end do
         x(i) = x0(i) + s
      end do
   end subroutine DevLinComb
!
!//////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     Reductions (local part on the device, global part with MPI on the host)
!
!//////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  Local dot product (the caller sums over the MPI processes, as with dot_product)
   function DevDot(n, x, y) result(s)
      implicit none
      integer      , intent(in) :: n
      real(kind=RP), intent(in) :: x(n), y(n)
      real(kind=RP)             :: s
      integer :: i
      s = 0.0_RP
      !$acc parallel loop present(x, y) reduction(+:s)
      do i = 1, n
         s = s + x(i) * y(i)
      end do
   end function DevDot

!  Global L2 norm (as L2Norm from MPI_Utilities)
   function DevL2Norm(n, x) result(norm)
      implicit none
      integer      , intent(in) :: n
      real(kind=RP), intent(in) :: x(n)
      real(kind=RP)             :: norm
      integer :: i, ierr
      norm = 0.0_RP
      !$acc parallel loop present(x) reduction(+:norm)
      do i = 1, n
         norm = norm + x(i)**2
      end do
#if defined(_HAS_MPI_)
      if (MPI_Process % doMPIAction) then
         call MPI_Allreduce(MPI_IN_PLACE, norm, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD, ierr)
      end if
#endif
      norm = sqrt(norm)
   end function DevL2Norm

!  Global infinity norm (as infNorm from MPI_Utilities). A NaN in x gives a NaN norm (the
!  sum is only used for that: max does not propagate NaNs)
   function DevInfNorm(n, x) result(norm)
      implicit none
      integer      , intent(in) :: n
      real(kind=RP), intent(in) :: x(n)
      real(kind=RP)             :: norm
      integer       :: i, ierr
      real(kind=RP) :: s
      norm = 0.0_RP
      s    = 0.0_RP
      !$acc parallel loop present(x) reduction(max:norm) reduction(+:s)
      do i = 1, n
         norm = max(norm, abs(x(i)))
         s    = s + x(i)
      end do
      if (s /= s) norm = s
#if defined(_HAS_MPI_)
      if (MPI_Process % doMPIAction) then
         call MPI_Allreduce(MPI_IN_PLACE, norm, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD, ierr)
      end if
#endif
   end function DevInfNorm
!
!//////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     Solver-specific fused operations
!
!//////////////////////////////////////////////////////////////////////////////////////////////////////
!
!  Perturbed state of the finite-difference matrix action: u = Ur + x*eps
   subroutine DevFDState(n, Ur, x, eps, u)
      implicit none
      integer      , intent(in)  :: n
      real(kind=RP), intent(in)  :: Ur(n), x(n)
      real(kind=RP), intent(in)  :: eps
      real(kind=RP), intent(out) :: u(n)
      integer :: i
      !$acc parallel loop present(Ur, x, u)
      do i = 1, n
         u(i) = Ur(i) + x(i) * eps
      end do
   end subroutine DevFDState

!  Finite-difference matrix action: Ax = (F - F_Ur)/eps + shift*x
   subroutine DevFDProduct(n, F, F_Ur, x, eps, shift, Ax)
      implicit none
      integer      , intent(in)  :: n
      real(kind=RP), intent(in)  :: F(n), F_Ur(n), x(n)
      real(kind=RP), intent(in)  :: eps, shift
      real(kind=RP), intent(out) :: Ax(n)
      integer :: i
      !$acc parallel loop present(F, F_Ur, x, Ax)
      do i = 1, n
         Ax(i) = (F(i) - F_Ur(i)) / eps + shift * x(i)
      end do
   end subroutine DevFDProduct

!  BDF right-hand side, current-state part: RHS = Q*c1*invdt - Qdot
   subroutine DevBDFRHS(n, Q, Qdot, c1, invdt, RHS)
      implicit none
      integer      , intent(in)  :: n
      real(kind=RP), intent(in)  :: Q(n), Qdot(n)
      real(kind=RP), intent(in)  :: c1, invdt
      real(kind=RP), intent(out) :: RHS(n)
      integer :: i
      !$acc parallel loop present(Q, Qdot, RHS)
      do i = 1, n
         RHS(i) = Q(i) * c1 * invdt - Qdot(i)
      end do
   end subroutine DevBDFRHS

!  BDF right-hand side, previous solutions: RHS = RHS + ck*PrevQ*invdt
   subroutine DevBDFAddPrev(n, PrevQ, ck, invdt, RHS)
      implicit none
      integer      , intent(in)    :: n
      real(kind=RP), intent(in)    :: PrevQ(n)
      real(kind=RP), intent(in)    :: ck, invdt
      real(kind=RP), intent(inout) :: RHS(n)
      integer :: i
      !$acc parallel loop present(PrevQ, RHS)
      do i = 1, n
         RHS(i) = RHS(i) + ck * PrevQ(i) * invdt
      end do
   end subroutine DevBDFAddPrev
!
!//////////////////////////////////////////////////////////////////////////////////////////////////////
!
!     Global <-> element storage
!     --------------------------
!     Device versions of SolutionStorage_t's local2GlobalQ, local2GlobalQdot, global2LocalQ and
!     global2LocalQdot (same layout: elements in order, each one reshaped to a vector). The global
!     vectors are allocated (and created on the device) by the first call to Local2GlobalQ_dev and
!     Local2GlobalQdot_dev, through the host procedures.
!
!//////////////////////////////////////////////////////////////////////////////////////////////////////
!
   subroutine SetElementOffsets(mesh, nEqn, n)
      implicit none
      type(HexMesh), intent(in) :: mesh
      integer      , intent(in) :: nEqn, n
      integer :: eID, off

      if ( allocated(elemOffset) ) then
         if ( (globalSize == n) .and. (offsetEqns == nEqn) .and. (size(elemOffset) == size(mesh % elements)) ) return
         !$acc exit data delete(elemOffset)
         deallocate(elemOffset)
      end if

      allocate( elemOffset(size(mesh % elements)) )
      off = 0
      do eID = 1, size(mesh % elements)
         elemOffset(eID) = off
         off = off + nEqn * product(mesh % elements(eID) % Nxyz + 1)
      end do
      if (off /= n) error stop 'DeviceVectors: the global vectors do not match the mesh'

      globalSize = n
      offsetEqns = nEqn
      !$acc enter data copyin(elemOffset)
   end subroutine SetElementOffsets
!
!  Global Q from the elements (allocates the global Q and creates it on the device the first time)
!  -----------------------------------------------------------------------------------------------
   subroutine Local2GlobalQ_dev(mesh, NDOF, nEqn)
      implicit none
      type(HexMesh), target, intent(inout) :: mesh
      integer              , intent(in)    :: NDOF, nEqn
      logical, save :: created = .FALSE.

      if (.not. created) then
         call mesh % storage % local2GlobalQ(NDOF)   ! Allocation (host)
         call DevCreate(mesh % storage % Q)
         created = .TRUE.
      end if
      call ElementsToGlobal(mesh, nEqn, size(mesh % storage % Q), mesh % storage % Q, .FALSE.)
   end subroutine Local2GlobalQ_dev
!
!  Global Qdot from the elements (allocates the global Qdot and creates it on the device the first time)
!  -----------------------------------------------------------------------------------------------------
   subroutine Local2GlobalQdot_dev(mesh, NDOF, nEqn)
      implicit none
      type(HexMesh), target, intent(inout) :: mesh
      integer              , intent(in)    :: NDOF, nEqn
      logical, save :: created = .FALSE.

      if (.not. created) then
         call mesh % storage % local2GlobalQdot(NDOF)   ! Allocation (host)
         call DevCreate(mesh % storage % Qdot)
         created = .TRUE.
      end if
      call ElementsToGlobal(mesh, nEqn, size(mesh % storage % Qdot), mesh % storage % Qdot, .TRUE.)
   end subroutine Local2GlobalQdot_dev
!
!  Elements' Q from a global vector (the global Q, or any other vector, e.g. a perturbed state)
!  -------------------------------------------------------------------------------------------
   subroutine Global2LocalQ_dev(mesh, nEqn, n, Q)
      implicit none
      type(HexMesh), intent(inout) :: mesh
      integer      , intent(in)    :: nEqn, n
      real(kind=RP), intent(in)    :: Q(n)
      call GlobalToElements(mesh, nEqn, n, Q, .FALSE.)
   end subroutine Global2LocalQ_dev
!
!  Elements' Qdot from a global vector
!  -----------------------------------
   subroutine Global2LocalQdot_dev(mesh, nEqn, n, Qdot)
      implicit none
      type(HexMesh), intent(inout) :: mesh
      integer      , intent(in)    :: nEqn, n
      real(kind=RP), intent(in)    :: Qdot(n)
      call GlobalToElements(mesh, nEqn, n, Qdot, .TRUE.)
   end subroutine Global2LocalQdot_dev
!
!//////////////////////////////////////////////////////////////////////////////////////////////////////
!
   subroutine ElementsToGlobal(mesh, nEqn, n, v, isQdot)
      implicit none
      type(HexMesh), intent(inout) :: mesh
      integer      , intent(in)    :: nEqn, n
      real(kind=RP), intent(inout) :: v(n)
      logical      , intent(in)    :: isQdot
      integer :: eID, i, j, k, eq, off, Nx, Ny, Nz

      call SetElementOffsets(mesh, nEqn, n)

      if (isQdot) then
         !$acc parallel loop gang present(mesh, elemOffset, v) private(off, Nx, Ny, Nz)
         do eID = 1, size(mesh % elements)
            off = elemOffset(eID)
            Nx  = mesh % elements(eID) % Nxyz(1)
            Ny  = mesh % elements(eID) % Nxyz(2)
            Nz  = mesh % elements(eID) % Nxyz(3)
            !$acc loop vector collapse(4)
            do k = 0, Nz ; do j = 0, Ny ; do i = 0, Nx ; do eq = 1, nEqn
               v(off + eq + nEqn*(i + (Nx+1)*(j + (Ny+1)*k))) = mesh % elements(eID) % storage % Qdot(eq,i,j,k)
            end do ; end do ; end do ; end do
         end do
      else
         !$acc parallel loop gang present(mesh, elemOffset, v) private(off, Nx, Ny, Nz)
         do eID = 1, size(mesh % elements)
            off = elemOffset(eID)
            Nx  = mesh % elements(eID) % Nxyz(1)
            Ny  = mesh % elements(eID) % Nxyz(2)
            Nz  = mesh % elements(eID) % Nxyz(3)
            !$acc loop vector collapse(4)
            do k = 0, Nz ; do j = 0, Ny ; do i = 0, Nx ; do eq = 1, nEqn
               v(off + eq + nEqn*(i + (Nx+1)*(j + (Ny+1)*k))) = mesh % elements(eID) % storage % Q(eq,i,j,k)
            end do ; end do ; end do ; end do
         end do
      end if
   end subroutine ElementsToGlobal

   subroutine GlobalToElements(mesh, nEqn, n, v, isQdot)
      implicit none
      type(HexMesh), intent(inout) :: mesh
      integer      , intent(in)    :: nEqn, n
      real(kind=RP), intent(in)    :: v(n)
      logical      , intent(in)    :: isQdot
      integer :: eID, i, j, k, eq, off, Nx, Ny, Nz

      call SetElementOffsets(mesh, nEqn, n)

      if (isQdot) then
         !$acc parallel loop gang present(mesh, elemOffset, v) private(off, Nx, Ny, Nz)
         do eID = 1, size(mesh % elements)
            off = elemOffset(eID)
            Nx  = mesh % elements(eID) % Nxyz(1)
            Ny  = mesh % elements(eID) % Nxyz(2)
            Nz  = mesh % elements(eID) % Nxyz(3)
            !$acc loop vector collapse(4)
            do k = 0, Nz ; do j = 0, Ny ; do i = 0, Nx ; do eq = 1, nEqn
               mesh % elements(eID) % storage % Qdot(eq,i,j,k) = v(off + eq + nEqn*(i + (Nx+1)*(j + (Ny+1)*k)))
            end do ; end do ; end do ; end do
         end do
      else
         !$acc parallel loop gang present(mesh, elemOffset, v) private(off, Nx, Ny, Nz)
         do eID = 1, size(mesh % elements)
            off = elemOffset(eID)
            Nx  = mesh % elements(eID) % Nxyz(1)
            Ny  = mesh % elements(eID) % Nxyz(2)
            Nz  = mesh % elements(eID) % Nxyz(3)
            !$acc loop vector collapse(4)
            do k = 0, Nz ; do j = 0, Ny ; do i = 0, Nx ; do eq = 1, nEqn
               mesh % elements(eID) % storage % Q(eq,i,j,k) = v(off + eq + nEqn*(i + (Nx+1)*(j + (Ny+1)*k)))
            end do ; end do ; end do ; end do
         end do
      end if
   end subroutine GlobalToElements

end module DeviceVectors
