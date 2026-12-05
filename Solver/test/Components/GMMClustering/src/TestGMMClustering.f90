!
!  Unit test of the GMM fit of the GMM shock sensor (Solver/src/libs/ml/Clustering.f90).
!
!  Two well-separated blobs: A, tight, near the origin (9000 points), and B, wide, far from it
!  (1000 points), fitted with two clusters from initial centroids in the wrong order (B first).
!  After the fit, the clusters are sorted by the distance of their centroid to the origin, so
!  every point of A must be in cluster 1 and every point of B in cluster 2. Checks:
!
!  1. Without cluster adaptation. Fails if the sort moves the centroids but not the weights and
!     covariances, which GMM_predict reads by the same index.
!  2. With cluster adaptation, which deletes clusters whose centroids are closer than mudiff in
!     every feature. B's cluster starts above A's in both features, far from it: both must
!     survive. Fails if the overlap test compares signed differences.
!  3. With cluster adaptation and two identical initial centroids: they overlap, and one of them
!     must be deleted.
!
program TestGMMClustering
   use SMConstants,      only: RP
   use MPI_Process_Info, only: MPI_Process
   use Clustering,       only: GMM_t, clustering_set_seed
   implicit none

   integer, parameter :: nA = 9000, nB = 1000, n = nA + nB
   real(RP)           :: x(2, n), c0(2, 2)
   integer            :: seed, nfail
   type(GMM_t)        :: gmm1, gmm2, gmm3

   call MPI_Process % Init

   seed = 12345
   call clustering_set_seed(seed)
   call blobs(x)
   nfail = 0

   c0(:,1) = [0.6_RP, 0.6_RP]
   c0(:,2) = [0.05_RP, 0.05_RP]

   call gmm1 % init(2, 2)
   call gmm1 % fit(x, adapt=.false.)   ! fit accepts centroids only once it has clusters
   call gmm1 % fit(x, centroids=c0, reset=.true., adapt=.false.)
   call check_assignment(gmm1, "1. sort, no adaptation")

   call gmm2 % init(2, 2)
   call gmm2 % fit(x, adapt=.false.)   ! fit accepts centroids only once it has clusters
   call gmm2 % fit(x, centroids=c0, reset=.true., adapt=.true.)
   call check_assignment(gmm2, "2. adaptation, separate clusters")

   c0(:,1) = [0.3_RP, 0.3_RP]
   c0(:,2) = [0.3_RP, 0.3_RP]
   call gmm3 % init(2, 2)
   call gmm3 % fit(x, adapt=.false.)   ! fit accepts centroids only once it has clusters
   call gmm3 % fit(x, centroids=c0, reset=.true., adapt=.true.)
   if (gmm3 % nclusters /= 1) then
      print "(A,I0)", "   FAILED [3. adaptation, overlapping clusters] clusters left: ", gmm3 % nclusters
      nfail = nfail + 1
   end if

   call MPI_Process % Close

   if (nfail > 0) then
      print "(A,I0,A)", "TestGMMClustering: FAILED (", nfail, " checks)"
      error stop 1
   end if
   print "(A)", "TestGMMClustering: Passed"

contains

   subroutine check_assignment(gmm, caseName)
      type(GMM_t),      intent(inout) :: gmm
      character(len=*), intent(in)    :: caseName
      integer :: i, cntA(2), cntB(2)

      if (gmm % nclusters /= 2) then
         print "(A,A,A,I0)", "   FAILED [", caseName, "] clusters left: ", gmm % nclusters
         nfail = nfail + 1
         return
      end if

      call gmm % predict(x)
      cntA = 0
      cntB = 0
      do i = 1, n
         if (i <= nA) then
            cntA(maxloc(gmm % prob(i,1:2), dim=1)) = cntA(maxloc(gmm % prob(i,1:2), dim=1)) + 1
         else
            cntB(maxloc(gmm % prob(i,1:2), dim=1)) = cntB(maxloc(gmm % prob(i,1:2), dim=1)) + 1
         end if
      end do

      if (cntA(1) /= nA .or. cntB(2) /= nB) then
         print "(A,A,A,4(I0,A))", "   FAILED [", caseName, "] A in clusters 1/2: ", cntA(1), "/", cntA(2), &
                                  ", B in clusters 1/2: ", cntB(1), "/", cntB(2), " (expected all A in 1, all B in 2)"
         nfail = nfail + 1
      end if
   end subroutine check_assignment
!
!  Deterministic points: Park-Miller minimal standard generator, independent of the one under test
!
   subroutine blobs(y)
      real(RP), intent(out) :: y(:,:)
      integer, parameter :: a = 16807, m = 2147483647, q = 127773, r = 2836
      integer :: s, hi, lo, i, j

      s = 777
      do j = 1, size(y, 2)
         do i = 1, size(y, 1)
            hi = s / q
            lo = mod(s, q)
            s  = a * lo - r * hi
            if (s <= 0) s = s + m
            y(i,j) = real(s, RP) / real(m, RP)
         end do
      end do

      y(:,1:nA)  = 0.05_RP + 0.01_RP * (y(:,1:nA)  - 0.5_RP)
      y(:,nA+1:) = 0.6_RP  + 0.6_RP  * (y(:,nA+1:) - 0.5_RP)
   end subroutine blobs

end program TestGMMClustering
