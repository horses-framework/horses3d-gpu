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
!  4. With too few EM iterations, so that the fit falls back to k-means, which also sorts the
!     centroids: the near cluster must keep A's weight and covariance (larger weight, smaller
!     determinant). Fails if the fallback moves the centroids but not the other parameters.
!  5. Three blobs, A, B and C, at increasing distances, from initial centroids in the order B, C, A,
!     so that the sort is a 3-cycle (with two clusters it is a swap, its own inverse). Every point
!     of A, B and C must be in clusters 1, 2 and 3. Fails if the parameters are moved by the
!     inverse of the sort's map. The points span [0, 100]: the initial covariances (the identity)
!     are then narrow next to the distances between the blobs, and EM keeps each cluster on the
!     blob it starts from. In [0, 1], EM reorders the clusters by itself and the sort is a swap.
!  6. As 5, with too few EM iterations, so that the fit falls back to k-means: each centroid must
!     keep its blob's weight and covariance. Fails if the k-means map is applied inverted.
!  7. The sort of sort_clusters (BubblesortWithFriend) on distances below 1 in decreasing order,
!     as in the sensor, whose features are rescaled to [0, 1]. Fails if the keys are swapped
!     through an integer, which truncates them to 0 or 1.
!
program TestGMMClustering
   use SMConstants,      only: RP
   use MPI_Process_Info, only: MPI_Process
   use Clustering,       only: GMM_t, clustering_set_seed
   use Utilities,        only: BubblesortWithFriend
   implicit none

   integer, parameter :: nA = 9000, nB = 1000, n = nA + nB
   integer, parameter :: n3(3) = [6000, 2000, 2000]
   real(RP)           :: x(2, n), c0(2, 2)
   real(RP)           :: x3(2, sum(n3)), c3(2, 3)
   real(RP)           :: keys(4)
   integer            :: seed, nfail, idx(4)
   type(GMM_t)        :: gmm1, gmm2, gmm3, gmm4, gmm5, gmm6

   call MPI_Process % Init

   seed = 12345
   call clustering_set_seed(seed)
   call blobs(x)
   call blobs3(x3)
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

   c0(:,1) = [0.6_RP, 0.6_RP]
   c0(:,2) = [0.05_RP, 0.05_RP]
   call gmm4 % init(2, 2, maxiters=4)
   call gmm4 % fit(x, adapt=.false.)   ! fit accepts centroids only once it has clusters
   call gmm4 % fit(x, centroids=c0, reset=.true., adapt=.false.)
   if (.not. gmm4 % with_kmeans) then
      print "(A)", "   FAILED [4. k-means fallback] the fit converged: lower maxiters"
      nfail = nfail + 1
   elseif (gmm4 % nclusters /= 2) then
      print "(A,I0)", "   FAILED [4. k-means fallback] clusters left: ", gmm4 % nclusters
      nfail = nfail + 1
   elseif (.not. (gmm4 % g % mu(1,1) < gmm4 % g % mu(1,2) .and. &
                  gmm4 % g % logtau(1) > gmm4 % g % logtau(2) .and. &
                  gmm4 % g % logdet(1) < gmm4 % g % logdet(2))) then
      print "(A,6ES11.3)", "   FAILED [4. k-means fallback] mu(1,:), logtau, logdet: ", &
                           gmm4 % g % mu(1,1:2), gmm4 % g % logtau(1:2), gmm4 % g % logdet(1:2)
      nfail = nfail + 1
   end if

   c3(:,1) = [40.0_RP, 40.0_RP]
   c3(:,2) = [80.0_RP, 80.0_RP]
   c3(:,3) = [ 5.0_RP,  5.0_RP]
   call gmm5 % init(2, 3)
   call gmm5 % fit(x3, adapt=.false.)   ! fit accepts centroids only once it has clusters
   call gmm5 % fit(x3, centroids=c3, reset=.true., adapt=.false.)
   call check_assignment3(gmm5)

   call gmm6 % init(2, 3, maxiters=2)
   call gmm6 % fit(x3, adapt=.false.)   ! fit accepts centroids only once it has clusters
   call gmm6 % fit(x3, centroids=c3, reset=.true., adapt=.false.)
   if (.not. gmm6 % with_kmeans) then
      print "(A)", "   FAILED [6. k-means fallback, three clusters] the fit converged: lower maxiters"
      nfail = nfail + 1
   elseif (gmm6 % nclusters /= 3) then
      print "(A,I0)", "   FAILED [6. k-means fallback, three clusters] clusters left: ", gmm6 % nclusters
      nfail = nfail + 1
   elseif (.not. (gmm6 % g % mu(1,1) < gmm6 % g % mu(1,2) .and. gmm6 % g % mu(1,2) < gmm6 % g % mu(1,3) .and. &
                  gmm6 % g % logtau(1) > maxval(gmm6 % g % logtau(2:3)) .and. &
                  gmm6 % g % logdet(1) < gmm6 % g % logdet(3) .and. gmm6 % g % logdet(3) < gmm6 % g % logdet(2))) then
      print "(A,9ES11.3)", "   FAILED [6. k-means fallback, three clusters] mu(1,:), logtau, logdet: ", &
                           gmm6 % g % mu(1,1:3), gmm6 % g % logtau(1:3), gmm6 % g % logdet(1:3)
      nfail = nfail + 1
   end if

   keys = [0.7220_RP, 0.6408_RP, 0.5742_RP, 0.4970_RP]
   idx  = [1, 2, 3, 4]
   call BubblesortWithFriend(keys, idx)
   if (any(idx /= [4, 3, 2, 1]) .or. any(keys /= [0.4970_RP, 0.5742_RP, 0.6408_RP, 0.7220_RP])) then
      print "(A,4I2,A,4F8.4)", "   FAILED [7. sort of the distances] order:", idx, ", keys:", keys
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

   subroutine check_assignment3(gmm)
      type(GMM_t), intent(inout) :: gmm
      integer :: i, blob, cnt(3,3)

      if (gmm % nclusters /= 3 .or. gmm % with_kmeans) then
         print "(A,I0,A,L1)", "   FAILED [5. three clusters] clusters left: ", gmm % nclusters, &
                              ", k-means fallback: ", gmm % with_kmeans
         nfail = nfail + 1
         return
      end if

      call gmm % predict(x3)
      cnt = 0
      do i = 1, size(x3, 2)
         blob = merge(1, merge(2, 3, i <= n3(1) + n3(2)), i <= n3(1))
         cnt(blob, maxloc(gmm % prob(i,1:3), dim=1)) = cnt(blob, maxloc(gmm % prob(i,1:3), dim=1)) + 1
      end do

      if (any([(cnt(i,i) /= n3(i), i = 1, 3)])) then
         print "(A,9(I0,1X),A)", "   FAILED [5. three clusters] points of A, B, C in clusters 1-3: ", &
                                 transpose(cnt), "(expected A in 1, B in 2, C in 3)"
         nfail = nfail + 1
      end if
   end subroutine check_assignment3
!
!  Deterministic points: Park-Miller minimal standard generator, independent of the one under test
!
   subroutine blobs(y)
      real(RP), intent(out) :: y(:,:)
      integer :: s

      s = 777
      call uniform(y, s)
      y(:,1:nA)  = 0.05_RP + 0.01_RP * (y(:,1:nA)  - 0.5_RP)
      y(:,nA+1:) = 0.6_RP  + 0.6_RP  * (y(:,nA+1:) - 0.5_RP)
   end subroutine blobs

   subroutine blobs3(y)
      real(RP), intent(out) :: y(:,:)
      integer :: s, i1, i2

      s = 4242
      call uniform(y, s)
      i1 = n3(1)
      i2 = n3(1) + n3(2)
      y(:,1:i1)    =  5.0_RP +  1.0_RP * (y(:,1:i1)    - 0.5_RP)
      y(:,i1+1:i2) = 40.0_RP + 10.0_RP * (y(:,i1+1:i2) - 0.5_RP)
      y(:,i2+1:)   = 80.0_RP +  5.0_RP * (y(:,i2+1:)   - 0.5_RP)
   end subroutine blobs3

   subroutine uniform(y, s)
      real(RP), intent(out)   :: y(:,:)
      integer,  intent(inout) :: s
      integer, parameter :: a = 16807, m = 2147483647, q = 127773, r = 2836
      integer :: hi, lo, i, j

      do j = 1, size(y, 2)
         do i = 1, size(y, 1)
            hi = s / q
            lo = mod(s, q)
            s  = a * lo - r * hi
            if (s <= 0) s = s + m
            y(i,j) = real(s, RP) / real(m, RP)
         end do
      end do
   end subroutine uniform

end program TestGMMClustering
