#include "Includes.h"
#define USER_DEFINED_INITIAL_CONDITION
#include "ProblemFileDefaults.h"

#if defined(NAVIERSTOKES)
         subroutine userdefinedinitialcondition(mesh, thermodynamics_, &
                                                      dimensionless_, &
                                                          refvalues_  )
!
!           ------------------------------------------------
!           called to set the initial condition for the flow
!              - by default it sets an uniform initial
!                 condition.
!           ------------------------------------------------
!
            use smconstants
            use physicsstorage
            use hexmeshclass
            implicit none
            class(hexmesh)                      :: mesh
            type(thermodynamics_t), intent(in)  :: thermodynamics_
            type(dimensionless_t),  intent(in)  :: dimensionless_
            type(refvalues_t),      intent(in)  :: refvalues_
!
!           ---------------
!           local variables
!           ---------------
!
            integer        :: eid, i, j, k
            real(kind=rp)  :: qq, u, v, w, p
            real(kind=rp)  :: q(n_eqn), phi, theta
            associate ( gammam2 => dimensionless_ % gammam2, &
                        gamma => thermodynamics_ % gamma )
            theta = refvalues_ % aoatheta*(pi/180.0_rp)
            phi   = refvalues_ % aoaphi*(pi/180.0_rp)

            do eid = 1, mesh % no_of_elements
               associate( nx => mesh % elements(eid) % nxyz(1), &
                          ny => mesh % elements(eid) % nxyz(2), &
                          nz => mesh % elements(eid) % nxyz(3) )
               do k = 0, nz;  do j = 0, ny;  do i = 0, nx
                  qq = 1.0_rp
                  u  = qq*cos(theta)*cos(phi)
                  v  = qq*sin(theta)*cos(phi)
                  w  = qq*sin(phi)

                  q(1) = 1.0_rp
                  p    = 1.0_rp/(gammam2)
                  q(2) = q(1)*u
                  q(3) = q(1)*v
                  q(4) = q(1)*w
                  q(5) = p/(gamma - 1._rp) + 0.5_rp*q(1)*(u**2 + v**2 + w**2)

                  mesh % elements(eid) % storage % q(:,i,j,k) = q
               end do;        end do;        end do
               end associate
            end do

            end associate

         end subroutine userdefinedinitialcondition
#elif defined(CAHNHILLIARD)
         subroutine userdefinedinitialcondition(mesh, thermodynamics_, &
                                                      dimensionless_, &
                                                          refvalues_  )
!
!           **************************************************************
!                 This function specifies the initial condition for a
!              spinodal decomposition.
!           **************************************************************
!
            use smconstants
            use physicsstorage
            use hexmeshclass
            implicit none
            class(hexmesh)                      :: mesh
            type(thermodynamics_t), intent(in)  :: thermodynamics_
            type(dimensionless_t),  intent(in)  :: dimensionless_
            type(refvalues_t),      intent(in)  :: refvalues_
!
!           ---------------
!           Local variables
!           ---------------
!
            integer        :: eid, i, j, k
            real(kind=rp)  :: qq, u, v, w, p
            real(kind=rp)  :: q(n_eqn), phi, theta

            call random_seed()

            do eid = 1, mesh % no_of_elements
               associate(e => mesh % elements(eID) % storage)
               call random_number(e % c)
               e % c = 2.0_RP * (e % c - 0.5_RP)
               e % Q(1,:,:,:) = e % c
               end associate
            end do

         end subroutine userdefinedinitialcondition
#endif

!

