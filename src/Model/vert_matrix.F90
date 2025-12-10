subroutine calc_matrix()
use vert_matrix
use grid
use reference_profs, only : mu_s, K_w
implicit none
real                           :: dz2
integer                        :: k


! These are the interior levels not effected by the boundaries

do k = 2, N_levels-1
   dz2  = 1.0/(h3_p(k)*deta*deta)

   a(k) = K_w(k-1)*dz2
   c(k) = K_w(k)*dz2
   b(k) = -( a(k) + c(k) )
   enddo

! Next to the lid

   k    = N_levels
   dz2  = 1.0/(h3_p(k)*deta*deta)
   a(k) = K_w(k-1)*dz2
   c(k) = 2.0*K_w(k)*dz2
   b(k) = -( a(k) + c(k) )

! Next to the surface

   k    = 1
   dz2  = 1.0/(h3_p(k)*deta*deta)

   a(k) = 2.0*K_w(k-1)*dz2
   c(k) = K_w(k)*dz2
   b(k) = -( a(k) + c(k) )

! Boundary conditions

! On the surface

   k    = 0
   dz2  = 2.0*K_w(k)/deta
   a(k) = 0.0
   c(k) = dz2
   b(k) = -dz2 - mu_s

! On the lid

   k = N_levels+1
   dz2  = 2.0*K_w(k-1)/deta
   c(k) = 0.0
   a(k) = -dz2
   b(k) = dz2

! Scale diagonal to unity

   do k = 0, N_levels+1
      b(k) = 1.0/b(k)
      a(k) = a(k)*b(k)
      c(k) = c(k)*b(k)
      enddo

! This is the term that links the lid to the surface

   l_Np1(0) = -mu_t * b(N_levels+1)

   call lu_dcmp()

end subroutine calc_matrix

subroutine lu_dcmp()
use vert_matrix
implicit none
integer                      :: k, j

d(0) = 1.0 !/b(0)
u(0) = c(0)*d(0)
do k = 1, N_levels
   l(k) = a(k)
   d(k) = 1.0/(1.0 - l(k)*u(k-1))
   u(k) = c(k)*d(k)
   enddo

do j = 1, N_levels-1
   l_Np1(j) = -l_Np1(j-1)*u(j-1)
   enddo
l_Np1(N_levels)   = a(N_levels+1) - l_Np1(N_levels-1)*u(N_levels-1)
l_Np1(N_levels+1) = 1.0 - l_Np1(N_levels)*u(N_levels)

! rescale to make last diagonal value 1

dg    = 1.0/L_np1(N_levels+1)
l_Np1 = l_Np1*dg

end subroutine lu_dcmp


subroutine vert_solve(x, r)
use vert_matrix
use params, only: i_start, i_end, j_start, j_end, N_levels
implicit none

real,   dimension(i_start:i_end, j_start:j_end, 0:N_levels+1)    :: x, r
integer                                  :: i, j, k, kk
integer                                  :: lid

! Invert L

! Surface and rescal lid (so diagonal is 1 there)


kk = N_levels + 1

!$OMP PARALLEL
!$OMP DO
do j = 1, N_phi
   do i = 1, N_lambda
      x(i,j,0)  = d(0)*r(i,j,0)
      x(i,j,kk) = r(i,j,kk)*dg
      enddo
   enddo
!$OMP END DO

! Interior

do k = 1, N_levels
!$OMP DO
   do j = 1, N_phi
      do i = 1, N_lambda
         x(i,j,k) = d(k)*(r(i,j,k) - l(k)*x(i,j,k-1))
         enddo
      enddo
!$OMP END DO
   enddo

! Invert at Lid

do k = 0, N_levels
!$OMP DO
   do j = 1, N_phi
      do i = 1, N_lambda
         x(i,j,kk) = x(i,j,kk) - l_Np1(k)*x(i,j,k)
         enddo
      enddo
!$OMP END DO
   enddo

! Now inver U

do k = N_levels, 0, -1
!$OMP DO
   do j = 1, N_phi
      do i = 1, N_lambda
         x(i,j,k) = x(i,j,k) - u(k)*x(i,j,k+1)
         enddo
      enddo
!$OMP END DO
   enddo
!$OMP END PARALLEL

end subroutine vert_solve
