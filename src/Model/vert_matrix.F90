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
   
   print *, '=== FORTRAN B COEFFICIENT COMPUTATION FOR k=N_levels (k=10) ==='
   print *, 'Step 1: Compute dz2'
   print *, '  h3_p(N_levels-1) =', h3_p(N_levels-1), ' h3_p(N_levels) =', h3_p(N_levels)
   print *, '  deta =', deta
   print *, '  dz2 = 1/(h3_p(N_levels)*deta*deta) =', dz2
   print *, 'Step 2: Compute a(N_levels) and c(N_levels)'
   print *, '  K_w(N_levels-1) =', K_w(N_levels-1), ' K_w(N_levels) =', K_w(N_levels)
   print *, '  a(N_levels) = K_w(N_levels-1) * dz2 =', K_w(N_levels-1)*dz2
   print *, '  c(N_levels) = 2.0 * K_w(N_levels) * dz2 =', 2.0*K_w(N_levels)*dz2
   
   a(k) = K_w(k-1)*dz2
   c(k) = 2.0*K_w(k)*dz2
   b(k) = -( a(k) + c(k) )
   
   print *, 'Step 3: Compute b(N_levels) before scaling'
   print *, '  b(N_levels) = -(a(N_levels) + c(N_levels)) =', b(N_levels)
   print *, ''

! Next to the surface

   k    = 1
   dz2  = 1.0/(h3_p(k)*deta*deta)

   print *, '=== FORTRAN B COEFFICIENT COMPUTATION FOR k=1 ==='
   print *, 'Step 1: Compute dz2'
   print *, '  h3_p(0) =', h3_p(0), ' h3_p(1) =', h3_p(1), ' h3_p(2) =', h3_p(2)
   print *, '  deta =', deta
   print *, '  dz2 = 1/(h3_p(1)*deta*deta) =', dz2
   print *, 'Step 2: Compute a(1) and c(1)'
   print *, '  K_w(0) =', K_w(0), ' K_w(1) =', K_w(1)
   print *, '  a(1) = 2.0 * K_w(0) * dz2 =', 2.0*K_w(0)*dz2
   print *, '  c(1) = K_w(1) * dz2 =', K_w(1)*dz2
   
   a(k) = 2.0*K_w(k-1)*dz2
   c(k) = K_w(k)*dz2
   b(k) = -( a(k) + c(k) )
   
   print *, 'Step 3: Compute b(1) before scaling'
   print *, '  b(1) = -(a(1) + c(1)) = -(', a(1), '+', c(1), ') =', b(1)
   print *, ''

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

   print *, 'Step 4: Scale b to unity (b = 1/b)'
   print *, '  b(1) before scaling =', b(1)
   print *, '  b(N_levels) before scaling =', b(N_levels)
   
   do k = 0, N_levels+1
      b(k) = 1.0/b(k)
      a(k) = a(k)*b(k)
      c(k) = c(k)*b(k)
      enddo
   
   print *, '  b(1) after scaling = 1/b(1) =', b(1)
   print *, '  b(N_levels) after scaling = 1/b(N_levels) =', b(N_levels)
   print *, ''
   
   ! Print all final a, b, c coefficients
   print *, '=== FORTRAN: FINAL A, B, C COEFFICIENTS (after scaling) ==='
   print *, 'k,    a(k),       b(k),       c(k)'
   do k = 0, N_levels+1
      print '(I2,3ES13.5)', k, a(k), b(k), c(k)
   enddo
   print *, ''
   
   print *, '=== FORTRAN: h3_p and K_w arrays ==='
   print *, 'k,    h3_p(k),    K_w(k)'
   do k = 1, N_levels
      print '(I2,2ES13.5)', k, h3_p(k), K_w(k-1)
   enddo
   print *, 'K_w(N_levels) =', K_w(N_levels)
   print *, 'mu_s =', mu_s
   print *, ''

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
