subroutine calc_Ax(Ax,x)
use params
use vert_matrix, only: a, b, c, mu_t
use grid,        only: cos2_phi
use swap_halos
implicit none
real,    dimension(i_start:i_end, j_start:j_end, 0:N_levels+1)       :: Ax, x
real, dimension(i_start:i_end, j_start:j_end, N_levels) :: lap_H
integer                         :: i, j, k

! DEBUG: Input to calc_Ax
print*,'=== FORTRAN calc_Ax: Input ==='
print '(A,3(ES13.6,A))', '  x(1,1,0:3) = ', x(1,1,0), ', ', x(1,1,1), ', ', x(1,1,2)
print '(A,2(ES13.6))', '  x range: ', minval(x), maxval(x)
print*,''
call wrap(x, N_levels+2)

call laplace(x,lap_H)

! DEBUG: After laplace call
print*,'=== FORTRAN calc_Ax: After laplace ==='
print '(A,3(ES13.6,A))', '  lap_H(1,1,1:3) = ', lap_H(1,1,1), ', ', lap_H(1,1,2), ', ', lap_H(1,1,3)
print '(A,2(ES13.6))', '  lap_H range: ', minval(lap_H), maxval(lap_H)
print*,''
! Calculate Ax in the interior

!$OMP PARALLEL
!$OMP DO
do k = 1, N_levels
   do j = 1, N_phi
      do i = 1, N_lambda
         Ax(i,j,k) = alf_dt*lap_H(i,j,k)*b(k) + x(i,j,k)                       &
                       + a(k)*x(i,j,k-1) + c(k)*x(i,j,k+1)

         Ax(i,j,k) = Ax(i,j,k)*cos2_phi(j)
         enddo
      enddo
   enddo
!$OMP END DO NOWAIT

! Do boundaries

k = N_levels+1
!$OMP DO
do j = 1, N_phi
   do i = 1, N_lambda
      Ax(i,j,0) = x(i,j,0) + c(0)*x(i,j,1)
      Ax(i,j,k) = x(i,j,k) + a(k)*x(i,j,k-1) - mu_t*b(k)*x(i,j,0)

      Ax(i,j,0) = Ax(i,j,0)*cos2_phi(j)
      Ax(i,j,k) = Ax(i,j,k)*cos2_phi(j)
      enddo
   enddo
!$OMP END DO
!$OMP END PARALLEL

! DEBUG: Final result
print*,'=== FORTRAN calc_Ax: Final Result ==='
print '(A,3(ES13.6,A))', '  Ax(1,1,0:3) = ', Ax(1,1,0), ', ', Ax(1,1,1), ', ', Ax(1,1,2)
print '(A,2(ES13.6))', '  Ax range: ', minval(Ax), maxval(Ax)
print '(A,ES13.6)', '  alf_dt = ', alf_dt
print '(A,ES13.6)', '  b(1) = ', b(1)
print*,''

end subroutine calc_Ax

subroutine precon(Mx,x)
use params
use grid, only : sec2_phi
implicit none
real,    dimension(i_start:i_end, j_start:j_end, 0:N_levels+1)  :: Mx, x
real,    dimension(i_start:i_end, j_start:j_end, 0:N_levels+1)  :: Ax
integer                    :: i, j, k
integer                    :: it

! Initial solve of tridiagonal system with Mx = 0.0

call vert_solve(Mx, x)

!$OMP PARALLEL DO
do k = 0, N_levels+1
   do j = 1, N_phi
      do i = 1, N_lambda
         Mx(i,j,k) = Mx(i,j,k)*sec2_phi(j)
         enddo
      enddo
   enddo
!$OMP END PARALLEL DO

end subroutine precon
