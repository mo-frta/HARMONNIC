subroutine calc_solver_rhs()
use params
use physical_constants, only : kappa, g
use reference_profs,    only : gma_str, T_ref, mu_s, mu_t
use grid,               only : z_surf, h3_w, cos2_phi
use vert_matrix,        only : b
use sources
use swap_halos
implicit none
integer                            :: i, j, k
real                               :: s, t
real, dimension(i_start:i_end, j_start:j_end, N_levels)    :: R_div

! Modify R_t_d to be R_theta

!$OMP PARALLEL
!$OMP DO PRIVATE(s,t)
do k = 1, N_levels-1
   s = 0.5*kappa*T_ref(k)
   t = h3_w(k)/gma_str(k)
   do j = 1, N_phi
      do i = 1, N_lambda
         R_t_d(i,j,k) = R_t_d(i,j,k) - s*(R_L_d(i,j,k+1) + R_L_d(i,j,k))
                  
         R_t_d(i,j,k) = t*R_t_d(i,j,k)
         enddo
      enddo
   enddo
!$OMP END DO NOWAIT

s = kappa*T_ref(0)
t = kappa*T_ref(N_levels)
k = N_levels
!$OMP DO
do j = 1, N_phi
   do i = 1, N_lambda

      R_t_d(i,j,0) = R_t_d(i,j,0) - s*R_L_d(i,j,1)
      R_t_d(i,j,k) = R_t_d(i,j,k) - t*R_L_d(i,j,k)

      R_t_d(i,j,0) = h3_w(0)*R_t_d(i,j,0)/gma_str(0)
      R_t_d(i,j,k) = h3_w(k)*R_t_d(i,j,k)/gma_str(k)

! These are the boundary conditions for the Poisson equation

      R_p(i,j,0)   = R_t_d(i,j,0) - mu_s*z_surf(i,j)
      R_p(i,j,0)   = R_p(i,j,0) * b(0) * cos2_phi(j)
      R_p(i,j,k+1) = R_t_d(i,j,k) - mu_t*z_surf(i,j)
      R_p(i,j,k+1) = R_p(i,j,k+1) * b(k+1) * cos2_phi(j)
      enddo
   enddo
!$OMP ENDDO
!$OMP END PARALLEL

call wrap(R_u_d, R_v_d)
call div_u(R_u_d, R_v_d, R_t_d, R_div)

s   = 1.0/(alf_dt)
!$OMP PARALLEL DO
do k = 1, N_levels
   do j = 1, N_phi
      do i = 1, N_lambda
         R_p(i,j,k) = R_div(i,j,k) - s*R_L_d(i,j,k)
         R_p(i,j,k) = R_p(i,j,k) * b(k) * cos2_phi(j)
         enddo
      enddo
   enddo
!$OMP END PARALLEL DO

end subroutine calc_solver_rhs
