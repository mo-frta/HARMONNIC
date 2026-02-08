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

! === DIAGNOSTIC: Input source terms ===
! Write to file for comparison with JAX
integer, save :: diag_unit = 99
logical, save :: diag_file_opened = .false.

if (.not. diag_file_opened) then
   open(unit=diag_unit, file='/tmp/fortran_diagnostics.txt', status='replace', action='write')
   write(diag_unit, '(A)') '======================================================================'
   write(diag_unit, '(A)') 'FORTRAN HARMONNIC Detailed Diagnostics'
   write(diag_unit, '(A)') '======================================================================'
   write(diag_unit, '(A)') ''
   write(diag_unit, '(A)') '======================================================================'
   write(diag_unit, '(A)') 'STEP 1: RHS SOURCE TERMS'
   write(diag_unit, '(A)') '======================================================================'
   write(diag_unit, '(A,ES25.15)') 'dt_factor = alf_dt = ', alf_dt
   write(diag_unit, '(A)') ''
   write(diag_unit, '(A)') 'Source terms at interior point (1,1) [Fortran indexing]:'
   write(diag_unit, '(A)') ''
   write(diag_unit, '(A)') 'R_u(1,1,k) for k=0 to 3:'
   write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 1, ': ', R_u_d(1,1,1)
   write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 2, ': ', R_u_d(1,1,2)
   write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 3, ': ', R_u_d(1,1,3)
   write(diag_unit, '(A)') ''
   write(diag_unit, '(A)') 'R_v(1,1,k) for k=0 to 3:'
   write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 1, ': ', R_v_d(1,1,1)
   write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 2, ': ', R_v_d(1,1,2)
   write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 3, ': ', R_v_d(1,1,3)
   write(diag_unit, '(A)') ''
   write(diag_unit, '(A)') 'R_t(1,1,k) for k=0 to 3:'
   write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 0, ': ', R_t_d(1,1,0)
   write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 1, ': ', R_t_d(1,1,1)
   write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 2, ': ', R_t_d(1,1,2)
   write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 3, ': ', R_t_d(1,1,3)
   write(diag_unit, '(A)') ''
   write(diag_unit, '(A)') 'R_L(1,1,k) for k=1 to 4:'
   write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 1, ': ', R_L_d(1,1,1)
   write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 2, ': ', R_L_d(1,1,2)
   write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 3, ': ', R_L_d(1,1,3)
   write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 4, ': ', R_L_d(1,1,4)
   write(diag_unit, '(A)') ''
   write(diag_unit, '(A)') 'Source term ranges:'
   write(diag_unit, '(A,ES25.15,A,ES25.15,A)') '  R_u range: [', minval(R_u_d), ', ', maxval(R_u_d), ']'
   write(diag_unit, '(A,ES25.15,A,ES25.15,A)') '  R_v range: [', minval(R_v_d), ', ', maxval(R_v_d), ']'
   write(diag_unit, '(A,ES25.15,A,ES25.15,A)') '  R_t range: [', minval(R_t_d), ', ', maxval(R_t_d), ']'
   write(diag_unit, '(A,ES25.15,A,ES25.15,A)') '  R_L range: [', minval(R_L_d), ', ', maxval(R_L_d), ']'
   write(diag_unit, '(A)') ''
   diag_file_opened = .true.
endif

print *, ''
print *, '=== CALC_SOLVER_RHS: Input source terms ==='
print *, 'R_t_d(1,1,0:3) = ', R_t_d(1,1,0), R_t_d(1,1,1), R_t_d(1,1,2), R_t_d(1,1,3)
print *, 'R_t_d range: [', minval(R_t_d), ',', maxval(R_t_d), ']'
print *, 'R_L_d(1,1,0:3) = ', R_L_d(1,1,1), R_L_d(1,1,2), R_L_d(1,1,3), R_L_d(1,1,4)
print *, 'R_L_d range: [', minval(R_L_d), ',', maxval(R_L_d), ']'
print *, 'R_u_d(1,1,1) = ', R_u_d(1,1,1), ' R_v_d(1,1,1) = ', R_v_d(1,1,1)
print *, ''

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

! === DIAGNOSTIC: After R_theta transformation ===
write(diag_unit, '(A)') '======================================================================'
write(diag_unit, '(A)') 'STEP 2: SOLVER RHS CALCULATION'
write(diag_unit, '(A)') '======================================================================'
write(diag_unit, '(A)') 'Transformed R_theta at (1,1,k):'
write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 0, ': ', R_t_d(1,1,0)
write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 1, ': ', R_t_d(1,1,1)
write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 2, ': ', R_t_d(1,1,2)
write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 3, ': ', R_t_d(1,1,3)
write(diag_unit, '(A)') ''
write(diag_unit, '(A,ES25.15,A,ES25.15,A)') 'R_theta range: [', minval(R_t_d), ', ', maxval(R_t_d), ']'
write(diag_unit, '(A)') ''

print *, '=== After R_theta transformation ==='
print *, 'R_theta(1,1,0:3) = ', R_t_d(1,1,0), R_t_d(1,1,1), R_t_d(1,1,2), R_t_d(1,1,3)
print *, 'R_theta range: [', minval(R_t_d), ',', maxval(R_t_d), ']'
print *, 'R_p(1,1,0) (surface BC) = ', R_p(1,1,0)
print *, 'R_p(1,1,k+1) (top BC) = ', R_p(1,1,k+1)
print *, 'mu_s = ', mu_s, ' mu_t = ', mu_t
print *, 'z_surf(1,1) = ', z_surf(1,1)
print *, ''

call wrap(R_u_d, R_v_d)
call div_u(R_u_d, R_v_d, R_t_d, R_div)

! === DIAGNOSTIC: After divergence ===
print *, '=== After divergence calculation ==='
print *, 'R_div(1,1,1:3) = ', R_div(1,1,1), R_div(1,1,2), R_div(1,1,3)
print *, 'R_div range: [', minval(R_div), ',', maxval(R_div), ']'
print *, ''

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

! === DIAGNOSTIC OUTPUT FOR COMPARISON ===
write(diag_unit, '(A)') 'Solver RHS at (1,1,k):'
write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 0, ': ', R_p(1,1,0)
write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 1, ': ', R_p(1,1,1)
write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 2, ': ', R_p(1,1,2)
write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 3, ': ', R_p(1,1,3)
write(diag_unit, '(A)') ''
write(diag_unit, '(A,ES25.15,A,ES25.15,A)') 'RHS range: [', minval(R_p), ', ', maxval(R_p), ']'
write(diag_unit, '(A)') ''

print *, '=== Interior R_p calculation ==='
print *, 'R_p(1,1,1) before scaling = ', R_div(1,1,1) - s*R_L_d(1,1,1)
print *, 'b(1) = ', b(1), ' cos2_phi(1) = ', cos2_phi(1)
print *, 'alf_dt = ', alf_dt, ' s = 1/alf_dt = ', s
print *, ''
print *, '=== FORTRAN SOLVER RHS ==='
print *, 'R_p shape: ', N_lambda, N_phi, N_levels+2
print *, 'R_p range: [', minval(R_p), ',', maxval(R_p), ']'
print *, 'R_p level k=10: [', minval(R_p(:,:,10)), ',', maxval(R_p(:,:,10)), ']'
print *, ''

end subroutine calc_solver_rhs
