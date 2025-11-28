subroutine solver(it)
use grid
use primary_fields,  only : u,v, P, Temp, log_ps, etadot
use sources
use vert_matrix, only: a,b,c, mu_t
use wallclock_timer

implicit none
integer :: i, j, k, it

if( use_timer ) call timer("solver")

call fix_poles(R_t_d, N_levels+1)
call fix_poles(P, N_levels+2)

call fix_poles(R_v_d, N_levels)
call fix_poles(R_u_d, N_levels)

call fix_poles(R_L_d, N_levels)
call calc_solver_rhs()

call LIN_SOLVER(P, R_p)

call update_fields()

call fix_poles(Temp, N_levels+1)
call fix_poles(etadot, N_levels+1)
call fix_poles(log_ps, 1)
call fix_poles(P, N_levels+2)

if( use_timer ) call timer("solver")

end subroutine solver
