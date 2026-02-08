subroutine solver(it)
use grid
use primary_fields,  only : u,v, P, Temp, log_ps, etadot
use sources
use vert_matrix, only: a,b,c, mu_t
use wallclock_timer
use timestep_control, only: global_timestep

implicit none
integer :: i, j, k, it
integer, save :: diag_unit = 99
logical, save :: diag_file_opened = .false.

if( use_timer ) call timer("solver")

! DEBUG: Print inputs to solver on first call
if (it == 1) then
   print*,"========================================================"
   print*,"SOLVER_DEBUG: Timestep",global_timestep," Inputs to solver (iteration ",it,")"
   print*,"========================================================"
   print*,"Before calc_solver_rhs - source terms at (1,1,1):"
   print*,"  R_u_d(1,1,1) =",R_u_d(1,1,1)
   print*,"  R_v_d(1,1,1) =",R_v_d(1,1,1)
   print*,"  R_t_d(1,1,1) =",R_t_d(1,1,1)
   print*,"  R_L_d(1,1,1) =",R_L_d(1,1,1)
   print*,"Source term ranges:"
   print*,"  R_u_d: [",minval(R_u_d),",",maxval(R_u_d),"]"
   print*,"  R_v_d: [",minval(R_v_d),",",maxval(R_v_d),"]"
   print*,"  R_t_d: [",minval(R_t_d),",",maxval(R_t_d),"]"
   print*,"  R_L_d: [",minval(R_L_d),",",maxval(R_L_d),"]"
   print*,"Current Exner P at (1,1,1) =",P(1,1,1)
   print*,"P range: [",minval(P),",",maxval(P),"]"
   print*,"--------------------------------------------------------"
endif

call fix_poles(R_t_d, N_levels+1)
call fix_poles(P, N_levels+2)

call fix_poles(R_v_d, N_levels)
call fix_poles(R_u_d, N_levels)

call fix_poles(R_L_d, N_levels)

if (it == 1) then
   print*,"Calling calc_solver_rhs..."
endif
call calc_solver_rhs()

if (it == 1) then
   print*,"After calc_solver_rhs - R_p at (1,1,0:3):"
   print*,"  R_p(1,1,0:3) =",R_p(1,1,0:3)
   print*,"R_p range: [",minval(R_p),",",maxval(R_p),"]"
   print*,"--------------------------------------------------------"
   print*,"Calling bicgstab with P and R_p..."
endif
call bicgstab(P, R_p)

if (it == 1) then
   ! Write solver output to diagnostic file
   write(diag_unit, '(A)') '======================================================================'
   write(diag_unit, '(A)') 'STEP 3: HELMHOLTZ SOLVER'
   write(diag_unit, '(A)') '======================================================================'
   write(diag_unit, '(A)') 'Solver output (phi) at (1,1,k):'
   write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 0, ': ', P(1,1,0)
   write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 1, ': ', P(1,1,1)
   write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 2, ': ', P(1,1,2)
   write(diag_unit, '(A,I0,A,ES25.15)') '  k=', 3, ': ', P(1,1,3)
   write(diag_unit, '(A)') ''
   write(diag_unit, '(A,ES25.15,A,ES25.15,A)') 'phi range: [', minval(P), ', ', maxval(P), ']'
   write(diag_unit, '(A)') ''
   write(diag_unit, '(A)') '======================================================================'
   write(diag_unit, '(A)') 'DIAGNOSTIC SUMMARY'
   write(diag_unit, '(A)') '======================================================================'
   write(diag_unit, '(A)') 'Source terms computed successfully'
   write(diag_unit, '(A)') 'Solver RHS computed successfully'
   write(diag_unit, '(A)') 'Helmholtz equation solved successfully'
   write(diag_unit, '(A)') ''
   write(diag_unit, '(A)') 'All diagnostics saved for comparison with JAX'
   write(diag_unit, '(A)') '======================================================================'
   close(diag_unit)
   
   print*,"After bicgstab - Updated P at (1,1,0:3):"
   print*,"  P(1,1,0:3) =",P(1,1,0:3)
   print*,"P range: [",minval(P),",",maxval(P),"]"
   print*,"--------------------------------------------------------"
   print*,"Calling update_fields..."
endif

call update_fields()

if (it == 1) then
   print*,""
   print*,"=== UPDATED STATE: Full vertical column at (1,1) ==="
   print*,"k    : u(1,1,k)      v(1,1,k)      Temp(1,1,k)"
   print*,"--------------------------------------------------"
   do k = 1, N_levels
      print '(I2,A,ES16.10,A,ES16.10,A,ES16.10)', &
           k, '   : ', u(1,1,k), '  ', v(1,1,k), '  ', Temp(1,1,k)
   end do
   print*,"--------------------------------------------------"
   print '(A,ES16.10)', "log_ps(1,1) = ", log_ps(1,1)
   print*,""
endif

call fix_poles(Temp, N_levels+1)
call fix_poles(etadot, N_levels+1)
call fix_poles(log_ps, 1)
call fix_poles(P, N_levels+2)

if( use_timer ) call timer("solver")

end subroutine solver
