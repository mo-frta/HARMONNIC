program model_cntrl
use module_control
use module_array_def
use module_solver_config
use neural_network
use physical_constants
use non_dim_scalings
use idealised
use time_constants
use params
use timestep_control
use swap_halos
use grid_options
use grid
use reference_profs
use damping
use solver_params
use vert_matrix
use primary_fields
use depart_pnts
use sources
use phys_forcing
use Held_Suarez
use nc_files
use diagnostics
use nn_mod
use wallclock_timer
implicit none

if( use_timer ) call timer("Full Model")

call initialise_model()

! Write initial conditions to NetCDF for comparison with Python
! --- DISABLED FOR DEBUGGING --- 
! call write_nc_dump("fortran_initial.nc")

! DEBUG: Print initial conditions after initialization
! (Note: detailed field diagnostics are in first step_model call)

if( nn_training ) then
      call train_model()
   else
      call model()
   endif

if( use_timer ) call timer("Full Model")
call output_timer()

end program model_cntrl

subroutine model
use module_control
use idealised, only : initial_opt, held_suarez_sim
use held_suarez
use nc_files
use diagnostics
use timestep_control
use wallclock_timer
implicit none
integer                  :: i, j, k, kk, step
integer                  :: total_steps
integer                  :: out_loop
integer                  :: cnt
integer                  :: day_count
integer                  :: file_count
! initialise diagnostic 
real,  dimension(i_start:i_end, j_start:j_end)  :: diag

if( use_timer ) call timer("Full Model")

day_count = 0
file_count = 0

total_steps  = 0

do step = 1, number_calls
   print*,"Step ",step
   if( use_slow_physics) call slow_phys_forcing()

   ! Update global timestep counter for diagnostics
   global_timestep = total_steps + 1
   
   call step_model()
   total_steps = total_steps + call_to_physics

   if( mod(step, steps_per_day) == 0 ) then
      day_count = day_count + 1
      call stability_check()
      endif

   if( total_steps >= start_output ) then
      if( mod(total_steps-start_output, output_frequency) == 0 ) then
         file_count = file_count + 1
         call out_diags("diags", file_count)
         endif
      endif

   if( step > steps_per_day*400 .and. initial_opt == held_suarez_sim ) then
      call collect_hs_diags()
      endif
   enddo

if( use_timer ) call timer("Model")

call write_nc_dump(RESTART_FILE)

if( initial_opt == held_suarez_sim ) call out_hs_diags("HS_diags.nc")


end subroutine model
