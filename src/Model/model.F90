#include "control.h"
#include "array_def.h"
#include "solver_params.h"
#include "files.h"
#include "check_opts.h"

#include "decima_core.f90"

#include "phys_consts.F90"
#include "nondim.F90"

#include "params.F90"
#include "timestep_cntrl.F90"
#include "wrap.F90"

#include "grid_functions.F90"
#include "grid.F90"
#include "ref_params.F90"
#include "damping.F90"

#include "solver_mods.F90"

#include "fields.F90"
#include "held_suarz.F90"
#include "nc_files.F90"
#include "diagnostics.F90"

#include "nn_module.F90"

#include "timer.F90"

program model_cntrl
use nn_mod
use wallclock_timer
implicit none

if( use_timer ) call timer("Full Model")

call initialise_model()

if( nn_training ) then
      call train_model()
   else
      call model()
   endif

if( use_timer ) call timer("Full Model")
call output_timer()

end program model_cntrl

subroutine model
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
real,  dimension(HDIMS)  :: diag

if( use_timer ) call timer("Model")

day_count = 0
file_count = 0

total_steps  = 0

do step = 1, number_calls
   print*,"Step ",step
   if( use_slow_physics) call slow_phys_forcing()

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

#include "initialise.F90"
#include "model_step.F90"
#include "nn_training.F90"

#include "idealised.F90"

#include "calc_etadot_p.F90"
#include "ref_prof.F90"
#include "vert_matrix.F90"

#include "dpnts.F90"
#include "interpolation.F90"
#include "sl_advection.F90"

#include "sources.F90"
#include "forcing.F90"

#include "set_geopot.F90"
#include "press_grad.F90"
#include "divergence.F90"

#include "solver_rhs.F90"
#include "update_fields.F90"
#include "solver.F90"

#include "linear_solvers.F90"
#include "laplacian.F90"
#include "matrix.F90"
#include "global_sums.F90"

#include "check_stability.F90"
#include "convect.F90"
#include "polar_cap.F90"

#include "nn_forcing.F90"

#include "tracer.F90"
