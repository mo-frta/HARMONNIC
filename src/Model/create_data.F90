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

program model
use idealised, only : initial_opt, held_suarez_sim
use held_suarez
use nc_files
use diagnostics
use timestep_control
implicit none

integer                  :: i, j, k, kk, step
integer                  :: total_steps, sub_step
integer                  :: out_loop
integer                  :: cnt
integer                  :: day_count
integer                  :: file_count
real,  dimension(HDIMS)  :: diag

character(len=32)        :: filepath
character(len=16)        :: filename
character(len=4)         :: cnum
integer                  :: num_files
integer                  :: num_sub_steps
real                     :: rnd, out_prob
logical                  :: output_dump
 
filepath   = NN_FILE_PATH

num_files  = 10   ! how many files to create
file_count = 0    ! Counter for the files output
num_sub_steps  = 1    ! number of steps to be trained over
                  ! this will should be equal to call_to_physics
                  ! while training and running the model with
                  ! nn_physics
out_prob   = 0.1  ! probability of outputting a file 
output_dump = .false.

call initialise_model()

call_to_physics = 1  ! For the training data we want to
                     ! call the physics every time step

day_count = 0
file_count = 0

total_steps  = 0

do step = 1, number_calls
   print*,"Step ",step
   if( use_slow_physics) call slow_phys_forcing()

   call random_number(rnd)
   if( output_dump ) then
      if( step - sub_step == num_sub_steps ) then
         filename = "truth_"//cnum//".nc"
         call write_nc_dump(trim(filepath)//trim(filename))
         output_dump = .false.
         sub_step    = -999
         cnum        = "XXXX"
         if( file_count == num_files ) stop
         endif
      else
         call random_number(rnd)
         if( rnd < out_prob ) then
            output_dump = .true.
            file_count  = file_count + 1
            write(cnum, "(I4.4)") file_count
            filename = "train_"//cnum//".nc"
            call write_nc_dump(trim(filepath)//trim(filename))
            sub_step = step
            endif
      endif
   call step_model()
   total_steps = total_steps + call_to_physics

   enddo

end program model

#include "initialise.F90"
#include "model_step.F90"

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
