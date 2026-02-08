program model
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
real,  dimension(i_start:i_end, j_start:j_end)  :: diag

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

! DEBUG: Print initial state right after initialization, before any timestepping
print*,"============================================"
print*,"FORTRAN_DEBUG: INITIAL STATE (before any timestepping)"
print*,"  u(1,1,1)=",u(1,1,1)," v(1,1,1)=",v(1,1,1)
print*,"  Temp(1,1,1)=",Temp(1,1,1)," P(1,1,1)=",P(1,1,1)
print*,"  log_ps(1,1)=",log_ps(1,1)
print*,"  u range:",minval(u),maxval(u)
print*,"  v range:",minval(v),maxval(v)
print*,"  Temp range:",minval(Temp),maxval(Temp)
print*,"  P range:",minval(P),maxval(P)
print*,"============================================"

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
