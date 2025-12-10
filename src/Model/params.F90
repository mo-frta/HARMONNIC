module idealised
   integer, parameter :: restart_dump    = -1
   integer, parameter :: solid_body      = 1
   integer, parameter :: baroclinic_wave = 2
   integer, parameter :: held_suarez_sim = 3
   integer, parameter :: mountain_wave   = 4

   integer, parameter :: no_physics = 0
   integer, parameter :: hs_physics = 1
   integer, parameter :: nn_physics = 2

   integer, parameter :: no_hill    = 0
   integer, parameter :: gauss_hill = 1
   integer, parameter :: real_orog  =-1

   real,    parameter :: rotation_angle  = 45.0 *0.

   integer, parameter :: physics_opt = 0  ! no_physics (from module_control)
   integer, parameter :: initial_opt = 2  ! baroclinic_wave (from module_control)

end module idealised


module time_constants
   integer, parameter :: secs_per_min  = 60
   integer, parameter :: secs_per_hr   = 3600
   integer, parameter :: secs_per_day  = 86400
end module time_constants


module params
   use idealised
   use time_constants
   use non_dim_scalings
   integer, parameter :: time_period       = 3600      ! secs_per_hr (from module_control)
   integer, parameter :: run_period        = 86400     ! secs_per_day (from module_control)
   integer, parameter :: physics_period    = 86400     ! secs_per_day (from module_control)
   integer, parameter :: physics_frequency = 10        ! (from module_control)

! Model parameters defining the grid size time step
! and off-centring
!
   logical, parameter :: stretch_eta       = .true.
   logical            :: use_slow_physics  = .false.

   integer, parameter :: use_orog          = 0         ! no_hill (from module_control)

   real,    parameter :: sig_strect_fact   = 2.0
   real,    parameter :: T_init            = 288.0
   real,    parameter :: p_init            = 93000.0
   real,    parameter :: T_star            = 288.0
   real,    parameter :: sigma_top         = 0.001

   integer, parameter :: N_lambda          = 180       ! (from module_control)
   integer, parameter :: N_phi             = 90        ! (from module_control)
   integer, parameter :: N_levels          = 40        ! (from module_control)
   integer, parameter :: halo              = 2

   integer, parameter :: i_start           = 1 - halo
   integer, parameter :: j_start           = 1 - halo
   integer, parameter :: i_end             = N_lambda + halo
   integer, parameter :: j_end             = N_phi    + halo

   integer, parameter :: steps_per_period  = 2        ! (from module_control)
   real,    parameter :: dt                = real(time_period/steps_per_period)
   integer, parameter :: number_timesteps  = 10*run_period/int(dt)   ! RUN_LENGTH = 10 (from module_control)

   integer, parameter :: num_tracers       = 3        ! (from module_control)

   real,    parameter :: alpha             = 0.55
   real,    parameter :: beta              = 1.0 - alpha

   real,    parameter :: dt_scaled         = dt/time_scale
   real,    parameter :: alf_dt            = alpha*dt_scaled
   real,    parameter :: bet_dt            = beta*dt_scaled

end module params
