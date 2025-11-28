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

   integer, parameter :: physics_opt = PHYSICS_OPT

   integer, parameter :: initial_opt = INITIAL_COND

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
   integer, parameter :: time_period       = TIME_PERIOD
   integer, parameter :: run_period        = RUN_PERIOD
   integer, parameter :: physics_period    = PHYSICS_PERIOD
   integer, parameter :: physics_frequency = PHYSICS_FREQ

! Model parameters defining the grid size time step
! and off-centring
!
   logical, parameter :: stretch_eta       = .true.
   logical            :: use_slow_physics  = .false.

   integer, parameter :: use_orog          = OROG_OPT 

   real,    parameter :: sig_strect_fact   = 2.0
   real,    parameter :: T_init            = 288.0
   real,    parameter :: p_init            = 93000.0
   real,    parameter :: T_star            = 288.0
   real,    parameter :: sigma_top         = 0.001

   integer, parameter :: N_lambda          = N_PNTS_LAMBDA
   integer, parameter :: N_phi             = N_PNTS_PHI
   integer, parameter :: N_levels          = N_PNTS_SIGMA
   integer, parameter :: halo              = 2

   integer, parameter :: i_start           = 1 - halo
   integer, parameter :: j_start           = 1 - halo
   integer, parameter :: i_end             = N_lambda + halo
   integer, parameter :: j_end             = N_phi    + halo

   integer, parameter :: steps_per_period  = STEPS_PER_PERIOD
   real,    parameter :: dt                = real(time_period/steps_per_period)
   integer, parameter :: number_timesteps  = RUN_LENGTH*run_period/int(dt)

   integer, parameter :: num_tracers       = N_TRACERS

   real,    parameter :: alpha             = 0.55
   real,    parameter :: beta              = 1.0 - alpha

   real,    parameter :: dt_scaled         = dt/time_scale
   real,    parameter :: alf_dt            = alpha*dt_scaled
   real,    parameter :: bet_dt            = beta*dt_scaled

end module params
