subroutine initialise_model()
   use module_control, only: RESTART_FILE
   use params
   use timestep_control
   use grid
   use damping
   use held_suarez
   use diagnostics
   use idealised
   use nn_mod
   use nc_files
   implicit none

! Initialize configuration from module_control.F90
! This MUST come first before any other initialization
   call set_model_config()

! levels (sigma) as well as the orography in the
! restart dump so need to read that first.
! Also grid and reference profile need setting before
! the idealised initialisation,

   nn_training = .false.


   if( initial_opt == restart_dump ) then
         call read_nc_dump(RESTART_FILE)
         call set_grid()
         call ref_prof()
      else
         call set_grid()
         call ref_prof()
         call idl_init(initial_opt)
         call print_initial_state()
         call idl_tracer_init()
      endif
   call etadot_at_p()

   call lap_polar_blend()
   call damping_coef()

   call init_diags()

   if( physics_opt == no_physics ) then
         use_slow_physics = .false.
      else
         use_slow_physics = .true.
      endif

   steps_per_day   = secs_per_day/dt

   if( use_slow_physics ) then
         call_to_physics = int((physics_period/dt)/physics_frequency)
         if( physics_frequency*call_to_physics /= physics_period/dt ) then
            print*,"Frequency of calls to physics must be an integer >=1;"
            print*,"   i.e. an integer number of time steps."
            stop
            endif
            number_calls = number_timesteps/call_to_physics

            if( physics_opt == hs_physics ) then
               call held_suarez_init()
               endif
            if( physics_opt == nn_physics) then
               call init_nn_data()
               endif
         else
            call_to_physics = 1
            number_calls    = number_timesteps
      endif

   call init_phys_sources()

   end subroutine initialise_model


subroutine print_initial_state()
   use params
   use primary_fields
   implicit none
   integer :: i, j, k
   
   print *, ""
   print *, "========================================================"
   print *, "FORTRAN: Initial State (Timestep 0)"
   print *, "========================================================"
   
   ! Print state at several points
   print *, "Interior low-lat [1,1,1]:"
   print *, "  u(1,1,1) =", u(1,1,1)
   print *, "  v(1,1,1) =", v(1,1,1)
   print *, "  Temp(1,1,1) =", Temp(1,1,1)
   print *, "  log_ps(1,1) =", log_ps(1,1)
   
   print *, "Interior mid-level [1,1,5]:"
   print *, "  u(1,1,5) =", u(1,1,5)
   print *, "  v(1,1,5) =", v(1,1,5)
   print *, "  Temp(1,1,5) =", Temp(1,1,5)
   
   print *, "State ranges:"
   print *, "  u: [", minval(u), ",", maxval(u), "]"
   print *, "  v: [", minval(v), ",", maxval(v), "]"
   print *, "  Temp: [", minval(Temp), ",", maxval(Temp), "]"
   print *, "  log_ps: [", minval(log_ps), ",", maxval(log_ps), "]"
   print *, ""
   
end subroutine print_initial_state
