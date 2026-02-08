module timestep_control
   integer, parameter       :: num_iterations = 2
   integer                  :: number_calls
   integer                  :: steps_per_day
   integer                  :: call_to_physics
   integer                  :: global_timestep = 0  ! Global timestep counter for diagnostics

end module timestep_control
