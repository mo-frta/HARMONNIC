module module_control
  implicit none
  ! Parameter definitions converted from control.h
  integer, parameter :: N_PNTS_LAMBDA = 180
  integer, parameter :: N_PNTS_PHI = 90
  integer, parameter :: N_PNTS_SIGMA = 40
  integer, parameter :: STEPS_PER_PERIOD = 2
  integer, parameter :: PHYSICS_FREQ = 10
  integer, parameter :: RUN_LENGTH = 10
  integer, parameter :: N_TRACERS = 3
  real,    parameter :: T_REF_SURF = 240.0
  
  ! Symbolic constants from control.h - mapped to actual values
  integer, parameter :: STRETCH_GRID_OPTION = 1  ! uniform_grid
  integer, parameter :: T_REF_OPT = 1            ! T_ref_isothermal
  real,    parameter :: T_LAPSE_RATE = 0.0       ! isothermal (no lapse)
  integer, parameter :: PHYSICS_OPT = 0          ! no_physics
  integer, parameter :: OROG_OPT = 0             ! no_hill
  integer, parameter :: INITIAL_COND = 2         ! baroclinic_wave
  
  ! File paths (these need to be defined if used)
  character(len=*), parameter :: VERT_LEV_FILE = "vertical_levels.dat"
  character(len=*), parameter :: OROG_FILE = "orography.dat"
  character(len=*), parameter :: NN_FILE_PATH = "nn_model.dat"
  character(len=*), parameter :: RESTART_FILE = "restart.nc"
  character(len=*), parameter :: REF_TEMP_FILE = "ref_temp.dat"
  character(len=*), parameter :: DIAGS_FILE = "diagnostic_settings.dat"
end module module_control
