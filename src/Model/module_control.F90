! AUTO-GENERATED - DO NOT EDIT
! Generated from model_setup by generate_module_control.py
! Symbolic option names (solid_body, no_physics, etc.) defined in params.F90 module idealised

module module_control
   implicit none

   ! Time constants
   integer, parameter :: secs_per_min = 60
   integer, parameter :: secs_per_hr = 3600
   integer, parameter :: secs_per_day = 86400

   ! Grid dimensions
   integer, parameter :: N_PNTS_LAMBDA = 72
   integer, parameter :: N_PNTS_PHI = 36
   integer, parameter :: N_PNTS_SIGMA = 10
   integer, parameter :: N_TRACERS = 3

   ! Time stepping
   integer, parameter :: TIME_PERIOD = secs_per_hr
   integer, parameter :: STEPS_PER_PERIOD = 3
   integer, parameter :: RUN_PERIOD = secs_per_hr
   integer, parameter :: RUN_LENGTH = 5

   ! Physics
   integer, parameter :: PHYSICS_PERIOD = secs_per_day
   integer, parameter :: PHYSICS_FREQ = 1

   ! Configuration values from model_setup
   integer, parameter :: PHYSICS_OPT = 0
   integer, parameter :: INITIAL_COND = 2
   integer, parameter :: OROG_OPT = 0
   integer, parameter :: STRETCH_GRID_OPTION = 1

   ! Reference temperature profile
   integer, parameter :: T_REF_OPT = 1
   real, parameter :: T_REF_SURF = 288.0
   real, parameter :: T_LAPSE_RATE = 0.0065

   ! Advection schemes
   integer, parameter :: UADVECT = 0
   integer, parameter :: TADVECT = 0
   integer, parameter :: LADVECT = 0
   integer, parameter :: TRADVECT = 0

   ! File paths (empty = not used)
   character(len=256), parameter :: VERT_LEV_FILE = ""
   character(len=256), parameter :: OROG_FILE = ""
   character(len=256), parameter :: REF_TEMP_FILE = ""
   character(len=256), parameter :: RESTART_FILE = ""
   character(len=256), parameter :: NN_FILE_PATH = ""
   character(len=256), parameter :: DIAGS_FILE = "diagnostic_settings.dat"

end module module_control
