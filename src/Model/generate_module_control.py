#!/usr/bin/env python3
"""
Generate module_control.F90 from model_setup by calling make_cntrl_file.py
NOTE: Symbolic option names (solid_body, no_physics, etc.) are defined in params.F90 module idealised.
This module only provides the configuration VALUES (PHYSICS_OPT, INITIAL_COND, etc.)
"""
import sys
import subprocess

# Map symbolic names to integer values
PHYS_OPTS = {"no_physics": 0, "nn_physics": 2, "hs_physics": 1}  # Match params.F90
INIT_OPTS = {"solid_body": 1, "baroclinic_wave": 2, "held_suarez_sim": 3, 
             "mountain_wave": 4, "restart_dump": -1}  # Match params.F90
OROG_OPTS = {"no_hill": 0, "gauss_hill": 1, "real_orog": -1}  # Match params.F90
GRID_OPTS = {"read_grid_file": 0, "uniform_grid": 1, "exponential_grid": 2,
             "quadratic_grid": 3, "quad_linear_grid": 4, "exp_quad_grid": 5,
             "exp_quad_lin_grid": 6, "logarithmic_grid": 7, "log_linear_grid": 8}
TREF_OPTS = {"T_ref_from_rfile": 0, "T_ref_isothermal": 1, "T_ref_lapse": 2}
ADVECT_OPTS = {"cubic_interp": 0, "linear_interp": 1}

def run_make_cntrl(filename):
    result = subprocess.run(['python3', 'make_cntrl_file.py', filename],
                          capture_output=True, text=True)
    config = {}
    for line in result.stdout.strip().split('\n'):
        if line.startswith('#define'):
            parts = line.split(maxsplit=2)
            if len(parts) >= 3:
                config[parts[1]] = parts[2]
    return config

def generate_fortran(config):
    physics_val = PHYS_OPTS.get(config.get('PHYSICS_OPT', 'no_physics'), 0)
    initial_val = INIT_OPTS.get(config.get('INITIAL_COND', 'solid_body'), 1)
    orog_val = OROG_OPTS.get(config.get('OROG_OPT', 'no_hill'), 0)
    grid_val = GRID_OPTS.get(config.get('STRETCH_GRID_OPTION', 'uniform_grid'), 0)
    tref_val = TREF_OPTS.get(config.get('T_REF_OPT', 'T_ref_isothermal'), 0)
    uadv_val = ADVECT_OPTS.get(config.get('UADVECT', 'cubic_interp'), 0)
    tadv_val = ADVECT_OPTS.get(config.get('TADVECT', 'cubic_interp'), 0)
    ladv_val = ADVECT_OPTS.get(config.get('LADVECT', 'cubic_interp'), 0)
    tradv_val = ADVECT_OPTS.get(config.get('TRADVECT', 'cubic_interp'), 0)
    
    return f'''! AUTO-GENERATED - DO NOT EDIT
! Generated from model_setup by generate_module_control.py
! Symbolic option names (solid_body, no_physics, etc.) defined in params.F90 module idealised

module module_control
   implicit none

   ! Time constants
   integer, parameter :: secs_per_min = 60
   integer, parameter :: secs_per_hr = 3600
   integer, parameter :: secs_per_day = 86400

   ! Grid dimensions
   integer, parameter :: N_PNTS_LAMBDA = {config.get('N_PNTS_LAMBDA', '72')}
   integer, parameter :: N_PNTS_PHI = {config.get('N_PNTS_PHI', '36')}
   integer, parameter :: N_PNTS_SIGMA = {config.get('N_PNTS_SIGMA', '10')}
   integer, parameter :: N_TRACERS = {config.get('N_TRACERS', '0')}

   ! Time stepping
   integer, parameter :: TIME_PERIOD = {config.get('TIME_PERIOD', 'secs_per_hr')}
   integer, parameter :: STEPS_PER_PERIOD = {config.get('STEPS_PER_PERIOD', '3')}
   integer, parameter :: RUN_PERIOD = {config.get('RUN_PERIOD', 'secs_per_hr')}
   integer, parameter :: RUN_LENGTH = {config.get('RUN_LENGTH', '1')}

   ! Physics
   integer, parameter :: PHYSICS_PERIOD = {config.get('PHYSICS_PERIOD', 'secs_per_day')}
   integer, parameter :: PHYSICS_FREQ = {config.get('PHYSICS_FREQ', '1')}

   ! Configuration values from model_setup
   integer, parameter :: PHYSICS_OPT = {physics_val}
   integer, parameter :: INITIAL_COND = {initial_val}
   integer, parameter :: OROG_OPT = {orog_val}
   integer, parameter :: STRETCH_GRID_OPTION = {grid_val}

   ! Reference temperature profile
   integer, parameter :: T_REF_OPT = {tref_val}
   real, parameter :: T_REF_SURF = {config.get('T_REF_SURF', '288.0')}
   real, parameter :: T_LAPSE_RATE = {config.get('T_LAPSE_RATE', '0.0065')}

   ! Advection schemes
   integer, parameter :: UADVECT = {uadv_val}
   integer, parameter :: TADVECT = {tadv_val}
   integer, parameter :: LADVECT = {ladv_val}
   integer, parameter :: TRADVECT = {tradv_val}

   ! File paths (empty = not used)
   character(len=256), parameter :: VERT_LEV_FILE = ""
   character(len=256), parameter :: OROG_FILE = ""
   character(len=256), parameter :: REF_TEMP_FILE = ""
   character(len=256), parameter :: RESTART_FILE = ""
   character(len=256), parameter :: NN_FILE_PATH = ""
   character(len=256), parameter :: DIAGS_FILE = "diagnostic_settings.dat"

end module module_control
'''

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: generate_module_control.py <model_setup_file>")
        sys.exit(1)
    
    config = run_make_cntrl(sys.argv[1])
    with open("module_control.F90", "w") as f:
        f.write(generate_fortran(config))
    
    print(f"Generated module_control.F90 with:")
    print(f"  INITIAL_COND = {INIT_OPTS.get(config.get('INITIAL_COND', 'solid_body'), 1)} ({config.get('INITIAL_COND', 'solid_body')})")
    print(f"  PHYSICS_OPT = {PHYS_OPTS.get(config.get('PHYSICS_OPT', 'no_physics'), 0)} ({config.get('PHYSICS_OPT', 'no_physics')})")
    print(f"  Grid: {config.get('N_PNTS_LAMBDA')}x{config.get('N_PNTS_PHI')}x{config.get('N_PNTS_SIGMA')}")
