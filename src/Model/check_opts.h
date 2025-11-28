!
! This checks if all the parameters have been defined
!
! We could do this in make_cntrl_file.py but I haven't

#ifndef TIME_PERIOD
#error "TIME_PERIOD not defined"
#endif

#ifndef RUN_PERIOD
#error "RUN_PERIOD not defined"
#endif

#ifndef RUN_LENGTH
#error "RUN_LENGTH not defined"
#endif


#ifndef PHYSICS_PERIOD
#error "PHYSICS_PERIOD not defined"
#endif

#ifndef PHYSICS_FREQ
#error "PHYSICS_FREQ not defined"
#endif

#ifndef PHYSICS_OPT
#error "PHYSICS_OPT not defined"
#endif


#ifndef N_PNTS_LAMBDA
#error "N_PNTS_LAMBDA not defined"
#endif

#ifndef N_PNTS_PHI
#error "N_PNTS_PHI not defined"
#endif

#ifndef N_PNTS_SIGMA
#error "N_PNTS_SIGMA not defined"
#endif


#ifndef T_LAPSE_RATE
#define T_LAPSE_RATE 100.0
#endif


#ifndef UADVECT
#error "UADVECT not defined"
#endif

#ifndef TADVECT
#error "TADVECT not defined"
#endif

#ifndef LADVECT
#error "LADVECT not defined"
#endif

#ifndef LIN_SOLVER
#error "LIN_SOLVER not defined"
#endif

#ifndef STRETCH_GRID_OPTION
#error "STRETCH_GRID_OPTION not defined"
#endif

#ifndef INITIAL_COND
#error "No initial condition specified"
#endif
