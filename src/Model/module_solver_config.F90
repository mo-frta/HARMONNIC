module module_solver_config
  implicit none
  ! Parameter definitions converted from solver_params.h
  real,    parameter :: SOLVER_TOL = 1.0e-3
  integer, parameter :: MAX_ITS = 999
  integer, parameter :: BICG_ITS = 5
  integer, parameter :: GCR_RESTART = 4
end module module_solver_config
