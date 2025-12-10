module solver_params
   use params,    only : N_phi
   use module_solver_config, only: solver_max_its => MAX_ITS, &
                                     solver_tolerance => SOLVER_TOL, &
                                     solver_gcr_restart => GCR_RESTART, &
                                     solver_bicg_iters => BICG_ITS
   integer, parameter :: Max_its    = solver_max_its
   real,    parameter :: solver_tol = solver_tolerance
   real,    parameter :: small_p    = 1.0-12
   real,    parameter :: hm_tol     = 1.0e-6

   integer, parameter :: gcr_k      = solver_gcr_restart
   integer, parameter :: bicg_its   = solver_bicg_iters

   real,    parameter        :: lap_min     = 1.0e-4
   real,    parameter        :: lap_max     = 0.1

! The blend_width is in degrees and also controls
! the polar filtering

   integer, parameter        :: blend_width = 30

   real,    dimension(N_phi) :: lap_blend
end module solver_params


module vert_matrix
   use params
   use reference_profs, only : mu_t
   real,    dimension(0:N_levels+1)    :: a, b, c
   real,    dimension(0:N_levels)      :: l, d, u
   real,    dimension(0:N_levels+1)    :: l_Np1
   real                                :: dg
   real,    dimension(N_phi)           :: dg_h
end module vert_matrix
