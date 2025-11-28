module solver_params
   use params,    only : N_phi
   integer, parameter :: Max_its    = MAX_ITS
   real,    parameter :: solver_tol = SOLVER_TOL
   real,    parameter :: small_p    = 1.0-12
   real,    parameter :: hm_tol     = 1.0e-6

   integer, parameter :: gcr_k      = GCR_RESTART
   integer, parameter :: bicg_its   = BICG_ITS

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
