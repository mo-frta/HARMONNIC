module reference_profs
   use params,    only : N_levels
   use module_control, only: T_REF_OPT, T_REF_SURF, T_LAPSE_RATE

   integer, parameter :: T_ref_from_rfile = 0
   integer, parameter :: T_ref_isothermal = 1
   integer, parameter :: T_ref_lapse      = 2

   integer, parameter :: T_ref_prof       = T_REF_OPT

   real,    parameter :: T_ref_init       = T_REF_SURF
   real,    parameter :: T_ref_lapse_rate = T_LAPSE_RATE

   real                            :: mu_s, mu_t
   real,     dimension(N_levels)   :: T_ref_p
   real,     dimension(0:N_levels) :: T_ref, gma_str
   real,     dimension(0:N_levels) :: K_w
end module reference_profs
