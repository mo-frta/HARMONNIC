module primary_fields
   use params
   real,     dimension(i_start:i_end, j_start:j_end, N_levels)     :: u, v
   real,     dimension(i_start:i_end, j_start:j_end, N_levels)     :: etadot_p
   real,     dimension(i_start:i_end, j_start:j_end, 0:N_levels)   :: etadot
   real,     dimension(3, i_start:i_end, j_start:j_end, N_levels)   :: u_adv
   real,     dimension(i_start:i_end, j_start:j_end, 0:N_Levels)   :: Temp

   real,     allocatable                   :: tracers(:,:,:,:)

   real,     dimension(i_start:i_end, j_start:j_end, 0:N_levels+1) :: P, gh
   real,     dimension(i_start:i_end, j_start:j_end)              :: ps, log_ps
   real,     dimension(i_start:i_end, j_start:j_end, N_levels)     :: P_lambda, P_phi
end module primary_fields


module depart_pnts
   use params
   real,     dimension(N_lambda, N_phi, N_levels)            :: dpt_lambda, dpt_phi, dpt_eta
   real,     dimension(N_lambda, N_phi, N_levels)            :: s_x, s_y, s_z
   integer,  dimension(N_lambda, N_phi, N_levels)            :: i_d, j_d, k_d
end module depart_pnts


module sources
   use params
   real,     dimension(i_start:i_end, j_start:j_end, N_levels)     :: R_u, R_v, R_L
   real,     dimension(i_start:i_end, j_start:j_end, 0:N_levels)   :: R_t

   real,     dimension(i_start:i_end, j_start:j_end, N_levels)     :: R_u_d, R_v_d, R_L_d
   real,     dimension(i_start:i_end, j_start:j_end, 0:N_levels)   :: R_t_d, R_theta
   real,     dimension(i_start:i_end, j_start:j_end, 0:N_levels+1) :: R_p

end module sources


module phys_forcing
   use params
   real,     dimension(i_start:i_end, j_start:j_end, N_levels)     :: S_u, S_v
   real,     dimension(i_start:i_end, j_start:j_end, 0:N_levels)   :: S_T
   real,     dimension(i_start:i_end, j_start:j_end, N_levels)     :: S_T_conv
end module phys_forcing
