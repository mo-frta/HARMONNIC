module primary_fields
   use params
   real,     dimension(HDIMS,N_levels)     :: u, v
   real,     dimension(HDIMS,N_levels)     :: etadot_p
   real,     dimension(HDIMS,0:N_levels)   :: etadot
   real,     dimension(3,HDIMS,N_levels)   :: u_adv
   real,     dimension(HDIMS,0:N_Levels)   :: Temp

   real,     allocatable                   :: tracers(:,:,:,:)

   real,     dimension(HDIMS,0:N_levels+1) :: P, gh
   real,     dimension(HDIMS)              :: ps, log_ps
   real,     dimension(HDIMS,N_levels)     :: P_lambda, P_phi
end module primary_fields


module depart_pnts
   use params
   real,     dimension(DIMS)            :: dpt_lambda, dpt_phi, dpt_eta
   real,     dimension(DIMS)            :: s_x, s_y, s_z
   integer,  dimension(DIMS)            :: i_d, j_d, k_d
end module depart_pnts


module sources
   use params
   real,     dimension(HDIMS,N_levels)     :: R_u, R_v, R_L
   real,     dimension(HDIMS,0:N_levels)   :: R_t

   real,     dimension(HDIMS,N_levels)     :: R_u_d, R_v_d, R_L_d
   real,     dimension(HDIMS,0:N_levels)   :: R_t_d, R_theta
   real,     dimension(HDIMS,0:N_levels+1) :: R_p

end module sources


module phys_forcing
   use params
   real,     dimension(HDIMS,N_levels)     :: S_u, S_v
   real,     dimension(HDIMS,0:N_levels)   :: S_T
   real,     dimension(HDIMS,N_levels)     :: S_T_conv
end module phys_forcing
