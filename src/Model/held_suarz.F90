module Held_Suarez
   use params
   use physical_constants, only : p_zero, kappa, pi
   use grid
   use phys_forcing
   implicit none
   real, parameter                    :: sig_b        = 0.7
   real, parameter                    :: k_f          = dt/secs_per_day
   real, parameter                    :: k_s          = 0.25*k_f
   real, parameter                    :: k_a          = k_f/40.0
   real, parameter                    :: del_T        = 60.0
   real, parameter                    :: del_thta     = 10.0
   real, parameter                    :: T_min        = 200.0
   real, parameter                    :: T_max        = 315.0

   real, dimension(YDIMS)             :: sin2, cos2, cos4
   real, dimension(i_start:i_end, j_start:j_end)             :: T_surf

   real, dimension(N_phi,N_levels)    :: u_av, v_av, T_av
   real, dimension(N_phi,N_levels)    :: uu_av, uv_av, vv_av
   real, dimension(N_phi,N_levels)    :: uT_av, vT_av, TT_av

   real                               :: num_steps

contains

   subroutine held_suarez_init()
   use primary_fields, only :u
   implicit none
   integer                         :: j

   do j = 1, N_phi
      sin2(j) = sin_phi(j)**2
      cos2(j) = cos_phi(j)**2
      cos4(j) = cos2(j)**2
      enddo

   u_av = 0.0
   v_av = 0.0
   T_av = 0.0

   uu_av = 0.0
   uv_av = 0.0
   vv_av = 0.0

   uT_av = 0.0
   vT_av = 0.0
   TT_av = 0.0

   num_steps = 0

! Perturb initial state

   call perturb(u, N_levels, 1.0)

   end subroutine held_suarez_init

   subroutine collect_hs_diags()
   use primary_fields,  only   : u, v, Temp
   implicit none
   integer                   :: i, j, k
   real                      :: dl, T_p

   dl = dlambda/(2.0*pi)
   do k = 1, N_levels
      do j = 1, N_phi
         do i = 1, N_lambda
            T_p        = 0.5*(Temp(i,j,k) + Temp(i,j,k-1))

            u_av(j,k)  = u_av(j,k) + dl*u(i,j,k)
            v_av(j,k)  = v_av(j,k) + dl*v(i,j,k)
            T_av(j,k)  = T_av(j,k) + dl*T_p

            uu_av(j,k) = uu_av(j,k) + dl*u(i,j,k)**2
            vv_av(j,k) = vv_av(j,k) + dl*v(i,j,k)**2
            TT_av(j,k) = TT_av(j,k) + dl*T_p**2

            uv_av(j,k) = uv_av(j,k) + dl*u(i,j,k)*v(i,j,k)
            uT_av(j,k) = uT_av(j,k) + dl*u(i,j,k)*T_p
            vT_av(j,k) = vT_av(j,k) + dl*v(i,j,k)*T_p

            enddo
         enddo
      enddo

   num_steps = num_steps + 1

   end subroutine collect_hs_diags

   subroutine held_suarez_forcing()
   use primary_fields,  only   : u, v, Temp, log_ps
   use non_dim_scalings
   implicit none
   integer                    :: i, j, k
   real                       :: sig_max, log_sig
   real                       :: T_eq, P, log_P
   real                       :: K_u, K_T

! Loop into halos so we can average to u,v points

   k = 0
   do j = 1, N_phi
      do i = 1, N_lambda
         P    = exp(log_ps(i,j))**kappa
         T_eq       = del_T*sin2(j) + del_thta*log_ps(i,j)*cos2(j)
         T_eq       = max(T_min, (T_max - T_eq)*P)/Temp_scale
         K_T        = k_a + (k_s - k_a)*cos4(j)
         S_T(i,j,k) = -K_T*( Temp(i,j,k) - T_eq )
         enddo
      enddo

   do k = 1, N_levels

      K_u     = k_f*max(0.0, (sigma_levs(k)-sig_b)/(1.0 - sig_b))
      sig_max = max(0.0, (w_sigma_levs(k)-sig_b)/(1.0 - sig_b))
      log_sig = log(w_sigma_levs(k))

      do j = 1, N_phi
         K_T        =  k_a + (k_s - k_a)*cos4(j)*sig_max
         do i = 1, N_lambda
            P          = (w_sigma_levs(k)*exp(log_ps(i,j)))**kappa
            log_P      = log_ps(i,j) + log_sig

            T_eq       = del_T*sin2(j) + del_thta*log_P*cos2(j)
            T_eq       = max(T_min, (T_max - T_eq)*P)/Temp_scale

            S_T(i,j,k) = -K_T*( Temp(i,j,k) - T_eq )
            S_u(i,j,k) = -K_u*u(i,j,k)
            S_v(i,j,k) = -K_u*v(i,j,k)
            enddo
         enddo
      enddo 

   end subroutine Held_suarez_forcing


   subroutine calc_hs_diags()
   use non_dim_scalings
   implicit none
   integer                   :: j, k
   real                      :: sc_fact
   real                      :: u_fact, u2_fact, T_fact
   real                      :: uT_fact, T2_fact

! Rescale and calculate diagnostics 

   sc_fact = 1.0/real(num_steps)

   u_fact  = vel_scale*sc_fact
   T_fact  = Temp_scale*sc_fact
   u2_fact = vel_scale*u_fact
   uT_fact = vel_scale*T_fact
   T2_fact = Temp_scale*T_fact

   do k = 1, N_levels
      do j = 1, N_phi
         u_av(j,k)  = u_av(j,k)*u_fact
         v_av(j,k)  = v_av(j,k)*u_fact
         T_av(j,k)  = T_av(j,k)*t_fact

         uu_av(j,k) = uu_av(j,k)*u2_fact
         uv_av(j,k) = uv_av(j,k)*u2_fact
         vv_av(j,k) = vv_av(j,k)*u2_fact

         uT_av(j,k) = uT_av(j,k)*uT_fact
         vT_av(j,k) = vT_av(j,k)*uT_fact
         TT_av(j,k) = TT_av(j,k)*T2_fact

         uu_av(j,k) = uu_av(j,k) - u_av(j,k)**2
         vv_av(j,k) = vv_av(j,k) - v_av(j,k)**2
         TT_av(j,k) = TT_av(j,k) - T_av(j,k)**2

         uv_av(j,k) = uv_av(j,k) - u_av(j,k)*v_av(j,k)
         uT_av(j,k) = uT_av(j,k) - u_av(j,k)*T_av(j,k)
         vT_av(j,k) = vT_av(j,k) - v_av(j,k)*T_av(j,k)

         enddo
      enddo

   end subroutine calc_hs_diags

end module held_suarez
