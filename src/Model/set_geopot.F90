   subroutine geoht_init()
   use grid
   use primary_fields,     only : P, Temp, log_ps
   use reference_profs,    only : T_ref, T_ref_p
   implicit none
   integer             :: i, j, k
   real                :: dz, dT_ref

! Start at the surface + 1/2 level

   dz     = 0.5*mh3_w(0)*deta
   dT_ref = T_ref_p(1) - T_ref(0)

   do j = 1, N_phi
      do i = 1, N_lambda
         P(i,j,0)  = z_surf(i,j) + T_ref(0)*log_ps(i,j)

         P(i,j,1)  = P(i,j,0) + dz*Temp(i,j,0) + dT_ref*log_ps(i,j)

         enddo
      enddo

! levesl 2 to N_levels - full levels

   do k = 1, N_levels-1
      dz     = mh3_w(k)*deta
      dT_ref = T_ref_p(k+1) - T_ref_p(k)
      do j = 1, N_phi
         do i = 1, N_lambda
            P(i,j,k+1)  = P(i,j,k) + dz*Temp(i,j,k) + dT_ref*log_ps(i,j)
            enddo
         enddo
      enddo

! Now lid - half level

   k      = N_levels
   dz     = 0.5*mh3_w(k)*deta
   dT_ref = T_ref(k) - T_ref_p(k)
   do j = 1, N_phi
      do i = 1, N_lambda
         P(i,j,k+1)  = P(i,j,k) + dz*Temp(i,j,k) + dT_ref*log_ps(i,j)
         enddo
      enddo

   call wrap(P, N_levels+2)

!  call fix_poles(P, N_levels+2)

   end subroutine geoht_init


   subroutine gh_from_p()
   use params,             only : N_lambda, N_phi, N_levels
   use primary_fields,     only : gh, P, Temp, log_ps
   use reference_profs,    only : T_ref, T_ref_p
   implicit none
   integer             :: i, j, k

   do k = 1, N_levels
      do j = 1, N_phi
         do i = 1, N_lambda
            gh(i,j,k) = P(i,j,k) - T_ref_p(k)*log_ps(i,j)
            enddo
         enddo
      enddo

   k = N_levels+1
   do j = 1, N_phi
      do i = 1, N_lambda
         gh(i,j,0) = P(i,j,0) - T_ref(0)*log_ps(i,j)
         gh(i,j,k) = P(i,j,k) - T_ref(k-1)*log_ps(i,j)
         enddo
      enddo

   end subroutine gh_from_p
