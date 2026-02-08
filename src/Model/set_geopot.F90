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
   
   print *, '=== geoht_init DIAGNOSTICS ==='
   print *, 'z_surf(1,1) = ', z_surf(1,1)
   print *, 'T_ref(0) = ', T_ref(0)
   print *, 'log_ps(1,1) = ', log_ps(1,1)
   print *, 'Temp(1,1,0) = ', Temp(1,1,0)
   print *, 'dz = ', dz
   print *, 'dT_ref = ', dT_ref
   print *, 'mh3_w(0) = ', mh3_w(0)
   print *, 'deta = ', deta

   do j = 1, N_phi
      do i = 1, N_lambda
         P(i,j,0)  = z_surf(i,j) + T_ref(0)*log_ps(i,j)

         P(i,j,1)  = P(i,j,0) + dz*Temp(i,j,0) + dT_ref*log_ps(i,j)

         enddo
      enddo
      
   print *, 'P(1,1,0) = ', P(1,1,0)
   print *, 'P(1,1,1) = ', P(1,1,1)
   print *, '==============================='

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
