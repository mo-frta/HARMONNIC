
   subroutine convection(Temp)
   use params
   use grid
   use physical_constants, only : kappa
   use phys_forcing,       only : S_T_conv
   use swap_halos
   implicit none
   real, parameter                   :: eps = 1.0e-3
   real, parameter                   :: dmp = 0.1
   real, dimension(i_start:i_end, j_start:j_end, 0:N_levels) :: Temp
!  real, dimension(HDIMS,0:N_levels) :: T_conv
!  real, dimension(0:N_levels)       :: Tmp
   real                              :: nu, mu, ST_old
   integer                           :: i, j, k, l
   logical                           :: convected

   call stability_check()

   convected = .false.
   do k = 1, N_levels
      nu = 0.5*kappa*deta*mh3_w(k)
      mu = 0.5*kappa*deta*mh3_w(k-1)
      mu = (1.0 - mu)/(1.0 + nu)
      do j = 1, N_phi
         do i = 1, N_lambda
            ST_old = S_T_conv(i,j,k)
            if( Temp(i,j,k) < mu*Temp(i,j,k-1) ) then
                  S_T_conv(i,j,k) = eps + mu*Temp(i,j,k-1) - Temp(i,j,k)
                  convected = .true.
               else
                   S_T_conv(i,j,k) = 0.0
               endif
            S_T_conv(i,j,k) = (1.0-dmp)*S_T_conv(i,j,k) + dmp*ST_old
            enddo
         enddo
      enddo

   if( convected ) then
      print*,"Convected adjustment applied"
      endif
  
   end subroutine convection
