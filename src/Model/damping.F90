module damping
   use params, only : dt_scaled, N_phi, N_levels
   real,    parameter                   :: div_damp = 0.01
   real,    parameter                   :: diff2    = 1.0e-4
   real,    parameter                   :: diff4    = 1.0e-6
   real,    dimension(N_phi,0:N_levels) :: Iw

contains

   subroutine damping_coef()
   use params,             only : N_levels, N_phi
   use physical_constants, only : pi
   use grid,               only : phi, w_sigma_levs, dphi, dlambda
   implicit none
   real                              :: smth, p_dist, deg2rad
   integer                           :: j, k, smth_its, it, jp
   real, dimension(N_phi,0:N_levels) :: tmp
   real                              :: nu

   deg2rad = pi/180.0
   jp      = int(10.0*deg2rad/dphi)

   do k = 0, N_levels
      do j = 1, N_phi
         Iw(j,k) = 0.0
         if( w_sigma_levs(k) < 0.2 ) Iw(j,k) = 1.0
         enddo
      do j = 1, jp
         Iw(j,k)         = 1.0
         Iw(N_phi+1-j,k) = 1.0
         enddo
      enddo

   tmp = Iw
   smth_its = 10
   do jp = 1, smth_its
      do k = 1, N_levels-1
         do j = 2, N_phi-1
            tmp(j,k) = Iw(j-1,k-1) + Iw(j+1,k-1) + Iw(j-1,k+1) + Iw(j+1,k+1)
            tmp(j,k) = tmp(j,k) + 2.0*(Iw(j-1,k) + Iw(j+1,k) +                 &
                                       Iw(j,k-1) + Iw(j,k+1) )
            tmp(j,k) = (tmp(j,k) + 4.0*Iw(j,k) )/16.0
            enddo
         enddo
      Iw = tmp
      enddo

   nu = 0.5*div_damp*dlambda*dphi/dt_scaled
   do j = 1, N_phi
      Iw(j,:) = nu*Iw(j,:)
      enddo

   end subroutine damping_coef

end module damping
