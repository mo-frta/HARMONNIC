subroutine stability_check()
use params
use primary_fields,     only : Temp
use grid,               only : deta, mh3_w, lambda, phi
use physical_constants, only : kappa
implicit none
real                        :: gma, g_min, g_max
real                        :: gk, rdz
integer                     :: i, j, k

g_min = 9999.9999
g_max =-9999.9999

rdz = 0.5/deta

do k = 1, N_levels-1
   gk = kappa*mh3_w(k)
   do j = 1, N_phi
      do i = 1, N_lambda
         gma  = gk*Temp(i,j,k) + rdz*(Temp(i,j,k+1)-Temp(i,j,k-1))
         g_min = min(g_min, gma)
         g_max = max(g_max, gma)
         enddo
      enddo
   enddo

print*,"Gamma on current state min/max: ",g_min, g_max

end subroutine stability_check
