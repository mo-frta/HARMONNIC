
subroutine idl_tracer_init()
use params
use primary_fields, only : tracers
use grid
use swap_halos
implicit none
integer                      :: i,j,k, m
real                         :: x, y, z

if( num_tracers >0 ) then
      allocate( tracers(i_start:i_end,j_start:j_end,N_levels,num_tracers) )
   else
      return
   endif

do m = 1, num_tracers
   do k = 1, N_levels
      z = max(0.0, 2.0*sigma_levs(k) - 0.2*m)/real(m)
      do j = 1, N_phi
         y = cos_phi(j)
         do i = 1, N_lambda
            x = real(m-1)*(1.0 + sin_lambda(i))/2
            tracers(i,j,k,m) = z*y*(1.0 + 0.1*m*x*y*z)
            enddo
         enddo
      enddo
   enddo

call wrap(tracers)

end subroutine idl_tracer_init
