! Simple solid body rotation initialisation
! Note w here is omega = D(sigma)/Dt
! This is just for testing advection currently
!
subroutine idl_sbr()
use physical_constants
use grid
use primary_fields
use swap_halos
implicit none
real                         :: uo, up, vp
real                         :: alf, Salf, Calf
real                         :: S_p, C_p, R_11, R_12, R_21, R_22
real                         :: pg, ut, z, To
integer                      :: i, j, k

uo  = 2.0*pi*earth_radius/(12.0*secs_per_day)
uo  = 20.0 / vel_scale
To  = T_init / Temp_scale

pg  = (Rossby + uo)*uo/(2.0*To)

alf = rotation_angle *pi/180.0

Salf = sin(alf)
Calf = cos(alf)

! Surface pressure

do j = 1, N_phi
   do i = 1, N_lambda

      ut           = Salf*sin_lambda(i)*cos_phi(j) - Calf*sin_phi(j)
      ut           = 1.0 - ut*ut
      z            = z_surf(i,j)

      ps(i,j)      = p_init*exp(pg*ut - z)/p_zero
      log_ps(i,j)  = log(ps(i,j))

      Temp(i,j,0)   = To
      etadot(i,j,0) = 0.0
      enddo
   enddo

! 3D fields

do k = 1, N_levels
   do j = 1, N_phi
      do i = 1, N_lambda

         up = uo
         vp = 0.0

         S_p        = sin(phi(j))
         C_p        = cos(phi(j))

         R_11 = Calf*C_p + Salf*sin_lambda(i)*S_p
         R_12 =-Salf*cos_lambda(i)
         R_21 =-R_12
         R_22 = R_11

         u(i,j,k) = R_11*up + R_12*vp
         v(i,j,k) = R_21*up + R_22*vp

         etadot(i,j,k) = 0.0

         Temp(i,j,k) = To
         enddo
      enddo
   enddo

call wrap(u,v,etadot)

call wrap(Temp, N_levels+1)
call wrap(log_ps)

call geoht_init()

end subroutine idl_sbr


subroutine perturb(fld, N, amount)
use params, only: i_start, i_end, j_start, j_end
use grid
implicit none
integer                                :: N
real,   dimension(i_start:i_end, j_start:j_end, N)             :: fld
real                                   :: amount
real                                   :: rad, sc, x, y
real                                   :: xo, z
integer                                :: i, j, k
integer                                :: io, jo

sc = maxval(abs(fld))*amount

io = N_lambda/2
jo = N_phi/2 + 3

xo = 1.0/5.0

do k = 1, N
   z = real(k*(N/2-k))
   z = max(0.0, z)/real(N)
   do j = 1, N_phi
      do i = 1, N_lambda
         x   = xo*real(i-io)
         y   = xo*real(j-jo)
         rad = x**2 + y**2
         if( rad < 1.0 ) fld(i,j,k) = fld(i,j,k) + sc*(1.0-rad)*z
         enddo
      enddo
   enddo

end subroutine perturb
