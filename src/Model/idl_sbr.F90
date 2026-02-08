! Simple solid body rotation initialisation
! Note w here is omega = D(sigma)/Dt
! This is just for testing advection currently
!
subroutine idl_sbr()
use physical_constants
use grid
use primary_fields
use swap_halos
use params, only: dt, alpha, beta, alf_dt, bet_dt, dt_scaled
use non_dim_scalings, only: time_scale
implicit none
real                         :: uo, up, vp
real                         :: alf, Salf, Calf
real                         :: S_p, C_p, R_11, R_12, R_21, R_22
real                         :: pg, ut, z, To
integer                      :: i, j, k

print *, "=== CALLING idl_sbr with u0=1.0 m/s ==="
print *, ""
print *, "=== FORTRAN Time Scaling Parameters ==="
print *, "dt =", dt, " s"
print *, "Time_scale =", time_scale, " s"
print *, "dt_scaled = dt/Time_scale =", dt_scaled
print *, "alpha =", alpha
print *, "beta =", beta
print *, "alf_dt = alpha*dt_scaled =", alf_dt
print *, "bet_dt = beta*dt_scaled =", bet_dt
print *, "alpha*dt (dimensional) =", alpha*dt, " s"
print *, "=========================================="
print *, ""

! Set reference velocity u0
! Standard value: u0 = 2*pi*earth_radius/(12 days) ≈ 38.6 m/s
! For testing: u0 = 0 m/s (for validation), 1 m/s, 10 m/s, 40 m/s, etc.
uo  = 40.0 / vel_scale  ! 40 m/s for wind test
To  = T_init / Temp_scale

pg  = (Rossby + uo)*uo/(2.0*To)

print *, "=== idl_sbr parameters ==="
print *, "u0 = 40.0 m/s"
print *, "vel_scale =", vel_scale
print *, "uo = u0/vel_scale =", uo
print *, "To =", To
print *, "Rossby =", Rossby
print *, "pg = (Rossby+uo)*uo/(2*To) =", pg
print *, "=========================="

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
      
      ! Debug output for first point
      if (i == 1 .and. j == 1) then
         print *, "=== log_ps at (1,1) ==="
         print *, "sin_lambda(1) =", sin_lambda(1)
         print *, "cos_phi(1) =", cos_phi(1)
         print *, "sin_phi(1) =", sin_phi(1)
         print *, "ut =", ut
         print *, "z =", z
         print *, "ps(1,1) =", ps(1,1)
         print *, "log_ps(1,1) =", log_ps(1,1)
         print *, "========================"
      endif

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

! === DIAGNOSTIC OUTPUT FOR COMPARISON ===
print *, ''
print *, '=== FORTRAN INITIAL STATE ==='
print *, 'Grid: N_lambda=', N_lambda, ' N_phi=', N_phi, ' N_levels=', N_levels
print *, 'dt=', dt, ' vel_scale=', vel_scale, ' Temp_scale=', Temp_scale
print *, ''
print *, 'u range: [', minval(u), ',', maxval(u), ']'
print *, 'v range: [', minval(v), ',', maxval(v), ']'
print *, 'Temp range: [', minval(Temp), ',', maxval(Temp), ']'
print *, 'log_ps range: [', minval(log_ps), ',', maxval(log_ps), ']'
print *, ''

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
