! Simple solid body rotation initialisation
! Note w here is omega = D(sigma)/Dt
! This is just for testing advection currently
!
subroutine idl_baro()
use physical_constants
use grid
use primary_fields
use non_dim_scalings
use swap_halos
implicit none
real, parameter              :: T_0 = 288.0
real, parameter              :: eta_t = 0.2
real, parameter              :: eta_0 = 0.252
real, parameter              :: L_0   = 0.005
real, parameter              :: u_0   = 35.0
real, parameter              :: del_T = 4.8e5
real, parameter              :: lmd_c = pi/9.0
real, parameter              :: phi_c = 2.0*pi/9.0
real, parameter              :: rp    = 0.1
real                         :: up, vp, eta_v
real                         :: alf, Salf, Calf !, S, C
real                         :: S_p, C_p, R_11, R_12, R_21, R_22
real                         :: ut, u_s, us, uo
real                         :: Lapse, a, b
real                         :: T_mean
real                         :: T_a, T_b, rad
real                         :: C_l, rg
integer                      :: i, j, k

u = 1.0e20
v = 1.0e20
etadot = 1.0e20
Temp = 1.0e20
P = 1.0e20
log_ps = 1.0e20
z_surf = -1.0e20

a   = omega_earth*earth_radius
b   = 0.75*pi*u_0/R_dry

alf = rotation_angle *pi/180.0

Salf = sin(alf)
Calf = cos(alf)

print *, "INIT_DEBUG: rotation_angle =", rotation_angle
print *, "INIT_DEBUG: alf =", alf
print *, "INIT_DEBUG: Salf =", Salf, " Calf =", Calf
print *, "INIT_DEBUG: u_0 =", u_0, " T_0 =", T_0
print *, "INIT_DEBUG: vel_scale =", vel_scale
print *, "INIT_DEBUG: Temp_scale =", Temp_scale
print *, "INIT_DEBUG: N_lambda =", N_lambda, " N_phi =", N_phi, " N_levels =", N_levels

! Debug: print phi grid
do j = 1, N_phi
   if (abs(sin_phi(j) - 0.087) < 0.01) then
      print *, "INIT_DEBUG: j =", j, " phi =", phi(j), " sin_phi =", sin_phi(j)
   endif
enddo

Lapse = L_0*R_dry/g

! Surface pressure

eta_v  = 0.5*pi*( 1.0 - eta_0 )
ut     = b*sin(eta_v)*sqrt(cos(eta_v))
us     = u_0*cos(eta_v)**1.5
T_mean = T_0 / Temp_scale
ut     = ut / Temp_scale
uo     = u_0 / vel_scale
do j = 1, N_phi
   do i = 1, N_lambda

      ps(i,j)      = 1.0
      log_ps(i,j)  = log(ps(i,j))

      etadot(i,j,0) = 0.0

! These are cos(phi) and sin(phi) in the rotated coordinate
! system

      S_p = -Salf*sin_lambda(i)*cos_phi(j) + Calf*sin_phi(j)
      C_p = sqrt(1.0 - S_p**2)

      T_a = -4.0*(S_p**6*( C_p**2 + 1.0/3.0 ) - 5.0/63.0)*us
      T_b = a*( 8.0*C_p**3*(S_p**2 + 2.0/3.0)/5.0 - pi/4.0)

      Temp(i,j,0) = T_mean + ut*( T_a + T_b )

      z_surf(i,j) = us*( 0.5*T_a + T_b ) / p_scale
      
      if (i == 1 .and. j == 1) then
         print *, "INIT_DEBUG surface (1,1):"
         print *, "  T_mean =", T_mean
         print *, "  ut =", ut
         print *, "  T_a =", T_a
         print *, "  T_b =", T_b
         print *, "  Temp(1,1,0) =", Temp(1,1,0)
      endif

      enddo
   enddo

! 3D fields

do k = 1, N_levels
   eta_v  = 0.5*pi*( w_sigma_levs(k) - eta_0 )
   ut     = b*sin(eta_v)*sqrt(cos(eta_v))*w_sigma_levs(k)
   us     = u_0*cos(eta_v)**1.5

   eta_v  = 0.5*pi*( sigma_levs(k) - eta_0 )
   u_s    = 4.0*uo*cos(eta_v)**1.5
   ut     = ut / temp_scale
   
   if (k == 6) then
      print *, "INIT_DEBUG k=6: eta_v =", eta_v, " u_s =", u_s
   endif

   T_mean = (T_0/temp_scale)*w_sigma_levs(k)**Lapse
   if( w_sigma_levs(k) < eta_t ) then
      T_mean = T_mean + (del_T/temp_scale)*(eta_t - w_sigma_levs(k))**5
      endif

   do j = 1, N_phi
      do i = 1, N_lambda

         S_p = -Salf*sin_lambda(i)*cos_phi(j) + Calf*sin_phi(j)
         C_p = sqrt(1.0 - S_p**2)

         C_l = cos(lmd_c)*cos_phi(j)*cos_lambda(i) +                           &
               sin(lmd_c)*(Calf*sin_lambda(i)*cos_phi(j) + Salf*sin_phi(j) )

         rg  = acos(sin(phi_c)*S_p + cos(phi_c)*C_l)
         up  = exp(-(rg/rp)**2)/cos_phi(j)

         up = u_s*C_p*S_p*S_p + up/vel_scale   ! u/cos(phi)
         vp = 0.0
         
         if (k == 6 .and. i == 19 .and. j == 10) then
            print *, "INIT_DEBUG [19,10,6]: lambda =", cos_lambda(i), sin_lambda(i)
            print *, "INIT_DEBUG [19,10,6]: phi =", cos_phi(j), sin_phi(j)
            print *, "INIT_DEBUG [19,10,6]: S_p =", S_p, " C_p =", C_p
            print *, "INIT_DEBUG [19,10,6]: up (rotated) =", up
         endif

         R_11 = Calf*cos_phi(j) + Salf*sin_lambda(i)*sin_phi(j)
         R_12 =-Salf*cos_lambda(i)
         R_21 =-R_12
         R_22 = R_11

         u(i,j,k) = R_11*up + R_12*vp
         v(i,j,k) = R_21*up + R_22*vp

         etadot(i,j,k) = 0.0

! These are cos(phi) and sin(phi) in the rotated coordinate
! system

         T_a = -4.0*(S_p**6*( C_p**2 + 1.0/3.0 ) - 5.0/63.0)*us
         T_b = a*( 8.0*C_p**3*(S_p**2 + 2.0/3.0)/5.0 - pi/4.0)

         Temp(i,j,k) = T_mean + ut*( T_a + T_b )
         enddo
      enddo
   enddo

call wrap(u,v,etadot)

call wrap(Temp, N_levels+1)
call wrap(log_ps)
call wrap(z_surf)

call geoht_init()

end subroutine idl_baro
