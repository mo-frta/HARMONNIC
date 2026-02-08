subroutine departure_points(iteration)
use physical_constants, only : earth_radius, pi
use primary_fields
use depart_pnts
use grid
use params
implicit none
integer,   intent(in)                  :: iteration
real,      dimension(3, i_start:i_end, j_start:j_end, N_levels) :: vel_d

REAL :: M_11, M_12, q_33, gam

! Arrival and departure velocities

REAL :: u_a, v_a, w_a, u_d, v_d, w_d
REAL :: snxi2_d, csxi2_d, csxi1_d, snxi1_d
REAL :: x_d, y_d, z_d, rad
real :: b, c

integer                            :: i, j, k, it

rad    = dt_scaled !/earth_radius

! Predictor step

!$OMP PARALLEL DO PRIVATE(x_d,y_d,z_d, w_a, b,c)
do k = 1, N_levels
   do j = 1, N_phi
      do i = 1, N_lambda

! Arrival points

         x_d    = -u(i,j,k) * rad
         y_d    = -v(i,j,k) * rad
         w_a    = etadot_p(i,j,k)*dt_scaled

! Update departure points

         z_d = SQRT(1.0 - x_d**2 - y_d**2)

         b = z_d*cos_phi(j) - y_d*sin_phi(j)
         c = y_d*cos_phi(j) + z_d*sin_phi(j)

         dpt_lambda(i,j,k) = lambda(i) + atan2(x_d,b)
         dpt_phi(i,j,k)    = asin(c)
         dpt_eta(i,j,k)    = eta_levs(k) - w_a

         enddo
      enddo
   enddo
!$OMP END PARALLEL DO

! DEBUG: Departure points after predictor
if( iteration == 1 ) then
   print*,"--------------------------------------------------------"
   print*,"ADVECT_DEBUG: Departure points (predictor) at (1,1,1):"
   print*,"  dpt_lambda =",dpt_lambda(1,1,1)
   print*,"  dpt_phi =",dpt_phi(1,1,1)
   print*,"  dpt_eta =",dpt_eta(1,1,1)
   print*,"Departure point ranges:"
   print*,"  dpt_lambda: [",minval(dpt_lambda),",",maxval(dpt_lambda),"]"
   print*,"  dpt_phi: [",minval(dpt_phi),",",maxval(dpt_phi),"]"
   print*,"  dpt_eta: [",minval(dpt_eta),",",maxval(dpt_eta),"]"
endif

! Check departure point is within domain and move it not

   call calc_wghts(N_levels, eta_levs(1), dpt_lambda, dpt_phi, dpt_eta,        &
                   i_d, j_d, k_d, s_x, s_y, s_z)

   if( iteration == 1 ) return

! Interpolate (linear) u,v, etadot to departure point

   call lin_interp_winds(vel_d)

! Corrector step

!$OMP PARALLEL DO PRIVATE(x_d,y_d,z_d, u_a,v_a,w_a, u_d,v_d,w_d,       &
!$OMP&                    b,c, snxi1_d,csxi1_d,snxi2_d,csxi2_d,        &
!$OMP&                    gam, q_33, M_11,M_12)
do k = 1, N_levels
   do j = 1, N_phi
      do i = 1, N_lambda

         snxi1_d = sin(dpt_lambda(i,j,k) - lambda(i))
         csxi1_d = cos(dpt_lambda(i,j,k) - lambda(i))
         snxi2_d = sin(dpt_phi(i,j,k))
         csxi2_d = cos(dpt_phi(i,j,k))

         q_33         = snxi2_d*sin_phi(j)+csxi2_d*cos_phi(j)*csxi1_d

         gam          = (1.0 + q_33)

         q_33         = 1.0/gam

         gam          = 0.25*gam*rad

! Components of rotation matrix

         M_11 = (csxi2_d*cos_phi(j) + (1.0+sin_phi(j)*snxi2_d)*csxi1_d)*q_33

         M_12 =-snxi1_d*(sin_phi(j) + snxi2_d)*q_33

! Arrival points

         u_a    = u(i,j,k)
         v_a    = v(i,j,k)
         w_a    = etadot_p(i,j,k)

! Rotated velocities at departure points

         u_d = M_11*vel_d(1,i,j,k) + M_12*vel_d(2,i,j,k)
         v_d =-M_12*vel_d(1,i,j,k) + M_11*vel_d(2,i,j,k)
         w_d = vel_d(3,i,j,k)

! Update departure points

         x_d = -gam*(u_a + u_d)
         y_d = -gam*(v_a + v_d)
         z_d = SQRT(1.0 - x_d**2 - y_d**2)

         b = z_d*cos_phi(j) - y_d*sin_phi(j)
         c = y_d*cos_phi(j) + z_d*sin_phi(j)

         dpt_lambda(i,j,k) = lambda(i) + atan2(x_d,b)
         dpt_phi(i,j,k)    = asin(c)
         dpt_eta(i,j,k)    = eta_levs(k) - 0.5*dt_scaled*(w_a + w_d)
         enddo
      enddo
   enddo
!$OMP END PARALLEL DO

   call calc_wghts(N_levels, eta_levs(1), dpt_lambda, dpt_phi, dpt_eta,        &
                   i_d, j_d, k_d, s_x, s_y, s_z)


end subroutine departure_points


! Split departure point into integer grid location
! and interpolation weight and ensure points are
! within the grid

subroutine calc_wghts(N,zo, dpx, dpy, dpz, id, jd, kd, sx, sy, sz)
use grid
implicit none
integer                              :: N
real                                 :: zo
real,    dimension(N_lambda,N_phi,N) :: dpx, dpy, dpz
real,    dimension(N_lambda,N_phi,N) :: sx, sy, sz
integer, dimension(N_lambda,N_phi,N) :: id, jd, kd
real                                 :: tmp, h2
integer                              :: i, j, k

!$OMP PARALLEL DO PRIVATE(tmp)
do k = 1, N
   do j = 1, N_phi
      do i = 1, N_lambda
         tmp        = dpx(i,j,k)/dlambda
         id(i,j,k) = floor(tmp)
         sx(i,j,k) = tmp - id(i,j,k)

! Ensure index is within the domain and add one since indices
! start at 1 and not zero

         if( id(i,j,k) < 0         ) id(i,j,k) = id(i,j,k) + N_lambda
         if( id(i,j,k) >= N_lambda ) id(i,j,k) = id(i,j,k) - N_lambda

         id(i,j,k) = id(i,j,k) + 1

! Now do phi - if grid stetched we need to conver to xi
! Note: don't need to check range due to the asin ensuring
!       valuse between +/- pi/2

         tmp           = (dpy(i,j,k) - phi(1))/dphi
         jd(i,j,k)    = floor(tmp)
         sy(i,j,k)    = tmp - jd(i,j,k)
         jd(i,j,k)    = jd(i,j,k) + 1

! eta is uniform in computational space

         tmp        = (dpz(i,j,k) - zo)/deta
         kd(i,j,k) = floor(tmp)
         sz(i,j,k) = tmp - kd(i,j,k)
         kd(i,j,k) = kd(i,j,k) + 1

         if( kd(i,j,k) < 1 ) then
            kd(i,j,k) = 1
            sz(i,j,k) = 0.0
            endif

         if( kd(i,j,k) >= N ) then
            kd(i,j,k) = N-1
            sz(i,j,k) = 1.0
            endif

         enddo
      enddo
   enddo
!$OMP END PARALLEL DO

end subroutine calc_wghts


! Specialised linear interpolation scheme for velocity
! vector used in the calculation of the departure points.

subroutine lin_interp_winds(vel)
use primary_fields, only : u_adv
use depart_pnts
use params, only: i_start, i_end, j_start, j_end, N_levels
implicit none
real,      dimension(3, i_start:i_end, j_start:j_end, N_levels) :: vel
real,      dimension(3,2,2)            :: z_int
real,      dimension(3,2)              :: x_int
integer                                :: i, j, k
integer                                :: id, jd, kd, kdp1

!$OMP PARALLEL DO PRIVATE(id,jd,kd, kdp1, x_int,z_int)
do k = 1, N_levels
   do j = 1, N_phi
      do i = 1, N_lambda

         id   = i_d(i,j,k)
         jd   = j_d(i,j,k)
         kd   = k_d(i,j,k)
         kdp1 = kd+1

! z interpolation for corners

         z_int(:,1,1) = u_adv(:,id,jd,kd) +                                    &
                      s_z(i,j,k)*(u_adv(:,id,jd,kdp1)-u_adv(:,id,jd,kd))

         z_int(:,2,1) = u_adv(:,id+1,jd,kd) +                                  &
                      s_z(i,j,k)*(u_adv(:,id+1,jd,kdp1)-u_adv(:,id+1,jd,kd))

         z_int(:,1,2) = u_adv(:,id,jd+1,kd) +                                  &
                      s_z(i,j,k)*(u_adv(:,id,jd+1,kdp1)-u_adv(:,id,jd+1,kd))

         z_int(:,2,2) = u_adv(:,id+1,jd+1,kd) +                                &
                      s_z(i,j,k)*(u_adv(:,id+1,jd+1,kdp1)-u_adv(:,id+1,jd+1,kd))


! x inpterpolation

         x_int(:,1) = z_int(:,1,1) + s_x(i,j,k)*(z_int(:,2,1) - z_int(:,1,1))
         x_int(:,2) = z_int(:,1,2) + s_x(i,j,k)*(z_int(:,2,2) - z_int(:,1,2))

! Now do final y interpolation

         vel(:,i,j,k) = x_int(:,1) + s_y(i,j,k)*(x_int(:,2) - x_int(:,1))

         enddo

      enddo
   enddo
!$OMP END PARALLEL DO

end subroutine lin_interp_winds
