subroutine advect_fields(step)
use primary_fields
use grid
use sources 
use depart_pnts
use swap_halos
use wallclock_timer
integer                        :: step
real                           :: Q_u, Q_v
real                           :: Sdp, Cdp, Q_33
real                           :: M_11, M_12, M_21, M_22
integer                        :: i, j, k


if( use_timer ) call timer("advection")

call departure_points(step)

call cubic_interp(R_u,R_u_d, N_levels, i_d,j_d,k_d, s_x,s_y,s_z)
call cubic_interp(R_v,R_v_d, N_levels, i_d,j_d,k_d, s_x,s_y,s_z)
call cubic_interp(R_L,R_L_d, N_levels, i_d,j_d,k_d, s_x,s_y,s_z)

! DEBUG: Interpolated source terms before rotation
print*,"ADVECT_DEBUG: After cubic_interp at (1,1,1):"
print*,"  R_u_d =",R_u_d(1,1,1)
print*,"  R_v_d =",R_v_d(1,1,1)
print*,"  R_L_d =",R_L_d(1,1,1)

if( step == 2 .and. num_tracers > 0 ) then
   call advect_tracers(tracers, num_tracers)
   endif

call advect_temp()

!$OMP PARALLEL DO PRIVATE(Q_u,Q_v, Sdp,Cdp, Q_33, M_11, M_12, M_21, M_22)
do k = 1, N_levels
   do j = 1, N_phi
      do i = 1, N_lambda
         Q_u = R_u_d(i,j,k)
         Q_v = R_v_d(i,j,k)

         Sdp = sin(lambda(i) - dpt_lambda(i,j,k))
         Cdp = cos(lambda(i) - dpt_lambda(i,j,k))

         Q_33 = sin_phi(j)*sin(dpt_phi(i,j,k)) +              &
                cos_phi(j)*cos(dpt_phi(i,j,k))*Cdp

         Q_33 = 1.0/(1.0 + Q_33)
      

         M_11 = ( cos_phi(j)*cos(dpt_phi(i,j,k)) +                             &
                  Cdp*(1.0 + sin_phi(j)*sin(dpt_phi(i,j,k))) )*Q_33

         M_12 = ( sin_phi(j) + sin(dpt_phi(i,j,k)) )*Sdp*Q_33

         M_21 =-M_12

         M_22 = M_11


         R_u_d(i,j,k) = M_11*Q_u + M_12*Q_v
         R_v_d(i,j,k) = M_21*Q_u + M_22*Q_v

         enddo
      enddo
   enddo
!$OMP END PARALLEL DO

call wrap(R_u_d, R_v_d, R_t_d)

if( use_timer ) call timer("advection")

end subroutine advect_fields


subroutine advect_temp() 
use primary_fields
use grid
use sources
use depart_pnts
use swap_halos
implicit none
real,    dimension(N_lambda,N_phi,0:N_levels) :: dpx, dpy, dpz
real,    dimension(N_lambda,N_phi,0:N_levels) :: swx, swy, swz
integer, dimension(N_lambda,N_phi,0:N_levels) :: idt, jdt, kdt
integer                                       :: i,j,k, l

! Average p level departure points to T/w

l = N_levels

!$OMP PARALLEL
!$OMP DO
do k = 1, N_levels-1
   do j = 1, N_phi
      do i = 1, N_lambda
         dpx(i,j,k) = 0.5*( dpt_lambda(i,j,k) + dpt_lambda(i,j,k+1) )
         dpy(i,j,k) = 0.5*( dpt_phi(i,j,k) + dpt_phi(i,j,k+1) )
         dpz(i,j,k) = 0.5*( dpt_eta(i,j,k) + dpt_eta(i,j,k+1) )
         enddo
      enddo
   enddo
!$OMP END DO NOWAIT

!$OMP DO
do j = 1, N_phi
   do i = 1, N_lambda
      dpx(i,j,0) = dpt_lambda(i,j,1)
      dpx(i,j,l) = dpt_lambda(i,j,l)
      dpy(i,j,0) = dpt_phi(i,j,1)
      dpy(i,j,l) = dpt_phi(i,j,l)
      dpz(i,j,0) = 0.0
      dpz(i,j,l) = 1.0
      enddo
   enddo
!$OMP END DO
!$OMP END PARALLEL

call calc_wghts(N_levels+1, 0.0, dpx,dpy,dpz, idt,jdt,kdt, swx,swy,swz)

call cubic_interp(R_t,R_t_d, N_levels+1, idt,jdt,kdt, swx,swy,swz)

end subroutine advect_temp


subroutine advect_tracers(tr, N)
use params
use depart_pnts
use swap_halos
implicit none
integer                                :: N
real,    dimension(i_start:i_end, j_start:j_end, N_levels, N)   :: tr
real,    dimension(i_start:i_end, j_start:j_end, N_levels)     :: R_tr_d
integer                                :: i_s, j_s, k_s
integer                                :: i, j, k, m

i_s = i_start
j_s = j_start
k_s = 1

do m = 1, N
   call cubic_interp(tr(i_s,j_s,k_s,m),R_tr_d, N_levels,                           &
                    i_d,j_d,k_d, s_x,s_y,s_z)

!$OMP PARALLEL DO
   do k = 1, N_levels
      do j = 1, N_phi
         do i = 1, N_lambda
            tr(i,j,k,m) = R_tr_d(i,j,k)
            enddo
         enddo
      enddo
!$OMP END PARALLEL DO

   enddo

call wrap(tr)

end subroutine advect_tracers
