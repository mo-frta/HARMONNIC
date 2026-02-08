subroutine rhs_sources(R_u, R_v, R_t, a_dt, Iu)
use physical_constants,    only : kappa
use grid
use damping
use primary_fields
use sources, only: R_L
use reference_profs, only : T_ref, T_ref_p
use phys_forcing
use swap_halos
use idealised, only : initial_opt, held_suarez_sim
implicit none
real,     parameter                    :: conv_scale = 1.0/(3.0*3600.0)
real,     dimension(i_start:i_end, j_start:j_end, N_levels)    :: R_u, R_v
real,     dimension(i_start:i_end, j_start:j_end, 0:N_levels)  :: R_t
real,     dimension(i_start:i_end, j_start:j_end, N_levels)    :: divu
real,     dimension(i_start:i_end, j_start:j_end, 0:N_levels)  :: T_tmp
real                                   :: a_dt
integer                                :: Iu
real                                   :: rdx, rdy, rdz, d_px, d_py
real                                   :: rh3, dT_ref
real                                   :: div_x, div_y, nu
real                                   :: u2x, v2x, u4x, v4x, u2xy, v2xy
real                                   :: u2y, v2y, u4y, v4y
real                                   :: T2x, T2y, T4x, T4y, T2xy
integer                                :: i, j, k, l

! FORENSIC DEBUG
print*,"=== RHS_SOURCES: Iu=",Iu,"==="
print*,"  v(1,1,1) input =",v(1,1,1)

rdx = 0.5*a_dt/dlambda
rdy = 0.5*a_dt/dphi
rdz = 0.5*a_dt/deta

call grad_full(P_lambda, P_phi, Iu)

! FORENSIC DEBUG: Pressure gradient
print*,"  P_phi(1,1,1) =",P_phi(1,1,1)

call div_u(u,v, etadot, divu)
call fix_poles(divu, N_levels)

if( Iu == 1 ) then
!$OMP PARALLEL
!$OMP DO
   do k = 1, N_levels
      do j = 1, N_phi
         do i = 1, N_lambda
            R_u(i,j,k) = u(i,j,k)    + S_u(i,j,k)
            R_v(i,j,k) = v(i,j,k)    + S_v(i,j,k)
            R_t(i,j,k) = Temp(i,j,k) + S_T(i,j,k)
            R_L(i,j,k) = log_ps(i,j) - a_dt*divu(i,j,k)
            enddo
         enddo
      enddo
!$OMP END DO NOWAIT
!$OMP DO
   do j = 1, N_phi
      do i = 1, N_lambda
         R_t(i,j,0) = Temp(i,j,0) + S_T(i,j,0)
         enddo
      enddo
!$OMP END DO
!$OMP END PARALLEL

   call wrap(R_L, N_levels)
   endif

rh3 = a_dt*kappa
if( Iu == 1 ) then
!
! At time level n T_tmp is just temperature
!
!$OMP PARALLEL DO
      do k = 0, N_levels
         do j = 1, N_phi
            do i = 1, N_lambda
               T_tmp(i,j,k) = rh3*Temp(i,j,k)
               enddo
            enddo
         enddo
!$OMP END PARALLEL DO
   else
!
! For the n* values we've added the reference profile
! terms to the T sources so need to subtract it off again
! 
!$OMP PARALLEL DO
      do k = 0, N_levels
         do j = 1, N_phi
            do i = 1, N_lambda
               T_tmp(i,j,k) = rh3*( Temp(i,j,k) - T_ref(k) )
               enddo
            enddo
         enddo
!$OMP END PARALLEL DO
!$OMP PARALLEL DO PRIVATE(rh3)
      do k = 1, N_levels-1
         rh3 = a_dt*(T_ref_p(k+1) - T_ref_p(k))/(deta*h3_p(k))
         do j = 1, N_phi
            do i = 1, N_lambda
               R_t(i,j,k) = R_t(i,j,k) + rh3*etadot(i,j,k)
               enddo
            enddo
         enddo
!$OMP END PARALLEL DO
   endif


! First do temperature sources

l = N_levels

!$OMP PARALLEL
!$OMP DO PRIVATE(rh3)
do k = 1, N_levels-1
   rh3 = mh3_w(k)/h3_w(k)
   do j = 1, N_phi
      do i = 1, N_lambda
         R_t(i,j,k) = R_t(i,j,k) - T_tmp(i,j,k)*(                              &
                      rh3*etadot(i,j,k) +                                      &
                      0.5*(divu(i,j,k+1) + divu(i,j,k)) )
         enddo
      enddo
   enddo
!$OMP END DO NOWAIT

! Surface/Lid values - could possibly treat the div term differently here?

!$OMP DO
do j = 1, N_phi
   do i = 1, N_lambda
      R_t(i,j,0) = R_t(i,j,0) - T_tmp(i,j,0)*divu(i,j,1)
      R_t(i,j,l) = R_t(i,j,l) - T_tmp(i,j,l)*divu(i,j,l)
      enddo
   enddo
!$OMP END DO NOWAIT

! Momentum equations

!$OMP DO PRIVATE(u2x,v2x,u2y,v2y, u4x,v4x,u4y,v4y, u2xy,v2xy,          &
!$OMP            div_x,div_y)
do k = 1, N_levels
   do j = 1, N_phi
      do i = 1, N_lambda

         R_u(i,j,k) = R_u(i,j,k) + a_dt*f_cor(i,j)*v(i,j,k)
         R_v(i,j,k) = R_v(i,j,k) - a_dt*f_cor(i,j)*u(i,j,k)
         
         ! FORENSIC DEBUG: After Coriolis
         if (i==1 .and. j==1 .and. k==1) then
            print*,"  f_cor(1,1) =",f_cor(1,1)
            print*,"  Coriolis: -a_dt*f_cor*u =",-a_dt*f_cor(1,1)*u(1,1,1)
            print*,"  R_v(1,1,1) after Coriolis =",R_v(1,1,1)
         endif

         R_u(i,j,k) = R_u(i,j,k) - a_dt*P_lambda(i,j,k)
         R_v(i,j,k) = R_v(i,j,k) - a_dt*P_phi(i,j,k)
         
         ! FORENSIC DEBUG: After pressure gradient
         if (i==1 .and. j==1 .and. k==1) then
            print*,"  P_grad: -a_dt*P_phi =",-a_dt*P_phi(1,1,1)
            print*,"  R_v(1,1,1) after P_grad =",R_v(1,1,1)
         endif

! These act add the gridscale so don't need to be scaled

! Laplacian type diffusion

         u2x        = u(i+1,j,k) - 2.0*u(i,j,k) + u(i-1,j,k)
         v2x        = v(i+1,j,k) - 2.0*v(i,j,k) + v(i-1,j,k)

         u2y        = u(i,j+1,k) - 2.0*u(i,j,k) + u(i,j-1,k)
         v2y        = v(i,j+1,k) - 2.0*v(i,j,k) + v(i,j-1,k)

! biharmonic

         u4x        = u(i+2,j,k) - 4.0*u(i+1,j,k) + 6.0*u(i,j,k)               &
                                 - 4.0*u(i-1,j,k) + u(i-2,j,k)
         v4x        = v(i+2,j,k) - 4.0*v(i+1,j,k) + 6.0*v(i,j,k)               &
                                 - 4.0*v(i-1,j,k) + v(i-2,j,k)

         u4y        = u(i,j+2,k) - 4.0*u(i,j+1,k) + 6.0*u(i,j,k)               &
                                 - 4.0*u(i,j-1,k) + u(i,j-2,k)
         v4y        = v(i,j+2,k) - 4.0*v(i,j+1,k) + 6.0*v(i,j,k)               &
                                 - 4.0*v(i,j-1,k) + v(i,j-2,k)

         u2xy       = u(i-1,j-1,k) + u(i+1,j-1,k) + u(i-1,j+1,k) + u(i+1,j+1,k)&
                     -2.0*(u(i-1,j,k) + u(i+1,j,k) + u(i,j-1,k) + u(i,j+1,k) ) &
                     +4.0*u(i,j,k)

         v2xy       = v(i-1,j-1,k) + v(i+1,j-1,k) + v(i-1,j+1,k) + v(i+1,j+1,k)&
                     -2.0*(v(i-1,j,k) + v(i+1,j,k) + v(i,j-1,k) + v(i,j+1,k) ) &
                     +4.0*v(i,j,k)

         R_u(i,j,k) = R_u(i,j,k) + a_dt*diff2*(u2x + u2y)                      &
                                 - a_dt*diff4*(u4x + u4y + 2.0*u2xy)

         R_v(i,j,k) = R_v(i,j,k) + a_dt*diff2*(v2x + v2y)                      &
                                 - a_dt*diff4*(v4x + v4y + 2.0*v2xy)

! Divergence dampimg

         div_x = 0.0
         div_y = 0.0

         if( Iw(j,k) > 0.0 ) then
            div_x =  divu(i+1,j,k) - divu(i-1,j,k)
            div_y = (divu(i,j+1,k) - divu(i,j,k) )*cos_phi_v(j)              &
                  + (divu(i,j,k)   - divu(i,j-1,k) )*cos_phi_v(j-1)

            div_x = Iw(j,k)*rdx*div_x*sec_phi(j)
            div_y = Iw(j,k)*rdy*div_y
            endif        

         R_u(i,j,k) = R_u(i,j,k) + div_x
         R_v(i,j,k) = R_v(i,j,k) + div_y

         R_t(i,j,k) = R_t(i,j,k) + a_dt*conv_scale*S_T_conv(i,j,k)

         ! Diagnostics at test point
         if (i==19 .and. j==10 .and. k==6) then
            write(*,'(A)') '========== FORTRAN DIAGNOSTICS =========='
            write(*,'(A,I3,A,I3,A,I3)') 'Point: [', i, ',', j, ',', k, ']'
            
            ! Initial state
            write(*,'(A)') '--- Initial State ---'
            write(*,'(A,ES25.15)') 'u     = ', u(i,j,k)
            write(*,'(A,ES25.15)') 'v     = ', v(i,j,k)
            write(*,'(A,ES25.15)') 'T     = ', Temp(i,j,k)
            
            ! Coriolis
            write(*,'(A)') '--- Coriolis ---'
            write(*,'(A,ES25.15)') 'f_cor = ', f_cor(i,j)
            write(*,'(A,ES25.15)') 'Cor_u = ', a_dt*f_cor(i,j)*v(i,j,k)
            write(*,'(A,ES25.15)') 'Cor_v = ', -a_dt*f_cor(i,j)*u(i,j,k)
            
            ! Pressure gradient
            write(*,'(A)') '--- Pressure Gradient ---'
            write(*,'(A,ES25.15)') 'P_lam = ', P_lambda(i,j,k)
            write(*,'(A,ES25.15)') 'P_phi = ', P_phi(i,j,k)
            write(*,'(A,ES25.15)') 'PG_u  = ', -a_dt*Temp(i,j,k)*P_lambda(i,j,k)
            write(*,'(A,ES25.15)') 'PG_v  = ', -a_dt*Temp(i,j,k)*P_phi(i,j,k)
            
            ! Diffusion
            write(*,'(A)') '--- Diffusion ---'
            write(*,'(A,ES25.15)') 'Div u = ', divu(i,j,k)
            write(*,'(A,ES25.15)') 'Lap_u = ', u2x + u2y
            write(*,'(A,ES25.15)') 'Bih_u = ', u4x + u4y + 2.0*u2xy
            write(*,'(A,ES25.15)') 'Diff_u= ', a_dt*diff2*(u2x+u2y) - a_dt*diff4*(u4x+u4y+2.0*u2xy)
            write(*,'(A,ES25.15)') 'Diff_v= ', a_dt*diff2*(v2x+v2y) - a_dt*diff4*(v4x+v4y+2.0*v2xy)
            
            ! Final RHS
            write(*,'(A)') '--- RHS Total ---'
            write(*,'(A,ES25.15)') 'R_u   = ', R_u(i,j,k)
            write(*,'(A,ES25.15)') 'R_v   = ', R_v(i,j,k)
            write(*,'(A,ES25.15)') 'R_t   = ', R_t(i,j,k)
            write(*,'(A,ES25.15)') 'R_L   = ', R_L(i,j,k)
            write(*,'(A)') '========================================='
         endif

         enddo
      enddo
   enddo
!$OMP END DO NOWAIT

!$OMP DO PRIVATE(T2x,T2y, T4x,T4y, T2xy)
do k = 0, N_levels
   do j = 1, N_phi
      do i = 1, N_lambda

         T2x        = Temp(i+1,j,k) - 2.0*Temp(i,j,k) + Temp(i-1,j,k)

         T2y        = Temp(i,j+1,k) - 2.0*Temp(i,j,k) + Temp(i,j-1,k)

         T4x        = Temp(i+2,j,k) - 4.0*Temp(i+1,j,k) + 6.0*Temp(i,j,k)      &
                                    - 4.0*Temp(i-1,j,k) + Temp(i-2,j,k)

         T4y        = Temp(i,j+2,k) - 4.0*Temp(i,j+1,k) + 6.0*Temp(i,j,k)      &
                                    - 4.0*Temp(i,j-1,k) + Temp(i,j-2,k)
 

         T2xy       = Temp(i-1,j-1,k) + Temp(i+1,j-1,k) + Temp(i-1,j+1,k)      &
                    + Temp(i+1,j+1,k) + 4.0*Temp(i,j,k)                        &
                    -2.0*(Temp(i-1,j,k) + Temp(i+1,j,k) + Temp(i,j-1,k)        &
                        + Temp(i,j+1,k) )

         R_t(i,j,k) = R_t(i,j,k) + a_dt*diff2*(T2x + T2y)                      &
                                 - a_dt*diff4*(T4x + T4y + T2xy)

         enddo
      enddo
   enddo
!$OMP END DO
!$OMP END PARALLEL

if( Iu == 1 ) call wrap(R_u, R_v, R_t)
end subroutine rhs_sources
