subroutine update_fields()
use params
use grid, only : w_sigma_levs, deta, mh3_w
use primary_fields
use reference_profs, only : K_w, T_ref, T_ref_p
use sources, only : R_u_d, R_v_d, R_t_d
use swap_halos
implicit none
real, dimension(i_start:i_end, j_start:j_end, N_levels)    :: P_x, P_y
real                               :: P_eta, dTemp
real                               :: rdz, L, rdeta
integer                            :: i, j, k

! Update the horizontal velocity compoments

call gradP(P, P_x, P_y)

rdeta = 1.0/deta
!$OMP PARALLEL 
!$OMP DO PRIVATE(rdz, P_eta)
do k = 1, N_levels-1
   rdz = 1.0/(mh3_w(k))
   do j = 1, N_phi
      do i = 1, N_lambda
         u(i,j,k) = R_u_d(i,j,k) - alf_dt*P_x(i,j,k)
         v(i,j,k) = R_v_d(i,j,k) - alf_dt*P_y(i,j,k)

! Now the modified vertial velocity - store in etadot
! Also partially update Temp since it also uses dP/deta

         P_eta         = rdeta*(P(i,j,k+1) - P(i,j,k))
         etadot(i,j,k) = R_t_d(i,j,k) - K_w(k)*P_eta
         Temp(i,j,k)   = rdz*P_eta
         enddo
      enddo
   enddo
!$OMP END DO NOWAIT

! Update top and bottom

k = N_levels

!$OMP DO PRIVATE(dTemp, P_eta)
do j = 1, N_phi
   do i = 1, N_lambda
      u(i,j,k)      = R_u_d(i,j,k) - alf_dt*P_x(i,j,k)
      v(i,j,k)      = R_v_d(i,j,k) - alf_dt*P_y(i,j,k)

      P_eta         = 2.0*rdeta*(P(i,j,1) - P(i,j,0))
      etadot(i,j,0) = R_t_d(i,j,0) - K_w(0)*P_eta

      Temp(i,j,0)   = P_eta/mh3_w(0)
      log_ps(i,j)   = -alf_dt*etadot(i,j,0)

      P_eta         = 2.0*rdeta*(P(i,j,k+1) - P(i,j,k))
      etadot(i,j,k) = R_t_d(i,j,k) - K_w(k)*P_eta

      Temp(i,j,k)   = P_eta/mh3_w(k)

      etadot(i,j,k) = etadot(i,j,k) - sigma_top*etadot(i,j,0)
      etadot(i,j,0) = 0.0

! Now we have log_ps we can start correcting Temp

      dTemp         = 2.0*(T_ref_p(1) - T_ref(0))*rdeta/mh3_w(0)
      Temp(i,j,0)   = Temp(i,j,0) - dTemp*log_ps(i,j)
      dTemp         = 2.0*(T_ref(k) - T_ref_p(k))*rdeta/mh3_w(k)
      Temp(i,j,k)   = Temp(i,j,k) - dTemp*log_ps(i,j)
      enddo

   enddo
!$OMP END DO


! Finish off correcting temperature vertical velocity

!$OMP DO PRIVATE(dTemp,L)
do k = 1, N_levels-1
   dTemp = (T_ref_p(k+1) - T_ref_p(k))/(deta*mh3_w(k))
   L     = w_sigma_levs(k)/alf_dt
   do j = 1, N_phi
      do i = 1, N_lambda
         etadot(i,j,k) = etadot(i,j,k) + L*log_ps(i,j)
         Temp(i,j,k)   = Temp(i,j,k) - dTemp*log_ps(i,j)
         enddo
      enddo
   enddo
!$OMP END DO
!$OMP END PARALLEL

call wrap(u,v,etadot)
call etadot_at_p()
call wrap(log_ps)
call wrap(Temp,N_levels+1)

end subroutine update_fields
