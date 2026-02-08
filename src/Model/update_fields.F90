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
   integer :: loc(2)

   integer :: imax, jmax
   real :: temp_max
! Update the horizontal velocity compoments

call gradP(P, P_x, P_y)

! FORENSIC DEBUG
print*,"=== UPDATE_FIELDS ==="
print*,"  R_v_d(1,1,1) =",R_v_d(1,1,1)
print*,"  P(1,1,1) =",P(1,1,1)
print*,"  P_y(1,1,1) =",P_y(1,1,1)
print*,"  alf_dt =",alf_dt

print *, ''
print *, '=== FORTRAN UPDATE_FIELDS: Initial P state ==='
print *, 'P(1,1,0:2) = ', P(1,1,0:2)
print *, 'P(1,1,N_levels-1:N_levels+1) = ', P(1,1,N_levels-1:N_levels+1)
print *, 'P range: [', minval(P), ',', maxval(P), ']'
print *, ''

rdeta = 1.0/deta
!!$OMP PARALLEL 
!!$OMP DO PRIVATE(rdz, P_eta)
do k = 1, N_levels-1
   rdz = 1.0/(mh3_w(k))
   do j = 1, N_phi
      do i = 1, N_lambda
         u(i,j,k) = R_u_d(i,j,k) - alf_dt*P_x(i,j,k)
         v(i,j,k) = R_v_d(i,j,k) - alf_dt*P_y(i,j,k)
         
         ! FORENSIC DEBUG: Updated v
         if (i==1 .and. j==1 .and. k==1) then
            print*,"  v(1,1,1) = R_v_d - alf_dt*P_y =",v(1,1,1)
            print*,"    =",R_v_d(1,1,1)," -",alf_dt*P_y(1,1,1)
         endif

! Now the modified vertial velocity - store in etadot
! Also partially update Temp since it also uses dP/deta

         P_eta         = rdeta*(P(i,j,k+1) - P(i,j,k))
         etadot(i,j,k) = R_t_d(i,j,k) - K_w(k)*P_eta
         Temp(i,j,k)   = rdz*P_eta
         enddo
      enddo
      ! DEBUG for k  levels
print *, 'UPDATE_FIELDS k=:', k
print *, '  P(k)=', P(1,1,k), ' P(k+1)=', P(1,1,k+1)
print *, '  P_eta=', P_eta
print *, '  rdz=', rdz, ' mh3_w=', mh3_w(k)
print *, '  R_t_d(k) at (1,1)=', R_t_d(1,1,k)
print *, '  R_t_d(k) range: [', minval(R_t_d(:,:,k)), ',', maxval(R_t_d(:,:,k)), ']'
print *, '  K_w(k)=', K_w(k)
print *, '  Temp from P_eta at (1,1)=', Temp(1,1,k)
print *, '  Temp(k) range: [', minval(Temp(:,:,k)), ',', maxval(Temp(:,:,k)), ']'
   ! Print location of max Temp and corresponding P_eta, P values
   temp_max = maxval(Temp(:,:,k))
   loc = maxloc(Temp(:,:,k))
   imax = loc(1)
   jmax = loc(2)
   print *, '  Temp(k) max at (i,j)=', imax, jmax, ' value=', temp_max
   print *, '  P_eta at max Temp=', P_eta
   print *, '  P at k=', P(imax,jmax,k), ' P at k+1=', P(imax,jmax,k+1)
   enddo
!!$OMP END DO NOWAIT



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

! DEBUG boundaries (outside OpenMP)
print *, ' etadot -> log_ps'
print *, ' R_t_d(1,1,1)= ', R_t_d(1,1,0), 'K_w(0) = ', K_w(0), 'P_eta =', 2.0*rdeta*(P(1,1,1) - P(1,1,0))

print *, 'UPDATE_FIELDS k=0 (surface):'
print *, '  P(0) at (1,1)=', P(1,1,0), ' P(1)=', P(1,1,1)
print *, '  P(0) range: [', minval(P(:,:,0)), ',', maxval(P(:,:,0)), ']'
print *, '  P_eta_surface at (1,1)=', 2.0*rdeta*(P(1,1,1) - P(1,1,0)), rdeta, P(1,1,1), P(0,0,0)
print *, '  K_w(0)=', K_w(0), ' mh3_w(0)=', mh3_w(0)
print *, '  etadot(0) at (1,1)=', etadot(1,1,0)
print *, '  etadot(0) range: [', minval(etadot(:,:,0)), ',', maxval(etadot(:,:,0)), ']'
print *, '  Temp(0) from P_eta at (1,1)=', Temp(1,1,0)
print *, '  Temp(0) range: [', minval(Temp(:,:,0)), ',', maxval(Temp(:,:,0)), ']'
print *, '  log_ps at (1,1)=', log_ps(1,1)
print *, '  log_ps range: [', minval(log_ps), ',', maxval(log_ps), ']'
print *, 'UPDATE_FIELDS k=N_levels (top):'
print *, '  P(k) at (1,1)=', P(1,1,k), ' P(k+1)=', P(1,1,k+1)
print *, '  P(k) range: [', minval(P(:,:,k)), ',', maxval(P(:,:,k)), ']'
print *, '  P_eta_top at (1,1)=', 2.0*rdeta*(P(1,1,k+1) - P(1,1,k)), rdeta, P(1,1,k), P(1,1,k+1)
print *, '  K_w(k)=', K_w(k), ' mh3_w(k)=', mh3_w(k)
print *, '  Temp(k) from P_eta at (1,1)=', Temp(1,1,k)
print *, '  Temp(k) range: [', minval(Temp(:,:,k)), ',', maxval(Temp(:,:,k)), ']'
print *, 'UPDATE_FIELDS after T_ref corrections:'
print *, '  Temp(0) at (1,1)=', Temp(1,1,0), ' Temp(k)=', Temp(1,1,k)
print *, '  Temp(0) range: [', minval(Temp(:,:,0)), ',', maxval(Temp(:,:,0)), ']'
print *, '  Temp(k) range: [', minval(Temp(:,:,k)), ',', maxval(Temp(:,:,k)), ']'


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

! === DIAGNOSTIC OUTPUT FOR COMPARISON ===
print *, ''
print *, '=== FORTRAN UPDATE FIELDS FINAL ==='
print *, 'Boundaries at (1,1):'
print *, '  Temp(0)=', Temp(1,1,0), ' Temp(N_levels)=', Temp(1,1,N_levels)
print *, '  P(0)=', P(1,1,0), ' P(N_levels+1)=', P(1,1,N_levels+1)
print *, '  log_ps(1,1)=', log_ps(1,1)
print *, 'Field ranges:'
print *, '  u: [', minval(u), ',', maxval(u), ']'
print *, '  v: [', minval(v), ',', maxval(v), ']'
print *, '  Temp: [', minval(Temp), ',', maxval(Temp), ']'
print *, '  log_ps: [', minval(log_ps), ',', maxval(log_ps), ']'
print *, '  etadot: [', minval(etadot), ',', maxval(etadot), ']'
print *, ''

end subroutine update_fields
