!
! This calculates the gradient of the modified geopotential P
!

subroutine gradP(P, P_x, P_y)
use grid
implicit none
real, dimension(i_start:i_end, j_start:j_end, 0:N_levels+1) :: P
real, dimension(i_start:i_end, j_start:j_end, N_levels)     :: P_x, P_y
real                                :: rdx, rdy
integer                             :: i, j, k

!$OMP PARALLEL DO PRIVATE(rdx,rdy)
do k = 1, N_levels
   do j = 1, N_phi
      rdx = 0.5*r_h1(j)/dlambda
      rdy = 0.5*r_h1(j)/dphi
      do i = 1, N_lambda
         P_x(i,j,k) = rdx*( P(i+1,j,k) - P(i-1,j,k) )
         P_y(i,j,k) = rdy*( (P(i,j+1,k) - P(i,j,k))*cos_phi_v(j)               &
                          + (P(i,j,k) - P(i,j-1,k))*cos_phi_v(j-1) )
         ! FORENSIC DEBUG
         if (i==1 .and. j==1 .and. k==1) then
            print*,"=== gradP DIAGNOSTICS at (1,1,1) ==="
            print*,"  P(1,0,1) =",P(1,0,1)
            print*,"  P(1,1,1) =",P(1,1,1)
            print*,"  P(1,2,1) =",P(1,2,1)
            print*,"  cos_phi_v(0) =",cos_phi_v(0)
            print*,"  cos_phi_v(1) =",cos_phi_v(1)
            print*,"  Forward diff = P(1,2,1) - P(1,1,1) =",P(1,2,1) - P(1,1,1)
            print*,"  Backward diff = P(1,1,1) - P(1,0,1) =",P(1,1,1) - P(1,0,1)
            print*,"  Forward term = (P(1,2,1)-P(1,1,1))*cos_phi_v(1) =",&
                   (P(1,2,1) - P(1,1,1))*cos_phi_v(1)
            print*,"  Backward term = (P(1,1,1)-P(1,0,1))*cos_phi_v(0) =",&
                   (P(1,1,1) - P(1,0,1))*cos_phi_v(0)
            print*,"  rdy =",rdy
            print*,"  P_y(1,1,1) =",P_y(1,1,1)
            print*,"======================================="
         endif
         enddo
      enddo
   enddo
!$OMP END PARALLEL DO

end subroutine gradP


! This version is the full pressure gradient

subroutine grad_full(P_x, P_y, Iu)
use params
use grid
use primary_fields,  only : P, log_ps, Temp
use reference_profs, only :  T_ref_p
implicit none
integer                           :: Iu
real, dimension(i_start:i_end, j_start:j_end, N_levels)   :: P_x, P_y
real, dimension(i_start:i_end, j_start:j_end)            :: L_x, L_y
real                              :: rdx, rdy
real                              :: T_p, T_e, T_w, T_n, T_s
real                              :: T_l, T_r, T_0
integer                           :: i, j, k

if( Iu == 1 ) then
      call gradP(P, P_x, P_y)
   else
      P_x = 0.0
      P_y = 0.0
   endif

! First calculate the staggered gradients


!$OMP PARALLEL DO PRIVATE(rdx,rdy)
do j = 0, N_phi
   rdx = 0.125/dlambda
   rdy = 0.125/dphi
   do i = 0, N_lambda
      L_x(i,j) = rdx*( log_ps(i+1,j) - log_ps(i,j) )
      L_y(i,j) = rdy*( log_ps(i,j+1) - log_ps(i,j) )*cos_phi_v(j)
      enddo
   enddo
!$OMP END PARALLEL DO

!$OMP PARALLEL DO PRIVATE(T_p,rdx, T_0,T_s,T_n,T_e,T_w, T_r, T_l)
do k = 1, N_levels
   T_p = 4.0*T_ref_p(k)
   do j = 1, N_phi
      rdx = r_h1(j)
      do i = 1, N_lambda
         T_0 = Temp(i,j,k) + Temp(i,j,k-1)
         T_s = T_0 + Temp(i,j-1,k) + Temp(i,j-1,k-1)
         T_n = T_0 + Temp(i,j+1,k) + Temp(i,j+1,k-1)
         T_w = T_0 + Temp(i-1,j,k) + Temp(i-1,j,k-1)
         T_e = T_0 + Temp(i+1,j,k) + Temp(i+1,j,k-1)

         T_r = (T_e - T_p)*L_x(i,j)
         T_l = (T_w - T_p)*L_x(i-1,j)

         P_x(i,j,k) = P_x(i,j,k) + rdx*(T_r + T_l)

         T_r = (T_n - T_p)*L_y(i,j)
         T_l = (T_s - T_p)*L_y(i,j-1)

         P_y(i,j,k) = P_y(i,j,k) + rdx*(T_r + T_l)

         enddo
      enddo
   enddo
!$OMP END PARALLEL DO

end subroutine grad_full
