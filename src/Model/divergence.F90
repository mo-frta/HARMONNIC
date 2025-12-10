   subroutine div_u(u,v,w, div)
   use params
   use grid
   implicit none
   real, dimension(i_start:i_end, j_start:j_end, N_levels)   :: u, v
   real, dimension(i_start:i_end, j_start:j_end, 0:N_levels) :: w
   real, dimension(i_start:i_end, j_start:j_end, N_levels)   :: div
   real                              :: du, dv, dw
   real                              :: rdx, rdy, rdz
   integer                           :: i, j, k

! Note w term already scaled by h_3 !

   rdx = 0.5/dlambda
   rdy = 0.5/dphi

!$OMP PARALLEL DO PRIVATE(rdz, du,dv,dw)
   do k = 1, N_levels
      rdz = 1.0/(deta*h3_p(k))
      do j = 1, N_phi
         do i = 1, N_lambda
            du = ( u(i+1,j,k) - u(i-1,j,k) )*rdx

            dv = ( (v(i,j+1,k) + v(i,j,k))*cos_phi_v(j)                        &
                 - (v(i,j-1,k) + v(i,j,k))*cos_phi_v(j-1) )*rdy

            dw = ( w(i,j,k) - w(i,j,k-1) )*rdz

            div(i,j,k) = r_h1(j)*(du + dv ) + dw
            enddo
         enddo
      enddo
!$OMP END PARALLEL DO
   
   end subroutine div_u
