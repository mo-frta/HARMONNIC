
   subroutine p_grad(T,P)
   use params
   use grid
   use primary_fields,     only : P_lambda, P_phi 
   use physical_constants, only : Cp
   implicit none
   real,     dimension(i_start:i_end, j_start:j_end)  :: T, P
   integer                     :: i, j, k
   real                        :: Tav, p_diff
   real                        :: rdx, rdy, r_dx, r_dy

   rdx = 0.5*Cp/dlambda
   rdy = 0.5*Cp/dphi

   r_dy = r_h2*rdy
   
   do k = 1, N_levels
      do j = 1, N_phi
         r_dx = rdx*r_h1(j)
         do i = 0, N_lambda
            Tav             = T(i,j,k) + T(i+1,j,k)
            p_diff          = P(i+1,j,k) - P(i,j,k)
            P_lambda(i,j,k) = r_dx*Tav*P_diff

            Tav             = T(i,j,k) + T(i,j+1,k)
            p_diff          = (P(i,j+1,k) - P(i,j,k))*cos_phi_v(j)
            P_phi(i,j,k)    = r_dy*Tav*P_diff

            enddo
         enddo

      j = 0
      do i = 0, N_lambda

         Tav             = T(i,j,k) + T(i,j+1,k)
         p_diff          = (P(i,j+1,k) - P(i,j,k))*cos_phi_v(j)
         P_phi(i,j,k)    = r_dy*Tav*P_diff

         enddo
      enddo

   end subroutine p_grad


   subroutine divergence(u, v, w)
   use params
   use grid
   use primary_fields,     only : div_u
   implicit none
   real,    dimension(i_start:i_end, j_start:j_end)   :: u, v, w
   real                        :: rdx, rdy, rdz
   real                        :: du, dv, dw
   real                        :: d_l, d_r, vj, uj
   integer                     :: i, j, k

   rdx = 0.5/dlambda
   rdy = 0.5/dphi
   rdz = 0.5/deta

   do k = 1, N_levels

! Do horizontal part first

      do j = 1, N_phi
         do i = 1, N_lambda

! For u,v, due to the cos(phi) factors, average then difference

            uj  = u(i,j,k)/G_eta(i,j,k)
            vj  = v(i,j,k)/G_eta(i,j,k)

            d_r = u(i+1,j,k)/G_eta(i+1,j,k) + uj
            d_l = uj + u(i-1,j,k)/G_eta(i-1,j,k)

            du  = (d_r - d_l)*rdx


            d_r = v(i,j+1,k)/G_eta(i,j+1,k) + vj
            d_l = vj + v(i,j-1,k)/G_eta(i,j-1,k)

            dv  = (d_r*cos_phi_v(j) - d_l*cos_phi_v(j-1))*rdy

            div_u(i,j,k) = (du + dv)*r_h1(j)

            enddo
         enddo

! Now do vertical : boundary conditions on top and bottom
! need doing separately

      if( k > 1 .and. k < N_levels ) then
            do j = 1, N_phi
               do i = 1, N_lambda
                  d_r = w(i,j,k+1)/G_eta(i,j,k+1) + w(i,j,k)/G_eta(i,j,k)
                  d_l = w(i,j,k)/G_eta(i,j,k) + w(i,j,k-1)/G_eta(i,j,k-1)
                  dw  = (d_r - d_l)*rdz
                  div_u(i,j,k) = G_eta(i,j,k)*( div_u(i,j,k) + dw)
                  enddo
               enddo
         else
            if( k == 1 ) then
                  do j = 1, N_phi
                     do i = 1, N_lambda
                        d_r = w(i,j,k+1)/G_eta(i,j,k+1) + w(i,j,k)/G_eta(i,j,k)
                        d_l = 0.0
                        dw  = (d_r - d_l)*rdz
                        div_u(i,j,k) = G_eta(i,j,k)*( div_u(i,j,k) + dw)
                        enddo
                     enddo
               else
                  do j = 1, N_phi
                     do i = 1, N_lambda
                        d_r = 0.0
                        d_l = w(i,j,k)/G_eta(i,j,k) + w(i,j,k-1)/G_eta(i,j,k-1)
                        dw  = (d_r - d_l)*rdz
                        div_u(i,j,k) = G_eta(i,j,k)*( div_u(i,j,k) + dw)
                        enddo
                     enddo
               endif
         endif
      enddo

 
   end subroutine divergence
