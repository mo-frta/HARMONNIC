
subroutine set_helm_coefs()
use grid
use physical_constants, only : Cp, gamma
use primary_fields
use helm_matrix
implicit none
integer                      :: i, j, k
real                         :: rdeta, hm_b
real                         :: C_x, C_y

rdeta = 0.5*alf_dt/deta

call divergence(u,v,etadot)

do k = 1, N_levels
   if( k > 1 .and. k < N_levels ) then
         do j = 1, N_phi
            do i = 1, N_lambda
               Hm_thta(i,j,k) = rdeta*(thta(i,j,k+1)  - thta(i,j,k-1))
               Hm_pi(i,j,k)   = rdeta*(Exner(i,j,k+1) - Exner(i,j,k-1))
               enddo
            enddo
      else
         if( k == 1 ) then
               do j = 1, N_phi
                  do i = 1, N_lambda
                     Hm_thta(i,j,k) = rdeta*(thta(i,j,k+1)  - thta(i,j,k))
                     Hm_pi(i,j,k)   = rdeta*(Exner(i,j,k+1) - Exner(i,j,k))
                     enddo
                  enddo
            else
               do j = 1, N_phi
                  do i = 1, N_lambda
                     Hm_thta(i,j,k) = rdeta*(thta(i,j,k)  - thta(i,j,k-1))
                     Hm_pi(i,j,k)   = rdeta*(Exner(i,j,k) - Exner(i,j,k-1))
                     enddo
                  enddo
            endif
      endif

   do j = 1, N_phi
      do i = 1, N_lambda
         Hm_dg(i,j,k) = 1.0 + alf_dt*div_u(i,j,k)/gamma
         Hm_b         = Cp*G_eta(i,j,k)*Hm_pi(i,j,k)/alf_dt
         Hm_ck(i,j,k) = 1.0/max(-Hm_b*Hm_thta(i,j,k), hm_tol)
         Hm_dv(i,j,k) = alf_dt/gamma*exner(i,j,k) * G_eta(i,j,k) *r_h1(j)
         enddo
      enddo
   enddo

do k = 1, N_levels
   do j = 1, N_phi
      C_x = Cp*alf_dt*r_h1(j)/dlambda
      do i = 0, N_lambda
         Hm_u(i,j,k) = C_x*(thta(i,j,k) + thta(i+1,j,k))                      &
                          /(G_eta(i,j,k) + G_eta(i+1,j,k) )
         enddo
      enddo
   enddo

do k = 1, N_levels
   do j = 0, N_phi
      C_y = Cp*alf_dt*r_h2/dphi
      do i = 1, N_lambda
         Hm_v(i,j,k) = C_y*(thta(i,j,k) + thta(i,j+1,k))*cos_phi_v(j)         &
                          /(G_eta(i,j,k) + G_eta(i,j+1,k) )
         enddo
      enddo
   enddo

rdeta = 0.25*Cp/deta

do k = 1, N_levels-1
   do j = 1, N_phi
      do i = 1, N_lambda
         Hm_w(i,j,k) = rdeta*(thta(i,j,k) + thta(i,j,k+1))                     &
                      *(Hm_Ck(i,j,k) + Hm_Ck(i,j,k+1))
         enddo
      enddo
   enddo


end subroutine set_helm_coefs


! This routine calculates the "staggered" pressure
! gradient for the solver - so it looks like a C-grid

subroutine helm_p_grad(p)
use grid
use primary_fields
use physical_constants
use helm_matrix
implicit none
real,   dimension(HDIMS)     :: p
integer                      :: i, j, k


! These are boundary conditions - this could be done 
! once at startup as long as they are not overwriten

dP_dz(:,:,0)        = 0.0
dP_dz(:,:,N_levels) = 0.0


! Note these are on a staggered grid!
! Since this is only used by the solver we absorb the
! factor of 1/G_eta into the definition since it saves
! doing the division later.

do k = 1, N_levels
   do j = 1, N_phi
      do i = 0, N_lambda
         dP_dx(i,j,k) = Hm_u(i,j,k)*( p(i+1,j,k) - p(i,j,k) )
         enddo
      enddo

   do j = 0, N_phi
      do i = 1, N_lambda
         dP_dy(i,j,k) = Hm_v(i,j,k)*( p(i,j+1,k) - p(i,j,k) )
         enddo
      enddo

   if( k < N_levels ) then
      do j = 1, N_phi
         do i = 1, N_lambda
            dP_dz(i,j,k) = Hm_w(i,j,k)*( p(i,j,k+1) - p(i,j,k-1) )
            enddo
         enddo
      endif

   enddo

end subroutine helm_p_grad


! This routine calculates the divergence of the pressure
! (staggered) pressure gradient for the solver

subroutine helm_divu()
use grid
use primary_fields
use physical_constants
use helm_matrix
implicit none
real                         :: rdx, rdy, rdz
real                         :: du, dv, dw
integer                      :: i, j, k

rdy = alf_dt*r_h2/dphi
rdz = alf_dt/deta

! This uses the staggered version of the gradients - so the
! Laplacian looks like the C-grid version. Note also we've
! already divided by G_eta in the definitiions of Hm_u, Hm_v
! and Hm_w.

rdx = 1.0/dlambda
rdy = 1.0/dphi
rdz = 1.0/deta
do k = 1, N_levels
   do j = 1, N_phi
      do i = 1, N_lambda
         du          = rdx*(dP_dx(i,j,k) - dP_dx(i-1,j,k))
         dv          = rdy*(dP_dy(i,j,k) - dP_dy(i,j-1,k))
         dw          = rdz*(dP_dz(i,j,k) - dP_dz(i,j,k-1))

         hm_divu(i,j,k) = Hm_dv(i,j,k)*(du + dv + dw)
         enddo
      enddo
   enddo

end subroutine helm_divu


subroutine calc_Ax(Ax,x)
use grid
use helm_matrix
use swap_halos
implicit none
real, dimension(HDIMS)       :: x, Ax
integer                      :: i, j, k

call wrap(x)
call helm_p_grad(x)
call helm_divu()

do k = 1, N_levels
   do j = 1, N_phi
      do i = 1, N_lambda
         Ax(i,j,k) = Hm_dg(i,j,k)*x(i,j,k) - hm_divu(i,j,k)
         enddo
      enddo

   if( k > 1 .and. k < N_levels ) then
         Ax(i,j,k) = Ax(i,j,k) - Hm_pi(i,j,k)*(                                &
                     (G_eta(i,j,k) + G_eta(i,j,k+1))*Hm_w(i,j,k)               &
                    *(x(i,j,k+1) - x(i,j,k))                                   &
                   + (G_eta(i,j,k) + G_eta(i,j,k-1))*Hm_w(i,j,k-1)             &
                    *(x(i,j,k) - x(i,j,k-1)) )
      else
         if( k == 1 ) then
                Ax(i,j,k) = Ax(i,j,k) - Hm_pi(i,j,k)*(                         &
                           (G_eta(i,j,k) + G_eta(i,j,k+1))*Hm_w(i,j,k)         &
                          *(x(i,j,k+1) - x(i,j,k)))
            else
               Ax(i,j,k) = Ax(i,j,k) - Hm_pi(i,j,k)*(                          &
                           (G_eta(i,j,k) + G_eta(i,j,k-1))*Hm_w(i,j,k-1)       &
                          *(x(i,j,k) - x(i,j,k-1)) )
            endif
      endif
   enddo

end subroutine calc_Ax
