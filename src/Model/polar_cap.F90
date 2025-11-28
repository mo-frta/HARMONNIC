
subroutine lap_polar_blend()
use params, only : N_phi
use grid,   only : dphi
use physical_constants, only: pi
use solver_params
implicit none
integer                     :: i, j, jj, jw
real                        :: w

jw = int((blend_width*pi/180.0)/dphi) + 1

do j = 1, jw
   w      = (1.0 + jw - j)/real(jw)
   w      = w**4
   jj     = N_phi + 1 - j

   lap_blend(j)  = (lap_max - lap_min)*w + lap_min

   lap_blend(jj) = lap_blend(j)

   enddo

end subroutine lap_polar_blend


subroutine fix_poles(T,N)
use params
use physical_constants, only: pi
use grid,              only : cos_lambda, sin_lambda, dlambda, dphi
use solver_params,     only : blend_width
use swap_halos
implicit none
integer                     :: N
real, dimension(HDIMS,N)    :: T
integer                     :: i, j, k, jj, jw
real                        :: T_np, T_sp
real                        :: A_np, A_sp, B_np, B_sp
real                        :: w, F_s, F_n
real                        :: dl
real, dimension(N_lambda)   :: Fs, Fn

! Estimate T at the two poles


dl = dlambda/pi

jw = int((blend_width*pi/180.0)/dphi) + 1

do j = 1, jw
   jj = N_phi + 1 - j
   w  = (j - 0.5)/real(jw)
   w  = (1.0 - w*w)**20.0

   do k = 1, N
      T_Sp = 0.0
      A_Sp = 0.0
      B_Sp = 0.0
      T_Np = 0.0
      A_Np = 0.0
      B_Np = 0.0
      do i = 1, N_lambda
         T_Sp = T_Sp + T(i,j,k)*dl
         A_Sp = A_Sp + T(i,j,k)*cos_lambda(i)*dl
         B_Sp = B_Sp + T(i,j,k)*sin_lambda(i)*dl

         T_Np = T_Np + T(i,jj,k)*dl
         A_Np = A_Np + T(i,jj,k)*cos_lambda(i)*dl
         B_Np = B_Np + T(i,jj,k)*sin_lambda(i)*dl

         enddo
      do i = 1, N_lambda
         F_s = 0.5*T_Sp + A_Sp*cos_lambda(i) + B_Sp*sin_lambda(i)
         F_n = 0.5*T_Np + A_Np*cos_lambda(i) + B_Np*sin_lambda(i)
         T(i,j,k)  = w*F_s + (1.0-w)*T(i,j,k)
         T(i,jj,k) = w*F_n + (1.0-w)*T(i,jj,k)
         enddo

      enddo
   enddo

call wrap(T,N)

end subroutine fix_poles
