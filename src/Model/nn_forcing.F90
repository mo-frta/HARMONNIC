   subroutine neural_forcing()
   use nn_mod
   use phys_forcing
   implicit none
   integer                     :: i, j, k, kk

! These are chosen to make the output of the 
! neural net be around unity

S_u =0.0
S_v =0.0
S_t =0.0

   do j = 1, N_phi
      do i = 1, N_lambda
         call copy_to_nn(i,j)

         S_T(i,j,0) = Y_out(1)*St_sd + St_mn
         kk = 1
         do k = 1, N_levels
            S_u(i,j,k) = Y_out(kk+1)*Su_sd + Su_mn
            S_v(i,j,k) = Y_out(kk+2)*Sv_sd + Sv_mn
            S_T(i,j,k) = Y_out(kk+3)*St_sd + St_mn
            kk = kk + 3
            enddo
         enddo
      enddo 
print*,"u ",minval(S_u), maxval(S_u)
print*,"v ",minval(S_v), maxval(S_v)
print*,"T ",minval(S_t), maxval(S_t)
   end subroutine neural_forcing
