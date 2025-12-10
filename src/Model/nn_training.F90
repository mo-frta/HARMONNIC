subroutine train_model()
use nn_mod
use module_control, only: NN_FILE_PATH
implicit none
integer                        :: sample, epoch, dat_samp
integer, allocatable           :: data_list(:)
integer                        :: k
real                           :: err, total_error, grad_err
real                           :: error_norm
real                           :: b1, b2, lr_sc

real, external                 :: calc_error

allocate( data_list(n_train) )

error_norm = 1.0
print*," Starting training loop"
do epoch = 1, number_epochs

! if using the adam optimiser alter the 
! learning rate

   if( adam_optimiser ) then
      b1    = 0.999
      b2    = 0.9
      b1    = sqrt( 1.0 - b1**epoch )
      b2    = 1.0 - b2**epoch
      lr_sc = lr*b1/b2
      call set_hyper_parameter(learning_rate = lr_sc )
      endif

! Need to go through sample list in a random order
! but also ensure we use all of them

   data_list = shuffle(n_train)

   total_error = 0.0
   grad_err    = 0.0
   do sample = 1, n_train
      dat_samp = data_list(sample)
      call copy_sample(dat_samp)

      call neural_forcing()
      call step_model()

      err = calc_error(dat_samp)
      total_error = total_error + err

! These are the points we will apply backpropagation to

      call rand_grid_pnts()

! copy back the initial condition so we can calculate the 
! error vector and also reset the neural nets internal
! values for us in backpropagation

      call copy_sample(dat_samp)
      call zero_deltas(nnet)
      do k = 1, num_ij_vals
         call copy_to_nn(ij_vals(1,k), ij_vals(2,k))
         call error_vector(dat_samp, k)
         call backpropagation(nnet, X_in, dE)
         enddo
      grad_err = max(grad_err, update_network(nnet))
      print*,epoch,"sample ",sample, " is ",dat_samp, err, grad_err
      enddo
if( epoch == 1 ) error_norm = total_error
total_error = total_error/error_norm

print*,"Total Error is ", epoch, total_error, grad_err

   if( save_frequency > 0 .and. mod(epoch,save_frequency) == 0 ) then
      call write_network(nnet, NN_FILE_PATH, overwrite=.true.)
      endif

   enddo

call write_network(nnet, NN_FILE_PATH, overwrite=.true.)

contains
   subroutine rand_grid_pnts()
   use params, only : N_lambda, N_phi, N_levels
   use primary_fields
   implicit none
   integer                   :: l, k, i,j
   real                      :: rnd(2)

! Should really make sure theres no duplication

   do l = 1, num_ij_vals
      call random_number(rnd)
!     i = N_lambda*rnd(1) + 1
!     j = N_phi*rnd(2) + 1

      i = N_lambda*rnd(1)/2 + 1
      j = l
      if( l > N_phi ) then
         j = j - N_phi
         i = i + N_lambda/2
         endif

      ij_vals(1,l) = i
      ij_vals(2,l) = j

! Save predicted values

      k = N_levels+1
      L_pred(l)   = log_ps(i,j)
      T_pred(0,l) = Temp(i,j,0)
      P_pred(0,l) = P(i,j,0)
      P_pred(k,l) = P(i,j,k)
      do k = 1, N_levels
         u_pred(k,l) = u(i,j,k)
         v_pred(k,l) = v(i,j,k)
         w_pred(k,l) = etadot(i,j,k)
         T_pred(k,l) = Temp(i,j,k)
         P_pred(k,l) = P(i,j,k)
         enddo
      enddo
  
   end subroutine rand_grid_pnts

end subroutine train_model

function calc_error(samp)
use primary_fields
use nn_mod
use non_dim_scalings
implicit none
real, parameter              :: u_sc = 10.0
real, parameter              :: v_sc = 10.0
real, parameter              :: w_sc = 1.0
real, parameter              :: L_sc = 1.0
real, parameter              :: P_sc = 0.1
real, parameter              :: T_sc = 1.0

real                         :: calc_error
integer                      :: samp
real                         :: u_err, v_err, w_err
real                         :: L_err, P_err, T_err
real                         :: err_scale
integer                      :: i, j, k

calc_error  = 0.0

err_scale = 1.0/(N_phi*N_lambda*N_phi)

k = N_levels+1
do j = 1, N_phi
   do i = 1, N_lambda
      L_err =  L_sc*(l_truth(i,j,samp) - log_ps(i,j))**2
      P_err = (P_truth(i,j,0,samp) - P(i,j,0))**2
      P_err = P_sc*(P_err + (P_truth(i,j,k,samp) - P(i,j,k))**2)
      T_err = T_sc*(T_truth(i,j,0,samp) - Temp(i,j,0))**2

      calc_error = calc_error + L_err + P_err + T_err
      calc_error = calc_error + T_err
      enddo
   enddo

do k = 1, N_levels
   do j = 1, N_phi
      do i = 1, N_lambda
         u_err = u_sc*(u_truth(i,j,k,samp) - u(i,j,k))**2
         v_err = v_sc*(v_truth(i,j,k,samp) - v(i,j,k))**2
         w_err = w_sc*(w_truth(i,j,k,samp) - etadot(i,j,k))**2

         P_err = P_sc*(P_truth(i,j,k,samp) - P(i,j,k))**2
         T_err = T_sc*(T_truth(i,j,k,samp) - Temp(i,j,k))**2

         calc_error = calc_error + u_err + v_err + w_err
         calc_error = calc_error + T_err + P_err
         calc_error = calc_error + u_err + v_err + T_err
         enddo
      enddo
   enddo

calc_error = err_scale * calc_error

end function calc_error

subroutine error_vector(samp, kij)
use nn_mod
use grid, only : deta, mh3_w, cos_phi
implicit none
integer                         :: samp, kij
real,   parameter               :: P_scale = 1.0
real,   dimension(0:N_levels+1) :: dP
real                            :: dz
integer                         :: i,j, kk, k, l


i = ij_vals(1,kij)
j = ij_vals(2,kij)

! This needs to be in the same order as the output
! until we add AD

dP(0) = P_pred(0,kij) - P_truth(i,j,0,samp)

dE(1) = dE_scale*(T_pred(0,kij) - T_truth(i,j,0,samp))
kk    = 1
do k = 1, N_levels
   dE(kk+1) = u_pred(k,kij) - u_truth(i,j,k,samp)
   dE(kk+2) = v_pred(k,kij) - v_truth(i,j,k,samp)
   dE(kk+3) = dE_scale*(T_pred(k,kij) - T_truth(i,j,k,samp))
   kk       = kk + 3

   dP(k)    = P_pred(k,kij) - P_truth(i,j,k,samp)
   enddo
dP(k) = P_pred(k,kij) - P_truth(i,j,k,samp)

! We now need to add the changes to P to the error vector
! terms corresponding to the S_T terms

do k = 0, N_levels
   dz = P_scale*dE_scale*mh3_w(k)*deta*dP(k+1)
   if( k == 0 .or. k == N_levels ) dz = 0.5*dz
   kk = 1
   do l = 0, N_levels
      if( l >= k ) dE(kk+3) = dE(kk+3) + dz
      kk = kk + 3
      enddo
   enddo

dE = dE*cos_phi(j)

end subroutine error_vector
