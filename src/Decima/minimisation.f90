
! This is the cost function - not used for
! anything other than testing

   function nn_cost(nn, X_test, Y_test)
   implicit none
   real                                    :: nn_cost
   type(neural_net)                        :: nn
   real                                    :: X_test(:,:)
   real                                    :: Y_test(:,:)
   real, allocatable, dimension(:)         :: x_in, y_out
   real                                    :: inner_prod
   real                                    :: local_cost, global_cost
   integer                                 :: number_samples
   integer                                 :: t, k
   logical                                 :: error_check

   number_samples = size(x_test,2)

   error_check    = .false.

   if( number_samples /= size(y_test,2) ) then
      print*,"Number of samples in training inputs"
      print*,"not equal to the number of outputs"
      print*,"Samples in  :",number_samples
      print*,"Samples out :",size(y_test,2)
      error_check = .true.
      endif

   if( size(x_test,1) /= nn%number_inputs ) then
      print*,"Number of inputs in sample set does not match"
      print*,"the that of the neural nets input layer"
      print*,"Inputs are ", size(x_test,1)
      print*,"Expecting  ", nn%number_inputs
      error_check = .true.
      endif

   if( size(y_test,1) /= nn%number_outputs ) then
      print*,"Number of ouputs in sample set does not match"
      print*,"the that of the neural nets output layer"
      print*,"Outputs is  ", size(y_test,1)
      print*,"Expecting   ", nn%number_outputs
      error_check = .true.
      endif

   if( error_check ) stop

   allocate( x_in(nn%number_inputs) )
   allocate( y_out(nn%number_outputs) )

   local_cost = 0.0

   do t = 1, number_samples
      x_in(:) = X_test(:,t)
      call network_output(nn, x_in, y_out)

      select case(min_function)
         case(least_squares)
            inner_prod = 0.0
            do k = 1, nn%number_outputs
               inner_prod = inner_prod + ( y_out(k) - Y_test(k,t) )**2
               enddo
         case(cross_entropy)
            inner_prod = 0.0
            do k = 1, nn%number_outputs
               inner_prod = inner_prod - Y_test(k,t)*log(y_out(k))             &
                            - (1.0 - Y_test(k,t))*log(1.0 - y_out(k))
               enddo
         case(user_cost)
            inner_prod = nn_cost_fn(x_in, y_out, Y_test(:,t) )
      end select

      local_cost = local_cost + inner_prod
      enddo

   local_cost = local_cost/real(number_samples*number_pes)

   global_cost = local_cost

   nn_cost = global_cost
 
   deallocate(x_in, y_out)

   end function nn_cost


! This routine is used to calculate and store
! the components of the gradient of the cost function
! for use in the stochatic gradient descent algorithm

   subroutine grad_cost(nn, X_test, Y_test, mini_batches, batch_to_do,         &
                        batch_size, number_batches, last_batch_size)
   implicit none
   real                                    :: X_test(:,:)
   real                                    :: Y_test(:,:)
   type(neural_net)                        :: nn
   integer                                 :: batch_size, batch_to_do
   integer                                 :: number_batches
   integer                                 :: last_batch_size
   integer                                 :: mini_batches(:,:)

   real, allocatable, dimension(:)         :: x_in, y_out, yt
   real                                    :: inner_prod
   integer                                 :: b, t, i, j, k, l, m, n
   integer                                 :: bat_num, bat_size

   allocate( x_in(nn%number_inputs) )
   allocate( y_out(nn%number_outputs), yt(nn%number_outputs) )

   if( batch_to_do == number_batches ) then
         bat_size = last_batch_size
      else
         bat_size = batch_size
      endif

   call zero_deltas(nn)

   do b = 1, bat_size
      t = mini_batches(b, batch_to_do)
      x_in(:) = X_test(:,t)
      if( drop_out ) call drop_neurons(nn)
      call network_output(nn, x_in, y_out)

      select case(min_function)
         case(least_squares)
            do k = 1, nn%number_outputs
               yt(k) = y_out(k) - Y_test(k,t)
               enddo
         case(cross_entropy)
            do k = 1, nn%number_outputs
               yt(k) = -Y_test(k,t)/y_out(k)                                   &
                       + (1.0 - Y_test(k,t))/(1.0 - y_out(k))
               enddo
         case(user_cost)
            call nn_cost_deriv(yt, x_in, y_out, Y_test(:,t) )
      end select

      call backpropagation(nn, x_in, yt)

      enddo

   deallocate(x_in, y_out)

   end subroutine grad_cost


! This is the main function used to differentiate the
! neural net for use in gradient descent

   subroutine backpropagation(nn, x, dE)
   implicit none
   type(neural_net)                        :: nn
   real                                    :: x(:), dE(:)
   real                                    :: dw
   real, allocatable, dimension(:)         :: del_l, del_m1
   integer                                 :: n, m, k, l

   allocate( del_l(nn%max_num_neurons), del_m1(nn%max_num_neurons) )

! This is the output layer

   l = nn%number_layers

   do n = 1, nn%layer(l)%number_neurons
      del_l(n) = dE(n)*nn%layer(l)%neuron(n)%deriv

      nn%layer(l)%neuron(n)%delta_bias                                         &
                 = nn%layer(l)%neuron(n)%delta_bias + del_l(n)
      enddo

      if( l > 1 ) then
            do n = 1, nn%layer(l)%number_neurons
               do k = 1, nn%layer(l)%number_inputs
                  dw = del_l(n)*nn%layer(l-1)%neuron(k)%state

                  nn%layer(l)%neuron(n)%delta_wght(k)                          &
                             =   nn%layer(l)%neuron(n)%delta_wght(k) + dw
      
               enddo
            enddo
         else
            do n = 1, nn%layer(l)%number_neurons
               do k = 1, nn%layer(l)%number_inputs
                  dw = del_l(n)*x(k)

                  nn%layer(l)%neuron(n)%delta_wght(k)                          &
                             =   nn%layer(l)%neuron(n)%delta_wght(k) + dw
                  enddo
               enddo
         endif

! Now loop backwards finding values in prior layers

   do l = nn%number_layers-1, 1, -1
      do n = 1, nn%layer(l)%number_neurons
         del_m1(n) = 0.0
         do k = 1, nn%layer(l+1)%number_neurons
            del_m1(n) = del_m1(n) + del_l(k)*nn%layer(l+1)%neuron(k)%weight(n)
            enddo
         del_m1(n) = del_m1(n) * nn%layer(l)%neuron(n)%deriv

         nn%layer(l)%neuron(n)%delta_bias                                      &
                    = nn%layer(l)%neuron(n)%delta_bias + del_m1(n)
         enddo

      if( l > 1 ) then
            do n = 1, nn%layer(l)%number_neurons
               do k = 1, nn%layer(l)%number_inputs
                  dw = del_m1(n)*nn%layer(l-1)%neuron(k)%state

                  nn%layer(l)%neuron(n)%delta_wght(k)                          &
                             =   nn%layer(l)%neuron(n)%delta_wght(k) + dw
                  enddo
               enddo
         else
            do n = 1, nn%layer(l)%number_neurons
               do k = 1, nn%layer(l)%number_inputs
                  dw = del_m1(n)*x(k)

                  nn%layer(l)%neuron(n)%delta_wght(k)                          &
                             =   nn%layer(l)%neuron(n)%delta_wght(k) + dw
                  enddo
               enddo

            endif

      if( l > 1 ) then
         do n = 1, nn%layer(l)%number_neurons
            del_l(n) = del_m1(n)
            enddo
         endif

      enddo

   deallocate( del_l, del_m1 )

   end subroutine backpropagation


! Once the derivatives for the current batch have been
! accumulated we can update the network parameters.

   function update_network(nn)
   implicit none
   real                                    :: alf, bet, a_alf, a_bet
   type(neural_net)                        :: nn
   real                                    :: update_network
   real                                    :: err, correction, lr, sc
   real                                    :: sq
   integer                                 :: l, n, m

   if( grad_clipping ) call nn_clip_gradients(nn)

   alf  = mom_parameter
   bet  = 1.0-alf

   a_alf = adam_parameter
   a_bet = 1.0 - a_alf

   err  = 0.0

   do l = 1, nn%number_layers
      if( adam ) then
            do n = 1, nn%layer(l)%number_neurons
               correction =   bet*nn%layer(l)%neuron(n)%delta_bias             &
                            + alf*nn%layer(l)%neuron(n)%delta_bias_prev

               sq         = nn%layer(l)%neuron(n)%delta_bias
               sq         = sq**2

               sq          = a_bet*sq + a_alf*nn%layer(l)%neuron(n)%db_sq
               nn%layer(l)%neuron(n)%db_sq = sq

               lr         = lrate/sqrt( eps_sq + sq )
               nn%layer(l)%neuron(n)%bias                                      &
                          =   nn%layer(l)%neuron(n)%bias - lr*correction

               nn%layer(l)%neuron(n)%delta_bias_prev = correction

               err = max(err, abs(correction))
               do m = 1, nn%layer(l)%number_inputs
                  correction =   bet*nn%layer(l)%neuron(n)%delta_wght(m)       &
                               + alf*nn%layer(l)%neuron(n)%delta_wght_prev(m)

                  sq         = nn%layer(l)%neuron(n)%delta_wght(m)
                  sq         = sq**2
                  sq         = a_bet*sq                                        &
                             + a_alf*nn%layer(l)%neuron(n)%dw_sq(m)
                  nn%layer(l)%neuron(n)%dw_sq(m) = sq

                  lr         = lrate/sqrt( eps_sq + sq )

                  nn%layer(l)%neuron(n)%weight(m)                              &
                             =   nn%layer(l)%neuron(n)%weight(m)               &
                                     - lr*correction

                  nn%layer(l)%neuron(n)%delta_wght_prev(m)                     &
                             =   correction

                  err = max(err, abs(correction) )
                  enddo
               enddo
         else
            do n = 1, nn%layer(l)%number_neurons
               correction =   bet*nn%layer(l)%neuron(n)%delta_bias             &
                            + alf*nn%layer(l)%neuron(n)%delta_bias_prev

               nn%layer(l)%neuron(n)%bias                                      &
                          =   nn%layer(l)%neuron(n)%bias - lrate * correction

               nn%layer(l)%neuron(n)%delta_bias_prev = correction

               err = max(err, abs(correction))
               do m = 1, nn%layer(l)%number_inputs
                  correction =   bet*nn%layer(l)%neuron(n)%delta_wght(m)       &
                               + alf*nn%layer(l)%neuron(n)%delta_wght_prev(m)

                  nn%layer(l)%neuron(n)%weight(m)                              &
                             =   nn%layer(l)%neuron(n)%weight(m)               &
                                     - lrate * correction

                  nn%layer(l)%neuron(n)%delta_wght_prev(m)                     &
                             =   correction

                  err = max(err, abs(correction) )
                  enddo
               enddo
         endif
      enddo

   update_network = err

   end function


! This is the training loop which implements stochastic
! gradient descent with mini-batches.

   subroutine train_nn(nn, X_test, Y_test)
   implicit none
   type(neural_net)                        :: nn
   real                                    :: X_test(:,:)
   real                                    :: Y_test(:,:)
   real                                    :: err, init_err, glob_err
   real                                    :: lr_base, b1, b2
   integer                                 :: number_samples
   integer                                 :: epoch, batch
   integer                                 :: batch_size
   integer, allocatable                    :: mini_batches(:,:)
   integer                                 :: number_batches, last_batch_size
   logical                                 :: error_check

   number_samples = size(x_test,2)



   error_check    = .false.

   if( number_samples /= size(y_test,2) ) then
      print*,"Number of samples in training inputs"
      print*,"not equal to the number of outputs"
      print*,"Samples in  :",number_samples
      print*,"Samples out :",size(y_test,2)
      error_check = .true.
      endif

   if( size(x_test,1) /= nn%number_inputs ) then
      print*,"Number of inputs in sample set does not match"
      print*,"the that of the neural nets input layer"
      print*,"Inputs are ", size(x_test,1)
      print*,"Expecting  ", nn%number_inputs
      error_check = .true.
      endif

   if( size(y_test,1) /= nn%number_outputs ) then
      print*,"Number of ouputs in sample set does not match"
      print*,"the that of the neural nets output layer"
      print*,"Outputs is  ", size(y_test,1)
      print*,"Expecting   ", nn%number_outputs
      error_check = .true.
      endif

   if( error_check ) stop

   if( sync_freq == -1 ) sync_freq = max_epochs

   init_err = nn_cost(nn, x_test, y_test)
   if( min_out_cntrl .and. mype == 0) print*,'Initial error ',init_err

   lr_base    = lrate
   batch_size = mini_batch
   do epoch = 1, max_epochs
      if( schedule ) then
            lrate = lr_schedule(epoch)
         else
            if( adam ) then
               b1 = mom_parameter**epoch
               b2 = adam_parameter**epoch
               lrate = sqrt(1.0 - b2)*lr_base/(1.0 - b1)
               endif
         endif

      call make_batches(number_samples, batch_size, mini_batches,              &
                        number_batches, last_batch_size)
      err = 0.0
      do batch = 1, number_batches
         call grad_cost(nn, X_test, Y_test, mini_batches, batch,               &
                        batch_size, number_batches, last_batch_size)
         err = max(err, update_network(nn))
         enddo

! Synchronise the model weights. This is to ensure there
! hasn't been too much drift due to rounding error

      err = 2.0*err/real(batch_size)

      if( min_out_cntrl ) then
         if( mod(epoch,min_cost_out) == 0 ) then
               if(mype == 0 ) print*,"Epoch ",epoch, err
               err = nn_cost(nn, x_test, y_test)/init_err
               if(mype == 0 ) print*,"+---> ",epoch, err
            else if ( mod(epoch,min_grad_out) == 0 .and. mype == 0 ) then
               print*,"Epoch ",epoch, err
            endif
         endif
      enddo

   deallocate(mini_batches)

   if( drop_out) call activate_all_neurons(nn)

   nn%trained = .true.

   lrate = lr_base

   end subroutine train_nn
