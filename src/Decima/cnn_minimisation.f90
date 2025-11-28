!
! cnn cost function
!

   function cnn_cost(cnn, X_test, Y_test)
   implicit none
   real                                    :: cnn_cost
   type(convol_net)                        :: cnn
   real                                    :: X_test(:,:,:,:)
   real                                    :: Y_test(:,:,:,:)
   real, allocatable, dimension(:,:,:)     :: x_in, y_out
   real                                    :: sc, err
   real                                    :: local_cost, global_cost
   integer                                 :: number_samples
   integer                                 :: num_layers
   integer                                 :: Nx_in, Ny_in, Nc_in
   integer                                 :: Nx_out, Ny_out, Nc_out
   integer                                 :: n, i, j, k
   logical                                 :: error_check

   number_samples = size(x_test,4)
   num_layers     = cnn%number_layers

   Nx_in = cnn%Nx; Ny_in = cnn%Ny; Nc_in = cnn%Nc

   Nx_out = cnn%struct(num_layers)%Nx
   Ny_out = cnn%struct(num_layers)%Ny
   Nc_out = cnn%struct(num_layers)%C_l

! check sizes are valid

   error_check = .false.

   if( number_samples /= size(y_test,4) ) then
      print*," NUmber of samples in training data do not match"
      print*," Number of input  samples is ", number_samples
      print*," Number of output samples is ", size(y_test,4)
      error_check = .true.
      endif

   if( size(x_test,1) /= Nx_in .or. size(x_test,2) /= Ny_in .or.               &
       size(x_test,3) /= Nc_in ) then
      print*,"Size of input does not match what was expected"
      print*,"input is      ", size(x_test,1), size(x_test,2), size(x_test,3)
      print*,"was expecting ", Nx_in, Ny_in, Nc_in
      error_check = .true.
      endif

   if( size(y_test,1) /= Nx_out .or. size(y_test,2) /= Ny_out .or.             &
       size(y_test,3) /= Nc_out ) then
      print*,"Size of input does not match what was expected"
      print*,"input is      ", size(y_test,1), size(y_test,2), size(y_test,3)
      print*,"was expecting ", Nx_out, Ny_out, Nc_out
      error_check = .true.
      endif

   if( error_check ) stop
      

   allocate(  x_in(Nx_in, Ny_in, Nc_in) )
   allocate( y_out(Nx_out,Ny_out,Nc_out) )

   sc = 1.0/real(Nx_out*Ny_out*Nc_out)
   sc = sc/real(number_samples*number_pes)

   local_cost = 0.0
   do n = 1, number_samples

      do k = 1, Nc_out
         do j = 1, Ny_out
            do i = 1, Nx_out
               x_in(i,j,k)  = X_test(i,j,k,n)
               enddo
            enddo
         enddo
      call network_output(cnn, x_in, y_out)

      err = 0.0
      do k = 1, Nc_out
         do j = 1, Ny_out
            do i = 1, Nx_out
               err = err + ( y_out(i,j,k) - Y_test(i,j,k,n) )**2
               enddo
            enddo
         enddo
      local_cost = local_cost + sc*err
      enddo

   global_cost = local_cost

   cnn_cost = global_cost

   end function cnn_cost


! This routine is used to calculate and store
! the components of the gradient of the cost function
! for use in the stochatic gradient descent algorithm

   subroutine cnn_grad_cost(cnn, X_test, Y_test, mini_batches, batch_to_do,    &
                        batch_size, number_batches, last_batch_size)
   implicit none
   real                                    :: X_test(:,:,:,:)
   real                                    :: Y_test(:,:,:,:)
   type(convol_net)                        :: cnn
   integer                                 :: batch_size, batch_to_do
   integer                                 :: number_batches
   integer                                 :: last_batch_size
   integer                                 :: mini_batches(:,:)

   real, allocatable, dimension(:,:,:)     :: x_in, y_out, dE
   integer                                 :: Nx_in, Ny_in, Nc_in
   integer                                 :: Nx_out, Ny_out, Nc_out
   integer                                 :: num_layers
   integer                                 :: b, t, i, j, k, l, m, n
   integer                                 :: bat_num, bat_size

! Allocate workspace arrays

   num_layers     = cnn%number_layers

   Nx_in = cnn%Nx; Ny_in = cnn%Ny; Nc_in = cnn%Nc

   Nx_out = cnn%struct(num_layers)%Nx
   Ny_out = cnn%struct(num_layers)%Ny
   Nc_out = cnn%struct(num_layers)%C_l

   allocate(  x_in(Nx_in, Ny_in, Nc_in) )
   allocate( y_out(Nx_out,Ny_out,Nc_out) )
   allocate(    dE(Nx_out,Ny_out,Nc_out) )

   if( batch_to_do == number_batches ) then
         bat_size = last_batch_size
      else
         bat_size = batch_size
      endif

   call cnn_zero_deltas(cnn)

   do b = 1, bat_size
      t = mini_batches(b, batch_to_do)
      x_in(:,:,:) = X_test(:,:,:,t)
!     if( nn%dropout ) call drop_neurons(nn)
      call network_output(cnn, x_in, y_out)

      dE(:,:,:) = y_out(:,:,:) - Y_test(:,:,:,t)

      call cnn_backprop(cnn, dE)

      enddo

   deallocate(x_in, y_out, dE)

   end subroutine cnn_grad_cost


! This is the backpropagation formula for a 2D cnn

   subroutine cnn_backprop(cnn, dE)
   implicit none
   type(convol_net)                        :: cnn
   real                                    :: dE(:,:,:)
   real, allocatable, dimension(:,:,:)     :: del_l, del_m1
   real, pointer,     dimension(:,:,:)     :: image
   real                                    :: s
   integer                                 :: Nx, Ny, Nx_lm1, Ny_lm1
   integer                                 :: Nx_max, Ny_max, Nc_max
   integer                                 :: P_l, Q_l, C_l, C_lm1
   integer                                 :: i, j, k, l
   integer                                 :: ip, iq, ic, io, jo
   integer                                 :: i_off, j_off, m, n, p
   integer                                 :: i_s, i_e, j_s, j_e

   call get_max_sizes(cnn, Nx_max, Ny_max, Nc_max)

   allocate(  del_l(Nx_max, Ny_max, Nc_max) )
   allocate( del_m1(Nx_max, Ny_max, Nc_max) )

! Parameters describing the size of the output layer

   l = cnn%number_layers

   Nx  = cnn%struct(l)%Nx
   Ny  = cnn%struct(l)%Ny
   C_l = cnn%struct(l)%C_l

! Set initial delta from the cost function derivative

   del_l = 0.0
   do k = 1, C_l
      do j = 1, Ny
         do i = 1, Nx
            del_l(i,j,k) = dE(i,j,k)*cnn%struct(l)%deriv(i,j,k)
            enddo
         enddo
      enddo

! Now loop backwards though network

   do l = cnn%number_layers, 1, -1

      Nx = cnn%struct(l)%Nx
      Ny = cnn%struct(l)%Ny

! Note: Fileter is P_l x Q_l x C_lm1 x C_l

      P_l   = cnn%struct(l)%P_l
      Q_l   = cnn%struct(l)%Q_l
      C_l   = cnn%struct(l)%C_l
      C_lm1 = cnn%struct(l)%C_lm1

      i_off = cnn%struct(l)%hi_l
      j_off = cnn%struct(l)%hj_l

! sizes for layer l-1 and pointer to current state
! This is to ensure we stay within array bounds.

      if( l > 1 ) then
            Nx_lm1 =  cnn%struct(l-1)%Nx
            Ny_lm1 =  cnn%struct(l-1)%Ny
            image  => cnn%struct(l-1)%state
         else
            Nx_lm1 =  cnn%Nx
            Ny_lm1 =  cnn%Ny
            image  => cnn%image
         endif


! For weights and biases in this layer calculate and
! store values

      do k = 1, C_l
         do j = 1, Ny
            do i = 1, Nx
               cnn%struct(l)%del_bias(k) = cnn%struct(l)%del_bias(k)           &
                                         + del_l(i,j,k)
               enddo
            enddo
         enddo


! Note adjust start and end i,j loop values to avoid an if test
! on io, jo.

      do ic = 1, C_l
         do iq = 1, Q_l
            
            j_s = max(1, 1 + j_off - iq )
            j_e = min(Ny_lm1, Ny_lm1 + j_off - iq )
            do ip = 1, P_l

               i_s = max(1, 1 + i_off - ip )
               i_e = min(Nx_lm1, Nx_lm1 + i_off - ip )

               do k = 1,  C_lm1

                  do j = j_s, j_e
                     do i = i_s, i_e

                        io = i + ip - i_off
                        jo = j + iq - j_off
                        cnn%struct(l)%del_wght(ip,iq,k,ic) =                   &
                                      cnn%struct(l)%del_wght(ip,iq,k,ic)       &
                                      + del_l(i,j,ic)*image(io,jo,k)
                        enddo
                     enddo
                  enddo

               enddo
            enddo
         enddo

! Use recursion relation to get delta in prior layer
! delta's - don't need to do if l = 1 since there
! are no filters on the input,

      if( l > 1 ) then
         do k = 1, C_lm1
            do j = 1, Nx_lm1

               j_s = max(1, j + j_off - Q_l)
               j_e = min(Ny, j + j_off - 1)

               do i = 1, Ny_lm1
                  del_m1(i,j,k) = 0.0

                  i_s = max(1, i + i_off - P_l)
                  i_e = min(Nx, i + i_off - 1)

                  do p = 1, C_l
                     do n = j_s, j_e
                        do m = i_s, i_e
                           io = i - m + i_off
                           jo = j - n + j_off

                           s = cnn%struct(l)%filter(io,jo,k,p)
                         
                           del_m1(i,j,k) = del_m1(i,j,k) + del_l(m,n,p)*s
                           enddo
                        enddo
                     enddo
                  del_m1(i,j,k) = del_m1(i,j,k)*cnn%struct(l-1)%deriv(i,j,k)
                  enddo
               enddo
            enddo

         del_l = del_m1
         endif
      enddo

   deallocate(del_l, del_m1)

   end subroutine cnn_backprop


! Find max dimensions within the network

! Once the derivatives for the current batch have been
! accumulated we can update the network parameters.

   function update_cnn(cnn)
   implicit none
   type(convol_net)                        :: cnn
   real                                    :: alf, bet
   real                                    :: update_cnn
   real                                    :: err, correction
   real                                    :: lr, a_bet, a_alf, sq
   integer                                 :: l, m, n, p, q
   integer                                 :: P_l, Q_l, C_l, C_lm1

   alf  = mom_parameter
   bet  = 1.0-alf

   a_alf = adam_parameter
   a_bet = 1.0 - a_alf


   err  = 0.0

   do l = 1, cnn%number_layers
      P_l   = cnn%struct(l)%P_l
      Q_l   = cnn%struct(l)%Q_l
      C_l   = cnn%struct(l)%C_l
      C_lm1 = cnn%struct(l)%C_lm1

      if( adam ) then
            do q = 1, C_l

               correction = bet*cnn%struct(l)%del_bias(q)                      &
                          + alf*cnn%struct(l)%db_prev(q)

               sq         = cnn%struct(l)%del_bias(q) **2
               sq         = a_bet*sq + a_alf*cnn%struct(l)%db_sq(q)

               cnn%struct(l)%db_sq(q) = sq

               lr         = lrate/sqrt(eps_sq + sq)


               cnn%struct(l)%biases(q) = cnn%struct(l)%biases(q)               &
                                       - lr*correction

               cnn%struct(l)%db_prev(q) = correction
               err = max(err, abs(correction))
               do p = 1, C_lm1
                  do n = 1, Q_l
                     do m = 1, P_l
                        correction = bet*cnn%struct(l)%del_wght(m,n,p,q)       &
                                   + alf*cnn%struct(l)%dw_prev(m,n,p,q)

                        sq         = cnn%struct(l)%del_wght(m,n,p,q) **2
                        sq         = a_bet*sq +                                &
                                     a_alf*cnn%struct(l)%dw_sq(m,n,p,q)

                        cnn%struct(l)%dw_sq(m,n,p,q) = sq

                        lr         = lrate/sqrt(eps_sq + sq)


                        cnn%struct(l)%filter(m,n,p,q)                          &
                                   = cnn%struct(l)%filter(m,n,p,q)             &
                                    - lr*correction

                        cnn%struct(l)%dw_prev(m,n,p,q) = correction

                        err = max(err, abs(correction))
                        enddo
                     enddo
                  enddo
               enddo
         else
            do q = 1, C_l

               correction = bet*cnn%struct(l)%del_bias(q)                      &
                          + alf*cnn%struct(l)%db_prev(q)

               cnn%struct(l)%biases(q) = cnn%struct(l)%biases(q)               &
                                       - lrate*correction

               cnn%struct(l)%db_prev(q) = correction
               err = max(err, abs(correction))
               do p = 1, C_lm1
                  do n = 1, Q_l
                     do m = 1, P_l
                        correction = bet*cnn%struct(l)%del_wght(m,n,p,q)       &
                                   + alf*cnn%struct(l)%dw_prev(m,n,p,q)

                        cnn%struct(l)%filter(m,n,p,q)                          &
                                   = cnn%struct(l)%filter(m,n,p,q)             &
                                    - lrate*correction

                        cnn%struct(l)%dw_prev(m,n,p,q) = correction

                        err = max(err, abs(correction))
                        enddo
                     enddo
                  enddo
               enddo
         endif

      enddo

   update_cnn = err

   end function update_cnn


   subroutine train_cnn(cnn, X_test, Y_test)
   implicit none
   type(convol_net)                        :: cnn
   real                                    :: X_test(:,:,:,:)
   real                                    :: Y_test(:,:,:,:)
   real                                    :: err, init_err
   real                                    :: glob_err
   real                                    :: lr_base, b1, b2
   integer                                 :: number_samples
   integer                                 :: epoch, batch
   integer                                 :: batch_size
   integer                                 :: l, Nx, Ny, Nc
   integer, allocatable                    :: mini_batches(:,:)
   integer                                 :: number_batches, last_batch_size
   logical                                 :: error_check

   number_samples = size(x_test,4)

   error_check    = .false.

! Check inputs and sample sizes

   if( number_samples /= size(y_test,4) ) then
      print*,"Number of samples in training inputs"
      print*,"not equal to the number of outputs"
      print*,"Samples in  :",number_samples
      print*,"Samples out :",size(y_test,2)
      error_check = .true.
      endif

   if( size(x_test,1) /= cnn%Nx ) then
      print*,"Number of (x) inputs in sample set does not match"
      print*,"the that of the neural nets input layer"
      print*,"Inputs are ", size(x_test,1)
      print*,"Expecting  ", cnn%Nx
      error_check = .true.
      endif

   if( size(x_test,2) /= cnn%Ny ) then
      print*,"Number of (y) inputs in sample set does not match"
      print*,"the that of the neural nets input layer"
      print*,"Inputs are ", size(x_test,2)
      print*,"Expecting  ", cnn%Ny
      error_check = .true.
      endif

   if( size(x_test,3) /= cnn%Nc ) then
      print*,"Number of (c) inputs in sample set does not match"
      print*,"the that of the neural nets input layer"
      print*,"Inputs are ", size(x_test,3)
      print*,"Expecting  ", cnn%Nc
      error_check = .true.
      endif

   l  = cnn%number_layers
   Nx = cnn%struct(l)%Nx
   Ny = cnn%struct(l)%Ny
   Nc = cnn%struct(l)%C_l

   if( size(y_test,1) /= Nx ) then
      print*,"Number of (x) ouputs in sample set does not match"
      print*,"the that of the neural nets output layer"
      print*,"Outputs is  ", size(y_test,1)
      print*,"Expecting   ", Nx
      error_check = .true.
      endif

   if( size(y_test,2) /= Ny ) then
      print*,"Number of (y) ouputs in sample set does not match"
      print*,"the that of the neural nets output layer"
      print*,"Outputs is  ", size(y_test,2)
      print*,"Expecting   ", Ny
      error_check = .true.
      endif

   if( size(y_test,3) /= Nc ) then
      print*,"Number of (c) ouputs in sample set does not match"
      print*,"the that of the neural nets output layer"
      print*,"Outputs is  ", size(y_test,3)
      print*,"Expecting   ", Nc
      error_check = .true.
      endif

   if( error_check ) stop

   init_err = cnn_cost(cnn, x_test, y_test)
   if( min_out_cntrl ) print*,'Initial error ',init_err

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
         call cnn_grad_cost(cnn, X_test, Y_test, mini_batches, batch,          &
                        batch_size, number_batches, last_batch_size)

         err = max(err, update_cnn(cnn))

         enddo

      err = 2.0*err/real(batch_size)

      if( min_out_cntrl ) then
         if( mod(epoch,min_cost_out) == 0 ) then
               if( mype == 0 ) print*,"Epoch ",epoch, err
               err = cnn_cost(cnn, x_test, y_test)/init_err
               if( mype == 0 ) print*,"+---> ",epoch, err
            else if ( mod(epoch,min_grad_out) == 0 ) then
               if( mype == 0 ) print*,"Epoch ",epoch, err
            endif
         endif

      enddo

   deallocate(mini_batches)

!  if( drop_out) call activate_all_neurons(cnn)

!  nn%trained = .true.

   end subroutine train_cnn
