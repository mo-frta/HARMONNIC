! These are used for the training algorithm
! This function returns a randomised list for
! the training data.

   function shuffle(sample_size)
   implicit none
   integer                                 :: sample_size
   integer, dimension(sample_size)         :: shuffle
   integer, dimension(sample_size)         :: int_list
   integer                                 :: N, i, k, val
   real                                    :: x

   call random_number(x)
   val = int( (sample_size-1)*x ) + 1
   do k = 1, sample_size
      int_list(k) = val; val = val + 1
      if( val > sample_size ) val = 1
      enddo

   N = sample_size
   do k = 1, sample_size
      call random_number(x)
      val = int( (N-1)*x ) + 1
      shuffle(k) = int_list(val)
      do i = val+1, N
         int_list(i-1) = int_list(i)
         enddo
      N = N - 1
      enddo

   end function shuffle


! Random numbers from a Normal distribution

! mu is the mean ! and sig is the standard deviation

   subroutine random_gauss(rnd, mu, sig, N)
   implicit none
   integer                     :: N
   real,    dimension(N)       :: rnd
   real                        :: mu, sig
   real                        :: x(2), u, v, f, r
   integer                     :: k

   k = 1
   do

! get two randmon numbers x = x(1), y = x(2) 
! inside the unit circle r = x**2 + y**2 < 1

      r = 2.0
      do while( r >= 1.0 .or. r == 0.0 )
         call random_number(x)
         x = 2.0*x - 1.0
         r = x(1)**2 + x(2)**2
         enddo
      f = sqrt( -2.0*log(r)/r )

      u = x(1)*f
      v = x(2)*f

! Alter u,v for the correct mean and standard deviation

      u = u*sig + mu
      v = v*sig + mu

      rnd(k) = u
      k = k + 1
      if( k <= N ) rnd(k) = v
      k = k + 1
      if( k > N ) exit
      enddo

   end subroutine random_gauss


! Create mini-batches of size batch_size from the training
! data of size sample_size. mini_batches contains the
! random subsets of the training data for use in the
! Stochastic gradient descent method.

   subroutine make_batches(sample_size, batch_size, mini_batches,              &
                           number_batches, last_batch_size)
   implicit none
   integer                                 :: sample_size
   integer                                 :: batch_size
   integer                                 :: number_batches
   integer                                 :: last_batch_size
   integer, allocatable                    :: mini_batches(:,:)
   integer, dimension(sample_size)         :: ind_list
   integer                                 :: i, j, k

   if( allocated(mini_batches) ) deallocate(mini_batches)

   ind_list = shuffle(sample_size)

   number_batches  = sample_size/batch_size
   last_batch_size = mod(sample_size,batch_size)

   if( last_batch_size > 0 ) then
         number_batches  = number_batches + 1
      else
         last_batch_size = batch_size
      endif

   allocate( mini_batches(batch_size, number_batches) )
   mini_batches = -999

   i = 1; j = 1
   do k = 1, sample_size
      mini_batches(i,j) = ind_list(k); i = i + 1
      if( i > batch_size ) then
         j = j + 1; i = 1
         endif
      enddo

   end subroutine make_batches


! This routine is used to initialise each of the 
! delta's of the weights and biases to zero 
! for use in calculating the gradient of the
! cost function.

   subroutine zero_deltas(nn)
   implicit none
   type(neural_net)                        :: nn
   integer                                 :: l, n, k

   do l = 1, nn%number_layers
      do n = 1, nn%layer(l)%number_neurons
         nn%layer(l)%neuron(n)%delta_bias = 0.0
         do k = 1, nn%layer(l)%number_inputs
            nn%layer(l)%neuron(n)%delta_wght(k) = 0.0
            enddo
         enddo
      enddo

   end subroutine zero_deltas

! Clip gradients from backpropagation. Note that the minima needs to
! be smaller than the expected values at the end of training!

   subroutine nn_clip_gradients(nn)
   implicit none
   type(neural_net)                        :: nn
   integer                                 :: l, n, k
   real                                    :: w_abs, w_sgn

   do l = 1, nn%number_layers
      do n = 1, nn%layer(l)%number_neurons
         w_abs = nn%layer(l)%neuron(n)%delta_bias
         w_sgn = sign(1.0,w_abs)
         if( w_sgn == 0.0 ) w_sgn = 1.0
         w_abs = min(max_grad_clip, abs(w_abs))
         w_abs = max(min_grad_clip, w_abs)
         
         nn%layer(l)%neuron(n)%delta_bias = w_sgn*w_abs
         do k = 1, nn%layer(l)%number_inputs
            w_abs = nn%layer(l)%neuron(n)%delta_wght(k)
            w_sgn = sign(1.0,w_abs)
         if( w_sgn == 0.0 ) w_sgn = 1.0
            w_abs = min(max_grad_clip, abs(w_abs))
            w_abs = max(min_grad_clip, w_abs)

            nn%layer(l)%neuron(n)%delta_wght(k) = w_sgn*w_abs
            enddo
         enddo
      enddo

   end subroutine nn_clip_gradients

! This is used to vary the learning rate

   function lr_schedule(k)
   implicit none
   real,    parameter                      :: pi = 3.141592654
   real                                    :: lr_schedule
   integer                                 :: k
   real                                    :: s

   if( lr_min <= 0.0 .or. lr_max <= 0.0 ) then
      print*," When using the learning rate schedule "
      print*," lrate_min and lrate_max must be set to "
      print*," positive numbers. Cuurent values:-"
      print*," lrate_min = ",lr_min
      print*," lrate_max = ",lr_max
      stop
      endif
   s = real(k-1)/real(max_epochs)
   s = sin(0.5*pi*s)**2
   
   lr_schedule = lr_max - (lr_max - lr_min)*s

   end function lr_schedule


! Randomly deactivate neurons for use in training
! - helps to stop over fitting

   subroutine drop_neurons(nn)
   implicit none
   type(neural_net)                        :: nn
   integer                                 :: l, n, k, m
   real                                    :: n_rnd

   do l = 1, nn%number_layers - 1
      k = 0
      do n = 1, nn%layer(l)%number_neurons
         call random_number(n_rnd)
         nn%layer(l)%neuron(n)%active = .true.
         if( n_rnd <= dropout_prob ) then
            k = k + 1
            nn%layer(l)%neuron(n)%active = .false.
            endif
         enddo

      n_rnd = 1.0 - real(k)/real(nn%layer(l)%number_neurons)
      n_rnd = 1.0/n_rnd
      do n = 1, nn%layer(l)%number_neurons
         if( nn%layer(l)%neuron(n)%active )                                    &
             nn%layer(l)%neuron(n)%rescale = n_rnd
         enddo
      enddo

   end subroutine drop_neurons


! Reactiate all neurons that may have been deactivated

   subroutine activate_all_neurons(nn)
   implicit none
   type(neural_net)                        :: nn
   integer                                 :: l, n

   do l = 1, nn%number_layers
      do n = 1, nn%layer(l)%number_neurons
         nn%layer(l)%neuron(n)%active  = .true.
         nn%layer(l)%neuron(n)%rescale = 1.0
         enddo
      enddo

   end subroutine activate_all_neurons


! Find max dimensions within a conv. network

   subroutine get_max_sizes(cnn, M, N, C)
   implicit none
   type(convol_net)                        :: cnn
   integer                                 :: M, N, C
   integer                                 :: l, num_layers
   integer                                 :: i, j, k

   num_layers = size(cnn%struct)

   M = -1; N = -1; C = -1
   do l = 1, num_layers
      M = max(M, cnn%struct(l)%Nx)
      N = max(N, cnn%struct(l)%Ny)
      C = max(C, cnn%struct(l)%C_l)
      enddo
   M = max(M, cnn%Nx)
   N = max(N, cnn%Ny)
   C = max(C, cnn%Nc)

   end subroutine get_max_sizes


! Use this if you loose track of the network sizes for output

   subroutine cnn_get_size(cnn, M, N, C, print_sizes)
   implicit none
   type(convol_net)                        :: cnn
   integer                                 :: M, N, C
   logical, optional                       :: print_sizes
   integer                                 :: num_layers
   integer                                 :: l

   num_layers = size(cnn%struct)

   if( present(print_sizes) ) then
      if( print_sizes ) then
         do l = 1, num_layers
            N = cnn%struct(l)%Nx
            M = cnn%struct(l)%Ny
            C = cnn%struct(l)%C_l
            print*,"Layer ",l
            print*,"   is ",N, M, C
            enddo
         endif
      endif

   N = cnn%struct(num_layers)%Nx
   M = cnn%struct(num_layers)%Ny
   C = cnn%struct(num_layers)%C_l

   end subroutine cnn_get_size


   subroutine resize_cnn(cnn, Nx, Ny)
   implicit none
   type(convol_net)                        :: cnn
   integer                                 :: Nx, Ny
   integer                                 :: Nx_new, Ny_new
   integer                                 :: Nx_old, Ny_old
   integer                                 :: P_l, Q_l, C_l
   integer                                 :: l

   deallocate( cnn%image )
   allocate( cnn%image(Nx, Ny, cnn%Nc) ) 
   cnn%Nx = Nx
   cnn%Ny = Ny

   Nx_old = Nx
   Ny_old = Ny
   do l = 1, cnn%number_layers

      P_l = cnn%struct(l)%P_l
      Q_l = cnn%struct(l)%Q_l
      C_l = cnn%struct(l)%C_l

      select case(cnn%struct(l)%conv_type)
         case(convol_same)
            Nx_new   = Nx_old
            Ny_new   = Ny_old
         case(convol_valid)
            Nx_new   = Nx_old - P_l + 1
            Ny_new   = Ny_old - Q_l + 1
         case(convol_full)
            Nx_old   = Nx_old + P_l - 1
            Ny_old   = Ny_old + Q_l - 1
         case default
            print*,"Invalid convolution type :",cnn%struct(l)%conv_type
            stop
         end select

         deallocate( cnn%struct(l)%state, cnn%struct(l)%deriv )

         allocate( cnn%struct(l)%state(Nx_new, Ny_new, C_l) )
         allocate( cnn%struct(l)%deriv(Nx_new, Ny_new, C_l) )

         Nx_old = Nx_new
         Ny_old = Ny_new
      enddo

   end subroutine resize_cnn

! Zero deltas for weights and biases

   subroutine cnn_zero_deltas(cnn)
   implicit none
   type(convol_net)                        :: cnn
   integer                                 :: l, i, j, k, m
   integer                                 :: P_l, Q_l, C_l, C_lm1

   do l = 1, cnn%number_layers
      P_l   = cnn%struct(l)%P_l
      Q_l   = cnn%struct(l)%Q_l
      C_l   = cnn%struct(l)%C_l
      C_lm1 = cnn%struct(l)%C_lm1

      do m = 1, C_l
         cnn%struct(l)%del_bias(m) = 0.0
         do k = 1, C_lm1
            do j = 1, Q_l
               do i = 1, P_l
                  cnn%struct(l)%del_wght(i,j,k,m) = 0.0
                  enddo
               enddo
            enddo
         enddo
      enddo

   end subroutine cnn_zero_deltas
