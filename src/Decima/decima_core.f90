module neural_network
   integer                                 :: number_pes    = -1
   integer                                 :: mype          = 0
   integer                                 :: real_type     = -1
   integer                                 :: sync_freq     = -1
   logical                                 :: combine_pes   = .true.
   logical                                 :: call_mpi_init = .false.
   logical                                 :: grad_clipping = .false.
   logical                                 :: adam          = .false.

   integer, parameter                      :: num_act_opts = 7
   integer, parameter                      :: act_sigmoid  = 0
   integer, parameter                      :: act_ReLU     = 1
   integer, parameter                      :: act_ReLUsmth = 2
   integer, parameter                      :: act_tanh     = 3
   integer, parameter                      :: act_tanh2    = 4
   integer, parameter                      :: act_SeLU     = 5
   integer, parameter                      :: act_lkyReLU  = 6
   integer, parameter                      :: act_none     = 7

   integer, parameter                      :: convol_full  = 1
   integer, parameter                      :: convol_same  = 2
   integer, parameter                      :: convol_valid = 3

   integer, parameter                      :: least_squares = 1
   integer, parameter                      :: cross_entropy = 2
   integer, parameter                      :: user_cost     = 3

   logical, parameter                      :: output_off = .false.
   logical, parameter                      :: output_on  = .true.


! These are the so-called hyper-parameters
   
   real,    private                        :: mom_parameter    = 0.4
   real,    private                        :: adam_parameter   = 0.999
   real,    private                        :: min_grad_clip    = 1.0e-6
   real,    private                        :: max_grad_clip    = 100.0
   real,    private                        :: eps_sq           = 1.0e-8
   real,    private                        :: lrate            = 0.1
   real,    private                        :: lr_min           = -1.0
   real,    private                        :: lr_max           = -1.0
   integer, private                        :: mini_batch       = 16
   integer, private                        :: max_epochs       = 10

   real,    private                        :: dropout_prob     = 0.2
   logical, private                        :: drop_out         = .false.
   integer, private                        :: min_function     = least_squares

   logical, private                        :: min_out_cntrl    = .true.
   integer, private                        :: min_grad_out     = 1
   integer, private                        :: min_cost_out     = 10

   logical, private                        :: schedule = .false.

   integer, private                        :: num_omp_threads = -1

   abstract interface 
      function nn_error(x_in, y_out, y_truth)
      real                :: nn_error
      real, dimension(:)  :: x_in
      real, dimension(:)  :: y_out, y_truth
      end function nn_error

      function cnn_error(x_in, y_out, y_truth)
      real                      :: cnn_error
      real, dimension(:,:,:,:)  :: x_in
      real, dimension(:,:,:,:)  :: y_out, y_truth
      end function cnn_error

      subroutine nn_grad_error(grad, x_in, y_out, y_truth)
      real, dimension(:)  :: x_in
      real, dimension(:)  :: y_out, y_truth
      real, dimension(:)  :: grad
      end subroutine nn_grad_error

      subroutine cnn_grad_error(grad, x_in, y_out, y_truth)
      real, dimension(:)  :: x_in
      real, dimension(:)  :: y_out, y_truth
      real, dimension(:)  :: grad
      end subroutine cnn_grad_error
   end interface


   procedure(nn_error),       pointer      :: nn_cost_fn
   procedure(nn_grad_error),  pointer      :: nn_cost_deriv

   procedure(cnn_error),      pointer      :: cnn_cost_fn
   procedure(cnn_grad_error), pointer      :: cnn_cost_deriv

   type simple_neuron
      integer, private                     :: act_func = act_sigmoid
      real,    private                     :: bias
      real,    private, allocatable        :: weight(:)

! These are used in the gradient calculation

      real,    private                     :: state
      real,    private                     :: deriv

      real,    private                     :: delta_bias
      real,    private, allocatable        :: delta_wght(:)


! These are for the momentum term to improve convergence

      real, private                        :: delta_bias_prev
      real, private, allocatable           :: delta_wght_prev(:)

      real, private                        :: db_sq
      real, private, allocatable           :: dw_sq(:)

! This is if dropout is active during training

      real,    private                     :: rescale = 1.0
      logical, private                     :: active  = .true.
      end type simple_neuron

   type hidden_layer
      integer,             private              :: number_neurons
      integer,             private              :: number_inputs
      type(simple_neuron), private, allocatable :: neuron(:)
      end type hidden_layer

   type neural_net
      integer, private                         :: number_layers   = -1
      integer, private                         :: number_inputs   = -1
      integer, private                         :: number_outputs  = -1
      integer, private                         :: max_num_neurons = -1
      integer, private                         :: hidden_act      = act_sigmoid
      integer, private                         :: output_act      = act_sigmoid
      logical, private                         :: trained         = .false.
      logical, private                         :: normalise_input = .false.
      real,               private, allocatable :: mean(:), sdev(:)
      type(hidden_layer), private, allocatable :: layer(:)
      end type neural_net


! These should not be directly accessible outside the module

   private :: sigmoid, sigmoid_deriv
!  private :: neuron_output, grad_cost, zero_deltas
   private :: neuron_output, grad_cost
   private :: read_network, alloc_network
   private :: convol2d, cnn_grad_cost, cnn_zero_deltas
!  private :: backpropagation, update_network
   private :: cnn_backprop, update_cnn

!  private :: shuffle, make_batches, drop_neurons
   private :: make_batches, drop_neurons
   private :: activate_all_neurons

   type cnn_layer 
      integer, private                     :: act_func = act_sigmoid
      integer, private                     :: P_l
      integer, private                     :: Q_l
      integer, private                     :: C_l
      integer, private                     :: C_lm1
      integer, private                     :: Nx
      integer, private                     :: Ny
      integer, private                     :: conv_type
      integer, private                     :: hi_l, hj_l
      real,    private, allocatable        :: filter(:,:,:,:)
      real,    private, allocatable        :: biases(:)
      real,    private, pointer            :: state(:,:,:)
      real,    private, allocatable        :: deriv(:,:,:)

      real,    private, allocatable        :: del_bias(:)
      real,    private, allocatable        :: del_wght(:,:,:,:)

      real,    private, allocatable        :: db_prev(:)
      real,    private, allocatable        :: dw_prev(:,:,:,:)

      real,    private, allocatable        :: db_sq(:)
      real,    private, allocatable        :: dw_sq(:,:,:,:)

      end type cnn_layer

   type convol_net
      integer                                :: Nx, Ny, Nc
      integer                                :: number_layers
      real,             private, pointer     :: image(:,:,:)
      type(cnn_layer),  private, allocatable :: struct(:)
      end type convol_net

   interface init_network
      module procedure read_network, alloc_network,                            &
                       cnn_init_basic, cnn_init_full, read_cnn
   end interface

   interface train_network
      module procedure train_nn, train_cnn
   end interface

!  interface read_data
!     module procedure nn_read_data, cnn_read_data
!  end interface

   interface write_network
      module procedure write_nn, write_cnn
   end interface

   interface network_output
      module procedure nn_scalar_out, nn_vector_out,                           &
                       cnn_scalar_out, cnn_vector_out
   end interface

   interface cost
      module procedure nn_cost, cnn_cost
   end interface


   interface scale_input
      module procedure scale_input_scalar, scale_input_vector,                 &
                       scale_input_scalar_cp, scale_input_vector_cp
   end interface


contains

! Subroutines for altering internal pararmeters
! Such as the layers activation functions or
! hyper parameters like the number of iterations
! and learning rate.

   subroutine reset_activation(nn, hidden_layer_activation,                    &
                                   output_layer_activation,                    &
                                   all_activations)
   implicit none
   type(neural_net)                        :: nn
   integer, optional                       :: hidden_layer_activation
   integer, optional                       :: output_layer_activation
   integer, optional                       :: all_activations
   logical                                 :: changed
   integer                                 :: l

   changed = .false.  

   if( present(all_activations) ) then
      if( present(hidden_layer_activation) .or.                                &
          present(output_layer_activation) ) then
             print*,"Whan All_activations is chosen you cannot" 
             print*,"set the hidden and output values separately."
             stop
         endif
      if( nn%hidden_act /= all_activations) changed = .true.
      if( nn%output_act /= all_activations) changed = .true.
      nn%hidden_act = all_activations
      nn%output_act = all_activations
      if( all_activations < 0 .or.                                             &
          all_activations > num_act_opts ) then
          print*," Unrecognised activation function for all layers"
          stop
          endif
      endif
 
   if( present(hidden_layer_activation) ) then
       if( nn%hidden_act /= hidden_layer_activation) changed = .true.
       nn%hidden_act = hidden_layer_activation
       if( hidden_layer_activation < 0 .or.                                    &
           hidden_layer_activation > num_act_opts ) then
          print*," Unrecognised activation function for hidden layer"
          stop
          endif
       endif

   if( present(output_layer_activation) ) then
       if( nn%output_act /= output_layer_activation) changed = .true.
       nn%output_act = output_layer_activation
       if( output_layer_activation < 0 .or.                                    &
           output_layer_activation > num_act_opts ) then
          print*," Unrecognised activation function for output layer"
          stop
          endif
       endif

   if( changed .and. nn%trained ) then
      print*,"Warning: Activation functions have changed"
      print*,"         network will need retraining."
      endif

   if( changed ) then
      if( nn%number_layers == -1 ) then
            print*,"Cannot change the activation functions before then"
            print*,"network has been initialised."
            stop
         else
            do l = 1, nn%number_layers - 1
               nn%layer(l)%neuron(:)%act_func = nn%hidden_act
               enddo
            nn%layer(l)%neuron(:)%act_func = nn%output_act
         endif
      endif

   end subroutine reset_activation


   subroutine set_hyper_parameter( learning_rate, momentum,                    &
                                   maximum_epochs, mini_batch_size,            &
                                   cost_function,                              &
                                   user_nn_cost_function,                      &
                                   user_nn_cost_fun_deriv,                     &
                                   user_cnn_cost_function,                     &
                                   user_cnn_cost_fun_deriv,                    &
                                   dropout, dropout_probability,               &
                                   output_control, grad_out_freq,              &
                                   cost_out_freq, use_schedule,                &
                                   lrate_min, lrate_max,                       &
                                   thread_sync_frequency, combine_pe_grads,    &
                                   clip_gradnts, min_gradient, max_gradient,   &
                                   use_adam, adam_beta                         &
                                  )

   implicit none
   real,    optional                       :: learning_rate
   real,    optional                       :: lrate_min
   real,    optional                       :: lrate_max
   real,    optional                       :: momentum
   real,    optional                       :: adam_beta
   real,    optional                       :: dropout_probability
   real,    optional                       :: min_gradient
   real,    optional                       :: max_gradient

   procedure(nn_error),       optional,                                        &
                       pointer, intent(in) :: user_nn_cost_function
   procedure(nn_grad_error),  optional,                                        &
                       pointer, intent(in) :: user_nn_cost_fun_deriv

   procedure(cnn_error),      optional,                                        &
                       pointer, intent(in) :: user_cnn_cost_function
   procedure(cnn_grad_error),  optional,                                       &
                       pointer, intent(in) :: user_cnn_cost_fun_deriv

   integer, optional                       :: maximum_epochs
   integer, optional                       :: mini_batch_size
   integer, optional                       :: cost_function
   integer, optional                       :: grad_out_freq, cost_out_freq
   integer, optional                       :: thread_sync_frequency
   logical, optional                       :: output_control
   logical, optional                       :: dropout
   logical, optional                       :: use_schedule
   logical, optional                       :: combine_pe_grads
   logical, optional                       :: clip_gradnts
   logical, optional                       :: use_adam

   if( present(thread_sync_frequency) ) sync_freq   = thread_sync_frequency 
   if( present(combine_pe_grads)      ) combine_pes = combine_pe_grads

   if( present(learning_rate) ) lrate         = learning_rate

   if( present(maximum_epochs) ) max_epochs       = maximum_epochs
   if( present(mini_batch_size)) mini_batch       = mini_batch_size

   if( present(dropout)             ) drop_out      = dropout
   if( present(dropout_probability) ) dropout_prob  = dropout_probability

   if( present(cost_function) ) min_function = cost_function

   if( present(user_nn_cost_function) .and.                                    &
       present(user_nn_cost_fun_deriv) ) then
         min_function  =  user_cost
         nn_cost_fn    => user_nn_cost_function
         nn_cost_deriv => user_nn_cost_fun_deriv
      else
         if( present(user_nn_cost_function)  ) then
            print*," Need to also specify user_cost_fun_deriv"
            stop
            endif
         if( present(user_nn_cost_fun_deriv) ) then
            print*," Need to also specify user_cost_function"
            stop
            endif
      endif

   if( present(user_cnn_cost_function) .and.                                   &
       present(user_cnn_cost_fun_deriv) ) then
         min_function    =  user_cost
         cnn_cost_fn     => user_cnn_cost_function
         cnn_cost_deriv  => user_cnn_cost_fun_deriv
      else
         if( present(user_cnn_cost_function)  ) then
            print*," Need to also specify user_cost_fun_deriv"
            stop
            endif
         if( present(user_cnn_cost_fun_deriv) ) then
            print*," Need to also specify user_cost_function"
            stop
            endif
      endif


   if( present(output_control) ) min_out_cntrl = output_control 

   if( present(grad_out_freq) ) then
      if( grad_out_freq < 1 ) then
            print*,"The output frency should be >0"
            stop
         else
            min_grad_out = grad_out_freq
         endif
      endif

   if( present(cost_out_freq) ) then
      if( cost_out_freq < 1 ) then
            print*,"The output frency should be >0"
            stop
         else
            min_cost_out = cost_out_freq
         endif
      endif

   if( present(use_adam) )  then
      adam          = use_adam
      mom_parameter = 0.9     ! reset momentum
      endif
   if( present(adam_beta) ) adam_parameter = adam_beta
   if( present(momentum)  ) mom_parameter  = momentum

   if( present(use_schedule) ) then
      schedule = use_schedule
      endif

   if( present(lrate_min) ) then
      if( lrate_min <= 0.0 ) then
         print*," The minimum learning rate must be positive"
         stop
         endif
      lr_min = lrate_min
      endif

   if( present(lrate_max) ) then
      if( lrate_max <= 0.0 ) then
         print*," The maximum learning rate must be positive"
         stop
         endif 
      lr_max = lrate_max
      endif

   if( present(clip_gradnts) ) grad_clipping = clip_gradnts
   if( present(max_gradient) ) max_grad_clip = max_gradient
   if( present(min_gradient) ) min_grad_clip = min_gradient

   end subroutine set_hyper_parameter

   subroutine softmax(x,y)
   implicit none
   real                                    :: x(:)
   real                                    :: y(:)
   real                                    :: sum_exp
   integer                                 :: n, k
   logical, save                           :: warning = .true.
  
   n = size(x)
   if( n > size(y) ) then
         print*,"In softmax the input array is bigger than the output!"
         print*,"  Input is of length ",n
         print*," Output is of length ",size(y)
         stop
      else
         if( warning ) then ! only print wessage first time it happens
            print*,"Warning: the output array is larger than the input"
            print*,"may want to chech the code if you were expecting them"
            print*,"to be the same?"
            print*,"  Input is of length ",n
            print*," Output is of length ",size(y)
            warning = .false.
            endif
      endif

   sum_exp = 0.0
   do k = 1, n
      y(k)    = exp(x(k))
      sum_exp = sum_exp + y(k)
      enddo

   do k = 1, n
      y(k) = y(k)/sum_exp
      enddo

   end subroutine softmax


! Activation function and it's derivative for a neuron

   function sigmoid(x, act_opt)
   implicit none
   real,    parameter                      :: selu_scale = 1.67326
   real,    parameter                      :: selu_alpha = 1.05070
   real,    parameter                      :: lky_param  = 1.0e-4
   integer, intent(in)                     :: act_opt
   real,    intent(in)                     :: x
   real                                    :: s
   real                                    :: sigmoid

   select case(act_opt)
      case(act_sigmoid)
         sigmoid = 1.0/( 1.0 + exp(-x) )
      case(act_ReLU)
         sigmoid = max(0.0, x)
      case(act_ReLUsmth)
         sigmoid = log( 1.0 + exp(x) )
      case(act_tanh)
         sigmoid = tanh(x)
      case(act_tanh2)
         sigmoid = 0.5*( 1.0 + tanh(x) )
      case(act_selu)
         if( x < 0.0 ) then
               sigmoid = selu_alpha*( exp(x) - 1.0 )
            else
               sigmoid = x
            endif
         sigmoid = selu_scale*sigmoid
      case(act_lkyReLU)
         if( x < 0.0 ) then
               sigmoid = lky_param*x
            else
               sigmoid = x
            endif
      case(act_none)
         sigmoid = x
      end select

   end function sigmoid

   function sigmoid_deriv(x,act_opt)
   implicit none
   integer, intent(in)                     :: act_opt
   real,    intent(in)                     :: x
   real                                    :: sigmoid_deriv
   real                                    :: sig

   select case(act_opt)
      case(act_sigmoid)
         sig           = sigmoid(x,act_opt)
         sigmoid_deriv = sig*( 1.0 - sig )
      case(act_ReLU)
         if( x >= 0.0 ) then
               sigmoid_deriv = 1.0
            else
               sigmoid_deriv = 1.0e-8
            endif
      case(act_ReLUsmth)
         sig           = exp(x)
         sigmoid_deriv = sig/(1.0 + sig)
      case(act_tanh)
         sigmoid_deriv = 1.0/( cosh(x)**2 )
      case(act_tanh2)
         sigmoid_deriv = 0.5/( cosh(x)**2 )
      case(act_none)
         sigmoid_deriv = 1.0
      end select

   end function sigmoid_deriv


! Main neural network functions

! Calculate output from a neuron nn for an input x
  
   function neuron_output(nn, x)
   implicit none
   type(simple_neuron),        intent(in)  :: nn
   real,                       intent(in)  :: x(:)
   real                                    :: neuron_output
   integer                                 :: k

   if( nn%active ) then
         neuron_output = nn%bias
         do k = 1, size( nn%weight )
            neuron_output = neuron_output + nn%weight(k)*x(k)
            enddo
         neuron_output = neuron_output * nn%rescale
         neuron_output = sigmoid(neuron_output,nn%act_func)
      else
         neuron_output = 0.0
      endif

   end function neuron_output

   function neuron_derivative(nn, x)
   implicit none
   type(simple_neuron),        intent(in)  :: nn
   real,                       intent(in)  :: x(:)
   real                                    :: neuron_derivative
   integer                                 :: k

   if( nn%active ) then
         neuron_derivative = nn%bias
         do k = 1, size( nn%weight )
            neuron_derivative = neuron_derivative + nn%weight(k)*x(k)
            enddo
         neuron_derivative = neuron_derivative * nn%rescale
         neuron_derivative = sigmoid_deriv(neuron_derivative, nn%act_func)
      else
         neuron_derivative = 0.0
      endif

   end function neuron_derivative


!  Initialise a neural network (nn) using layout
!  and set weights and biases to random numbers.
!  If a string is supplied inplace of layout then
!  this is used as the filename to read the neural
!  network in using read_network below.
!  For an already trained network these could be
!  commented out/removed from the code.

   subroutine alloc_network(nn, layout, init_rand)
   implicit none
   type(neural_net)                        :: nn
   integer,                    intent(in)  :: layout(:)
   real,    optional,          intent(in)  :: init_rand
   integer                                 :: num_layers
   integer                                 :: num_inputs
   integer                                 :: k, l
   real                                    :: nrm

   if( nn%number_layers /= -1 ) then
      print*,"Network is already allocated"
      print*,"Needs deallocating before reading"
      stop
      endif

! If running openmp get the number of threads
! to be used.

!$ num_omp_threads = omp_get_max_threads()

   num_layers         = size(layout)-1

   nn%number_layers   = num_layers
   nn%number_inputs   = layout(1)
   nn%number_outputs  = layout(num_layers+1)

   nn%max_num_neurons = maxval( layout(2:num_layers+1) )

   allocate( nn%layer(num_layers) )
   do l = 1, num_layers
      allocate( nn%layer(l)%neuron(layout(l+1)) )
      if( present(init_rand) ) then
            nrm = init_rand
         else
            nrm = 0.1/real( layout(l) )
         endif
      do k = 1, layout(l+1) 

         allocate( nn%layer(l)%neuron(k)%weight(layout(l)) )
         allocate( nn%layer(l)%neuron(k)%delta_wght(layout(l)) )
         allocate( nn%layer(l)%neuron(k)%delta_wght_prev(layout(l)) )

         allocate( nn%layer(l)%neuron(k)%dw_sq(layout(l)) )

         call random_number( nn%layer(l)%neuron(k)%bias ) 
         call random_number( nn%layer(l)%neuron(k)%weight ) 
         nn%layer(l)%neuron(k)%bias                                            &
                            = nrm*(nn%layer(l)%neuron(k)%bias - 0.5)
         nn%layer(l)%neuron(k)%weight(:)                                       &
                            = nrm*(nn%layer(l)%neuron(k)%weight(:) - 0.5)

         nn%layer(l)%neuron(k)%delta_bias_prev = 0.0
         nn%layer(l)%neuron(k)%delta_wght_prev = 0.0

         nn%layer(l)%neuron(k)%db_sq           = 0.0
         nn%layer(l)%neuron(k)%dw_sq           = 0.0
         enddo
      nn%layer(l)%number_neurons = layout(l+1)
      nn%layer(l)%number_inputs  = layout(l)
      enddo

   end subroutine alloc_network

   subroutine read_network(nn, filename)
   implicit none
   type(neural_net)                        :: nn
   character(len=*)                        :: filename
   integer, allocatable                    :: layout(:)
   integer                                 :: i, j, num_layers
   integer                                 :: io_err

   open(10, file=filename, status="old", form="formatted", iostat = io_err)
   if( io_err /= 0 ) then
      print*,"Can't open file! Check file exists"
      stop
      endif

   read(10,*) num_layers
   allocate( layout(num_layers+1) )
   read(10,*) layout

   call alloc_network(nn, layout)

! Fix to read pytorch files

   do i = 1, nn%number_layers
      read(10,*) nn%layer(i)%neuron(1)%act_func
      do j = 1, nn%layer(i)%number_neurons
         nn%layer(i)%neuron(j)%act_func = nn%layer(i)%neuron(1)%act_func
!        read(10,*) nn%layer(i)%neuron(j)%act_func
         read(10,*) nn%layer(i)%neuron(j)%bias
         read(10,*) nn%layer(i)%neuron(j)%weight(:)
         enddo
      if( i == 1 ) nn%hidden_act = nn%layer(i)%neuron(1)%act_func
      enddo
   nn%hidden_act = nn%layer(i-1)%neuron(1)%act_func

   read(10,*) nn%normalise_input
   if( nn%normalise_input ) then
      read(10,*) nn%mean
      read(10,*) nn%sdev
      endif

   close(10)

   deallocate(layout)

   end subroutine read_network


! This function takes the input and passes it through
! the network  returning the answer in y. 
! This also stores the state and it's derivative
! for each neuron in the layer since they will
! be needed for the training algorithm.

   subroutine nn_scalar_out(nn, x, y, rescale_input)
   implicit none
   type(neural_net)                        :: nn
   real                                    :: x(:), y(:)
   logical, optional                       :: rescale_input
   real,    allocatable                    :: s(:), t(:), xs(:)
   logical                                 :: error_check
   integer                                 :: k, l
   logical                                 :: rescale

   error_check = .false.

   if( size(x) /= nn%number_inputs) then
      print*,"Input array is of size  ",size(x)
      print*,"while expecting         ", nn%number_inputs
      error_check = .true.
      endif

   if( size(y) /= nn%number_outputs) then
      print*,"Output array is of size ",size(y)
      print*,"while expecting         ", nn%number_outputs
      error_check = .true.
      endif

   if( error_check ) stop

   allocate( s(nn%max_num_neurons) )
   allocate( t(nn%max_num_neurons) )

   rescale = .false.
   if( present(rescale_input) ) then
      rescale = rescale_input
      if( rescale ) then
         allocate( xs(nn%number_inputs) )
         call scale_input(nn, x, xs)
         endif
      endif

! Input layer

   l = 1
   if( rescale ) then
         do k = 1, nn%layer(l)%number_neurons
            s(k)      = neuron_output(nn%layer(l)%neuron(k), xs)
            nn%layer(l)%neuron(k)%state                                        &
                      = s(k)
            nn%layer(l)%neuron(k)%deriv                                        &
                      = neuron_derivative(nn%layer(l)%neuron(k), xs)
            enddo
      else
         do k = 1, nn%layer(l)%number_neurons
            s(k)      = neuron_output(nn%layer(l)%neuron(k), x)
            nn%layer(l)%neuron(k)%state                                        &
                      = s(k)
            nn%layer(l)%neuron(k)%deriv                                        &
                      = neuron_derivative(nn%layer(l)%neuron(k), x)
            enddo
      endif

! If only one hidden layer then done

   if( nn%number_layers == 1 ) then
      do k = 1, nn%layer(l)%number_neurons
         y(k) = s(k)
         enddo
      return
      endif

! Hidden layers


   do l = 2, nn%number_layers-1
      do k = 1, nn%layer(l)%number_neurons
         t(k)            = neuron_output( nn%layer(l)%neuron(k), s)
         nn%layer(l)%neuron(k)%state                                           &
                         = t(k)
         nn%layer(l)%neuron(k)%deriv                                           &
                         = neuron_derivative( nn%layer(l)%neuron(k), s)
         enddo

      if( l /= nn%number_layers-1 ) then
         do k = 1, nn%layer(l)%number_neurons
            s(k) = t(k)
            enddo
         endif

      enddo

! Output layer

   l = nn%number_layers

   if( nn%number_layers == 2 ) then
         do k = 1, nn%layer(l)%number_neurons
            y(k)            = neuron_output( nn%layer(l)%neuron(k), s)
            nn%layer(l)%neuron(k)%state                                        &
                            = y(k)
            nn%layer(l)%neuron(k)%deriv                                        &
                            = neuron_derivative( nn%layer(l)%neuron(k), s)
            enddo

      else
         do k = 1, nn%layer(l)%number_neurons
            y(k)            = neuron_output( nn%layer(l)%neuron(k), t)
            nn%layer(l)%neuron(k)%state                                        &
                            = y(k)
            nn%layer(l)%neuron(k)%deriv                                        &
                            = neuron_derivative( nn%layer(l)%neuron(k), t)
            enddo
      endif

   deallocate(s,t)

   end subroutine nn_scalar_out

   subroutine nn_vector_out(nn, x, y, rescale_input)
   implicit none
   type(neural_net)                        :: nn
   real                                    :: x(:,:), y(:,:)
   logical, optional                       :: rescale_input
   real,    allocatable                    :: s(:), t(:)
   logical                                 :: error_check
   integer                                 :: n, num_samples
   logical                                 :: rescale

   error_check = .false.

   num_samples = size(x,2)

   if( size(x,1) /= nn%number_inputs) then
      print*,"Input array is of size  ",size(x,1)
      print*,"while expecting         ", nn%number_inputs
      error_check = .true.
      endif

   if( size(y,1) /= nn%number_outputs) then
      print*,"Output array is of size ",size(y,1)
      print*,"while expecting         ", nn%number_outputs
      error_check = .true.
      endif

   if( num_samples /= size(y,2) ) then
      print*,"Number of samples in input ",num_samples
      print*,"Output number of samples   ", size(y,2)
      error_check = .true.
      endif
   
   if( error_check ) stop

   rescale = .false.
   if( present(rescale_input) ) then
      rescale = rescale_input
      endif

   allocate( s(nn%number_inputs) )
   allocate( t(nn%number_outputs) )

   do n = 1, num_samples
      s = x(:,n)
      call nn_scalar_out(nn, s, t, rescale_input = rescale)
      y(:,n) = t
      enddo

   end subroutine nn_vector_out


! A simple routine for printing the neural
! network state - only needed for debugging
! and only really useful for small networks

   subroutine print_network(nn)
   implicit none
   type(neural_net)                        :: nn
   integer                                 :: i, j, k
   character(len=10)                       :: out_act, hid_act

   out_act = activation_function(nn%output_act)
   hid_act = activation_function(nn%hidden_act)

   do i = 1, nn%number_layers
      if( i < nn%number_layers ) then
            print*,"Layer ",i, " using activation ", hid_act
         else
            print*,"Output layer", " using activation ",out_act
         endif
      do j = 1, nn%layer(i)%number_neurons
         print*,"   Neuron", j
         print*,"         bias", nn%layer(i)%neuron(j)%bias
         print*,"       weight"
         do k = 1, nn%layer(i)%number_inputs
            print*,"             ", nn%layer(i)%neuron(j)%weight(k)
            enddo
         enddo
      enddo

   contains

      function activation_function(act_opt)
      implicit none
      character(len=10)                    :: activation_function
      integer                              :: act_opt

   select case(act_opt)
      case(act_sigmoid)
         activation_function = "sigmoid"
      case(act_ReLU)
         activation_function = "ReLu"
      case(act_tanh)
         activation_function = "tanh"
      case(act_tanh2)
         activation_function = "tanh2"
      case(act_SeLU)
         activation_function = "SeLu"
      case(act_lkyReLU)
         activation_function = "Leaky RelU"
      case(act_none)
         activation_function = "None"
      end select

      end function activation_function

   end subroutine print_network


! This routine writes the network layout, weights and
! biases to a file which can be used to save the trained
! netweork for reading into another program.

   subroutine write_nn(nn, filename, overwrite, not_final)
   implicit none
   type(neural_net)                        :: nn
   character(len=*)                        :: filename
   logical, optional                       :: overwrite
   logical, optional                       :: not_final
   integer, allocatable                    :: layout(:)
   integer                                 :: i, j
   integer                                 :: io_err
   logical                                 :: new_file

   new_file = .true.
   if( present(overwrite) ) then
      new_file = .not. overwrite
      endif

   if( new_file ) then
         open(10, file = filename, status = "new", form = "formatted",      &
                iostat = io_err)
         if( io_err /= 0 ) then
            print*, "Can't open file as new check file name or"
            print*, "specify overwrite = .true. to overwrite an"
            print*, "an existing file."
            stop
            endif
      else
         open(10, file = filename, status = "unknown", form = "formatted")
      endif

   allocate( layout(0:nn%number_layers) )
   layout(0) = nn%number_inputs
   do i = 1, nn%number_layers
      layout(i) = nn%layer(i)%number_neurons
      enddo

   write(10,*) nn%number_layers
   write(10,*) layout(:)

! Fix for interaction with pytorch

   do i = 1, nn%number_layers
      write(10,*) nn%layer(i)%neuron(1)%act_func
      do j = 1, nn%layer(i)%number_neurons
         write(10,*) nn%layer(i)%neuron(j)%bias
         write(10,*) nn%layer(i)%neuron(j)%weight(:)
         enddo
      enddo

   write(10,*) nn%normalise_input
   if( nn%normalise_input ) then
      write(10,*) nn%mean
      write(10,*) nn%sdev
      endif
   close(10)

   deallocate(layout)

   end subroutine write_nn

   include "minimisation.f90"
   include "utils.f90"
   include "transform.f90"

   include "cnn.f90"
   include "convolutions.f90"
   include "cnn_minimisation.f90"


!  include "mpi_nn.f90"
!  include "data_loader.f90"
end module neural_network
