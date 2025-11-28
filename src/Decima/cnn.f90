
   subroutine cnn_init_basic(cnn, input_layer )
   implicit none
   type(convol_net)                        :: cnn
   integer, dimension(:)                   :: input_layer
   integer                                 :: in_size

   in_size = size(input_layer)
   if( in_size /= 3 ) then
      print*,"Invalid size for the input of a 2D convolution"
      print*,"network: Array should be of size 3"
      print*,"Input array was ", in_size
      stop
      endif

   cnn%Nx = input_layer(1)
   cnn%Ny = input_layer(2)
   cnn%Nc = input_layer(3)

   allocate( cnn%image(cnn%Nx, cnn%Ny, cnn%Nc) )

   cnn%number_layers = 0
 
   end subroutine cnn_init_basic

   subroutine cnn_init_full(cnn, layout, conv_type, activation_func )
   implicit none
   type(convol_net)                        :: cnn
   integer, dimension(:)                   :: layout(:,:)
   integer, optional                       :: conv_type(:)
   integer, optional                       :: activation_func(:)
   integer, dimension(3)                   :: filter_size
   integer                                 :: ctype, cact
   integer                                 :: l, num_layers
   logical                                 :: error_check

   num_layers = size(layout,2)-1

   error_check = .false.

   if( size(layout,1) /= 3 )then
      print*,"Descriptor for filters should be 3"
      print*,"Supplied value is ", size(layout,1)
      error_check = .true.
      endif

   if( present(conv_type) ) then
      if( size(conv_type) /= num_layers ) then
         print*,"Array of convolution types is of length ", size(conv_type)
         print*,"it should be ", num_layers
         error_check = .true.
         endif
      endif

   if( present(activation_func) ) then
      if( size(activation_func) /= num_layers ) then
         print*,"Activation function array is of length ", size(activation_func)
         print*,"it should be ", num_layers
         error_check = .true.
         endif
      endif

   if( error_check ) stop

   filter_size = layout(:,1)
   call cnn_init_basic(cnn, filter_size)

   ctype = convol_same
   cact  = act_sigmoid

   do l = 1, num_layers
      filter_size = layout(:,l+1)
      if( present(conv_type) ) ctype = conv_type(l)
      if( present(activation_func) ) cact = activation_func(l)

      call cnn_append(cnn, filter_size, conv_type = ctype,                     &
                             activation_func = cact)
      enddo
 
   end subroutine cnn_init_full


   subroutine read_cnn(cnn, filename)
   implicit none
   type(convol_net)                        :: cnn
   character(len=*)                        :: filename
   integer, allocatable                    :: layout(:,:)
   integer, allocatable                    :: ctype(:), cact(:)
   integer                                 :: l, num_layers
   integer                                 :: io_err

   open(10, file=filename, status="old", form="formatted", iostat = io_err)
   if( io_err /= 0 ) then
      print*,"Can't open file! Check file exists"
      stop
      endif

   read(10,*) num_layers
   allocate(layout(3,num_layers+1))
   allocate(ctype(num_layers), cact(num_layers))

   read(10,*) layout(1,1), layout(2,1), layout(3,1)
   do l = 2, num_layers+1
      read(10,*) layout(1,l), layout(2,l), layout(3,l)
      read(10,*) cact(l-1), ctype(l-1)
      enddo

! Initialise the network

   call cnn_init_full(cnn, layout, conv_type = ctype,                          &
                               activation_func = cact )

! Now read the biases and filters

   do l = 1, cnn%number_layers
      read(10,*) cnn%struct(l)%biases(:)
      read(10,*) cnn%struct(l)%filter(:,:,:,:)
      enddo

   close(10)

   end subroutine read_cnn


   subroutine cnn_append(cnn, filters, conv_type, activation_func)
   implicit none
   type(convol_net)                        :: cnn
   integer, dimension(:)                   :: filters
   integer, optional                       :: conv_type
   integer, optional                       :: activation_func
   integer                                 :: conv2d_type
   integer                                 :: conv2d_act
   integer                                 :: l
   integer                                 :: P_l, Q_l
   integer                                 :: C_l, C_lm1
   integer                                 :: Nx, Ny

   type(cnn_layer)                         :: new_layer

   if( size(filters) /= 3 ) then
      print*,"Invalid size for the kernel for a 2D convolution."
      print*,"Array should be of size 3"
      print*,"Input array was ", size(filters)
      stop
      endif

! Extract size of filter

   P_l = filters(1)
   Q_l = filters(2)
   C_l = filters(3)

   if( present(conv_type) ) then
         conv2d_type = conv_type
      else
         conv2d_type = convol_same
      endif

   if( present(activation_func) ) then
         if( activation_func < 0 .or.                                     &
            activation_func > num_act_opts ) then
            print*," Unrecognised activation function for hidden layer"
            stop
            endif

         conv2d_act = activation_func
      else
         conv2d_act = act_sigmoid
      endif


! Get the size of the incoming (from previous layer) data
! if we are adding out first layer this is just what was used
! to initialise the network

   if( cnn%number_layers == 0 ) then
         C_lm1 = cnn%Nc
         Nx    = cnn%Nx
         Ny    = cnn%Ny
      else
         C_lm1 = cnn%struct(cnn%number_layers)%C_l
         Nx    = cnn%struct(cnn%number_layers)%Nx
         Ny    = cnn%struct(cnn%number_layers)%Ny
      endif

! Add the layer to the linked list

   if( cnn%number_layers == 0 ) then
        cnn%number_layers = 1
        allocate( cnn%struct(1) )
        call cnn_add(cnn%struct(1), P_l, Q_l, C_l, C_lm1, Nx, Ny,      &
             conv2d_type, conv2d_act)
      else
        call cnn_add(new_layer, P_l, Q_l, C_l, C_lm1, Nx, Ny,          &
             conv2d_type, conv2d_act)
        cnn%struct = [ cnn%struct, new_layer ]
        cnn%number_layers = cnn%number_layers + 1
      endif

   end subroutine cnn_append


   subroutine cnn_add(layer, P_l, Q_l, C_l, C_lm1, Nx, Ny, conv_type, conv_act)
   implicit none
   type(cnn_layer)                         :: layer
   integer                                 :: P_l, Q_l, C_l
   integer                                 :: C_lm1, Nx, Ny
   integer                                 :: conv_type, conv_act

   if( conv_type == convol_same ) then
      if( mod(P_l,2) /= 1 .or. mod(Q_l,2) /= 1 ) then
         print*,"  For same convolution filter must have odd dimensions"
         print*," Supplied filter size is ",P_l, Q_l
         stop
         endif
      endif

! Store sizes and offsets for the output layer
! Simplifies the backpropagation a little bit.
! Nx, Ny will be the layer output sizes and hi_l, hj_l
! are the offsets/halos in the convolution.

   layer%P_l   = P_l
   layer%Q_l   = Q_l
   layer%C_l   = C_l
   layer%C_lm1 = C_lm1

   layer%act_func  = conv_act
   layer%conv_type = conv_type

   select case(conv_type)
      case(convol_same)
         layer%Nx   = Nx
         layer%Ny   = Ny
         layer%hi_l = (P_l - 1)/2 + 1
         layer%hj_l = (Q_l - 1)/2 + 1
      case(convol_valid)
         layer%Nx   = Nx - P_l + 1
         layer%Ny   = Ny - Q_l + 1
         layer%hi_l = 1
         layer%hj_l = 1
      case(convol_full)
         layer%Nx   = Nx + P_l - 1
         layer%Ny   = Ny + Q_l - 1
         layer%hi_l = P_l
         layer%hj_l = Q_l
      case default
         print*,"Invalid convolution type :",conv_type
         stop
      end select

   if( allocated(layer%filter) ) then
      deallocate( layer%filter,   layer%biases)
      deallocate( layer%state,    layer%deriv)
      deallocate( layer%del_wght, layer%del_bias) 
      deallocate( layer%dw_prev,  layer%db_prev) 
      deallocate( layer%dw_sq,  layer%db_sq) 
      endif

   allocate( layer%filter(P_l, Q_l, C_lm1, C_l) )
   allocate( layer%biases(C_l) )

   allocate( layer%state(layer%Nx, layer%Ny, C_l) )
   allocate( layer%deriv(layer%Nx, layer%Ny, C_l) )

   allocate( layer%del_wght(P_l, Q_l, C_lm1, C_l) )
   allocate( layer%del_bias(C_l) )

   allocate( layer%dw_prev(P_l, Q_l, C_lm1, C_l) )
   allocate( layer%db_prev(C_l) )

   allocate( layer%dw_sq(P_l, Q_l, C_lm1, C_l) )
   allocate( layer%db_sq(C_l) )

! Random values for the cnn weights and biases

   call random_number( layer%filter )
   call random_number( layer%biases )

   layer%filter = 0.001*(layer%filter - 0.5)
   layer%biases = 0.001*(layer%biases - 0.5)

   layer%dw_prev = 0.0
   layer%db_prev = 0.0

   layer%dw_sq = 0.0
   layer%db_sq = 0.0

   end subroutine cnn_add


   subroutine cnn_scalar_out(cnn, in_img, out_img)
   implicit none
   type(convol_net)                        :: cnn
   real,           dimension(:,:,:)        :: in_img, out_img
   integer                                 :: num_layers
   integer                                 :: Nx, Ny, Nc
   integer                                 :: l

   num_layers = size(cnn%struct)

   if( num_layers < 1 ) then
      print*,"Need to insert layers first"
      stop
      endif

   if( size(in_img,1) /= cnn%Nx .or. size(in_img,2) /= cnn%Ny .or.             &
       size(in_img,3) /= cnn%Nc ) then
       
       print*,"Input array  ",  shape(in_img)
       print*,"It should be ", cnn%Nx, cnn%Ny, cnn%Nc
       stop
       endif

   Nx = cnn%struct(num_layers)%Nx
   Ny = cnn%struct(num_layers)%Ny
   Nc = cnn%struct(num_layers)%C_l

   if( size(out_img,1) /= Nx .or. size(out_img,2) /= Ny .or.                   &
       size(out_img,3) /= Nc ) then

       print*,"Output array is ",  shape(out_img)
       print*,"It should be    ", Nx, Ny, Nc
       stop
       endif


   cnn%image(:,:,:) = in_img(:,:,:)

   do l = 1, num_layers
      if( l == 1 ) then
            call convol2D(cnn%image, cnn%struct(l))
         else
            call convol2D(cnn%struct(l-1)%state, cnn%struct(l))
         endif
      enddo

   out_img(:,:,:) = cnn%struct(num_layers)%state(:,:,:)

   end subroutine cnn_scalar_out

   subroutine cnn_vector_out(cnn, in_img, out_img)
   implicit none
   type(convol_net)                        :: cnn
   real,           dimension(:,:,:,:)      :: in_img, out_img
   integer                                 :: num_layers
   integer                                 :: Nx, Ny, Nc
   integer                                 :: l, n
   integer                                 :: num_samples
   logical                                 :: err_check

   num_layers  = size(cnn%struct)
   num_samples = size(in_img,4)

   err_check = .false.

   if( num_layers < 1 ) then
      print*,"Need to insert layers first"
      err_check = .true.
      endif

   if( size(in_img,1) /= cnn%Nx .or. size(in_img,2) /= cnn%Ny .or.             &
       size(in_img,3) /= cnn%Nc ) then

      print*,"Input array  ",  shape(in_img)
      print*,"It should be ", cnn%Nx, cnn%Ny, cnn%Nc
      err_check = .true.
      endif

   if( num_samples /= size(out_img,4) ) then
      print*," Number of samples for output does not"
      print*," the number of inputs"
      print*,"  Input samples is ", num_samples
      print*," Output samples is ", size(out_img,4)
      err_check = .true.
      endif

   if( err_check ) stop

   Nx = cnn%struct(num_layers)%Nx
   Ny = cnn%struct(num_layers)%Ny
   Nc = cnn%struct(num_layers)%C_l

   if( size(out_img,1) /= Nx .or. size(out_img,2) /= Ny .or.                   &
       size(out_img,3) /= Nc ) then

       print*,"Output array is ",  shape(out_img)
       print*,"It should be    ", Nx, Ny, Nc
       stop
       endif


   do n = 1, num_samples
      cnn%image(:,:,:) = in_img(:,:,:,n)

      do l = 1, num_layers
         if( l == 1 ) then
               call convol2D(cnn%image, cnn%struct(l))
            else
               call convol2D(cnn%struct(l-1)%state, cnn%struct(l))
            endif
         enddo

      out_img(:,:,:,n) = cnn%struct(num_layers)%state(:,:,:)
      enddo

   end subroutine cnn_vector_out


   subroutine write_cnn(cnn,  filename, overwrite)
   implicit none
   type(convol_net)                        :: cnn
   character(len=*)                        :: filename
   logical, optional                       :: overwrite
   integer                                 :: l
   integer                                 :: io_err
   logical                                 :: new_file

   new_file = .true.
   if( present(overwrite) ) then
      new_file = .not. overwrite
      endif

   if( new_file ) then
         open(10, file = filename, status = "new", form = "formatted",         &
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

! First output the description of the network

   write(10,*) cnn%number_layers 
   write(10,*) cnn%Nx, cnn%Ny, cnn%Nc
   do l = 1, cnn%number_layers
      write(10,*) cnn%struct(l)%P_l, cnn%struct(l)%Q_l, cnn%struct(l)%C_l
      write(10,*) cnn%struct(l)%act_func, cnn%struct(l)%conv_type
      enddo

! Now output the biases and filters

   do l = 1, cnn%number_layers
      write(10,*) cnn%struct(l)%biases(:)
      write(10,*) cnn%struct(l)%filter(:,:,:,:)
      enddo

   close(10)

   end subroutine write_cnn
