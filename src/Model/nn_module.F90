module nn_mod
   use module_control,                 only : NN_FILE_PATH
   use params,                         only : N_levels, N_phi, i_start, i_end, j_start, j_end
   use neural_network
   integer, parameter                      :: max_samples = 10
   integer, parameter                      :: num_ij_vals = 2*N_phi
   integer, parameter                      :: nn_layers   = 9
   integer                                 :: nn_out
   integer                                 :: n_train
   real, allocatable, dimension(:,:,:,:)   :: u_train, u_truth
   real, allocatable, dimension(:,:,:,:)   :: v_train, v_truth
   real, allocatable, dimension(:,:,:,:)   :: w_train, w_truth
   real, allocatable, dimension(:,:,:,:)   :: t_train, t_truth
   real, allocatable, dimension(:,:,:,:)   :: p_train, p_truth
   real, allocatable, dimension(:,:,:)     :: L_train, L_truth
   real, allocatable, dimension(:,:,:)     :: z_train
   real, allocatable, dimension(:)         :: Y_out, X_in, dE

   real, dimension(num_ij_vals)              :: l_pred
   real, dimension(N_levels,num_ij_vals)     :: u_pred, v_pred
   real, dimension(0:N_levels,num_ij_vals)   :: w_pred, T_pred
   real, dimension(0:N_levels+1,num_ij_vals) :: P_pred

   logical  :: nn_training, restart_training, rand_data
   logical  :: adam_optimiser
   integer  :: number_epochs, number_samples
   integer  :: save_frequency
   real     :: lr, momentum_param

   type(neural_net)                        :: nnet 

   integer, dimension(2,num_ij_vals)       :: ij_vals

! Means and standard deviations 

   real                                    :: p_mn, L_mn, T_mn
   real                                    :: u_mn, v_mn, w_mn

   real                                    :: p_sd, L_sd, T_sd
   real                                    :: u_sd, v_sd, w_sd

   real                                    :: Su_mn, Sv_mn, St_mn
   real                                    :: Su_sd, Sv_sd, St_sd

   real                                    :: dE_scale
contains

! When starting up read the namelist controlling the
! network training and allocate space for storing the
! training data

   subroutine init_nn_data()
   use params
   implicit none

   call read_nn_nml()

! If we're training the model we need to make room to store the
! training data:

   if( nn_training ) then
      allocate( u_train(i_start:i_end,j_start:j_end,N_levels,n_train),                               &
                u_truth(i_start:i_end,j_start:j_end,N_levels,n_train),                               &
                v_train(i_start:i_end,j_start:j_end,N_levels,n_train),                               &
                v_truth(i_start:i_end,j_start:j_end,N_levels,n_train) )

      allocate( w_train(i_start:i_end,j_start:j_end,0:N_levels,n_train),                             &
                w_truth(i_start:i_end,j_start:j_end,0:N_levels,n_train),                             &
                t_train(i_start:i_end,j_start:j_end,0:N_levels,n_train),                             &
                t_truth(i_start:i_end,j_start:j_end,0:N_levels,n_train) )
      allocate( p_train(i_start:i_end,j_start:j_end,0:N_levels+1,n_train), p_truth(i_start:i_end,j_start:j_end,0:N_levels+1,n_train) )

      allocate( l_train(i_start:i_end,j_start:j_end,n_train), l_truth(i_start:i_end,j_start:j_end,n_train) )
      allocate( z_train(i_start:i_end,j_start:j_end,n_train) )

      call read_training_data()
      endif

   call initialise_network()

   call read_stats()

   end subroutine init_nn_data
      

! Read the namelist that controls the training of the 
! neural net

   subroutine read_nn_nml()
   implicit none
   NAMELIST/nn_control/ nn_training, restart_training, rand_data,              &
                        adam_optimiser, number_epochs, number_samples,         &
                        lr, momentum_param, save_frequency

   nn_training      = .true.
   restart_training = .false.
   rand_data        = .false.
   adam_optimiser   = .true.
   number_epochs    = 500
   number_samples   = 10
   lr               = 0.01
   momentum_param   = 0.1
   save_frequency   = -1

   open(8, action='read', file="nn_control.nml")

   read(8, nml=nn_control)

   close(8)

   n_train  = number_samples

   if( n_train > max_samples ) then
      n_train = max_samples
      endif

   end subroutine read_nn_nml


! Read a back of samples from the trainig data
! files

   subroutine read_training_data()
   use primary_fields
   use grid, only : z_surf
   use nc_files
   implicit none
   character(len=4)                :: cnum
   character(len=32)               :: filepath
   integer, dimension(max_samples) :: dataset
   integer                         :: cnt, err
   integer                         :: i, j, k
   integer                         :: seed_size, samp
   integer, allocatable            :: rnd_seed(:)

   filepath = NN_FILE_PATH

   call random_seed(size = seed_size)

   allocate(rnd_seed(seed_size))

   open(10, file = "rand_seed.dat", form="formatted", status = "old",          &
            iostat = err)
   if( err /= 0 ) then
         do cnt = 1, seed_size
            rnd_seed(cnt) = cnt
            enddo
         write(10,*) rnd_seed
      else
         read(10,*) rnd_seed
      endif
   close(10)

   call random_seed(put = rnd_seed)

   dataset = shuffle(max_samples)

   do cnt = 1, n_train
      samp = dataset(cnt)
      if( .not. rand_data ) samp = cnt

      write(cnum,"(I4.4)") samp
      call read_nc_dump(trim(filepath)//"train_"//cnum//".nc")

      do i = i_start, i_end
         do j = j_start, j_end
            z_train(i,j,cnt)   = z_surf(i,j)
            L_train(i,j,cnt)   = log_ps(i,j)
            w_train(i,j,0,cnt) = etadot(i,j,0)
            p_train(i,j,0,cnt) = P(i,j,0)
            t_train(i,j,0,cnt) = Temp(i,j,0)
            do k = 1, N_levels
               u_train(i,j,k,cnt) = u(i,j,k)
               v_train(i,j,k,cnt) = v(i,j,k)
               w_train(i,j,k,cnt) = etadot(i,j,k)
               t_train(i,j,k,cnt) = Temp(i,j,k)
               p_train(i,j,k,cnt) = P(i,j,k)
               enddo
            p_train(i,j,k,cnt) = P(i,j,k)
            enddo
         enddo

      call read_nc_dump(trim(filepath)//"truth_"//cnum//".nc")

      do i = i_start, i_end
         do j = j_start, j_end
            L_truth(i,j,cnt)   = log_ps(i,j)
            w_truth(i,j,0,cnt) = etadot(i,j,0)
            p_truth(i,j,0,cnt) = P(i,j,0)
            t_truth(i,j,0,cnt) = Temp(i,j,0)
            do k = 1, N_levels
               u_truth(i,j,k,cnt) = u(i,j,k)
               v_truth(i,j,k,cnt) = v(i,j,k)
               w_truth(i,j,k,cnt) = etadot(i,j,k)
               t_truth(i,j,k,cnt) = Temp(i,j,k)
               p_truth(i,j,k,cnt) = P(i,j,k)
               enddo
            p_truth(i,j,k,cnt) = P(i,j,k)
            enddo
         enddo

      enddo

   end subroutine read_training_data

   subroutine read_stats()
   implicit none
   open(8, file = "statistics.dat", status = "old", form = "formatted")

   read(8,*) l_mn, l_sd
   read(8,*) p_mn, p_sd
   read(8,*) t_mn, t_sd
   read(8,*) u_mn, u_sd
   read(8,*) v_mn, v_sd
   read(8,*) w_mn, w_sd

   read(8,*) Su_mn, Su_sd
   read(8,*) Sv_mn, Sv_sd
   read(8,*) St_mn, St_sd

   close(8)

   l_sd = 1.0/l_sd
   t_sd = 1.0/t_sd
   p_sd = 1.0/p_sd
   u_sd = 1.0/u_sd
   v_sd = 1.0/v_sd
   w_sd = 1.0/w_sd

!  Su_sd = 1.0/Su_sd
!  Sv_sd = 1.0/Sv_sd
!  St_sd = 1.0/St_sd

   dE_scale = Su_sd/St_sd

   print*," recalings are :-"
   print*,"             u   ", u_mn, u_sd
   print*,"             v   ", v_mn, v_sd
   print*,"             w   ", w_mn, w_sd
   print*,"             L   ", l_mn, l_sd
   print*,"             P   ", p_mn, P_sd
   print*,"             T   ", T_mn, T_sd
   print*," "
   print*,"            Su   ", Su_mn, Su_sd
   print*,"            Sv   ", Sv_mn, Sv_sd
   print*,"            St   ", St_mn, St_sd
   print*," "
   print*,"            dE   ", dE_scale

   end subroutine read_stats


! This routine copies a training sample into the
! dynamical cores primary fields so that time steps
! can be performed during training

   subroutine copy_sample(samp)
   use primary_fields
   use grid, only : z_surf
   implicit none
   integer                             :: samp
   integer                             :: i, j, k

   k = N_levels + 1
   do i = i_start, i_end
      do j = j_start, j_end
         z_surf(i,j)   = z_train(i,j, samp)
         log_ps(i,j)   = L_train(i,j, samp)
         etadot(i,j,0) = w_train(i,j,0, samp)
         P(i,j,0)      = p_train(i,j,0, samp)
         P(i,j,k)      = p_train(i,j,k, samp)
         Temp(i,j,0)   = t_train(i,j,0, samp)
         enddo
      enddo

   do k = 1, N_levels
      do i = i_start, i_end
         do j = j_start, j_end
            u(i,j,k)      = u_train(i,j,k, samp)
            v(i,j,k)      = v_train(i,j,k, samp)
            etadot(i,j,k) = w_train(i,j,k, samp)
            Temp(i,j,k)   = T_train(i,j,k, samp)
            P(i,j,k)      = p_train(i,j,k, samp)
            enddo
         enddo
      enddo

   call etadot_at_p()

   end subroutine copy_sample


! This code is used to initialise the neural network
! either with pre/partially trained values or random ones

   subroutine initialise_network()
   use params, only : N_levels
   use module_control, only : NN_FILE_PATH
   implicit none
   logical                             :: nnfile_exists
   integer                             :: nn_in, n_bk
   integer, dimension(nn_layers)       :: nn_layout

! this is problem dependent and is likely to change
! so no point in being too clever about things
! 

   nn_out       = 3*N_levels + 1 ! space for S_u, S_v & S_t

   nn_in        = 4*N_levels + 3  ! u,v, T, P
   nn_in        = nn_in + 2*nn_in ! lambda/phi derivatives
   nn_in        = nn_in + 3       ! log_ps + derivatives
   nn_in        = nn_in + 2       ! cos_phi & sin_phi
   nn_in        = nn_in + N_levels ! etadot_p

   n_bk         = 5*N_levels + 4

   nn_layout(:) = nn_out

   nn_layout(1) = nn_in
   nn_layout(2) = nn_in
   nn_layout(3) = nn_in

   inquire( file = NN_FILE_PATH, exist = nnfile_exists )

   if( nn_training ) then
         if( restart_training .or. .not. nnfile_exists ) then
               call init_network(nnet, nn_layout, init_rand = 0.2)
               call reset_activation(nnet, hidden_layer_activation = act_tanh)
               call reset_activation(nnet, output_layer_activation = act_none)
            else
               call init_network(nnet, NN_FILE_PATH)
            endif
      else ! not training but running with a neural net
         if( nnfile_exists ) then
               call init_network(nnet, NN_FILE_PATH)
            else
               print*,"File ", NN_FILE_PATH
               print*,"does not exist"
               call init_network(nnet,nn_layout)
               stop
            endif
      endif

   allocate(Y_out(nn_out), X_in(nn_in))
   allocate(dE(nn_out))

   end subroutine initialise_network

   subroutine copy_to_nn(i,j)
   use primary_fields
   use grid
   implicit none
   integer                   :: i, j
   integer                   :: k, kk
   real                      :: rdx, rdy

   rdx = 0.5*r_h1(j)/dlambda
   rdy = 0.5*r_h2/dphi

! Also rescale using the mean and variances

! copy inputs from the fields into the neural networks
! input

   kk = N_levels + 1
   X_in(1) = (log_ps(i,j) - L_mn) *L_sd

   X_in(2) = rdx*(log_ps(i+1,j) - log_ps(i-1,j)) *L_sd
   X_in(3) = rdy*(log_ps(i,j+1) - log_ps(i,j-1)) *L_sd

   X_in(4) = cos_phi(j)
   X_in(5) = sin_phi(j)

   X_in(6)  = (Temp(i,j,0) - T_mn)*T_sd
   X_in(7)  = rdx*(Temp(i+1,j,0) - Temp(i-1,j,0)) *T_sd
   X_in(8)  = rdy*(Temp(i,j+1,0) - Temp(i,j-1,0)) *T_sd

   X_in(9)  = (P(i,j,0) - P_mn) *P_sd
   X_in(10) = rdx*(P(i+1,j,0) - P(i-1,j,0)) *P_sd
   X_in(11) = rdy*(P(i,j+1,0) - P(i,j-1,0)) *P_sd

   X_in(12) = (P(i,j,kk) - P_mn) *P_sd
   X_in(13) = rdx*(P(i+1,j,kk) - P(i-1,j,kk)) *P_sd
   X_in(14) = rdy*(P(i,j+1,kk) - P(i,j-1,kk)) *P_sd

   kk = 15
   do k = 1, N_levels
      X_in(kk)   = (u(i,j,k) - u_mn) *u_sd
      X_in(kk+1) = (v(i,j,k) - v_mn) *v_sd
      X_in(kk+2) = (P(i,j,k) - P_mn) *P_sd
      X_in(kk+3) = (Temp(i,j,k) - T_mn) *T_sd
      kk         = kk + 4

      X_in(kk)   = rdx*(u(i+1,j,k) - u(i-1,j,k)) *u_sd
      X_in(kk+1) = rdx*(v(i+1,j,k) - v(i-1,j,k)) *v_sd
      X_in(kk+2) = rdx*(P(i+1,j,k) - P(i-1,j,k)) *P_sd
      X_in(kk+3) = rdx*(Temp(i+1,j,k) - Temp(i-1,j,k)) *T_sd
      kk         = kk + 4

      X_in(kk)   = rdy*(u(i,j+1,k) - u(i,j-1,k)) *u_sd
      X_in(kk+1) = rdy*(v(i,j+1,k) - v(i,j-1,k)) *v_sd
      X_in(kk+2) = rdy*(P(i,j+1,k) - P(i,j-1,k)) *P_sd
      X_in(kk+3) = rdy*(Temp(i,j+1,k) - Temp(i,j-1,k)) *T_sd
      kk         = kk + 4

      X_in(kk) = (etadot_p(i,j,k) - w_mn) *w_sd
      kk       = kk + 1
      enddo

   call network_output(nnet, X_in, Y_out)

   end subroutine copy_to_nn

end module nn_mod
