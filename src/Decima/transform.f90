
   subroutine calculate_statistics(nn, x)
   implicit none
   type(neural_net)                        :: nn
   real                                    :: x(:,:)
   real,   allocatable                     :: mn(:), sd(:)
   real,   allocatable                     :: ps(:)
   integer                                 :: number_samples
   integer                                 :: tot_num_samp
   integer                                 :: i, k

   number_samples = size(x,2)

   if( allocated(nn%mean) .or. allocated(nn%sdev) ) then
      print*," The normalise coefficients have already"
      print*," allocated! Either you've called the routine"
      print*," Twice or somethings gone wrong."
      endif

   tot_num_samp = number_samples

   nn%normalise_input = .true.
   allocate( nn%mean(nn%number_inputs) )
   allocate( nn%sdev(nn%number_inputs) )

   allocate( mn(nn%number_inputs) )
   allocate( sd(nn%number_inputs) )
   allocate( ps(nn%number_inputs) )

   ps = 0.0
   do i = 1, number_samples
      do k = 1, nn%number_inputs
         ps(k) = ps(k) + x(k,i)
         enddo
      enddo

   mn = ps

   nn%mean = mn/real(tot_num_samp)

   ps = 0.0
   do i = 1, number_samples
      do k = 1, nn%number_inputs
         ps(k) = ps(k) + ( x(k,i) - nn%mean(k) )**2
         enddo
      enddo

   sd = ps

   nn%sdev = sqrt( sd / real(tot_num_samp) )

   deallocate(ps, mn, sd)
 
   end subroutine calculate_statistics


   subroutine scale_input_scalar(nn, x)
   implicit none
   type(neural_net)                        :: nn
   real                                    :: x(:)
   integer                                 :: i

   if( .not. nn%normalise_input ) then
      print*," You're trying to normalise an input field"
      print*," whose statistics haven't been calculated yet"
      stop
      endif

   do i = 1, nn%number_inputs
      x(i) = ( x(i) - nn%mean(i) )/nn%sdev(i)
      enddo

   end subroutine scale_input_scalar

   subroutine scale_input_scalar_cp(nn, x, y)
   implicit none
   type(neural_net)                        :: nn
   real                                    :: x(:), y(:)
   integer                                 :: i

   if( .not. nn%normalise_input ) then
      print*," You're trying to normalise an input field"
      print*," whose statistics haven't been calculated yet"
      stop
      endif

   if( size(x) /= size(y) ) then
      print*," In scaling array sizes don't match"
      print*,"  Input array is ", size(x)
      print*," Output array is ", size(y)
      stop
      endif

   do i = 1, nn%number_inputs
      y(i) = ( x(i) - nn%mean(i) )/nn%sdev(i)
      enddo

   end subroutine scale_input_scalar_cp


   subroutine scale_input_vector(nn, x)
   implicit none
   type(neural_net)                        :: nn
   real                                    :: x(:,:)
   integer                                 :: i, j

   if( .not. nn%normalise_input ) then
      print*," You're trying to normalise an input field"
      print*," whose statistics haven't been calculated yet"
      stop
      endif

   do j = 1, size(x,2)
      do i = 1, nn%number_inputs
         x(i,j) = ( x(i,j) - nn%mean(i) )/nn%sdev(i)
         enddo
      enddo

   end subroutine scale_input_vector

   subroutine scale_input_vector_cp(nn, x, y)
   implicit none
   type(neural_net)                        :: nn
   real                                    :: x(:,:), y(:,:)
   integer                                 :: i, j

   if( .not. nn%normalise_input ) then
      print*," You're trying to normalise an input field"
      print*," whose statistics haven't been calculated yet"
      stop
      endif

   if( size(x,1) /= size(y,1) .or. size(x,2) /= size(y,2)) then
      print*," In scaling array sizes don't match"
      print*,"  Input array is ", size(x,1), size(x,2)
      print*," Output array is ", size(y,1), size(y,2)
      stop
      endif

   do j = 1, size(x,2)
      do i = 1, nn%number_inputs
         y(i,j) = ( x(i,j) - nn%mean(i) )/nn%sdev(i)
         enddo
      enddo

   end subroutine scale_input_vector_cp
