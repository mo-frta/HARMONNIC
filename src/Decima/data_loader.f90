   subroutine nn_read_data(x,y, n, cfile)
   implicit none
   integer              :: n
   real, allocatable    :: x(:,:), y(:,:)
   character(len=*)     :: cfile

   real,    allocatable :: in_dat(:), out_dat(:)
   real,    allocatable :: x_data(:,:,:), y_data(:,:,:)
   integer              :: nt, ns, pe, k, i
   integer              :: nsize_in, nsize_out, header(3)

   integer              :: nsend, nrecv, mpi_err
   integer, allocatable :: mpi_req_in(:), mpi_req_out(:)
   integer              :: mpi_stat(MPI_STATUS_SIZE)
   integer              :: io_err

   call initialise_mpi()

   if( mype == 0 ) then
         allocate(mpi_req_in(0:number_pes-1))
         allocate(mpi_req_out(0:number_pes-1))

         open(8, file = cfile, form = "unformatted", status = "old",           &
                 access="stream", iostat = io_err)

         if( io_err /= 0 ) then
            print*,"An error occured while opening file:"
            print*,cfile
            call MPI_ABORT(MPI_COMM_WORLD,1,mpi_err)
            endif

         read(8, iostat = io_err) header
         n         = header(1)
         nsize_in  = header(2)
         nsize_out = header(3)

         allocate(in_dat(nsize_in), out_dat(nsize_out))

         if( io_err /= 0 ) then
            print*,"An error occured while reading number"
            print*,"data entries stored in the file:"
            print*,cfile
            call MPI_ABORT(MPI_COMM_WORLD,1,mpi_err)
            endif

         do pe = 1, number_pes-1
            call MPI_ISEND(header, 3, MPI_INTEGER, pe, 0, MPI_COMM_WORLD,      &
                           mpi_req_in(pe), mpi_err)
            enddo
      else
         call MPI_RECV(header, 3,MPI_INTEGER, 0, 0, MPI_COMM_WORLD,            &
                       mpi_stat, mpi_err)

         n         = header(1)
         nsize_in  = header(2)
         nsize_out = header(3)

      endif

! Wait for the data to be sent

   if( mype == 0 ) then
      do pe = 1, number_pes-1
         call MPI_WAIT(mpi_req_in(pe), mpi_stat,mpi_err)
         enddo
      endif

! Split the data over the number of CPU's. If it doesn't
! divide evenly just place the remainder in last processor.
! nt is data on each processor except the last where it's ns.
! ns >= nt so temporay array needs to be dimensioned to this
! but returned array must be correct.

   nt = n/number_pes
   ns = n - nt*number_pes

   ns = nt + ns
   if( mype == number_pes-1 ) then
         allocate(x(nsize_in,ns), y(nsize_out,ns))
      else
         allocate(x(nsize_in,nt), y(nsize_out,nt))
      endif

! Read data on cpu 0

   if( mype == 0 ) then

      allocate(x_data(nsize_in,ns,0:number_pes-1))
      allocate(y_data(nsize_out,ns,0:number_pes-1))

      pe = 0
      k  = 0
      do i = 1, n
         k = k + 1
         if( k > nt .and. pe < number_pes-1 ) then
            k  = 1
            pe = pe + 1
            endif

         read(8, iostat = io_err) in_dat

         if( io_err /= 0 ) then
            print*,"An error occured while reading input"
            print*,"data from file:"
            print*,cfile
            call MPI_ABORT(MPI_COMM_WORLD,1,mpi_err)
            endif

         read(8, iostat = io_err) out_dat

         if( io_err /= 0 ) then
            print*,"An error occured while reading ouput"
            print*,"data from file:"
            print*,cfile
            call MPI_ABORT(MPI_COMM_WORLD,1,mpi_err)
            endif

         x_data(:,k,pe) = in_dat(:)
         y_data(:,k,pe) = out_dat(:)
         enddo

      close(8)
      endif

! Now pass the data to relevant processors

   if( mype == 0 ) then
         do pe = 1, number_pes-1
            nsend = nt*nsize_in
            if( pe == number_pes-1 ) nsend = ns*nsize_in

            call MPI_ISEND(x_data(1,1,pe), nsend, real_type,                  &
                        pe, 0, MPI_COMM_WORLD, mpi_req_in(pe), mpi_err)

            nsend = nt*nsize_out
            if( pe == number_pes-1 ) nsend = ns*nsize_out

            call MPI_ISEND(y_data(1,1,pe), nsend, real_type,                  &
                        pe, 1, MPI_COMM_WORLD, mpi_req_out(pe), mpi_err)
            enddo

         do k = 1, nt
            x(:,k) = x_data(:,k, 0)
            y(:,k) = y_data(:,k, 0)
            enddo
      else
         nrecv = nt*nsize_in
         if( mype == number_pes-1 ) nrecv = ns*nsize_in

         call MPI_RECV(x,nrecv,real_type,                                      &
                       0, 0, MPI_COMM_WORLD, mpi_stat, mpi_err)

         nrecv = nt*nsize_out
         if( mype == number_pes-1 ) nrecv = ns*nsize_out

         call MPI_RECV(y,nrecv,real_type,                                      &
                       0, 1, MPI_COMM_WORLD, mpi_stat, mpi_err)

      endif

! Done so deallocate temporary arrays after clearing the
! mpi requests 

   if( mype == 0 ) then
         do pe = 1, number_pes-1
            call MPI_WAIT(mpi_req_in(pe), mpi_stat,mpi_err)
            call MPI_WAIT(mpi_req_out(pe),mpi_stat,mpi_err)
            enddo

         deallocate(x_data, y_data, mpi_req_in, mpi_req_out)
         deallocate(in_dat, out_dat)
         n = nt
      else
         n = ns
      endif

   end subroutine nn_read_data


   subroutine cnn_read_data(x,y, n, cfile)
   implicit none
   integer              :: n
   real, allocatable    :: x(:,:,:,:), y(:,:,:,:)
   character(len=*)     :: cfile

   real,    allocatable :: in_dat(:), out_dat(:)
   real,    allocatable :: x_data(:,:,:), y_data(:,:,:)
   integer              :: nt, ns, pe, kk, i, j, k, l
   integer              :: nsize_in, nsize_out, header(7)

   integer              :: nsend, nrecv, mpi_err
   integer, allocatable :: mpi_req_in(:), mpi_req_out(:)
   integer              :: mpi_stat(MPI_STATUS_SIZE)
   integer              :: io_err
   integer              :: Nx_in,  Ny_in,  Nc_in
   integer              :: Nx_out, Ny_out, Nc_out

   call initialise_mpi()

   if( mype == 0 ) then
         allocate(mpi_req_in(0:number_pes-1))
         allocate(mpi_req_out(0:number_pes-1))

         open(8, file = cfile, form = "unformatted", status = "old",           &
                 access="stream", iostat = io_err)

         if( io_err /= 0 ) then
            print*,"An error occured while opening file:"
            print*,cfile
            call MPI_ABORT(MPI_COMM_WORLD,1,mpi_err)
            endif

         read(8, iostat = io_err) header

         n         = header(1)

         Nx_in     = header(2)
         Ny_in     = header(3)
         Nc_in     = header(4)

         Nx_out    = header(5)
         Ny_out    = header(6)
         Nc_out    = header(7)

         nsize_in  = Nx_in*Ny_in*Nc_in
         nsize_out = Nx_out*Ny_out*Nc_out

         allocate(in_dat(nsize_in), out_dat(nsize_out))

         if( io_err /= 0 ) then
            print*,"An error occured while reading number"
            print*,"data entries stored in the file:"
            print*,cfile
            call MPI_ABORT(MPI_COMM_WORLD,1,mpi_err)
            endif

         do pe = 1, number_pes-1
            call MPI_ISEND(header, 7, MPI_INTEGER, pe, 0, MPI_COMM_WORLD,      &
                           mpi_req_in(pe), mpi_err)
            enddo
      else
         call MPI_RECV(header, 7,MPI_INTEGER, 0, 0, MPI_COMM_WORLD,            &
                       mpi_stat, mpi_err)

         Nx_in     = header(2)
         Ny_in     = header(3)
         Nc_in     = header(4)

         Nx_out    = header(5)
         Ny_out    = header(6)
         Nc_out    = header(7)

         nsize_in  = Nx_in*Ny_in*Nc_in
         nsize_out = Nx_out*Ny_out*Nc_out
      endif

! Wait for the data to be sent

   if( mype == 0 ) then
      do pe = 1, number_pes-1
         call MPI_WAIT(mpi_req_in(pe), mpi_stat,mpi_err)
         enddo
      endif

! Split the data over the number of CPU's. If it doesn't
! divide evenly just place the remainder in last processor.
! nt is data on each processor except the last where it's ns.
! ns >= nt so temporay array needs to be dimensioned to this
! but returned array must be correct.

   nt = n/number_pes
   ns = n - nt*number_pes

   ns = nt + ns
   if( mype == number_pes-1 ) then
         allocate(x(Nx_in,Ny_in,Nc_in,ns))
         allocate(y(Nx_out,Ny_out,Nc_out,ns))
      else
         allocate(x(Nx_in,Ny_in,Nc_in,nt))
         allocate(y(Nx_out,Ny_out,Nc_out,nt))
      endif

! Read data on cpu 0

   if( mype == 0 ) then

      allocate(x_data(nsize_in,ns,0:number_pes-1))
      allocate(y_data(nsize_out,ns,0:number_pes-1))

      pe = 0
      k  = 0
      do i = 1, n
         k = k + 1
         if( k > nt .and. pe < number_pes-1 ) then
            k  = 1
            pe = pe + 1
            endif

         read(8, iostat = io_err) in_dat

         if( io_err /= 0 ) then
            print*,"An error occured while reading input"
            print*,"data from file:"
            print*,cfile
            call MPI_ABORT(MPI_COMM_WORLD,1,mpi_err)
            endif

         read(8, iostat = io_err) out_dat

         if( io_err /= 0 ) then
            print*,"An error occured while reading ouput"
            print*,"data from file:"
            print*,cfile
            call MPI_ABORT(MPI_COMM_WORLD,1,mpi_err)
            endif

         x_data(:,k,pe) = in_dat(:)
         y_data(:,k,pe) = out_dat(:)
         enddo

      close(8)
      endif

! Now pass the data to relevant processors

   if( mype == 0 ) then
         do pe = 1, number_pes-1
            nsend = nt*nsize_in
            if( pe == number_pes-1 ) nsend = ns*nsize_in

            call MPI_ISEND(x_data(1,1,pe), nsend, real_type,                   &
                        pe, 0, MPI_COMM_WORLD, mpi_req_in(pe), mpi_err)

            nsend = nt*nsize_out
            if( pe == number_pes-1 ) nsend = ns*nsize_out

            call MPI_ISEND(y_data(1,1,pe), nsend, real_type,                   &
                        pe, 1, MPI_COMM_WORLD, mpi_req_out(pe), mpi_err)
            enddo

         do kk = 1, nt
            l = 0
            do k = 1, Nc_in
               do j = 1, Ny_in
                  do i = 1, Nx_in
                     l = l + 1
                     x(i,j,k,kk) = x_data(l,kk, 0)
                     enddo
                  enddo
               enddo
            l = 0
            do k = 1, Nc_out
               do j = 1, Ny_out
                  do i = 1, Nx_out
                     l = l + 1
                     y(i,j,k,kk) = y_data(l,kk, 0)
                     enddo
                  enddo
               enddo
            enddo
      else
         nrecv = nt*nsize_in
         if( mype == number_pes-1 ) nrecv = ns*nsize_in

         call MPI_RECV(x,nrecv,real_type,                                      &
                       0, 0, MPI_COMM_WORLD, mpi_stat, mpi_err)

         nrecv = nt*nsize_out
         if( mype == number_pes-1 ) nrecv = ns*nsize_out

         call MPI_RECV(y,nrecv,real_type,                                      &
                       0, 1, MPI_COMM_WORLD, mpi_stat, mpi_err)

      endif

! Done so deallocate temporary arrays after clearing the
! mpi requests 

   if( mype == 0 ) then
         do pe = 1, number_pes-1
            call MPI_WAIT(mpi_req_in(pe), mpi_stat,mpi_err)
            call MPI_WAIT(mpi_req_out(pe),mpi_stat,mpi_err)
            enddo

         deallocate(x_data, y_data, mpi_req_in, mpi_req_out)
         deallocate(in_dat, out_dat)
         n = nt
      else
         n = ns
      endif

   end subroutine cnn_read_data
