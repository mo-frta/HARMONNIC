   subroutine convol2D(x, layer)
   implicit none
   real,    dimension(:,:,:),  intent(in)  :: x
   type(cnn_layer)                         :: layer
   real                                    :: y
   integer                                 :: ctype
   integer                                 :: i, j, k, l
   integer                                 :: ii, jj, kk
   integer                                 :: io, jo
   integer                                 :: i_off, j_off
   integer                                 :: P_l, Q_l, C_l, C_lm1
   integer                                 :: Nx, Ny, Nc, Mx, My
   integer                                 :: i_s, i_e, j_s, j_e
   logical                                 :: err_check = .false.

   ctype = layer%conv_type

! Get input image and filter sizes

   Mx    = size(x,1); My  = size(x,2); Nc  = size(x,3)
   P_l   = layer%P_l; Q_l = layer%Q_l; C_l = layer%C_l
   C_lm1 = layer%C_lm1

! Calculate convolution output size

   Nx    = layer%Nx;   Ny    = layer%Ny
   i_off = layer%hi_l; j_off = layer%hj_l

!  if( Nx /= Mx .or. Ny /= Mx ) then
!     print*,"Output field size does not match!"
!     print*,"   values set are    ", Nx, Nx
!     print*,"   values from input ", Mx, My
!     err_check = .true.
!     endif
   if( C_lm1 /= Nc ) then
      print*,"Number of input features do not match!"
      print*,"   Input field has ",Nc
      print*,"   Expecting       ",C_lm1
      err_check = .true.
      endif
   if( err_check ) stop

   do l = 1, C_l
      do j = 1, Ny

! ranges for jj - 1 to Q_l but we can clip out the
! out of range values

         j_s = max(1, 1 - j + j_off)
         j_e = min(Q_l, My - j + j_off)
         do i = 1, Nx

            i_s = max(1, 1 - i + i_off)
            i_e = min(P_l, Mx - i + i_off)

            y = layer%biases(l)
            do k = 1, C_lm1
               do jj = j_s, j_e
                  jo = j + jj - j_off
                     do ii = i_s, i_e
                        io = i + ii - i_off
                        y = y + layer%filter(ii,jj,k,l)*x(io,jo,k)
                        enddo

                  enddo
               enddo
            layer%state(i,j,l) = sigmoid(y,layer%act_func)
            layer%deriv(i,j,l) = sigmoid_deriv(y,layer%act_func)
            enddo
         enddo
      enddo

   end subroutine convol2D
