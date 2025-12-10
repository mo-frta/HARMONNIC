subroutine linear_interp(q_in, q_out, N, id,jd,kd, sx, sy, sz)
use params
implicit none
integer                         :: N
real,    dimension(i_start:i_end, j_start:j_end, N)     :: q_in
real,    dimension(i_start:i_end, j_start:j_end, N)     :: q_out
real,    dimension(N_lambda, N_phi, N)     :: sx, sy, sz
integer, dimension(N_lambda, N_phi, N)     :: id, jd, kd
real,    dimension(2,2)         :: z_int
real,    dimension(2)           :: x_int
integer                         :: i, j, k
integer                         :: ip, jp, kp, kpp1

!$OMP PARALLEL DO PRIVATE(ip,jp,kp, kpp1, x_int, z_int)
do k = 1, N
   do j = 1, N_phi
      do i = 1, N_lambda
         ip   = id(i,j,k)
         jp   = jd(i,j,k)
         kp   = kd(i,j,k)
         kpp1 = kp+1

! z interpolation for corners

         z_int(1,1) = q_in(ip,jp,kp)                                           &
                     + sz(i,j,k)*(q_in(ip,jp,kpp1) - q_in(ip,jp,kp))

         z_int(2,1) = q_in(ip+1,jp,kp)                                         &
                     + sz(i,j,k)*(q_in(ip+1,jp,kpp1) - q_in(ip+1,jp,kp))

         z_int(1,2) = q_in(ip,jp+1,kp)                                         &
                     + sz(i,j,k)*(q_in(ip,jp+1,kpp1) - q_in(ip,jp+1,kp))

         z_int(2,2) = q_in(ip+1,jp+1,kp)                                       &
                     + sz(i,j,k)*(q_in(ip+1,jp+1,kpp1) - q_in(ip+1,jp+1,kp))


! x inpterpolation

         x_int(1) = z_int(1,1) + sx(i,j,k)*(z_int(2,1) - z_int(1,1))
         x_int(2) = z_int(1,2) + sx(i,j,k)*(z_int(2,2) - z_int(1,2))

! Now do final y interpolation

         q_out(i,j,k) = x_int(1) + sy(i,j,k)*(x_int(2) - x_int(1))

         enddo
      enddo
   enddo
!$OMP END PARALLEL DO

end subroutine linear_interp


subroutine cubic_interp(q_in, q_out, N, id,jd,kd, sx, sy, sz)
use params
implicit none
integer                         :: N
real,    dimension(i_start:i_end, j_start:j_end, N)     :: q_in
real,    dimension(i_start:i_end, j_start:j_end, N)     :: q_out
real,    dimension(N_lambda, N_phi, N)     :: sx, sy, sz
integer, dimension(N_lambda, N_phi, N)     :: id, jd, kd

real,   dimension(-1:2,-1:2)   :: z_int
real,   dimension(-1:2)        :: x_int
real                           :: Am1, A_0
real                           :: Ap1
real                           :: Bm1, B_0
real                           :: Bp1
real                           :: tx, ty, tz
integer                        :: i, j, k
integer                        :: ii, jj
integer                        :: ip, jp, kp, kpp1

!$OMP PARALLEL DO PRIVATE(ip,jp,kp, kpp1, tx,ty,tz, x_int,z_int,       &
!$OMP&                    Am1,A_0,Ap1, Bm1,B_0,Bp1)
do k = 1, N
   do j = 1, N_phi
      do i = 1, N_lambda

! These are defined for convience

         ip   = id(i,j,k)
         jp   = jd(i,j,k)
         kp   = kd(i,j,k)
         kpp1 = kp+1

         tx = sx(i,j,k)
         ty = sy(i,j,k)
         tz = sz(i,j,k)

         if( kp == 1 .or. kp == N-1 ) then

! at top and bottom use linear interpolation

               do jj = -1, 2
                  do ii = -1, 2
                     z_int(ii,jj) = q_in(ip+ii,jp+jj,kp) +                     &
                                    tz*(q_in(ip+ii,jp+jj,kpp1) -               &
                                        q_in(ip+ii,jp+jj,kp))
                     enddo
                  enddo

            else

! Use cubic Lagrange in vertical

               Am1 = -tz*(tz-1.0)*(tz-2.0)/6.0
               A_0 =  (tz+1.0)*(tz-1.0)*(tz-2.0)/2.0
               Ap1 = -tz*(tz+1.0)*(tz-2.0)/2.0

               do jj = -1, 2
                  do ii = -1, 2
                     z_int(ii,jj) = Am1*(q_in(ip+ii,jp+jj,kp-1) -              &
                                         q_in(ip+ii,jp+jj,kp+2)) +             &
                                    A_0*(q_in(ip+ii,jp+jj,kp)   -              &
                                         q_in(ip+ii,jp+jj,kp+2)) +             &
                                    Ap1*(q_in(ip+ii,jp+jj,kp+1) -              &
                                         q_in(ip+ii,jp+jj,kp+2)) +             &
                                         q_in(ip+ii,jp+jj,kp+2)
                     enddo
                  enddo
            endif

         Am1 = -tx*(tx-1.0)*(tx-2.0)/6.0
         A_0 =  (tx+1.0)*(tx-1.0)*(tx-2.0)/2.0
         Ap1 = -tx*(tx+1.0)*(tx-2.0)/2.0

         Bm1 = -ty*(ty-1.0)*(ty-2.0)/6.0
         B_0 =  (ty+1.0)*(ty-1.0)*(ty-2.0)/2.0
         Bp1 = -ty*(ty+1.0)*(ty-2.0)/2.0

         do jj = -1, 2
            x_int(jj) = Am1*(z_int(-1,jj) - z_int(2,jj)) +                     &
                        A_0*(z_int(0,jj)  - z_int(2,jj)) +                     &
                        Ap1*(z_int(1,jj)  - z_int(2,jj)) + z_int(2,jj)
            enddo

         q_out(i,j,k) = Bm1*(x_int(-1) - x_int(2)) +                           &
                        B_0*(x_int(0)  - x_int(2)) +                           &
                        Bp1*(x_int(1)  - x_int(2))  + x_int(2)

         enddo
      enddo
   enddo
!$OMP END PARALLEL DO

end subroutine cubic_interp
