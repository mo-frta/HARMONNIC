
! This routine calculates the horizontal laplacian
! for use in the solver. Note it blends a small
! amount of the C-grid formula into the A-grid
! definition to suppress the checkerboard mode

   subroutine laplace(P,Lap_p)
   use params
   use grid
   use solver_params, only : lap_blend
   implicit none
   real, dimension(i_start:i_end, j_start:j_end, 0:N_levels+1) :: P
   real, dimension(i_start:i_end, j_start:j_end, N_levels)     :: lap_P
   real, dimension(i_start:i_end, j_start:j_end)              :: v_h
   real                                :: rdx, rdy
   real                                :: lap_a, lap_c
   real                                :: p_xx_a, p_yy_a
   real                                :: p_xx_c, p_yy_c
   integer                             :: i, j, k

! DEBUG: Input to laplace
   print*,'=== FORTRAN laplace: Input ==='
   print '(A,3(ES13.6,A))', '  P(1,1,0:3) = ', P(1,1,0), ', ', P(1,1,1), ', ', P(1,1,2)
   print '(A,2(ES13.6))', '  P range: ', minval(P), maxval(P)

!$OMP PARALLEL DO PRIVATE(v_h, rdx,rdy, p_xx_a,p_xx_c, p_yy_a, p_yy_c, &
!$OMP&                    lap_a,lap_c)
   do k = 1, N_levels

      v_h(:,0)       = 0.0
      v_h(:,N_phi+1) = 0.0

! Calculate the phi component of grad

      do j = 1, N_phi
         do i = 1, N_lambda
            v_h(i,j) = (P(i,j+1,k) - P(i,j,k))*cos_phi_v(j)                    &
                     + (P(i,j,k) - P(i,j-1,k))*cos_phi_v(j-1)
            v_h(i,j) = v_h(i,j)*sec_phi(j)
            enddo
         enddo

      do j = 1, N_phi
         rdx = 0.25*r_h1(j)*r_h1(j)/(dlambda*dlambda)
         rdy = 0.25*r_h1(j)*r_h2/(dphi*dphi)
         do i = 1, N_lambda
            p_xx_a = rdx*( P(i+2,j,k) - 2.0*P(i,j,k) + P(i-2,j,k) )
            p_xx_c = rdx*( P(i+1,j,k) - 2.0*P(i,j,k) + P(i-1,j,k) )

            p_yy_a = rdy*( (v_h(i,j+1) + v_h(i,j))*cos_phi_v(j)                &
                         - (v_h(i,j) + v_h(i,j-1))*cos_phi_v(j-1) )

            p_yy_c = rdy*( (P(i,j+1,k) - P(i,j,k))*cos_phi_v(j)                &
                         - (P(i,j,k) - P(i,j-1,k))*cos_phi_v(j-1) )

            lap_a  = p_xx_a + p_yy_a
            lap_c  = 4.0*(p_xx_c + p_yy_c)

            lap_P(i,j,k) = (1.0-lap_blend(j))*lap_a + lap_blend(j)*lap_c

            enddo
         enddo
      enddo
!$OMP END PARALLEL DO

! DEBUG: Output from laplace
   print*,'=== FORTRAN laplace: Output ==='
   print '(A,3(ES13.6,A))', '  lap_P(1,1,1:3) = ', lap_P(1,1,1), ', ', lap_P(1,1,2), ', ', lap_P(1,1,3)
   print '(A,2(ES13.6))', '  lap_P range: ', minval(lap_P), maxval(lap_P)
   print*,''

   end subroutine laplace
