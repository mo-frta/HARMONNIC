subroutine bicgstab(x,b)
use params
use solver_params
use swap_halos
use timestep_control, only: global_timestep
implicit none
real,    dimension(i_start:i_end, j_start:j_end, 0:N_levels+1)  :: x, b
real,    dimension(i_start:i_end, j_start:j_end, 0:N_levels+1)  :: r, cr
real,    dimension(i_start:i_end, j_start:j_end, 0:N_levels+1)  :: p, t
real,    dimension(i_start:i_end, j_start:j_end, 0:N_levels+1)  :: v, s, cs
real                       :: rho, alf, omg, bet
real                       :: nrm, tt, ts
real                       :: err, init_err
integer                    :: i, j, k, it

real,    external          :: inner_prod, gmres1_coef

! DEBUG: Print initial state with FULL VERTICAL COLUMN at (i=1, j=1)
print*,'=== FORTRAN BICGSTAB: Timestep',global_timestep,' Initial state ==='
print*,'Full vertical column at (i=1, j=1) - Fortran indexing'
print*,'k    : b(1,1,k)         x_init(1,1,k)     r(1,1,k)'
print*,'--------------------------------------------------'
do k = 0, N_levels+1
   print '(I2,A,ES16.10,A,ES16.10)', k, '   : ', b(1,1,k), '  ', x(1,1,k)
end do
print*,'--------------------------------------------------'

call calc_Ax(cr,x)

rho = 0.0

!$OMP PARALLEL DO REDUCTION(+:rho)
do k = 0, N_levels+1
   do j = 1, N_phi
      do i = 1, N_lambda
         r(i,j,k)  = b(i,j,k) - cr(i,j,k)
         cr(i,j,k) = r(i,j,k)
         t(i,j,k)  = r(i,j,k)
         rho       = rho + r(i,j,k)*r(i,j,k)
         enddo
      enddo
   enddo
!$OMP END PARALLEL DO

init_err = max(1.0e-20, sqrt(rho))

! Print residual column
print*,'Residual r(1,1,k) after initial Ax computation:'
do k = 0, N_levels+1
   print '(I2,A,ES16.10)', k, '   : ', r(1,1,k)
end do
print*,'--------------------------------------------------'
print '(A,ES13.6,A,ES13.6)', '  init_err = ', init_err, ', rho = ', rho
print*,''

alf = 1.0
omg = 1.0
nrm = 1.0

do it = 1, max_its

   bet = (rho/nrm)*(alf/omg)

   if( it > 1 ) then
!$OMP PARALLEL DO
         do k = 0, N_levels+1
            do j = 1, N_phi
               do i = 1, N_lambda
                  t(i,j,k) = r(i,j,k) - bet*omg*v(i,j,k)
                  enddo
               enddo
            enddo
!$OMP END PARALLEL DO

         call precon(s,t)

!$OMP PARALLEL DO
         do k = 0, N_levels+1
            do j = 1, N_phi
               do i = 1, N_lambda
                  p(i,j,k) = s(i,j,k) + bet*p(i,j,k)
                  enddo
               enddo
            enddo
!$OMP END PARALLEL DO
      else
         call precon(p,t)
      endif

   call calc_Ax(v,p)

   nrm = inner_prod(cr,v)

   alf = rho/nrm

!$OMP PARALLEL DO
   do k = 0, N_levels+1
      do j = 1, N_phi
         do i = 1, N_lambda
            s(i,j,k)   = r(i,j,k) - alf*v(i,j,k)
            enddo
         enddo
      enddo
!$OMP END PARALLEL DO

   call precon(cs,s)

   call calc_Ax(t,cs)

   omg = gmres1_coef(s,t,err)

   bet = 0.0

!$OMP PARALLEL DO REDUCTION(+:bet)
   do k = 0, N_levels+1
      do j = 1, N_phi
         do i = 1, N_lambda
            x(i,j,k) = x(i,j,k) + alf*p(i,j,k) + omg*cs(i,j,k)
            r(i,j,k) = s(i,j,k) - omg*t(i,j,k)
            bet      = bet + r(i,j,k)*cr(i,j,k)
            enddo
         enddo
      enddo
!$OMP END PARALLEL DO
   
   nrm = rho
   rho = bet

   if( abs(omg) < small_p ) then
      print*,'Convergence problem omega =',omg
      stop
      endif

! Check residual for convergence

   err = sqrt(err)/init_err
   
   ! DEBUG: Print iteration details
   print '(A,I3,A,5(A,ES13.6))', 'FORTRAN BICGSTAB iter ', it, ':', &
        ' bet=', bet, ' alf=', alf, ' omg=', omg, ' rho=', rho, ' rel_err=', err
   print '(A,3(ES13.6,A))', '  x(1,1,0:3) = ', x(1,1,0), ', ', x(1,1,1), ', ', x(1,1,2)
   print '(A,3(ES13.6,A))', '  r(1,1,0:3) = ', r(1,1,0), ', ', r(1,1,1), ', ', r(1,1,2)

   if( err < solver_tol ) exit

   enddo

if( it >= max_its ) then
   print*,'Convergence failure with error ',err, init_err
   stop
   endif

! DEBUG: Print final state
print*,'=== FORTRAN BICGSTAB: Timestep',global_timestep,' Final state ==='
print '(A,I3,A,ES13.6)', 'Iterations: ', it, ', Final rel_err: ', err
print*,''
print*,'Final solution x (P_solution) - Full vertical column at (1,1):'
print*,'k    : x(1,1,k)'
print*,'--------------------------------------------------'
do k = 0, N_levels+1
   print '(I2,A,ES16.10)', k, '   : ', x(1,1,k)
end do
print*,'--------------------------------------------------'
print '(A,ES16.10,A,ES16.10,A)', 'x range: [', minval(x), ', ', maxval(x), ']'
print*,''

print*,"Solver ", it, err, init_err

call wrap(x, N_levels+2)

end subroutine bicgstab


! GCR(k) routine with simple restart

subroutine gcr(x,b)
use params
use solver_params
use swap_halos
implicit none
real,    dimension(i_start:i_end, j_start:j_end, 0:N_levels+1)              :: x, b
real,    dimension(i_start:i_end, j_start:j_end, 0:N_levels+1)              :: r
real,    dimension(i_start:i_end, j_start:j_end, 0:N_levels+1, gcr_k)        :: v, s
real                                   :: alf, bet
real                                   :: err, init_err, sc_err
integer                                :: i, j, k, k_start
integer                                :: it, m, n
integer                                :: i_s, j_s, k_s
logical                                :: converged
real,    external                      :: inner_prod

! These are just abreviations to make passing arrays parts
! of an array shorter. Also some of the dot products have
! been inlined.

i_s = i_start
j_s = j_start
k_s = 0

! Calculate initial error using last value as the initial guess

call calc_Ax(r,x)

init_err = 0.0

!$OMP PARALLEL DO REDUCTION(+:init_err)
do k = 0, N_levels+1
   do j = 1, N_phi
      do i = 1, N_lambda
         r(i,j,k) = b(i,j,k) - r(i,j,k)
         init_err = init_err + r(i,j,k)*r(i,j,k)
         enddo
      enddo
   enddo
!$OMP END PARALLEL DO

init_err = sqrt(init_err)

converged = .false.

k_start = 1
do it = 1, max_its
   do m = k_start, gcr_k

      call gcr_bicg2(s(i_s,j_s,k_s,m), r)
      call calc_Ax(v(i_s,j_s,k_s,m),s(i_s,j_s,k_s,m))

      do n = 1, m-1
         alf = 0.0

!$OMP PARALLEL DO REDUCTION(+:alf)
         do k = 0, N_levels+1
            do j = 1, N_phi
               do i = 1, N_lambda
                  alf = alf + v(i,j,k,m)*v(i,j,k,n)
                  enddo
               enddo
            enddo
!$OMP END PARALLEL DO

!$OMP PARALLEL DO
         do k = 0, N_levels+1
            do j = 1, N_phi
               do i = 1, N_lambda
                  v(i,j,k,m) = v(i,j,k,m) - alf*v(i,j,k,n)
                  s(i,j,k,m) = s(i,j,k,m) - alf*s(i,j,k,n)
                  enddo
               enddo
            enddo
!$OMP END PARALLEL DO

         enddo

      alf =sqrt(inner_prod(v(i_s,j_s,k_s,m), v(i_s,j_s,k_s,m)))

      bet = 0.0

!$OMP PARALLEL DO REDUCTION(+:bet)
      do k = 0, N_levels+1
         do j = 1, N_phi
            do i = 1, N_lambda
               v(i,j,k,m) = v(i,j,k,m)/alf
               s(i,j,k,m) = s(i,j,k,m)/alf

               bet        = bet + r(i,j,k)*v(i,j,k,m)
               enddo
            enddo
         enddo
!$OMP END PARALLEL DO

      alf = bet
      err = 0.0

!$OMP PARALLEL DO REDUCTION(+:err)
      do k = 0, N_levels+1
         do j = 1, N_phi
            do i = 1, N_lambda
               x(i,j,k) = x(i,j,k) + alf*s(i,j,k,m)
               r(i,j,k) = r(i,j,k) - alf*v(i,j,k,m)
               err      = err + r(i,j,k)*r(i,j,k)
               enddo
            enddo
         enddo
!OMP END PARALLEL DO

      err = sqrt(err)/init_err

      if( err < solver_tol ) then
         converged = .true.
         exit
         endif
      enddo

   if( converged ) exit

! Simple restart - save last vector

   k_start = 2

!$OMP PARALLEL DO
   do k = 0, N_levels+1
      do j = 1, N_phi
         do i = 1, N_lambda
            v(i,j,k,1) = v(i,j,k,gcr_k)
            s(i,j,k,1) = s(i,j,k,gcr_k)
            enddo
         enddo
      enddo
!$OMP END PARALLEL DO

   enddo

print*,it, err, init_err

if( it >= max_its .and. err > solver_tol ) then
   print*,'Max. its. reached in GCR with error ',err
   stop
   endif

call wrap(x,N_levels+2)

end subroutine gcr


subroutine gcr_bicg2(x,b)
use params
use solver_params
use swap_halos
implicit none
real,    parameter                 :: Tiny  = 1.0e-16
real,    dimension(i_start:i_end, j_start:j_end, 0:N_levels+1)          :: x, b
real,    dimension(i_start:i_end, j_start:j_end, 0:N_levels+1)          :: r, cr
real,    dimension(i_start:i_end, j_start:j_end, 0:N_levels+1)          :: Ax, u, t
real,    dimension(i_start:i_end, j_start:j_end, 0:N_levels+1)          :: v, s, w
real                               :: rho0, rho1, alf
real                               :: omg1, omg2, bet
real                               :: gma
real                               :: err
integer                            :: i, j, it, k

real,    external                  :: inner_prod

call precon(cr,b)

!$OMP PARALLEL DO
do k = 0, N_levels+1
   do j = 1, N_phi
      do i = 1, N_lambda
         x(i,j,k)  = 0.0
         u(i,j,k)  = 0.0
         r(i,j,k)  = cr(i,j,k)
         enddo
      enddo
   enddo
!$OMP END PARALLEL DO

rho0 = 1.0
alf  = 0.0
omg2 = 1.0

do it = 1, bicg_its
   rho0 = -omg2*rho0

! Odd step

   rho1 = inner_prod(cr,r)
   bet  = alf*rho1/rho0
   rho0 = rho1

!$OMP PARALLEL DO
   do k = 0, N_levels+1
      do j = 1, N_phi
         do i = 1, N_lambda
            u(i,j,k)    = r(i,j,k) - bet*u(i,j,k)
            enddo
         enddo
      enddo
!$OMP END PARALLEL DO

   call calc_Ax(Ax,u)
   call Precon(v,Ax)

   gma  = inner_prod(v,cr)

   alf  = rho0/gma

!$OMP PARALLEL DO
   do k = 0, N_levels+1
      do j = 1, N_phi
         do i = 1, N_lambda
            r(i,j,k) = r(i,j,k) - alf*v(i,j,k)
            x(i,j,k) = x(i,j,k) + alf*u(i,j,k)
            enddo
         enddo
      enddo
!$OMP END PARALLEL DO

   call calc_Ax(Ax,r)
   call Precon(s,Ax)

! Even step

   rho1 = inner_prod(cr,s)
   bet  = alf*rho1/rho0
   rho0 = rho1

!$OMP PARALLEL DO
   do k = 0, N_levels+1
      do j = 1, N_phi
         do i = 1, N_lambda
            v(i,j,k) = s(i,j,k) - bet*v(i,j,k)
            enddo
         enddo
      enddo
!$OMP END PARALLEL DO

   call calc_Ax(Ax,v)
   call Precon(w,Ax)

   gma = inner_prod(w,cr)

   alf = rho0/gma

!$OMP PARALLEL DO
   do k = 0, N_levels+1
      do j = 1, N_phi
         do i = 1, N_lambda
            u(i,j,k) = r(i,j,k) - bet*u(i,j,k)
            r(i,j,k) = r(i,j,k) - alf*v(i,j,k)
            s(i,j,k) = s(i,j,k) - alf*w(i,j,k)
            enddo
         enddo
      enddo
!$OMP END PARALLEL DO

   call calc_Ax(Ax,s)
   call Precon(t,Ax)

! GCR(2) step

   call gmres2_coef(r,s,t, omg1,omg2)

!$OMP PARALLEL DO
   do k = 0, N_levels+1
      do j = 1, N_phi
         do i = 1, N_lambda
            x(i,j,k) = x(i,j,k) + omg1*r(i,j,k) + omg2*s(i,j,k) + alf*u(i,j,k)
            r(i,j,k) = r(i,j,k) - omg1*s(i,j,k) - omg2*t(i,j,k)
            u(i,j,k) = u(i,j,k) - omg1*v(i,j,k) - omg2*w(i,j,k)
            enddo
         enddo
      enddo
!$OMP END PARALLEL DO

   enddo

end subroutine gcr_bicg2
