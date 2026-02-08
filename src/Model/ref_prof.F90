subroutine ref_prof()
use non_dim_scalings
use params
use physical_constants, only : kappa, R_dry
use primary_fields,     only : Temp
use grid,               only : mh3_w, h3_w, h3_p, deta, w_eta_levs
use reference_profs
use module_control, only: REF_TEMP_FILE
implicit none
integer                      :: i, j, k
real                         :: sc, dz2

select case(T_ref_prof)
   case(T_ref_isothermal)  
      T_ref = T_REF_SURF
   case(T_ref_lapse)
      T_ref(0) = T_REF_SURF
      do k = 1, N_levels
         T_ref(k) = T_ref(k-1) + T_ref_lapse_rate*deta
         enddo
   case(T_ref_from_rfile)
      open(10, file=REF_TEMP_FILE, form="formatted", status="old")
      read(10,*) k
      if( k /= N_levels + 1 ) then
         print*,"Wrong number of levels in file ", REF_TEMP_FILE
         stop
         endif
      do k = 0, N_levels
         read(10,*) T_ref(k)
         enddo
      close(10)
   case default
      print*,"Unrecognised option for the reference profile"
      stop
   end select

T_ref = T_ref/ temp_scale

do k = 1, N_levels
   T_ref_p(k) = 0.5*( T_ref(k) + T_ref(k-1) )
   enddo

do k = 1, N_levels-1
   gma_str(k) = kappa*mh3_w(k)*T_ref(k)                                        &
                + 0.5*( T_ref(k+1) - T_ref(k-1) )/deta
   enddo
gma_str(0) = kappa*mh3_w(0)*T_ref(0) + 2.0*( T_ref_p(1) - T_ref(0) )/deta
gma_str(k) = kappa*mh3_w(k)*T_ref(k) + 2.0*( T_ref(k)   - T_ref_p(k) )/deta

print *, '=== FORTRAN K_w COMPUTATION TRACE ==='
print *, 'Before alf_dt scaling: gma_str(0) =', gma_str(0), ' gma_str(1) =', gma_str(1)
print *, '  alf_dt =', alf_dt

gma_str    = gma_str * alf_dt

print *, 'After alf_dt scaling: gma_str(0) =', gma_str(0), ' gma_str(1) =', gma_str(1)

mu_s = 1.0/(alf_dt*T_ref(0))
mu_t = sigma_top*mu_s

do k = 0, N_levels
   K_w(k) = h3_w(k)/(mh3_w(k)*gma_str(k))
   enddo

print *, 'K_w(0) =', K_w(0), ' K_w(1) =', K_w(1)
print *, ''

call calc_matrix()

end subroutine ref_prof
