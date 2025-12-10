module nc_files
   use params
   use netcdf
   integer, parameter                  :: num_vars = 7
   integer, parameter                  :: u_id     = 1
   integer, parameter                  :: v_id     = 2
   integer, parameter                  :: w_id     = 3
   integer, parameter                  :: T_id     = 4
   integer, parameter                  :: P_id     = 5
   integer, parameter                  :: L_id     = 6
   integer, parameter                  :: Tr_id    = 7

contains
   subroutine write_nc_dump(fnam)
   use primary_fields
   use grid, only : w_sigma_levs, sigma_levs, z_surf
   implicit none
   character(len=*), intent(in)           :: fnam

   integer                                :: nc_id
   integer, dimension(num_vars)           :: var_ids
   integer                                :: Lambda_id
   integer                                :: Phi_id
   integer                                :: Levels_id
   integer                                :: TLevels_id
   integer                                :: PLevels_id
   integer                                :: TrNum_id

   integer                                :: dims_id(3)
   integer                                :: Tdims_id(3)
   integer                                :: Pdims_id(3)
   integer                                :: Ldims_id(2)
   integer                                :: Trdims_id(4)
   integer                                :: w_sig_dims_id, p_sig_dims_id
   integer                                :: w_sig_lev_id, p_sig_lev_id
   integer                                :: orog_id

   integer                                :: nc_err, var_type
   real                                   :: float_size

! Check precision model is running in

   var_type = NF90_DOUBLE
   if( kind(float_size) == 4 ) var_type = NF90_FLOAT 

! 
! Open file and set dimensions (should really check nc_err!)
!
   nc_err = nf90_create(trim(fnam), NF90_CLOBBER, nc_id)

   nc_err = nf90_def_dim(nc_id, "Lambda", N_lambda, Lambda_id)
   nc_err = nf90_def_dim(nc_id, "Phi", N_phi, Phi_id)
   nc_err = nf90_def_dim(nc_id, "Levels", N_levels, Levels_id)
   nc_err = nf90_def_dim(nc_id, "T-Levels", N_levels+1, TLevels_id)
   nc_err = nf90_def_dim(nc_id, "P-Levels", N_levels+2, PLevels_id)
   nc_err = nf90_def_dim(nc_id, "Tr_num", num_tracers, TrNum_id)

   dims_id   = (/ Lambda_id, Phi_id, Levels_id /)   
   Tdims_id  = (/ Lambda_id, Phi_id, TLevels_id /)   
   Pdims_id  = (/ Lambda_id, Phi_id, PLevels_id /)   
   Ldims_id  = (/ Lambda_id, Phi_id /)

   if( num_tracers > 0 ) then
      Trdims_id = (/ Lambda_id, Phi_id, Levels_id, TrNum_id /)
      endif

   w_sig_dims_id = TLevels_id
   p_sig_dims_id = Levels_id

   nc_err = nf90_def_var(nc_id, "w-sigma-levels", var_type,                    &
                         w_sig_dims_id, w_sig_lev_id)

   nc_err = nf90_def_var(nc_id, "p-sigma-levels", var_type,                    &
                         p_sig_dims_id, p_sig_lev_id)

   nc_err = nf90_def_var(nc_id, "Orography", var_type,                         &
                         Ldims_id, orog_id)

   nc_err = nf90_def_var(nc_id, "U", var_type, dims_id,  var_ids(u_id))
   nc_err = nf90_def_var(nc_id, "V", var_type, dims_id,  var_ids(v_id))
   nc_err = nf90_def_var(nc_id, "w", var_type, Tdims_id,  var_ids(w_id))
   nc_err = nf90_def_var(nc_id, "T", var_type, Tdims_id, var_ids(T_id))
   nc_err = nf90_def_var(nc_id, "P", var_type, Pdims_id, var_ids(P_id))
   nc_err = nf90_def_var(nc_id, "L", var_type, Ldims_id, var_ids(L_id))

   if( num_tracers > 0 ) then
      nc_err = nf90_def_var(nc_id, "Tr", var_type, Trdims_id, var_ids(Tr_id))
      endif

   nc_err =  nf90_enddef(nc_id)

! Save vertical grid and orography

   nc_err = nf90_put_var(nc_id, w_sig_lev_id, w_sigma_levs)
   nc_err = nf90_put_var(nc_id, p_sig_lev_id, sigma_levs)

   call save_fld(nc_id, z_surf, 1, orog_id)

! Now save all dynamics variables

   call save_fld(nc_id, u,      N_levels,   var_ids(u_id))
   call save_fld(nc_id, v,      N_levels,   var_ids(v_id))
   call save_fld(nc_id, etadot, N_levels+1, var_ids(w_id))
   call save_fld(nc_id, Temp,   N_levels+1, var_ids(T_id))
   call save_fld(nc_id, P,      N_levels+2, var_ids(P_id))
   call save_fld(nc_id, log_ps, 1,          var_ids(L_id))

   if( num_tracers > 0 ) then
      call save_fld_tr(nc_id, tracers, num_tracers, var_ids(Tr_id))
      endif

   nc_err = nf90_close(nc_id)
 
   end subroutine write_nc_dump

   subroutine read_nc_dump(fnam)
   use primary_fields
   use grid, only : w_sigma_levs, sigma_levs, z_surf
   implicit none
   character(len=*), intent(in)           :: fnam

   integer                                :: nc_id
   integer                                :: Lambda_id
   integer                                :: Phi_id
   integer                                :: Levels_id
   integer                                :: TrNum_id

   integer                                :: wsig_dims_id, p_sig_dims_id
   integer                                :: w_sig_lev_id, p_sig_lev_id

   integer                                :: nc_err, var_type
   integer                                :: Ni, Nj, Nk, Nt
   real                                   :: float_size

   if( allocated(tracers) ) deallocate(tracers)

   if( num_tracers > 0 ) allocate(tracers(i_start:i_end, j_start:j_end, N_levels, num_tracers))

! Check precision model is running in

   var_type = NF90_DOUBLE
   if( kind(float_size) == 4 ) var_type = NF90_FLOAT 

! 
! Open file as read only
!
   nc_err = nf90_open(trim(fnam), NF90_NOWRITE, nc_id)

! Now get array dimensions and check they are the
! same as the model

   nc_err = nf90_inq_dimid(nc_id, "Lambda", Lambda_id)
   nc_err = nf90_inquire_dimension(nc_id, Lambda_id, len = Ni)

   nc_err =  nf90_inq_dimid(nc_id, "Phi", Phi_id)
   nc_err =  nf90_inquire_dimension(nc_id, Phi_id, len = Nj)

   nc_err =  nf90_inq_dimid(nc_id, "Levels", levels_id)
   nc_err =  nf90_inquire_dimension(nc_id, Levels_id, len = Nk)

   if( Ni /= N_lambda .or. Nj /= N_phi .or. Nk /= N_levels ) then
      print*,"Restart dump has dimensions:"
      print*,"        N_lambda  = ",Ni
      print*,"        N_phi     = ",Nj
      print*,"        N_lelvels = ",Nk
      print*,"but the model is expecting:"
      print*,"        N_lambda  = ",N_lambda
      print*,"        N_phi     = ",N_phi
      print*,"        N_lelvels = ",N_levels
      stop
      endif
 
   nc_err =  nf90_inq_dimid(nc_id, "Tr_num", TrNum_id)
   nc_err =  nf90_inquire_dimension(nc_id, TrNum_id, len = Nt)

   print*,"Tracer size :",Nt

   if( Nt /= num_tracers ) then
      print*," Number of tracers in restart dump is ",Nt
      print*,"           and the model is expecting ", num_tracers
      stop
      endif
 
   nc_err = nf90_inq_varid(nc_id,"w-sigma-levels", w_sig_lev_id)
   nc_err = nf90_get_var(nc_id, w_sig_lev_id, w_sigma_levs)

   nc_err = nf90_inq_varid(nc_id,"p-sigma-levels", p_sig_lev_id)
   nc_err = nf90_get_var(nc_id, p_sig_lev_id, sigma_levs)

   call load_fld(nc_id, z_surf, 1, "Orography")

! Now save all dynamics variables

   call load_fld(nc_id, u,      N_levels,   "U")
   call load_fld(nc_id, v,      N_levels,   "V")
   call load_fld(nc_id, etadot, N_levels+1, "w")
   call load_fld(nc_id, Temp,   N_levels+1, "T")
   call load_fld(nc_id, P,      N_levels+2, "P")
   call load_fld(nc_id, log_ps, 1,          "L")
   if( num_tracers > 0 ) call load_fld_tr(nc_id,tracers,num_tracers,"Tr")

   nc_err = nf90_close(nc_id)

   end subroutine read_nc_dump


   subroutine save_fld(ncid, fld, N, varid)
   implicit none
   integer, intent(in)                        :: N
   integer, intent(in)                        :: ncid, varid
   real,    dimension(i_start:i_end, j_start:j_end, N), intent(in)    :: fld
   real,    dimension(N_lambda, N_phi, N)                :: fld_out
   integer                                    :: i, j, k, err

!$OMP PARALLEL DO
   do k = 1, N
      do j = 1, N_phi
         do i = 1, N_lambda
            fld_out(i,j,k) = fld(i,j,k)
            enddo
         enddo
      enddo
!$OMP END PARALLEL DO

   err = nf90_put_var(ncid, varid, fld_out)

   end subroutine save_fld

   subroutine save_fld_tr(ncid, fld, N, varid)
   implicit none
   integer, intent(in)                                 :: N
   integer, intent(in)                                 :: ncid, varid
   real,    dimension(i_start:i_end, j_start:j_end, N_levels, N), intent(in)    :: fld
   real,    dimension(N_lambda, N_phi, N_levels, N)                :: fld_out
   integer                                             :: i, j, k, m, err

!$OMP PARALLEL
   do m = 1, N
!$OMP DO
      do k = 1, N_levels
         do j = 1, N_phi
            do i = 1, N_lambda
               fld_out(i,j,k,m) = fld(i,j,k,m)
               enddo
            enddo
         enddo
!$OMP END DO
      enddo
!$OMP END PARALLEL

   err = nf90_put_var(ncid, varid, fld_out)

   end subroutine save_fld_tr

   subroutine load_fld(ncid, fld, N, fld_name)
   use swap_halos
   implicit none
   character(len=*),            intent(in)    :: fld_name
   integer, intent(in)                        :: N
   integer, intent(in)                        :: ncid
   real,    dimension(i_start:i_end, j_start:j_end, N), intent(out)   :: fld
   real,    dimension(N_lambda, N_phi, N)                :: fld_in
   integer                                    :: varid
   integer                                    :: i, j, k, err

   err = nf90_inq_varid(ncid,trim(fld_name), varid)
   err = nf90_get_var(ncid, varid, fld_in)

! Copy into haloed field and fill halos

!$OMP PARALLEL DO
   do k = 1, N
      do j = 1, N_phi
         do i = 1, N_lambda
            fld(i,j,k) = fld_in(i,j,k)
            enddo
         enddo
      enddo
!$OMP END PARALLEL DO

   call wrap(fld, N)

   end subroutine load_fld

   subroutine load_fld_tr(ncid, fld, N, fld_name)
   use swap_halos
   implicit none
   character(len=*),                     intent(in)    :: fld_name
   integer, intent(in)                                 :: N
   integer, intent(in)                                 :: ncid
   real,    dimension(i_start:i_end, j_start:j_end, N_levels, N), intent(out)   :: fld
   real,    dimension(N_lambda, N_phi, N_levels, N)                :: fld_in
   integer                                             :: varid
   integer                                             :: i, j, k, m, err

   err = nf90_inq_varid(ncid,trim(fld_name), varid)
   err = nf90_get_var(ncid, varid, fld_in)

! Copy into haloed field and fill halos

!$OMP PARALLEL
   do m = 1, N
!$OMP DO
      do k = 1, N
         do j = 1, N_phi
            do i = 1, N_lambda
               fld(i,j,k,m) = fld_in(i,j,k,m)
               enddo
            enddo
         enddo
!$OMP END DO
      enddo
!$OMP END PARALLEL

   call wrap(fld)

   end subroutine load_fld_tr


   subroutine nc_out(fnam, dgs, dg_lab, N)
   implicit none
   integer,          intent(in)           :: N
   character(len=*), intent(in)           :: fnam
   character(len=*), intent(in)           :: dg_lab(N)
   real,             dimension(N_lambda, N_phi, N)   :: dgs
   integer,          dimension(N)         :: dg_ids
   integer                                :: Lambda_id
   integer                                :: Phi_id
   integer                                :: dims_id(2)
   integer                                :: nc_err, var_type
   integer                                :: k, nc_id
   real                                   :: float_size
   real,             dimension(N_lambda, N_phi)     :: dg_out

! Check precision model is running in

   var_type = NF90_DOUBLE
   if( kind(float_size) == 4 ) var_type = NF90_FLOAT

   nc_err = nf90_create(trim(fnam), NF90_CLOBBER, nc_id)

   nc_err = nf90_def_dim(nc_id, "Lambda", N_lambda, Lambda_id)
   nc_err = nf90_def_dim(nc_id, "Phi", N_phi, Phi_id)

   dims_id  = (/ Lambda_id, Phi_id /)

   do k = 1, N
      nc_err = nf90_def_var(nc_id, trim(dg_lab(k)), var_type,                  &
                            dims_id,  dg_ids(k))
      enddo

   nc_err =  nf90_enddef(nc_id)

   do k = 1, N
      dg_out = dgs(:,:,k)
      nc_err = nf90_put_var(nc_id, dg_ids(k), dg_out)
      enddo

   nc_err = nf90_close(nc_id)

   end subroutine nc_out


   subroutine out_hs_diags(fnam)
   use Held_Suarez
   implicit none
   character(len=*), intent(in)           :: fnam
   integer                                :: nc_id
   integer, dimension(9)                  :: var_ids
   integer                                :: sigma_id
   integer                                :: Phi_id
   integer                                :: Levels_id

   integer                                :: dims_id(2)

   integer                                :: nc_err, var_type
   real                                   :: float_size

   call calc_hs_diags()

! Check precision model is running in

   var_type = NF90_DOUBLE
   if( kind(float_size) == 4 ) var_type = NF90_FLOAT

! 
! Open file and set dimensions (should really check nc_err!)
!
   nc_err = nf90_create(trim(fnam), NF90_CLOBBER, nc_id)

   nc_err = nf90_def_dim(nc_id, "Phi", N_phi, Phi_id)
   nc_err = nf90_def_dim(nc_id, "Levels", N_levels, Levels_id)

   dims_id  = (/ Phi_id, Levels_id /)

! All the Held-Suarez averages

   nc_err = nf90_def_var(nc_id, "sigma",var_type, Levels_id,sigma_id)
   nc_err = nf90_def_var(nc_id, "Uav",  var_type, dims_id,  var_ids(1))
   nc_err = nf90_def_var(nc_id, "Vav",  var_type, dims_id,  var_ids(2))
   nc_err = nf90_def_var(nc_id, "Tav",  var_type, dims_id,  var_ids(3))
   nc_err = nf90_def_var(nc_id, "u'u'", var_type, dims_id,  var_ids(4))
   nc_err = nf90_def_var(nc_id, "u'v'", var_type, dims_id,  var_ids(5))
   nc_err = nf90_def_var(nc_id, "u'T'", var_type, dims_id,  var_ids(6))
   nc_err = nf90_def_var(nc_id, "v'v'", var_type, dims_id,  var_ids(7))
   nc_err = nf90_def_var(nc_id, "v'T'", var_type, dims_id,  var_ids(8))
   nc_err = nf90_def_var(nc_id, "T'T'", var_type, dims_id,  var_ids(9))

   nc_err =  nf90_enddef(nc_id)

   nc_err = nf90_put_var(nc_id, sigma_id, sigma_levs)

   nc_err = nf90_put_var(nc_id, var_ids(1), u_av)
   nc_err = nf90_put_var(nc_id, var_ids(2), v_av)
   nc_err = nf90_put_var(nc_id, var_ids(3), T_av)

   nc_err = nf90_put_var(nc_id, var_ids(4), uu_av)
   nc_err = nf90_put_var(nc_id, var_ids(5), uv_av)
   nc_err = nf90_put_var(nc_id, var_ids(6), uT_av)

   nc_err = nf90_put_var(nc_id, var_ids(7), vv_av)
   nc_err = nf90_put_var(nc_id, var_ids(8), vT_av)
   nc_err = nf90_put_var(nc_id, var_ids(9), TT_av)

   nc_err = nf90_close(nc_id)

   end subroutine out_hs_diags

end module nc_files
