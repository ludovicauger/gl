subroutine b2o_convert_gch5(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: body(:,:)
real(kind=b2o_double), pointer :: sat(:,:)
real(kind=b2o_double), pointer :: resat(:,:)
real(kind=b2o_double), pointer :: resat_ak(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)

real(kind=b2o_double) :: lat, lon
real(kind=b2o_double) :: ap_ak_value
real(kind=b2o_double) :: ak_value, ak_pressure

integer(kind=b2o_int) :: k
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: ap_ak_scale

integer(kind=b2o_int), parameter :: MAX_AK_LEVELS = 50  ! This should be consistent with
                                                      ! mx_ak in odb/ddl/cma.status and
                                                      ! mx_ak in odb/ddl/cma.status and

integer(kind=b2o_int) :: varno
integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int) :: n_levels
integer(kind=b2o_int) :: n_ak_levels
integer(kind=b2o_int) :: n_fixed_ak_levels
integer(kind=b2o_int) :: iak, irank_ak
integer(kind=b2o_int) :: species

character(len=8) :: s_ak_levels
character(len=8) :: s_max_ak_levels
character(len=8) :: s_species
character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_gch5',0,zhook_handle)

n_levels = b2o_get_int(handle, 010040)

call b2o_reserve(handle, n_levels)

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
resat => b2o_use_table(handle, "resat")
resat_ak => b2o_use_table(handle, "resat_averaging_kernel")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

iobs = 0
jobs = 0

subset_loop: do while (b2o_next_subset(handle))

  iobs = iobs + 1

  statid = ' '
  if (b2o_is_present(handle, 001007)) then
    satid = b2o_get_int(handle, 001007)
    write(statid,'(i8)') satid
  end if

  if (.not.b2o_get_datetime(handle, date, time) .or. &
    & .not.b2o_get_location(handle, lat, lon)) then
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  hdr(iobs,i_retrtype) = 1             ! averaging kernels
  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_numlev) = n_levels
  hdr(iobs,i_sensor) = b2o_get_real(handle, 002019)

  n_ak_levels = b2o_get_int(handle, 015043)
  n_fixed_ak_levels = b2o_get_int(handle, 015043, offset=1) ! Delayed replication factor for AKs

  if (n_ak_levels .gt. MAX_AK_LEVELS) then
     write(s_ak_levels, "(i2.2)") n_ak_levels
     write(s_max_ak_levels, "(i2.2)") MAX_AK_LEVELS
     call b2o_log(handle, B2O_ERROR, &
         & "Number of averaging kernel levels (" // trim(s_ak_levels) // &
         & ") is greater than allowed maximum of " // trim(s_max_ak_levels))
     status = B2O_SKIP_MESSAGE
     exit subset_loop
  end if

  ! Set varno depending on chemical species
  species = b2o_get_int(handle, 008043)
  select case (species)
  case(5) ; varno = g_chem1 ! Nitrogen dioxide
  case(8) ; varno = g_chem2 ! Sulphur dioxide
  case(4) ; varno = g_chem3 ! Carbon monoxide
  case(7) ; varno = g_chem4 ! Formaldehyde
  case(0) ; varno = g_chem5 ! Ozone
  case default
     write(s_species, "(i4.4)") species
     call b2o_log(handle, B2O_ERROR, "Unknown chemical species: " // s_species)
     status = B2O_SKIP_MESSAGE
  end select
 
  level_loop: do k=1,n_levels

!      Scaled integrated mass density
!      ------------------------------

    jobs = jobs + 1

    body(jobs,j_varno) = varno
    body(jobs,j_vertco_type) = g_pressure
    body(jobs,j_press) = b2o_get_real(handle, 007004, rank=2*(k-1)+1)
    body(jobs,j_press_rl) = b2o_get_real(handle, 007004, rank=2*(k-1)+2)
    body(jobs,j_obsvalue) = b2o_get_real(handle, 015021, rank=k) &
          & * (10.0_JPRD ** b2o_get_real(handle, 015021, rank=k, offset=-1))
    body(jobs,j_nlayer) = k

    errstat(jobs, m_obs_error) = b2o_get_real(handle, 015021, rank=k, group=2) &
      & * (10.0_JPRD**b2o_get_real(handle, 015021, offset=-1, rank=k, group=2))
    errstat(jobs, m_obs_ak_error) = b2o_get_real(handle, 015021, rank=k, group=3) &
      & * (10.0_JPRD**b2o_get_real(handle, 015021, offset=-1, rank=k, group=3))

    if (n_ak_levels /= b2o_get_int(handle, 015043)) then
       call b2o_log(handle, B2O_WARNING, &
           & "Number of averaging kernel levels differs between atmospheric layers")
       status = B2O_SKIP_MESSAGE
    end if

    resat_ak(jobs,idx_resat_ak%m_nak) = n_ak_levels

    ! Loop over averaging kernel levels
    do iak = 1, n_ak_levels
      irank_ak = ((k-1) * n_fixed_ak_levels) + iak
      ak_value = b2o_get_real(handle, 015044, rank=irank_ak)
      ak_pressure = b2o_get_real(handle, 015044, rank=irank_ak, offset=-1)

      if (iak == 1) then
        ! NOTE: rank=1 values cannot be retrieved normaly (bug in buubox?)
        ap_ak_value = b2o_get_real(handle, 015008, rank=iak+1, offset=-4)
        ap_ak_scale = b2o_get_int(handle, 015008, rank=iak+1, offset=-1-4)
      else
        ap_ak_value = b2o_get_real(handle, 015008, rank=iak)
        ap_ak_scale = b2o_get_int(handle, 015008, rank=iak, offset=-1)
      endif

      resat_ak(jobs,idx_resat_ak%m_pak(iak)) = ak_pressure
      resat_ak(jobs,idx_resat_ak%m_wak(iak)) = ak_value
      resat_ak(jobs,idx_resat_ak%m_apak(iak)) = ap_ak_value * (10.0_JPRD ** ap_ak_scale)
    end do

  end do level_loop

  resat(iobs,idx_resat%l_retrsource) = b2o_get_int(handle, 001211)
  resat(iobs,idx_resat%l_instrument_type) = b2o_get_int(handle, 002019)
  resat(iobs,idx_resat%l_product_type) = b2o_get_int(handle, 002172)
  resat(iobs,idx_resat%l_lat_fovcorner_1) = b2o_get_real(handle, 027001, rank=1)
  resat(iobs,idx_resat%l_lat_fovcorner_2) = b2o_get_real(handle, 027001, rank=2)
  resat(iobs,idx_resat%l_lat_fovcorner_3) = b2o_get_real(handle, 027001, rank=3)
  resat(iobs,idx_resat%l_lat_fovcorner_4) = b2o_get_real(handle, 027001, rank=4)
  resat(iobs,idx_resat%l_lon_fovcorner_1) = b2o_get_real(handle, 028001, rank=1)
  resat(iobs,idx_resat%l_lon_fovcorner_2) = b2o_get_real(handle, 028001, rank=2)
  resat(iobs,idx_resat%l_lon_fovcorner_3) = b2o_get_real(handle, 028001, rank=3)
  resat(iobs,idx_resat%l_lon_fovcorner_4) = b2o_get_real(handle, 028001, rank=4)
  resat(iobs,idx_resat%l_solar_elevation) = b2o_get_real(handle, 007022)
  resat(iobs,idx_resat%l_fov) = b2o_get_real(handle, 005043)
  resat(iobs,idx_resat%l_cloud_cover) = b2o_get_real(handle, 020010)
  resat(iobs,idx_resat%l_cloud_top_press) = b2o_get_real(handle, 020016)
  resat(iobs,idx_resat%l_quality_retrieval) = b2o_get_int(handle, 033054)
  resat(iobs,idx_resat%l_number_layers) = b2o_get_int(handle, 010040)
  resat(iobs,idx_resat%l_surface_type_indicator) = b2o_get_int(handle, 013040)
  resat(iobs,idx_resat%l_surface_height) = b2o_get_real(handle, 010001)

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = b2o_get_real(handle, 002019)

end do subset_loop

if (lhook) call dr_hook('b2o_convert_gch5',1,zhook_handle)

end subroutine b2o_convert_gch5
