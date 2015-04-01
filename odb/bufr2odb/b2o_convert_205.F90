subroutine b2o_convert_205(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: body(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)
real(kind=b2o_double), pointer :: sat(:,:)
real(kind=b2o_double), pointer :: resat(:,:)

real(kind=b2o_double) :: lat, lon
integer(kind=b2o_int) :: k
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: isatinst
integer(kind=b2o_int) :: varno
integer(kind=b2o_int) :: number_of_variables
integer(kind=b2o_int) :: rdbflag
integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int) :: number_of_levels
integer(kind=b2o_int) :: start,step
integer(kind=b2o_int) :: sat_inst_idx
integer(kind=b2o_int), dimension(4), parameter :: descriptors = (/007004, 015020, 012101, 013098/)
character(len=16) :: statid
logical :: more
real(kind=b2o_double) :: press, press_rl

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_205',0,zhook_handle)

iobs=0
jobs=0

more = b2o_next_subset(handle)

isatinst = b2o_get_int(handle, 002019)

select case (isatinst)
case (161,172,386) ! MIPAS, GOMOS, MLS
  number_of_variables = 3
case default
  number_of_variables=1
end select

number_of_levels = b2o_get_int(handle, 010040)

call b2o_prepare(handle, number_of_variables * number_of_levels)

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
resat => b2o_use_table(handle, "resat")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

subset_loop: do while (more)

  iobs = iobs + 1

  statid = ' '
  satid = b2o_get_int(handle, 001007)
  write(statid,'(i8)') satid

  rdbflag=0
  if (.not.b2o_get_datetime(handle, date, time) .or. &
    & .not.b2o_get_location(handle, lat, lon)) then
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  hdr(iobs, i_retrtype) = 0 ! no averaging kernels
  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_rdbflag) = rdbflag
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_stalt) = -nvind
  hdr(iobs,i_numlev) = number_of_levels
  hdr(iobs,i_sensor) = isatinst

  select case (isatinst)
  case (161,172,386) ! MIPAS, GOMOS, MLS
    start=28
    step=6
  case default
    start=30
    step=4
  end select

  level_loop: do k=1,number_of_levels

    start=start+step

    call b2o_lookup_descriptors(handle, descriptors, start, start+step-1)

    press = b2o_get_real(handle, 007004)
    press_rl = b2o_get_real(handle, 007004, +1)

    if (b2o_is_present(handle, 015020)) call decode(handle, 015020, g_chem5)
    if (b2o_is_present(handle, 012101)) call decode(handle, 012101, g_t)
    if (b2o_is_present(handle, 013098)) call decode(handle, 013098, g_pwc)

  end do level_loop

  resat(iobs,idx_resat%l_retrsource) = -nvind
  resat(iobs,idx_resat%l_instrument_type) = b2o_get_real(handle, 002019)
  resat(iobs,idx_resat%l_product_type) = b2o_get_real(handle, 002172)
  resat(iobs,idx_resat%l_lat_fovcorner_1) = b2o_get_real(handle, 027001)
  resat(iobs,idx_resat%l_lat_fovcorner_2) = b2o_get_real(handle, 027001, +2)
  resat(iobs,idx_resat%l_lat_fovcorner_3) = b2o_get_real(handle, 027001, +4)
  resat(iobs,idx_resat%l_lat_fovcorner_4) = b2o_get_real(handle, 027001, +6)
  resat(iobs,idx_resat%l_lon_fovcorner_1) = b2o_get_real(handle, 028001)
  resat(iobs,idx_resat%l_lon_fovcorner_2) = b2o_get_real(handle, 028001, +2)
  resat(iobs,idx_resat%l_lon_fovcorner_3) = b2o_get_real(handle, 028001, +4)
  resat(iobs,idx_resat%l_lon_fovcorner_4) = b2o_get_real(handle, 028001, +6)
  resat(iobs,idx_resat%l_solar_elevation) = b2o_get_real(handle, 007022)
  resat(iobs,idx_resat%l_fov) = b2o_get_real(handle, 005043)
  resat(iobs,idx_resat%l_cloud_cover) = b2o_get_real(handle, 020010)
  resat(iobs,idx_resat%l_cloud_top_press) = b2o_get_real(handle, 020016)
  resat(iobs,idx_resat%l_quality_retrieval) = b2o_get_real(handle, 033003)
  resat(iobs,idx_resat%l_number_layers) = b2o_get_real(handle, 010040)
  resat(iobs,idx_resat%l_snow_ice_indicator) = -nvind
  resat(iobs,idx_resat%l_surface_type_indicator) = -nvind

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = b2o_get_int(handle, 002019)
  sat(iobs,k_solar_zenith) = -nvind
  sat(iobs,k_solar_azimuth) = -nvind
  sat(iobs,k_zenith) = -nvind
  sat(iobs,k_azimuth) = -nvind

  more = b2o_next_subset(handle)

end do subset_loop

if (lhook) call dr_hook('b2o_convert_205',1,zhook_handle)

contains

subroutine decode(handle, descriptor, varno)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=4), intent(in) :: descriptor
    integer(kind=4), intent(in) :: varno

    jobs=jobs+1

    body(jobs,j_varno) = varno
    body(jobs,j_vertco_type) = g_pressure
    body(jobs,j_press) = press
    body(jobs,j_press_rl) = press_rl
    body(jobs,j_obsvalue) = b2o_get_real(handle, descriptor)
    body(jobs,j_nlayer) = k
    errstat(jobs,m_obs_error) = b2o_get_real(handle, descriptor, +handle%klen)

end subroutine

end subroutine b2o_convert_205
