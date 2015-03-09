subroutine b2o_convert_modisaer(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: body(:,:)
real(kind=b2o_double), pointer :: sat(:,:)
real(kind=b2o_double), pointer :: resat(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)

real(kind=b2o_double) :: lat, lon

integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: variables
integer(kind=b2o_int) :: iobs, jobs, k
integer(kind=b2o_int) :: channels

character(len=16) :: statid
real(kind=b2o_double) :: wavelength

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_modisaer',0,zhook_handle)

variables=2  ! Optical depth and reflectance (inside wavelength loop) 

channels = b2o_get_int(handle, 022094)

call b2o_reserve(handle, variables * channels + 2)

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
resat => b2o_use_table(handle, "resat")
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

  hdr(iobs, i_retrtype) = 0
  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_stalt) = -nvind
  hdr(iobs,i_numlev) = channels
  hdr(iobs,i_sensor) = b2o_get_int(handle, 002019)

  wavelength = b2o_get_real(handle, 002071, rank=1)

  ! Optical depth which is coupled with fine mode aerosol optical depth

  call convert(handle, 015024, g_aerod, 1)

  ! Fine mode aerosol optical depth

  call convert(handle, 015024, g_rao, 2)

  ! Set up looping over levels (channels)

  channel_loop: do k = 1, channels

    wavelength = b2o_get_real(handle, 002071, rank=k+1)

    call convert(handle, 015024, g_od, k+2)
    call convert(handle, 015042, g_rfltnc, k)

  end do channel_loop

  resat(iobs,idx_resat%l_instrument_type) = b2o_get_real(handle, 002019)
  resat(iobs,idx_resat%l_product_type) = b2o_get_real(handle, 002172)
  resat(iobs,idx_resat%l_lat_fovcorner_1) = -nvind
  resat(iobs,idx_resat%l_lat_fovcorner_2) = -nvind
  resat(iobs,idx_resat%l_lat_fovcorner_3) = -nvind
  resat(iobs,idx_resat%l_lat_fovcorner_4) = -nvind
  resat(iobs,idx_resat%l_lon_fovcorner_1) = -nvind
  resat(iobs,idx_resat%l_lon_fovcorner_2) = -nvind
  resat(iobs,idx_resat%l_lon_fovcorner_3) = -nvind
  resat(iobs,idx_resat%l_lon_fovcorner_4) = -nvind
  resat(iobs,idx_resat%l_solar_elevation) = -nvind
  resat(iobs,idx_resat%l_fov) = -nvind
  resat(iobs,idx_resat%l_cloud_cover) = b2o_get_real(handle, 020010)
  resat(iobs,idx_resat%l_cloud_top_press) = -nvind
  resat(iobs,idx_resat%l_quality_retrieval) = -nvind
  resat(iobs,idx_resat%l_number_layers) = -nvind
  resat(iobs,idx_resat%l_snow_ice_indicator) = b2o_get_real(handle, 020079)
  resat(iobs,idx_resat%l_surface_type_indicator) = b2o_get_real(handle, 013040)

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = b2o_get_real(handle, 002019)
  sat(iobs,k_solar_zenith) = b2o_get_real(handle, 007025)
  sat(iobs,k_solar_azimuth) = b2o_get_real(handle, 027193)
  sat(iobs,k_zenith) = b2o_get_real(handle, 007024)
  sat(iobs,k_azimuth) = b2o_get_real(handle, 027080)

end do subset_loop

if (lhook) call dr_hook('b2o_convert_modisaer',1,zhook_handle)

contains

subroutine convert(handle, descriptor, varno, k)

    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    integer(kind=b2o_int), intent(in) :: k

    jobs = jobs + 1

    body(jobs,j_varno) = varno
    body(jobs,j_vertco_type) = g_cha_wavelength
    body(jobs,j_press) = wavelength
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = b2o_get_real(handle, descriptor, rank=k)
    errstat(jobs,m_obs_error) = b2o_get_real(handle, descriptor, rank=k, group=2)

end subroutine

end subroutine b2o_convert_modisaer
