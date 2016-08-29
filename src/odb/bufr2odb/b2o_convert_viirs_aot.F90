subroutine b2o_convert_viirs_aot(handle, status)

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

integer(kind=b2o_int) :: k
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int), parameter :: n_channels = 11

character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_viirs_aot',0,zhook_handle)

call b2o_reserve(handle, n_channels)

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
    satid = b2o_nint(b2o_get_real(handle, 001007))
    write(statid,'(i8)') satid
  end if

  if (.not.b2o_get_datetime(handle, date, time) .or. &
    & .not.b2o_get_location(handle, lat, lon)) then
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  hdr(iobs,i_retrtype) = 0             ! no averaging kernels
  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_numlev) = n_channels
  hdr(iobs,i_sensor) = b2o_get_int(handle, 002019)

  channel_loop: do k = 1, n_channels

    jobs = jobs + 1

    ! Aerosol optical thickness

    body(jobs,j_varno) = g_od
    body(jobs,j_vertco_type) = g_cha_wavelength
    body(jobs,j_press) = b2o_get_real(handle, 002155, rank=k)
    body(jobs,j_obsvalue) = b2o_get_real(handle, 015062, rank=k)
    errstat(jobs,m_obs_error) = b2o_get_real(handle, 015062, rank=k, group=2)

  end do channel_loop

  resat(iobs,idx_resat%l_instrument_type) = b2o_get_real(handle, 002019)
  resat(iobs,idx_resat%l_surface_type_indicator) = b2o_get_real(handle, 008029)

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = b2o_get_real(handle, 002019)
  sat(iobs,k_solar_zenith) = b2o_get_real(handle, 007025)
  sat(iobs,k_solar_azimuth) = b2o_get_real(handle, 005022)
  sat(iobs,k_zenith) = b2o_get_real(handle, 007024)
  sat(iobs,k_azimuth) = b2o_get_real(handle, 005021)

end do subset_loop

if (lhook) call dr_hook('b2o_convert_viirs_aot',1,zhook_handle)

end subroutine b2o_convert_viirs_aot
