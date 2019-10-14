subroutine b2o_convert_msg(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: body(:,:)
real(kind=b2o_double), pointer :: sat(:,:)
real(kind=b2o_double), pointer :: rad(:,:)
real(kind=b2o_double), pointer :: rad_body(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)

integer(kind=b2o_int) :: iobs, jobs, k
integer(kind=b2o_int), parameter :: n_channels = 10

character(len=16) :: statid

<<<<<<< HEAD
real(kind=b2o_hookt) :: ZHOOK_HANDLE
=======
real(kind=b2o_double) :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_msg',0,zhook_handle)

call b2o_reserve(handle, n_channels)

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
rad => b2o_use_table(handle, "radiance")
rad_body => b2o_use_table(handle, "radiance_body")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

iobs = 0
jobs = 0

subset_loop: do while(b2o_next_subset(handle))

  iobs = iobs + 1

  statid = ' '
  write (statid,'(i3.3)') b2o_get_int(handle, "satelliteIdentifier")

  hdr(iobs,hdr_date) = b2o_get_date(handle)
  hdr(iobs,hdr_time) = b2o_get_time(handle)
  hdr(iobs,hdr_lat) = b2o_get_lat(handle)
  hdr(iobs,hdr_lon) = b2o_get_lon(handle)
  hdr(iobs,hdr_statid) = transfer(statid,to_double)
  hdr(iobs,hdr_stalt) = b2o_get_real(handle, "nonCoordinateHeight")
  hdr(iobs,hdr_numlev) = n_channels

  select case (b2o_get_int(handle, "satelliteIdentifier"))
  case (71:74) ! SEVIRI Eumetsat (pre-operational)
    hdr(iobs,hdr_sensor) = 21
    sat(iobs,sat_satellite_instrument) = 207
  case (55:58) ! SEVIRI Eumetsat (operational)
    hdr(iobs,hdr_sensor) = 21
    sat(iobs,sat_satellite_instrument) = 207
  case (171,172) ! MTSAT-1R Imager (Japanese)
    hdr(iobs,hdr_sensor) = 24
    sat(iobs,sat_satellite_instrument) = 294
  case (173) ! AHI (Japanese)
    hdr(iobs,hdr_sensor) = 56
    sat(iobs,sat_satellite_instrument) = 297
  case default
    call b2o_log(handle, B2O_ERROR, "Unexpected satellite identifier" // trim(statid))
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end select

  channel_loop: do k = 1, n_channels

    jobs = jobs + 1

    body(jobs,body_varno) = g_rawbt
    body(jobs,body_vertco_type) = g_tovs_cha
    body(jobs,body_vertco_reference_1) = k
    body(jobs,body_obsvalue) = b2o_get_real(handle, "brightnessTemperature", rank=k)
    errstat(jobs, errstat_repres_error) = b2o_get_real_if_defined(handle, "brightnessTemperature->firstOrderStatisticalValue", rank=k)
    rad_body(jobs,radiance_body_csr_pclear) = b2o_get_real(handle, "amountSegmentCloudFree", rank=k)

  end do channel_loop

  sat(iobs,sat_satellite_identifier) = b2o_get_int(handle, "satelliteIdentifier")
  sat(iobs,sat_zenith) = b2o_get_real(handle, "satelliteZenithAngle")

  call b2o_solar_zenith(hdr(iobs,hdr_date), hdr(iobs,hdr_time), &
       & hdr(iobs,hdr_lat), hdr(iobs,hdr_lon), sat(iobs,sat_solar_zenith))
  call b2o_solar_azimuth(hdr(iobs,hdr_date), hdr(iobs,hdr_time), &
       & hdr(iobs,hdr_lat), hdr(iobs,hdr_lon), sat(iobs,sat_solar_azimuth))

end do subset_loop

if (lhook) call dr_hook('b2o_convert_msg',1,zhook_handle)

end subroutine b2o_convert_msg
