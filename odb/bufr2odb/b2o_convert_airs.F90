subroutine b2o_convert_airs(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: body(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)
real(kind=b2o_double), pointer :: sat(:,:)
real(kind=b2o_double), pointer :: rad(:,:)

real(kind=b2o_double) :: lat, lon
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: iobs, jobs, k
integer(kind=b2o_int) :: channels
integer(kind=b2o_int) :: satinst
character(len=8) :: s_satinst
character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_airs',0,zhook_handle)

satinst = b2o_get_int(handle, 002019)

select case (satinst)
case (420) ! AQUA AIRS
  channels = b2o_get_int(handle, 031002)
  if (channels /= 324) then
    call b2o_log(handle, B2O_ERROR, "The AIRS data does not contain 324 channels")
    status = B2O_SKIP_MESSAGE
    if (lhook) call dr_hook('b2o_convert_airs',1,zhook_handle)
    return
  end if
case (570) ! AQUA AMSU-A
  channels = 15
case (574) ! AQUA HSB
  channels = 4
case default
  write(s_satinst, "(i8)") satinst
  call b2o_log(handle, B2O_ERROR, "Unexpected satellite instrument: " // trim(s_satinst))
  status = B2O_SKIP_MESSAGE
  if (lhook) call dr_hook('b2o_convert_airs',1,zhook_handle)
  return
end select

call b2o_reserve(handle, channels)

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
rad => b2o_use_table(handle, "radiance")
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

  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_stalt) = b2o_get_real(handle, 007001)
  hdr(iobs,i_numlev) = channels
  hdr(iobs,i_sensor) = 11

  channel_loop: do k = 1, channels

    jobs = jobs + 1

    body(jobs,j_varno) = g_rawbt
    body(jobs,j_vertco_type) = g_tovs_cha
    body(jobs,j_press) = b2o_get_real(handle, 005042, rank=k)
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = b2o_get_real(handle, 012163, rank=k)

    ! Set rejected if QC flag non-zero
    if (b2o_get_real(handle, 033032, rank=k) /= 0) body(jobs,j_obsvalue) = -nvind

  end do channel_loop

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = satinst
  sat(iobs,k_zenith) = b2o_get_real(handle, 007024)
  sat(iobs,k_azimuth) = b2o_get_real(handle, 005021)

  if (b2o_is_missing(handle, 007025)) then
    call b2o_solar_zenith(hdr(iobs,i_date), hdr(iobs,i_time), &
      & hdr(iobs,i_lat), hdr(iobs,i_lon), sat(iobs,k_solar_zenith))
  else
    sat(iobs,k_solar_zenith) = b2o_get_real(handle, 007025)
  end if
  if (b2o_is_missing(handle, 005022)) then
    call b2o_solar_azimuth(hdr(iobs,i_date), hdr(iobs,i_time), &
     & hdr(iobs,i_lat), hdr(iobs,i_lon), sat(iobs,k_solar_azimuth))
  else
    sat(iobs,k_solar_azimuth) = b2o_get_real(handle, 005022)
  end if

  rad(iobs,idx_rad%r_scanline) = b2o_get_real(handle, 005041)
  rad(iobs,idx_rad%r_scanpos) = b2o_get_real(handle, 005043)
  rad(iobs,idx_rad%r_orbit) = nvind
  rad(iobs,idx_rad%r_typesurf) = nvind
  rad(iobs,idx_rad%r_cldcover) = b2o_get_real(handle, 020010)

end do subset_loop

if (lhook) call dr_hook('b2o_convert_airs',1,zhook_handle)

end subroutine b2o_convert_airs
