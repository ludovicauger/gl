subroutine b2o_convert_windsat(handle, status)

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
integer(kind=b2o_int), parameter :: channels = 16
integer(kind=b2o_int) :: iobs, jobs, k
character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_windsat',0,zhook_handle)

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
    write(statid,'(i5.5)') satid
  end if

  if (.not.b2o_get_datetime(handle, date, time) .or. &
    & .not.b2o_get_location(handle, lat, lon)) then
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  hdr(iobs,i_distribtype) = 2 ! call grid_nearest but not redistribte on model grid
  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_stalt) = -nvind
  hdr(iobs,i_numlev) = channels
  hdr(iobs,i_sensor) = 30 ! RTTOV id for windsat

  channel_loop: do k = 1, channels

    jobs = jobs + 1

    body(jobs,j_varno) = g_rawbt
    body(jobs,j_vertco_type) = g_tovs_cha
    body(jobs,j_press) = b2o_get_real(handle, 005042, rank=k)
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = b2o_get_real(handle, 012201, rank=k) ! brightness temperature

  end do channel_loop

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = b2o_get_real(handle, 002019) ! Windsat polarimetric microwave radiometer (953)
  sat(iobs,k_zenith) = -nvind
  ! Convert satellite azimuth view angle to satellite azimuth angle
  sat(iobs,k_azimuth) = b2o_get_real(handle, 025207)
  sat(iobs,k_azimuth) = sat(iobs,k_azimuth) + 180.d0
  if (sat(iobs,k_azimuth) >= 360.d0) then
     sat(iobs,k_azimuth) = b2o_get_real(handle, 025207) - 180.d0
  end if
  sat(iobs,k_solar_zenith) = -nvind
  sat(iobs,k_solar_azimuth) = -nvind

  rad(iobs,idx_rad%r_orbit) = b2o_get_real(handle, 005040)
  rad(iobs,idx_rad%r_scanline) = b2o_get_real(handle, 005041)
  rad(iobs,idx_rad%r_scanpos) = b2o_get_real(handle, 005043)
  rad(iobs,idx_rad%r_typesurf) = b2o_get_real(handle, 020253)

end do subset_loop

if (lhook) call dr_hook('b2o_convert_windsat',1,zhook_handle)

end subroutine b2o_convert_windsat
