subroutine b2o_convert_grad(handle, status)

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

real(kind=b2o_double) :: lat, lon

integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: isatinst
integer(kind=b2o_int) :: i_std
integer(kind=b2o_int) :: iobs, jobs, k
integer(kind=b2o_int), parameter :: channels = 6

character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_grad',0,zhook_handle)

call b2o_reserve(handle, channels)

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
rad => b2o_use_table(handle, "radiance")
rad_body => b2o_use_table(handle, "radiance_body")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

i_std = b2o_find_group(handle, 224000, index=4, value=10)

iobs = 0
jobs = 0

subset_loop: do while (b2o_next_subset(handle))

  iobs = iobs + 1

  statid = ' '
  if (b2o_is_present(handle, 001007)) then
    satid = b2o_get_int(handle, 001007)
    write(statid,'(i3.3)') satid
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
  hdr(iobs,i_stalt) = b2o_get_real(handle, 010002)
  hdr(iobs,i_numlev) = channels

  ! Set sensor type for goes satellite to 22

  select case (satid)
  case (250:259)
    hdr(iobs,i_sensor) = 22
    isatinst=615
  case (50:54,59)
    hdr(iobs,i_sensor) = 20
    isatinst=205
  case (510)
    call b2o_log(handle, B2O_WARNING, "BUFR values not yet known for FY-2!: " // trim(statid))
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  case default
    call b2o_log(handle, B2O_ERROR, "Unexpected satellite identifier: " // trim(statid))
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end select

  channel_loop: do k = 1, channels

    jobs = jobs + 1

    body(jobs,j_varno) = g_rawbt
    if (b2o_is_present(handle, 002197, rank=k)) then
      body(jobs,j_vertco_type) = g_tovs_cha
    else
      call b2o_log(handle, B2O_WARNING, "There is no pressure vertical coordinate")
      status = B2O_SKIP_MESSAGE
      exit subset_loop
    end if

    body(jobs,j_press) = k
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = b2o_get_real(handle, 012063, rank=k)
       
    rad_body(jobs,idx_radbody%r_csr_pclear) = b2o_get_real(handle, 020194, rank=k) ! amount of segment cloud free

    if (i_std /= 0) then
       errstat(jobs, m_repres_error) = b2o_get_real(handle, 012063, rank=k, group=i_std)
    end if

  end do channel_loop

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = isatinst
  sat(iobs,k_zenith) = b2o_get_real(handle, 007024)
  sat(iobs,k_azimuth) = -nvind

  call b2o_solar_zenith(hdr(iobs,i_date), hdr(iobs,i_time), &
       & hdr(iobs,i_lat), hdr(iobs,i_lon), sat(iobs,k_solar_zenith))
  call b2o_solar_azimuth(hdr(iobs,i_date), hdr(iobs,i_time), &
       & hdr(iobs,i_lat), hdr(iobs,i_lon), sat(iobs,k_solar_azimuth))

  rad(iobs,idx_rad%r_scanline) = nvind
  rad(iobs,idx_rad%r_scanpos) = nvind
  rad(iobs,idx_rad%r_orbit) = nvind
  rad(iobs,idx_rad%r_typesurf) = nvind

end do subset_loop

if (lhook) call dr_hook('b2o_convert_grad',1,zhook_handle)

end subroutine b2o_convert_grad
