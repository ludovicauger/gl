subroutine b2o_convert_asr(handle, status)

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
real(kind=b2o_double) :: sat_long,sat_lat,satalt,zangl
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: i_std
integer(kind=b2o_int) :: variables
integer(kind=b2o_int) :: iobs, jobs, k, r
integer(kind=b2o_int) :: levels
character(len=16) :: statid
character(len=128) :: message

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_asr',0,zhook_handle)

variables=3
levels=8

call b2o_reserve(handle, variables * levels)

hdr      => b2o_use_table(handle, "hdr")
sat      => b2o_use_table(handle, "sat")
rad      => b2o_use_table(handle, "radiance")
rad_body => b2o_use_table(handle, "radiance_body")
body     => b2o_use_table(handle, "body")
errstat  => b2o_use_table(handle, "errstat")

i_std = b2o_find_group(handle, 224000, index=4, value=10)

iobs = 0
jobs = 0

subset_loop: do while (b2o_next_subset(handle))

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

  ! check zenith angle
  if (satid == 56) then
    sat_lat=0
    sat_long=0
  else if (satid == 57 .and. date < 20130124) then
    sat_lat=0
    sat_long=-3.4
  else if (satid == 57) then
    sat_lat=0
    sat_long=0
  else if (satid == 70 .and. date < 20151201) then
    sat_lat=0
    sat_long=-3.4
  else if (satid == 55 .and. date > 20161020) then
    sat_lat=0
    sat_long=41.5
  else
    call b2o_log(handle, B2O_ERROR, "Unexpected satellite identifier: " // trim(statid))
    call b2o_exit(2)
  end if

  zangl = 0._B2O_DOUBLE
  satalt = 6610839 * 1.E-6_B2O_DOUBLE * 6378.170_B2O_DOUBLE - 6378.170_B2O_DOUBLE

  iobs = iobs + 1
  sat(iobs,k_zenith) = b2o_get_real(handle, 007024)
  if (sat(iobs,k_zenith) < 0 .OR. sat(iobs,k_zenith) > 90) then
     if (b2o_all_present(handle, (/005001, 006001/))) then
        call geosangl(b2o_get_real(handle, 005001), &
             & b2o_get_real(handle, 006001), sat_long, sat_lat, satalt, zangl)
     else if (b2o_all_present(handle, (/005002, 006002/))) then
        call geosangl(b2o_get_real(handle, 005002), &
             & b2o_get_real(handle, 006002), sat_long, sat_lat, satalt, zangl)
     end if
     if ((satid == 57 .or. satid == 70) .and. zangl < 0._B2O_DOUBLE) then
        write(message, "(a,f0.3)") "Found wrong zenith angle: ", zangl
        call b2o_log(handle, B2O_WARNING, message)
        status = B2O_SKIP_MESSAGE
        exit subset_loop
     end if
     sat(iobs,k_zenith) = zangl
  end if

  if ((satid == 57 .or. satid == 70) .and. sat(iobs,k_zenith) > 75._B2O_DOUBLE) then
     sat(iobs,k_zenith)=75._B2O_DOUBLE
  end if

  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_stalt) = b2o_get_real(handle, 010002)
  hdr(iobs,i_numlev) = levels
  hdr(iobs,i_sensor) = 21

  level_loop: do k = 1, levels

    r = 18 + 6 * (k-1)

    ! Brightness temperature

    jobs = jobs + 1

    body(jobs,j_varno) = g_rawbt
    body(jobs,j_vertco_type) = g_tovs_cha
    body(jobs,j_rdbflag) = 0
    body(jobs,j_press) = k
    body(jobs,j_press_rl) = b2o_get_real(handle, 020082)
    body(jobs,j_obsvalue) = b2o_get_real(handle, 012063, rank=r+1)

    rad(iobs,idx_rad%r_asr_pclear) = b2o_get_int(handle, 020082)                 ! amount segment cloud free
    rad(iobs,idx_rad%r_asr_pcloudy) = b2o_get_int(handle, 020081, rank=1)        ! cloud amount in segment
    rad(iobs,idx_rad%r_asr_pcloudy_low) = b2o_get_int(handle, 020081, rank=2)    ! cloud amount in segment low clouds
    rad(iobs,idx_rad%r_asr_pcloudy_middle) = b2o_get_int(handle, 020081, rank=3) ! cloud amount in segment middle clouds
    rad(iobs,idx_rad%r_asr_pcloudy_high) = b2o_get_int(handle, 020081, rank=4)   ! cloud amount in segment high clouds
       
    if (i_std /= 0) then
       errstat(jobs, m_repres_error) = b2o_get_real(handle, 012063, rank=r+1, group=i_std)
    end if

    ! Brightness temperature clear sky

    jobs = jobs + 1

    body(jobs,j_varno) = g_rawbt_clear
    body(jobs,j_vertco_type) = g_tovs_cha
    body(jobs,j_rdbflag) = 0
    body(jobs,j_press) = k
    body(jobs,j_obsvalue) = b2o_get_real(handle, 012063, rank=r+2)

    if (i_std /= 0) then
      ! NOTE: To comply with GEOSRIN where the error is set back to NULL.
      ! errstat(jobs, m_repres_error) = b2o_get_real(handle, 012063, rank=r+2, group=i_std)
    end if
 
    ! Brightness temperature cloudy sky

    jobs = jobs + 1

    body(jobs,j_varno) = g_rawbt_cloudy
    body(jobs,j_vertco_type) = g_tovs_cha
    body(jobs,j_rdbflag) = 0
    body(jobs,j_press) = k
    body(jobs,j_obsvalue) = b2o_get_real(handle, 012063, rank=r+3)

    if (i_std /= 0) then
      ! NOTE: To comply with GEOSRIN where the error is set back to NULL.
      ! errstat(jobs, m_repres_error) = b2o_get_real(handle, 012063, rank=r+3, group=i_std)
    end if

  end do level_loop

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = 207

  call b2o_solar_zenith(hdr(iobs,i_date), hdr(iobs,i_time), &
       & hdr(iobs,i_lat), hdr(iobs,i_lon), sat(iobs,k_solar_zenith))
  call b2o_solar_azimuth(hdr(iobs,i_date), hdr(iobs,i_time), &
       & hdr(iobs,i_lat), hdr(iobs,i_lon), sat(iobs,k_solar_azimuth))

end do subset_loop

if (lhook) call dr_hook('b2o_convert_asr',1,zhook_handle)

end subroutine b2o_convert_asr
