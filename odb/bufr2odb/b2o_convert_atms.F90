subroutine b2o_convert_atms(handle, status)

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
real(kind=b2o_double) :: bufrtype, subtype
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: isatinst
integer(kind=b2o_int) :: iobs, jobs, k
integer(kind=b2o_int) :: channels
integer(kind=b2o_int) :: number_of_body_entries
character(len=8) :: s_satinst
character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

LOGICAL :: lallsky

! External function

real(kind=b2o_double) :: DATASTREAM

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('bufr2odb_atms',0,zhook_handle)

channels = b2o_get_real(handle, 031002)

lallsky = handle%allsky
if (lallsky) then
  ! All-sky performance saving - only take some ATMS channels
  number_of_body_entries = 7
else
  number_of_body_entries = channels
end if
call b2o_reserve(handle, number_of_body_entries)

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
rad => b2o_use_table(handle, "radiance")
rad_body => b2o_use_table(handle, "radiance_body")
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

  if (lallsky) then ! ATMS all-sky
    hdr(iobs,i_distribtype) = 2 ! call grid_nearest but not redistribte on model grid
  else
  hdr(iobs,i_distribtype) = 0   
  end if
  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_stalt) = b2o_get_real(handle, 007002)
  hdr(iobs,i_numlev) = number_of_body_entries
  hdr(iobs,i_sensor) = 19

  isatinst = b2o_get_real(handle, 002019)

  if (isatinst /= 621) then
    write(s_satinst, "(i4.4)") isatinst
    call b2o_log(handle, B2O_ERROR, "Unexpected satellite instrument: " // trim(s_satinst))
    call b2o_exit(2)
  end if

  channel_loop: do k = 1, channels

!      Brightness temperature
!      ----------------------

    ! All-sky performance saving - ignore all but 7 ATMS channels
    if(lallsky .and. k<16) cycle 
    jobs = jobs + 1

    body(jobs,j_varno) = g_rawbt
    body(jobs,j_vertco_type) = g_tovs_cha
    body(jobs,j_press) = b2o_get_real(handle, 005042, rank=k)
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = b2o_get_real(handle, 012163, rank=k)

    rad_body(jobs,idx_radbody%r_cold_nedt) = b2o_get_real(handle, 012158, rank=k)
    rad_body(jobs,idx_radbody%r_warm_nedt) = b2o_get_real(handle, 012159, rank=k)
    rad_body(jobs,idx_radbody%r_channel_qc) = b2o_get_real(handle, 033081, rank=k)
       
  end do channel_loop

  ! Exclude cases for which brightness temperatures are unbelievable
  where(body((jobs-channels+1):jobs,j_obsvalue) > 330.00 .OR.&
   &    body((jobs-channels+1):jobs,j_obsvalue) < 85.00)
    body((jobs-channels+1):jobs,j_obsvalue) = -nvind
  end where

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = isatinst
  sat(iobs,k_gen_centre) = b2o_get_real(handle, 001033)
  sat(iobs,k_gen_subcentre) = b2o_get_real(handle, 001034)

  bufrtype = handle%ksec1(6)
  subtype = handle%subtype
  sat(iobs,k_datastream) = datastream(bufrtype, subtype, &
   &   sat(iobs,k_gen_centre),sat(iobs,k_gen_subcentre),&
   &   sat(iobs,k_satid))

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
  rad(iobs,idx_rad%r_orbit) = b2o_get_real(handle, 005040)
  rad(iobs,idx_rad%r_typesurf) = nvind

end do subset_loop

if (lhook) call dr_hook('bufr2odb_atms',1,zhook_handle)

end subroutine b2o_convert_atms
