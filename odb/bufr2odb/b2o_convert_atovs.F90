subroutine b2o_convert_atovs(handle, status)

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
real(kind=b2o_double), pointer :: rad_body(:,:)

real(kind=b2o_double) :: lat, lon
real(kind=b2o_double) :: bufrtype, subtype
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: satinst
integer(kind=b2o_int) :: iobs, jobs, k
integer(kind=b2o_int) :: n_channels
integer(kind=b2o_int) :: n_entries
character(len=128) :: message
character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

LOGICAL :: lallsky

! External function

real(kind=b2o_double) :: DATASTREAM

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_atovs',0,zhook_handle)

if (.not.b2o_is_missing(handle, 002048)) then
  satinst = b2o_get_int(handle, 002048)
elseif (.not.b2o_is_missing(handle, 002019)) then
  satinst = b2o_get_int(handle, 002019)
else
  satinst=-1
endif

select case (satinst)
case (0)    ; n_channels=20 ! HIRS
case (1)    ; n_channels=4  ! MSU
case (2)    ; n_channels=3  ! SSU
case (3)    ; n_channels=15 ! AMSU-A
case (4,11) ; n_channels=5  ! AMSU-B/MHS
case (5)    ; n_channels=5  ! AVHRR
case (6)    ; n_channels=7  ! SSMI/BT
case (7,8)  ; n_channels=8  ! VTPR
case (941)  ; n_channels=6  ! SAPHIR
case default
  write(message, "(a,i0)") "Unexpected satellite sensor: ", satinst
  call b2o_log(handle, B2O_ERROR, message)
  call b2o_exit(B2O_VALUE_ERROR)
end select

lallsky = handle%allsky
n_entries = n_channels

call b2o_reserve(handle, n_entries)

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

  if (lallsky) then ! AMSU-A all-sky
    hdr(iobs,i_distribtype) = 2 ! call grid_nearest but not redistribte on model grid
  else
    hdr(iobs,i_distribtype) = 0
  end if
  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_stalt) = b2o_get_real(handle, 007001)
  hdr(iobs,i_numlev) = n_entries

  hdr(iobs,i_sensor) = satinst
  if (satinst == 11) then
    hdr(iobs,i_sensor) = 15 ! MHS RTTOV ID
  elseif (satinst == 941) then
    hdr(iobs,i_sensor) = 34 ! SAPHIR RTTOV ID
  end if

  channel_loop: do k = 1, n_channels

    if (b2o_is_missing(handle, 002150, rank=k)) then
      exit channel_loop
    end if

    if (b2o_is_present(handle, 012063, rank=k)) then

      ! Brightness temperature

      jobs = jobs + 1

      body(jobs,j_varno) = g_rawbt
      body(jobs,j_vertco_type) = g_tovs_cha
      body(jobs,j_obsvalue) = b2o_get_real(handle, 012063, rank=k)
      if (satinst == 3 .or. (satinst == 11 .and. lallsky) .or. satinst == 941) then ! SAPHIR, AMSU-A or MHS in allsky
        body(jobs,j_press) = k
      else if (.not.b2o_is_missing(handle, 002150, rank=k)) then
        body(jobs,j_press) = b2o_get_real(handle, 002150, rank=k)
      else
        body(jobs,j_press) = k
      end if

    else if (b2o_is_present(handle, 014045)) then ! will account for HIRS radiance

      ! Radiance

      jobs = jobs + 1

      body(jobs,j_varno) = g_rawbt
      body(jobs,j_vertco_type) = g_tovs_cha
      if (b2o_is_present(handle, 014045, rank=k)) then
        body(jobs,j_obsvalue) = b2o_get_real(handle, 014045, rank=k)
      else ! HIRS radiance in channel 20
        body(jobs,j_obsvalue) = b2o_get_real(handle, 014045)
      end if
      if (.not.b2o_is_missing(handle, 002150, rank=k)) then
        body(jobs,j_press) = b2o_get_real(handle, 002150, rank=k)
      else
        body(jobs,j_press) = k
      end if

    else
      call b2o_log(handle, B2O_ERROR, "Brightness temperature or radiance not found")
      call b2o_exit(2)
    end if

  end do channel_loop

  sat(iobs,k_satid) = satid
  sat(iobs,k_gen_centre) = b2o_get_real(handle, 001033)
  sat(iobs,k_gen_subcentre) = b2o_get_real(handle, 001034)

  bufrtype = handle%ksec1(6)
  subtype = handle%subtype
  sat(iobs,k_datastream) = datastream(bufrtype, subtype, &
   &   sat(iobs,k_gen_centre),sat(iobs,k_gen_subcentre),&
   &   sat(iobs,k_satid))

  if (.not.b2o_is_missing(handle, 007024)) then
    sat(iobs,k_zenith) = b2o_get_real(handle, 007024)
  elseif (.not.b2o_is_missing(handle, 025081)) then
    sat(iobs,k_zenith) = b2o_get_real(handle, 025081)
  else
    satinst=-1
  endif

  if(satinst/=941) then
    sat(iobs,k_azimuth) = b2o_get_real(handle, 005021)
  else
    ! SAPHIR quick workaround for lack of azimuth angle (it doesn't matter
    ! too much because even channel 6 is essentially insensitive to the surface)
    sat(iobs,k_azimuth) = 0.0
  endif

  if (b2o_is_missing(handle, 007025)) then
    call b2o_solar_zenith(hdr(iobs,i_date), hdr(iobs,i_time), lat, lon, sat(iobs,k_solar_zenith))
  else
    sat(iobs,k_solar_zenith) = b2o_get_real(handle, 007025)
  end if

  if (b2o_is_missing(handle, 005022)) then
    call b2o_solar_azimuth(hdr(iobs,i_date), hdr(iobs,i_time), lat, lon, sat(iobs,k_solar_azimuth))
  else
    sat(iobs,k_solar_azimuth) = b2o_get_real(handle, 005022)
  end if

  sat(iobs,k_zenith) = b2o_get_real(handle, 007024)

  ! Handle cases of strange azimuth angles
  ! All global NOAA data and the non-AAPP EARS/RARS stations provide
  ! "relative azimuth" angle
  if (   (satid > 205 .and. satid < 224 .and. sat(iobs,k_datastream) == 0) &
   & .or.(sat(iobs,k_datastream) > 0 &
   &      .and. (     sat(iobs,k_gen_subcentre) == 70 & ! Monterey
   &             .or. sat(iobs,k_gen_subcentre) == 80 & ! Wallops
   &             .or. sat(iobs,k_gen_subcentre) == 90 & ! Gilmore Creek
   &             .or. sat(iobs,k_gen_subcentre) == 120& ! Ewa Beach
   &             .or. sat(iobs,k_gen_subcentre) == 130)))then ! Miami
    sat(iobs,k_azimuth) = b2o_get_real(handle, 005021) + sat(iobs,k_solar_azimuth)
    if(sat(iobs,k_azimuth) > 360.0) sat(iobs,k_azimuth) = sat(iobs,k_azimuth) -  360.0
  else
    sat(iobs,k_azimuth) = b2o_get_real(handle, 005021)
  endif


  rad(iobs,idx_rad%r_scanline) = b2o_get_int(handle, 005041)
  rad(iobs,idx_rad%r_scanpos) = b2o_get_int(handle, 005043)
  rad(iobs,idx_rad%r_orbit) = b2o_get_int(handle, 005040)

end do subset_loop

if (lhook) call dr_hook('b2o_convert_atovs',1,zhook_handle)

end subroutine b2o_convert_atovs
