subroutine b2o_convert_cris(handle, status)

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
real(kind=b2o_double), pointer :: collocated_imager_info(:,:)


integer(kind=b2o_int), PARAMETER :: MaxChans = 1305
integer(kind=b2o_int), PARAMETER :: NumIMAGERChans = 6
integer(kind=b2o_int), PARAMETER :: NumIMAGERClusters = 7

real(kind=b2o_double), parameter :: eps=1.0E-6_B2O_DOUBLE

! The following come from mod_cparam in RTTOV:
! first plank constant W/(m^2.ster.m^-2)
real(kind=b2o_double), PARAMETER :: plcon1 = 1.1910659E-10_B2O_DOUBLE
! second plank constant K/cm^-1
real(kind=b2o_double), PARAMETER :: plcon2 = 1.438833_B2O_DOUBLE

real(kind=b2o_double) :: IMAGER_Mean(NumIMAGERChans, NumIMAGERClusters)
real(kind=b2o_double) :: IMAGER_StdDev(NumIMAGERChans, NumIMAGERClusters)
real(kind=b2o_double) :: Total_IMAGER_Mean(NumIMAGERChans)
real(kind=b2o_double) :: Total_IMAGER_StdDev(NumIMAGERChans)
real(kind=b2o_double) :: Cluster_Fraction(NumIMAGERClusters)

integer(kind=b2o_int) :: ix,k,ichan
integer(kind=b2o_int) :: ios
integer(kind=b2o_int) :: satinst
integer(kind=b2o_int) :: I__number_of_channels
integer(kind=b2o_int) :: I__channels(MaxChans)
real(kind=b2o_double) :: wavenumber
real(kind=b2o_double) :: Planck_Coeffs_1(MaxChans)
real(kind=b2o_double) :: Planck_Coeffs_2(MaxChans)
real(kind=b2o_double) :: Radiance
real(kind=b2o_double) :: scale_factor

NAMELIST /CHANNELS2LOAD/ I__number_of_channels, I__channels

integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int) :: n_levels
integer(kind=b2o_int) :: channel

character(len=8) :: s_channel
character(len=16) :: statid
LOGICAL :: found
LOGICAL :: read_channels = .true.

<<<<<<< HEAD
real(kind=b2o_hookt) :: ZHOOK_HANDLE
=======
real(kind=b2o_double) :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

SAVE I__channels, I__number_of_channels, read_channels

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_cris',0,zhook_handle)

! READ in namelist of channels to load

if (read_channels) then

  ! DEFAULT VALUES
  I__number_of_channels = MaxChans
  do IChan = 1, I__number_of_channels
     I__channels(IChan) = IChan
  end do

  open(unit=88, file='crischannels', status='old')
  read(88, nml=CHANNELS2LOAD, iostat=ios)
  if (ios /= 0) THEN
       write (0,*)'Corrupt crischans namelist file?'
       status = B2O_SKIP_MESSAGE
  end if
  close(88)

  read_channels = .false.
end if

! Calculate constants required for radiance to BT conversion.

do ichan = 1, maxchans
   select case (ichan)
   case (1:713)     ; wavenumber = 650._B2O_DOUBLE  + 0.625_B2O_DOUBLE * (ichan-1)
   case (714:1146)  ; wavenumber = 1210._B2O_DOUBLE + 1.25_B2O_DOUBLE  * (ichan-714)
   case (1147:1305) ; wavenumber = 2155._B2O_DOUBLE + 2.5_B2O_DOUBLE   * (ichan-1147)
   case default
     write (s_channel, "(i4.4)") ichan
     call b2o_log(handle%context, B2O_WARNING, "Channel number too high: " // trim(s_channel))
     wavenumber = 1000._B2O_DOUBLE
   end select
   Planck_Coeffs_1(ichan) = plcon1 * wavenumber ** 3
   Planck_Coeffs_2(ichan) = plcon2 * wavenumber
end do

satinst = b2o_get_int(handle, "satelliteInstruments")
  
select case (satinst)
case (620) ! CRIS
  n_levels = I__number_of_channels
  if (n_levels > MaxChans) then
    call b2o_log(handle, B2O_WARNING, &
        & "The CRIS data contain more than MaxChans channels")
    status = B2O_SKIP_MESSAGE
    if (lhook) call dr_hook('b2o_convert_cris',1,zhook_handle)
    return
  end if
case default
  call b2o_log(handle, B2O_WARNING, "Unexpected satellite instrument")
  status = B2O_SKIP_MESSAGE
end select

call b2o_reserve(handle, n_levels)

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
rad => b2o_use_table(handle, "radiance")
collocated_imager_info => b2o_use_table(handle, "collocated_imager_information")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

iobs = 0
jobs = 0

subset_loop: do while (b2o_next_subset(handle))

  iobs = iobs + 1

  statid = ' '
  write (statid,'(i8)') b2o_get_int(handle, "satelliteIdentifier")

  hdr(iobs,hdr_date) = b2o_get_date(handle)
  hdr(iobs,hdr_time) = b2o_get_time(handle)
  hdr(iobs,hdr_lat) = b2o_get_lat(handle)
  hdr(iobs,hdr_lon) = b2o_get_lon(handle)
  hdr(iobs,hdr_statid) = transfer(statid,to_double)
  hdr(iobs,hdr_numlev) = n_levels
  hdr(iobs,hdr_sensor) = 27

  if (b2o_is_defined(handle, "heightOfStation")) then
    hdr(iobs,hdr_stalt) = b2o_get_real(handle, "heightOfStation")
  else if (b2o_is_defined(handle, "height")) then
    hdr(iobs,hdr_stalt) = b2o_get_real(handle, "height")
  end if

  ! CRIS doesn't have scaled radiances

  channel_loop: do k = 1, MaxChans

    if (.not.b2o_is_defined(handle, "channelNumber", rank=k)) exit channel_loop

    channel = b2o_get_int(handle, "channelNumber", rank=k)

    ! Check if channel number was requested

    found = .false.
    do ix = 1, I__number_of_channels
       if (channel == I__channels(ix)) then
          found = .true.
          exit
       end if
    end do

    if (.not.found) then
        write (s_channel, "(i4.4)") channel
        call b2o_log(handle, B2O_DEBUG, "Channel number not requested: " // trim(s_channel))
        cycle channel_loop
    end if

    ! (not) Scaled CRIS radiance

    jobs = jobs + 1

    body(jobs,body_varno) = g_rawbt ! changed to BT as we are converting
    body(jobs,body_vertco_type) = g_cha_number
    body(jobs,body_vertco_reference_1) = b2o_get_real(handle, "channelNumber", rank=k)

    if (channel /= ODB_MISSING_INT) then
       radiance = b2o_get_real(handle, "channelRadiance", rank=k)
       if (radiance /= ODB_MISSING_REAL .and. radiance > 0._B2O_DOUBLE) then
         radiance = radiance / 100._B2O_DOUBLE
         body(jobs,body_obsvalue) = Planck_Coeffs_2(channel) / log(Planck_Coeffs_1(channel) / radiance + 1._B2O_DOUBLE)
       end if
    end if

  end do channel_loop

  sat(iobs,sat_satellite_identifier) = b2o_get_int(handle, "satelliteIdentifier")
  sat(iobs,sat_satellite_instrument) = satinst
  sat(iobs,sat_zenith) = b2o_get_real(handle, "satelliteZenithAngle")
  sat(iobs,sat_azimuth) = b2o_get_real(handle, "bearingOrAzimuth")
  sat(iobs,sat_solar_zenith) = b2o_get_real(handle, "solarZenithAngle")
  sat(iobs,sat_solar_azimuth) = b2o_get_real(handle, "solarAzimuth")

  rad(iobs,radiance_scanline) = b2o_get_int(handle, "scanLineNumber")
  rad(iobs,radiance_scanpos) = 9 * (b2o_get_int(handle, "fieldOfRegardNumber") - 1) + b2o_get_int(handle, "fieldOfViewNumber")

end do subset_loop

if (lhook) call dr_hook('b2o_convert_cris',1,zhook_handle)

end subroutine b2o_convert_cris
