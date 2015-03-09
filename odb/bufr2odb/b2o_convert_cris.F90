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

integer(kind=b2o_int), parameter:: Max_size_of_csf=10
integer(kind=b2o_int) :: size_of_csf 
integer(kind=b2o_int) :: start_channel(Max_size_of_csf)
integer(kind=b2o_int) :: end_channel(Max_size_of_csf)
integer(kind=b2o_int) :: channel_scale_factor(Max_size_of_csf)

real(kind=b2o_double) :: lat, lon

integer(kind=b2o_int), PARAMETER :: MaxChans = 1305
integer(kind=b2o_int), PARAMETER :: NumIMAGERChans = 6
integer(kind=b2o_int), PARAMETER :: NumIMAGERClusters = 7
!integer(kind=b2o_int) :: number_of_radiances

real(kind=b2o_double), parameter :: eps=1.0E-6_JPRB

! The following come from mod_cparam in RTTOV:
! first plank constant W/(m^2.ster.m^-2)
real(kind=b2o_double), PARAMETER :: plcon1 = 1.1910659E-10_JPRB
! second plank constant K/cm^-1
REAL(Kind=b2o_double), PARAMETER :: plcon2 = 1.438833_JPRB         

real(kind=b2o_double) :: IMAGER_Mean(NumIMAGERChans, NumIMAGERClusters)
real(kind=b2o_double) :: IMAGER_StdDev(NumIMAGERChans, NumIMAGERClusters)
real(kind=b2o_double) :: Total_IMAGER_Mean(NumIMAGERChans)
real(kind=b2o_double) :: Total_IMAGER_StdDev(NumIMAGERChans)
real(kind=b2o_double) :: Cluster_Fraction(NumIMAGERClusters)

integer(kind=b2o_int) :: ix,k,m,ichan
integer(kind=b2o_int) :: imax_cluster, num_clusters
integer(kind=b2o_int) :: ios
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: chan
integer(kind=b2o_int) :: satinst
integer(kind=b2o_int) :: I__number_of_channels
integer(kind=b2o_int) :: I__channels(MaxChans)
real(kind=b2o_double) :: Wavenumber
real(kind=b2o_double) :: Planck_Coeffs_1(MaxChans)
real(kind=b2o_double) :: Planck_Coeffs_2(MaxChans)
real(kind=b2o_double) :: Radiance
real(kind=b2o_double) :: scaled_mean_radiance, scaled_sd_radiance
real(kind=b2o_double) :: scale_factor
real(kind=b2o_double) :: sumsq
real(kind=b2o_double) :: max_cluster

NAMELIST /CHANNELS2LOAD/ I__number_of_channels, I__channels

integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int) :: n_levels
integer(kind=b2o_int) :: channel

character(len=8) :: s_channel
character(len=16) :: statid
LOGICAL :: found, found_imager
LOGICAL :: read_channels = .true.

real(kind=b2o_double) :: ZHOOK_HANDLE

SAVE I__channels, I__number_of_channels, read_channels

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_cris',0,zhook_handle)

! READ in namelist of channels to load

if (read_channels) then

  ! DEFAULT VALUES
  I__number_of_channels = MaxChans
  DO IChan = 1, I__number_of_channels
     I__channels(IChan) = IChan
  END DO

  open(unit=88,file='crischannels', status='old')
  read(88,NML=CHANNELS2LOAD,IOSTAT=ios)
  if (ios /= 0) THEN
       WRITE(0,*)'Corrupt crischans namelist file?'           
       status = B2O_SKIP_MESSAGE
  end if
  close(88)

  read_channels=.false.
end if

! Calculate constants required for radiance to BT conversion.

DO IChan = 1,MaxChans 
   select case (Ichan)
   case (1:713)
    Wavenumber = 650._JPRB + 0.625_JPRB*(IChan-1)
   case (714:1146)
    Wavenumber = 1210._JPRB + 1.25_JPRB*(IChan-714)
   case (1147:1305)
    Wavenumber = 2155._JPRB + 2.5_JPRB*(IChan-1147)
   case default
    write(s_channel, "(i4.4)") IChan
    call b2o_log(handle%context, B2O_WARNING, &
        & "Channel number too high: " // trim(s_channel))
    Wavenumber = 1000._JPRB
   end select
   Planck_Coeffs_1(IChan) = plcon1 * Wavenumber**3
   Planck_Coeffs_2(IChan) = plcon2 * Wavenumber
END DO

satinst = b2o_get_int(handle, 002019)
  
select case (satinst)
case (620) ! CRIS
  n_levels=I__number_of_channels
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
  hdr(iobs,i_numlev) = n_levels
  hdr(iobs,i_sensor) = 27

  if (b2o_is_present(handle, 007001)) then
    hdr(iobs,i_stalt) = b2o_get_real(handle, 007001)
  else if (b2o_is_present(handle, 007002)) then
    hdr(iobs,i_stalt) = b2o_get_real(handle, 007002)
  else
    hdr(iobs,i_stalt) = nvind
  end if

! CRIS does not have scaled radiances

  ChannelLoop: do k=1,MaxChans

    if (.not.b2o_is_present(handle, 005042, rank=k)) exit ChannelLoop

    channel = b2o_get_int(handle, 005042, rank=k)

!   Check if channel number requested

    found=.false.
    do ix=1,I__number_of_channels
       if (channel == I__channels(ix)) then
          found=.true.
          exit
       end if
    end do

    if (.not.found) then
        write(s_channel, "(i4.4)") channel
        call b2o_log(handle, B2O_DEBUG, "Channel number not requested: " // trim(s_channel))
        cycle ChannelLoop
    end if

!      (not) Scaled cris radiance
!      --------------------------

    jobs = jobs + 1

    body(jobs,j_varno) = g_rawbt ! changed to BT as we are converting
    body(jobs,j_vertco_type) = g_cha_number
    body(jobs,j_press) = b2o_get_real(handle, 005042, rank=k)
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = -nvind

    if (channel /= ODB_MISSING_INT) then
       if (.not.b2o_is_missing(handle, 014044, rank=k)) then
         Radiance = b2o_get_real(handle, 014044, rank=k)
         if (Radiance > 0._JPRB) then
           Radiance = Radiance / 100._JPRB
           body(jobs,j_obsvalue) = Planck_Coeffs_2(channel) / &
              (LOG(Planck_Coeffs_1(channel)/Radiance + 1._JPRB))
         end if
       end if
    end if

 ENDDO ChannelLoop   ! 1 to number of levels

found_imager = (b2o_get_int(handle, 002019, rank=2) == 591)

if (found_imager) then

   cluster_fraction(:) = 0.0_JPRB
   max_cluster = 0
 
   ClusterLoop: do k=1,NumIMAGERClusters
    
      cluster_fraction(k) = b2o_get_int(handle, 025085, rank=k)

      if (cluster_fraction(k) > max_cluster) imax_cluster = k 

      do ichan = 1,NumIMAGERChans
         
         m = (k-1) * NumIMAGERChans + ichan

         channel = b2o_get_int(handle, 014047, rank=m, offset=-2)
         if (channel /= ichan) then
            write(s_channel, "(i4.4)") channel
            call b2o_log(handle, B2O_WARNING, 'Unexpected IMAGER channel number: ' // trim(s_channel))
            cluster_fraction(:) = 0_JPRB ! Causes all IMAGER ODB variables to be RMDI
            EXIT ClusterLoop
         end if
         
         ! The value 5 below is a unit conversion:

         scaled_mean_radiance = b2o_get_real(handle, 014047, rank=m)
         ! FIXME: reproducing bug
         if (scaled_mean_radiance == ODB_MISSING_REAL) scaled_mean_radiance = BUFR_MISSING_REAL
         scale_factor = 10_JPRB ** (5_JPRB - b2o_get_real(handle, 014047, rank=m, offset=-1))
         imager_mean(ichan,k) = scaled_mean_radiance * scale_factor

         scaled_sd_radiance = b2o_get_real(handle, 014048, rank=m)
         scale_factor = 10_JPRB ** (5_JPRB - b2o_get_real(handle, 014048, rank=m, offset=-1))
         imager_stddev(ichan,k) = scaled_sd_radiance * scale_factor

      enddo

   enddo ClusterLoop
   
   IF (SUM(cluster_fraction(:)) > eps) THEN
      cluster_fraction(:) = cluster_fraction(:)/SUM(cluster_fraction(:))

      ! As some clusters can have zero size due to rounding errors, use the
      ! number of non-zero channel 5 mean radiances to count them.
      num_clusters = COUNT(imager_mean(5,:) > eps)

      do ichan=1,NumIMAGERChans
         if (ANY(ABS(imager_mean(ichan,:)) > 1.e10_JPRB) .OR. &
              ANY(ABS(imager_stddev(ichan,:)) > 1.e10_JPRB)) THEN
            total_imager_mean(ichan) = rvind
            total_imager_stddev(ichan) = rvind
         else
            sumsq = SUM(cluster_fraction(:)*(imager_stddev(ichan,:)**2 + &
                 imager_mean(ichan,:)**2))
            total_imager_mean(ichan) = &
                 SUM(cluster_fraction(:)*imager_mean(ichan,:))
            total_imager_stddev(ichan) = sumsq - total_imager_mean(ichan)**2
            if (total_imager_stddev(ichan) < 0._JPRB) THEN
               total_imager_stddev(ichan) = 0.0_JPRB
            else
               total_imager_stddev(ichan) = SQRT(total_imager_stddev(ichan))
            end if
         end if
      end do
      
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_num_clusters) = num_clusters
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_max_cluster) = MAXVAL(cluster_fraction(:))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_mean_vis) = total_imager_mean(1)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_stddev_vis) = total_imager_stddev(1)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_mean_ir) = total_imager_mean(5)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_stddev_ir) = total_imager_stddev(5)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_stddev_ir2) = total_imager_stddev(6)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_warmest_cluster_ir) = &
           & MAXVAL(imager_mean(5,:),MASK=(imager_mean(5,:) < 1.e10_JPRB))
      if (collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_warmest_cluster_ir) > 1.e10_JPRB) then
        collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_warmest_cluster_ir) = rvind
      end if
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_coldest_cluster_ir) = &
           & MINVAL(imager_mean(5,:),MASK=((imager_mean(5,:) < 1.e10_JPRB) &
           & .AND. (imager_mean(5,:) > 0.0_JPRB)))
      if (collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_coldest_cluster_ir) > 1.e10_JPRB) then
        collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_coldest_cluster_ir) = rvind
      end if
      if (imager_mean(5,imax_cluster) > 1.e10_JPRB) then
         collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_largest_cluster_ir) = rvind
      else
         collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_largest_cluster_ir) = &
              imager_mean(5,imax_cluster)
      end if

   END IF

end if

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = satinst
  sat(iobs,k_zenith) = b2o_get_real(handle, 007024)
  sat(iobs,k_azimuth) = b2o_get_real(handle, 005021)
  sat(iobs,k_solar_zenith) = b2o_get_real(handle, 007025)
  sat(iobs,k_solar_azimuth) = b2o_get_real(handle, 005022)

  rad(iobs,idx_rad%r_scanline) = b2o_get_real(handle, 005041)
  rad(iobs,idx_rad%r_scanpos) = 9*(b2o_get_real(handle, 005045)-1) + b2o_get_real(handle, 005043)
  rad(iobs,idx_rad%r_orbit) = nvind
  rad(iobs,idx_rad%r_typesurf) = nvind
  rad(iobs,idx_rad%r_cldcover) = -nvind

end do subset_loop

if (lhook) call dr_hook('b2o_convert_cris',1,zhook_handle)

end subroutine b2o_convert_cris
