subroutine b2o_convert_iasi(handle, status)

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

integer(kind=b2o_int), parameter:: Max_size_of_csf = 10
integer(kind=b2o_int) :: size_of_csf 
integer(kind=b2o_int) :: start_channel(Max_size_of_csf)
integer(kind=b2o_int) :: end_channel(Max_size_of_csf)
integer(kind=b2o_int) :: channel_scale_factor(Max_size_of_csf)


integer(kind=b2o_int), parameter :: MaxChans = 8461
integer(kind=b2o_int), parameter :: NumIMAGERChans = 6
integer(kind=b2o_int), parameter :: NumIMAGERClusters = 7
integer(kind=b2o_int), parameter :: NumPlatforms = 2

real(kind=b2o_double), parameter :: eps = 1.0E-6_B2O_DOUBLE

! The following come from mod_cparam in RTTOV:
! first plank constant W/(m^2.ster.m^-2)
real(kind=b2o_double), parameter :: plcon1 = 1.1910659E-10_B2O_DOUBLE
! second plank constant K/cm^-1
real(kind=b2o_double), parameter :: plcon2 = 1.438833_B2O_DOUBLE

real(kind=b2o_double) :: IMAGER_Mean(NumIMAGERChans, NumIMAGERClusters)
real(kind=b2o_double) :: IMAGER_Mean_BT(NumIMAGERChans, NumIMAGERClusters)
real(kind=b2o_double) :: IMAGER_StdDev(NumIMAGERChans, NumIMAGERClusters)
real(kind=b2o_double) :: IMAGER_StdDev_BT(NumIMAGERChans, NumIMAGERClusters)
real(kind=b2o_double) :: Total_IMAGER_Mean(NumIMAGERChans)
real(kind=b2o_double) :: Total_IMAGER_Mean_BT(NumIMAGERChans)
real(kind=b2o_double) :: Total_IMAGER_StdDev(NumIMAGERChans)
real(kind=b2o_double) :: Total_IMAGER_StdDev_BT(NumIMAGERChans)
real(kind=b2o_double) :: Cluster_Fraction(NumIMAGERClusters)
real(kind=b2o_double) :: IMAGER_Wavenumber(NumIMAGERChans,NumPlatforms)

integer(kind=b2o_int) :: ix,ii,j,k,m,iy,ichan,platform
integer(kind=b2o_int) :: imax_cluster, num_clusters 
integer(kind=b2o_int) :: i_cluster_size_order(NumIMAGERClusters)
integer(kind=b2o_int) :: ios
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: satinst
integer(kind=b2o_int) :: I__number_of_channels
integer(kind=b2o_int) :: I__channels(MaxChans)
integer(kind=b2o_int) :: total_channels
real(kind=b2o_double) :: Wavenumber
real(kind=b2o_double) :: Planck_Coeffs_1(MaxChans)
real(kind=b2o_double) :: Planck_Coeffs_2(MaxChans)
real(kind=b2o_double) :: Radiance
real(kind=b2o_double) :: scaled_radiance, scaled_mean_radiance, scaled_sd_radiance
real(kind=b2o_double) :: scale_factor
real(kind=b2o_double) :: sumsq
real(kind=b2o_double) :: max_cluster
real(kind=b2o_double) :: r_dummy

namelist /CHANNELS2LOAD/ I__number_of_channels, I__channels

integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int) :: n_levels
integer(kind=b2o_int) :: channel

character(len=8) :: s_channel
character(len=8) :: s_satinst
character(len=16) :: statid
logical :: found, found_imager
logical :: read_channels = .true.

<<<<<<< HEAD
real(kind=b2o_hookt) :: ZHOOK_HANDLE
=======
real(kind=b2o_double) :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

save I__channels, I__number_of_channels, read_channels

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_iasi',0,zhook_handle)

! Read in namelist of channels to load

if (read_channels) then

  ! Default values
  I__number_of_channels = MaxChans
  do IChan = 1, I__number_of_channels
     I__channels(IChan) = IChan
  end do

  open(unit=88, file='iasichannels', status='old')
  read(88, nml=CHANNELS2LOAD, iostat=ios)
  if (ios /= 0) then
       call b2o_log(handle%context, B2O_ERROR, "Cannot read iasichans namelist file")
       call b2o_exit(2)
  end if
  close(88)

  read_channels = .false.
end if

! Calculate constants required for radiance to BT conversion.

do IChan = 1, MaxChans
   Wavenumber = 645._B2O_DOUBLE + 0.25_B2O_DOUBLE * (IChan-1)
   Planck_Coeffs_1(IChan) = plcon1 * Wavenumber ** 3
   Planck_Coeffs_2(IChan) = plcon2 * Wavenumber
end do

IMAGER_Wavenumber(:,:) = 0.0_B2O_DOUBLE

IMAGER_Wavenumber(4,1) = 2687.0_B2O_DOUBLE   ! For Metop-A
IMAGER_Wavenumber(5,1) = 927.2_B2O_DOUBLE
IMAGER_Wavenumber(6,1) = 837.7_B2O_DOUBLE

IMAGER_Wavenumber(4,2) = 2661.5_B2O_DOUBLE   ! For Metop-B
IMAGER_Wavenumber(5,2) = 931.3_B2O_DOUBLE
IMAGER_Wavenumber(6,2) = 837.9_B2O_DOUBLE

satinst = b2o_get_int(handle, "satelliteInstruments")

select case (satinst)
case (221) ! IASI
    n_levels = I__number_of_channels
    if (n_levels > MaxChans) then
        call b2o_log(handle, B2O_WARNING, &
            & "The IASI data contain more than MaxChans channels")
        status = B2O_SKIP_MESSAGE
        if (lhook) call dr_hook('b2o_convert_iasi',1,zhook_handle)
        return
    end if
case default
    write (s_satinst, "(i4.4)") satinst
    call b2o_log(handle, B2O_WARNING, &
        & "Unexpected satellite instrument: " // trim(s_satinst))
    call b2o_exit(2)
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

  platform = 1 ! Metop-A
  satid = b2o_get_int(handle, "satelliteIdentifier")
  write (statid,'(i8)') satid
  if (satid == 3) then
    platform = 2 ! Metop-B
  end if

  hdr(iobs,hdr_date) = b2o_get_date(handle)
  hdr(iobs,hdr_time) = b2o_get_time(handle)
  hdr(iobs,hdr_lat) = b2o_get_lat(handle)
  hdr(iobs,hdr_lon) = b2o_get_lon(handle)
  hdr(iobs,hdr_statid) = transfer(statid,to_double)
  hdr(iobs,hdr_stalt) = b2o_get_real(handle, "heightOfStation")
  hdr(iobs,hdr_numlev) = n_levels
  hdr(iobs,hdr_sensor) = 16

  size_of_csf = 0

  channel_scaling_loop: do iy = 1, Max_size_of_csf
     if (b2o_is_missing(handle, "startChannel")) exit channel_scaling_loop
     start_channel(iy) = b2o_get_int(handle, "startChannel", rank=iy)
     end_channel(iy) = b2o_get_int(handle, "endChannel", rank=iy)
     channel_scale_factor(iy) = b2o_get_int(handle, "channelScaleFactor", rank=iy)
     if (start_channel(iy) > MaxChans) exit channel_scaling_loop
     size_of_csf = size_of_csf + 1
  end do channel_scaling_loop

  total_channels = 0

  channel_loop: do k = 1, MaxChans

    if (.not.b2o_is_defined(handle, "scaledIasiRadiance", rank=k)) exit channel_loop

    total_channels = total_channels + 1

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

    ! Scaled IASI radiance

    jobs = jobs + 1

    body(jobs,body_varno) = g_rawbt ! Changed to BT as we are converting
    body(jobs,body_vertco_type) = g_cha_number
    body(jobs,body_vertco_reference_1) = channel

    do iy = 1, size_of_csf
       if (channel /= ODB_MISSING_INT) then
       if (channel >= start_channel(iy) .and. channel <= end_channel(iy)) then
          scaled_radiance = b2o_get_real(handle, "scaledIasiRadiance", rank=k)
          if (scaled_radiance /= ODB_MISSING_REAL .and. scaled_radiance > 0_B2O_DOUBLE) then
             radiance = scaled_radiance / 10_B2O_DOUBLE**(channel_scale_factor(iy))
             body(jobs,body_obsvalue) = Planck_Coeffs_2(channel) / log(Planck_Coeffs_1(channel) / Radiance + 1._B2O_DOUBLE)
          end if
          exit
       end if
       end if
    end do

  end do channel_loop

  found_imager = (b2o_get_int(handle, "satelliteInstruments", rank=2) == 591)

  collocated_imager_info(iobs,collocated_imager_information_provider_qc) = b2o_get_int(handle, "gqisFlagQual")

if (found_imager) then

   cluster_fraction(:) = 0.0_B2O_DOUBLE
   max_cluster = 0
 
   cluster_loop: do k = 1, NumIMAGERClusters
    
      cluster_fraction(k) = b2o_get_int(handle, "fractionOfClearPixelsInHirsFov", rank=k)

      if (cluster_fraction(k) > max_cluster) then
        imax_cluster = k 
        max_cluster = cluster_fraction(k)
      end if

      do ichan = 1, NumIMAGERChans

         m = (k-1) * NumIMAGERChans + ichan
         
         channel = b2o_get_int(handle, "channelNumber", rank=total_channels+m)
         if (channel /= ichan) then
            write (s_channel, "(i4.4)") channel
            call b2o_log(handle, B2O_WARNING, 'Unexpected IMAGER channel number: ' // trim(s_channel))
            cluster_fraction(:) = 0_B2O_DOUBLE ! Causes all IMAGER ODB variables to be RMDI
            exit cluster_loop
         end if
         
         ! The value 5 below is a unit conversion:

         scaled_mean_radiance = b2o_get_real(handle, "scaledMeanAvhrrRadiance", rank=m)
         ! FIXME: reproducing bug
         if (scaled_mean_radiance == ODB_MISSING_REAL) scaled_mean_radiance = BUFR_MISSING_REAL
         scale_factor = b2o_get_real(handle, "channelScaleFactor", rank=Max_size_of_csf+2*(m-1)+1)
         imager_mean(ichan,k) = scaled_mean_radiance * (10_B2O_DOUBLE ** (5_B2O_DOUBLE - scale_factor))

         scaled_sd_radiance = b2o_get_real(handle, "scaledStandardDeviationAvhrrRadiance", rank=m)
         scale_factor = b2o_get_real(handle, "channelScaleFactor", rank=Max_size_of_csf+2*m)
         imager_stddev(ichan,k) = scaled_sd_radiance * (10_B2O_DOUBLE ** (5_B2O_DOUBLE - scale_factor))

      end do

   end do cluster_loop
   
   if (sum(cluster_fraction(:)) > eps) then

      cluster_fraction(:) = cluster_fraction(:) / sum(cluster_fraction(:))

      ! Count only non-zero sized clusters. Those with zero size are
      ! outside the FOV.

      num_clusters = count(cluster_fraction(:) > eps)

      do ichan = 1, NumIMAGERChans
         if (any(abs(imager_mean(ichan,:)) > 1.e10_B2O_DOUBLE) .or. &
             any(abs(imager_stddev(ichan,:)) > 1.e10_B2O_DOUBLE)) then
            total_imager_mean(ichan) = rvind
            total_imager_stddev(ichan) = rvind
         else
            sumsq = sum(cluster_fraction(:) * (imager_stddev(ichan,:)**2 + imager_mean(ichan,:)**2))
            total_imager_mean(ichan) = sum(cluster_fraction(:) * imager_mean(ichan,:))
            total_imager_stddev(ichan) = sumsq - total_imager_mean(ichan)**2
            if (total_imager_stddev(ichan) < 0._B2O_DOUBLE) then
               total_imager_stddev(ichan) = 0.0_B2O_DOUBLE
            else
               total_imager_stddev(ichan) = sqrt(total_imager_stddev(ichan))
            end if
         end if
      end do

      ! Conversion from radiances to brightness temperatures

      imager_channel_loop: do ichan = 4, NumIMAGERChans

        if (total_imager_mean(ichan)>eps .and. total_imager_mean(ichan)<1.e10_B2O_DOUBLE) then
          total_imager_mean_bt(ichan) = plcon2*IMAGER_Wavenumber(ichan,platform) / &
&           log(1.0_B2O_DOUBLE + (1.0e5_B2O_DOUBLE*plcon1*IMAGER_Wavenumber(ichan,platform)**3/total_imager_mean(ichan)))
          total_imager_stddev_bt(ichan) = total_imager_stddev(ichan) * &
&          ( 1.0e5_B2O_DOUBLE*plcon1 * plcon2 * IMAGER_Wavenumber(ichan,platform)**4 / &
&          ( total_imager_mean(ichan) * &
&           (total_imager_mean(ichan)+1.0e5_B2O_DOUBLE*plcon1*IMAGER_Wavenumber(ichan,platform)**3) * &
&          ( log ( 1.0_B2O_DOUBLE + 1.0e5_B2O_DOUBLE*plcon1*IMAGER_Wavenumber(ichan,platform)**3 / &
&            total_imager_mean(ichan)))**2))
        else
          total_imager_mean_bt(ichan) = rvind
          total_imager_stddev_bt(ichan) = rvind
        end if

        imager_cluster_loop: do ii = 1, NumIMAGERClusters

          if (imager_mean(ichan,ii)>eps .and. imager_mean(ichan,ii)<1.0e10_B2O_DOUBLE) then
            imager_mean_bt(ichan,ii) = plcon2*IMAGER_Wavenumber(ichan,platform) / &
&             log(1.0_B2O_DOUBLE + (1.0e5_B2O_DOUBLE*plcon1*IMAGER_Wavenumber(ichan,platform)**3/imager_mean(ichan,ii)))
            imager_stddev_bt(ichan,ii) = imager_stddev(ichan,ii) * &
&            ( 1.0e5_B2O_DOUBLE*plcon1 * plcon2 * IMAGER_Wavenumber(ichan,platform)**4 / &
&            ( imager_mean(ichan,ii) * &
&             (imager_mean(ichan,ii)+1.0e5_B2O_DOUBLE*plcon1*IMAGER_Wavenumber(ichan,platform)**3) * &
&            ( log ( 1.0_B2O_DOUBLE + 1.0e5_B2O_DOUBLE*plcon1*IMAGER_Wavenumber(ichan,platform)**3 / &
&              imager_mean(ichan,ii)))**2))
          else
            imager_mean_bt(ichan,ii) = rvind
            imager_stddev_bt(ichan,ii) = rvind
          end if

        end do imager_cluster_loop

      end do imager_channel_loop

      collocated_imager_info(iobs,collocated_imager_information_avhrr_num_clusters) = num_clusters
      collocated_imager_info(iobs,collocated_imager_information_avhrr_max_cluster) = maxval(cluster_fraction(:))
      collocated_imager_info(iobs,collocated_imager_information_avhrr_mean_vis) = total_imager_mean(1)
      collocated_imager_info(iobs,collocated_imager_information_avhrr_stddev_vis) = total_imager_stddev(1)
      collocated_imager_info(iobs,collocated_imager_information_avhrr_mean_ir) = total_imager_mean_bt(5)
      collocated_imager_info(iobs,collocated_imager_information_avhrr_stddev_ir) = total_imager_stddev_bt(5)
      collocated_imager_info(iobs,collocated_imager_information_avhrr_stddev_ir2) = total_imager_stddev_bt(6)
      collocated_imager_info(iobs,collocated_imager_information_avhrr_warmest_cluster_ir) = &
           & maxval(imager_mean_bt(5,:),MASK=(imager_mean(5,:) < 1.e10_B2O_DOUBLE))
      if (collocated_imager_info(iobs,collocated_imager_information_avhrr_warmest_cluster_ir) > 1.e10_B2O_DOUBLE) then
        collocated_imager_info(iobs,collocated_imager_information_avhrr_warmest_cluster_ir) = rvind
      end if
      collocated_imager_info(iobs,collocated_imager_information_avhrr_coldest_cluster_ir) = &
           & minval(imager_mean_bt(5,:),MASK=((imager_mean(5,:) < 1.e10_B2O_DOUBLE) &
           & .and. (imager_mean(5,:) > 0.0_B2O_DOUBLE)))
      if (collocated_imager_info(iobs,collocated_imager_information_avhrr_coldest_cluster_ir) > 1.e10_B2O_DOUBLE) then
        collocated_imager_info(iobs,collocated_imager_information_avhrr_coldest_cluster_ir) = rvind
      end if
      if (imager_mean(5,imax_cluster) > 1.e10_B2O_DOUBLE) then
         collocated_imager_info(iobs,collocated_imager_information_avhrr_largest_cluster_ir) = rvind
      else
         collocated_imager_info(iobs,collocated_imager_information_avhrr_largest_cluster_ir) = &
              imager_mean_bt(5,imax_cluster)
      end if

      ! Sorting according to descending fractional coverage

      do k = 1, NumIMAGERClusters
        i_cluster_size_order(k) = k
      end do

      do k = 1, NumIMAGERClusters - 1
        do j = k + 1, NumIMAGERClusters
          if (cluster_fraction(j)>cluster_fraction(k)) then
            r_dummy = cluster_fraction(j)
            cluster_fraction(j) = cluster_fraction(k)
            cluster_fraction(k) = r_dummy
            ii = i_cluster_size_order(j)
            i_cluster_size_order(j) = i_cluster_size_order(k)
            i_cluster_size_order(k) = ii
          end if
        end do
      end do

      do k = 1, 7
        collocated_imager_info(iobs,collocated_imager_information_avhrr_frac_cl(k))  = cluster_fraction(k)
        collocated_imager_info(iobs,collocated_imager_information_avhrr_m_ir1_cl(k)) = imager_mean_bt(5,i_cluster_size_order(k))
        collocated_imager_info(iobs,collocated_imager_information_avhrr_m_ir2_cl(k)) = imager_mean_bt(6,i_cluster_size_order(k))
      end do

      where (abs(collocated_imager_info(iobs,:) - rvind) / rvind < 1.d-03)
        collocated_imager_info(iobs,:) = ODB_MISSING_REAL
      end where

    end if ! sum(cluster_fraction(:)) > eps

  end if ! found_imager

  sat(iobs,sat_satellite_identifier) = b2o_get_int(handle, "satelliteIdentifier")
  sat(iobs,sat_satellite_instrument) = satinst
  sat(iobs,sat_zenith) = b2o_get_real(handle, "satelliteZenithAngle")
  sat(iobs,sat_azimuth) = b2o_get_real(handle, "bearingOrAzimuth")
  sat(iobs,sat_solar_zenith) = b2o_get_real(handle, "solarZenithAngle")
  sat(iobs,sat_solar_azimuth) = b2o_get_real(handle, "solarAzimuth")
  rad(iobs,radiance_scanline) = b2o_get_int(handle, "scanLineNumber")
  rad(iobs,radiance_scanpos) = b2o_get_int(handle, "fieldOfViewNumber")

end do subset_loop

if (lhook) call dr_hook('b2o_convert_iasi',1,zhook_handle)

end subroutine b2o_convert_iasi
