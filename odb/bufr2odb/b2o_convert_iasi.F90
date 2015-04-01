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

integer(kind=b2o_int), parameter:: Max_size_of_csf=10
integer(kind=b2o_int) :: size_of_csf 
integer(kind=b2o_int) :: start_channel(Max_size_of_csf)
integer(kind=b2o_int) :: end_channel(Max_size_of_csf)
integer(kind=b2o_int) :: channel_scale_factor(Max_size_of_csf)

real(kind=b2o_double) :: lat, lon

integer(kind=b2o_int), PARAMETER :: MaxChans = 8461
integer(kind=b2o_int), PARAMETER :: NumIMAGERChans = 6
integer(kind=b2o_int), PARAMETER :: NumIMAGERClusters = 7
integer(kind=b2o_int), PARAMETER :: NumPlatforms = 2

real(kind=b2o_double), parameter :: eps=1.0E-6_JPRB

! The following come from mod_cparam in RTTOV:
! first plank constant W/(m^2.ster.m^-2)
real(kind=b2o_double), PARAMETER :: plcon1 = 1.1910659E-10_JPRB
! second plank constant K/cm^-1
REAL(Kind=b2o_double), PARAMETER :: plcon2 = 1.438833_JPRB         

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

integer(kind=b2o_int) :: ix,ii,j,k,m,iy,ichan,iplatform
integer(kind=b2o_int) :: imax_cluster, num_clusters 
integer(kind=b2o_int) :: i_cluster_size_order(NumIMAGERClusters)
integer(kind=b2o_int) :: ios
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: satinst
integer(kind=b2o_int) :: I__number_of_channels
integer(kind=b2o_int) :: I__channels(MaxChans)
real(kind=b2o_double) :: Wavenumber
real(kind=b2o_double) :: Planck_Coeffs_1(MaxChans)
real(kind=b2o_double) :: Planck_Coeffs_2(MaxChans)
real(kind=b2o_double) :: Radiance
real(kind=b2o_double) :: scaled_radiance, scaled_mean_radiance, scaled_sd_radiance
real(kind=b2o_double) :: scale_factor
real(kind=b2o_double) :: sumsq
real(kind=b2o_double) :: max_cluster
real(kind=b2o_double) :: r_dummy

integer(kind=b2o_int), dimension(2), parameter :: descriptors = (/005042, 014046/)

NAMELIST /CHANNELS2LOAD/ I__number_of_channels, I__channels

integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int) :: n_levels
integer(kind=b2o_int) :: channel

character(len=8) :: s_channel
character(len=8) :: s_satinst
character(len=16) :: statid
LOGICAL :: found, found_imager
LOGICAL :: read_channels = .true.

real(kind=b2o_double) :: ZHOOK_HANDLE

SAVE I__channels, I__number_of_channels, read_channels

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_iasi',0,zhook_handle)

! READ in namelist of channels to load

if (read_channels) then

  ! DEFAULT VALUES
  I__number_of_channels = MaxChans
  DO IChan = 1, I__number_of_channels
     I__channels(IChan) = IChan
  END DO

  open(unit=88,file='iasichannels',status='old')
  read(88,NML=CHANNELS2LOAD,IOSTAT=ios)
  if (ios /= 0) THEN
       call b2o_log(handle%context, B2O_ERROR, "Cannot read iasichans namelist file")
       call b2o_exit(2)
  end if
  close(88)

  read_channels=.false.
end if

! Calculate constants required for radiance to BT conversion.

DO IChan = 1,MaxChans 
   Wavenumber = 645._JPRB + 0.25_JPRB*(IChan-1)
   Planck_Coeffs_1(IChan) = plcon1 * Wavenumber**3
   Planck_Coeffs_2(IChan) = plcon2 * Wavenumber
END DO

IMAGER_Wavenumber(:,:) = 0.0_JPRB

IMAGER_Wavenumber(4,1) = 2687.0_JPRB   ! For Metop-A
IMAGER_Wavenumber(5,1) = 927.2_JPRB
IMAGER_Wavenumber(6,1) = 837.7_JPRB

IMAGER_Wavenumber(4,2) = 2661.5_JPRB   ! For Metop-B
IMAGER_Wavenumber(5,2) = 931.3_JPRB
IMAGER_Wavenumber(6,2) = 837.9_JPRB

satinst = b2o_get_int(handle, 002019)

select case (satinst)
case (221) ! IASI
    n_levels=I__number_of_channels
    if (n_levels > MaxChans) then
        call b2o_log(handle, B2O_WARNING, &
            & "The IASI data contain more than MaxChans channels")
        status = B2O_SKIP_MESSAGE
        if (lhook) call dr_hook('b2o_convert_iasi',1,zhook_handle)
        return
    end if
case default
    write(s_satinst, "(i4.4)") satinst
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

  iplatform=1
  if (b2o_is_present(handle, 001007)) then
    satid = b2o_get_int(handle, 001007)
    write(statid,'(i8)') satid
    IF (satid==3) THEN
      iplatform=2
    end if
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
  hdr(iobs,i_numlev) = n_levels
  hdr(iobs,i_sensor) = 16

  size_of_csf = 0
  Channel_Scaling_Loop: do iy=1,Max_size_of_csf
     if (b2o_is_missing(handle, 025140)) EXIT Channel_Scaling_Loop
     start_channel(iy) = b2o_get_int(handle, 025140, rank=iy)
     end_channel(iy) = b2o_get_int(handle, 025141, rank=iy)
     channel_scale_factor(iy) = b2o_get_int(handle, 025142, rank=iy)
     if (start_channel(iy) > MaxChans) exit Channel_Scaling_Loop
     size_of_csf = size_of_csf + 1
  end do Channel_Scaling_Loop

  ChannelLoop: do k=1,MaxChans

    if (.not.b2o_is_present(handle, 014046, rank=k)) exit ChannelLoop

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

!      Scaled iasi radiance
!      --------------------

    jobs = jobs + 1

    body(jobs,j_varno) = g_rawbt ! Changed to BT as we are converting
    body(jobs,j_vertco_type) = g_cha_number
    body(jobs,j_press) = channel
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = -nvind

    do iy=1,size_of_csf
       if (channel /= ODB_MISSING_INT) then
       if (channel >= start_channel(iy) .AND. &
            channel <= end_channel(iy)) then
          scaled_radiance = b2o_get_real(handle, 014046, rank=k)
          if (scaled_radiance /= ODB_MISSING_REAL .AND. scaled_radiance > 0_JPRB) then
             Radiance = scaled_radiance / 10_JPRB**(channel_scale_factor(iy))
             body(jobs,j_obsvalue) = Planck_Coeffs_2(channel) / &
                  (LOG(Planck_Coeffs_1(channel)/Radiance + 1._JPRB))
          end if
          exit
       end if
       end if
    end do

 ENDDO ChannelLoop

found_imager = (b2o_get_int(handle, 002019, rank=2) == 591)

collocated_imager_info(iobs,idx_collocated_imager_info%l_provider_qc) = b2o_get_real(handle, 033060)

if (found_imager) then

   cluster_fraction(:) = 0.0_JPRB
   max_cluster = 0
 
   ClusterLoop: do k=1,NumIMAGERClusters
    
      cluster_fraction(k) = b2o_get_int(handle, 025085, rank=k)

      if (cluster_fraction(k) > max_cluster) then
        imax_cluster = k 
        max_cluster=cluster_fraction(k)
      end if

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

      ! Count only non-zero-sized clusters. Those with zero size are
      ! outside the FOV.

      num_clusters = COUNT(cluster_fraction(:) > eps)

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

! Conversion from radiances to brightness temperatures

      do ichan=4,NumIMAGERChans

        if (total_imager_mean(ichan)>eps .and. total_imager_mean(ichan)<1.e10_JPRB) then
          total_imager_mean_bt(ichan) = plcon2*IMAGER_Wavenumber(ichan,iplatform) / &
&           LOG(1.0_JPRB + (1.0e5_JPRB*plcon1*IMAGER_Wavenumber(ichan,iplatform)**3/total_imager_mean(ichan)))
          total_imager_stddev_bt(ichan) = total_imager_stddev(ichan) * &
&          ( 1.0e5_JPRB*plcon1 * plcon2 * IMAGER_Wavenumber(ichan,iplatform)**4 / &
&          ( total_imager_mean(ichan) * &
&           (total_imager_mean(ichan)+1.0e5_JPRB*plcon1*IMAGER_Wavenumber(ichan,iplatform)**3) * &
&          ( LOG ( 1.0_JPRB + 1.0e5_JPRB*plcon1*IMAGER_Wavenumber(ichan,iplatform)**3 / &
&            total_imager_mean(ichan)))**2))
        else
          total_imager_mean_bt(ichan) = rvind
          total_imager_stddev_bt(ichan) = rvind
        end if

        do ii=1,NumIMAGERClusters

          if (imager_mean(ichan,ii)>eps .and. imager_mean(ichan,ii)<1.0e10_JPRB) then
            imager_mean_bt(ichan,ii) = plcon2*IMAGER_Wavenumber(ichan,iplatform) / &
&             LOG(1.0_JPRB + (1.0e5_JPRB*plcon1*IMAGER_Wavenumber(ichan,iplatform)**3/imager_mean(ichan,ii)))
            imager_stddev_bt(ichan,ii) = imager_stddev(ichan,ii) * &
&            ( 1.0e5_JPRB*plcon1 * plcon2 * IMAGER_Wavenumber(ichan,iplatform)**4 / &
&            ( imager_mean(ichan,ii) * &
&             (imager_mean(ichan,ii)+1.0e5_JPRB*plcon1*IMAGER_Wavenumber(ichan,iplatform)**3) * &
&            ( LOG ( 1.0_JPRB + 1.0e5_JPRB*plcon1*IMAGER_Wavenumber(ichan,iplatform)**3 / &
&              imager_mean(ichan,ii)))**2))
          else
            imager_mean_bt(ichan,ii) = rvind
            imager_stddev_bt(ichan,ii) = rvind
          end if

        enddo

      enddo

      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_num_clusters) = num_clusters
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_max_cluster) = MAXVAL(cluster_fraction(:))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_mean_vis) = total_imager_mean(1)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_stddev_vis) = total_imager_stddev(1)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_mean_ir) = total_imager_mean_bt(5)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_stddev_ir) = total_imager_stddev_bt(5)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_stddev_ir2) = total_imager_stddev_bt(6)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_warmest_cluster_ir) = &
           & MAXVAL(imager_mean_bt(5,:),MASK=(imager_mean(5,:) < 1.e10_JPRB))
      if (collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_warmest_cluster_ir) > 1.e10_JPRB) then
        collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_warmest_cluster_ir) = rvind
      end if
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_coldest_cluster_ir) = &
           & MINVAL(imager_mean_bt(5,:),MASK=((imager_mean(5,:) < 1.e10_JPRB) &
           & .AND. (imager_mean(5,:) > 0.0_JPRB)))
      if (collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_coldest_cluster_ir) > 1.e10_JPRB) then
        collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_coldest_cluster_ir) = rvind
      end if
      if (imager_mean(5,imax_cluster) > 1.e10_JPRB) then
         collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_largest_cluster_ir) = rvind
      else
         collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_largest_cluster_ir) = &
              imager_mean_bt(5,imax_cluster)
      end if

! Sorting according to descending fractional coverage

      do k=1,NumIMAGERClusters
        i_cluster_size_order(k) = k
      enddo

      do k=1,NumIMAGERClusters-1
        do j=k+1,NumIMAGERClusters
          if (cluster_fraction(j)>cluster_fraction(k)) then
            r_dummy=cluster_fraction(j)
            cluster_fraction(j) = cluster_fraction(k)
            cluster_fraction(k) = r_dummy
            ii=i_cluster_size_order(j)
            i_cluster_size_order(j) = i_cluster_size_order(k)
            i_cluster_size_order(k) = ii
          end if
        enddo
      enddo

      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl1) = &
&       imager_mean_bt(5,i_cluster_size_order(1))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl2) = &
&       imager_mean_bt(5,i_cluster_size_order(2))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl3) = &
&       imager_mean_bt(5,i_cluster_size_order(3))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl4) = &
&       imager_mean_bt(5,i_cluster_size_order(4))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl5) = &
&       imager_mean_bt(5,i_cluster_size_order(5))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl6) = &
&       imager_mean_bt(5,i_cluster_size_order(6))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir1_cl7) = &
&       imager_mean_bt(5,i_cluster_size_order(7))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl1) = &
&       imager_mean_bt(6,i_cluster_size_order(1))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl2) = &
&       imager_mean_bt(6,i_cluster_size_order(2))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl3) = &
&       imager_mean_bt(6,i_cluster_size_order(3))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl4) = &
&       imager_mean_bt(6,i_cluster_size_order(4))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl5) = &
&       imager_mean_bt(6,i_cluster_size_order(5))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl6) = &
&       imager_mean_bt(6,i_cluster_size_order(6))
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_m_ir2_cl7) = &
&       imager_mean_bt(6,i_cluster_size_order(7))

      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl1) = &
&       cluster_fraction(1)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl2) = &
&       cluster_fraction(2)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl3) = &
&       cluster_fraction(3)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl4) = &
&       cluster_fraction(4)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl5) = &
&       cluster_fraction(5)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl6) = &
&       cluster_fraction(6)
      collocated_imager_info(iobs,idx_collocated_imager_info%l_avhrr_frac_cl7) = &
&       cluster_fraction(7)

   END IF

end if

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = satinst
  sat(iobs,k_zenith) = b2o_get_real(handle, 007024)
  sat(iobs,k_azimuth) = b2o_get_real(handle, 005021)
  sat(iobs,k_solar_zenith) = b2o_get_real(handle, 007025)
  sat(iobs,k_solar_azimuth) = b2o_get_real(handle, 005022)

  rad(iobs,idx_rad%r_scanline) = b2o_get_real(handle, 005041)
  rad(iobs,idx_rad%r_scanpos) = b2o_get_real(handle, 005043)
  rad(iobs,idx_rad%r_orbit) = nvind
  rad(iobs,idx_rad%r_typesurf) = nvind
  rad(iobs,idx_rad%r_cldcover) = -nvind

end do subset_loop

if (lhook) call dr_hook('b2o_convert_iasi',1,zhook_handle)

end subroutine b2o_convert_iasi
