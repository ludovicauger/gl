      SUBROUTINE read_knmi(noelevs,wrkdir,polar_dat,quant)
      
!     This routine reads a KNMI hdf5 radar image (radar.h5) from the working
!     directory (wrkdir) and writes the results to a file (polar_dat) that 
!     CONRAD is able to process. The number of elevations is noelevs (not larger
!     than 13) and the variable quant is either 'vrad' (radial velocities) or 
!     'dbzh' (reflectivities). The radar data are either from De Bilt (06260) or
!     Den Helder (06234). The lowest scan is not processed, partly due to
!     problems in reading the gain and offset values. All scans have 360 angular
!     bins but the number of radial bins varies. For the purpose of reading by
!     CONRAD the number of radial bins is fixed by the largest value in the
!     radar image (at the time of writing this is 340) and zeros are substituted
!     for vacant values. Apart from the subroutine read_knmi, this file contains
!     the subroutines convert_datetime and read_gain_offset, both contributed by
!     Siebren de Haan (KNMI), and the routine check_output and gnuplot_output. 
!     In the present version the calls to the latter two routines are commented 
!     out. The routine does not need libraries other than the ones included in
!     the CONRAD software.  
!        
!     The routine is written by Wim Verkley (KNMI, De Bilt, The Netherlands).
!
!     Version 05 April 2012
      
      USE datetime_conversion,ONLY:epochSecsToDatetime,datetimeToEpochSecs
      USE conrad_types
      IMPLICIT NONE
      
      INTEGER                     :: kki,iwi,jwi,kwi,nwi,mwi
      INTEGER                     :: dim=1
      INTEGER                     :: noelevs
      INTEGER                     :: startyear
      INTEGER                     :: startmonth
      INTEGER                     :: startday
      INTEGER                     :: starthour
      INTEGER                     :: startminute
      INTEGER                     :: startsecond
      INTEGER                     :: stopyear
      INTEGER                     :: stopmonth
      INTEGER                     :: stopday
      INTEGER                     :: stophour
      INTEGER                     :: stopminute
      INTEGER                     :: stopsecond
      INTEGER(KIND=KindOfInt)     :: iden_of_wmo
      INTEGER(KIND=KindOfInt)     :: numb_of_slices
      INTEGER(KIND=kindOfInt)     :: valu_of_nofbins(14)
      INTEGER(KIND=kindOfInt)     :: valu_of_nofbins_m
      INTEGER(KIND=kindOfInt)     :: valu_of_nofrays
      INTEGER(KIND=kindOfInt)     :: valu_of_pixobsmin=1
      INTEGER(KIND=kindOfInt)     :: valu_of_pixobsmax=254
      INTEGER(KIND=KindOfByteInt) :: valu_of_isnodata          = CUNSET
      INTEGER(KIND=KindOfByteInt) :: valu_of_isblocked         = CUNSET
      INTEGER(KIND=kindOfInt)     :: valu_of_blockpercent      = imiss !<[0.100]
      INTEGER(KIND=KindOfByteInt) :: valu_of_isseaclutter      = CUNSET
      INTEGER(KIND=KindOfByteInt) :: valu_of_isgroundclutter   = CUNSET
      INTEGER(KIND=KindOfByteInt) :: valu_of_isotherclutter    = CUNSET
      INTEGER(KIND=kindOfInt)     :: valu_of_clutterprobability= imiss !<[0.100]
      INTEGER(KIND=KindOfByteInt) :: valu_of_isdrizzle         = CUNSET
      INTEGER(KIND=KindOfByteInt) :: valu_of_israin            = CUNSET
      INTEGER(KIND=KindOfByteInt) :: valu_of_islargedrops      = CUNSET
      INTEGER(KIND=KindOfByteInt) :: valu_of_israinhail        = CUNSET
      INTEGER(KIND=KindOfByteInt) :: valu_of_issleet           = CUNSET
      INTEGER(KIND=KindOfByteInt) :: valu_of_ishail            = CUNSET
      INTEGER(KIND=KindOfByteInt) :: valu_of_isdrysnow         = CUNSET
      INTEGER(KIND=KindOfByteInt) :: valu_of_isslush           = CUNSET
      INTEGER(KIND=KindOfByteInt) :: valu_of_iscrystals        = CUNSET
      INTEGER(KIND=kindofLong)    :: prodstartepoch
      INTEGER(KIND=kindofLong)    :: prodstopepoch
      INTEGER(KIND=kindofLong)    :: scanstartepoch
      INTEGER(KIND=kindofLong)    :: scanstopepoch
      INTEGER(KIND=KindOfByteInt) :: valu_of_dopplermode=1
      INTEGER,ALLOCATABLE         :: tmpdata(:,:)
      INTEGER,ALLOCATABLE         :: tmqdata(:,:)
      REAL                        :: angl_of_elev
      REAL                        :: valu_of_gain
      REAL                        :: valu_of_offset
      REAL                        :: valu_of_radarconstant
      REAL                        :: valu_of_azimuthspeed
      REAL                        :: valu_of_rangestep
      REAL                        :: valu_of_anglestep
      REAL(KIND=kindOfReal)       :: heig_of_antenna
      REAL(KIND=kindOfReal)       :: lati_of_radar
      REAL(KIND=kindOfReal)       :: long_of_radar
      REAL(KIND=kindOfReal)       :: alti_of_radar
      REAL(KIND=kindOfReal)       :: valu_of_meanfrequency=5.35
      REAL(KIND=kindOfReal)       :: valu_of_beamwidth=1.0
      REAL(KIND=kindOfReal)       :: valu_of_zra=200.0
      REAL(KIND=kindOfReal)       :: valu_of_zrb=  1.6
      REAL(KIND=kindOfReal)       :: valu_of_stoprange=0.0
      REAL(KIND=kindOfReal)       :: valu_of_radarsensibility=0.0
      CHARACTER(LEN=200)          :: wrkdir  
      CHARACTER(LEN=255)          :: name_of_file=''
      CHARACTER(LEN=charLen)      :: name_of_site=''
      CHARACTER(LEN=charLen)      :: name_of_system='Gematronik'
      CHARACTER(LEN=charLen)      :: name_of_software='Rainbow'
      CHARACTER(LEN=charLen)      :: type_of_file='hdf5'
      CHARACTER(LEN=charLen)      :: type_of_data_vr='vr'
      CHARACTER(LEN=charLen)      :: type_of_data_zh='dbz'
      CHARACTER(LEN=24)           :: prod_datetime_start=''
      CHARACTER(LEN=24)           :: prod_datetime_end=''
      CHARACTER(LEN=24)           :: scan_datetime_start=''
      CHARACTER(LEN=22)           :: cali_v_formulas=''
      CHARACTER(LEN=22)           :: cali_z_formulas=''
      CHARACTER(LEN=18)           :: scan_calibration(14)=''
      CHARACTER(LEN=6)            :: scan(14)=''
      CHARACTER(LEN=4)            :: quant
      TYPE(conrad_polar_meta)     :: polar_dat
      
      numb_of_slices=noelevs
      
      scan(1) ='scan1'  ; scan_calibration(1)  ='scan1/calibration'
      scan(2) ='scan2'  ; scan_calibration(2)  ='scan2/calibration'
      scan(3) ='scan3'  ; scan_calibration(3)  ='scan3/calibration'
      scan(4) ='scan4'  ; scan_calibration(4)  ='scan4/calibration'
      scan(5) ='scan5'  ; scan_calibration(5)  ='scan5/calibration'
      scan(6) ='scan6'  ; scan_calibration(6)  ='scan6/calibration'
      scan(7) ='scan7'  ; scan_calibration(7)  ='scan7/calibration'
      scan(8) ='scan8'  ; scan_calibration(8)  ='scan8/calibration'
      scan(9) ='scan9'  ; scan_calibration(9)  ='scan9/calibration'
      scan(10)='scan10' ; scan_calibration(10) ='scan10/calibration'
      scan(11)='scan11' ; scan_calibration(11) ='scan11/calibration'
      scan(12)='scan12' ; scan_calibration(12) ='scan12/calibration'
      scan(13)='scan13' ; scan_calibration(13) ='scan13/calibration'
      scan(14)='scan14' ; scan_calibration(14) ='scan14/calibration'
      
!     Radar general 

      name_of_file=trim(wrkdir)//'/radar.h5'
		   
      CALL read_hdf5_attribute_str(name_of_file,&
      "radar1","radar_name",dim,name_of_site)
      CALL read_hdf5_attribute_str (name_of_file,&
      "overview","product_datetime_start",dim,prod_datetime_start)
      CALL read_hdf5_attribute_str (name_of_file,&
      "overview","product_datetime_end",dim,prod_datetime_end)

!     Convert time to epochs

      CALL convert_datetime(prod_datetime_start,startyear,startmonth,startday,&
                           starthour,startminute,startsecond)
      CALL convert_datetime(prod_datetime_end,stopyear,stopmonth,stopday,&
                            stophour,stopminute,stopsecond)
			    
      prodstartepoch=datetimeToEpochSecs(startyear,startmonth,startday,&
                                         starthour,startminute,startsecond)
      prodstopepoch =datetimeToEpochSecs(stopyear,stopmonth,stopday,&
                                         stophour,stopminute,stopsecond)
!     checking other parameters	
      				 
      IF (name_of_site(1:7) ==     "De_Bilt") iden_of_wmo=06260
      IF (name_of_site(1:10) == "Den_Helder") iden_of_wmo=06234
      
      SELECT CASE (iden_of_wmo)
      CASE(06260) ! This is De Bilt
      lati_of_radar    =52.10168
      long_of_radar    = 5.17834
      alti_of_radar    =44.1
      heig_of_antenna  =0.0
      CASE(06234) ! This is Den Helder
      lati_of_radar    =52.95334
      long_of_radar    = 4.79997
      alti_of_radar    =51.5
      heig_of_antenna  =0.0
      CASE DEFAULT
      WRITE(*,101)
  101 FORMAT('This is not a valid wmo identifier')    
      END SELECT
       
!     Filling in the conrad data file

      polar_dat%file_type=type_of_file
      polar_dat%file_epoch=0
      polar_dat%product_epoch=prodstartepoch
      
      polar_dat%radarinfo%sitename=name_of_site
      polar_dat%radarinfo%wmoid=iden_of_wmo
      polar_dat%radarinfo%base_alt=alti_of_radar
      polar_dat%radarinfo%antenna_height=heig_of_antenna
      polar_dat%radarinfo%radar_system=name_of_system
      polar_dat%radarinfo%radar_software=name_of_software
      polar_dat%radarinfo%radar_lat_sphere=lati_of_radar
      polar_dat%radarinfo%radar_lon_sphere=long_of_radar
      polar_dat%radarinfo%radar_lat_wgs84=lati_of_radar
      polar_dat%radarinfo%radar_lon_wgs84=long_of_radar
      
      polar_dat%polar%scan_start_epoch=prodstartepoch
      polar_dat%polar%scan_end_epoch=prodstopepoch
      polar_dat%polar%n_of_slices=numb_of_slices
      
      SELECT CASE (quant)
      CASE('vrad') ! Radial velocities

!     In the following block it it checked which of the scans has the largest
!     amount of bins. This amount is denoted by valu_of_nofbins_m.      
      
      nwi=2
      mwi=nwi-1
      
      CALL read_hdf5_attribute_int(name_of_file,&
      scan(nwi),"scan_number_range",dim,valu_of_nofbins_m)
      
      DO nwi=2,numb_of_slices+1
      mwi=nwi-1
      
      CALL read_hdf5_attribute_int(name_of_file,&
      scan(nwi),"scan_number_range",dim,valu_of_nofbins(mwi))
      
      IF (valu_of_nofbins(mwi) > valu_of_nofbins_m) THEN
      valu_of_nofbins_m=valu_of_nofbins(mwi)
      END IF
      
      ENDDO
      
!     End of the block      
      
      DO nwi=2,numb_of_slices+1
      mwi=nwi-1

      CALL read_hdf5_attribute_str(name_of_file,&
      scan(nwi),"scan_datetime",dim,scan_datetime_start)
      CALL read_hdf5_attribute_real(name_of_file,&
      scan(nwi),"scan_antenna_velocity",dim,valu_of_azimuthspeed)
      CALL read_hdf5_attribute_real(name_of_file,&
      scan(nwi),"scan_elevation",dim,angl_of_elev)
      CALL read_hdf5_attribute_str(name_of_file,&
      scan_calibration(nwi),"calibration_V_formulas",dim,cali_v_formulas)
      CALL read_hdf5_attribute_int(name_of_file,&
      scan(nwi),"scan_number_range",dim,valu_of_nofbins(mwi))
      CALL read_hdf5_attribute_int(name_of_file,&
      scan(nwi),"scan_number_azim",dim,valu_of_nofrays)
      CALL read_hdf5_attribute_real(name_of_file,&
      scan(nwi),"scan_range_bin",dim,valu_of_rangestep)
      CALL read_hdf5_attribute_real(name_of_file,&
      scan(nwi),"scan_azim_bin",dim,valu_of_anglestep)
      CALL read_hdf5_attribute_real(name_of_file,&
      scan(nwi),"scan_radar_constant",dim,valu_of_radarconstant)
      
      CALL convert_datetime(scan_datetime_start,startyear,startmonth,startday,&
                           starthour,startminute,startsecond)
			   
      scanstartepoch=datetimeToEpochSecs(startyear,startmonth,startday,&
                                         starthour,startminute,startsecond)
      scanstopepoch=scanstartepoch+INT((360.0/valu_of_azimuthspeed))
      
      call read_gain_offset(cali_v_formulas,valu_of_offset,valu_of_gain)     

      polar_dat%polar%slices(mwi)%datatype=type_of_data_vr
      polar_dat%polar%slices(mwi)%elevation_angle=angl_of_elev
      polar_dat%polar%slices(mwi)%start_epoch=scanstartepoch
      polar_dat%polar%slices(mwi)%end_epoch=scanstopepoch
      polar_dat%polar%slices(mwi)%alpha=valu_of_gain
      polar_dat%polar%slices(mwi)%beta=valu_of_offset
      polar_dat%polar%slices(mwi)%radar_sensibility=valu_of_radarsensibility
      polar_dat%polar%slices(mwi)%radar_constant=valu_of_radarconstant
      polar_dat%polar%slices(mwi)%azimuth_speed=valu_of_azimuthspeed
      polar_dat%polar%slices(mwi)%is_doppler_mode=valu_of_dopplermode
      polar_dat%polar%slices(mwi)%mean_freq=valu_of_meanfrequency
      polar_dat%polar%slices(mwi)%beamwidth=valu_of_beamwidth
      polar_dat%polar%slices(mwi)%zr_a=valu_of_zra
      polar_dat%polar%slices(mwi)%zr_b=valu_of_zrb
      polar_dat%polar%slices(mwi)%stoprange=valu_of_stoprange
      polar_dat%polar%slices(mwi)%n_of_bins=valu_of_nofbins_m
      polar_dat%polar%slices(mwi)%n_of_rays=valu_of_nofrays
      polar_dat%polar%slices(mwi)%rangestep=1000.0*valu_of_rangestep
      polar_dat%polar%slices(mwi)%anglestep=1000.0*valu_of_anglestep
      polar_dat%polar%slices(mwi)%buffer_size=valu_of_nofbins_m*valu_of_nofrays
      polar_dat%polar%slices(mwi)%flags_size=valu_of_nofbins_m*valu_of_nofrays
      polar_dat%polar%slices(mwi)%pix_obs_min=valu_of_pixobsmin
      polar_dat%polar%slices(mwi)%pix_obs_max=valu_of_pixobsmax
      
      ALLOCATE(polar_dat%polar%slices(mwi)&
             &%flags(valu_of_nofbins_m*valu_of_nofrays))
      
      DO kwi=1,valu_of_nofbins_m*valu_of_nofrays
      polar_dat%polar%slices(mwi)%flags(kwi)%is_nodata=&
      valu_of_isnodata
      polar_dat%polar%slices(mwi)%flags(kwi)%is_blocked=&
      valu_of_isblocked
      polar_dat%polar%slices(mwi)%flags(kwi)%block_percent=&
      valu_of_blockpercent
      polar_dat%polar%slices(mwi)%flags(kwi)%is_seaclutter=&
      valu_of_isseaclutter
      polar_dat%polar%slices(mwi)%flags(kwi)%is_groundclutter=&
      valu_of_isgroundclutter
      polar_dat%polar%slices(mwi)%flags(kwi)%is_otherclutter=&
      valu_of_isotherclutter
      polar_dat%polar%slices(mwi)%flags(kwi)%clutter_probability=&
      valu_of_clutterprobability
      polar_dat%polar%slices(mwi)%flags(kwi)%is_drizzle=&
      valu_of_isdrizzle
      polar_dat%polar%slices(mwi)%flags(kwi)%is_rain=&
      valu_of_israin
      polar_dat%polar%slices(mwi)%flags(kwi)%is_largedrops=&
      valu_of_islargedrops
      polar_dat%polar%slices(mwi)%flags(kwi)%is_rainhail=&
      valu_of_israinhail
      polar_dat%polar%slices(mwi)%flags(kwi)%is_sleet=&
      valu_of_issleet
      polar_dat%polar%slices(mwi)%flags(kwi)%is_hail=&
      valu_of_ishail
      polar_dat%polar%slices(mwi)%flags(kwi)%is_drysnow=&
      valu_of_isdrysnow
      polar_dat%polar%slices(mwi)%flags(kwi)%is_slush=&
      valu_of_isslush
      polar_dat%polar%slices(mwi)%flags(kwi)%is_crystals=&
      valu_of_iscrystals
      ENDDO
      
      ALLOCATE(polar_dat%polar%slices(mwi)&
             &%buffer(valu_of_nofbins_m*valu_of_nofrays))
      
      IF (ALLOCATED(tmqdata)) DEALLOCATE(tmqdata)
      ALLOCATE(tmqdata(valu_of_nofbins_m,valu_of_nofrays))
      IF (ALLOCATED(tmpdata)) DEALLOCATE(tmpdata)
      ALLOCATE(tmpdata(valu_of_nofbins(mwi),valu_of_nofrays))
      
      CALL read_hdf5_2d_integer(name_of_file,&
      scan(nwi),"scan_V_data",valu_of_nofbins(mwi),valu_of_nofrays,tmpdata)      
      
      DO jwi=1,valu_of_nofrays
      DO iwi=1,valu_of_nofbins_m
      tmqdata(iwi,jwi)=0
      ENDDO 
      ENDDO
      DO jwi=1,valu_of_nofrays
      DO iwi=1,valu_of_nofbins(mwi)
      tmqdata(iwi,jwi)=tmpdata(iwi,jwi)
      ENDDO 
      ENDDO
      
      kki=0
      DO jwi=1,valu_of_nofrays
      DO iwi=1,valu_of_nofbins_m
      kki=kki+1
      polar_dat%polar%slices(mwi)%buffer(kki)=tmqdata(iwi,jwi)
      ENDDO 
      ENDDO
      
      ENDDO ! numb_of_slices
      
!     Checking the conrad data file

!     CALL   check_output(polar_dat)
!     CALL gnuplot_output(polar_dat)
      
      CASE('dbzh') ! Reflectivities
      
!     In the following block it it checked which of the scans has the largest
!     amount of bins. This amount is denoted by valu_of_nofbins_m.      
      
      nwi=2
      mwi=nwi-1
      
      CALL read_hdf5_attribute_int(name_of_file,&
      scan(nwi),"scan_number_range",dim,valu_of_nofbins_m)
      
      DO nwi=2,numb_of_slices+1
      mwi=nwi-1
      
      CALL read_hdf5_attribute_int(name_of_file,&
      scan(nwi),"scan_number_range",dim,valu_of_nofbins(mwi))
      
      IF (valu_of_nofbins(mwi) > valu_of_nofbins_m) THEN
      valu_of_nofbins_m=valu_of_nofbins(mwi)
      END IF
      
      ENDDO
      
!     End of the block   
      
      DO nwi=2,numb_of_slices+1
      mwi=nwi-1

      CALL read_hdf5_attribute_str(name_of_file,&
      scan(nwi),"scan_datetime",dim,scan_datetime_start)
      CALL read_hdf5_attribute_real(name_of_file,&
      scan(nwi),"scan_antenna_velocity",dim,valu_of_azimuthspeed)
      CALL read_hdf5_attribute_real(name_of_file,&
      scan(nwi),"scan_elevation",dim,angl_of_elev)
      CALL read_hdf5_attribute_str(name_of_file,&
      scan_calibration(nwi),"calibration_Z_formulas",dim,cali_z_formulas)
      CALL read_hdf5_attribute_int(name_of_file,&
      scan(nwi),"scan_number_range",dim,valu_of_nofbins(mwi))
      CALL read_hdf5_attribute_int(name_of_file,&
      scan(nwi),"scan_number_azim",dim,valu_of_nofrays)
      CALL read_hdf5_attribute_real(name_of_file,&
      scan(nwi),"scan_range_bin",dim,valu_of_rangestep)
      CALL read_hdf5_attribute_real(name_of_file,&
      scan(nwi),"scan_azim_bin",dim,valu_of_anglestep)
      CALL read_hdf5_attribute_real(name_of_file,&
      scan(nwi),"scan_radar_constant",dim,valu_of_radarconstant)
      
      CALL convert_datetime(scan_datetime_start,startyear,startmonth,startday,&
                           starthour,startminute,startsecond)
			   
      scanstartepoch=datetimeToEpochSecs(startyear,startmonth,startday,&
                                         starthour,startminute,startsecond)
      scanstopepoch=scanstartepoch+INT((360.0/valu_of_azimuthspeed))
      
      call read_gain_offset(cali_z_formulas,valu_of_offset,valu_of_gain)     

      polar_dat%polar%slices(mwi)%datatype=type_of_data_zh
      polar_dat%polar%slices(mwi)%elevation_angle=angl_of_elev
      polar_dat%polar%slices(mwi)%start_epoch=scanstartepoch
      polar_dat%polar%slices(mwi)%end_epoch=scanstopepoch
      polar_dat%polar%slices(mwi)%alpha=valu_of_gain
      polar_dat%polar%slices(mwi)%beta=valu_of_offset
      polar_dat%polar%slices(mwi)%radar_sensibility=valu_of_radarsensibility
      polar_dat%polar%slices(mwi)%radar_constant=valu_of_radarconstant
      polar_dat%polar%slices(mwi)%azimuth_speed=valu_of_azimuthspeed
      polar_dat%polar%slices(mwi)%is_doppler_mode=valu_of_dopplermode
      polar_dat%polar%slices(mwi)%mean_freq=valu_of_meanfrequency
      polar_dat%polar%slices(mwi)%beamwidth=valu_of_beamwidth
      polar_dat%polar%slices(mwi)%zr_a=valu_of_zra
      polar_dat%polar%slices(mwi)%zr_b=valu_of_zrb
      polar_dat%polar%slices(mwi)%stoprange=valu_of_stoprange
      polar_dat%polar%slices(mwi)%n_of_bins=valu_of_nofbins_m
      polar_dat%polar%slices(mwi)%n_of_rays=valu_of_nofrays
      polar_dat%polar%slices(mwi)%rangestep=1000.0*valu_of_rangestep
      polar_dat%polar%slices(mwi)%anglestep=1000.0*valu_of_anglestep
      polar_dat%polar%slices(mwi)%buffer_size=valu_of_nofbins_m*valu_of_nofrays
      polar_dat%polar%slices(mwi)%flags_size=valu_of_nofbins_m*valu_of_nofrays
      polar_dat%polar%slices(mwi)%pix_obs_min=valu_of_pixobsmin
      polar_dat%polar%slices(mwi)%pix_obs_max=valu_of_pixobsmax
      
      ALLOCATE(polar_dat%polar%slices(mwi)&
             &%flags(valu_of_nofbins_m*valu_of_nofrays))
      
      DO kwi=1,valu_of_nofbins_m*valu_of_nofrays
      polar_dat%polar%slices(mwi)%flags(kwi)%is_nodata=&
      valu_of_isnodata
      polar_dat%polar%slices(mwi)%flags(kwi)%is_blocked=&
      valu_of_isblocked
      polar_dat%polar%slices(mwi)%flags(kwi)%block_percent=&
      valu_of_blockpercent
      polar_dat%polar%slices(mwi)%flags(kwi)%is_seaclutter=&
      valu_of_isseaclutter
      polar_dat%polar%slices(mwi)%flags(kwi)%is_groundclutter=&
      valu_of_isgroundclutter
      polar_dat%polar%slices(mwi)%flags(kwi)%is_otherclutter=&
      valu_of_isotherclutter
      polar_dat%polar%slices(mwi)%flags(kwi)%clutter_probability=&
      valu_of_clutterprobability
      polar_dat%polar%slices(mwi)%flags(kwi)%is_drizzle=&
      valu_of_isdrizzle
      polar_dat%polar%slices(mwi)%flags(kwi)%is_rain=&
      valu_of_israin
      polar_dat%polar%slices(mwi)%flags(kwi)%is_largedrops=&
      valu_of_islargedrops
      polar_dat%polar%slices(mwi)%flags(kwi)%is_rainhail=&
      valu_of_israinhail
      polar_dat%polar%slices(mwi)%flags(kwi)%is_sleet=&
      valu_of_issleet
      polar_dat%polar%slices(mwi)%flags(kwi)%is_hail=&
      valu_of_ishail
      polar_dat%polar%slices(mwi)%flags(kwi)%is_drysnow=&
      valu_of_isdrysnow
      polar_dat%polar%slices(mwi)%flags(kwi)%is_slush=&
      valu_of_isslush
      polar_dat%polar%slices(mwi)%flags(kwi)%is_crystals=&
      valu_of_iscrystals
      ENDDO
      
      ALLOCATE(polar_dat%polar%slices(mwi)&
             &%buffer(valu_of_nofbins_m*valu_of_nofrays))
      
      IF (ALLOCATED(tmqdata)) DEALLOCATE(tmqdata)
      ALLOCATE(tmqdata(valu_of_nofbins_m,valu_of_nofrays))
      IF (ALLOCATED(tmpdata)) DEALLOCATE(tmpdata)
      ALLOCATE(tmpdata(valu_of_nofbins(mwi),valu_of_nofrays))
      
      CALL read_hdf5_2d_integer(name_of_file,&
      scan(nwi),"scan_Z_data",valu_of_nofbins(mwi),valu_of_nofrays,tmpdata)      
      
      DO jwi=1,valu_of_nofrays
      DO iwi=1,valu_of_nofbins_m
      tmqdata(iwi,jwi)=0
      ENDDO 
      ENDDO
      DO jwi=1,valu_of_nofrays
      DO iwi=1,valu_of_nofbins(mwi)
      tmqdata(iwi,jwi)=tmpdata(iwi,jwi)
      ENDDO 
      ENDDO
      
      kki=0
      DO jwi=1,valu_of_nofrays
      DO iwi=1,valu_of_nofbins_m
      kki=kki+1
      polar_dat%polar%slices(mwi)%buffer(kki)=tmqdata(iwi,jwi)
      ENDDO 
      ENDDO
      
      ENDDO ! numb_of_slices     
      
!     Checking the conrad data file

!     CALL   check_output(polar_dat)
!     CALL gnuplot_output(polar_dat)
      
      CASE DEFAULT
      WRITE(*,102)
  102 FORMAT('This is not a valid radar quantity')
      
      END SELECT
      
      END SUBROUTINE read_knmi
      
      SUBROUTINE convert_datetime(datetime,year,month,day,hour,minute,second)
      
!     This routine extracts from datetime, coded as a string in the KNMI 
!     hdf5 radar files, the year, month, day, hour, minute and second.

!     This routine is written by Siebren de Haan (KNMI, De Bilt,
!     The Netherlands)

!     Version 2011        
      
      IMPLICIT NONE
       
      CHARACTER(LEN=24) :: datetime
      INTEGER           :: year
      INTEGER           :: month
      INTEGER           :: day
      INTEGER           :: hour
      INTEGER           :: minute
      INTEGER           :: second
      CHARACTER(LEN=3)  :: month_character
      
      READ(datetime(1:2),201)   day
  201 FORMAT(I2)    
      READ(datetime(4:6),202)   month_character
  202 FORMAT(A3)
      READ(datetime(8:11),203)  year
  203 FORMAT(I4)
      READ(datetime(13:14),204) hour
  204 FORMAT(I2)
      READ(datetime(16:17),205) minute
  205 FORMAT(I2)
      READ(datetime(19:20),206) second
  206 FORMAT(I2)
  
      IF (month_character == "JAN") month= 1
      IF (month_character == "FEB") month= 2
      IF (month_character == "MAR") month= 3
      IF (month_character == "APR") month= 4
      IF (month_character == "MAY") month= 5
      IF (month_character == "JUN") month= 6
      IF (month_character == "JUL") month= 7
      IF (month_character == "AUG") month= 8
      IF (month_character == "SEP") month= 9
      IF (month_character == "OCT") month=10
      IF (month_character == "NOV") month=11
      IF (month_character == "DEC") month=12
  
      END SUBROUTINE convert_datetime
      
      SUBROUTINE read_gain_offset(calibrationf,offset,gain)

!     This routine extracts from calibrationf, coded as a string in the KNMI 
!     hdf5 radar files, the offset and gain. This routine does not (always) 
!     work for the first elevation.

!     This routine is written by Siebren de Haan (KNMI, De Bilt,
!     The Netherlands)

!     Version 2011     
      
      CHARACTER(LEN=22) :: calibrationf
      INTEGER           :: i
      REAL              :: offset,gain
      
!     find offset      
      
      i=1
      DO WHILE(calibrationf(i:i).NE.'+'.AND.i.LE.21)
      i=i+1
      ENDDO
      i=i+1
      j=i
      DO WHILE(calibrationf(i:i).NE.' '.AND.i.LE.21)
      i=i+1
      ENDDO
      READ(calibrationf(j:i-2),*) offset
  
!     find gain

      i=1
      DO WHILE(calibrationf(i:i).NE.'='.AND.i.LE.21)
      i=i+1
      ENDDO
      i=i+1
      j=i
      DO WHILE(calibrationf(i:i).NE.'*'.AND.i.LE.21)
      i=i+1
      ENDDO
      READ(calibrationf(j:i-1),*) gain
      
      END subroutine read_gain_offset
      
      SUBROUTINE check_output(data_file)
      
!     This routine prints out the contents (or parts thereof) of the CONRAD 
!     meta file. 

!     This routine is written by Wim Verkley (KNMI, De Bilt, The Netherlands)

!     Version February 2012      
      
      USE conrad_types
      IMPLICIT NONE
      
      INTEGER :: iw,nos,jw,kw
      TYPE(conrad_polar_meta) :: data_file
      
      WRITE(*,100)
      WRITE(*,101)
      WRITE(*,102)
      WRITE(*,103) data_file%file_type
      WRITE(*,104) data_file%file_epoch
      WRITE(*,105) data_file%product_epoch
      WRITE(*,100)
      WRITE(*,106)
      WRITE(*,107) data_file%radarinfo%sitename
      WRITE(*,108) data_file%radarinfo%wmoid
      WRITE(*,109) data_file%radarinfo%base_alt
      WRITE(*,110) data_file%radarinfo%antenna_height
      WRITE(*,111) data_file%radarinfo%radar_lat_sphere
      WRITE(*,112) data_file%radarinfo%radar_lon_sphere
      WRITE(*,161) data_file%radarinfo%radar_lat_wgs84
      WRITE(*,162) data_file%radarinfo%radar_lon_wgs84
      WRITE(*,113) data_file%radarinfo%radar_system
      WRITE(*,114) data_file%radarinfo%radar_software
      WRITE(*,100)
      WRITE(*,115)
      WRITE(*,116) data_file%polar%scan_start_epoch
      WRITE(*,117) data_file%polar%scan_end_epoch
      WRITE(*,118) data_file%polar%n_of_slices
      WRITE(*,100)
      nos=data_file%polar%n_of_slices
      DO iw=1,nos
      WRITE(*,119) iw
      WRITE(*,120) data_file%polar%slices(iw)%datatype
      WRITE(*,121) data_file%polar%slices(iw)%elevation_angle
      WRITE(*,122) data_file%polar%slices(iw)%start_epoch
      WRITE(*,123) data_file%polar%slices(iw)%end_epoch
      WRITE(*,124) data_file%polar%slices(iw)%alpha
      WRITE(*,125) data_file%polar%slices(iw)%beta
      WRITE(*,126) data_file%polar%slices(iw)%radar_sensibility
      WRITE(*,127) data_file%polar%slices(iw)%radar_constant
      WRITE(*,128) data_file%polar%slices(iw)%azimuth_speed
      WRITE(*,129) data_file%polar%slices(iw)%is_doppler_mode
      WRITE(*,130) data_file%polar%slices(iw)%mean_freq
      WRITE(*,131) data_file%polar%slices(iw)%beamwidth
      WRITE(*,132) data_file%polar%slices(iw)%zr_a
      WRITE(*,133) data_file%polar%slices(iw)%zr_b
      WRITE(*,134) data_file%polar%slices(iw)%stoprange
      WRITE(*,135) data_file%polar%slices(iw)%n_of_bins
      WRITE(*,136) data_file%polar%slices(iw)%n_of_rays
      WRITE(*,137) data_file%polar%slices(iw)%rangestep
      WRITE(*,138) data_file%polar%slices(iw)%anglestep
      WRITE(*,140) data_file%polar%slices(iw)%buffer_size
      WRITE(*,141) data_file%polar%slices(iw)%flags_size
      WRITE(*,142) data_file%polar%slices(iw)%pix_obs_min
      WRITE(*,143) data_file%polar%slices(iw)%pix_obs_max
      DO jw=1,5
      WRITE(*,139) jw,data_file%polar%slices(iw)%buffer(jw)
      ENDDO
      WRITE(*,100)
      DO kw=1,5
      WRITE(*,144) kw
      WRITE(*,145) data_file%polar%slices(iw)%flags(kw)%is_nodata
      WRITE(*,146) data_file%polar%slices(iw)%flags(kw)%is_blocked
      WRITE(*,147) data_file%polar%slices(iw)%flags(kw)%block_percent
      WRITE(*,148) data_file%polar%slices(iw)%flags(kw)%is_seaclutter
      WRITE(*,149) data_file%polar%slices(iw)%flags(kw)%is_groundclutter
      WRITE(*,150) data_file%polar%slices(iw)%flags(kw)%is_otherclutter
      WRITE(*,151) data_file%polar%slices(iw)%flags(kw)%clutter_probability
      WRITE(*,152) data_file%polar%slices(iw)%flags(kw)%is_drizzle
      WRITE(*,153) data_file%polar%slices(iw)%flags(kw)%is_rain
      WRITE(*,154) data_file%polar%slices(iw)%flags(kw)%is_largedrops
      WRITE(*,155) data_file%polar%slices(iw)%flags(kw)%is_rainhail
      WRITE(*,156) data_file%polar%slices(iw)%flags(kw)%is_sleet
      WRITE(*,157) data_file%polar%slices(iw)%flags(kw)%is_hail
      WRITE(*,158) data_file%polar%slices(iw)%flags(kw)%is_drysnow
      WRITE(*,159) data_file%polar%slices(iw)%flags(kw)%is_slush
      WRITE(*,160) data_file%polar%slices(iw)%flags(kw)%is_crystals
      WRITE(*,100) 
      ENDDO
      ENDDO
     !Format statements
  100 FORMAT()
  101 FORMAT(1X,'CONTENTS OF THE DATA FILE:',/)
  102 FORMAT(1X,'Contents of conrad_polar_meta:',/) 
  103 FORMAT(1X,'file_type:          ',A10) 
  104 FORMAT(1X,'file_epoch:         ',I10)
  105 FORMAT(1X,'product_epoch:      ',I10)
  106 FORMAT(1X,'Contents of conrad_radarinfo:',/)
  107 FORMAT(1X,'sitename:           ',A10)
  108 FORMAT(1X,'wmoid:              ',I10)
  109 FORMAT(1X,'base_alt:           ',E10.3)
  110 FORMAT(1X,'antenna_height:     ',E10.3)
  111 FORMAT(1X,'radar_lat_sphere:   ',E10.3)
  112 FORMAT(1X,'radar_lon_sphere:   ',E10.3)
  161 FORMAT(1X,'radar_lat_wgs84:    ',E10.3)
  162 FORMAT(1X,'radar_lon_wgs84:    ',E10.3)
  113 FORMAT(1X,'radar_system:       ',A10)
  114 FORMAT(1X,'radar_software:     ',A10)
  115 FORMAT(1X,'Contents of conrad_polar:',/)
  116 FORMAT(1X,'scan_start_epoch:   ',I10)
  117 FORMAT(1X,'scan_end_epoch:     ',I10)
  118 FORMAT(1X,'n_of_slices:        ',I10)
  119 FORMAT(1X,'Contents of conrad_polarslice ',I2,':',/)
  120 FORMAT(1X,'datatype:           ',A10)
  121 FORMAT(1X,'elevation_angle:    ',E10.3)
  122 FORMAT(1X,'start_epoch:        ',I10)
  123 FORMAT(1X,'end_epoch:          ',I10)
  124 FORMAT(1X,'alpha:              ',E10.3)
  125 FORMAT(1X,'beta:               ',E10.3)
  126 FORMAT(1X,'radar_sensibility:  ',E10.3)
  127 FORMAT(1X,'radar_constant:     ',E10.3)
  128 FORMAT(1X,'azimuth_speed:      ',E10.3)
  129 FORMAT(1X,'is_doppler_mode:    ',I10)
  130 FORMAT(1X,'mean_freq:          ',E10.3)
  131 FORMAT(1X,'beamwidth:          ',E10.3)
  132 FORMAT(1X,'zr_a:               ',E10.3)
  133 FORMAT(1X,'zr_b:               ',E10.3)
  134 FORMAT(1X,'stoprange:          ',E10.3)
  135 FORMAT(1X,'n_of_bins:          ',I10)
  136 FORMAT(1X,'n_of_rays:          ',I10)
  137 FORMAT(1X,'rangestep:          ',E10.3)
  138 FORMAT(1X,'anglestep:          ',E10.3)
  139 FORMAT(1X,'buffer(',I1,'):',10X, I10)
  140 FORMAT(1X,'buffer_size:        ',I10)
  141 FORMAT(1X,'flags_size:         ',I10)
  142 FORMAT(1X,'pix_obs_min:        ',I10)
  143 FORMAT(1X,'pix_obs_max:        ',I10)
  144 FORMAT(1X,'Contents of conrad_flags ',I5,':',/)
  145 FORMAT(1X,'is_nodata:          ',I10)
  146 FORMAT(1X,'is_blocked:         ',I10)
  147 FORMAT(1X,'block_percent:      ',I10)
  148 FORMAT(1X,'is_seaclutter:      ',I10)
  149 FORMAT(1X,'is_groundclutter:   ',I10)
  150 FORMAT(1X,'is_otherclutter:    ',I10)
  151 FORMAT(1X,'clutter_probability:',I10)
  152 FORMAT(1X,'is_drizzle:         ',I10)
  153 FORMAT(1X,'is_rain:            ',I10)
  154 FORMAT(1X,'is_largedrops:      ',I10)
  155 FORMAT(1X,'is_rainhail:        ',I10)
  156 FORMAT(1X,'is_sleet:           ',I10)
  157 FORMAT(1X,'is_hail:            ',I10)
  158 FORMAT(1X,'is_drysnow:         ',I10)
  159 FORMAT(1X,'is_slush:           ',I10)
  160 FORMAT(1X,'is_crystals:        ',I10)
  
      END SUBROUTINE check_output
      
      SUBROUTINE gnuplot_output(data_file)
      
!     This routine calculates plot files of the radar data in polar and 
!     cartesian format. These files can be visualized by gnuplot. 

!     This routine is written by Wim Verkley (KNMI, De Bilt, The Netherlands)

!     Version February 2012         
      
      USE conrad_types
      IMPLICIT NONE
      
      TYPE(conrad_polar_meta), INTENT(IN) :: data_file
      INTEGER(KIND=kindOfInt)             :: nsl,nbi,nra
      REAL                                :: vag,vao,bis,ras
      INTEGER                             :: isl,kki,iwi,jwi,chk
      REAL                                :: xdi,ydi,plo
      
      OPEN(UNIT=1,FILE='chk_pol.dat',STATUS='UNKNOWN')
      OPEN(UNIT=2,FILE='chk_car.dat',STATUS='UNKNOWN')
      
      nsl=data_file%polar%n_of_slices
      isl=9
      IF (isl > nsl) isl=nsl
      nbi=data_file%polar%slices(isl)%n_of_bins
      nra=data_file%polar%slices(isl)%n_of_rays
      vag=data_file%polar%slices(isl)%alpha
      vao=data_file%polar%slices(isl)%beta
      bis=data_file%polar%slices(isl)%rangestep*(1.0/1000.0)
      ras=data_file%polar%slices(isl)%anglestep*(1.0/1000.0)
      
      kki=0
      DO jwi=1,nra
      DO iwi=1,nbi
      kki=kki+1
      xdi=SIN((FLOAT(jwi-1)/180.0)*ras*3.141592654)*FLOAT(iwi-1)*bis
      ydi=COS((FLOAT(jwi-1)/180.0)*ras*3.141592654)*FLOAT(iwi-1)*bis
      chk=data_file%polar%slices(isl)%buffer(kki)
      IF ((chk==0).OR.(chk==255)) THEN
      plo=0.0
      ELSE
      plo=vag*FLOAT(chk)+vao
      END IF
      WRITE(1,101) iwi,jwi,plo
      WRITE(2,102) xdi,ydi,plo
  101 FORMAT(1X,I5,1X,I5,1X,E10.3)
  102 FORMAT(1X,E10.3,1X,E10.3,1X,E10.3)
      ENDDO ! nbi 
      WRITE(1,103)
      WRITE(2,103)
  103 FORMAT()
      ENDDO ! nra
 
      END SUBROUTINE gnuplot_output
      
      
