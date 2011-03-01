! Program for reading satellite feedback, extracting monitoring info into files
!-------------------------------------------------------------------------------

PROGRAM sat_monitor
!-------------------------------------------------------------------------------
!
! Description:
!   Program for the monitoring of satellite data. Data types currently 
!   implemented are radiances from NOAA, DMSP, GEOSTATIONARY satellites,
!   AMVs and Ozone (total columns and retrieve ozone layers).
!   Water Vapour (total columns and integrated layers), temperature.
!   AIRS radiances from the Aqua satellite.
!   Statistics are computed in the form of time series of area averages 
!   (over any rectangular area for different surface types/analysis and QC flags) 
!   (output to so-calld history files), time-latitude time series (longitude means)
!   in Hovemoeller files and time means on a geographoical grid (currently set to
!   1*1 degrees) called 'geo means files'.
!   Output format is netCDF, files are created prior to execution of this program
!   by sat_create_netcdf.
!   Data input may be from either feedback or ODB (ECMA).
!
! Author : Christina K"opken, Antje Dethof, Niels Bormann
!          stc@ecmwf.int, std@ecmwf.int, str@ecmwf.int
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20001026   Christina K"opken
!                       Antje Dethof
!            20010626   Niels Bormann:		Introduced "mode" switch, AMVs,nobs, "obs_data"
!						structure,user-defined pres_t/b for AMVs
!            20010712   Christina K"opken:	introduction of l_bcor_ext to use bias
!						correction not from FB but from external
!						source
!            20010903   Christina K"opken: 	introduction of option for selection of
!						quality control levels in sat_monitor (sat_qc)
!            20011108   Niels Bormann:		Altered time things, allowing more flexible control
!						of monitoring interval through lgeo_tslot & tslot_h.
!						Adjusted all reading & output routines accordingly.
!            20011214   Christina K"opken:	rename class to class_sat to avoid confusion
!            20020411   Christina K"opken:	introduce ssmi option
!            20020520   Niels Bormann:		New binary files from ODB for AMVs
!            20020710   Christina K"opken:	new cloud detection (satqc_hirs) for HIRS
!						and changes in satqc_csr for geos CSR (GOES)
!            20020704   Antje Dethof:		Included mode PWC and TEMP, to account for satellite
!						retrievals of integrated water vapour and temperature
!						from ENVISAT (GOMOS,MIPAS) and UARS (MLS)
!            20030205   Pauline Butterworth:	add more QC for SSM/I and increase maxsurf to 4.
!            20030224   Antje Dethof:		Included mode in ASCII file names          
!            20030331   Jonathan Smith:		Added AIRS 
!            20030613      "       "    	Skip set_lev_boundaries for AIRS 
!                          "       "    	Let tslot_h=12 for AIRS (restrain to T+3)
!                          "       "    	Use index i for AIRS geo & hov QC 
!            20030717      "       "    	move set_airs_channels call & remove prints
!            20040721   Gerald van der Grijn:	Added new mode EARS for data received via the
!						EUMETSAT ATOVS Retransmission Service
!            20040722	Gerald van der Grijn:	mode, expver, class_sat, file_in, c_sat_qc,
!						c_sat_qc_out LEN=80 --> LEN=120
!            20040729   Antje Dethof:		Added new mode 'o3knmi' for ozone retrievals produced
!                                               by KNMI.
!            20050131	Gerald van der Grijn    Added flag dimension in hov and geo netCDF files
!            200503     Gerald van der Grijn    Added new mode 'tcwv' for Total Column Water Vapour data
!            200504     Gerald van der Grijn    Added new mode 'dmsprainy' for rain affected microwave data
!            200508     Vanda Costa Bechtold    Added new mode 'o3msg' for total ozone from MSG
!            200604     Gerald van der Grijn    Added new mode 'gpsro' for GPS Radio Occultation data
!            200604     Niels Bormann           Added new modes 'amsre','tmi','ssmis'
!            200702     Gerald van der Grijn    Added new mode 'iasi'
!            200804     Mohamed DAHOUI          Added new modes 'tcwvamsre', 'tcwvtmi', 'tcwvssmis', 'rainyamsre',
!                                               'rainytmi' and 'rainyssmis'
!            200807     Mohamed DAHOUI          Added new mode 'meris'
!            200811     Mohamed DAHOUI          The declaration of sat_qc moved to mod_sat_common with use of pointers 
!                                               DMPS mode is now compatible with ODB and FB
!            200905     Mohamed DAHOUI          Add new modes associated to scatterometer data
!            200905     Mohamed DAHOUI          Add new mode for windsat data
!            200907     Mohamed DAHOUI          Add new mode for slmoist data
!            201001     Mohamed DAHOUI          Add new modes for iras, mwts, mwhs. As satmon is being replaced by OBSTAT, we decided to adapt existing 
!                                               routines (hsris ones) instead of writing new ones specific to the new modes.
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:    
!---------------

USE  mod_sat_monitor
USE  mod_sat_common

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

IMPLICIT NONE

! Local parameters:
!--------------
  INTEGER, PARAMETER  :: &
    maxsurf=4  ,&! maximal number of surface types for one single measurement
    maxarea=15 ,&! maximal number of bands/areas for history file output
!    maxflag=10+max_satqc ,&! maximal number of flag types for geo, hov and hist netCDF output
    max_alldata_flag=10    ! maximal number of flag types for count of all obs (no qc)

! 1. Steering parameters (namelist input)
!----------------------------------------
  INTEGER :: &
    satellite            ,&! satellite to treat
    sensor               ,&! instrument to treat
    codetype             ,&! subtype of data
    tslot_h              ,&! Length [h] of the monitoring interval
    begintime            ,&! Begin time of monitoring interval (yyyymmddhh, exclusive) 
    endtime              ,&! End time of monitoring interval (yyyymmddhh, inclusive)
    midtime              ,&! Mid time of monitoring interval (yyyymmddhh), shifted 
                          ! towards later time for odd interval hours
    nsurf                ,&! number of surface types to treat(1=all,2=land,3=sea,4=sea-ice)
    isel_surf(maxsurf)   ,&! list of surface types to treat
    nselect              ,&! number of channels/levels to treat
    isel_chan(maxchan)   ,&! list of channels/levels to treat
    narea                ,&! number of bands/areas to treat
    isel_area(maxarea)   ,&! list of bands/areas to treat
    nflaghist            ,&! number of flags to treat for history files
    isel_flaghist(maxflag),&! list of flags to treat for history files
                           ! 1=active, 2=all, 3=not active, 4=fg rej, 5=used,
                           ! 6=varqc rej, 7=blacklisted, 8=failed
                           ! 11=sat_qc1, 12=sat_qc2, 13=sat_qc2, 14=sat_qc4,15=sat_qc5
    nflaghov             ,&! number of flags to treat for hovmoeller files
    isel_flaghov(maxflag),&! list of flags to treat for hovmoeller files
    nflaggeo             ,&! number of flags to treat for geo files
    isel_flaggeo(maxflag)  !list of flags to treat for geo files

  LOGICAL         :: &
    l_inter      ,&! switch for interpolation of output to 'standard' pressure levels
    l_odb        ,&! switch ODB or not ODB
    l_history    ,&! switch for updating history file
    l_hov        ,&! switch for updating hovmoeller lat-time file
    l_geomean    ,&! switch for updating geo means file
    l_histo      ,&! switch for updating histogram file
    l_scatter    ,&! switch for updating scatterplot file
    lgeo_weekly  ,&! switch for updating weekly file of geographical means
    lgeo_monthly ,&! switch for updating monthly file of geographical means
    lgeo_tslot   ,&! switch for updating weekly/monthly file of geo means for each
                   !        hour of the day separately
    l_bcor_ext   ,&! switch to use external bias correction in monitoring
    l_allsky     ,&! switch to monitor all sky microwave observations
    lh_fg_dep    ,&! history file: output of first guess departues
    lh_an_dep    ,&! history file: output of analysis departues
    lgeo_obs     ,&! geo means file: output of mean observations
    lgeo_fg_dep  ,&! geo means file: output of mean first guess departures
    lgeo_an_dep  ,&! geo means file: output of mean analysis departures
    lgeo_bcor    ,&! geo means file: output of mean bias correstion
    lgeo_obs_rms ,&! geo means file: output of obs. rms
    lgeo_fg_rms  ,&! geo means file: output of first-guess dep. rms
    lgeo_an_rms  ,&! geo means file: output of analysis dep. rms
    lgeo_bcor_rms,&! geo means file: output of bias correction rms
    lhov_obs     ,&! hovmoeller time-lat file: output of observations
    lhov_fg_dep  ,&! hovmoeller time-lat file: output of first-guess dep.
    lhov_an_dep  ,&! hovmoeller time-lat file: output of analysis dep.
    lhov_bcor    ,&! hovmoeller time-lat file: output of bias correction
    lhov_obs_rms ,&! hovmoeller time-lat file: output of obs. rms
    lhov_fg_rms  ,&! hovmoeller time-lat file: output of first-guess dep. rms
    lhov_an_rms  ,&! hovmoeller time-lat file: output of analysis dep. rms
    lhov_bcor_rms  ! hovmoeller time-lat file: output of bias correction rms

  CHARACTER (LEN=120):: &
    mode                 ,&! Monitoring mode (one of 'noaa','ears','pacrars','o3','pwc','temp',
                           ! 'amv','geos','dmsp','airs','tcwv','tcwvamsre','tcwvtmi','tcwvssmis','dmsprainy','ssmis',
                           ! 'rainyamsre','rainytmi','rainyssmis','tmi','amsre','gpsro','iasi','meris','ssmi','windsat','slmoist')
    expver               ,&! experiment ID
    class_sat                ,&! experiment class_sat (e4,od,rd)
    file_in              ,&! fb input file or ECMA file
    c_sat_qc(maxflag)  ,&! comment string for QC done in sat-monitor
    c_sat_qc_out(maxchan)  ! comment string for QC level chosen for geo, hov

  REAL  ::&
    pres_t(maxchan) ,&!  Pressure at top of layer/level to monitor
    pres_b(maxchan)   !  Pressure at bottom of layer/level to monitor

  REAL, ALLOCATABLE ::   &
    lev_t(:)        ,&!  Pressure at top of layer/level to monitor (selected)
    lev_b(:)          !  Pressure at bottom of layer/level to monitor (selected)

  REAL  ::&
    lon_west(maxarea)  ,&! western longitude of area/band for history file output 
    lon_east(maxarea)  ,&! eastern longitude of area/band for history file output 
    lat_north(maxarea) ,&! northern latitude of area/band for history file output 
    lat_south(maxarea)   ! southern latitude of area/band for history file output 

! Namelists:
!-----------
  NAMELIST /input/satellite,sensor,codetype,file_in,expver,class_sat  ,&
                  mode,l_odb,l_bcor_ext,l_allsky
  NAMELIST /time_average/lgeo_weekly,lgeo_monthly,lgeo_tslot,midtime,tslot_h
  NAMELIST /surface_type/nsurf,isel_surf
  NAMELIST /output_type/l_history,l_hov,l_geomean,l_histo,l_scatter
  NAMELIST /history_type/lh_fg_dep,lh_an_dep
  NAMELIST /history_area/narea,lon_west,lon_east,lat_north,lat_south
  NAMELIST /geo_means/lgeo_obs,lgeo_fg_dep,lgeo_an_dep,lgeo_bcor  ,&
                      lgeo_obs_rms,lgeo_fg_rms,lgeo_an_rms,lgeo_bcor_rms
  NAMELIST /hov_lat/lhov_obs,lhov_fg_dep,lhov_an_dep,lhov_bcor, &
                    lhov_obs_rms,lhov_fg_rms,lhov_an_rms,lhov_bcor_rms
  NAMELIST /sel_lev/nselect,isel_chan,l_inter,pres_t,pres_b
  NAMELIST /sel_flaghist/nflaghist,isel_flaghist
  NAMELIST /sel_flaggeo/nflaggeo,isel_flaggeo
  NAMELIST /sel_flaghov/nflaghov,isel_flaghov
! NAMELIST /tb_monitor/

! 2. Variables for main program 
!------------------------------
  INTEGER         :: &
    unit_in=10       ,&! input file unit number
    unit_bcor=11     ,&! external bias correction file unit number
    unit_hsris=122   ,&! AIRS channel input file unit number
    unit_hist=20     ,&! first output unit history files
    unit_hovlat=30   ,&! first output unit hovmueller (lat-time) files
    unit_hovlev=40   ,&! first output unit hovmueller (lev-time) files
    unit_geo=50      ,&! first output unit for averages on geo grid
    unit_histo=80    ,&! output unit for histograms
    unit_scatter=200 ,&! output unit for scatter plot files
    icount           ,&! counter for total number of records read from input
    ndata            ,&! number of records for selected satellite/sensor/time
    nfail=0          ,&! number of records where all channels/levels failed QCs
    ngood=0          ,&! number of records where all channels/levels passed QCs
    n_sat_qc         ,&! number of qc's in sat-monitor (for treated satellite)
    yy1,yy2          ,&! variable for year
    mm1,mm2          ,&! variable for month
    dd1,dd2          ,&! variable for day 
    hh1,hh2          ,&! variable for hour
    addtime          ,&! time to add to observation hour (to be +3 or less)
    iallo,ierr       ,&! error flags
    i,iu               ! loop index

  LOGICAL         :: &
    lend               ! indicator for end of input file reached

! 3. Variables for data input (from FB, ODB ...)
!    Information common to all types of data: radiances and Ozone 
!-----------------------------------------------------------------
  REAL      :: &
    rlat,rlon               ! geographical position of one set of measurements
                            ! (one input record)

  REAL(KIND=8) :: in_time   ! time of input one set of measurements (yyyymmddhh.{mi/60})

  TYPE(obs_data),    ALLOCATABLE :: obs(:)     ! One data set: Obs/fg departure etc
  TYPE(obs_geos_qi), ALLOCATABLE :: csr_qi(:)  ! QI info etc. for CSR (from data source)
  TYPE(info_amv),    ALLOCATABLE :: obs_amv(:) ! QI info etc. for AMVs
  TYPE(info_slmoist),    ALLOCATABLE :: obs_slmoist(:) ! QI info etc. for AMVs
  TYPE(info_scatt),    ALLOCATABLE :: obs_scatt(:) ! QI info etc. for SCATs

  INTEGER ::   &
    surf_typ        ! surface type:   1=all, 2=land, 3=sea, 4=sea-ice

! Extra fields for o3
!---------------------
  INTEGER   ::   &
    isub,nsub       ! index to count subsets in bufr message
  REAL, ALLOCATABLE ::  &
    zheight(:)      ! additional ozone layer height information in m

  INTEGER  :: ich

! Extra fields for tcwv
!----------------------------
  TYPE(info_tcwv), ALLOCATABLE :: obs_tcwv(:), obs_dmsprainy(:)
  
! Extra fields for GPS Radio Occultation
!----------------------------
  TYPE(info_gpsro), ALLOCATABLE :: obs_gpsro(:)

! Extra fields for AIRS/IASI
!---------------------
  INTEGER,          ALLOCATABLE :: hsris_chan(:)  ! array of AIRS/IASI channel numbers 
  INTEGER                       :: hsris_chan_num
  REAL,             ALLOCATABLE :: hsris_wavel(:) ! array of wavelengths for channels (micron)
  TYPE(info_hsris), ALLOCATABLE :: obs_hsris(:)    ! stores extra data for the fov
  

!-------------------------------------------------------------------------------
! Begin program sat_monitor
!-------------------------------------------------------------------------------
  PRINT*,'Begin of sat_monitor'
         
!-------------------------------------------------------------------------------
! Section 1: Set definition variables and steering parameters (from namelist)
!-------------------------------------------------------------------------------
! Section 1a: Set fixed global variables and defaults for namelist parameters
!-------------------------------------------------------------------------------
  CALL init_var(satellite,sensor,codetype,mode,file_in,l_odb  ,&
       expver,class_sat,l_bcor_ext,l_allsky               ,&!NAMELIST input
       maxsurf,maxchan,maxarea,maxflag                    ,&
       nsurf,isel_surf                                    ,&!NAMELIST surface_type
       l_history,l_hov,l_geomean,l_histo,l_scatter        ,&!NAMELIST output_type
       narea,lon_west,lon_east,lat_north,lat_south        ,&! NAMELIST history_area
       lh_fg_dep,lh_an_dep                                ,&!NAMELIST history_type
       lgeo_obs,lgeo_fg_dep,lgeo_an_dep,lgeo_bcor         ,&!NAMELIST geo_means
       lgeo_obs_rms,lgeo_fg_rms,lgeo_an_rms,lgeo_bcor_rms ,&!NAMELIST geo_means
       lhov_obs,lhov_fg_dep,lhov_an_dep,lhov_bcor         ,&!NAMELIST hov_lat
       lhov_obs_rms,lhov_fg_rms,lhov_an_rms,lhov_bcor_rms ,&!NAMELIST hov_lat
       nselect,isel_chan,l_inter,pres_t,pres_b            ,&!NAMELIST sel_lev
       nflaghist,isel_flaghist                            ,&!NAMELIST sel_flaghist
       nflaggeo,isel_flaggeo                              ,&!NAMELIST sel_flaggeo
       nflaghov,isel_flaghov                              ,&!NAMELIST sel_flaghov
       lgeo_weekly,lgeo_monthly,lgeo_tslot,midtime,tslot_h) !NAMELIST time_average

! other initializations
!----------------------
  surf_typ = iundef 

!-------------------------------------------------------------------------------
! Section 1b: Read namelist input parameters & do some checks on tslot_h
!-------------------------------------------------------------------------------
  READ(*,input,END=10)
10 CONTINUE
!  WRITE(*,input)
  
  IF(class_sat == 'E4' ) class_sat='e4'
  IF(class_sat == 'RD' .or. class_sat == 'Rd' .or. class_sat =='rD') class_sat='rd'
  IF(class_sat == 'OD' .or. class_sat == 'Od' .or. class_sat =='oD') class_sat='od'

  READ(*,sel_lev,END=11)
11 CONTINUE
  IF (nselect == 0) THEN
    PRINT*, 'SAT_MONITOR: No channel/level selected for output !!'
    CALL EXIT(1)
  ENDIF
  isel_chan(nselect+1:maxchan)=0
!  WRITE(*,sel_lev)

  READ(*,time_average,END=12)
12 CONTINUE
!  WRITE(*,time_average)

  SELECT CASE (tslot_h)
    CASE (1,2,3,6)
    CASE (12)
      IF (TRIM(mode) /= 'airs' .or. TRIM(mode) /= 'iasi') THEN 
      PRINT*, 'SAT_MONITOR: tslot_h should be 1,2,3 or 6 for '//&
               TRIM(mode)//', not ',tslot_h
        CALL EXIT(1)
      END IF
    CASE DEFAULT
      PRINT*, 'SAT_MONITOR: tslot_h should be 1,2,3 or 6 (or 12 - AIRS and IASI only) for '//&
               TRIM(mode)//', not ',tslot_h
      CALL EXIT(1)
  END SELECT

  READ(*,output_type,END=13)
13 CONTINUE
!  WRITE(*,output_type)

  READ(*,history_type,END=14)
14 CONTINUE
!  WRITE(*,history_type)

  READ(*,history_area,END=15)
15 CONTINUE
!  WRITE(*,history_area)
  lon_west(narea+1:maxarea)=0
  lon_east(narea+1:maxarea)=0
  lat_north(narea+1:maxarea)=0
  lat_south(narea+1:maxarea)=0
  WHERE(lon_west < 0.) lon_west=lon_west+360
  WHERE(lon_east < 0.) lon_east=lon_east+360

  READ(*,surface_type,END=16)
16 CONTINUE
  isel_surf(nsurf+1:maxsurf)=0
!  WRITE(*,surface_type)

  READ(*,sel_flaghist,END=17)
17 CONTINUE
  isel_flaghist(nflaghist+1:maxflag)=0
!  WRITE(*,sel_flaghist)

  READ(*,geo_means,END=18)
18 CONTINUE
!  WRITE(*,geo_means)
  
  READ(*,sel_flaggeo,END=19)
19 CONTINUE
  isel_flaggeo(nflaggeo+1:maxflag)=0
!  WRITE(*,sel_flaggeo)

  READ(*,hov_lat,END=20)
20 CONTINUE
!  WRITE(*,hov_lat)

  READ(*,sel_flaghov,END=21)
21 CONTINUE
  isel_flaghov(nflaghov+1:maxflag)=0
!  WRITE(*,sel_flaghov)

  PRINT *,'============================================================'

!-------------------------------------------------------------------------------
! Section 2:  Define parameters and variables depending on input
!-------------------------------------------------------------------------------
! Section 2a: Setup of satellite definitions (name, number of channels....)
!-------------------------------------------------------------------------------
  n_sat_qc=maxflag
  CALL init_sat_info_files(mode,satellite,sensor,codetype,class_sat,l_inter,pres_t,pres_b,l_allsky, &
                           n_sat_qc,c_sat_qc)
  max_satqc=n_sat_qc

  IF (l_scatter) THEN
    ALLOCATE(file_asc_scat(nselect))
    DO i = 1,nselect
      WRITE(file_asc_scat(i),'(a5,a,a1,i3.3,a1,i3.3,a1,i2.2,a4)') &
            'scat_',TRIM(mode),'_',satellite,'_',&
            sensor,'_',isel_chan(i),'.asc'
    ENDDO
  ENDIF

! If AIRS or IASI read file with channel number order & wavelength 
  IF ( TRIM(mode) == 'airs' .or. TRIM(mode) == 'iasi' ) THEN
    IF ( TRIM(mode) == 'airs') THEN
      hsris_chan_num=airs_chan_num
    ELSE IF ( TRIM(mode) == 'iasi') THEN
      hsris_chan_num=iasi_chan_num
    END iF
  
    ALLOCATE(hsris_chan(hsris_chan_num))
    ALLOCATE(hsris_wavel(hsris_chan_num))
    CALL set_hsris_channels( sensor, hsris_chan, hsris_wavel, hsris_chan_num, unit_hsris )
  ELSEIF (TRIM(mode) == 'iras') then
    hsris_chan_num=20
    ALLOCATE(hsris_chan(hsris_chan_num))
    ALLOCATE(hsris_wavel(hsris_chan_num))
    DO I=1, hsris_chan_num
      hsris_chan(I)=I
      hsris_wavel(I)=I
    ENDDO 
  ELSEIF (TRIM(mode) == 'mwts') then
    hsris_chan_num=4
    ALLOCATE(hsris_chan(hsris_chan_num))
    ALLOCATE(hsris_wavel(hsris_chan_num))
    DO I=1, hsris_chan_num
      hsris_chan(I)=I
      hsris_wavel(I)=I
    ENDDO 
  ELSEIF (TRIM(mode) == 'mwhs') then
    hsris_chan_num=5
    ALLOCATE(hsris_chan(hsris_chan_num))
    ALLOCATE(hsris_wavel(hsris_chan_num))
    DO I=1, hsris_chan_num
      hsris_chan(I)=I
      hsris_wavel(I)=I
    ENDDO 
  END IF
  
!-------------------------------------------------------------------------------
! Section 2b: Setup of begin/end time of monitoring interval
!-------------------------------------------------------------------------------
  ierr=0
  yy1=midtime/1000000
  mm1=(midtime - yy1*1000000)/10000
  dd1=(midtime - yy1*1000000 - mm1*10000)/100
  hh1=midtime - yy1*1000000 - mm1*10000 - dd1*100
  addtime = INT(tslot_h/2)
  IF (addtime > 3) addtime = 3   ! stay within data cutoff at +3 hours 
  CALL HOURINCR(yy1,mm1,dd1,hh1,addtime,yy2,mm2,dd2,hh2,ierr)
  IF(ierr /= 0) THEN
    PRINT*,'SAT_MONITOR: ERROR in call to HOURINCR. STOP.'
    CALL EXIT(1)
  ENDIF
  endtime=yy2*1000000+mm2*10000+dd2*100+hh2

  ierr=0
  yy1=yy2
  mm1=mm2
  dd1=dd2
  hh1=hh2
  CALL HOURINCR(yy1,mm1,dd1,hh1,-1*tslot_h,yy2,mm2,dd2,hh2,ierr)
  IF(ierr /= 0) THEN
    PRINT*,'SAT_MONITOR: ERROR in call to HOURINCR. STOP.'
    CALL EXIT(1)
  ENDIF
  begintime=yy2*1000000+mm2*10000+dd2*100+hh2

  PRINT *,'Date treated, interval start/mid/endtime: ',begintime,midtime,endtime
!-------------------------------------------------------------------------------
! Section 3: allocate data arrays and further setup
!-------------------------------------------------------------------------------
! Section 3a: fields declared in this main program
!-------------------------------------------------------------------------------
  ierr=0
! allocate arrays for data input
  ALLOCATE ( obs(nobs) , STAT=iallo ) ; ierr = ierr + iallo
  obs%obs_dat = 0.      ; obs%fg_dep = 0.       ; obs%an_dep = 0. ; obs%bias_cor = 0.
  obs%l_qc1 = .true.    ; obs%nflag_qc1 = 0     ; obs%l_qc = .true.
  obs%l_qc2 = .true.    ; obs%nflag_qc2 = 0
  obs%flag%active = 0   ; obs%flag%used = 0     ; obs%flag%varqc = 0 
  obs%flag%varqc_num = 0; obs%flag%blacklisted=0; obs%flag%fgrej = 0
  obs%flag%rdbrej=0     ; obs%flag%redundant = 0; obs%flag%passive = 0
  obs%flag%nodata = 0

! allocate arrays for flags for all data
  ALLOCATE ( alldata_flag(nselect,maxsurf) , STAT=iallo ) ; ierr = ierr + iallo
  alldata_flag%all = 0     ; alldata_flag%active = 0      ; alldata_flag%used = 0 
  alldata_flag%varqc = 0   ; alldata_flag%blacklisted = 0 ; alldata_flag%fgrej = 0
  alldata_flag%rdbrej = 0  ; alldata_flag%redundant = 0 
  alldata_flag%passive = 0 ; alldata_flag%missing = 0 

! allocate extra fields for O3  
  ALLOCATE ( zheight(nobs) , STAT=iallo ) ; ierr = ierr + iallo
  zheight = 0.
  ALLOCATE (lev_t(nselect), STAT=iallo )  ; ierr = ierr + iallo
  ALLOCATE (lev_b(nselect), STAT=iallo )  ; ierr = ierr + iallo

! allocate extra fields for quality info in geostationary CSR
  ALLOCATE ( csr_qi(nobs) , STAT=iallo )  ; ierr = ierr + iallo
  ALLOCATE ( obs_amv(nobs) , STAT=iallo ) ; ierr = ierr + iallo
  ALLOCATE ( obs_scatt(nobs) , STAT=iallo ) ; ierr = ierr + iallo
  ALLOCATE ( obs_tcwv(nobs) , STAT=iallo ) ; ierr = ierr + iallo
  ALLOCATE ( obs_dmsprainy(nobs) , STAT=iallo ) ; ierr = ierr + iallo
  ALLOCATE ( obs_gpsro(nobs) , STAT=iallo ) ; ierr = ierr + iallo
  ALLOCATE ( obs_hsris(hsris_chan_num) , STAT=iallo ) ; ierr = ierr + iallo
  ALLOCATE ( obs_slmoist(nobs) , STAT=iallo ) ; ierr = ierr + iallo
  IF (TRIM(mode) == 'geos') THEN
     csr_qi%qitot=100.  ; csr_qi%qi1=100. ; csr_qi%qi2=100.  
     csr_qi%pclear= 100.; csr_qi%pcloud=0.
  ENDIF


! Allocate array for special quality control (additional to gross control)
  IF (.not.allocated(sat_qc)) ALLOCATE(sat_qc(nobs) , STAT=iallo ) ; ierr = ierr + iallo
  DO ich=1,nobs
    ALLOCATE(sat_qc(ich)%nflag_qc(max_satqc))
    ALLOCATE(sat_qc(ich)%l_qc(max_satqc))
    DO i=1,max_satqc
     sat_qc(ich)%nflag_qc(i) = 0
     sat_qc(ich)%l_qc(i) = .false.
    ENDDO
  ENDDO


!-------------------------------------------------------------------------------
! Section 3b: allocate fields for add/out subroutines in mod_sat_monitor
!-------------------------------------------------------------------------------
  CALL alloc_init(l_history,l_hov,l_geomean,l_histo     ,&
                  nchan,nselect,narea,maxsurf,maxflag,ierr)
  ierr = ierr + iallo
  IF (ierr /= 0) THEN
     PRINT *,'SAT_MONITOR: Error in allocating data arrays !'
     CALL EXIT(1)
  ENDIF

!-------------------------------------------------------------------------------
! Section 3c: Set up monitoring layers/levels (used for O3, AMVs)
!-------------------------------------------------------------------------------
  IF ( TRIM(mode) /= 'airs' .AND. TRIM(mode) /= 'iasi' ) THEN  
    CALL set_lev_boundaries(mode,satellite,sensor                     ,&
                          l_inter, isel_chan(1:nselect)               ,&
                          pres_t(1:nchan),pres_b(1:nchan),lev_t,lev_b ,&
                          ierr)
  END IF 
!-------------------------------------------------------------------------------
! Section 4: Open input files (data, external bias corection)
!
!-------------------------------------------------------------------------------
! Section 4a: open input file (e.g.feedback) for treated satellite/instrument
!            read first record to get number of channels and allocate arrays
!-------------------------------------------------------------------------------
  PRINT *,'Open input file : unit=',unit_in

  SELECT CASE (TRIM(mode))

  CASE ('o3','o3knmi','o3msg','pwc','temp')
     PRINT *,'Opening O3/PWC/Temp fb file ',file_in
     PRINT *,'Mode: ',TRIM(mode)
     CALL PBOPEN(unit_in,file_in,'r',ierr)
     isub = 0 ! counter for bufr subsets
     nsub = 0 ! number of bufr subsets

  CASE ('geos','noaa','ears','pacrars')
     PRINT *,file_in
     OPEN(unit_in,FILE=file_in,ACCESS='SEQUENTIAL',FORM='UNFORMATTED', &
          STATUS='old',IOSTAT=ierr)

  CASE ('dmsp')
     IF (.NOT. l_odb) THEN
       PRINT *,file_in
       OPEN(unit_in,FILE=file_in,ACCESS='SEQUENTIAL',FORM='UNFORMATTED', &
          STATUS='old',IOSTAT=ierr)
     ELSE
       PRINT *,file_in
       OPEN(unit_in,FILE=file_in,ACCESS='SEQUENTIAL',FORM='UNFORMATTED', &
          STATUS='old',IOSTAT=ierr)
     ENDIF

	        
  CASE ('amv_speed','amv_dir','amv_u','amv_v','amv_vd',&
   & 'scatt_speed','scatt_dir','scatt_u','scatt_v','scatt_vd',&
   &    'dbamv_speed','dbamv_dir','dbamv_u','dbamv_v','dbamv_vd')
     IF (.NOT. l_odb) THEN
       PRINT *,file_in
       OPEN(unit_in,FILE=file_in,FORM='UNFORMATTED', &
          STATUS='old',IOSTAT=ierr)
     ELSE
       PRINT *, 'SAT_MONITOR: Direct READ from ODB for '//&
                 TRIM(mode)//' not implemented'
       CALL EXIT(1)
     ENDIF

  CASE ('airs','tcwv','tcwvamsre','tcwvtmi','tcwvssmis','dmsprainy', &
      & 'rainyamsre','rainytmi','rainyssmis','ssmis','ssmi','tmi','windsat', &
      & 'amsre','gpsro','iasi','meris','slmoist', 'iras','mwhs','mwts')
     IF (.NOT. l_odb) THEN
       PRINT *,file_in
       OPEN(unit_in,FILE=file_in,FORM='UNFORMATTED', &
          STATUS='old',IOSTAT=ierr)
     ELSE
       PRINT *, 'SAT_MONITOR: Direct READ from ODB for '//&
                 TRIM(mode)//' not implemented'
       CALL EXIT(1)
     ENDIF

  END SELECT
  
  IF (ierr /= 0) THEN
     PRINT *,'SAT_MONITOR: Error in opening input/feedback file !'
     CALL EXIT(1)
  ENDIF

!-------------------------------------------------------------------------------
! Section 4b: open input file for external bias correction if required
!             and read coefficients for bias (and scan) correction
!             (may be used for modes geos, noaa, dmsp)
!-------------------------------------------------------------------------------
  IF (l_bcor_ext) THEN
     SELECT CASE (TRIM(mode))
     CASE ('geos','dmsp')
        bcor_ext%l_scan_cor=.false. ! no scan corr. for geos, not tested for dmsp
     CASE ('noaa','ears','pacrars')
        bcor_ext%l_scan_cor=.true.
     CASE DEFAULT
        bcor_ext%l_scan_cor=.false.
        PRINT *,'No use of external bias correction implemented for mode :',TRIM(mode)
        CALL EXIT(1)
     END SELECT
     bcor_ext%ncoeffchan=maxcoeffchan
     bcor_ext%nscanpos=maxscanpos
     bcor_ext%nbands=maxbands
     CALL read_bcor_ext(unit_bcor,satellite,nchan,bcor_ext)
  ENDIF

!-------------------------------------------------------------------------------
! Section 5: Open output file for scatterplot output if needed
!            (the other output files are opened in subroutines out_.....)
!-------------------------------------------------------------------------------
  IF(l_scatter)  THEN
    iu = unit_scatter 
    PRINT *,'Open scatterplot file : unit=',iu
    DO i=1,nselect
      iu = iu + 1
      IF(mode(1:3) == 'amv' .or. mode(1:5) == 'scatt')THEN
        OPEN(iu,file=file_asc_scat(i),ACCESS='SEQUENTIAL',FORM='UNFORMATTED',POSITION='APPEND')
      ELSE
        OPEN(iu,file=file_asc_scat(i),ACCESS='SEQUENTIAL',FORM='FORMATTED',POSITION='APPEND')
      ENDIF
    ENDDO
  ENDIF
  
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
! DATA LOOP for reading and treating each data item from input
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
  PRINT *,'Reading in the data from : unit=',unit_in
  ndata=0
  lend=.false.
  treat_one_record: DO WHILE(.not.lend)

!-------------------------------------------------------------------------------
! Section 6: read one data record for treated satellite/instrument
!-------------------------------------------------------------------------------
    icount=icount+1

    do ich=1, nobs
      DO i=1,max_satqc
       sat_qc(ich)%l_qc(i) = .false.
      ENDDO
    enddo


    SELECT CASE (TRIM(mode))
    CASE ('geos','noaa','ears','pacrars')
       CALL fbdatin_radiance(unit_in,mode,satellite,sensor,begintime,endtime,&! input
                       l_bcor_ext,bcor_ext                                 ,&! input
                       rlat,rlon,in_time,surf_typ,obs,csr_qi               ,&! output
                       ierr,lend)
      
      IF (ierr == 1) CYCLE treat_one_record   ! wrong satellite/sensor/time/...
    CASE ('dmsp')
      IF (l_odb) THEN
        CALL fbdatin_radiance(unit_in,mode,satellite,sensor,begintime,endtime,&! input
                       l_bcor_ext,bcor_ext                                 ,&! input
                       rlat,rlon,in_time,surf_typ,obs,csr_qi               ,&! output
                       ierr,lend)
      ELSE
        CALL odb_datin_mwimg(unit_in,begintime,endtime,        & ! input
                           rlat,rlon,surf_typ,obs,           & ! output
                           ierr,lend)
      ENDIF
      IF (ierr == 1) CYCLE treat_one_record   ! wrong satellite, or sensor, or time, or.. .

    CASE ('tcwv','tcwvamsre','tcwvtmi','tcwvssmis','meris')
      CALL odb_datin_tcwv(unit_in,begintime,endtime,        & ! input
                           rlat,rlon,surf_typ,obs,obs_tcwv, & ! output
			   ierr,lend)

      IF (ierr == 1) CYCLE treat_one_record   ! wrong satellite, or sensor, or time, or.. .
  
    CASE ('slmoist')
      CALL odb_datin_slmoist(unit_in,begintime,endtime,        & ! input
                           rlat,rlon,surf_typ,obs, obs_slmoist,& ! output
			   ierr,lend)

      IF (ierr == 1) CYCLE treat_one_record   ! wrong satellite, or sensor, or time, or.. .
  
    CASE ('dmsprainy','rainyamsre','rainytmi','rainyssmis')
      CALL odb_datin_dmsprainy(unit_in,sensor,begintime,endtime,        & ! input
                             rlat,rlon,surf_typ,obs,obs_dmsprainy, & ! output
			     ierr,lend)

      IF (ierr == 1) CYCLE treat_one_record   ! wrong satellite, or sensor, or time, or.. .
  
    CASE ('gpsro')
      IF ( l_odb ) THEN
        PRINT *, 'SAT_MONITOR: Direct READ from ODB for GPSRO not implemented'
        CALL EXIT(1)
      ELSE
        CALL odb_datin_gpsro(unit_in,begintime,endtime,          & ! input
                             rlat,rlon,surf_typ,obs,obs_gpsro,   & ! output
			     ierr,lend)
      END IF            

      IF (ierr == 1) CYCLE treat_one_record   ! wrong satellite, or sensor, or time, or.. .

    CASE ('o3','o3knmi','o3msg')

      CALL fbdatin_o3(unit_in,satellite,sensor,begintime,endtime,l_inter,nchan_in, &! input
                    rlat,rlon,pres_t,pres_b,obs,surf_typ,zheight                  ,&! output
                    isub,nsub                                                     ,&! input/output
                    ierr,lend)

      IF (ierr == 1) CYCLE treat_one_record   ! wrong satellite/sensor/time/...

    CASE ('pwc')
      CALL fbdatin_pwc(unit_in,satellite,sensor,begintime,endtime,l_inter,nchan_in, &! input
                    rlat,rlon,pres_t,pres_b,obs,surf_typ,zheight                   ,&! output
                    isub,nsub                                                      ,&! input/output
                    ierr,lend)

      IF (ierr == 1) CYCLE treat_one_record   ! wrong satellite/sensor/time/...

    CASE ('temp')
      CALL fbdatin_temp(unit_in,satellite,sensor,begintime,endtime,l_inter,nchan_in, &! input
                    rlat,rlon,pres_t,pres_b,obs,surf_typ,zheight                    ,&! output
                    isub,nsub                                                       ,&! input/output
                    ierr,lend)

      IF (ierr == 1) CYCLE treat_one_record   ! wrong satellite/sensor/time/...

    CASE ('amv_speed','amv_dir','amv_u','amv_v','amv_vd',&
     &    'dbamv_speed','dbamv_dir','dbamv_u','dbamv_v','dbamv_vd')
      CALL odb_datin_amv(unit_in,mode,satellite,sensor,begintime,endtime, &! input
                     pres_t(1:nchan),pres_b(1:nchan)                      ,&!
                     rlat,rlon,surf_typ,obs,obs_amv                       ,&! output
                     ierr,lend)

      IF (ierr == 1) CYCLE treat_one_record   ! wrong satellite/sensor/time/...

    CASE ('scatt_speed','scatt_dir','scatt_u','scatt_v','scatt_vd')
      CALL odb_datin_scatt(unit_in,mode,satellite,sensor,begintime,endtime, &! input
                     rlat,rlon,surf_typ,obs,obs_scatt                       ,&! output
                     ierr,lend)

      IF (ierr == 1) CYCLE treat_one_record   ! wrong satellite/sensor/time/...

    CASE ('airs','iasi')
      CALL odb_datin_hsris(unit_in,hsris_chan,begintime,endtime,hsris_chan_num, & ! input
                     rlat,rlon,surf_typ,obs,obs_hsris ,&! output       
                     ierr,lend)
      IF (ierr == 1) CYCLE treat_one_record   ! wrong satellite, or sensor, or time, or.. .
    CASE ('iras','mwts','mwhs')
      CALL odb_datin_hsris(unit_in,hsris_chan,begintime,endtime,hsris_chan_num, & ! input
                     rlat,rlon,surf_typ,obs,obs_hsris ,&! output       
                     ierr,lend)

      IF (ierr == 1) CYCLE treat_one_record   ! wrong satellite, or sensor, or time, or.. .

    CASE ('ssmi','ssmis','amsre','tmi','windsat')
      CALL odb_datin_mwimg(unit_in,begintime,endtime,        & ! input
                           rlat,rlon,surf_typ,obs,           & ! output
                           ierr,lend)

      IF (ierr == 1) CYCLE treat_one_record   ! wrong satellite, or sensor, or time, or.. .

    CASE DEFAULT
      PRINT*, 'SAT_MONITOR: Unimplemented monitoring mode: '//TRIM(mode)
      CALL EXIT(1)
    END SELECT

    ndata=ndata+1

!-------------------------------------------------------------------------------
! Section 7: Count occurence of different analysis flags (IFS flags)
!            (independent of all following "sat monitoring QC" !)
!-------------------------------------------------------------------------------
    CALL add_alldata_flag(mode,isel_chan(1:nselect),surf_typ,obs)

!-------------------------------------------------------------------------------
! Section 8: Quality checks
!-------------------------------------------------------------------------------
! Section 8a: QC1 : quality check for gross errors (unrealistic observations)
!                   -> data flagged here are excluded from any statistics
!             QC2 : additional quality check, but attention :
!                   -> data flagged here are excluded from any statistics !!
!             sat_QC : quality check for clouds, rain etc.
!                   -> flags from this check may be selected using values > 10 in
!                      isel_flag...
!-------------------------------------------------------------------------------
    obs%l_qc1 = .true.   
    obs%l_qc2 = .true.   

    SELECT CASE (TRIM(mode))
    CASE ('geos','noaa','ears','pacrars')

      SELECT CASE (TRIM(cname_instr))
      CASE('CSR','HIRS','SSU')          ! basic check only for SSU

        CALL qc1_rad_ir(obs,obs%l_qc1,obs%nflag_qc1)

        IF (TRIM(cname_instr) == 'HIRS') &
            CALL satqc_hirs(obs,nobs)
            ! CALL satqc_hirs_win(obs,surf_typ)

        IF (TRIM(cname_instr) == 'CSR') &
            CALL satqc_csr(sensor,nchan,obs,csr_qi,data_tovs,surf_typ)

      CASE ('SSM/I')
         
	CALL satqc_ssmi(cname_instr,obs,surf_typ)
        CALL qc1_rad_mw(obs,obs%l_qc1,obs%nflag_qc1)   

      CASE ('AMSU-A','AMSU-B','MSU','MHS')

        CALL qc1_rad_mw(obs,obs%l_qc1,obs%nflag_qc1)  
        CALL satqc_amsu(cname_instr,obs,surf_typ)

      END SELECT

    CASE ('dmsp')
     IF (l_odb) THEN
       CALL satqc_ssmi(cname_instr,obs,surf_typ)
       CALL qc1_rad_mw(obs,obs%l_qc1,obs%nflag_qc1)
     ELSE
       CALL satqc_mwimg(cname_instr,obs,surf_typ,l_allsky)
       CALL qc1_rad_mw(obs,obs%l_qc1,obs%nflag_qc1)
     ENDIF
    
    CASE ('ssmi','amsre','tmi','ssmis','windsat')
      CALL satqc_mwimg(cname_instr,obs,surf_typ,l_allsky)
      CALL qc1_rad_mw(obs,obs%l_qc1,obs%nflag_qc1)   

    CASE ('tcwv','tcwvamsre','tcwvtmi','tcwvssmis')
      CALL qc1_tcwv(obs%obs_dat,obs%l_qc1,obs%nflag_qc1)
      CALL satqc_tcwv(obs,obs_tcwv)

    CASE ('meris')
      CALL qc1_tcwv(obs%obs_dat,obs%l_qc1,obs%nflag_qc1)
      CALL satqc_mw_tcwv(cname_instr,obs,surf_typ)

    CASE ('slmoist')
      CALL qc1_slmoist(obs%obs_dat,obs%l_qc1,obs%nflag_qc1)
      CALL satqc_slmoist(cname_instr,obs,surf_typ)
    
    CASE ('dmsprainy','rainyamsre','rainytmi','rainyssmis')
      CALL qc1_rad_mw(obs,obs%l_qc1,obs%nflag_qc1)
      CALL satqc_tcwv(obs,obs_dmsprainy)

    CASE ('gpsro')
      CALL qc1_gpsro(obs%obs_dat,obs%fg_dep,obs%an_dep,obs%l_qc1,obs%nflag_qc1)
      CALL satqc_gpsro(obs,obs_gpsro)
    
    CASE ('o3','o3knmi','o3msg')
      CALL qc1_o3(obs%obs_dat,obs%l_qc1,obs%nflag_qc1)
      CALL satqc_o3(obs)

    CASE ('pwc')
      CALL qc1_pwc(obs%obs_dat,obs%l_qc1,obs%nflag_qc1)
      CALL satqc_pwc(obs)

    CASE ('temp')
      CALL qc1_temp(obs%obs_dat,obs%l_qc1,obs%nflag_qc1)
      CALL satqc_temp(obs)

    CASE ('amv_speed','amv_dir','amv_u','amv_v','amv_vd',&
     &    'dbamv_speed','dbamv_dir','dbamv_u','dbamv_v','dbamv_vd')
      CALL satqc_amv(obs,obs_amv)

    CASE ('scatt_speed','scatt_dir','scatt_u','scatt_v','scatt_vd')
      CALL satqc_scatt(obs,obs_scatt)

    CASE ('airs','iasi')                          
      CALL qc1_temp( obs%obs_dat, obs%l_qc1, obs%nflag_qc1)      ! gross BT check for QC1
      CALL qc2_hsris( obs%flag%nodata, obs%l_qc2, obs%nflag_qc2) ! missing channel for QC2
      CALL satqc_hsris( obs,obs_hsris )                 ! set flags in sat_qc 

    CASE ('iras','mwts','mwhs')                          
      CALL qc1_temp( obs%obs_dat, obs%l_qc1, obs%nflag_qc1)      ! gross BT check for QC1
      CALL qc2_hsris( obs%flag%nodata, obs%l_qc2, obs%nflag_qc2) ! missing channel for QC2
      CALL satqc_hsris( obs,obs_hsris )                 ! set flags in sat_qc 
     
    END SELECT

!-------------------------------------------------------------------------------
! Section 8b: Combine results of quality checks 
!             Skip set of obs if no data passes QC1 or QC2 
!                                        in any of the channels/levels
!-------------------------------------------------------------------------------
    obs%l_qc = obs%l_qc1 .and. obs%l_qc2

! control printout for checking
! DO i=1,nchan
!   IF (.not.obs(i)%l_qc) THEN
!    PRINT *,'BAD :',i,obs(i)%fg_dep,obs(i)%bias_cor,&
!            obs(i)%fg_dep-obs(i)%bias_cor,obs(i)%l_qc1,obs%nflag_qc1,&
!             obs(i)%l_qc2,obs%nflag_qc2
!   ENDIF
! ENDDO

    IF (.not. ANY(obs%l_qc)) THEN
      nfail=nfail+1
      CYCLE treat_one_record
    ENDIF
    ngood=ngood+1

!-------------------------------------------------------------------------------
! Section 9: Add data item to statistics for history files / area mean files
!-------------------------------------------------------------------------------
! Section 9a: 'classical' history : global+lat band statistics
!-------------------------------------------------------------------------------
    IF(l_history) CALL add_hist(rlat,rlon                           ,&
                    isel_chan(1:nselect),narea                      ,&
                    maxsurf,maxflag                                 ,&
                    obs,surf_typ                             ,&
                    lon_west(1:narea),lon_east(1:narea),             &
                    lat_north(1:narea),lat_south(1:narea))

!-------------------------------------------------------------------------------
! Section 9b: hovmoeller history : lat - time
!-------------------------------------------------------------------------------
!    if (trim(mode) == 'airs' or trim(mode) == 'iasi') then 
!      do i=1,nselect                    ! use "do loop" index as AIRS and IASI channel numbers not continuos 
!        if (isel_satqc(i) > 0) then 
!           obs(i)%l_qc = obs(i)%l_qc .and. sat_qc(i)%l_qc(isel_satqc(i))
!        end if
!        ! print *, i, isel_satqc(i), obs(i)%l_qc, sat_qc(i)%l_qc(isel_satqc(i)), ' -?',isel_chan(i)
!      end do
!    else 
!    DO i=1,nselect 
!      IF (isel_satqc(i) > 0) &
!         obs(isel_chan(i))%l_qc = obs(isel_chan(i))%l_qc .and. &
!                                  sat_qc(isel_chan(i))%l_qc(isel_satqc(i)) 
!    ENDDO
!    end if 

    IF(l_hov) CALL add_hov(rlat,isel_chan(1:nselect),&
                         maxflag                    ,& 
                         obs)

!-------------------------------------------------------------------------------
! Section 9c: means on geograhical lat/lon grid
!-------------------------------------------------------------------------------
    IF(l_geomean) CALL add_geo(rlat,rlon         ,&
                             isel_chan(1:nselect),&
			     maxflag             ,&
                             obs)

!-------------------------------------------------------------------------------
! Section 9d: histogram of binned departures : not implemented 
!-------------------------------------------------------------------------------
! IF(l_histo) CALL add_histo_dep

!-------------------------------------------------------------------------------
! Section 9e: ASCII output for scatter plot
!             Use data according to basic checks (or any mode dependant choice 
!             in subroutine - implement the output/variables what you want ...)
!-------------------------------------------------------------------------------
    obs%l_qc = obs%l_qc1 .and. obs%l_qc2

    IF(l_scatter) CALL out_scatter(rlat,rlon,midtime,in_time,satellite,sensor,&
                                 isel_chan(1:nselect)                        ,&
                                 mode,obs,surf_typ,n_sat_qc           ,&
                                 csr_qi,obs_amv,obs_slmoist          ,&
                                 unit_scatter,ierr)

! End of loop for reading and treating each data item from input
!-------------------------------------------------------------------------------
  ENDDO treat_one_record

!-------------------------------------------------------------------------------
! Section 9f: Print out to logfile
!-------------------------------------------------------------------------------
  PRINT *,'Finished reading data and QC !'
  PRINT *,'Total number of data records found in input     :',ngood+nfail
  PRINT *,'Number of data where at least one channel good  :',ngood
  PRINT *,'Number of data where all channels bad or flagged:',nfail
  PRINT *,'Number of data that did not pass qc1 (per channel):',obs%nflag_qc1
  PRINT *,'Number of data that did not pass qc2 (per channel):',obs%nflag_qc2
  DO i=1,n_sat_qc
    PRINT *,'Number of data selected in sat_qc',i,' :',sat_qc(1)%nflag_qc(i)
  ENDDO
  PRINT*,''
  PRINT*,'Data usage (total/ land/ sea/ sea-ice):'
  DO surf_typ=1,maxsurf
    PRINT *,'SURFACE : surf_typ=',surf_typ
    print*,'all',alldata_flag(:,surf_typ)%all 
    print*,'used',alldata_flag(:,surf_typ)%used
    print*,'active',alldata_flag(:,surf_typ)%active
    print*,'varqc',alldata_flag(:,surf_typ)%varqc
    print*,'blacklisted',alldata_flag(:,surf_typ)%blacklisted
    print*,'fgrej',alldata_flag(:,surf_typ)%fgrej
    print*,'rdbrej',alldata_flag(:,surf_typ)%rdbrej
    print*,'redundant',alldata_flag(:,surf_typ)%redundant
    print*,'passive ',alldata_flag(:,surf_typ)%passive
    print*,'missing ',alldata_flag(:,surf_typ)%missing 
    PRINT*,''
  ENDDO
  PRINT*,''

!-------------------------------------------------------------------------------
! Section 10: Update and write history files / area mean files
!-------------------------------------------------------------------------------
! Section 10a: hovmoeller file of zonal mean lat-time fields for nselect channels, nflag flagtypes
!              output to netCDF file
!-------------------------------------------------------------------------------

  IF(l_hov) THEN
     PRINT *,'Output of Hovmoeller diagram statistics'
     CALL out_hov_nc(file_nc_hov,satellite,sensor,codetype,expver   ,&
                     tslot_h,midtime,nselect,isel_chan(1:nselect)   ,&
		     nflaghov,isel_flaghov(1:nflaghov)              ,&
                     lhov_obs,lhov_fg_dep,lhov_an_dep,lhov_bcor     ,&
                     lhov_obs_rms,lhov_fg_rms,lhov_an_rms,lhov_bcor_rms ,&
		     ierr)

     IF (ierr /= 0) THEN
        PRINT *,'SAT_MONITOR: Error in writing to netCDF file !'
        CALL EXIT(1)
     ENDIF
  ENDIF

!-------------------------------------------------------------------------------
! Section 10b: history file for nselect channels, surface types, flag types
!              output to netCDF file;  global+lat band statistics
!-------------------------------------------------------------------------------
  IF(l_history) THEN
     PRINT *,'Output of history file statistics'
     CALL out_hist_nc(file_nc_hist,satellite,sensor,codetype,expver          ,&
                      tslot_h,midtime                                        ,&
                      nselect,isel_chan(1:nselect),narea,nsurf,isel_surf(1:nsurf),&
                      max_alldata_flag,nflaghist,isel_flaghist(1:nflaghist)  ,&
                      lon_west(1:narea),lon_east(1:narea)                    ,&
                      lat_north(1:narea),lat_south(1:narea)                  ,&
                      lh_fg_dep,lh_an_dep                                    ,&
                      ierr)


     IF (ierr /= 0) THEN
        PRINT *,'SAT_MONITOR: Error in writing to netCDF file !'
        CALL EXIT(1)
     ENDIF
  ENDIF

!-------------------------------------------------------------------------------
! Section 10c: geo files of mean fields on geograhical lat/lon grid, 
!              for nselect channels, nflag flagtypes 
!              units=50,51 for weekly/monthly means, 52-... for hourly files (-79)
!-------------------------------------------------------------------------------
  IF(l_geomean) THEN
     IF (lgeo_weekly) THEN
        PRINT *,'Output of means on geo grid (weekly file) '
        CALL out_geo_nc(file_nc_geo_w,satellite,sensor,codetype,expver               ,&
                      lgeo_tslot,begintime,midtime,endtime                           ,&
                      nselect,isel_chan(1:nselect),nflaggeo,isel_flaggeo(1:nflaggeo) ,&
                      lgeo_obs,lgeo_fg_dep,lgeo_an_dep,lgeo_bcor                     ,&
                      lgeo_obs_rms,lgeo_fg_rms,lgeo_an_rms,lgeo_bcor_rms             ,&
                      ierr)
     ENDIF
     IF (lgeo_monthly) THEN
         PRINT *,'Output of means on geo grid (monthly file) '
         CALL out_geo_nc(file_nc_geo_m,satellite,sensor,codetype,expver              ,&
                      lgeo_tslot,begintime,midtime,endtime                           ,&
                      nselect,isel_chan(1:nselect),nflaggeo,isel_flaggeo(1:nflaggeo) ,&
                      lgeo_obs,lgeo_fg_dep,lgeo_an_dep,lgeo_bcor                     ,&
                      lgeo_obs_rms,lgeo_fg_rms,lgeo_an_rms,lgeo_bcor_rms             ,&
                      ierr)
     ENDIF
  ENDIF

!-------------------------------------------------------------------------------
! Section 10d: close scatterplot files          
!-------------------------------------------------------------------------------
  IF(l_scatter)  THEN

    iu = unit_scatter

    DO i=1,nselect
      iu = iu + 1
      CLOSE(iu)
    ENDDO

  ENDIF

  PRINT*,'End of sat_monitor.f90'
  PRINT*

!-------------------------------------------------------------------------------
END PROGRAM sat_monitor

