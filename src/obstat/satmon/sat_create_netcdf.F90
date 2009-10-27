! Program to create netCDF templates for monitoring programs
!-------------------------------------------------------------------------------

PROGRAM sat_create_netcdf
!-------------------------------------------------------------------------------
!
! Description:
!   Program to create (empty) netCDF files for the satellite monitoring.
!   The same specifications(selections) as for sat_monitor are used.
!
! History:
! Version    Date        Name
! ---------- ----------  ----
! ! Original   < July 2001 Christina K"opken and Antje Dethof
! 3 July 2001	Niels Bormann:		Introduced mode switch and AMVs
! 12 July 2001	Christina K"opken:	Option to use external bias corr.
! 3 Sept 2001	Christina K"opken	Option for selection of quality
!					control levels in sat_monitor (sat_qc)
! 8 Nov  2001	Niels Bormann:		Altered time things, allowing more 
!                          		flexible control of monitoring interval through
!                          		lgeo_tslot & tslot_h. Adjusted all reading & output
!                          		routines accordingly.
! 14 Dec 2001	Christina Koepken: 	rename class to class_sat to
!                          		avoid confusion
! 1 Feb 2002	Niels Bormann: 		Port to IBM/rs6000
! 10 Feb 2003	Pauline Butterworth: 	maxsurf increased to 4
! 8 May 2003	Jonathan Smith:		moved maxchan declaration to mod_sat_common
! 22 July 2004	Gerald van der Grijn	mode, expver, class_sat, file_in, c_sat_qcLEN=80 --> LEN=120
! Jan. 2005	Gerald van der Grijn	added flag dimension to hov and geo netCDF
! Nov. 2008 Mohamed DAHOUI : The declaration of sat_qc moved to mod_sat_common with use of pointers 
!                            Use of L_ALLSKY key to distinguish between All sky and Clear Sky MWimg
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:    
!-------------------------------------------------------------------------------

USE  mod_sat_create_netcdf
 
USE  mod_sat_common, ONLY : maxchan,maxflag     ! maximal number of channels/levels for one single measurement

USE  mod_sat_monitor, ONLY : init_sat_info_files  ,& ! initialize info on satellite
                             set_lev_boundaries ,& !set level boundaries for o3
                             nchan          ,& ! maximal number of channels/levels
                             cname_sat      ,& ! name of satellite
                             cname_instr    ,& ! name of satellite instrument
                             init_var       ,& ! sub : initialize fixed variables
                             nlon,nlat      ,& ! number lat/lon lines in geo grid
                             rwest,rnorth   ,& ! position of grid grid
                             dlon,dlat      ,& ! resolution of geo grid
                             dlat_h         ,& ! resolution of hov grid
                             max_satqc      ,& ! numberof QC's in sat_monitor
                             file_nc_hist   ,& ! NetCDF file : history
                             file_nc_hov    ,& ! NetCDF file : hovmueller
                             file_nc_geo_w  ,& ! NetCDF file : geo means, weekly
                             file_nc_geo_m  ,& ! NetCDF file : geo means, monthly
                             file_nc_histo     ! NetCDF file : histogram

!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

IMPLICIT NONE

! Local parameters:
!--------------
  INTEGER, PARAMETER  ::  &
    maxsurf=4  ,          &! maximal number of surface types for one single measurement
    maxarea=15 ,          &! maximal number of bands/areas for history file output
    max_alldata_flag=10    ! maximal number of flag types for count off all obs (no qc)

! 1. Steering parameters (namelist input)
!----------------------------------------
  INTEGER :: &
    satellite            ,&! satellite to treat
    sensor               ,&! instrument to treat
    codetype             ,&! subtype of data
    tslot_h              ,&! Length [h] of the monitoring interval
    midtime              ,&! Mid time of monitoring interval (yyyymmddhh), shifted 
                           ! towards later time for odd interval hours
    nselect              ,&! number of channels/levels to treat
    isel_chan(maxchan)   ,&! list of channels/levels to treat
!  arrays for history files
    nsurf                ,&! number of surface types to treat (1=all,2=land,3=sea,4=sea-ice)
    isel_surf(maxsurf)   ,&! list of surface types to treat
    narea                ,&! number of bands/areas to treat
    isel_area(maxarea)   ,&! list of bands/areas to treat
    nflaghist            ,&! number of bands/areas to treat (for hist files)
    isel_flaghist(maxflag),&! list of bands/areas to treat (for hist files)
                           ! 1=active, 2=all, 3=not active, 4=fg rej, 5=used,
                           ! 6=varqc rej, 7=blacklisted, 8=failed
!  arrays for geographical files	   
    nflaggeo             ,&! same as above but for geo files
    isel_flaggeo(maxflag),&
!  arrays for hovmoeller files
    nflaghov             ,&! same as above but for hov files
    isel_flaghov(maxflag)
    
  LOGICAL   ::  &  
    l_inter      ,&! switch for intepolation of output to 'standard' pressure levels
    l_odb        ,&! switch for ODB or not ODB
    l_history    ,&! switch for creation of history file
    l_hov        ,&! switch for creation of hovmoeller lat-time fil
    l_geomean    ,&! switch for creation of geo means file
    l_histo      ,&! switch for creation of histogram file
    l_scatter    ,&! switch for creation of scatterplot file
    lgeo_weekly  ,&! switch for creation of weekly file of geographical means
    lgeo_monthly ,&! switch for creation of monthly file of geographical means
    lgeo_tslot   ,&! switch for creation of weekly/monthly file of geo means for each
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
    
  REAL ::   &
    pres_t(maxchan) ,&!  Pressure at top of layer/level to monitor
    pres_b(maxchan)   !  Pressure at bottom of layer/level to monitor

  REAL, ALLOCATABLE ::   &
    lev_t(:) ,& !  Pressure at top of layer/level to monitor (selected)
    lev_b(:)    !  Pressure at bottom of layer/level to monitor (selected)

  REAL :: &
    lon_west(maxarea)  ,&! western longitude of area/band for history file output
    lon_east(maxarea)  ,&! eastern longitude of area/band for history file output
    lat_north(maxarea) ,&! northern latitude of area/band for history file output
    lat_south(maxarea)   ! southern latitude of area/band for history file output

  CHARACTER (LEN=120):: &
    mode            ,&! Monitoring mode (one of 'o3','temp','pwc','amv_speed','meteo',...)
    expver          ,&! Experiment ID
    class_sat           ,&! experiment class_sat (e4,od,rd)
    file_in         ,&! fb input file or ECMA
    c_sat_qc(maxflag)  ! comment string for QC done in sat-monitor

! Namelists:
!-----------
  NAMELIST /input/satellite,sensor,codetype,file_in,expver   ,&
    class_sat,mode,l_odb,l_bcor_ext,l_allsky
  NAMELIST /time_average/lgeo_weekly,lgeo_monthly,lgeo_tslot,midtime,tslot_h
  NAMELIST /surface_type/nsurf,isel_surf
  NAMELIST /output_type/l_history,l_hov,l_geomean,l_histo,l_scatter
  NAMELIST /history_type/lh_fg_dep,lh_an_dep
  NAMELIST /history_area/narea,lon_west,lon_east,lat_north,lat_south
  NAMELIST /geo_means/lgeo_obs,lgeo_fg_dep,lgeo_an_dep,lgeo_bcor  ,&
                      lgeo_obs_rms,lgeo_fg_rms,lgeo_an_rms,lgeo_bcor_rms
  NAMELIST /hov_lat/lhov_obs,lhov_fg_dep,lhov_an_dep,lhov_bcor,&
                    lhov_obs_rms,lhov_fg_rms,lhov_an_rms,lhov_bcor_rms
  NAMELIST /sel_lev/nselect,isel_chan,l_inter,pres_t,pres_b
  NAMELIST /sel_flaghist/nflaghist,isel_flaghist
  NAMELIST /sel_flaggeo/nflaggeo,isel_flaggeo
  NAMELIST /sel_flaghov/nflaghov,isel_flaghov


!Variables for main program:
!---------------------------
  INTEGER         :: &
    n_sat_qc        ,&! number of qc's in sat-monitor (for treated satellite)
    i               ,&! loop index
    ierr,iallo        ! error flags

!-------------------------------------------------------------------------------
! Begin program sat_create_netcdf
!-------------------------------------------------------------------------------
 WRITE(0,*) 'Begin of sat_create_netcdf.f90'

!-------------------------------------------------------------------------------
! Section 1: Set definition variables and steering parameters (from namelist)
!-------------------------------------------------------------------------------
! Section 1a: Set fixed global variables and defaults for namelist parameters
!-------------------------------------------------------------------------------
  WRITE(0,*) "Call: init_var"
  CALL init_var(satellite,sensor,codetype,mode,file_in,l_odb  ,&
       expver,class_sat,l_bcor_ext,l_allsky                             ,&!NAMELIST input
       maxsurf,maxchan,maxarea,maxflag                            		,&
       nsurf,isel_surf                                            		,&!NAMELIST surface_type
       l_history,l_hov,l_geomean,l_histo,l_scatter                		,&!NAMELIST output_type
       narea,lon_west,lon_east,lat_north,lat_south                		,&! NAMELIST history_area
       lh_fg_dep,lh_an_dep                                        		,&!NAMELIST history_type
       lgeo_obs,lgeo_fg_dep,lgeo_an_dep,lgeo_bcor                 		,&!NAMELIST geo_means
       lgeo_obs_rms,lgeo_fg_rms,lgeo_an_rms,lgeo_bcor_rms         		,&!NAMELIST geo_means
       lhov_obs,lhov_fg_dep,lhov_an_dep,lhov_bcor                 		,&!NAMELIST hov_lat
       lhov_obs_rms,lhov_fg_rms,lhov_an_rms,lhov_bcor_rms                       ,&!NAMELIST hov_lat       
       nselect,isel_chan,l_inter,pres_t,pres_b                     		,&!NAMELIST sel_lev
       nflaghist,isel_flaghist                                                  ,&!NAMELIST sel_flaghist
       nflaggeo,isel_flaggeo                                                    ,&!NAMELIST sel_flaggeo
       nflaghov,isel_flaghov                                                    ,&!NAMELIST sel_flaghov
       lgeo_weekly,lgeo_monthly,lgeo_tslot,midtime,tslot_h)                       !NAMELIST time_average
  WRITE(0,*) "Back in: sat_create_netcdf"
!-------------------------------------------------------------------------------
! Section 1b: Read namelist input parameters
!-------------------------------------------------------------------------------
  WRITE(0,*) "Reading input....."
  READ(*,input,END=10)
10 CONTINUE
!  WRITE(*,input)

  IF(class_sat == 'E4' ) class_sat='e4'
  IF(class_sat == 'RD' .or. class_sat == 'Rd' .or. class_sat =='rD') class_sat='rd'
  IF(class_sat == 'OD' .or. class_sat == 'Od' .or. class_sat =='oD') class_sat='od'

  READ(*,sel_lev,END=11)
11 CONTINUE
  IF (nselect == 0) THEN
    WRITE(0,*) 'sat_create_netcdf: No channel/level selected for output !!'
    CALL EXIT(1)
  ENDIF
  isel_chan(nselect+1:maxchan)=0
!  WRITE(*,sel_lev)

  READ(*,time_average,END=12)
12 CONTINUE
!  WRITE(*,time_average)

  READ(*,output_type,END=13)
13 CONTINUE
!  WRITE(*,output_type)

  READ(*,history_type,END=14)
14 CONTINUE
!  WRITE(*,history_type)

  READ(*,history_area,END=15)
15 CONTINUE
  lon_west(narea+1:maxarea)=0
  lon_east(narea+1:maxarea)=0
  lat_north(narea+1:maxarea)=0
  lat_south(narea+1:maxarea)=0
!  WRITE(*,history_area)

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

PRINT *,"Finished reading input"
!-------------------------------------------------------------------------------
! Section 2: Define parameters depending on input
!-------------------------------------------------------------------------------
! Define midtime here.
!  midtime = date_hourly
  n_sat_qc=maxflag
  CALL init_sat_info_files(mode,satellite,sensor,codetype,class_sat,l_inter,pres_t,pres_b,l_allsky, &
                           n_sat_qc,c_sat_qc)
  max_satqc=n_sat_qc

  ALLOCATE (lev_t(nselect), STAT=iallo ) ; ierr = ierr + iallo
  ALLOCATE (lev_b(nselect), STAT=iallo ) ; ierr = ierr + iallo
  
  IF ( TRIM(mode) /= 'airs' .AND. TRIM(mode) /= 'iasi' ) THEN  
    CALL set_lev_boundaries(mode,satellite,sensor                     ,&
                          l_inter, isel_chan(1:nselect)               ,&
                          pres_t(1:nchan),pres_b(1:nchan),lev_t,lev_b ,&
                          ierr)
  END IF

!-------------------------------------------------------------------------------
! Section 3: Create netCDF file(s) for treated satellite/instrument
!-------------------------------------------------------------------------------

  IF(l_hov) THEN

    WRITE(0,*)'Calling template_hov, creating file :',TRIM(file_nc_hov)
    CALL template_hov(file_nc_hov,satellite,sensor,codetype,expver,tslot_h,&
                      l_bcor_ext                                          ,&
                      nselect,isel_chan,midtime,dlat_h                    ,&
                      nflaghov,isel_flaghov                               ,&		      
                      lhov_obs,lhov_fg_dep,lhov_an_dep,lhov_bcor          ,&
		      lhov_obs_rms,lhov_fg_rms,lhov_an_rms,lhov_bcor_rms  ,&
                      cname_sat,cname_instr,mode                          ,&
                      lev_t,lev_b,c_sat_qc                                ,&
                      ierr)
    IF (ierr /= 0) THEN
      PRINT *,'sat_create_netcdf: Error in creating Hovmoeller netcdf file'
      CALL EXIT(1)
    ENDIF

  ENDIF

  IF (l_geomean) THEN

      IF (lgeo_weekly) THEN
         WRITE(0,*) 'Calling template_geo, creating weekly file :',TRIM(file_nc_geo_w)
         CALL template_geo(file_nc_geo_w,satellite,sensor,codetype,expver    ,&
                           midtime,tslot_h,l_bcor_ext                        ,&
                           nselect,isel_chan,lgeo_tslot                      ,&
			   nflaggeo,isel_flaggeo                             ,&
                           lgeo_obs,lgeo_fg_dep,lgeo_an_dep,lgeo_bcor        ,&
                           lgeo_obs_rms,lgeo_fg_rms,lgeo_an_rms,lgeo_bcor_rms,&
                           rwest,rnorth,dlon,dlat,nlon,nlat                  ,&
                           cname_sat,cname_instr,mode                        ,&
                           lev_t,lev_b,c_sat_qc                              ,&
                           ierr)
         IF (ierr /= 0) THEN
           PRINT *,'sat_create_netcdf: Error in creating netcdf file for weekly means on geo grid'
           CALL EXIT(1)
         ENDIF
      ENDIF
      IF (lgeo_monthly) THEN
         WRITE(0,*) 'Calling template_geo, creating monthly file :',TRIM(file_nc_geo_m)
         CALL template_geo(file_nc_geo_m,satellite,sensor,codetype,expver    ,&
                           midtime,tslot_h,l_bcor_ext                        ,&
                           nselect,isel_chan,lgeo_tslot                      ,&
			   nflaggeo,isel_flaggeo                             ,&
                           lgeo_obs,lgeo_fg_dep,lgeo_an_dep,lgeo_bcor        ,&
                           lgeo_obs_rms,lgeo_fg_rms,lgeo_an_rms,lgeo_bcor_rms,&
                           rwest,rnorth,dlon,dlat,nlon,nlat                  ,&
                           cname_sat,cname_instr,mode                        ,&
                           lev_t,lev_b,c_sat_qc                              ,& 
                           ierr)
         IF (ierr /= 0) THEN
           PRINT *,'sat_create_netcdf: Error in creating netcdf file for monthly means on geo grid'
           CALL EXIT(1)
         ENDIF
      ENDIF

      IF (.not.lgeo_weekly .and. .not.lgeo_monthly) THEN
         PRINT *,'sat_create_netcdf: error in input namelist : choose lgeo_weekly, lgeo_monthly for l_geomean !'
         CALL EXIT(1)
      ENDIF

  ENDIF
  
  IF(l_history) THEN

    WRITE(0,*) 'Calling template_hist, creating file :',TRIM(file_nc_hist)
    CALL template_hist(file_nc_hist,satellite,sensor,codetype,expver    ,&
                      tslot_h,midtime,l_bcor_ext                        ,&
                      nselect,isel_chan,narea,nsurf,isel_surf           ,&
                      max_alldata_flag,nflaghist,isel_flaghist          ,&
                      lon_west,lon_east,lat_north,lat_south             ,&
                      lh_fg_dep,lh_an_dep                               ,&
                      cname_sat,cname_instr,mode                        ,&
                      lev_t,lev_b,c_sat_qc                          	,&
                      ierr)
    IF (ierr /= 0) THEN
      PRINT *,'sat_create_netcdf: Error in creating History netcdf file'
      CALL EXIT(1)
    ENDIF

  ENDIF

  WRITE(0,*) 'End of sat_create_netcdf.f90'
  PRINT*
!-------------------------------------------------------------------------------
END PROGRAM sat_create_netcdf
