
! Module for reading satellite feedback, extracting monitoring info into files
!-------------------------------------------------------------------------------

MODULE mod_sat_create_netcdf

!-------------------------------------------------------------------------------
!
! Description:
!    The module contains subroutines for the generation of netCDF files
!
!    Subroutines :
!      template_hov
!      template_geo 
!      template_hist  
!    
! Authors : Antje Dethof & Christina K"opken , std@ecmwf.int
!                                              stc@ecmwf.int
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20001107   Antje Dethof
!                       Christina K"opken
!            20010625   Niels Bormann:    Introduced "mode" switch, to replace
!                         l_o3, l_meteo, l_noaa, l_dmsp; introduced AMVs
!            20010712   Christina K"opken: introduction of l_bcor_ext to use
!                          bias correction not from FB but from external source
!            20010903   Christina K"opken: introduction of option for selection
!                          of quality control levels (put comment in netCDF files)
!            20011108   Niels Bormann: Altered time things, allowing more 
!                          flexible control of monitoring interval through
!                          lgeo_tslot & tslot_h. Adjusted all template
!                          routines accordingly.
!            20020704   Antje Dethof: Included mode PWC and TEMP, to account for
!                          satellite retrievals of integrated water vapour and
!                          temperature from ENVISAT (GOMOS,MIPAS) and UARS (MLS)
!            20030407   Jonathan Smith : added 'airs' mode (same as 'noaa', .. .)
!            20040723   Gerald van der Grijn: added EARS mode (same as 'noaa', .. .)
!            20040729   Antje Dethof: added o3knmi mode (same as 'o3')
!            20050127   Gerald van der Grijn: added flag dim. for hov and geo netCDF
!            200503     Gerald van der Grijn: added mode 'tcwv'
!            200504     Gerald van der Grijn: added mode 'dmsprainy'
!            200508     Vanda Costa Bechtold: added mode 'o3msg' 
!            200604     Gerald van der Grijn: added mode 'gpsro'
!            200604     Niels Bormann           Added new modes 'amsre','tmi','ssmis'
!            200804     Mohamed DAHOUI          Added new modes 'tcwvamsre','tcwvtmi','tcwvssmis','rainyamsre','rainytmi' and 'rainyssmis'
!            200807     Mohamed DAHOUI          Added new mode 'meris'
!            200905     Mohamed DAHOUI          Added new modes for scatterometer data
!            200905     MOhamed DAHOUI	 		Added new mode for windsat
!            200907     MOhamed DAHOUI	 		Added new mode for slmoist
!            201001     MOhamed DAHOUI	 		Added new modes for IRAS, MWTS and MWHS
!
! Code Description:
! Language: Fortran 90.
! Software Standards: "European Standards for Writing and
! Documenting Exchangeable Fortran 90 Code".
!===============================================================================
!
! Declarations:
!
! Modules used: 
!===============================================================================

!-------------------------------------------------------------------------------
! Local declarations     ( variables needed by several module procedures )
!===============================================================================

USE mod_netcdf

IMPLICIT NONE

!-------------------------------------------------------------------------------
! Parameters, scalars, fields for data input subroutines
!-------------------------------------------------------------------------------
  INTEGER, PARAMETER  :: iundef=-9999
  REAL, PARAMETER     :: rundef=-9999.
  REAL, PARAMETER     :: miss_nc=1.e20

!-------------------------------------------------------------------------------
! End of declarations.    Public and private subroutines :
!-------------------------------------------------------------------------------

CONTAINS

! Module procedure for creating a netCDF file for Ozone product monitoring
!-------------------------------------------------------------------------------

SUBROUTINE template_hov(file_net,satellite,sensor,codetype,expver,tslot_h  ,&
                      l_bcor_ext                                           ,&
                      nselect,isel_chan,midtime,dlat_h                     ,&
                      nflag,isel_flag                                      ,&
                      lhov_obs,lhov_fg_dep,lhov_an_dep,lhov_bcor           ,&
                      lhov_obs_rms,lhov_fg_rms,lhov_an_rms,lhov_bcor_rms   ,&
                      cname_sat,cname_instr,mode                           ,&
                      lev_t,lev_b,c_sat_qc                                 ,&
                      ierr)
!-------------------------------------------------------------------------------
!
! Description:
! Creates a hovmoeller netcdf template   
!
!   Namelist parameters used:
!
! Method:
!
! Author : Antje Dethof
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Original   200010??   Antje Dethof
!            20010625   Niels Bormann:      Introduced "mode" switch & AMVs
!            20010903   Christina K"opken:  Introduced comment for QC selection
!            20011108   Niels Bormann:      More flexible time interval
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:
!-------------------------------------------------------------------------------
!===============================================================================

IMPLICIT NONE

! 1. Steering parameters (namelist input)
!----------------------------------------
  INTEGER, INTENT(IN) :: &
    satellite          ,&! satellite to treat
    sensor             ,&! instrument to treat
    codetype           ,&! subtype of data
    nselect            ,&! number of channels/levels to treat
    isel_chan(nselect) ,&! list of channels/levels to treat
    nflag              ,&! number of IFS flags to treat
    isel_flag(nflag)   ,&! list of IFS flags to treat
    tslot_h            ,&! Length [h] of monitoring interval
    midtime              ! Mid-time (yyyymmddhh) of monitoring interval

  LOGICAL, INTENT(IN) :: &
    l_bcor_ext      ,&! flag that bcor value derived with external coefficients
    lhov_obs        ,&! output of mean observations in hovmoeller file
    lhov_fg_dep     ,&! output of mean first guess departures in hovmoeller file
    lhov_an_dep     ,&! output of mean analysis departures in hovmoeller file
    lhov_bcor       ,&! output of mean bias correction in hovmoeller file
    lhov_obs_rms    ,&! output of mean observations in hovmoeller file
    lhov_fg_rms     ,&! output of mean first guess departures in hovmoeller file
    lhov_an_rms     ,&! output of mean analysis departures in hovmoeller file
    lhov_bcor_rms     ! output of mean bias correction in hovmoeller file
        
  CHARACTER (LEN=*), INTENT(IN)   :: &
    mode          ,&! Mode of monitoring 
    expver        ,&! experiment ID
    cname_sat     ,&! name of satellite
    cname_instr   ,&! name of satellite
    c_sat_qc(:)     ! comment for satqc flags

  REAL, INTENT(IN) :: & 
    dlat_h        ,&! latitude grid resolution for Hovmoeller plots
    lev_t(nselect),&! Pressure at top of layer/level to monitor (selected)
    lev_b(nselect)  ! Pressure at bottom of layer/level to monitor (selected)

  INTEGER, INTENT(OUT) :: &
    ierr            ! error flag

! 2. NetCDF parameters
!--------------------------------
  INTEGER, PARAMETER :: &  
   time_len   = NF_UNLIMITED ,&! dimension length
   nvdims_time = 1 ,&! rank (number of dims) for dates
   nvdims_axes = 1 ,&! rank (number of dims) for lat/lev
   nvdims_field = 4  ! rank (number of dims) for fields 

  INTEGER :: &  
    nlat_h       ,&! dimension length
    iret         ,&! error status return
    ncid         ,&! netCDF id
    id_lat       ,&! pointers for dimension info (global)
    id_level     ,&! pointers for dimension info (global)
    id_flag      ,&! pointers for dimension info (global)
    id_time      ,&! pointers for dimension info (global)
    varid_lat    ,&! variable ids
    varid_lev    ,&! variable ids
    varid_flag   ,&! variable ids
    varid_t      ,&! variable ids
    varid_date   ,&! variable ids
    varid_num    ,&! variable ids
    varid_obs    ,&! variable ids
    varid_fg_dep ,&! variable ids
    varid_an_dep ,&! variable ids
    varid_bcor   ,&! variable ids
    varid_obs_rms,&! variable ids
    varid_fg_rms ,&! variable ids
    varid_an_rms ,&! variable ids
    varid_bcor_rms ! variable ids

  INTEGER :: &
    vdims_axes(nvdims_axes)   ,&!variable shapes
    vdims_time(nvdims_time)   ,&!variable shapes
    vdims_field(nvdims_field) ,&!variable shapes
    i,j,k                       !loop indices

  REAL, PARAMETER :: &
    rnorth=90.  ! northern edge of grid

  CHARACTER (LEN=80) :: &
    file_net   ,&! name of netcdf file
    title      ,&! title of netcdf file
    datatype   ,&! datatype info in netcdf file
    cunit      ,&! character string for units of field
    cunit_dep    ! character string for units of departures
  
  CHARACTER (LEN=250) :: &
    cname      ,&! name of field
    cname2     ,&! addendum to the above    
    cdummy       ! string for whatever usage
  
  INTEGER, ALLOCATABLE, DIMENSION(:) :: &
    level      ,&!data variables
    flag         !data variables

  REAL, ALLOCATABLE, DIMENSION(:) :: &
    lat          !data variables
  
!-------------------------------------------------------------------------------
! Begin subroutine template_hov  
!-------------------------------------------------------------------------------
  ierr=0
!-------------------------------------------------------------------------------
! Section 1: Setup
!-------------------------------------------------------------------------------
! Section 1a: Titles, satellite dependent setup
!-------------------------------------------------------------------------------
  datatype='Hovmoeller time-latitude'
  title='Title'

  SELECT CASE (TRIM(mode))
  CASE ('noaa','dmsp','geos','ssmi','airs','amsre','tmi','ssmis','iasi','windsat','iras','mwhs','mwts')
     title='Statistics for Radiances from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('ears')
     title='Statistics for Radiances (EARS) from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('pacrars')
     title='Statistics for Radiances (Pacific-RARS) from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('o3','o3msg')
     title='Statistics for Ozone from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('o3knmi')
     title='Statistics for Ozone from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)//' (KNMI)'
  CASE ('pwc')
     title='Statistics for Water vapour from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('temp')
     title='Statistics for Temperature from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('amv_speed')
     title='Statistics for AMV speed from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('amv_dir')
     title='Statistics for AMV dir from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('amv_u')
     title='Statistics for AMV u from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('amv_v')
     title='Statistics for AMV v from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('amv_vd')
     title='Statistics for AMV VD from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('scatt_speed')
     if (TRIM(cname_instr) == '') then
       title='Statistics for SCAT speed from '//TRIM(cname_sat)
     else
       title='Statistics for SCAT speed from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
     endif
  CASE ('scatt_dir')
     if (TRIM(cname_instr) == '') then
       title='Statistics for SCAT dir from '//TRIM(cname_sat)
     else
       title='Statistics for SCAT dir from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
     endif
  CASE ('scatt_u')
     if (TRIM(cname_instr) == '') then
       title='Statistics for SCAT u from '//TRIM(cname_sat)
     else
       title='Statistics for SCAT u from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
     endif
  CASE ('scatt_v')
     if (TRIM(cname_instr) == '') then
       title='Statistics for SCAT v from '//TRIM(cname_sat)
     else
       title='Statistics for SCAT v from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
     endif
  CASE ('scatt_vd')
     if (TRIM(cname_instr) == '') then
       title='Statistics for SCAT VD from '//TRIM(cname_sat)
     else
       title='Statistics for SCAT VD from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
     endif
  CASE ('dbamv_speed')
     title='Statistics for AMV speed from DB '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('dbamv_dir')
     title='Statistics for AMV dir from DB '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('dbamv_u')
     title='Statistics for AMV u from DB '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('dbamv_v')
     title='Statistics for AMV v from DB '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('dbamv_vd')
     title='Statistics for AMV VD from DB '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('tcwv','tcwvamsre','tcwvtmi','tcwvssmis','meris')
     title='Statistics for Total Column Water Vapour from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('dmsprainy','rainyamsre','rainytmi','rainyssmis')
     title='Statistics for Rain Affected Microwave Radiances from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('gpsro')
     title='Statistics for Bending Angles from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('slmoist')
     title='Statistics for Soil Moisture from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  END SELECT

!-------------------------------------------------------------------------------
! Section 1b: Dimension variables setup
!-------------------------------------------------------------------------------
  nlat_h = 180./dlat_h
  
  ALLOCATE(level(nselect))
  DO i = 1,nselect  
    level(i) = isel_chan(i)
  ENDDO

  ALLOCATE(flag(nflag))
  DO i = 1,nflag
    flag(i) = isel_flag(i)
  ENDDO

  ALLOCATE(lat(nlat_h))
  DO i = 1,nlat_h
    lat(i) = rnorth - (2*i-1)*dlat_h*0.5
  ENDDO

!-------------------------------------------------------------------------------
! Section 2: create netcdf file
!-------------------------------------------------------------------------------
! Section 2a: enter define mode
!-------------------------------------------------------------------------------
  iret = nf_create(TRIM(file_net), NF_CLOBBER, ncid)  
  call check_err(iret)

!-------------------------------------------------------------------------------
! Section 2b: define global attributes
!-------------------------------------------------------------------------------
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'Datatype',  LEN_TRIM(datatype),datatype)
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'title',     LEN_TRIM(title),   title)
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'expver',    LEN_TRIM(expver),  expver)
  iret = nf_put_att_int(ncid,  NF_GLOBAL, 'satellite', NF_INT, 1,         satellite)
  iret = nf_put_att_int(ncid,  NF_GLOBAL, 'sensor',    NF_INT, 1,         sensor)
  iret = nf_put_att_int(ncid,  NF_GLOBAL, 'codetype',  NF_INT, 1,         codetype)
  iret = nf_put_att_int(ncid,  NF_GLOBAL, 'nlat',      NF_INT, 1,         nlat_h)
  iret = nf_put_att_int(ncid,  NF_GLOBAL, 'nlev',      NF_INT, 1,         nselect)
  iret = nf_put_att_int(ncid,  NF_GLOBAL, 'levels',    NF_INT, nselect,   isel_chan)
  iret = nf_put_att_int(ncid,  NF_GLOBAL, 'nflag',     NF_INT, 1,         nflag)
  iret = nf_put_att_int(ncid,  NF_GLOBAL, 'flag_types',NF_INT, nflag,     isel_flag)
  IF (TRIM(mode) == 'airs' .or. TRIM(mode) == 'iasi' ) THEN 
    cname='1=all,2=clear,3=used,4=varqc rejected,5=blacklisted,'// &
          '6=fg rejected,7=not active,8=failed' 
  ELSE
    cname='1=all,2=active,3=used,4=varqc rejected,5=blacklisted,'// &
        '6=fg rejected,7=not active,8=failed' 
  END IF
  k=SIZE(c_sat_qc)
  DO i=1,k
     WRITE(cdummy,'(a1,i2,a1,a)') ',',10+i,'=',TRIM(c_sat_qc(i))
     cname=TRIM(cname)//TRIM(cdummy)
  ENDDO
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'flag_types_info', LEN_TRIM(cname),cname)
  call check_err(iret)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'date_start', NF_INT, 1, midtime)
  call check_err(iret)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'date_end', NF_INT, 1, 0)
  call check_err(iret)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'time_increment', NF_INT, 1, tslot_h)
  call check_err(iret)
  IF (l_bcor_ext) THEN
    cname='bcor values: regression with external coefficients and predictors from fb'
    iret = nf_put_att_text(ncid, NF_GLOBAL, 'comment1', LEN_TRIM(cname),cname)
    call check_err(iret)
  ENDIF
  print*,'global attr created'

!-------------------------------------------------------------------------------
! Section 2c: define dimensions
!-------------------------------------------------------------------------------
  iret = nf_def_dim(ncid, 'lat', nlat_h, id_lat)
  call check_err(iret)
  iret = nf_def_dim(ncid, 'level', nselect, id_level)
  call check_err(iret)
  iret = nf_def_dim(ncid, 'flag', nflag, id_flag)
  call check_err(iret)
  iret = nf_def_dim(ncid, 'time', time_len, id_time)
  call check_err(iret)
  print*,'dimensions defined '
!-------------------------------------------------------------------------------
! Section 2d: define dimension variables
!-------------------------------------------------------------------------------
  cname='Latitudes'
  vdims_axes(1) = id_lat
  iret = nf_def_var(ncid, 'lat', NF_REAL, nvdims_axes, vdims_axes,varid_lat)
  call check_err(iret)

  cname='Selected Channels/Levels'
  vdims_axes(1) = id_level
  iret = nf_def_var(ncid, 'level', NF_INT, nvdims_axes, vdims_axes, varid_lev)
  call check_err(iret)

  cname="Flag types"
  vdims_axes(1)=id_flag
  iret = nf_def_var(ncid, 'flag', NF_INT, nvdims_axes, vdims_axes, varid_flag)
  call check_err(iret)
  
  cname='Time'
  vdims_time(1) = id_time
  iret = nf_def_var(ncid, 'time', NF_INT, nvdims_time, vdims_time, varid_t)
  call check_err(iret)

  print*,'dimension variables defined '
!-------------------------------------------------------------------------------
! Section 2e: assign attributes for dimensions
!-------------------------------------------------------------------------------

  iret = nf_put_att_text(ncid, id_lat, 'units', 6, 'degree')
  call check_err(iret)

  iret = nf_put_att_text(ncid, id_level, 'units', 4, 'none')
  call check_err(iret)
  IF (TRIM(mode) == 'o3' .OR. TRIM(mode) == 'o3knmi' &
      .OR. TRIM(mode) =='o3msg' &
      .OR. TRIM(mode) == 'pwc' .OR. TRIM(mode) == 'temp' &
      .OR. TRIM(mode) == 'amv_vd'  &
      .OR. TRIM(mode) == 'amv_u'     .OR. TRIM(mode) == 'amv_v'  &
      .OR. TRIM(mode) == 'amv_speed' .OR. TRIM(mode) == 'amv_dir'&
      .OR. TRIM(mode) == 'scatt_vd'  &
      .OR. TRIM(mode) == 'scatt_u'     .OR. TRIM(mode) == 'scatt_v'  &
      .OR. TRIM(mode) == 'scatt_speed' .OR. TRIM(mode) == 'scatt_dir'&
      .OR. TRIM(mode) == 'dbamv_vd'                              &
      .OR. TRIM(mode) == 'dbamv_u'     .OR. TRIM(mode) == 'dbamv_v'  &
      .OR. TRIM(mode) == 'dbamv_speed' .OR. TRIM(mode) == 'dbamv_dir') THEN
    iret = nf_put_att_real(ncid, id_level, 'level_top', NF_FLOAT, nselect, lev_t)
    call check_err(iret)
    iret = nf_put_att_real(ncid, id_level, 'level_bot', NF_FLOAT, nselect, lev_b)
    call check_err(iret)
    iret = nf_put_att_text(ncid, id_level, 'level_top_units', 2, 'Pa')
    call check_err(iret)
    iret = nf_put_att_text(ncid, id_level, 'level_bot_units', 2, 'Pa')
    call check_err(iret)
  ENDIF

  iret = nf_put_att_text(ncid, varid_flag, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_flag, 'units', 4, 'none')
  call check_err(iret)

  iret = nf_put_att_text(ncid, id_time, 'long_name', 4, 'Time from start')
  call check_err(iret)
  iret = nf_put_att_text(ncid, id_time, 'units', 5, 'hours')
  call check_err(iret)

  print*,'dimension attributes defined '
!-------------------------------------------------------------------------------
! Section 2f: define field variables and attributes
!-------------------------------------------------------------------------------
  cname='Date'
  vdims_time(1) = id_time
  iret = nf_def_var(ncid, 'date', NF_INT, nvdims_time, vdims_time, varid_date)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_date, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_date, 'units', 10, 'YYYYMMDDHH')
  call check_err(iret)

  vdims_field(1) = id_lat
  vdims_field(2) = id_level
  vdims_field(3) = id_flag
  vdims_field(4) = id_time

  cname='Number of Observations in Average'     
  cunit='none'

  iret = nf_def_var(ncid, 'number', NF_INT, nvdims_field, vdims_field, varid_num)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_num, 'long_name', LEN_TRIM(cname),cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_num, 'units', LEN_TRIM(cunit),cunit)
  call check_err(iret)
  iret = nf_put_att_real(ncid, varid_num, 'missing_value', NF_FLOAT, 1, miss_nc)
  call check_err(iret)
  iret = nf_put_att_real(ncid, varid_num, 'scale_factor', NF_FLOAT, 1, 1.)
  call check_err(iret)

  SELECT CASE (TRIM(mode))
  CASE ('o3','o3knmi','o3msg','pwc','tcwv','tcwvamsre','tcwvtmi','tcwvssmis','meris')
    cunit = 'kg/m2'
    cunit_dep = 'kg/m2'
    cname2 = ''
  CASE ('temp')
    cunit = 'K'
    cunit_dep = 'K'
    cname2 = ''
  CASE ('slmoist')
    cunit = 'm3/m3'
    cunit_dep = 'm3/m3'
    cname2 = ''
  CASE ('noaa','geos','dmsp','dmsprainy','rainyamsre','rainytmi','rainyssmis', &
      & 'airs','ears','pacrars','amsre','tmi','ssmi','ssmis','iasi','windsat', &
      & 'iras','mwhs','mwts')
    cunit = 'K'
    cunit_dep = 'K'
    cname2 = ''
  CASE ('amv_speed','amv_vd','amv_u','amv_v','dbamv_speed','dbamv_vd','dbamv_u','dbamv_v')
    cunit = 'm/s'
    cunit_dep = 'm/s'
    cname2 = ''
  CASE ('scatt_speed','scatt_vd','scatt_u','scatt_v')
    cunit = 'm/s'
    cunit_dep = 'm/s'
    cname2 = ''
  CASE ('amv_dir','dbamv_dir','scatt_dir')
    cunit = 'deg'
    cunit_dep = 'deg'
    cname2 = ''
  CASE ('gpsro')
    cunit = 'none'
    cunit_dep = 'none'
    cname2 = '(normalised)'
  END SELECT

  IF (lhov_obs) THEN
    cname='Zonal mean observation '//TRIM(cname2)

    iret = nf_def_var(ncid, 'obs', NF_REAL, nvdims_field, vdims_field, varid_obs)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_obs, 'long_name', LEN_TRIM(cname), cname)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_obs, 'units', LEN_TRIM(cunit), cunit)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_obs, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_obs, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)
  ENDIF

  IF (lhov_fg_dep) THEN
    cname='Zonal mean first guess departure (OBS-FG) '//TRIM(cname2)

    iret = nf_def_var(ncid, 'fg_dep', NF_REAL, nvdims_field, vdims_field, varid_fg_dep)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_fg_dep, 'long_name', LEN_TRIM(cname), cname)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_fg_dep, 'units', LEN_TRIM(cunit_dep), cunit_dep)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_fg_dep, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_fg_dep, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)
  ENDIF

  IF (lhov_an_dep) THEN
    cname='Zonal mean analysis departure (OBS-AN) '//TRIM(cname2)

    iret = nf_def_var(ncid, 'an_dep', NF_REAL, nvdims_field, vdims_field, varid_an_dep)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_an_dep, 'long_name', LEN_TRIM(cname), cname)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_an_dep, 'units', LEN_TRIM(cunit_dep), cunit_dep)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_an_dep, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_an_dep, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)
  ENDIF

  IF (lhov_bcor) THEN
    cname='Zonal mean bias correction '//TRIM(cname2)

    iret = nf_def_var(ncid, 'bcor', NF_REAL, nvdims_field, vdims_field, varid_bcor)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_bcor, 'long_name', LEN_TRIM(cname), cname)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_bcor, 'units', LEN_TRIM(cunit), cunit)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_bcor, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_bcor, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)
  ENDIF

   IF (lhov_obs_rms) THEN
    cname='STDV of Observation '//TRIM(cname2)

    iret = nf_def_var(ncid, 'obs_stdv', NF_REAL, nvdims_field, vdims_field, varid_obs_rms)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_obs_rms, 'long_name', LEN_TRIM(cname), cname)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_obs_rms, 'units', LEN_TRIM(cunit), cunit)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_obs_rms, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_obs_rms, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)
  ENDIF

  IF (lhov_fg_rms) THEN
    cname='STDV of First Guess Departures (OBS-FG) '//TRIM(cname2)

    iret = nf_def_var(ncid, 'fg_stdv', NF_REAL, nvdims_field, vdims_field, varid_fg_rms)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_fg_rms, 'long_name', LEN_TRIM(cname), cname)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_fg_rms, 'units', LEN_TRIM(cunit_dep), cunit_dep)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_fg_rms, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_fg_rms, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)
  ENDIF

  IF (lhov_an_rms) THEN
    cname='STDV of Analysis Departures (OBS-AN) '//TRIM(cname2)

    iret = nf_def_var(ncid, 'an_stdv', NF_REAL, nvdims_field, vdims_field, varid_an_rms)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_an_rms, 'long_name', LEN_TRIM(cname), cname)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_an_rms, 'units', LEN_TRIM(cunit_dep), cunit_dep)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_an_rms, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_an_rms, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)
  ENDIF

  IF (lhov_bcor_rms) THEN
    cname='STDV of Bias Correction '//TRIM(cname2)

    iret = nf_def_var(ncid, 'bcor_stdv', NF_REAL, nvdims_field, vdims_field, varid_bcor_rms)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_bcor_rms, 'long_name', LEN_TRIM(cname), cname)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_bcor_rms, 'units', LEN_TRIM(cunit), cunit)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_bcor_rms, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_bcor_rms, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)
  ENDIF 

!-------------------------------------------------------------------------------
! Section 2g: leave define mode
!-------------------------------------------------------------------------------
  iret = nf_enddef(ncid)
  call check_err(iret)

!-------------------------------------------------------------------------------
! Section 3: store variables
!-------------------------------------------------------------------------------
! Section 3a: store lat
!-------------------------------------------------------------------------------
  iret = nf_put_var_real(ncid, id_lat, lat)
  call check_err(iret)

!-------------------------------------------------------------------------------
! Section 3b: store levels
!-------------------------------------------------------------------------------
  iret = nf_put_var_int(ncid, id_level, level)
  call check_err(iret)
  
!-------------------------------------------------------------------------------
! Section 3c: store flags
!-------------------------------------------------------------------------------
  iret = nf_put_var_int(ncid, id_flag, flag)
  call check_err(iret)
       
!-------------------------------------------------------------------------------
! Section 4: close netCDF file
!-------------------------------------------------------------------------------
  iret = nf_close(ncid)
  call check_err(iret)
  print*,'hovmoeller template generated'

  DEALLOCATE(lat)
  DEALLOCATE(level)
  DEALLOCATE(flag)
RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE template_hov
       

! Subroutine for creating empty geo means file
!-------------------------------------------------------------------------------
SUBROUTINE template_geo(file_net,satellite,sensor,codetype,expver         ,&
                        midtime,tslot_h,l_bcor_ext                        ,&
                        nselect,isel_chan,lgeo_tslot                      ,&
			nflag,isel_flag                             ,&
                        lgeo_obs,lgeo_fg_dep,lgeo_an_dep,lgeo_bcor        ,&
                        lgeo_obs_rms,lgeo_fg_rms,lgeo_an_rms,lgeo_bcor_rms,&
                        rwest,rnorth,dlon,dlat,nlon,nlat                  ,&
                        cname_sat,cname_instr,mode                        ,&
                        lev_t,lev_b,c_sat_qc                              ,& ! O3
                        ierr)
!-------------------------------------------------------------------------------
!
! Description:
!   Create a template netcdf file for mean fields on a geographical grid
!   according to the selections (channels, fields, QC...) made in the current run.
!
! Author : Christina K"opken
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20001125   Christina K"opken
!            20010625   Niels Bormann:      Introduced "mode" switch & AMVs
!            20010903   Christina K"opken:  Introduced comment for QC selection
!            20011108   Niels Bormann:      More flexible time interval
!            20030520   Jonathan Smith:     Removed most cubic, redundant, "a_*" arrays  
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:
!===============================================================================

IMPLICIT NONE

  INTEGER, INTENT(IN)    :: &
    satellite   ,&! satellite to treat
    sensor      ,&! instrument to treat
    codetype    ,&! subtype of data
    nselect     ,&! number of channels/levels to treat
    isel_chan(nselect) ,&! list of channels/levels to treat
    nflag       ,&! number of IFS flags to treat
    isel_flag(nflag),&! list of IFS flags to treat
    midtime     ,&! Mid-time (yyyymmddhh) of monitoring interval
    tslot_h     ,&! Length [h] of monitoring interval
    nlat        ,&! number of latitude lines in grid
    nlon          ! number of longitude lines in grid

  REAL,  INTENT(IN)    :: &
    dlat        ,&! grid resolution in latitude
    dlon        ,&! grid resolution in longitude
    rwest       ,&! western edge of grid
    rnorth      ,&! northern edge of grid
    lev_t(nselect),&! Pressure at top of layer/level to monitor (selected)
    lev_b(nselect)  ! Pressure at bottom of layer/level to monitor (selected)


  CHARACTER (LEN=*), INTENT(IN)   :: &
    mode           ,&! Mode of monitoring
    expver         ,&! experiment ID
    cname_sat      ,&! name of satellite
    cname_instr    ,&! name of satellite
    c_sat_qc(:)      ! comment for QC level selected for each channel

  LOGICAL, INTENT(IN) :: &
    lgeo_tslot    ,&  ! switch for separate geo mean fields for each monitoring
                      ! slot (e.g. hourly, 3 hourly...)
    lgeo_obs,lgeo_fg_dep,lgeo_an_dep  ,&  ! switches for individual fields
    lgeo_bcor                         ,&
    lgeo_obs_rms,lgeo_fg_rms          ,&
    lgeo_an_rms,lgeo_bcor_rms         ,&
    l_bcor_ext        ! set comment that bcor value derived 
                      ! from externally provided coefficients is used

  INTEGER, INTENT(OUT) ::  ierr          ! error flag

  INTEGER              ::   &
    begintime   ,&! Begin time (yyyymmddhh) of monitoring interval
    endtime     ,&! End-time (yyyymmddhh) of monitoring interval
    yy1,yy2     ,&! variable for year
    mm1,mm2     ,&! variable for month
    dd1,dd2     ,&! variable for day
    hh1,hh2     ,&! variable for hour
    i,k           ! loop indices

  REAL, ALLOCATABLE, DIMENSION(:)         :: &
    rlon       ,&! array with longitudes of grid (middle of grid square)
    rlat         ! array with latitudes of grid (middle of grid square)

  REAL, ALLOCATABLE, DIMENSION(:,:,:,:)   ::  &    ! WAS DIMENSION(nselect,nlat,nlon) 
    a_number                    ! array for the mean and rms fields per channel/lat/lon
    !a_obs       ,&!
    !a_fg_dep    ,&!
    !a_an_dep    ,&!
    !a_bcor      ,&!
    !a_obs_rms   ,&!
    !a_fg_dep_rms,&!
    !a_an_dep_rms,&!
    !a_bcor_rms    !

! 2. NetCDF parameters defining dimensions of fields
!----------------------------------------------------
  INTEGER, PARAMETER :: &  
    nvdims_time = 1    ,&! rank (n of dimensions) for dates
    nvdims_axes = 1    ,&! rank (n of dimensions) for axes
    nvdims_ntot = 3    ,&! rank (n of dimensions) for total number of obs
    nvdims_field = 4     ! rank (n of dimensions) for geo fields

! 2a. NetCDF variables/pointers defining positions etc. of fields
!-----------------------------------------------------------------
  CHARACTER (LEN=80) :: &
    file_net   ,&! name of netcdf file
    datatype   ,&! datatype info in netcdf file
    title      ,&! title of netcdf file
    cunit      ,&! character string for units of fields
    cunit_dep    ! character string for units of departures

  CHARACTER (LEN=240) :: &
    cname      ,&! title of field to write to netcdf file
    cname2     ,&! addendum to the above
    cdummy       ! string for whatever usage
    
  INTEGER :: &  
    ncid       ,&! netCDF id
    iret       ,&! error status return
    id_lon     ,&! pointers for dimension information longitude (global)
    id_lat     ,&! pointers for dimension information latitude (global)
    id_nchan   ,&! pointers for dimension information channels (global)
    id_flag    ,&! pointers for dimension information flags (global)
    id_ntime   ,&! pointers for dimension information times (global)
    vdims_time(nvdims_time)  ,&! dimensions infos for time
    vdims_axes(nvdims_axes)  ,&! dimensions infos for lat/lon axes
    vdims_field(nvdims_field),&! dimensions infos for fields
    start(nvdims_field)      ,&! indices to start of field relative to pointer
    count(nvdims_field)      ,&! number of values in each dimension of field

    dimsiz_time   = NF_UNLIMITED ,&! dimension length
    varid_t       ,&! pointer to times array
    varid_ntot    ,&! pointer to totl number of data array
    varid_lon     ,&! pointer to longitudes array
    varid_lat     ,&! pointer to latitudes array
    varid_chan    ,&! pointer to stored channel array
    varid_flag    ,&! pointer to stored flag array
    varid_num     ,&! pointer to grid with number of data
    varid_obs     ,&! pointer to grid with obs
    varid_fg_dep  ,&! pointer to grid with FG departures
    varid_an_dep  ,&! pointer to grid with analysis departures
    varid_bcor    ,&! pointer to grid with bias cirrections
    varid_obs_rms ,&! pointer to grid with rms of obs
    varid_fg_rms  ,&! pointer to grid with rms of FG departures
    varid_an_rms  ,&! pointer to grid with rms of analysis departures
    varid_bcor_rms  ! pointer to grid with rms of bias cirrections

!-------------------------------------------------------------------------------
! Begin subroutine template_geo 
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
! Section 1: Titles, satellite dependent setup
!-------------------------------------------------------------------------------
  print *, 'Starting template_geo .....'
  ALLOCATE( rlon(nlon) )
  ALLOCATE( rlat(nlat) )
  datatype='Mean fields on geographical grid'
  title='Title'
  
  ierr = 0

  SELECT CASE (TRIM(mode))
  CASE ('noaa','dmsp','geos','airs','amsre','tmi','ssmis','ssmi','iasi','windsat','iras','mwhs','mwts')
     title='Statistics for Radiances from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('ears')
     title='Statistics for Radiances (EARS) from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)   
  CASE ('pacrars')
     title='Statistics for Radiances (Pacific-RARS) from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('o3','o3msg')
     title='Statistics for Ozone from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('o3knmi')
     title='Statistics for Ozone from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)//' (KNMI)'
  CASE ('pwc')
     title='Statistics for Water Vapour from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('temp')
     title='Statistics for Temperature from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('amv_speed')
     title='Statistics for AMV speed from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('amv_dir')
     title='Statistics for AMV dir from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('amv_u')
     title='Statistics for AMV u from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('amv_v')
     title='Statistics for AMV v from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('amv_vd')
     title='Statistics for AMV VD from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('scatt_speed')
     if ( TRIM(cname_instr) == '') then
        title='Statistics for SCAT speed from '//TRIM(cname_sat)
     else
        title='Statistics for SCAT speed from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
     endif
  CASE ('scatt_dir')
     if ( TRIM(cname_instr) == '') then
        title='Statistics for SCAT dir from '//TRIM(cname_sat)
     else
        title='Statistics for SCAT dir from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
     endif
  CASE ('scatt_u')
     if ( TRIM(cname_instr) == '') then
        title='Statistics for SCAT u from '//TRIM(cname_sat)
     else
        title='Statistics for SCAT u from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
     endif
  CASE ('scatt_v')
     if ( TRIM(cname_instr) == '') then
        title='Statistics for SCAT v from '//TRIM(cname_sat)
     else
        title='Statistics for SCAT v from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
     endif
  CASE ('scatt_vd')
     if ( TRIM(cname_instr) == '') then
         title='Statistics for SCAT VD from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
     else
         title='Statistics for SCAT VD from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
     endif
  CASE ('dbamv_speed')
     title='Statistics for AMV speed from DB '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('dbamv_dir')
     title='Statistics for AMV dir from DB '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('dbamv_u')
     title='Statistics for AMV u from DB '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('dbamv_v')
     title='Statistics for AMV v from DB '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('dbamv_vd')
     title='Statistics for AMV VD from DB '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('tcwv','tcwvamsre','tcwvtmi','tcwvssmis','meris')
     title='Statistics for Total Column Water Vapour from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('dmsprainy','rainyamsre','rainytmi','rainyssmis')
     title='Statistics for Rain Affected Microwave Radiances from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('gpsro')
     title='Statistics for Bending Angles from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('slmoist')
     title='Statistics for Soil Moisture from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  END SELECT   

!-------------------------------------------------------------------------------
! Section 2: Definitions for netcdf file
!-------------------------------------------------------------------------------
! Section 2a: enter define mode
!-------------------------------------------------------------------------------
  PRINT *,'Create netCDF file'
  PRINT *,'Datatype :',TRIM(datatype)
  PRINT *,'Title    :',TRIM(title)

  iret = nf_create(TRIM(file_net), NF_CLOBBER, ncid)  
  call check_err(iret)

!-------------------------------------------------------------------------------
! Section 3: define global attributes
!-------------------------------------------------------------------------------
  PRINT *,'Define global attributes'

  iret = nf_put_att_text(ncid, NF_GLOBAL, 'Datatype', LEN_TRIM(datatype), datatype)
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'title', LEN_TRIM(title),title)
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'expver',LEN_TRIM(expver), expver)
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'stream', 4, 'oper')
  iret = nf_put_att_int (ncid, NF_GLOBAL, 'satellite', NF_INT, 1, satellite)
  iret = nf_put_att_int (ncid, NF_GLOBAL, 'sensor', NF_INT, 1, sensor)
  iret = nf_put_att_int (ncid, NF_GLOBAL, 'codetype', NF_INT, 1, codetype)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'channels', NF_INT, nselect, isel_chan)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'nflag', NF_INT, 1, nflag)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'flag_types', NF_INT, nflag, isel_flag)
  IF (TRIM(mode) == 'airs' .or. TRIM(mode) == 'iasi') THEN 
    cname='1=all,2=clear,3=used,4=varqc rejected,5=blacklisted,'// &
          '6=fg rejected,7=not active,8=failed' 
  ELSEIF (TRIM(mode) == 'gpsro') THEN
    cname='1=all,2=clear,3=used,4=varqc rejected,5=blacklisted,'// &
          '6=obs passed fg check,7=not active,8=failed' 
  ELSE
    cname='1=all,2=active,3=used,4=varqc rejected, 5=blacklisted,'// &
        '6=fg rejected,7=not active,8=failed' 
  END IF
  k=SIZE(c_sat_qc)
  DO i=1,k
     WRITE(cdummy,'(a1,i2,a1,a)') ',',10+i,'=',TRIM(c_sat_qc(i))
     cname=TRIM(cname)//TRIM(cdummy)
  ENDDO
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'flag_types_info', LEN_TRIM(cname),cname)
  iret = nf_put_att_real(ncid, NF_GLOBAL, 'lon_west', NF_FLOAT, 1, rwest)
  iret = nf_put_att_real(ncid, NF_GLOBAL, 'lat_north', NF_FLOAT, 1, rnorth)
  iret = nf_put_att_real(ncid, NF_GLOBAL, 'del_lon', NF_FLOAT, 1, dlon)
  iret = nf_put_att_real(ncid, NF_GLOBAL, 'del_lat', NF_FLOAT, 1, dlat)
  iret = nf_put_att_int (ncid, NF_GLOBAL, 'nlon', NF_INT, 1, nlon)
  iret = nf_put_att_int (ncid, NF_GLOBAL, 'nlat', NF_INT, 1, nlat)

  iret = nf_put_att_int(ncid, NF_GLOBAL, 'date_start', NF_INT, 1, midtime)
  call check_err(iret)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'date_end', NF_INT, 1, 0)
  call check_err(iret)
  IF (lgeo_tslot) THEN
     ierr=0
     yy1=midtime/1000000
     mm1=(midtime - yy1*1000000)/10000
     dd1=(midtime - yy1*1000000 - mm1*10000)/100
     hh1=midtime - yy1*1000000 - mm1*10000 - dd1*100
     CALL HOURINCR(yy1,mm1,dd1,hh1,INT(tslot_h/2),yy2,mm2,dd2,hh2,ierr)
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

     WRITE(cname,'(I2.2,"-",I2.2," UTC")') begintime-INT(begintime/100)*100,&
        endtime - INT(endtime/100)*100
  ELSE
     cname='all'
  ENDIF
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'hour_of_day', LEN_TRIM(cname), cname)
  call check_err(iret)

  cname='Mean fields not normalized yet, i.e.: mean = SUM_over_number [ value ]'
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'comment1', LEN_TRIM(cname),cname)
  cname='STDV fields not normalized yet, i.e.: STDV = SUM_over_number [ value**2 ]'
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'comment2', LEN_TRIM(cname),cname)
  IF (l_bcor_ext) THEN
    cname='bcor values: regression with external coefficients and predictors from fb'
    iret = nf_put_att_text(ncid, NF_GLOBAL, 'comment3', LEN_TRIM(cname),cname)
  ENDIF

!-------------------------------------------------------------------------------
! Section 4: Define dimensions
!-------------------------------------------------------------------------------
  iret = nf_def_dim(ncid, 'lon', nlon, id_lon)  
  call check_err(iret)
  iret = nf_def_dim(ncid, 'lat', nlat, id_lat) 
  call check_err(iret)
  iret = nf_def_dim(ncid, 'nchan', nselect, id_nchan)
  call check_err(iret)
  iret = nf_def_dim(ncid, 'flag', nflag, id_flag)  
  call check_err(iret)

!-------------------------------------------------------------------------------
! Section 4a: Define axes (dimension) variables lat,lon,nchan,flag
!-------------------------------------------------------------------------------
  cname='longitudes'
  vdims_axes(1)=id_lon
  iret = nf_def_var(ncid, 'lon', NF_FLOAT, nvdims_axes, vdims_axes, varid_lon)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_lon, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_lon, 'units', 7, 'degrees')
  call check_err(iret)

  cname='latitudes'
  vdims_axes(1)=id_lat
  iret = nf_def_var(ncid, 'lat', NF_FLOAT, nvdims_axes, vdims_axes, varid_lat)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_lat, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_lat, 'units', 7, 'degrees')
  call check_err(iret)

  cname='Selected channels/levels'
  vdims_axes(1)=id_nchan
  iret = nf_def_var(ncid, 'nchan', NF_INT, nvdims_axes, vdims_axes, varid_chan)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_chan, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_chan, 'units', 4, 'none')
  call check_err(iret)
  IF (TRIM(mode) == 'o3' .OR. TRIM(mode) == 'o3knmi' &
      .OR. TRIM(mode) == 'o3msg' &
      .OR. TRIM(mode) == 'pwc' .OR. TRIM(mode) == 'temp' &
      .OR. TRIM(mode) == 'amv_vd'  &
      .OR. TRIM(mode) == 'amv_u'     .OR. TRIM(mode) == 'amv_v'  &
      .OR. TRIM(mode) == 'amv_speed' .OR. TRIM(mode) == 'amv_dir'&
      .OR. TRIM(mode) == 'scatt_vd'  &
      .OR. TRIM(mode) == 'scatt_u'     .OR. TRIM(mode) == 'scatt_v'  &
      .OR. TRIM(mode) == 'scatt_speed' .OR. TRIM(mode) == 'scatt_dir'&
      .OR. TRIM(mode) == 'dbamv_vd'  &
      .OR. TRIM(mode) == 'dbamv_u'     .OR. TRIM(mode) == 'dbamv_v'  &
      .OR. TRIM(mode) == 'dbamv_speed' .OR. TRIM(mode) == 'dbamv_dir') THEN
    iret = nf_put_att_real(ncid,varid_chan, 'level_top', NF_FLOAT, nselect, lev_t)
    call check_err(iret)
    iret = nf_put_att_real(ncid,varid_chan, 'level_bot', NF_FLOAT, nselect, lev_b)
    call check_err(iret)
    iret = nf_put_att_text(ncid,varid_chan, 'level_top_units', 2, 'Pa')
    call check_err(iret)
    iret = nf_put_att_text(ncid,varid_chan, 'level_bot_units', 2, 'Pa')
    call check_err(iret)
  ENDIF

  cname="Flag types"
  vdims_axes(1)=id_flag
  iret = nf_def_var(ncid, 'flag', NF_INT, nvdims_axes, vdims_axes, varid_flag)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_flag, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_flag, 'units', 4, 'none')
  call check_err(iret)
!-------------------------------------------------------------------------------
! Section 5: Define array for times
!-------------------------------------------------------------------------------
  PRINT *,'Define date and number per date fields/variable and their attributes'

  iret = nf_def_dim(ncid, 'ntime', dimsiz_time, id_ntime)
  call check_err(iret)

  vdims_time(1) = id_ntime
  iret = nf_def_var(ncid, 'date', NF_INT, nvdims_time, vdims_time, varid_t)
  call check_err(iret)

  cname='Dates contributing to mean'
  iret = nf_put_att_text(ncid, varid_t, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_t, 'units', 10, 'YYYYMMDDHH')
  call check_err(iret)

!-------------------------------------------------------------------------------
! Section 5a: Define array for total number of data per times
!-------------------------------------------------------------------------------
  vdims_field(1) = id_flag
  vdims_field(2) = id_nchan
  vdims_field(3) = id_ntime
  iret = nf_def_var(ncid, 'num_tot', NF_INT, nvdims_ntot, vdims_field(1:3), varid_ntot)
  call check_err(iret)

  cname='Total number of data per date'
  cunit='none'
  iret = nf_put_att_text(ncid, varid_ntot, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_ntot, 'units', LEN_TRIM(cunit), cunit)
  call check_err(iret)

!-------------------------------------------------------------------------------
! Section 6: Define field variables and attributes
!-------------------------------------------------------------------------------
  PRINT *,'Define fields/variables and their attributes'

  vdims_field(1) = id_flag
  vdims_field(2) = id_nchan
  vdims_field(3) = id_lat
  vdims_field(4) = id_lon

  cname='Number of Observations per Grid Square'     
  cunit='none'
    
  iret = nf_def_var(ncid, 'number', NF_REAL, nvdims_field, vdims_field, varid_num)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_num, 'long_name', LEN_TRIM(cname),cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_num, 'units', LEN_TRIM(cunit),cunit)
  call check_err(iret)
  iret = nf_put_att_real(ncid, varid_num, 'missing_value', NF_FLOAT, 1, miss_nc)
  call check_err(iret)
  iret = nf_put_att_real(ncid, varid_num, 'scale_factor', NF_FLOAT, 1, 1.)
  call check_err(iret)

  
  SELECT CASE (TRIM(mode))
  CASE ('o3','o3knmi','o3msg','pwc','tcwv','tcwvamsre','tcwvtmi','tcwvssmis','meris')
    cunit = 'kg/m2'
    cunit_dep = 'kg/m2'
    cname2 = ''
  CASE ('temp')
    cunit = 'K'
    cunit_dep = 'K'
    cname2 = ''
  CASE ('slmoist')
    cunit = 'm3/m3'
    cunit_dep = 'm3/m3'
    cname2 = ''
  CASE ('noaa','geos','dmsp','dmsprainy','rainyamsre','rainytmi','rainyssmis', &
      & 'airs','ears','pacrars','amsre','tmi','ssmi','ssmis','iasi','windsat', &
      & 'iras','mwhs','mwts')
    cunit = 'K'
    cunit_dep = 'K'
    cname2 = ''
  CASE ('amv_speed','amv_vd','amv_u','amv_v','dbamv_speed','dbamv_vd','dbamv_u','dbamv_v')
    cunit = 'm/s'
    cunit_dep = 'm/s'
    cname2 = ''
  CASE ('scatt_speed','scatt_vd','scatt_u','scatt_v')
    cunit = 'm/s'
    cunit_dep = 'm/s'
    cname2 = ''
  CASE ('amv_dir','dbamv_dir','scatt_dir')
    cunit = 'deg'
    cunit_dep = 'deg'
    cname2 = ''
  CASE ('gpsro')
    cunit = 'none'
    cunit_dep = 'none'    
    cname2 = '(normalised)'
  END SELECT

  IF (lgeo_obs) THEN
    cname='Mean Observation '//cname2    
    
    iret = nf_def_var(ncid, 'obs', NF_REAL, nvdims_field, vdims_field, varid_obs)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_obs, 'long_name', LEN_TRIM(cname),cname)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_obs, 'units', LEN_TRIM(cunit),cunit)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_obs, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_obs, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)
  ENDIF

  IF (lgeo_fg_dep) THEN
    cname='Mean First Guess Departure (OBS-FG) '//cname2     
    
    iret = nf_def_var(ncid, 'fg_dep', NF_REAL, nvdims_field, vdims_field, varid_fg_dep)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_fg_dep, 'long_name', LEN_TRIM(cname),cname)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_fg_dep, 'units', LEN_TRIM(cunit_dep),cunit_dep)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_fg_dep, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_fg_dep, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)
  ENDIF

  IF (lgeo_an_dep) THEN
    cname='Mean Analysis Departure (OBS-ANA) '//cname2
    
    iret = nf_def_var(ncid, 'an_dep', NF_REAL, nvdims_field, vdims_field, varid_an_dep)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_an_dep, 'long_name', LEN_TRIM(cname),cname)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_an_dep, 'units', LEN_TRIM(cunit_dep),cunit_dep)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_an_dep, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_an_dep, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)
  ENDIF

  IF (lgeo_bcor) THEN
    cname='Mean Bias Correction '//TRIM(cname2)
    
    iret = nf_def_var(ncid, 'bcor', NF_REAL, nvdims_field, vdims_field, varid_bcor)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_bcor, 'long_name', LEN_TRIM(cname),cname)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_bcor, 'units', LEN_TRIM(cunit),cunit)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_bcor, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_bcor, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)
  ENDIF

  IF (lgeo_obs_rms) THEN
    cname='STDV of Observations '//cname2
    
    iret = nf_def_var(ncid, 'obs_stdv', NF_REAL, nvdims_field, vdims_field, varid_obs_rms)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_obs_rms, 'long_name', LEN_TRIM(cname),cname)
    call check_err(iret)
    cname='not normalized yet, i.e.: SUM_over_number [ obs**2 ]'
    iret = nf_put_att_text(ncid, varid_obs_rms, 'units', LEN_TRIM(cunit),cunit)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_obs_rms, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_obs_rms, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)
  ENDIF

  IF (lgeo_fg_rms) THEN
    cname='STDV of First Guess Departures '//cname2
    
    iret = nf_def_var(ncid, 'fg_stdv', NF_REAL, nvdims_field, vdims_field, varid_fg_rms)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_fg_rms, 'long_name', LEN_TRIM(cname),cname)
    call check_err(iret)
    cname='not normalized yet, i.e.: SUM_over_number [ (OBS-FG)**2 ]'
    iret = nf_put_att_text(ncid, varid_fg_rms, 'units', LEN_TRIM(cunit_dep),cunit_dep)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_fg_rms, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_fg_rms, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)
  ENDIF

  IF (lgeo_an_rms) THEN
    cname='STDV of Analysis Departures '//cname2
    
    iret = nf_def_var(ncid, 'an_stdv', NF_REAL, nvdims_field, vdims_field, varid_an_rms)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_an_rms, 'long_name', LEN_TRIM(cname),cname)
    call check_err(iret)
    cname='not normalized yet, i.e.: SUM_over_number [ (OBS-ANA)**2 ]'
    iret = nf_put_att_text(ncid, varid_an_rms, 'units', LEN_TRIM(cunit_dep),cunit_dep)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_an_rms, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_an_rms, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)
  ENDIF

  IF (lgeo_bcor_rms) THEN
    cname='STDV of Bias Correction '//TRIM(cname2)
    
    iret = nf_def_var(ncid, 'bcor_stdv', NF_REAL, nvdims_field, vdims_field, varid_bcor_rms)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_bcor_rms, 'long_name', LEN_TRIM(cname),cname)
    call check_err(iret)
    cname='not normalized yet, i.e.: SUM_over_number [ bcor**2 ]'
    iret = nf_put_att_text(ncid, varid_bcor_rms, 'units', LEN_TRIM(cunit),cunit)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_bcor_rms, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_bcor_rms, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)
  ENDIF

!-------------------------------------------------------------------------------
! Section 7: Leave define mode
!-------------------------------------------------------------------------------
  iret = nf_enddef(ncid)
  call check_err(iret)

!-------------------------------------------------------------------------------
! Section 8: Store variables and fields with defaults
!-------------------------------------------------------------------------------
! Section 8a: Store arrays with axes values
!-------------------------------------------------------------------------------

  rlon(1)=rwest + 0.5*dlon
  DO i=2,nlon
     rlon(i) = rlon(i-1) + dlon
  ENDDO
  rlat(1)=rnorth + 0.5*dlat
  DO i=2,nlat
     rlat(i) = rlat(i-1) + dlat
  ENDDO

  iret = nf_put_var_real(ncid, varid_lon, rlon)
  call check_err(iret)

  iret = nf_put_var_real(ncid, varid_lat, rlat)
  call check_err(iret)

  iret = nf_put_var_int(ncid, varid_chan, isel_chan)
  call check_err(iret)
  
  iret = nf_put_var_int(ncid, varid_flag, isel_flag)
  call check_err(iret)

!-------------------------------------------------------------------------------
! Section 8b: Store fields with defaults
!-------------------------------------------------------------------------------
  start(1)=1
  start(2)=1
  start(3)=1
  start(4)=1
  count(1)=nflag
  count(2)=nselect
  count(3)=nlat
  count(4)=nlon

  
  ALLOCATE( a_number(nflag,nselect,nlat,nlon) )
  a_number    = miss_nc

  PRINT *
  PRINT *,'Write : number of obs'
  iret=nf_put_vara_real(ncid, varid_num, start, count, a_number)
  call check_err(iret)
  IF (lgeo_obs) THEN
     PRINT *,'Write : obs'
     iret=nf_put_vara_real(ncid, varid_obs, start, count, a_number)
     call check_err(iret)
  ENDIF
  IF (lgeo_fg_dep) THEN
     PRINT *,'Write : fg_dep'
     iret=nf_put_vara_real(ncid, varid_fg_dep, start, count, a_number)
     call check_err(iret)
  ENDIF
  IF (lgeo_an_dep) THEN
     PRINT *,'Write : an_dep'
     iret=nf_put_vara_real(ncid, varid_an_dep, start, count, a_number)
     call check_err(iret)
  ENDIF
  IF (lgeo_bcor) THEN
     PRINT *,'Write : bcor'
     iret=nf_put_vara_real(ncid, varid_bcor, start, count, a_number)
     call check_err(iret)
  ENDIF
  IF (lgeo_obs_rms) THEN
     PRINT *,'Write : obs_rms'
     iret=nf_put_vara_real(ncid, varid_obs_rms, start, count, a_number)
     call check_err(iret)
  ENDIF
  IF (lgeo_fg_rms) THEN
     PRINT *,'Write : fg_dep_rms'
     iret=nf_put_vara_real(ncid, varid_fg_rms, start, count, a_number)
     call check_err(iret)
  ENDIF
  IF (lgeo_an_rms) THEN
     PRINT *,'Write : an_dep_rms'
     iret=nf_put_vara_real(ncid, varid_an_rms, start, count, a_number)
     call check_err(iret)
  ENDIF
  IF (lgeo_bcor_rms) THEN
     PRINT *,'Write : bcor_rms'
     iret=nf_put_vara_real(ncid, varid_bcor_rms, start, count, a_number)
     call check_err(iret)
  ENDIF

  DEALLOCATE(a_number) 
!-------------------------------------------------------------------------------
! Section 9: Close netCDF file
!-------------------------------------------------------------------------------
  PRINT *,'Close netCDF file'
  iret = nf_close(ncid)
  call check_err(iret)

  IF (iret /= 0) ierr=1

RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE template_geo

! Subroutine for creating empty hostory file (time series of area means,rms)
!-------------------------------------------------------------------------------
SUBROUTINE template_hist(file_net,satellite,sensor,codetype,expver        ,&
                      tslot_h,midtime,l_bcor_ext                          ,&
                      nselect,isel_chan,narea,nsurf,isel_surf             ,& 
                      max_alldata_flag, nflag,isel_flag        	          ,&
                      lon_west,lon_east,lat_north,lat_south               ,&
                      lh_fg_dep,lh_an_dep                                 ,&
                      cname_sat,cname_instr,mode                          ,&
                      lev_t,lev_b,c_sat_qc                                ,&
                      ierr)
!-------------------------------------------------------------------------------
!
! Description:
!   Creates a history netcdf file for time series of area means/rms of
!   various fields
!
! Author : Antje Dethof
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Original   200010??   Antje Dethof
!            20010625   Niels Bormann:      Introduced "mode" switch & AMVs
!	     20030611   Jonathan Smith: Add channel detail & "clear" for AIRS 
!            20010903   Christina K"opken:  Introduced comment for QC selection
!            20011108   Niels Bormann:      More flexible time interval
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:
!-------------------------------------------------------------------------------
!===============================================================================

IMPLICIT NONE

! 1. Steering parameters (namelist input)
!----------------------------------------
  INTEGER, INTENT(IN) :: &
    satellite    ,&! satellite to treat
    sensor       ,&! instrument to treat
    codetype     ,&! subtype of data
    nselect      ,&! number of channels/levels to treat
    isel_chan(nselect) ,&! list of channels/levels to treat
    narea        ,&! number of areas/bands to treat
    nsurf        ,&! number of surface types to treat
    isel_surf(nsurf) ,&! list of surface types to treat
    max_alldata_flag      ,&! maximum number of flags
    nflag        ,&! number of ifsflags to treat
    isel_flag(nflag) ,&! list of ifsflag types to treat
    tslot_h      ,&! Length [h] of monitoring interval 
    midtime        ! Mid-time (yyyymmddhh) of monitoring interval 

  LOGICAL, INTENT(IN) :: &
    l_bcor_ext   ,&! flag that bcor value derived with external coefficients
    lh_fg_dep    ,&! history file statistics using first guess departues
    lh_an_dep      ! history file statistics using analysis departues                  

  CHARACTER (LEN=*), INTENT(IN)   :: &
    mode         ,&! Mode of monitoring
    file_net     ,&! netcdf filename
    expver       ,&! experiment ID
    cname_sat    ,&! name of satellite
    cname_instr  ,&! name of satellite
    c_sat_qc(:)    ! comments for levels of QC in satellite monitoring

  REAL, INTENT(IN) :: & 
    lon_west(narea)  ,&! western longitude of area/band for history file output 
    lon_east(narea)  ,&! eastern longitude of area/band for history file output
    lat_north(narea) ,&! northern latitude of area/band for history file output
    lat_south(narea) ,&! southern latitude of area/band for history file output
    lev_t(nselect)   ,&! Pressure at top of layer/level to monitor (selected)
    lev_b(nselect)     ! Pressure at bottom of layer/level to monitor (selected)

  INTEGER, INTENT(OUT) :: &
    ierr           ! error flag

! 2. NetCDF parameters
!--------------------------------
  INTEGER, PARAMETER :: &  
   time_len   = NF_UNLIMITED ,&! dimension length
   nvdims_time = 1     ,&! rank (number of dims) for dates
   nvdims_axes = 1     ,&! rank (number of dims) for lat/lev
   nvdims_field = 5    ,&! rank (number of dims) for fields 
   nvdims_alldata_flag=4 ! rank (number of dims) for ifsflags

  INTEGER :: &  
    nlat_h        ,&! dimension length
    iret          ,&! error status return
    ncid          ,&! netCDF id
    id_lev        ,&! pointers for dimension info (global)
    id_area       ,&! pointers for dimension info (global)
    id_surf       ,&! pointers for dimension info (global)
    id_flag       ,&! pointers for dimension info (global)
    id_alldata_flag,&! pointers for dimension info (global)
    id_level      ,&! pointers for dimension info (global)
    id_time       ,&! pointers for dimension info (global)
    varid_lev     ,&! variable ids
    varid_area    ,&! variable ids
    varid_surf    ,&! variable ids
    varid_flag    ,&! variable ids
    varid_t       ,&! variable ids
    varid_date    ,&! variable ids
    varid_num     ,&! variable ids
    varid_alldata_flag,&! variable ids
    varid_obs     ,&! variable ids
    varid_obs_std ,&! variable ids
    varid_fg_dep  ,&! variable ids
    varid_an_dep  ,&! variable ids
    varid_fg_dep_cor,&! variable ids
    varid_an_dep_cor,&! variable ids
    varid_fg_dep_cor_std,&! variable ids
    varid_an_dep_cor_std,&! variable ids
    varid_bcor    ,&! variable ids
    varid_bcor_std  ! variable ids

  INTEGER :: &
    vdims_axes(nvdims_axes)  ,&!variable shapes
    vdims_time(nvdims_time)  ,&!variable shapes
    vdims_field(nvdims_field),&!variable shapes
    vdims_alldata_flag(nvdims_alldata_flag) ,&!variable shapes
    i,j,k                      !loop indices

  REAL, PARAMETER :: &
    rnorth=90.      ! northern edge of grid

  CHARACTER (LEN=200) :: &
    title           ,&! title for netcdf file
    datatype        ,&! datatype info in netcdf file
    cdummy          ,&! string for whatever usage...
    cname           ,&! name of field
    cname2          ,&! addendum to the above   
    cunit           ,&! character string for units of field
    cunit_dep         ! character string for units of departures 

  INTEGER, ALLOCATABLE, DIMENSION(:) :: &
    area            ,&!data variables
    surf            ,&!data variables
    flag            ,&!data variables
    alldata_flag    ,&!data variables
    level             !data variables

!-------------------------------------------------------------------------------
! Begin subroutine template_hist
!-------------------------------------------------------------------------------
  ierr=0
!-------------------------------------------------------------------------------
! Section 1: Setup
!-------------------------------------------------------------------------------
! Section 1a: Titles, satellite dependent setup
!-------------------------------------------------------------------------------
  datatype='History file'
  title='Title'

  SELECT CASE (TRIM(mode))
  CASE ('noaa','dmsp','geos','airs','amsre','tmi','ssmis','ssmi','iasi','windsat','iras','mwhs','mwts')
     title='Statistics for Radiances from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('ears')
     title='Statistics for Radiances (EARS) from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)  
  CASE ('pacrars')
     title='Statistics for Radiances (Pacific-RARS) from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('o3','o3msg')
     title='Statistics for Ozone from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('o3knmi')
     title='Statistics for Ozone from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)//' (KNMI)'
  CASE ('pwc')
     title='Statistics for Water Vapour from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('temp')
     title='Statistics for Temperature from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('amv_speed')
     title='Statistics for AMV speed from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('amv_dir')
     title='Statistics for AMV dir from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('amv_u')
     title='Statistics for AMV u from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('amv_v')
     title='Statistics for AMV v from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('amv_vd')
     title='Statistics for AMV VD from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('scatt_speed')
     if (TRIM(cname_instr) == '') then
        title='Statistics for SCAT speed from '//TRIM(cname_sat)
     else
        title='Statistics for SCAT speed from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
     endif
  CASE ('scatt_dir')
     if (TRIM(cname_instr) == '') then
        title='Statistics for SCAT dir from '//TRIM(cname_sat)
     else
        title='Statistics for SCAT dir from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
     endif
  CASE ('scatt_u')
     if (TRIM(cname_instr) == '') then
        title='Statistics for SCAT u from '//TRIM(cname_sat)
     else
        title='Statistics for SCAT u from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
     endif
  CASE ('scatt_v')
     if (TRIM(cname_instr) == '') then
        title='Statistics for SCAT v from '//TRIM(cname_sat)
     else
        title='Statistics for SCAT v from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
     endif
  CASE ('scatt_vd')
     if (TRIM(cname_instr) == '') then
        title='Statistics for SCAT VD from '//TRIM(cname_sat)
     else
        title='Statistics for SCAT VD from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
     endif
  CASE ('dbamv_speed')
     title='Statistics for AMV speed from DB '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('dbamv_dir')
     title='Statistics for AMV dir from DB '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('dbamv_u')
     title='Statistics for AMV u from DB '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('dbamv_v')
     title='Statistics for AMV v from DB '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('dbamv_vd')
     title='Statistics for AMV VD from DB '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('tcwv','tcwvamsre','tcwvtmi','tcwvssmis','meris')
     title='Statistics for Total Column Water Vapour from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('dmsprainy','rainyamsre','rainytmi','rainyssmis')
     title='Statistics for Rain Affected Microwave Radiances from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('gpsro')
     title='Statistics for Bending Angles from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  CASE ('slmoist')
     title='Statistics for Soil Moisture from '//TRIM(cname_sat)//' / '//TRIM(cname_instr)
  END SELECT   

!-------------------------------------------------------------------------------
! Section 1b: Dimension variables setup
!-------------------------------------------------------------------------------
  ALLOCATE(level(nselect))
  DO i = 1,nselect  
    level(i) = isel_chan(i)
  ENDDO

  ALLOCATE(area(narea))
  DO i = 1,narea    
    area(i) = i
  ENDDO

  ALLOCATE(surf(nsurf))
  DO i = 1,nsurf    
    surf(i) = isel_surf(i)
  ENDDO

  ALLOCATE(flag(nflag))
  DO i = 1,nflag    
    flag(i) = isel_flag(i)
  ENDDO

  ALLOCATE(alldata_flag(max_alldata_flag))
  DO i = 1,max_alldata_flag    
    alldata_flag(i) = i
  ENDDO

!-------------------------------------------------------------------------------
! Section 2: create netcdf file
!-------------------------------------------------------------------------------
! Section 2a: enter define mode
!-------------------------------------------------------------------------------
  iret = nf_create(TRIM(file_net), NF_CLOBBER, ncid)  
  call check_err(iret)

!-------------------------------------------------------------------------------
! Section 2b: define global attributes
!-------------------------------------------------------------------------------
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'Datatype', LEN_TRIM(datatype), datatype)
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'title', LEN_TRIM(title),title)
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'expver',LEN_TRIM(expver), expver)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'satellite', NF_INT, 1, satellite)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'sensor', NF_INT, 1, sensor)
  iret = nf_put_att_int (ncid, NF_GLOBAL, 'codetype', NF_INT, 1, codetype)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'nlev', NF_INT, 1, nselect)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'levels', NF_INT, nselect, isel_chan)
  IF (TRIM(mode) == 'airs' .or. TRIM(mode) == 'iasi') THEN     ! dummy data test at the moment 
    iret = nf_put_att_int(ncid, NF_GLOBAL, 'wavelengths', NF_FLOAT, nselect, 10.0 * REAL(isel_chan))
  END IF
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'narea', NF_INT, 1, narea)
  iret = nf_put_att_real(ncid, NF_GLOBAL, 'lon_west', NF_FLOAT, narea, lon_west)
  call check_err(iret)
  iret = nf_put_att_real(ncid, NF_GLOBAL, 'lon_east', NF_FLOAT, narea, lon_east)
  call check_err(iret)
  iret = nf_put_att_real(ncid, NF_GLOBAL, 'lat_north', NF_FLOAT, narea, lat_north)
  call check_err(iret)
  iret = nf_put_att_real(ncid, NF_GLOBAL, 'lat_south', NF_FLOAT, narea, lat_south)
  call check_err(iret)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'nsurf', NF_INT, 1, nsurf)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'surface_types', NF_INT, nsurf, isel_surf)
  cname='1=all, 2=land, 3=sea, 4=sea-ice'
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'surface_types_info', LEN_TRIM(cname),cname)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'nflag', NF_INT, 1, nflag)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'flag_types', NF_INT, nflag, isel_flag)
  IF (TRIM(mode) == 'airs' .or. TRIM(mode) == 'iasi') THEN 
    cname='1=all,2=clear,3=used,4=varqc rejected,5=blacklisted,'// &
          '6=fg rejected,7=not active,8=failed' 
  ELSE
  cname='1=all,2=active,3=used,4=varqc rejected,5=blacklisted,'// &
        '6=fg rejected,7=not active,8=failed' 
  END IF
  k=SIZE(c_sat_qc)
  DO i=1,k
     WRITE(cdummy,'(a1,i2,a1,a)') ',',10+i,'=',TRIM(c_sat_qc(i))
     cname=TRIM(cname)//TRIM(cdummy)
  ENDDO
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'flag_types_info', LEN_TRIM(cname),cname)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'date_start', NF_INT, 1, midtime)
  call check_err(iret)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'date_end', NF_INT, 1, 0)
  call check_err(iret)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'time_increment', NF_INT, 1, tslot_h)
  call check_err(iret)
  IF (l_bcor_ext) THEN
    cname='bcor values: regression with external coefficients and predictors from fb'
    iret = nf_put_att_text(ncid, NF_GLOBAL, 'comment1', LEN_TRIM(cname),cname)
    call check_err(iret)
  ENDIF
  print*,'global attr created'

!-------------------------------------------------------------------------------
! Section 2c: define dimensions
!-------------------------------------------------------------------------------
  iret = nf_def_dim(ncid, 'level', nselect, id_level)  
  call check_err(iret)
  iret = nf_def_dim(ncid, 'area', narea, id_area)  
  call check_err(iret)
  iret = nf_def_dim(ncid, 'surface', nsurf, id_surf)  
  call check_err(iret)
  iret = nf_def_dim(ncid, 'flag', nflag, id_flag)  
  call check_err(iret)
  iret = nf_def_dim(ncid, 'alldata_flag_id', max_alldata_flag, id_alldata_flag)  
  call check_err(iret)
  iret = nf_def_dim(ncid, 'time', time_len, id_time)
  call check_err(iret)

  print*,'dimensions defined '
!-------------------------------------------------------------------------------
! Section 2d: define dimension variables
!-------------------------------------------------------------------------------
  vdims_axes(1) = id_level
  iret = nf_def_var(ncid, 'level', NF_INT, nvdims_axes, vdims_axes, varid_lev)
  call check_err(iret)
  vdims_axes(1) = id_area 
  iret = nf_def_var(ncid, 'area', NF_INT, nvdims_axes, vdims_axes, varid_area)
  call check_err(iret)
  vdims_axes(1) = id_surf 
  iret = nf_def_var(ncid, 'surface', NF_INT, nvdims_axes, vdims_axes, varid_surf)
  call check_err(iret)
  vdims_axes(1) = id_flag 
  iret = nf_def_var(ncid, 'flag', NF_INT, nvdims_axes, vdims_axes, varid_flag)
  call check_err(iret)
  vdims_axes(1) = id_alldata_flag 
  iret = nf_def_var(ncid, 'alldata_flag_id', NF_INT, nvdims_axes, vdims_axes, varid_alldata_flag)
  call check_err(iret)
  print*,'flag number defined'
  cname='Time'
  vdims_time(1) = id_time
  iret = nf_def_var(ncid, 'time', NF_INT, nvdims_time, vdims_time, varid_t)
  call check_err(iret)

  print*,'dimension variables defined '
!-------------------------------------------------------------------------------
! Section 2e: assign attributes for dimensions
!-------------------------------------------------------------------------------
  cname='Levels'
  iret = nf_put_att_text(ncid, id_level, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, id_level, 'units', 4, 'none')
  call check_err(iret)
  IF (TRIM(mode) == 'o3' .OR. TRIM(mode) == 'o3knmi' &
      .OR. TRIM(mode) == 'o3msg' &
      .OR. TRIM(mode) == 'pwc' .OR. TRIM(mode) == 'temp' &
      .OR. TRIM(mode) == 'amv_vd'  &
      .OR. TRIM(mode) == 'amv_u'     .OR. TRIM(mode) == 'amv_v'  &
      .OR. TRIM(mode) == 'amv_speed' .OR. TRIM(mode) == 'amv_dir'&
      .OR. TRIM(mode) == 'scatt_vd'  &
      .OR. TRIM(mode) == 'scatt_u'     .OR. TRIM(mode) == 'scatt_v'  &
      .OR. TRIM(mode) == 'scatt_speed' .OR. TRIM(mode) == 'scatt_dir'&
      .OR. TRIM(mode) == 'dbamv_vd'  &
      .OR. TRIM(mode) == 'dbamv_u'     .OR. TRIM(mode) == 'dbamv_v'  &
      .OR. TRIM(mode) == 'dbamv_speed' .OR. TRIM(mode) == 'dbamv_dir') THEN
    iret = nf_put_att_real(ncid, id_level, 'level_top', NF_FLOAT, nselect, lev_t)
    call check_err(iret)
    iret = nf_put_att_real(ncid, id_level, 'level_bot', NF_FLOAT, nselect, lev_b)
    call check_err(iret)
    iret = nf_put_att_text(ncid, id_level, 'level_top_units', 2, 'Pa')
    call check_err(iret)
    iret = nf_put_att_text(ncid, id_level, 'level_bot_units', 2, 'Pa')
    call check_err(iret)
  ENDIF

  cname='Areas'
  iret = nf_put_att_text(ncid, id_area, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, id_area, 'units', 4, 'none')
  call check_err(iret)

  cname='Surface types'
  iret = nf_put_att_text(ncid, id_surf, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, id_surf, 'units', 4, 'none')
  call check_err(iret)

  cname='Flag types'
  iret = nf_put_att_text(ncid, id_flag, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, id_flag, 'units', 4, 'none')
  call check_err(iret)

  cname='Flag IDs for alldata_flag'
  iret = nf_put_att_text(ncid, id_alldata_flag, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, id_alldata_flag, 'units', 4, 'none')
  call check_err(iret)

  cname='Time from start'
  iret = nf_put_att_text(ncid, id_time, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, id_time, 'units', 5, 'hours')
  call check_err(iret)

  print*,'dimension attributes defined '
!-------------------------------------------------------------------------------
! Section 2f: define field variables and attributes
!-------------------------------------------------------------------------------
  cname='Date'
  vdims_time(1) = id_time
  iret = nf_def_var(ncid, 'date', NF_INT, nvdims_time, vdims_time, varid_date)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_date, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_date, 'units', 10, 'YYYYMMDDHH')
  call check_err(iret)

  vdims_alldata_flag(1) = id_level
  vdims_alldata_flag(2) = id_surf
  vdims_alldata_flag(3) = id_alldata_flag
  vdims_alldata_flag(4) = id_time
  cunit='none'
  cname='Total number of Observations per flag (no QC)'     
  iret = nf_def_var(ncid, &
      'alldata_flag', NF_INT, nvdims_alldata_flag, vdims_alldata_flag, varid_alldata_flag)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_alldata_flag, 'long_name', LEN_TRIM(cname),cname)
  call check_err(iret)
  cname='1=all,2=active,3=used,4=varqc flagged,5=blacklisted,'// &
        '6=fg rejected,7=rdb rejected,8=redundant,9=passive,10=missing'
  iret = nf_put_att_text(ncid, varid_alldata_flag, 'alldata_flag_info', LEN_TRIM(cname),cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_alldata_flag, 'units', LEN_TRIM(cunit),cunit)
  call check_err(iret)
  iret = nf_put_att_real(ncid, varid_alldata_flag, 'missing_value', NF_FLOAT, 1, miss_nc)
  call check_err(iret)
  iret = nf_put_att_real(ncid, varid_alldata_flag, 'scale_factor', NF_FLOAT, 1, 1.)
  call check_err(iret)

  vdims_field(1) = id_level
  vdims_field(2) = id_area
  vdims_field(3) = id_surf
  vdims_field(4) = id_flag
  vdims_field(5) = id_time

  cname='Number of Observations in Average'     
  cunit='none'
  iret = nf_def_var(ncid, 'number', NF_INT, nvdims_field, vdims_field, varid_num)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_num, 'long_name', LEN_TRIM(cname),cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_num, 'units', LEN_TRIM(cunit),cunit)
  call check_err(iret)
  iret = nf_put_att_real(ncid, varid_num, 'missing_value', NF_FLOAT, 1, miss_nc)
  call check_err(iret)
  iret = nf_put_att_real(ncid, varid_num, 'scale_factor', NF_FLOAT, 1, 1.)
  call check_err(iret)

  SELECT CASE (TRIM(mode))
  CASE ('o3','o3knmi','o3msg','pwc','tcwv','tcwvamsre','tcwvtmi','tcwvssmis','meris')
    cunit = 'kg/m2'
    cunit_dep = 'kg/m2'
    cname2 = ''
  CASE ('temp')
    cunit = 'K'
    cunit_dep = 'K'
    cname2 = ''
  CASE ('slmoist')
    cunit = 'm3/m3'
    cunit_dep = 'm3/m3'
    cname2 = ''
  CASE ('noaa','geos','dmsp','dmsprainy','rainyamsre','rainytmi','rainyssmis', &
      & 'airs','ears','pacrars','amsre','tmi','ssmis','ssmi','iasi','windsat', &
      & 'iras','mwhs','mwts')
    cunit = 'K'
    cunit_dep = 'K'
    cname2 = ''
  CASE ('amv_speed','amv_vd','amv_u','amv_v','dbamv_speed','dbamv_vd','dbamv_u','dbamv_v')
    cunit = 'm/s'
    cunit_dep = 'm/s'
    cname2 = ''
  CASE ('scatt_speed','scatt_vd','scatt_u','scatt_v')
    cunit = 'm/s'
    cunit_dep = 'm/s'
    cname2 = ''
  CASE ('amv_dir','dbamv_dir','scatt_dir')
    cunit = 'deg'
    cunit_dep = 'deg'
    cname2 = ''
  CASE ('gpsro')
    cunit = 'none'
    cunit_dep = 'none'
    cname2 = '(normalised)'
  END SELECT

  cname='Mean observation '//cname2
  iret = nf_def_var(ncid, 'obs', NF_REAL, nvdims_field, vdims_field, varid_obs)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_obs, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_obs, 'units', LEN_TRIM(cunit), cunit)
  call check_err(iret)
  iret = nf_put_att_real(ncid, varid_obs, 'missing_value', NF_FLOAT, 1, miss_nc)
  call check_err(iret)
  iret = nf_put_att_real(ncid, varid_obs, 'scale_factor', NF_FLOAT, 1, 1.)
  call check_err(iret)

  cname='Standard deviation of observation '//cname2
  iret = nf_def_var(ncid, 'obs_std', NF_REAL, nvdims_field, vdims_field, varid_obs_std)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_obs_std, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_obs_std, 'units', LEN_TRIM(cunit), cunit)
  call check_err(iret)
  iret = nf_put_att_real(ncid, varid_obs_std, 'missing_value', NF_FLOAT, 1, miss_nc)
  call check_err(iret)
  iret = nf_put_att_real(ncid, varid_obs_std, 'scale_factor', NF_FLOAT, 1, 1.)
  call check_err(iret)

  cname='Mean bias correction '//TRIM(cname2)
  iret = nf_def_var(ncid, 'bcor', NF_REAL, nvdims_field, vdims_field, varid_bcor)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_bcor, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_bcor, 'units', LEN_TRIM(cunit), cunit)
  call check_err(iret)
  iret = nf_put_att_real(ncid, varid_bcor, 'missing_value', NF_FLOAT, 1, miss_nc)
  call check_err(iret)
  iret = nf_put_att_real(ncid, varid_bcor, 'scale_factor', NF_FLOAT, 1, 1.)
  call check_err(iret)

  cname='Standard deviation of bias correction '//TRIM(cname2)
  iret = nf_def_var(ncid, 'bcor_std', NF_REAL, nvdims_field, vdims_field, varid_bcor_std)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_bcor_std, 'long_name', LEN_TRIM(cname), cname)
  call check_err(iret)
  iret = nf_put_att_text(ncid, varid_bcor_std, 'units', LEN_TRIM(cunit), cunit)
  call check_err(iret)
  iret = nf_put_att_real(ncid, varid_bcor_std, 'missing_value', NF_FLOAT, 1, miss_nc)
  call check_err(iret)
  iret = nf_put_att_real(ncid, varid_bcor_std, 'scale_factor', NF_FLOAT, 1, 1.)
  call check_err(iret)

  IF(lh_fg_dep) THEN
     
    cname='Mean first guess departure (OBS-FG) '//cname2
    iret = nf_def_var(ncid, 'fg_dep', NF_REAL, nvdims_field, vdims_field, varid_fg_dep)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_fg_dep, 'long_name', LEN_TRIM(cname), cname)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_fg_dep, 'units', LEN_TRIM(cunit_dep), cunit_dep)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_fg_dep, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_fg_dep, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)

    cname='Mean bias corrected first guess departure '//cname2
    iret = nf_def_var(ncid, 'fg_dep_cor', NF_REAL, nvdims_field, vdims_field, &
           varid_fg_dep_cor)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_fg_dep_cor, 'long_name', LEN_TRIM(cname), cname)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_fg_dep_cor, 'units', LEN_TRIM(cunit_dep), cunit_dep)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_fg_dep_cor, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_fg_dep_cor, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)

    cname='Standard deviation of bias corrected first guess departure '//cname2
    iret = nf_def_var(ncid, 'fg_dep_cor_std', NF_REAL, nvdims_field, vdims_field, &
           varid_fg_dep_cor_std)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_fg_dep_cor_std, 'long_name', LEN_TRIM(cname), cname)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_fg_dep_cor_std, 'units', LEN_TRIM(cunit_dep), cunit_dep)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_fg_dep_cor_std, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_fg_dep_cor_std, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)

  ENDIF

  IF(lh_an_dep) THEN
     
    cname='Mean analysis departure (OBS-AN) '//cname2
    iret = nf_def_var(ncid, 'an_dep', NF_REAL, nvdims_field, vdims_field, varid_an_dep)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_an_dep, 'long_name', LEN_TRIM(cname), cname)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_an_dep, 'units', LEN_TRIM(cunit_dep), cunit_dep)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_an_dep, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_an_dep, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)

    cname='Mean bias corrected analysis departure '//cname2
    iret = nf_def_var(ncid, 'an_dep_cor', NF_REAL, nvdims_field, vdims_field, &
           varid_an_dep_cor)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_an_dep_cor, 'long_name', LEN_TRIM(cname), cname)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_an_dep_cor, 'units', LEN_TRIM(cunit_dep), cunit_dep)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_an_dep_cor, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_an_dep_cor, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)


    cname='Standard deviation of bias corrected analysis departure '//cname2
    iret = nf_def_var(ncid, 'an_dep_cor_std', NF_REAL, nvdims_field, vdims_field, &
           varid_an_dep_cor_std)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_an_dep_cor_std, 'long_name', LEN_TRIM(cname), cname)
    call check_err(iret)
    iret = nf_put_att_text(ncid, varid_an_dep_cor_std, 'units', LEN_TRIM(cunit_dep), cunit_dep)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_an_dep_cor_std, 'missing_value', NF_FLOAT, 1, miss_nc)
    call check_err(iret)
    iret = nf_put_att_real(ncid, varid_an_dep_cor_std, 'scale_factor', NF_FLOAT, 1, 1.)
    call check_err(iret)
  ENDIF

!-------------------------------------------------------------------------------
! Section 2g: leave define mode
!-------------------------------------------------------------------------------
  iret = nf_enddef(ncid)
  call check_err(iret)

!-------------------------------------------------------------------------------
! Section 3: store variables
!-------------------------------------------------------------------------------
! Section 3a: store levels
!-------------------------------------------------------------------------------
  iret = nf_put_var_int(ncid, id_level, level)
  call check_err(iret)
       
!-------------------------------------------------------------------------------
! Section 3b: store areas
!-------------------------------------------------------------------------------
  iret = nf_put_var_int(ncid, id_area, area)
  call check_err(iret)

!-------------------------------------------------------------------------------
! Section 3c: store surface types
!-------------------------------------------------------------------------------
  iret = nf_put_var_int(ncid, id_surf, surf)
  call check_err(iret)

!-------------------------------------------------------------------------------
! Section 3d: store flag types
!-------------------------------------------------------------------------------
  iret = nf_put_var_int(ncid, id_flag, flag)
  call check_err(iret)

!-------------------------------------------------------------------------------
! Section 3e: store alldata_flags 
!-------------------------------------------------------------------------------
  iret = nf_put_var_int(ncid, id_alldata_flag, alldata_flag)
  call check_err(iret)

!-------------------------------------------------------------------------------
! Section 4: close netCDF file
!-------------------------------------------------------------------------------
  iret = nf_close(ncid)
  call check_err(iret)

  DEALLOCATE(level)
  DEALLOCATE(surf)
  DEALLOCATE(flag)
  DEALLOCATE(alldata_flag)
RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE template_hist


! Subroutine for errors
!-------------------------------------------------------------------------------
SUBROUTINE check_err(iret)
!-------------------------------------------------------------------------------
  INTEGER :: &
    iret,ierr   ! error flags

  IF (iret .ne. NF_NOERR) then
    print *, nf_strerror(iret)
    ierr=1
    CALL EXIT(1)
  ENDIF
RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE check_err

END MODULE mod_sat_create_netcdf

