PROGRAM sat_geo_plot

!-------------------------------------------------------------------------------
!
! Description:
!   Program to plot fields on geographical grid from netCDF file
!   (output from sat_monitor.f90 as geo_means)
!
!   - reads netCDF file
!   - plots selected fields
!
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20010108   Christina K"opken
!            20011127   Christina K"opken, introduce 'mode' for mode dependent
!                         title settings
!            20011128   Christina K"opken, introduce options to plot fg_dep_bcor
!                         an_dep_bcor fields
!            20021031   Antje Dethof: Introduce modes temp and pwc.  
!            20030205   Pauline Butterworth: introduce mode dmsp.  
!            20030429   Jonathan Smith :  use of mod_sat_common added 
!            20030701   Jonathan Smith :  autorange for plot scale added 
!            20040319   Gerald van der Grijn: METEOSAT-8 added
!            200502     Gerald van der Grijn: added extra dimension (usage flag)
!            200504     Gerald van der Grijn: added mode DMSPRAINY and TCWV
!            200511     Gerald van der Grijn: MTSAT added
!            20060926   Rossana Dragani: add o3msg mode
!            20060124   Mohamed DAHOUI : add DBAMV mode
!            20080429   Mohamed DAHOUI : add TCWV and RAINY from AMSRE, TMI and SSMIS
!            20080704   Mohamed DAHOUI : add MERIS TCWV
!            20090511   Mohamed DAHOUI : add SCATT 
!            20090518   Mohamed DAHOUI : add WINDSAT 
!            20090708   Mohamed DAHOUI : add SOIL MOISTURE 
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------

! Module used:    
!-------------------------------------------------------------------------------

USE  mod_sat_common, ONLY : maxchan,maxflag ! maximal number of channels/levels for one single measurement
USE  mod_sat_plot                           ! for autoranging plots 
 
   IMPLICIT NONE

! 1. Variables for grid specification
!-------------------------------------------------------------------------------
  INTEGER, PARAMETER  :: iundef=-9999
  REAL, PARAMETER     :: rundef=-9999.

  INTEGER, PARAMETER   :: &
    nlat=180    ,&! number of latitude lines in grid
    nlon=360      ! number of longitude lines in grid

  REAL      :: &
    dlat=-1.    ,&! grid resolution in latitude
    dlon=1.     ,&! grid resolution in longitude
    rwest=0.    ,&! western edge of grid
    rnorth=90.    ! northern edge of grid

  INTEGER, PARAMETER  ::  maxfields=10
  
! 2. Namelist variables 
!-------------------------------------------------------------------------------
  INTEGER :: &
    nfields              ,&! number of fields to plot
    nflag                ,&! number of flags to plot
    isel_flag(maxflag)=0 ,&! list of flags to plot
    nselect              ,&! number of channels/levels to treat
    isel_chan(maxchan)=0   ! list of channels/levels to treat

  REAL    :: dotsize=2.52

  CHARACTER (LEN=240):: &
    mode         ,&! data type mode
    file_nc1=""  ,&! fb input file or ECMA file
    file_nc2=""  ,&! fb input file or ECMA file
    cfieldname(maxfields)=" "  ,&! selected fields
    cfieldname2(maxfields)=" "  ,&  ! selected fields
    cfieldname_in(maxfields)=" " ,&  ! selected fields
    cfield_num(1)=" ",&   ! dummy for reading routine call
    projection , &
    hemisphere

! LOGICAL         :: &
!   l_hourly       ! weekly/monthly file of geo means for each hour of the day


! 3. Data variables
!-------------------------------------------------------------------------------
  INTEGER  ::  &
    satellite               ,& ! satellite to treat
    ind_chan(maxchan)       ,& ! array positions of found channels
    ind_flag(maxflag)       ,& ! array positions of found flags
    chan_index              ,& ! index of array position ('airs') or ichan (the rest)
    dummy_ind_chan(maxchan) ,& ! for second call to in_geo_nc
    dummy_ind_flag(maxflag) ,&       
    sensor                     ! instrument to treat

  REAL, ALLOCATABLE ::  &    
    ndata(:,:,:,:,:)  ,&! number of data per grid box (needed for calculating means)
    ndata2(:,:,:,:,:) ,&! number of data per grid box
    array(:,:,:,:,:)  ,&! all data fields as (lat,lon,channels,,flags,field)
    array2(:,:,:,:,:) ,&! all data fields as (lat,lon,channels,flags,field)
    pres_t(:),pres_b(:) ,&!top and bottom values of ozone layers as (channels)
    zmin(:,:,:),zmax(:,:,:),zmean(:,:,:),zmin2(:,:,:),zmax2(:,:,:),zmean2(:,:,:)  ! min,max,mean

  LOGICAL :: mask_lonlat(nlon,nlat),mask_lonlat1(nlon,nlat),mask_latlon(nlat,nlon)
  REAL    :: default, default2, dummy(nlon,nlat), pres_bb,pres_tt

  CHARACTER (LEN=80):: ctitle=" ",ctitle1=" ", ctitle2=" ", ctitle3=" ",&
                       ctext=" ",ctext_h=" ",cpres=""
  CHARACTER (LEN=10):: cdate_start=" ", cdate_end=" "
  CHARACTER (LEN=7) :: ctop=" ",cbot=" "

  CHARACTER (LEN=6) :: chour=" "
  CHARACTER (LEN=4) :: cexp=" "
  CHARACTER (LEN=2) :: clev=" "
  CHARACTER (LEN=40):: cflag(maxflag)=" "

  CHARACTER (LEN=50)  :: cdummy=" "
  CHARACTER (LEN=50)  :: cdummy2=" "

! 4. Variables for plotting
!-------------------------------------------------------------------------------
  INTEGER   ::  i,f,ichan,iflag,jf,plot_margin,level
  INTEGER   :: &
    ind_fgdep=-1,ind_andep=-1,ind_bcor=-1
    
  REAL      :: &
    anwlon,aselon,anwlat,aselat ,&! selected geo area
    cint_1(maxchan)=-99.   ,&! contour interval (for field 1)
    cint_2(maxchan)=-99.   ,&! contour interval (for field 2)
    cint_3(maxchan)=-99.   ,&! contour interval (for field 3)
    cint_4(maxchan)=-99.   ,&! contour interval (for field 4)
    cint_5(maxchan)=-99.   ,&! contour interval (for field 5)
    cint_6(maxchan)=-99.   ,&! contour interval (for field 6)
    cint_7(maxchan)=-99.   ,&! contour interval (for field 7)
    cint_8(maxchan)=-99.   ,&! contour interval (for field 8)
    cint_9(maxchan)=-99.   ,&! contour interval (for field 9)
    cint_10(maxchan)=-99.  ,&! contour interval (for field 10)
    cmin_1(maxchan)=-99.   ,&! minimum value for field 1 (=-99. if +/- plot)
    cmin_2(maxchan)=-99.   ,&! minimum value for field 2 (=-99. if +/- plot)
    cmin_3(maxchan)=-99.   ,&! minimum value for field 3 (=-99. if +/- plot)
    cmin_4(maxchan)=-99.   ,&! minimum value for field 4 (=-99. if +/- plot)
    cmin_5(maxchan)=-99.   ,&! minimum value for field 5 (=-99. if +/- plot)
    cmin_6(maxchan)=-99.   ,&! minimum value for field 6 (=-99. if +/- plot)
    cmin_7(maxchan)=-99.   ,&! minimum value for field 7 (=-99. if +/- plot)
    cmin_8(maxchan)=-99.   ,&! minimum value for field 8 (=-99. if +/- plot)
    cmin_9(maxchan)=-99.   ,&! minimum value for field 9 (=-99. if +/- plot)
    cmin_10(maxchan)=-99.   ,&! minimum value for field 10 (=-99. if +/- plot)
    cint=0.5    ,&! contour interval
    cmin=-99.   ,&! minimal value  (=-99. if +/- plot)
    cmax        ,&! maximum value used to auto-calculate cint 
    offset(maxfields)=0.   ,&! offset for each field
    fac(maxfields)=1.        ! scaling factor for plotting

  CHARACTER (LEN=80) :: unit=" "
  CHARACTER(LEN=20) :: colours1(22),colours2(21),&
               colours_n1(24),colours_n2(23),colours_n3(27)
  REAL, DIMENSION(30) :: levels

!....oldies from original program, tidy up if some time left....
  LOGICAL :: plot_land = .true.

  NAMELIST /input/mode,file_nc1,file_nc2
  NAMELIST /selection/nselect,isel_chan,nflag,isel_flag,nfields,cfieldname
  NAMELIST /plot/anwlon,aselon,anwlat,aselat ,&
           cint_1,cint_2,cint_3,cint_4,cint_5,cint_6,cint_7,cint_8,cint_9,cint_10, &
           cmin_1,cmin_2,cmin_3,cmin_4,cmin_5,cmin_6,cmin_7,cmin_8,cmin_9,cmin_10, &
           ctext,fac,unit,offset,dotsize,projection,hemisphere
  
  DATA colours1 /"RGB(0.45,0.64,1.)","RGB(0.47,0.80,1.)","RGB(0.49,0.95,1.)",&
                 "RGB(0.51,1.,0.92)","RGB(0.53,1.,0.8)","RGB(0.55,1.,0.68)",&
		 "RGB(0.57,1.,0.58)","RGB(0.69,1.,0.59)","RGB(0.82,1.,0.61)",&
		 "RGB(0.93,1.,0.63)","RGB(  1.,0.97,0.65)","RGB(  1.,0.89,0.67)",&
                 "RGB(1.,0.82,0.57)","RGB(1.,0.75,0.47)","RGB(0.99,0.67,0.37)",&
		 "RGB(0.98,0.58,0.27)","RGB(0.98,0.47,0.17)","RGB(0.97,0.36,0.07)",&
                 "RGB(0.91,0.26,0.03)","RGB(0.81,0.19,0.03)","RGB(0.70,0.13,0.03)",&
		 "RGB(0.6,0.08,0.03)"/
  DATA colours2 /"RGB(0.45,0.64,1.)","RGB(0.47,0.80,1.)","RGB(0.49,0.95,1.)",&
                 "RGB(0.51,1.,0.92)","RGB(0.54,1.,0.74)",&
		 "RGB(0.57,1.,0.58)","RGB(0.69,1.,0.59)","RGB(0.82,1.,0.61)",&
		 "RGB(0.93,1.,0.63)","RGB(  1.,0.97,0.65)","RGB(  1.,0.89,0.67)",&
                 "RGB(1.,0.82,0.57)","RGB(1.,0.75,0.47)","RGB(0.99,0.67,0.37)",&
		 "RGB(0.98,0.58,0.27)","RGB(0.98,0.47,0.17)","RGB(0.97,0.36,0.07)",&
                 "RGB(0.91,0.26,0.03)","RGB(0.81,0.19,0.03)","RGB(0.70,0.13,0.03)",&
		 "RGB(0.6,0.08,0.03)"/

  DATA colours_n1 /"RGB(0.,0.,0.5)","RGB(0.45,0.64,1.)","RGB(0.47,0.80,1.)","RGB(0.49,0.95,1.)",&
                 "RGB(0.51,1.,0.92)","RGB(0.53,1.,0.8)","RGB(0.55,1.,0.68)",&
         "RGB(0.57,1.,0.58)","RGB(0.69,1.,0.59)","RGB(0.82,1.,0.61)",&
         "RGB(0.93,1.,0.63)","RGB(  1.,0.97,0.65)","RGB(  1.,0.89,0.67)",&
                 "RGB(1.,0.82,0.57)","RGB(1.,0.75,0.47)","RGB(0.99,0.67,0.37)",&
         "RGB(0.98,0.58,0.27)","RGB(0.98,0.47,0.17)","RGB(0.97,0.36,0.07)",&
                 "RGB(0.91,0.26,0.03)","RGB(0.81,0.19,0.03)","RGB(0.70,0.13,0.03)",&
         "RGB(0.6,0.08,0.03)","RGB(0.184,0.,0.)"/
  DATA colours_n3 /"RGB(0.,0.,0.5)","RGB(0.,0.32,0.91)",&
                 "RGB(0.21,0.49,1.)","RGB(0.45,0.64,1.)","RGB(0.47,0.80,1.)","RGB(0.49,0.95,1.)",&
                 "RGB(0.51,1.,0.92)","RGB(0.53,1.,0.8)","RGB(0.55,1.,0.68)",&
         "RGB(0.57,1.,0.58)","RGB(0.69,1.,0.59)","RGB(0.82,1.,0.61)",&
         "RGB(0.93,1.,0.63)","RGB(  1.,0.97,0.65)","RGB(  1.,0.89,0.67)",&
                 "RGB(1.,0.82,0.57)","RGB(1.,0.75,0.47)","RGB(0.99,0.67,0.37)",&
         "RGB(0.98,0.58,0.27)","RGB(0.98,0.47,0.17)","RGB(0.97,0.36,0.07)",&
                 "RGB(0.91,0.26,0.03)","RGB(0.81,0.19,0.03)","RGB(0.70,0.13,0.03)",&
         "RGB(0.6,0.08,0.03)","RGB(0.4,0.06,0.02)","RGB(0.184,0.,0.)"/
  DATA colours_n2 /"RGB(0.,0.,0.5)","RGB(0.45,0.64,1.)","RGB(0.47,0.80,1.)","RGB(0.49,0.95,1.)",&
                 "RGB(0.51,1.,0.92)","RGB(0.54,1.,0.74)",&
         "RGB(0.57,1.,0.58)","RGB(0.69,1.,0.59)","RGB(0.82,1.,0.61)",&
         "RGB(0.93,1.,0.63)","RGB(  1.,0.97,0.65)","RGB(  1.,0.89,0.67)",&
                 "RGB(1.,0.82,0.57)","RGB(1.,0.75,0.47)","RGB(0.99,0.67,0.37)",&
         "RGB(0.98,0.58,0.27)","RGB(0.98,0.47,0.17)","RGB(0.97,0.36,0.07)",&
                 "RGB(0.91,0.26,0.03)","RGB(0.81,0.19,0.03)","RGB(0.70,0.13,0.03)",&
         "RGB(0.6,0.08,0.03)","RGB(0.184,0.,0.)"/
 
!-------------------------------------------------------------------------------
! Begin program sat_geo_plot
!-------------------------------------------------------------------------------
 PRINT*,'BEGIN of sat_geo_plot.f90'

 anwlon=0. ; aselon=360. ; anwlat=90. ; aselat=-90.

!-------------------------------------------------------------------------------
! Section 1: Read namelist input parameters
!-------------------------------------------------------------------------------

  READ(*,input,END=10)
10 CONTINUE
! WRITE(*,input)

!   READ(*,time_average,END=12)
! 12 CONTINUE
!   WRITE(*,time_average)

  READ(*,selection,END=13)
13 CONTINUE
! WRITE(*,selection)

  READ(*,plot,END=14)
14 CONTINUE
! WRITE(*,plot)

!-------------------------------------------------------------------------------
! Section 1a: Define mask which Hemisphere to handel
!-------------------------------------------------------------------------------
  IF(projection=='POLAR_STEREOGRAPHIC')THEN
      mask_lonlat1=.false.
      IF(hemisphere.eq.'NORTH')THEN
         mask_lonlat1(1:NLON,1:NLAT/2)=.true.
      ELSEIF(hemisphere.eq.'SOUTH')THEN
         mask_lonlat1(1:NLON,NLAT/2+1:NLAT)=.true.
      ELSE
         STOP 'Error sat_geo_plot: no Hemisphere defined for polar-stereographic plot '
      ENDIF
  ELSE
     mask_lonlat1=.true.
  ENDIF

!-------------------------------------------------------------------------------
! Section 2: Read the data
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
! Section 2a: Check if a composed field is requested and retain position
!             for fields in data array
!-------------------------------------------------------------------------------
  cfieldname_in=cfieldname

  DO jf=1,nfields
     IF (cfieldname(jf) == 'fg_dep_bcor') THEN
         ind_fgdep=jf
         cfieldname(jf) = 'fg_dep'     ! fetch fg_dep from file
     ELSEIF (cfieldname(jf) == 'an_dep_bcor') THEN
         ind_andep=jf
         cfieldname(jf) = 'an_dep'     ! fetch an_dep from file
     ENDIF
  ENDDO

  IF (ind_fgdep > 0 .or. ind_andep > 0 ) THEN
     PRINT *,'I modify field-list and fetch bcor to do bias correction !'
     nfields=nfields+1
     cfieldname(nfields)='bcor'
     ind_bcor=nfields
  ENDIF
  
  cfieldname_in=cfieldname
  cfieldname2=cfieldname

  ALLOCATE (array(nlon,nlat,nselect,nflag,nfields) )
  ALLOCATE (ndata(nlon,nlat,nselect,nflag,1) )
  ALLOCATE (ndata2(nlon,nlat,nselect,nflag,1) )
  ALLOCATE(pres_t(nselect))
  ALLOCATE(pres_b(nselect))
  ALLOCATE(zmin(nselect,nflag,nfields))
  ALLOCATE(zmin2(nselect,nflag,nfields))
  ALLOCATE(zmax(nselect,nflag,nfields))
  ALLOCATE(zmax2(nselect,nflag,nfields))
  ALLOCATE(zmean(nselect,nflag,nfields))
  ALLOCATE(zmean2(nselect,nflag,nfields))

!-------------------------------------------------------------------------------
! Section 2b: Read the data
!-------------------------------------------------------------------------------
  cfield_num='number'
  CALL in_geo_nc(file_nc1   ,&
                 maxchan,nselect,isel_chan,nflag,isel_flag,nfields,cfieldname ,&
                 pres_t,pres_b,cexp, cflag, satellite, sensor               ,&
                 array,default,ctitle,cdate_start,cdate_end,chour, ind_chan, ind_flag)
  CALL in_geo_nc(file_nc1   ,&
                 maxchan,nselect,isel_chan,nflag,isel_flag,1,cfield_num       ,&
                 pres_t,pres_b,cexp, cflag, satellite, sensor               ,&
                 ndata,default,ctitle,cdate_start,cdate_end,chour, dummy_ind_chan, dummy_ind_flag)
  default = default

! compute any derived fields
  IF (ind_fgdep > 0 .or. ind_andep > 0) THEN
     mask_lonlat=mask_lonlat1
     DO iflag=1,nflag
       DO ichan=1,nselect
         IF (ind_fgdep > 0) THEN
            WHERE (array(:,:,ichan,iflag,ind_fgdep) == default ) mask_lonlat=.false.
            WHERE (mask_lonlat) &
            array(:,:,ichan,iflag,ind_fgdep)=array(:,:,ichan,iflag,ind_fgdep)-array(:,:,ichan,iflag,ind_bcor)
         ENDIF
         IF (ind_andep > 0) THEN
            WHERE (array(:,:,ichan,iflag,ind_andep) == default ) mask_lonlat=.false.
            WHERE (mask_lonlat) &
            array(:,:,ichan,iflag,ind_andep)=array(:,:,ichan,iflag,ind_andep)-array(:,:,ichan,iflag,ind_bcor)
         ENDIF
       ENDDO
     ENDDO
     IF (LEN_TRIM(file_nc2) <=0 .and. ind_bcor > 0) nfields=nfields-1
  ENDIF

! compute min,max,means (=arithmetic mean taking number of data points per
!    grid box into account, for field=number straight mean of num per box)
  DO ichan=1,nselect
   DO iflag=1,nflag
    DO jf=1,nfields
     mask_lonlat=mask_lonlat1
     WHERE (array(:,:,ichan,iflag,jf) == default ) mask_lonlat=.false.
     zmin(ichan,iflag,jf)=MINVAL(array(:,:,ichan,iflag,jf),MASK=mask_lonlat)
     zmax(ichan,iflag,jf)=MAXVAL(array(:,:,ichan,iflag,jf),MASK=mask_lonlat)
     IF (INDEX(cfieldname_in(jf),'stdv') == 0) THEN
       PRINT *,'mean field ',INDEX(cfieldname_in(jf),'stdv'),cfieldname_in(jf)
       dummy(:,:) = array(:,:,ichan,iflag,jf) * ndata(:,:,ichan,iflag,1)
       zmean(ichan,iflag,jf)=  SUM(dummy,MASK=mask_lonlat)                &
!                            / SUM(ndata(:,:,ichan,iflag,jf),MASK=mask_lonlat)
                             / SUM(ndata(:,:,ichan,iflag,1),MASK=mask_lonlat)
     ELSE
       PRINT *,'stdv field ',INDEX(cfieldname_in(jf),'stdv'),cfieldname_in(jf)
       zmean(ichan,iflag,jf) = default
     ENDIF
     IF (INDEX(cfieldname_in(jf),'number') > 0) THEN
       zmean(ichan,iflag,jf)=  SUM(array(:,:,ichan,iflag,jf),MASK=mask_lonlat)
       dummy(:,:) = 1.
       zmean(ichan,iflag,jf)=  zmean(ichan,iflag,jf) &
                       / SUM(dummy(:,:),MASK=mask_lonlat) != number of valid boxes
     ENDIF
    ENDDO
   ENDDO
  ENDDO

! compute difference fields if second filename given (only where both fields defined)
  IF (LEN_TRIM(file_nc2) > 0) THEN

     PRINT *,'Difference plot, read in second set of fields '
     ALLOCATE (array2(nlon,nlat,nselect,nflag,nfields) )
     cfield_num='number'
     CALL in_geo_nc(file_nc2   ,&
                 maxchan,nselect,isel_chan,nflag,isel_flag,nfields,cfieldname2 ,&
                 pres_t,pres_b,cexp, cflag, satellite, sensor                ,&
                 array2,default2,ctitle,cdate_start,cdate_end,chour, ind_chan, ind_flag)
     CALL in_geo_nc(file_nc2   ,&
                 maxchan,nselect,isel_chan,nflag,isel_flag,1,cfield_num        ,&
                 pres_t,pres_b,cexp, cflag, satellite, sensor                ,&
                 ndata2,default,ctitle,cdate_start,cdate_end,chour, dummy_ind_chan, dummy_ind_flag)

! compute any derived fields
     IF (ind_fgdep > 0 .or. ind_andep > 0) THEN
        mask_lonlat=mask_lonlat1
        DO ichan=1,nselect
           WHERE (array2(:,:,ichan,iflag,ind_fgdep) == default ) mask_lonlat=.false.
           IF (ind_fgdep > 0) WHERE (mask_lonlat) &
               array2(:,:,ichan,iflag,ind_fgdep)=array2(:,:,ichan,iflag,ind_fgdep)-array2(:,:,ichan,iflag,ind_bcor)
           IF (ind_andep > 0) WHERE (mask_lonlat) &
               array2(:,:,ichan,iflag,ind_andep)=array2(:,:,ichan,iflag,ind_andep)-array2(:,:,ichan,iflag,ind_bcor)
        ENDDO
        IF (ind_bcor > 0) nfields=nfields-1
     ENDIF

! compute difference field and min,max,mean at points where both fields are defined
     DO jf=1,nfields
        DO ichan=1,nselect

           mask_lonlat=mask_lonlat1
           WHERE (array(:,:,ichan,iflag,jf) == default ) mask_lonlat=.false.
           WHERE (array2(:,:,ichan,iflag,jf) == default2 ) mask_lonlat=.false.

           WHERE (mask_lonlat)
              array(:,:,ichan,iflag,jf) = array(:,:,ichan,iflag,jf) - array2(:,:,ichan,iflag,jf)
           ELSEWHERE
              array(:,:,ichan,iflag,jf) = default
           ENDWHERE
           zmin(ichan,iflag,jf)=MINVAL(array(:,:,ichan,iflag,jf),MASK=mask_lonlat)
           zmax(ichan,iflag,jf)=MAXVAL(array(:,:,ichan,iflag,jf),MASK=mask_lonlat)
           IF (INDEX(cfieldname_in(jf),'stdv') == 0) THEN
             PRINT *,'mean field ',INDEX(cfieldname_in(jf),'stdv'),cfieldname_in(jf)
             dummy(:,:) = array(:,:,ichan,iflag,jf) * ndata(:,:,ichan,iflag,jf)
             zmean(ichan,iflag,jf)=  SUM(dummy,MASK=mask_lonlat)                &
                             / SUM(ndata(:,:,ichan,iflag,jf),MASK=mask_lonlat)
             array2(:,:,ichan,iflag,jf) = array2(:,:,ichan,iflag,jf) * ndata2(:,:,ichan,iflag,jf)
             zmean2(ichan,iflag,jf)=  SUM(array2(:,:,ichan,iflag,jf),MASK=mask_lonlat)  &
                              / SUM(ndata2(:,:,ichan,iflag,jf),MASK=mask_lonlat)
             zmean(ichan,iflag,jf)=zmean(ichan,iflag,jf)-zmean2(ichan,iflag,jf)
           ELSE
             PRINT *,'stdv field ',INDEX(cfieldname_in(jf),'stdv'),cfieldname_in(jf)
             zmean(ichan,iflag,jf) = default
           ENDIF
           IF (INDEX(cfieldname_in(jf),'number') > 0) THEN
             zmean(ichan,iflag,jf)=  SUM(array(:,:,ichan,iflag,jf),MASK=mask_lonlat)
             dummy(:,:) = 1.
             zmean(ichan,iflag,jf)=  zmean(ichan,iflag,jf) &
                           / SUM(dummy(:,:),MASK=mask_lonlat) != number of valid boxes
           ENDIF
        ENDDO
     ENDDO

! Change cflag for difference plot
!    cflag='Difference plot'
  ENDIF

!-------------------------------------------------------------------------------
! Section 3: Plot the fields
!-------------------------------------------------------------------------------

  CALL POPEN

  DO i=1,nselect
  
     ichan=isel_chan(i)
     
     if (TRIM(mode) == 'airs' .OR. TRIM(mode) == 'iasi') then  !for AIRS/IASI use array index to get scaling (set out of 324, not 2377)
       chan_index = ind_chan(i) 
     else 
       chan_index = ichan 
     end if 
     print *,'DEBUG IT*******', i, ichan, chan_index, ' for ', mode
     print *, 'ind ', ind_chan

     DO f=1,nflag
       iflag=isel_flag(f)
       
       DO jf=1,nfields

         PRINT *,'Plot : Channel/Layer, field :',i,TRIM(cfieldname_in(jf))

         IF (cfieldname_in(jf) == 'number') THEN
           cmin = cmin_1(chan_index)
           cint = cint_1(chan_index)
         ELSEIF (cfieldname_in(jf) == 'obs') THEN
           cmin = cmin_2(chan_index)
           cint = cint_2(chan_index)
         ELSEIF (cfieldname_in(jf) == 'fg_dep') THEN
           cmin = cmin_3(chan_index)
           cint = cint_3(chan_index)
         ELSEIF (cfieldname_in(jf) == 'fg_dep_bcor') THEN
           cmin = cmin_3(chan_index)
           cint = cint_3(chan_index)
         ELSEIF (cfieldname_in(jf) == 'an_dep') THEN
           cmin = cmin_4(chan_index)
           cint = cint_4(chan_index)
         ELSEIF (cfieldname_in(jf) == 'an_dep_bcor') THEN
           cmin = cmin_4(chan_index)
           cint = cint_4(chan_index)
         ELSEIF (cfieldname_in(jf) == 'bcor') THEN
           cmin = cmin_5(chan_index)
           cint = cint_5(chan_index)
         ELSEIF (cfieldname_in(jf) == 'obs_stdv') THEN
           cmin = cmin_6(chan_index)
           cint = cint_6(chan_index)
         ELSEIF (cfieldname_in(jf) == 'fg_stdv') THEN
           cmin = cmin_7(chan_index)
           cint = cint_7(chan_index)
         ELSEIF (cfieldname_in(jf) == 'an_stdv') THEN
           cmin = cmin_8(chan_index)
           cint = cint_8(chan_index)
         ELSEIF (cfieldname_in(jf) == 'bcor_stdv') THEN
           cmin = cmin_9(chan_index)
           cint = cint_9(chan_index)
         ENDIF

!        autorange: if (TRIM(mode) == 'airs') then  !for AIRS only 
!      ! set autoranges - always for now but use -999. later on as a flag for this 
!        if (cfieldname_in(jf) == 'obs') then 
!           plot_margin = 5                 ! set to 5 Kelvin limits for obs
!        else 
!           plot_margin = -1                ! rest are automatic
!        end if
!        call set_range( zmax(i,jf), zmin(i,jf), cmax, cmin, plot_margin)
!        if (cfieldname_in(jf) == 'number') cmin = 1  ! special for number, start at 1 
!          cint = (cmax - cmin) / 20.0
!        end if autorange

! make up the plot titles, basic setting - and mode-dependent choices
         ctitle1=TRIM(ctitle)
         ctitle2=TRIM(cfieldname(jf))
         IF (LEN_TRIM(ctext) == 0) THEN
            ctitle3='Data Period = '//cdate_start//' - '//cdate_end//' ,  Hour = '//chour
            ctext_h='EXP = '//cexp
         ELSE
            ctitle3='Data Period = '//cdate_start//' - '//cdate_end
            ctext_h=TRIM(ctext)
         ENDIF
         SELECT CASE(TRIM(mode))
         CASE('geos')
           write(cdummy,'(I2.2)') ichan
           cdummy2=""
           IF (TRIM(cflag(f)) /= "basic") cdummy2=TRIM(cflag(f))
           IF (satellite >= 50 .and. satellite < 55) THEN
             IF(ichan == 1) write(cdummy,'(a)')' ,  Channel = WV'
             IF(ichan == 2) write(cdummy,'(a)')' ,  Channel = IR'
           ELSEIF ((satellite >= 71 .and. satellite <= 74) .OR. &
             (satellite >= 55 .and. satellite <= 58))  THEN
             IF(ichan == 1) write(cdummy,'(a)')' ,  Channel = IR3.9'
             IF(ichan == 2) write(cdummy,'(a)')' ,  Channel = WV6.2'
             IF(ichan == 3) write(cdummy,'(a)')' ,  Channel = WV7.3'
             IF(ichan == 4) write(cdummy,'(a)')' ,  Channel = IR8.7'
             IF(ichan == 5) write(cdummy,'(a)')' ,  Channel = IR9.7'
             IF(ichan == 6) write(cdummy,'(a)')' ,  Channel = IR10.8'
             IF(ichan == 7) write(cdummy,'(a)')' ,  Channel = IR12.0'
             IF(ichan == 8) write(cdummy,'(a)')' ,  Channel = IR13.4'
	   ELSEIF (satellite >= 171 .and. satellite <= 172) THEN ! MTSAT
             IF(ichan == 1) write(cdummy,'(a)')' ,  Channel = 10.8'
             IF(ichan == 2) write(cdummy,'(a)')' ,  Channel = 12.0'
             IF(ichan == 3) write(cdummy,'(a)')' ,  Channel = 6.8'
             IF(ichan == 4) write(cdummy,'(a)')' ,  Channel = 3.8'
           ELSEIF (satellite >= 250 .and. satellite <= 255) THEN
             IF(ichan == 1) write(cdummy,'(a)')' , Channel = IR3.9'
             IF(ichan == 2) write(cdummy,'(a)')' , Channel = WV6.7'
             IF(ichan == 3) write(cdummy,'(a)')' , Channel = IR10.7'
             IF(ichan == 4) write(cdummy,'(a)')' , Channel = IR12.0'
           ELSEIF (satellite >= 256 .and. satellite <= 260) THEN
             IF(ichan == 1) write(cdummy,'(a)')' , Channel = IR3.9'
             IF(ichan == 2) write(cdummy,'(a)')' , Channel = WV6.7'
             IF(ichan == 3) write(cdummy,'(a)')' , Channel = IR10.7'
             IF(ichan == 4) write(cdummy,'(a)')' , Channel = IR13.3'
           ENDIF
           ctitle1=TRIM(ctitle1)//TRIM(cdummy)
           IF (ind_bcor > 0) ctitle2=TRIM(cfieldname(jf))//' (bcorr.)'
           ctitle2=TRIM(ctitle2)//' '//TRIM(unit)//' '//TRIM(cdummy2)
         CASE('noaa','ears','pacrars','dmsp','dmsprainy','tcwv',&
         &    'rainyamsre','tcwvamsre','rainytmi', 'tcwvtmi',&
         &    'rainyssmis','tcwvssmis','amsre','tmi','ssmis','meris','windsat','slmoist')
           write(cdummy,'(a3,I2.2)')' - ',ichan
	   ctitle1=TRIM(ctitle1)//TRIM(cdummy)
           cdummy2=""
           IF (TRIM(cflag(f)) /= "basic") cdummy2=TRIM(cflag(f))
           IF (ind_bcor > 0) ctitle2=TRIM(cfieldname(jf))//' (bcorr.)'
           ctitle2=TRIM(ctitle2)//' '//TRIM(unit)//' '//TRIM(cdummy2)
         CASE('airs','iasi')
           write(cdummy,'(I6)') ichan
           ctitle1 = TRIM(ctitle1)//' - '//TRIM(ADJUSTL(cdummy))
           cdummy2 = ""
           IF (TRIM(cflag(f)) /= "basic") cdummy2=TRIM(cflag(f))
           IF (ind_bcor > 0) ctitle2=TRIM(cfieldname(jf))//' (bcorr.)'
           ctitle2=TRIM(ctitle2)//' '//TRIM(unit)//' '//TRIM(cdummy2)
         CASE('o3','o3knmi','o3msg','pwc','temp','no2','co2','so2','co','ch2o','go3','aerosol')
           cdummy2=""
           IF (TRIM(cflag(f)) /= "basic") cdummy2=TRIM(cflag(f))
           IF (cfieldname_in(jf) == 'number') THEN
             ctitle2=TRIM(cfieldname(jf))//' '//cdummy2
           ELSE
             ctitle2=TRIM(cfieldname(jf))//' '//TRIM(unit)//' '//cdummy2
           ENDIF
           ctitle1=TRIM(ctitle1)//TRIM(cdummy)
           write(clev,'(I2.2)') ichan
           pres_tt=pres_t(chan_index)/100.
           pres_bb=pres_b(chan_index)/100.
           WRITE(ctop,'(F7.2)') pres_tt
           WRITE(cbot,'(F7.2)') pres_bb
           cpres=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' hPa'
           ctext_h=TRIM(ctext)//', Level = '//clev//', '//TRIM(cpres)
         CASE('gpsro')
           write(clev,'(I2.2)') ichan
           cdummy='Level = '//clev//' km'
           ctext_h=TRIM(ctext_h)//', '//TRIM(cdummy)
           cdummy2=""
           IF (TRIM(cflag(f)) /= "basic") cdummy2=TRIM(cflag(f))
           IF (cfieldname_in(jf) == 'number') THEN
             ctitle2=TRIM(cfieldname(jf))//' '//cdummy2
           ELSE
             ctitle2=TRIM(cfieldname(jf))//' '//TRIM(unit)//' '//cdummy2
           ENDIF
         CASE('amv_speed','dbamv_speed','amv_vd','dbamv_vd','amv_u','amv_v','amv_dir')
    	   pres_tt=pres_t(chan_index)/100.
           pres_bb=pres_b(chan_index)/100.
           WRITE(ctop,'(F7.2)') pres_tt
           WRITE(cbot,'(F7.2)') pres_bb
           cpres=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' hPa'
           cdummy='Level = '//TRIM(cpres)
           ctext_h=TRIM(ctext_h)//', '//TRIM(cdummy)
           cdummy2=""
           IF (TRIM(cflag(f)) /= "basic") cdummy2=TRIM(cflag(f))
           cdummy='Level = '//TRIM(cpres)
           ctext_h=TRIM(ctext_h)//', '//TRIM(cdummy)
	   ctitle2=TRIM(ctitle2)//' '//TRIM(unit)//' '//TRIM(cdummy2)
         CASE('scatt_speed','scatt_vd','scatt_u','scatt_v','scatt_dir')
           cdummy='Best ambiguous wind'
           ctext_h=TRIM(ctext_h)//', '//TRIM(cdummy)
           cdummy2=""
           IF (TRIM(cflag(f)) /= "basic") cdummy2=TRIM(cflag(f))
           ctext_h=TRIM(ctext_h)
	       ctitle2=TRIM(ctitle2)//' '//TRIM(unit)//' '//TRIM(cdummy2)
         END SELECT

! do the plotting for one channel and field
        array(:,:,i,f,jf) = array(:,:,i,f,jf) + offset(jf)
        CALL magplt(mode,array(:,:,i,f,jf),zmin(i,f,jf),zmax(i,f,jf),zmean(i,f,jf) ,&
                 cmin,cint,dotsize,default                 ,&
                 plot_land,anwlon,aselon,anwlat,aselat  ,&
                 projection,hemisphere                 ,&
                 TRIM(ctitle1),TRIM(ctitle2),TRIM(ctitle3),TRIM(ctext_h),cfieldname_in(jf))
  
      ENDDO
    ENDDO
  ENDDO

  CALL PCLOSE

CONTAINS

!-------------------------------------------------------------------------------
SUBROUTINE in_geo_nc(file_nc                                                       ,&
                     maxchan,nselect,isel_chan,nflag,isel_flag,nfields,cfieldname  ,&
                     pres_t,pres_b, cexp, cflag, satellite, sensor               ,&
                     array,default                                                 ,&
                     ctitle,cdate_start,cdate_end,chour, ind_chan, ind_flag)
!-------------------------------------------------------------------------------

  IMPLICIT NONE

  INCLUDE  'netcdf.inc'

! 1. input/output variables
!-------------------------------------------------------------------------------
  CHARACTER (LEN=*), INTENT(IN) :: &
    file_nc       ! file_name

  CHARACTER (LEN=*), INTENT(INOUT) :: &
    cfieldname(nfields)    ! long_name of field to select

  INTEGER, INTENT(IN)   ::              &
    nfields                            ,&
    nselect,isel_chan(nselect),maxchan ,&
    nflag,isel_flag(nflag)

! LOGICAL, INTENT(IN)   :: l_hourly

  INTEGER, INTENT(OUT)   ::  &
    satellite         ,&! satellite to treat
    ind_chan(nselect) ,&! position of selected channel in netCDF file arrays
    ind_flag(nflag)   ,&
    sensor              ! instrument to treat

  CHARACTER (LEN=80), INTENT(OUT)  ::  ctitle
  CHARACTER (LEN=10), INTENT(OUT)  ::  cdate_start,cdate_end
  CHARACTER (LEN=6),  INTENT(OUT)  ::  chour
  CHARACTER (LEN=4),  INTENT(OUT)  ::  cexp
  CHARACTER (LEN=40), INTENT(OUT)  ::  cflag(maxflag)

  REAL, INTENT(OUT)     ::  &
     array(nlon,nlat,nselect,nflag,nfields) ,&!
     pres_t(nselect),pres_b(nselect)        ,&!
     default

! 2. Local variables
!-------------------------------------------------------------------------------
  INTEGER       :: &
    varid_field(nfields)    ,&!
    i,j,k,ich,ii,jj,iflag   ,&!
    istart,iend             ,&!
    date_start   ,&! first date (time_start) in netCDF file/means
    ierr

  CHARACTER (LEN=10) :: ctem,cdummy

! 3. Variables for netCDF
!-----------------------
  INTEGER       :: &
    ncid        ,&! current file unit
    iret        ,&! return code
    ndims       ,&! # of global dimensions in netCDF file
    nvars       ,&! # of ariables in netCDF file
    natts       ,&! # of global attributes
    recdim      ,&! record dimension
    start(4)    ,&! indices for start of each dimension of the 4D field arrays
    count(4)    ,&! size of each of the dimensionss of the 4D field arrays
    nvatts      ,&! # of attributes assoc to given var
    nvatts_l    ,&! # of attributes assoc to given var
    nvdims      ,&! # of variable dimensions
    dimsiz      ,&! array holding dimension sizes
    attype      ,&! netCDF attribute type
    attlen      ,&! attribute length
    varid       ,&! variable handle
    vartyp      ,&! netCDF variable type
    varid_chan=-1      ,&! pointer to stored channel array
    varid_lev=-1      ,&! pointer to stored channel array
    varid_t=-1         ,&! pointer to times array
    varid_num=-1       ,&! pointer to obs
    varid_obs=-1       ,&! pointer to obs
    varid_fg_dep=-1    ,&! pointer to FG departures
    varid_an_dep=-1    ,&! pointer to analysis departures
    varid_bcor=-1      ,&! pointer to  bias cirrections
    varid_obs_rms=-1   ,&! pointer to obs
    varid_fg_rms=-1    ,&! pointer to FG departures
    varid_an_rms=-1    ,&! pointer to analysis departures
    varid_bcor_rms=-1  ,&! pointer to  bias cirrections

    varsize_t          ,&!
    varsize_lon        ,&!
    varsize_lat        ,&!
    varsize_chan      ,&!
    varsize_lev        ,&!
    varsize_flag       ,&!
    ival1(maxchan)       !

  INTEGER, DIMENSION(100) :: &
    vdims     ! variable dimensions

  REAL   :: &
    factor       ,&
    miss_nc      ,&! default value in netCDF file
    rval2(100  ) ,&!
    rval1       !
  CHARACTER (LEN=31) :: &
    attnam    ,&! attribute name
    varnam    ,&! variable names
    dimnam      ! dimension names

  CHARACTER (LEN=250) :: &
    cflag_all ,&! text of all possible flags
    text1

  CHARACTER, DIMENSION(:), ALLOCATABLE :: &
    text      ! text data area

  REAL, DIMENSION(:), ALLOCATABLE :: &
    rval      ! numerical data area

  REAL   :: zmin,zmax

  INTEGER, DIMENSION(:), ALLOCATABLE :: &
    ival      ! numerical data area
    
  REAL, ALLOCATABLE   ::  data(:,:)


!-------------------------------------------------------------------------------
! Begin Subroutine in_geo_nc
!-------------------------------------------------------------------------------
  PRINT *
  PRINT *,'Read averages on geographical grid'

  varid_field(1:nfields)=-1
  ind_chan(1:nselect)=-1
  ind_flag(1:nflag)=-1

  ierr = 0
!-------------------------------------------------------------------------------
! Section 1:  Open netCDF file and read global info
!             Get number of dimensions, variables, and read global attributes.
!             Check grid and selected channels of the field
!-------------------------------------------------------------------------------

  PRINT *,'Read global attributes of netCDF file :',file_nc

  iret = nf_open(file_nc,nf_write,ncid)
  IF(iret /= nf_noerr) CALL check_err(iret)

  iret=nf_inq(ncid,ndims,nvars,natts,recdim)
  
  DO j=1,natts
    iret=nf_inq_attname(ncid,NF_GLOBAL,j,attnam)       ! Get attribute names.
    iret=nf_inq_atttype(ncid,NF_GLOBAL,attnam,attype)  ! Get attribute types
    iret=nf_inq_attlen(ncid,NF_GLOBAL,attnam,attlen)   ! Get attribute lengths
    
! read a global attribute
    ival1 = iundef
    rval1 = rundef
    IF (attype.eq.2) THEN                                 ! charater attr. type
      allocate(text(attlen))
      iret=nf_get_att_text(ncid,NF_GLOBAL,attnam,text)
      PRINT *,attnam,(text(k),k=1,attlen)
      DO k=1,attlen
        text1(k:k)=text(k)
      ENDDO
      deallocate(text)
    ELSEIF(attype.eq.4) THEN                              ! any numerical attr.
      allocate(ival(attlen))
      iret=nf_get_att_int(ncid,NF_GLOBAL,attnam,ival)
      PRINT *,attnam,(ival(k),k=1,attlen)
      ival1(1:attlen)=ival(1:attlen)
      deallocate(ival)
    ELSE                                                  ! any numerical attr.
      allocate(rval(attlen))
      iret=nf_get_att_real(ncid,NF_GLOBAL,attnam,rval)
      PRINT *,attnam,(rval(k),k=1,attlen)
      rval1=rval(1)
      deallocate(rval)
    ENDIF


! check file contents  - and select certain information (satellite, sensor)
    IF (attnam == 'satellite') THEN
       satellite=ival1(1)
    ELSEIF (attnam == 'sensor') THEN
       sensor=ival1(1)
!   ELSEIF (attnam == 'codetype' .and. codetype /= ival1(1)) THEN
!      STOP 'Wrong codetype in netCDF file'
    ELSEIF (attnam == 'expver') THEN
       cexp=text1(1:attlen)
    ELSEIF (attnam == 'lon_west'.and. rwest /= rval1) THEN
       STOP 'Wrong western longitude in netCDF file grid'
    ELSEIF (attnam == 'lat_north' .and. rnorth /= rval1) THEN
       STOP 'Wrong northern latitude in netCDF file grid'
    ELSEIF (attnam == 'del_lon'.and. dlon /= rval1) THEN
       STOP 'Wrong longitude resolution in netCDF file grid'
    ELSEIF (attnam == 'del_lat'.and. dlat /= rval1) THEN
       STOP 'Wrong latitude resolution in netCDF file grid'
    ELSEIF (attnam == 'nlon'.and. nlon /= ival1(1)) THEN
       STOP 'Wrong number of longitude lines in netCDF file grid'
    ELSEIF (attnam == 'nlat'.and. nlat /= ival1(1)) THEN
       STOP 'Wrong number of latitude lines in netCDF file grid'
    ELSEIF (attnam == 'channels') THEN
      DO i=1,nselect
        DO k=1,attlen
           IF (isel_chan(i) == ival1(k)) ind_chan(i) = k
        ENDDO
      ENDDO
      IF (MINVAL(ind_chan(1:nselect)) < 0) THEN
         PRINT *, 'Channels In netCDF : ',ival1(1:attlen)
         PRINT *, 'Channels required  : ',isel_chan(1:nselect)
         STOP 'I stop'
      ENDIF
    ELSEIF (attnam == 'flag_types') THEN
      DO i=1,nflag
        DO k=1,attlen
           IF (isel_flag(i) == ival1(k)) ind_flag(i) = k
        ENDDO
      ENDDO
      IF (MINVAL(ind_flag(1:nflag)) < 0) THEN
         PRINT *, 'Flags In netCDF : ',ival1(1:attlen)
         PRINT *, 'Flags required  : ',isel_flag(1:nflag)
         STOP 'I stop'
      ENDIF
    ELSEIF (attnam == 'flag_types_info') THEN
       IF (attlen > 250) STOP "increase length of cflag_all string"
       cflag_all=text1(1:attlen)
    ELSEIF (attnam == 'title') THEN
      WRITE(ctitle,'(a)') text1(1:attlen) 
    ELSEIF (attnam == 'date_start') THEN
      WRITE(cdate_start,'(i10)') ival1(1)
    ELSEIF (attnam == 'date_end') THEN
      WRITE(cdate_end,'(i10)') ival1(1)
    ELSEIF (attnam == 'hour_of_day') THEN
!     WRITE(chour,'(i2.2,1x,a3)') ihour,'UTC'  ! use here chour just for file check
!     IF (l_hourly .and. text1(1:attlen) /= TRIM(chour)) ierr=1
!     IF (.not.l_hourly .and. text1(1:attlen) /= 'all')  ierr=1
!     IF (ierr == 1) THEN
!        PRINT *,'Hour in netCDF file is not requested hour !'
!        PRINT *,'In netCDF : ',text1(1:attlen), '  here: ', TRIM(chour)
!        STOP 'I stop'
!     ENDIF
      WRITE(chour,'(a6)') text1(1:attlen)   ! fill chour for output
    ENDIF
  ENDDO

!-------------------------------------------------------------------------------
! Section 1a: get info on applied flags
!-------------------------------------------------------------------------------
  DO iflag=1,nflag
    IF (isel_flag(iflag) == 1) cflag(iflag)='('//'All'//')'
    IF (isel_flag(iflag) == 2) cflag(iflag)='('//'Active'//')'
    IF (isel_flag(iflag) == 3) cflag(iflag)='('//'Used'//')'
    IF (isel_flag(iflag) == 4) cflag(iflag)='('//'Varqc Rej.'//')'
    IF (isel_flag(iflag) == 5) cflag(iflag)='('//'Blacklisted'//')'
    IF (isel_flag(iflag) == 6) cflag(iflag)='('//'FG Rej.'//')'
    IF (isel_flag(iflag) == 7) cflag(iflag)='('//'Not Active'//')'
    IF (isel_flag(iflag) == 8) cflag(iflag)='('//'Failed'//')'
    IF (isel_flag(iflag) >= 11 .AND. isel_flag(iflag) <= 15) THEN
! convert maxflag to string for string concatenation below (//)
      WRITE(cdummy,'(i2)') maxflag+1
      WRITE (ctem,'(A,i2,A)') ', ',isel_flag(iflag),'='
      istart=INDEX(cflag_all,TRIM(ctem))+5
      if ( istart == 5 ) then
         WRITE (ctem,'(A,i2,A)') ',',isel_flag(iflag),'='
         istart=INDEX(cflag_all,TRIM(ctem))+4
         WRITE(ctem,'(A,i2,A)') ',',isel_flag+1,'='
         iend=INDEX(cflag_all//','//TRIM(cdummy)//'=',TRIM(ctem))-1
      else
         WRITE(ctem,'(A,i2,A)') ', ',isel_flag+1,'='
         iend=INDEX(cflag_all//', '//TRIM(cdummy)//'=',TRIM(ctem))-1
      endif
      cflag(iflag)='('//cflag_all(istart:iend)//')'
    ENDIF
  ENDDO

!-------------------------------------------------------------------------------
! Section 2: Get variable names, set pointers to the fields
!            Check variable types and dimensions
!-------------------------------------------------------------------------------
  PRINT *
  PRINT *,'Read variables names, check and select the fields'

! set dimension sizes, used then for cheking that all fields have the
! same dimensions
  varsize_lon=-1
  varsize_lat=-1
  varsize_chan=-1
  varsize_flag=-1

  varid_loop: DO i=1,nvars

    varid=i
    iret=nf_inq_var(ncid,varid,varnam,vartyp,nvdims,vdims,nvatts)
    IF(iret /= nf_noerr) CALL check_err(iret)

! read in top and bottom of pressure layers
    IF(varnam == 'nchan') THEN
      IF (nvdims /= 1 ) STOP 'Wrong number of dimension of hist level arrays'
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varsize_lev=dimsiz
      varid_lev = varid
      nvatts_l=nvatts
      DO jj=1,nvatts_l
        iret=nf_inq_attname(ncid,varid_lev,jj,attnam)       ! Get attribute names.
        iret=nf_inq_atttype(ncid,varid_lev,attnam,attype)  ! Get attribute types
        iret=nf_inq_attlen(ncid,varid_lev,attnam,attlen)   ! Get attribute lengths
        print*,'attnam ',attnam
        ival1 = iundef
        rval1 = rundef
        IF (attype.eq.2) THEN                                 ! charater attr. type
          allocate(text(attlen))
          iret=nf_get_att_text(ncid,varid_lev,attnam,text)
          PRINT *,attnam,(text(k),k=1,attlen)
          DO k=1,attlen
            text1(k:k)=text(k)
          ENDDO
          deallocate(text)
        ELSEIF(attype.eq.4) THEN                              ! any numerical attr.
          allocate(ival(attlen))
          iret=nf_get_att_int(ncid,varid_lev,attnam,ival)
          PRINT *,attnam,(ival(k),k=1,attlen)
          IF (attlen > maxchan+maxflag ) STOP 'problem ival1: attlen larger nchan'
          ival1(1:attlen)=ival(1:attlen)
          deallocate(ival)
        ELSE                                                  ! any numerical attr.
          allocate(rval(attlen))
          iret=nf_get_att_real(ncid,varid_lev,attnam,rval)
          PRINT *,attnam,(rval(k),k=1,attlen)
          rval1=rval(1)
          rval2(1:attlen)=rval(1:attlen)
          deallocate(rval)
        ENDIF
        IF (attnam == 'level_top') THEN
          ierr=0
          DO ii=1,nselect
            DO k=1,attlen
               IF (isel_chan(ii) == k) pres_t(ii) = rval2(k)
            ENDDO
          ENDDO
        ELSEIF (attnam == 'level_bot') THEN
          ierr=0
          DO ii=1,nselect
            DO k=1,attlen
               IF (isel_chan(ii) == k) THEN 
                   pres_b(ii) = rval2(k)
               ENDIF
            ENDDO
          ENDDO
        ENDIF
      ENDDO
    ENDIF

! get pointers and dimensions of the variables/field arrays
    IF(varnam /= 'lon' .and. varnam /= 'lat' .and. varnam /= 'nchan' &
       .and. varnam /= 'flag' .and. varnam /= 'date' .and. varnam /= 'num_tot' ) THEN
      IF (nvdims /= 4 ) STOP 'Wrong number of dimension of geo arrays (1)'
      DO j=1,nvdims
         iret=nf_inq_dim(ncid,vdims(j),dimnam,dimsiz)
         IF (dimnam == 'lon' .and. j== 4) varsize_lon=dimsiz
         IF (dimnam == 'lat' .and. j== 3) varsize_lat=dimsiz
	 IF (dimnam == 'flag'.and. j== 2)   varsize_flag=dimsiz
         IF (dimnam == 'nchan' .and. j== 1) varsize_chan=dimsiz
      ENDDO
! check that lat/lon dimensions of the different fields are as here
      IF (varsize_lon /= nlon .or. varsize_lat /= nlat) &
          STOP 'Error in dimension of geo array '
! get missing data value
      IF(varnam == 'number' ) THEN
         iret=nf_get_att_real(ncid,varid,'missing_value',miss_nc)
         PRINT *,'Missing data value from field : ',varnam,miss_nc
      ENDIF

! assign pointers for requested fields
      DO jf=1,nfields
         IF (cfieldname(jf) == varnam) THEN
            varid_field(jf)=varid
            iret=nf_get_att_text(ncid,varid,'long_name',cfieldname(jf))
         ENDIF
      ENDDO
    ENDIF

  ENDDO varid_loop

  IF (MINVAL(varid_field) < 0) THEN
     PRINT *, 'Not all fields found in netCDF file, please check !'
     PRINT *, 'fields required  : ',isel_chan(1:nselect),isel_flag(1:nflag),cfieldname(1:nfields)
     STOP 'I stop'
  ENDIF

  default=miss_nc

!-------------------------------------------------------------------------------
! Section 3: Read fields 
!            (channel per channel all fields, currently whole grid, could be
!             further cut down to reading selected area only)
!-------------------------------------------------------------------------------
  PRINT *

  ALLOCATE ( data(nlat,nlon) )

  DO ichan=1,nselect
  
     DO iflag=1,nflag
     
        PRINT *,'   selected channel indices:',ichan,isel_chan(ichan),ind_chan(ichan)
	PRINT *,'   selected flag indices:',iflag,isel_flag(iflag),ind_flag(iflag)

        start(1)=ind_flag(iflag)
        start(2)=ind_chan(ichan)
        start(3)=1
        start(4)=1
        count(1)=1
        count(2)=1
        count(3)=nlat
        count(4)=nlon
        
! read all channels of requested field and select then channels required
        DO jf=1,nfields
           PRINT *,'Read field: ',TRIM(cfieldname(jf)),varid_field(jf)
           iret=nf_get_vara_real(ncid, varid_field(jf), start, count, data)
           call check_err(iret)
           
	   IF (cfieldname_in(jf) == 'number') THEN
             factor = fac(1)
           ELSEIF (cfieldname_in(jf) == 'obs') THEN
             factor = fac(2)
           ELSEIF (cfieldname_in(jf) == 'fg_dep') THEN
             factor = fac(3)
           ELSEIF (cfieldname_in(jf) == 'an_dep') THEN
             factor = fac(4)
           ELSEIF (cfieldname_in(jf) == 'bcor') THEN
             factor = fac(5)
           ELSEIF (cfieldname_in(jf) == 'obs_stdv') THEN
             factor = fac(6)
           ELSEIF (cfieldname_in(jf) == 'fg_stdv') THEN
             factor = fac(7)
           ELSEIF (cfieldname_in(jf) == 'an_stdv') THEN
             factor = fac(8)
           ELSEIF (cfieldname_in(jf) == 'bcor_stdv') THEN
             factor = fac(9)
           ENDIF
           
           DO i=1,nlat
             array(1:nlon,i,ichan,iflag,jf) = data(i,1:nlon)
           ENDDO
! check arrays
!           mask_latlon=.true.
!           WHERE (data(:,:) == miss_nc) mask_latlon=.false.
!           zmin=MINVAL(data(:,:),MASK=mask_latlon)
!           zmax=MAXVAL(data(:,:),MASK=mask_latlon)
!           PRINT *,'   min/max of field: ',zmin,zmax

           mask_lonlat=mask_lonlat1
           WHERE (array(:,:,ichan,iflag,jf) == miss_nc) mask_lonlat=.false.
           WHERE (array(:,:,ichan,iflag,jf) /= miss_nc) array(:,:,ichan,iflag,jf) = array(:,:,ichan,iflag,jf) * factor

           zmin=MINVAL(array(:,:,ichan,iflag,jf),MASK=mask_lonlat)
           zmax=MAXVAL(array(:,:,ichan,iflag,jf),MASK=mask_lonlat)
           PRINT *,'   min/max of fac*field: ',zmin,zmax
           PRINT *,'   sum ',SUM(array(:,:,ichan,iflag,jf),MASK=mask_lonlat)
        ENDDO

     ENDDO
     
  ENDDO

  DEALLOCATE ( data )
  iret = nf_close(ncid)

  END SUBROUTINE in_geo_nc

!---------------------------------------------------------------------------------
  SUBROUTINE MAGPLT(mode,array,zmin,zmax,zmean                  ,&
                 cmin,cint,dotsize,defo                    ,&
                 plot_land,anwlon,aselon,anwlat,aselat     ,& 
                 projection,hemisphere                     ,&   
                 ctitle1,ctitle2,ctitle3,ctext,cfield_name)
!---------------------------------------------------------------------------------
    IMPLICIT NONE

! 1. in/output variables
!----------------------------------
    REAL        , INTENT(IN) ::  &
      array(nlon,nlat)          ,&!
      defo                      ,&! missing data
      cmin,cint                 ,&! 
      dotsize                  
    REAL::anwlon,aselon,anwlat,aselat ! section to plot

    LOGICAL,      INTENT(IN) :: plot_land  

    CHARACTER (LEN=240), INTENT(IN) :: &
     cfield_name

    CHARACTER(LEN=*),INTENT(IN) :: ctitle1,ctitle2,ctitle3,ctext,projection,hemisphere 

    CHARACTER (LEN=240), INTENT(IN):: mode

! 2. specifications for plot layout
!-----------------------------------
    INTEGER, PARAMETER :: nplotx = 1        ! Number of plots in the x direction
    INTEGER, PARAMETER :: nploty = 1        ! Number of plots in the y direction
    INTEGER, SAVE      :: nplot=0
! page size and offset
    REAL, PARAMETER :: px = 29.7
    REAL, PARAMETER :: py = 21.0
!   REAL, PARAMETER :: px = 21.0
!   REAL, PARAMETER :: py = 29.7
    REAL, PARAMETER :: xoffy = 0.0          ! Offset of each plot
    REAL, PARAMETER :: yoffx = 0.0
    REAL            :: lalo_inc=30.  ! increment for latlon grid overlay
    REAL :: psubx, psuby, xpos, ypos
    INTEGER         :: IMAR(22)
    REAL         :: HMAR(22)

    LOGICAL              :: LAutoScale_Soft
    LOGICAL              :: LOUT   ! Treat cases where almost values are outside the pre-defined scale range
    REAL                 :: ZMIN1, ZMAX1, ZCINT
    INTEGER              :: IK

! 4. others
!------------
    INTEGER :: plt, i,j,num_valid
    REAL    :: zmin,zmax,zmean,data(nlon,nlat),dummy
    LOGICAL :: mask(nlon,nlat)

    DATA IMAR/22*15/
    DATA HMAR/22*0.1/
  
!-----------------------------------------------------------------------

    IF (cint < 0.) THEN
       PRINT *,'field not plotted cint < 0.  , cint=',cint
       RETURN
    ENDIF
    nplot=nplot+1
    PRINT *,'MAGPLT call ',nplot
    PRINT *,'MAGPLT field ctitle1   : ',TRIM(ctitle1)
    PRINT *,'MAGPLT field ctitle2   : ',TRIM(ctitle2)
    PRINT *,'MAGPLT field ctitle3   : ',TRIM(ctitle3)
    PRINT *,'MAGPLT field ctext     : ',TRIM(ctext)
    PRINT *,'MAGPLT contour int/min : ',cint, cmin

! get minmax and mean of field (straight mean of the plot-array, not used currently)
   mask=.true.
   WHERE (array == defo) mask=.false.
   zmin=MINVAL(array,MASK=mask)
   zmax=MAXVAL(array,MASK=mask)
   data=1.
   zmean=SUM(array,MASK=mask)
   num_valid=SUM(data,MASK=mask)
   zmean=zmean/num_valid

    ZMAX1=CEILING(ZMAX)
    ZMIN1=FLOOR(ZMIN)
    PRINT *,'MAGPLT min/max/mean of field: ',zmin,zmax,zmean

    LAutoScale_Soft=.true.       ! Soft autoscaling (Not Fully dynamic)

    if ( TRIM(mode) == 'gpsro' ) LAutoScale_Soft=.false.

! setup plotting area for POLAR_STEREOGRAPHIC plot
    IF(projection=='POLAR_STEREOGRAPHIC')THEN
       IF(hemisphere=='NORTH')aselat=anwlat
       IF(hemisphere=='SOUTH')THEN
          anwlat=aselat
!          dummy=anwlon
!          anwlon=aselon
!          aselon=dummy
       ENDIF

    ENDIF

!Initialise the MAGICS plot package
!-----------------------------------

    IF (nplot == 1) THEN
      CALL PSETC('ps_device','ps_vax_c')                   !!! POSTSCRIPT
      CALL PSETR('SUPER_PAGE_X_LENGTH',px)
      CALL PSETR('SUPER_PAGE_Y_LENGTH',py)

      CALL PSETC('PAGE_ID_LINE','OFF')
      CALL PSETC('PAGE_FRAME','OFF')
      CALL PSETC('PAGE_FRAME_COLOUR','BLACK')
!     CALL PSETR('PAGE_X_LENGTH',px/nplotx)
!ck   CALL PSETR('PAGE_Y_LENGTH',py/nploty)
!ck   CALL PSETR('PAGE_Y_LENGTH',(py-2.)/nploty)
      CALL PSETR('PAGE_X_POSITION',0.0)
!     CALL PSETR('PAGE_Y_POSITION',py/nploty)
!ck   CALL PSETR('PAGE_Y_POSITION',1.0)

      CALL PSETC('SUBPAGE_FRAME','ON')
      CALL PSETC('SUBPAGE_FRAME_COLOUR','TAN')
      CALL PSETC('SUBPAGE_MAP_PROJECTION',TRIM(projection))
      CALL PSETC('SUBPAGE_MAP_HEMISPHERE',TRIM(hemisphere))
      CALL PSETR('SUBPAGE_Y_LENGTH',16.5)
!ck   CALL PSETR('SUBPAGE_X_LENGTH',23.)

      IF (ABS(anwlat-aselat) <= 150.) THEN
        CALL PSETR('PAGE_Y_LENGTH',py/nploty)
      ELSE
        CALL PSETR('PAGE_Y_LENGTH',(py-2.)/nploty)
        CALL PSETC('LEGEND_DISPLAY_TYPE','CONTINUOUS')
        CALL PSETR('PAGE_Y_POSITION',1.0)
        CALL PSETR('SUBPAGE_X_LENGTH',23.)
      ENDIF

      CALL PSETC('LEGEND','ON')
      CALL PSETC('LEGEND_TEXT_FORMAT','(F6.1)')
      CALL PSETI('LEGEND_COLUMN_COUNT',10)
      CALL PSETR('LEGEND_TEXT_MAXIMUM_HEIGHT',0.25)
      CALL PSETC('LEGEND_TEXT_QUALITY','HIGH')
      CALL PSETR('LEGEND_BOX_Y_LENGTH',4.5)
!     CALL PSETR('LEGEND_BOX_X_LENGTH',18.0)

   ENDIF

! select geographical area to plot
!----------------------------------
PRINT *,'geo_plot : plot section lon/lat:',anwlon,aselon,aselat,anwlat
      CALL PSETC('INPUT_FIELD_ORGANIZATION','GAUSSIAN')                !  PS
      CALL PSETR('SUBPAGE_LOWER_LEFT_LATITUDE',aselat)                 !  PS1
      CALL PSETR('SUBPAGE_LOWER_LEFT_LONGITUDE',anwlon)                !  PS2
      CALL PSETR('SUBPAGE_UPPER_RIGHT_LATITUDE',anwlat)
      CALL PSETR('SUBPAGE_UPPER_RIGHT_LONGITUDE',aselon)
  
! Define the projection, grid and get topography if requested
!--------------------------------------------------
      CALL PSETC('MAP_GRID','ON')
      CALL PSETC('MAP_GRID_COLOUR','BLACK')
      IF ((anwlat-aselat) < 200. ) lalo_inc=30.
      IF ((anwlat-aselat) < 150. ) lalo_inc=15.
      CALL PSETR('MAP_GRID_LATITUDE_INCREMENT',lalo_inc)
      CALL PSETR('MAP_GRID_LONGITUDE_INCREMENT',lalo_inc)
      CALL PSETC('MAP_GRID_LINE_STYLE','SOLID')
      CALL PSETI('MAP_GRID_THICKNESS',1)
      CALL PSETR('MAP_GRID_LONGITUDE_REFERENCE',-180.0)

      CALL PSETC('MAP_LABEL_QUALITY','MEDIUM')
      CALL PSETR('MAP_LABEL_HEIGHT',0.4)

      CALL PSETC('MAP_COASTLINE','ON')
      CALL PSETC('MAP_COASTLINE_RESOLUTION','MEDIUM')
      CALL PSETC('MAP_COASTLINE_STYLE','SOLID')
      CALL PSETC('MAP_COASTLINE_COLOUR','BLACK')
      CALL PSETI('MAP_COASTLINE_THICKNESS',4)
      CALL PSETC('MAP_COASTLINE_LAND_SHADE','ON')
      CALL PSETC('MAP_COASTLINE_LAND_SHADE_COLOUR','BEIGE') 
  
!     Read and decode topography if necessary
!     IF (nplot == 1 .and. .not.plot_land ) THEN
!        CALL PSETC('GRIB_INPUT_TYPE','FILE')
!        CALL PSETI('GRIB_INPUT_FILE_UNIT',11)
!        CALL PSET1R('GRIB_OUTPUT_FIELD',xlsm,54000)
!        CALL PSETI('GRIB_FIELD_POSITION',1)
!        CALL PGRIB
!     ENDIF

      CALL PSETC('CONTOUR','OFF')
      CALL PSETC('CONTOUR_LEVEL_SELECTION_TYPE','LEVEL_LIST')
      CALL PSETC('CONTOUR_HILO','OFF')
      CALL PSETC('CONTOUR_SHADE','ON')
      
!!!    UNCOMMENT TO PRODUCE MAKER PLOTS (> FILESIZE!)    !!!
!       CALL PSETC('CONTOUR_SHADE_TECHNIQUE','MARKER')
!       CALL PSETR('SYMBOL_HEIGHT',dotsize)
!       CALL PSET1I('CONTOUR_SHADE_MARKER_TABLE',IMAR,30)

      

      IF ( TRIM(mode) == 'gpsro' ) THEN 
        CALL PSETC('CONTOUR_SHADE_TECHNIQUE','MARKER')
        CALL PSETC('CONTOUR_LABEL_QUALITY','HIGH')
        CALL PSET1C('CONTOUR_SHADE_COLOUR_TABLE',colours1,22)
        CALL PSET1R('CONTOUR_SHADE_HEIGHT_TABLE',HMAR,22)
        CALL PSET1I('CONTOUR_SHADE_MARKER_TABLE',IMAR,22)
      ELSE
!!!   CELL SHADING (SHOULD MATCH THE SAME RESOL. AS FOR MARKER SHADING) !!!
        CALL PSETC('CONTOUR_SHADE_TECHNIQUE','CELL_SHADING')
        CALL PSETC('CONTOUR_SHADE_CELL_METHOD','NEAREST')
        CALL PSETR('CONTOUR_SHADE_CELL_RESOLUTION',15.)
        CALL PSETC('CONTOUR_SHADE_METHOD','DOT')
        CALL PSETR('CONTOUR_SHADE_DOT_SIZE',0.5)
      ENDIF

      CALL PSETC('CONTOUR_LABEL_QUALITY','HIGH')
      CALL PSETR('CONTOUR_LABEL_HEIGHT',0.15)

!     CALL PSETC('INPUT_FIELD_ORGANIZATION','GAUSSIAN')
      CALL PSETC('INPUT_FIELD_ORGANIZATION','REGULAR')
      CALL PSETR('INPUT_FIELD_INITIAL_LONGITUDE',0.0)
      CALL PSETR('INPUT_FIELD_INITIAL_LATITUDE',rnorth)
      CALL PSETR('INPUT_FIELD_LONGITUDE_STEP',dlon)
      CALL PSETR('INPUT_FIELD_LATITUDE_STEP',dlat)
  
! Create the title text lines
!-----------------------------
      CALL PSETR('TEXT_REFERENCE_CHARACTER_HEIGHT',2.0)
      CALL PSETR('TEXT_REAL_1',zmin)
      CALL PSETR('TEXT_REAL_2',zmax)
      CALL PSETR('TEXT_REAL_3',zmean)
      CALL PSETC('TEXT_CHARACTER_1',TRIM(ctitle1))
      CALL PSETC('TEXT_CHARACTER_2',TRIM(ctitle2))
      CALL PSETC('TEXT_CHARACTER_3',TRIM(ctitle3))
      CALL PSETC('TEXT_CHARACTER_4',TRIM(ctext))
  
      CALL PSETI('TEXT_LINE_COUNT',5)
      CALL PSETC('TEXT_LINE_1','<@TEXT_CHARACTER_1@')
      CALL PSETC('TEXT_LINE_2','<@TEXT_CHARACTER_2@')
      CALL PSETC('TEXT_LINE_3','<@TEXT_CHARACTER_3@')
      CALL PSETC('TEXT_LINE_4','<@TEXT_CHARACTER_4@')
      IF (zmean /= defo ) THEN
         CALL PSETC('TEXT_LINE_5', '<M>in:   @TEXT_REAL_1@ '//&
                                '         '              //&
                                '<M>ax:   @TEXT_REAL_2@ '//&
                                '         '              //&
                                '<M>ean:   @TEXT_REAL_3@')
      ELSE
         CALL PSETC('TEXT_LINE_5', '<M>in:   @TEXT_REAL_1@ '//&
                                '         '              //&
                                '<M>ax:   @TEXT_REAL_2@ ')
      ENDIF
      CALL PTEXT

! Plotting of data.
!-----------------------------
!     IF (.not.plot_land ) THEN
!       WHERE ( xlsm > 0 )
!         array = 999.0
!       ENDWHERE
!     ENDIF
!     CALL PSETR('INPUT_FIELD_SUPPRESS_ABOVE',900.0)
      CALL PSET2R('INPUT_FIELD',ARRAY,nlon,nlat)
  
! set contour intervals
! check if field with +/- values
      IF (cmin == -99.) THEN
        IF (LAutoScale_Soft) THEN
           DO level=1,28
              levels(level)=(-cint*10.)+((level-1)*cint)
           ENDDO
           IF (levels(28) .lt. ZMAX1)  THEN
              LOUT=.false.
              if (zmean .gt. levels(20)) LOUT=.TRUE.
              if ( .NOT.LOUT ) THEN
                 ZCINT=MAX((ZMAX1-levels(28))/3., cint)  ! The upper scale range is modified to
                 if (abs(ZCINT) .gt. 1.E+5) ZCINT=cint   ! show unusual high values
                 if (ZCINT .gt. 1.) ZCINT=CEILING(ZCINT)
                 levels(26)=levels(26)+ZCINT
                 levels(27)=levels(26)+ZCINT
                 levels(28)=ZMAX1+cint
              ELSE
                 ZCINT=ABS(ZMAX1-ZMIN1)/28.              ! New scale range if almost values are
                 IK=CEILING(ZCINT/CINT)                  ! outside the pre-defined scale range
                 ZCINT=IK*CINT
                 DO level=1,28
                     levels(level)=(-zcint*10.)+((level-1)*zcint)
                 ENDDO
              ENDIF
           ENDIF
           IF ( cfield_name .ne. 'number' ) THEN
              IF ( levels(1) .gt. zmin1 ) THEN
                  LOUT=.false.
                  if (zmean .lt. levels(4)) LOUT=.TRUE.
                  if (.NOT.LOUT) THEN
                     ZCINT=MAX((levels(1)-ZMIN1)/3., cint)
                     if (abs(ZCINT) .gt. 1.E+5) ZCINT=cint
                     if (ZCINT .gt. 1.) ZCINT=CEILING(ZCINT)
                     levels(3)=levels(3)-ZCINT
                     levels(2)=levels(3)-ZCINT
                     levels(1)=ZMIN1-cint
                  else
                     ZCINT=ABS(ZMAX1-ZMIN1)/28.              ! New scale range if almost values are
                     IK=CEILING(ZCINT/CINT)                  ! outside the pre-defined scale range
                     ZCINT=IK*CINT
                     DO level=1,28
                        levels(level)=(-zcint*10.)+((level-1)*zcint)
                     ENDDO
                  endif
              ENDIF
           ELSE
              levels(1)=1
           ENDIF
           CALL PSET1R('CONTOUR_LEVEL_LIST', levels, 28)
           CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD', 'LIST')
           CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST',colours_n3,27)
           CALL PSETC ('LEGEND_DISPLAY_TYPE','CONTINUOUS')
	       CALL PCONT
        ELSE
           levels(1)=-3
           DO level=2,22
            levels(level)=(-cint*10.0)+((level-2)*cint)
           ENDDO
           levels(23)=3

           CALL PSET1R('CONTOUR_LEVEL_LIST', levels, 23)
           CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD', 'LIST')
           CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST', colours1, 22)
           CALL PCONT
        ENDIF
      ELSE
        IF (LAutoScale_Soft) THEN
           DO level=1,28
               levels(level)=cmin+cint*(level-1)
           ENDDO
           IF (levels(28) .lt. ZMAX1)  THEN
              LOUT=.false.
              if (zmean .gt. levels(20)) LOUT=.TRUE.
              if ( .NOT.LOUT ) THEN
                 ZCINT=MAX((ZMAX1-levels(28))/3., cint)  ! The upper scale range is modified to
                 if (abs(ZCINT) .gt. 1.E+5) ZCINT=cint   ! show unusual high values
                 if (ZCINT .gt. 1.) ZCINT=CEILING(ZCINT)
                 levels(26)=levels(26)+ZCINT
                 levels(27)=levels(26)+ZCINT
                 levels(28)=ZMAX1+cint
              ELSE
                 ZCINT=ABS(ZMAX1-ZMIN1)/28.              ! New scale range if almost values are
                 IK=CEILING(ZCINT/CINT)                  ! outside the pre-defined scale range
                 ZCINT=IK*CINT
                 DO level=1,28
                    levels(level)=cmin+zcint*(level-1)
                 ENDDO
              ENDIF
           ENDIF
           IF ( cfield_name .ne. 'number' ) THEN
              IF ( levels(1) .gt. zmin1 ) THEN
                  LOUT=.false.
                  if (zmean .lt. levels(4)) LOUT=.TRUE.
                  IF (.NOT.LOUT) THEN
                     ZCINT=MAX((levels(1)-ZMIN1)/3., cint)  ! The lower scale range is modified to
                     if (abs(ZCINT) .gt. 1.E+5) ZCINT=cint  ! show unusual low values
                     if (ZCINT .gt. 1.) ZCINT=CEILING(ZCINT)
                     levels(3)=levels(3)-ZCINT
                     levels(2)=levels(3)-ZCINT
                     levels(1)=ZMIN1-cint
                  ELSE
                     ZCINT=ABS(ZMAX1-ZMIN1)/28.              ! New scale range if almost values are
                     IK=CEILING(ZCINT/CINT)                  ! outside the pre-defined scale range
                     ZCINT=IK*CINT
                     DO level=1,28
                        levels(level)=cmin+zcint*(level-1)
                     ENDDO
                  ENDIF
              ENDIF
           ELSE
              levels(1)=1
           ENDIF
           CALL PSET1R('CONTOUR_LEVEL_LIST', levels, 28)
           CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST', colours_n3, 27)
           CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD', 'LIST')
           CALL PSETC ('LEGEND_DISPLAY_TYPE','CONTINUOUS')
           CALL PCONT
        ELSE
           DO level=1,21
              levels(level)=cmin+cint*(level-1)
           ENDDO
           levels(22)=1000.
           CALL PSET1R('CONTOUR_LEVEL_LIST', levels, 22)
           CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD', 'LIST')
           CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST', colours2, 21)
           CALL PCONT
        ENDIF
      ENDIF

! plot coastline
      if(.not. plot_land) CALL PCOAST
      CALL PSETC('MAP_COASTLINE_LAND_SHADE','OFF')
      CALL PCOAST

! set new page
      CALL PNEW('PAGE')

  END SUBROUTINE MAGPLT

!---------------------------------------------------------------------------- ---
  SUBROUTINE check_err(iret)
    INTEGER iret
    INCLUDE 'netcdf.inc'
    IF (iret /= NF_NOERR) THEN
      print *, nf_strerror(iret)
      STOP
    ENDIF
  RETURN
  END SUBROUTINE check_err

!---------------------------------------------------------------------------- ---

END PROGRAM sat_geo_plot
