PROGRAM sat_hov_plot

!-------------------------------------------------------------------------------
!
! Description:
!   Program to plot fields from netCDF hovmoeller file
!
!   - reads netCDF file
!   - plots selected fields
!
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20010120   Antje Dethof 
!            20010703   Niels Bormann: Simplified: Got rid of nchan and call
!                         to subroutine  init_files_sat_info
!            20020330   Christina Koepken: adaption for noaa, dmsp
!            20020409   Antje Dethof: Introduce flexible time interval. netcdf data
!                                                       do not have to be there at every time step 
!            20020831   Antje Dethof: Changes in subroutine in_hov_nc, so that
!                                     only requested fields and channels are read 
!                                     (not whole arrays).
!            20021031   Antje Dethof: Include modes temp and pwc.
!            20030205   Pauline Butterworth: include mode dmsp.
!            20030429   Jonathan Smith :  use of mod_sat_common added 
!            20030624   Jonathan Smith :  AIRS added 
!            20030701   Jonathan Smith :  autorange for plot scale added
!            20040319   Gerald v/d Grijn: METEOSAT-8 added
!            20040729   Antje Dethof: added new mode o3knmi
!            200502     Added extra dimension (usage flag)
!            200504     Gerald van der Grijn: Added TCWV and DMSPRAINY
!            20050323   Matt Szyndel: added MTSAT
!            20060926   Rossana Dragani: added new mode o3msg
!            20071114   Niels Bormann: added PACRARS, DBAMV
!            20080429   Mohamed DAHOUI: added TCWV and RAINY data from AMSRE, TMI and SSMIS
!            20080704   Mohamed DAHOUI: added MERIS TCWV
!            20090511   Mohamed DAHOUI: added scatterometer data
!            20090518   Mohamed DAHOUI: added windsat data
!            20090708   Mohamed DAHOUI: added soil moisture data
!===============================================================================
!
! Declarations:
!===============================================================================

! Module used:    
!-------------------------------------------------------------------------------

USE  mod_sat_common
USE  mod_sat_plot                           ! for autoranging plots 

! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  IMPLICIT NONE

! 1. Variables for grid specification
!-------------------------------------------------------------------------------
  INTEGER, PARAMETER  :: iundef=-9999
  REAL, PARAMETER     :: rundef=-9999.


  INTEGER, PARAMETER  :: &
    maxfields=13 ,&!
    maxlev=20      ! maximum number of contour levels 

! 2. Namelist variables 
!-------------------------------------------------------------------------------
  INTEGER :: &
    nlat_h               ,&! number of latitudes in hovmoeller file
    nfields              ,&! number of fields to plot
    nflag                ,&! number of flags to plot
    isel_flag(maxflag)=0 ,&! list of flags to plot
    ncontours            ,&! number of contour levels to plot if l_contour_list=true
    nselect              ,&! number of channels/levels to treat
    isel_chan(maxchan)=0 ,&! list of channels/levels to treat
    date_start           ,&! first date to plot
    date_end             ,&! last date to plot
    delt                   ! time increment in hours

  INTEGER, ALLOCATABLE  :: nlat_area_start(:), nlat_area_end(:)

  CHARACTER (LEN=240):: &
    class        ,&! experiment class (e4,od,rd)
    file_nc1=""  ,&! fb input file or ECMA file
    file_nc2=""  ,&! fb input file or ECMA file
    cfieldname(maxfields)=" "  ,&! selected fields
    cfieldname_in(maxfields)=" "  ,&! selected fields / input
    cfieldname_stdv(maxfields)=" "  ,&! selected fields
    cfieldname_cor(maxfields)=" "   ,&! selected fields
    cfieldname_num(maxfields)=" "   ,&! selected fields
    cfieldname_mean(maxfields)=" "    ! selected fields

  CHARACTER (LEN=20):: ctem,mode
  CHARACTER (LEN=2):: clev  
  CHARACTER (LEN=7):: ctop,cbot
  CHARACTER (LEN=19):: cstart, cend
  CHARACTER (LEN=40):: cflag(maxflag)=" "

  LOGICAL ::&
    l_hov_lat=.false. ,&! l_hov_lat=true to plot latitude-time hovmoeller plot 
                        ! of zonal means 
                        ! l_hov_lat=false to plot level-time hovmoeller plot 
                        ! of global means
    l_contour_list=.false. ! =false: interval used for plotting
                           ! = true: level list used for plotting

    
! 3. Data variables
!-------------------------------------------------------------------------------
  INTEGER  :: &
    satellite,sensor       ,&! 
    ind_chan(maxchan)      ,&! array positions of found channels
    ind_flag(maxflag)      ,&! array positions of found flags
    yy1,mm1,dd1,hh1        ,&! start date
    yy2,mm2,dd2,hh2        ,&! end date
    dtime,ndates,i,j,ierr

  INTEGER, ALLOCATABLE :: &
    nsum(:,:)             ,&
    array_numtot(:,:)     ! array for global means (channels,time)

  REAL, ALLOCATABLE ::  &    
    array(:,:,:,:,:)    ,&! all data fields as (lat,channel,flag,time,field)
    array2(:,:,:,:,:)   ,&! all data fields as (lat,channel,flag,time,field)
    array3(:,:,:,:,:)   ,&! all data fields as (lat,channel,flag,time,field)
    array_glob(:,:)     ,&! array for global means (channels,time)
    array_glob2(:,:)    ,&! array for global means (channels,time)
    array_glob_mean(:,:),&! array for global means (channels,time)
    array_meantot(:,:)    ! array for global means (channels,time)

  REAL, ALLOCATABLE :: &
    array_area(:,:,:)   ,&   ! array for latitude bands means (band, channels,time)
    array_area2(:,:,:)  ,&   ! array for latitude bands means (band, channels,time)
    array_area_mean(:,:,:) ,&! array for latitude bands means (band, channels,time)
    array_area_meantot(:,:,:)! array for latitude bands means (band, channels,time)

  INTEGER, ALLOCATABLE :: &
    array_area_numtot(:,:,:) ! array for latitude bands means (band, channels,time)


  REAL :: &
    default,default2,zmin,zmax,zmean,pres_bb,pres_tt ,&
    dlat_h        !latitude resolution of hovmoeller file

  REAL, ALLOCATABLE ::  &    
    lat(:)      ,&! latitude values
    lat_plot(:) ,&! latitude values
    chan_plot(:) ,&! latitude values
    contour(:),&
    pres_t(:),pres_b(:)

  CHARACTER (LEN=100):: ctitle=" ",ctitle1=" ", ctitle2=" ", ctitle3=" ",&
                       ctitle4=" ",ctext=" ",ctext_h
  CHARACTER (LEN=6) :: cdummy
  CHARACTER (LEN=50):: cdummy2
  CHARACTER (LEN=40):: chpres=""
  CHARACTER (LEN=10):: cdate_start, cdate_end

  LOGICAL, ALLOCATABLE :: &
    mask_chan(:),     & 
    good_data(:,:)  ! for "array" of all data fields as (lat,lon,channels,field)

! 4. Variables for plotting
!-------------------------------------------------------------------------------
  INTEGER   ::  ichan,iflag,jf,iperan,iperan_stdv,iperfg,iperfg_stdv,iobs,iobs_stdv,chan_index, plot_margin,level 
  INTEGER   ::  ind_fgdep=-1,ind_andep=-1,ind_bcor=-1,ind_mean=-1,ind_stdv=-1,ind_number=-1
  INTEGER   ::  f, ii, ist, ien

  REAL      :: &
    cmin=-99.,cint=-99.         ,&!
    cmax,                   &! used to auto-calculate cint  
    cint_1(maxchan)=-99.   ,&! contour interval (for field 1 = number)
    cint_2(maxchan)=-99.   ,&! contour interval (for field 2 = obs)
    cint_3(maxchan)=-99.   ,&! contour interval (for field 3 = fg dep)
    cint_4(maxchan)=-99.   ,&! contour interval (for field 4 = fg dep in %)
    cint_5(maxchan)=-99.   ,&! contour interval (for field 5 = an dep)
    cint_6(maxchan)=-99.   ,&! contour interval (for field 6 = an dep in %)
    cint_7(maxchan)=-99.   ,&! contour interval (for field 7 = bcor)
    cint_8(maxchan)=-99    ,&! contour interval (for field 8 = stdv of obs)
    cint_9(maxchan)=-99    ,&! contour interval (for field 9 = stdv of fg dep)
    cint_10(maxchan)=-99   ,&! contour interval (for field 10 = stdv of fg dep in %)
    cint_11(maxchan)=-99   ,&! contour interval (for field 11 = stdv of an dep)
    cint_12(maxchan)=-99   ,&! contour interval (for field 12 = stdv of an dep in %)
    cint_13(maxchan)=-99   ,&! contour interval (for field 13 = stdv of bcor)

    cmin_1(maxchan)=-99.   ,&! minimum value for field 1 (=-99. if +/- plot)
    cmin_2(maxchan)=-99.   ,&! minimum value for field 2 (=-99. if +/- plot)
    cmin_3(maxchan)=-99.   ,&! minimum value for field 3 (=-99. if +/- plot)
    cmin_4(maxchan)=-99.   ,&! minimum value for field 4 (=-99. if +/- plot)
    cmin_5(maxchan)=-99.   ,&! minimum value for field 5 (=-99. if +/- plot)
    cmin_6(maxchan)=-99.   ,&! minimum value for field 6 (=-99. if +/- plot)
    cmin_7(maxchan)=-99.   ,&! minimum value for field 7 (=-99. if +/- plot)
    cmin_8(maxchan)=-99    ,&! minimum value for field 8
    cmin_9(maxchan)=-99    ,&! minimum value for field 9
    cmin_10(maxchan)=-99   ,&! minimum value for field 10
    cmin_11(maxchan)=-99   ,&! minimum value for field 11
    cmin_12(maxchan)=-99   ,&! minimum value for field 12
    cmin_13(maxchan)=-99   ,&! minimum value for field 13
    
    fac(maxfields)=1.      ,&! scaling factor for plotting
    contour_1(maxlev)=0.   ,&!countour levels for plotting (field 1)
    contour_2(maxlev)=0.   ,&!countour levels for plotting (field 2)
    contour_3(maxlev)=0.   ,&!countour levels for plotting (field 3)
    contour_4(maxlev)=0.   ,&!countour levels for plotting (field 4)
    contour_5(maxlev)=0.   ,&!countour levels for plotting (field 5)
    contour_6(maxlev)=0.   ,&!countour levels for plotting (field 6)
    contour_7(maxlev)=0.   ,&!countour levels for plotting (field 7)
    contour_8(maxlev)=0.   ,&!countour levels for plotting (field 8)
    contour_9(maxlev)=0.   ,&!countour levels for plotting (field 9)
    contour_10(maxlev)=0.  ,&!countour levels for plotting (field 10)
    contour_11(maxlev)=0.  ,&!countour levels for plotting (field 11)
    contour_12(maxlev)=0.  ,&!countour levels for plotting (field 12)
    contour_13(maxlev)=0.    !countour levels for plotting (field 13)

  CHARACTER (LEN=20):: &
    cunit=" ",cunit_h=" ",colours1(22),colours2(21), &
    colours_n1(24),colours_n2(23)

  REAL, DIMENSION(27) :: levels

  INTEGER :: narea, iarea

  CHARACTER(LEN=80), ALLOCATABLE:: ctitle_area(:)

  NAMELIST /input/mode,file_nc1,file_nc2,dlat_h
  NAMELIST /selection/nselect,isel_chan,nflag,isel_flag,nfields,cfieldname
  NAMELIST /dates/date_start,date_end,delt
  NAMELIST /plot/l_hov_lat,l_contour_list, &
           cint_1,cint_2,cint_3,cint_4,cint_5,cint_6,cint_7,cint_8,cint_9,cint_10,cint_11,cint_12,cint_13, &
           cmin_1,cmin_2,cmin_3,cmin_4,cmin_5,cmin_6,cmin_7,cmin_8,cmin_9,cmin_10,cmin_11,cmin_12,cmin_13, &
           ncontours,contour_1,contour_2,contour_3,contour_4,contour_5,contour_6,contour_7,contour_8, &
	             contour_9,contour_10,contour_11,contour_12,contour_13, &
           ctext,fac,cunit
  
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
  DATA colours_n2 /"RGB(0.,0.,0.5)","RGB(0.45,0.64,1.)","RGB(0.47,0.80,1.)","RGB(0.49,0.95,1.)",&
                 "RGB(0.51,1.,0.92)","RGB(0.54,1.,0.74)",&
		 "RGB(0.57,1.,0.58)","RGB(0.69,1.,0.59)","RGB(0.82,1.,0.61)",&
		 "RGB(0.93,1.,0.63)","RGB(  1.,0.97,0.65)","RGB(  1.,0.89,0.67)",&
                 "RGB(1.,0.82,0.57)","RGB(1.,0.75,0.47)","RGB(0.99,0.67,0.37)",&
		 "RGB(0.98,0.58,0.27)","RGB(0.98,0.47,0.17)","RGB(0.97,0.36,0.07)",&
                 "RGB(0.91,0.26,0.03)","RGB(0.81,0.19,0.03)","RGB(0.70,0.13,0.03)",&
		 "RGB(0.6,0.08,0.03)","RGB(0.184,0.,0.)"/

!-------------------------------------------------------------------------------
! Begin program sat_hov_plot
!-------------------------------------------------------------------------------
 PRINT*,'BEGIN of sat_hov_plot.f90'

!-------------------------------------------------------------------------------
! Section 1: Read namelist input parameters
!-------------------------------------------------------------------------------

  READ(*,input,END=10)
10 CONTINUE
!  WRITE(*,input)

  READ(*,selection,END=11)
11 CONTINUE
!  WRITE(*,selection)

  READ(*,dates,END=12)
12 CONTINUE
!  WRITE(*,dates)

  READ(*,plot,END=13)
13 CONTINUE
!  WRITE(*,plot)

  cfieldname_in=cfieldname

  nlat_h= 180/2.5

  iobs=0
  iobs_stdv=0
  iperfg=0
  iperfg_stdv=0
  iperan=0
  iperan_stdv=0
  DO jf=1,nfields
     IF(cfieldname(jf) == 'fg_dep_bcor') THEN
        ind_fgdep=jf
        cfieldname(jf) = 'fg_dep'     ! fetch fg_dep from file
     ELSEIF (cfieldname(jf) == 'an_dep_bcor') THEN
         ind_andep=jf
         cfieldname(jf) = 'an_dep'    ! fetch an_dep from file
     ELSEIF (cfieldname(jf) == 'obs_stdv' .and. .not.l_hov_lat) THEN
	 nfields=nfields+2
	 cfieldname(nfields-1)='number'
	 cfieldname(nfields)='obs'
     ind_stdv=jf
	 ind_number=nfields-1
	 ind_mean=nfields
     ELSEIF (cfieldname(jf) == 'fg_stdv' .and. .not.l_hov_lat) THEN
	 nfields=nfields+2
	 cfieldname(nfields-1)='number'
	 cfieldname(nfields)='fg_dep'
     ind_stdv=jf
	 ind_number=nfields-1
	 ind_mean=nfields
     ELSEIF (cfieldname(jf) == 'an_stdv' .and. .not.l_hov_lat) THEN
	 nfields=nfields+2
	 cfieldname(nfields-1)='number'
	 cfieldname(nfields)='an_dep'
     ind_stdv=jf
	 ind_number=nfields-1
	 ind_mean=nfields 	 
     ENDIF
     IF(cfieldname(jf) == 'obs') iobs=jf
     IF(cfieldname(jf) == 'obs_stdv') iobs_stdv=jf
     IF(cfieldname(jf) == 'per_fg_dep') iperfg=jf
     IF(cfieldname(jf) == 'per_fg_dep_stdv') iperfg_stdv=jf
     IF(cfieldname(jf) == 'per_an_dep') iperan=jf
     IF(cfieldname(jf) == 'per_an_dep_stdv') iperan_stdv=jf
  ENDDO

  IF (ind_fgdep > 0 .or. ind_andep > 0 ) THEN
     PRINT *,'I modify field-list and fetch bcor to do bias correction !'
     nfields=nfields+1
     cfieldname(nfields)='bcor'
     ind_bcor=nfields
  ENDIF

  IF (iperfg      /= 0 .and. iobs == 0)      STOP 'Select per_fg_dep AND obs to calculate percentages!!'
  IF (iperfg_stdv /= 0 .and. iobs_stdv == 0) STOP 'Select per_fg_dep_stdv AND obs_stdv to calculate percentages!!'
  IF (iperan      /= 0 .and. iobs == 0)      STOP 'Select per_an_dep AND obs to calculate percentages!!'
  IF (iperan_stdv /= 0 .and. iobs_stdv == 0) STOP 'Select per_an_dep_stdv AND obs_stdv to calculate percentages!!'
  cfieldname_in=cfieldname
!-------------------------------------------------------------------------------
! Section 1b: Set times
!-------------------------------------------------------------------------------
  yy1=date_start/1000000
  mm1=(date_start - yy1*1000000)/10000
  dd1=(date_start - yy1*1000000 - mm1*10000)/100
  hh1=date_start - yy1*1000000 - mm1*10000 - dd1*100
  yy2=date_end/1000000
  mm2=(date_end - yy2*1000000)/10000
  dd2=(date_end - yy2*1000000 - mm2*10000)/100
  hh2=date_end - yy2*1000000 - mm2*10000 - dd2*100
  CALL HOURDIFF(yy2,mm2,dd2,hh2,yy1,mm1,dd1,hh1,dtime,ierr)
  IF (ierr /= 0) THEN
     PRINT *,'SAT_HOV_PLOT: ERROR in HOURDIFF, date1/2 :',yy1,mm1,dd1,hh1,yy2,mm2,dd2,hh2
     CALL EXIT(1)
  ENDIF
  ndates=dtime/delt +1

!-------------------------------------------------------------------------------
! Section 2: Read the data
!-------------------------------------------------------------------------------
  ALLOCATE(array(nlat_h, nselect, nflag, ndates, nfields))
  ALLOCATE(good_data(nlat_h, ndates))
  ALLOCATE(pres_t(nselect))
  ALLOCATE(pres_b(nselect))

  ALLOCATE(lat(nlat_h))

  lat(:)=0.
  pres_t(:)=0.;pres_b(:)=0.

  CALL in_hov_nc(file_nc1                                             ,&
                 maxchan,nlat_h,nselect,isel_chan,nflag,isel_flag,nfields,cfieldname  ,&
                 date_start,date_end,ndates,delt                       ,&
                 satellite,sensor                                     ,&
                 array,default,lat,pres_t,pres_b           ,&
                 ctitle,cflag,ind_chan,ind_flag)
		 
  default=default

! compute any derived fields
  good_data = .true.
  if (ind_fgdep > 0 .or. ind_andep > 0) then
     do i=1,nselect
        do iflag=1,nflag
           if (ind_fgdep > 0) then
              where( array(:,i,iflag,:,ind_fgdep) == default) good_data = .false.
              where (good_data) &
              array(:,i,iflag,:,ind_fgdep)=array(:,i,iflag,:,ind_fgdep)-array(:,i,iflag,:,ind_bcor)
           endif
           if (ind_andep > 0) then
              where( array(:,i,iflag,:,ind_andep) == default) good_data = .false.
              where (good_data) &
              array(:,i,iflag,:,ind_andep)=array(:,i,iflag,:,ind_andep)-array(:,i,iflag,:,ind_bcor)
           endif
        enddo
     enddo
     if (ind_bcor > 0) nfields=nfields-1
  endif
  
  if (ind_stdv > 0) then
    nfields=nfields-2
  endif

!-------------------------------------------------------------------------------
! Section 3: Plot the fields
!-------------------------------------------------------------------------------

  write (ctem,'(i10)') date_start
  cstart=ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'
  write (ctem,'(i10)') date_end
  cend  =ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'


  ALLOCATE(contour(ncontours))
!-------------------------------------------------------------------------------
! Section 3.1: Plot a latitude-time hovmoeller diagram for each selected channel
!-------------------------------------------------------------------------------

  IF (l_hov_lat) THEN

!set lat values for y-axis   
!-------------------------
    ALLOCATE(lat_plot(nlat_h+1))
    lat_plot(:)=0.

    DO i=1,nlat_h
      lat_plot(i)=lat(i)+.5*dlat_h
    ENDDO
    lat_plot(nlat_h+1)=lat(nlat_h)-.5*dlat_h

    CALL POPEN

!loop over selected channels 
!---------------------------
    DO i=1,nselect

      ichan=isel_chan(i)
      print *, "Ichan is ", ichan, isel_chan(i), i
      if (TRIM(mode) == 'airs' .or. TRIM(mode) == 'iasi') then  !for AIRS/IASI use array index to get scaling (set out of 324, not 2377)
        chan_index = ind_chan(i) 
      else 
        chan_index = ichan 
      end if 
      print *, "%%%" , chan_index 
      WRITE(clev,'(I2.2)') chan_index
      WRITE(cdate_end,'(i10)') date_end
      WRITE(cdate_start,'(i10)') date_start
      ctext=TRIM(ctext)//', Data Period = '//cdate_start//' - '//cdate_end

      DO f=1,nflag
	
        DO jf=1,nfields
!set min values and intervals
!-------------------------------
          IF (cfieldname_in(jf) == 'number') THEN
            cmin = cmin_1(chan_index)
            cint = cint_1(chan_index)
            contour(:)=contour_1(1:ncontours)
          ELSEIF (cfieldname_in(jf) == 'obs') THEN
            cmin = cmin_2(chan_index)
            cint = cint_2(chan_index)
            contour(:)=contour_2(1:ncontours)
          ELSEIF (cfieldname_in(jf) == 'fg_dep') THEN
            cmin = cmin_3(chan_index)
            cint = cint_3(chan_index)
            contour(:)=contour_3(1:ncontours)
          ELSEIF (cfieldname_in(jf) == 'per_fg_dep') THEN
            cmin = cmin_4(chan_index)
            cint = cint_4(chan_index)
            contour(:)=contour_4(1:ncontours)
          ELSEIF (cfieldname_in(jf) == 'an_dep') THEN
            cmin = cmin_5(chan_index)
            cint = cint_5(chan_index)
            contour(:)=contour_5(1:ncontours)
          ELSEIF (cfieldname_in(jf) == 'per_an_dep') THEN
            cmin = cmin_6(chan_index)
            cint = cint_6(chan_index)
            contour(:)=contour_6(1:ncontours)
          ELSEIF (cfieldname_in(jf) == 'bcor') THEN
            cmin = cmin_7(chan_index)
            cint = cint_7(chan_index)
            contour(:)=contour_7(1:ncontours)
          ELSEIF (cfieldname_in(jf) == 'obs_stdv') THEN
            cmin = cmin_8(chan_index)
            cint = cint_8(chan_index)
            contour(:)=contour_8(1:ncontours)
          ELSEIF (cfieldname_in(jf) == 'fg_stdv') THEN
            cmin = cmin_9(chan_index)
            cint = cint_9(chan_index)
            contour(:)=contour_9(1:ncontours)
          ELSEIF (cfieldname_in(jf) == 'per_fg_dep_stdv') THEN
            cmin = cmin_10(chan_index)
            cint = cint_10(chan_index)
            contour(:)=contour_10(1:ncontours)
          ELSEIF (cfieldname_in(jf) == 'an_stdv') THEN
            cmin = cmin_11(chan_index)
            cint = cint_11(chan_index)
            contour(:)=contour_11(1:ncontours)
          ELSEIF (cfieldname_in(jf) == 'per_an_dep_stdv') THEN
            cmin = cmin_12(chan_index)
            cint = cint_12(chan_index)
            contour(:)=contour_12(1:ncontours)
          ELSEIF (cfieldname_in(jf) == 'bcor_stdv') THEN
            cmin = cmin_13(chan_index)
            cint = cint_13(chan_index)
            contour(:)=contour_13(1:ncontours)
          ENDIF

! make up plot titles
!---------------------
        cunit_h=cunit
        if (cfieldname(jf)(1:6) == 'Number') cunit_h=" "
        if (cfieldname(jf)(1:4) == 'Mean') cunit_h="[%]"
        if (cfieldname(jf)(1:12) == 'STDV of Mean') cunit_h="[%]"

        SELECT CASE(mode)
        CASE('geos')
          ctitle1=TRIM(ctitle)
          ctitle2=TRIM(cfieldname(jf))//' '//cunit_h
          write(cdummy,'(I2.2)') ichan
          ctitle3='Channel = '//TRIM(cdummy)
          cdummy2=""
          IF (TRIM(cflag(f)) /= "basic") cdummy2=TRIM(cflag(f))
          IF ((satellite >= 50 .and. satellite < 55) .or. satellite == 59) THEN
             IF(ichan == 1) ctitle3='Channel = WV'
             IF(ichan == 2) ctitle3='Channel = IR'
          ELSEIF ((satellite >= 55 .and. satellite < 59) .or. &
                  (satellite >= 71 .and. satellite < 75)) THEN
             IF(ichan == 1) ctitle3='Channel = IR3.9'
             IF(ichan == 2) ctitle3='Channel = WV6.2'
             IF(ichan == 3) ctitle3='Channel = WV7.3'
             IF(ichan == 4) ctitle3='Channel = IR8.7'
             IF(ichan == 5) ctitle3='Channel = IR9.7'
             IF(ichan == 6) ctitle3='Channel = IR10.8'
             IF(ichan == 7) ctitle3='Channel = IR12.0'
             IF(ichan == 8) ctitle3='Channel = IR13.4'
          ELSEIF (satellite >= 171 .and. satellite <= 172) THEN ! MTSAT
             IF(ichan == 1) ctitle3='Channel = 10.8'
             IF(ichan == 2) ctitle3='Channel = 12.0'
             IF(ichan == 3) ctitle3='Channel = 6.8'
             IF(ichan == 4) ctitle3='Channel = 3.8'
          ELSEIF (satellite >= 250 .and. satellite <= 255) THEN
             IF(ichan == 1) ctitle3='Channel = IR3.9'
             IF(ichan == 2) ctitle3='Channel = WV6.7'
             IF(ichan == 3) ctitle3='Channel = IR10.7'
             IF(ichan == 4) ctitle3='Channel = IR12.0'
          ELSEIF (satellite >= 256 .and. satellite < 260) THEN
             IF(ichan == 1) ctitle3='Channel = IR3.9'
             IF(ichan == 2) ctitle3='Channel = WV6.7'
             IF(ichan == 3) ctitle3='Channel = IR10.7'
             IF(ichan == 4) ctitle3='Channel = IR13.3'
          ENDIF
          IF(LEN_TRIM(cdummy2) > 0 ) ctitle2=TRIM(ctitle2)//'  '//TRIM(cdummy2)
          IF (ind_bcor > 0) ctitle2=TRIM(cfieldname(jf))//' (bcorr.)'
	CASE('noaa','dmsp','dmsprainy','rainyamsre','rainytmi','rainyssmis','airs','ears',&
          & 'pacrars','tcwv','tcwvamsre','tcwvtmi','tcwvssmis','tmi','ssmis','amsre','iasi','meris','windsat','slmoist')
          ctitle1=TRIM(ctitle)
          ctitle2=TRIM(cfieldname(jf))//' '//cunit_h
          ctitle2=TRIM(ctitle2)//'  '//TRIM(cflag(f))
          IF (ind_bcor > 0) ctitle2=TRIM(ctitle2)//' (bcorr.)'
          write(cdummy,'(I6)') ichan
          ctitle3='Channel = '//TRIM(ADJUSTL(cdummy))
        CASE('o3','o3knmi','o3msg','pwc','no2','co2','so2','co','ch2o','go3','aerosol')
!ADE          cdummy2=""
!ADE          IF (LEN_TRIM(csat_qc) > 0 .and. csat_qc(1:5) /= 'basic') &
!ADE              cdummy2=' ('//TRIM(csat_qc)//')'
!ADE          ctitle2='Level = '//clev//', '//TRIM(chpres)
!ADE          ctitle3=TRIM(cfieldname(jf))//' '//TRIM(cunit_h)//cdummy2
          cdummy2=""
          IF (TRIM(cflag(f)) /= "(basic QC)") cdummy2=TRIM(cflag(f))
          pres_tt=pres_t(i)/100.
          pres_bb=pres_b(i)/100.
          WRITE(ctop,'(F7.2)') pres_tt
          WRITE(cbot,'(F7.2)') pres_bb
          chpres=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' hPa'
          ctitle2='Level = '//clev//', '//TRIM(chpres)
          IF (ind_bcor > 0) ctitle2=TRIM(cfieldname(jf))//' (bcorr.)'
          ctitle3=TRIM(cfieldname(jf))//' '//TRIM(cunit_h)//cdummy2
        CASE('temp')
          cdummy2=""
          print*,'cflag(f),f ',cflag(f),f
          IF (TRIM(cflag(f)) /= "(basic QC)") cdummy2=TRIM(cflag(f))
          ctitle2='Level = '//clev//', '//TRIM(ADJUSTL(ctop))//' hPa'
          IF (ind_bcor > 0) ctitle2=TRIM(cfieldname(jf))//' (bcorr.)'
          ctitle3=TRIM(cfieldname(jf))//' '//TRIM(cunit_h)//cdummy2
        CASE('gpsro')
          cdummy2=""
          IF (TRIM(cflag(f)) /= "basic") cdummy2=TRIM(cflag(f))
          ctitle2='Impact height = '//clev//' km'
          IF (ind_bcor > 0) ctitle2=TRIM(cfieldname(jf))//' (bcorr.)'
          ctitle3=TRIM(cfieldname(jf))//' '//TRIM(cunit_h)//' '//TRIM(cdummy2)
        CASE('amv_speed','amv_vd','amv_u','amv_v','amv_dir','dbamv_speed',&
         & 'dbamv_vd','dbamv_u','dbamv_v','dbamv_dir','scatt_speed','scatt_vd',&
         & 'scatt_u','scatt_v','scatt_dir')
          cdummy2=""
          IF (TRIM(cflag(f)) /= "basic") cdummy2=TRIM(cflag(f))
          pres_tt=pres_t(i)/100.
          pres_bb=pres_b(i)/100.
          WRITE(ctop,'(F7.2)') pres_tt
          WRITE(cbot,'(F7.2)') pres_bb
          chpres=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' hPa'
          ctitle2='Level = '//TRIM(chpres)
          IF (ind_bcor > 0) ctitle2=TRIM(cfieldname(jf))//' (bcorr.)'
          ctitle3=TRIM(cfieldname(jf))//' '//TRIM(cunit_h)//' '//TRIM(cdummy2)
        END SELECT
        ctitle4=TRIM(ctext)

! get max & min ans set plotting range 
!        good_data = .true.
!        where( array(:,i,iflag,:,jf) == default) good_data = .false. 
!        where( array(:,i,f,:,jf) == default) good_data = .false. 

        zmin = MINVAL( array(:,i,f,:,jf), MASK=good_data )
        zmax = MAXVAL( array(:,i,f,:,jf), MASK=good_data )
! DISABLE AUTORANGING
!        autorange: if (TRIM(mode) == 'airs') then  !for AIRS only 
!        ! set autoranges - always for now but use -999. later on as a flag for this 
!          if (cfieldname_in(jf) == 'obs') then  
!            plot_margin = 5              ! set to 5 Kelvin limits for obs
!          else 
!            plot_margin = -1             ! rest are automatic
!          end if
!          call set_range( zmax, zmin, cmax, cmin, plot_margin)
!          if (cfieldname_in(jf) == 'number') cmin = 1  ! special for number, start at 1 
!          cint = (cmax - cmin) / 20.0
!        end if autorange
 
!call plotting prog 
!-------------------
        CALL mag_hov(mode,array(:,i,f,:,jf),lat_plot,l_hov_lat,l_contour_list  ,&
                     cmin,cint,default,ndates,nlat_h,ncontours,contour ,&
                     cstart,cend,ctitle,ctitle2,ctitle3,ctitle4,cfieldname_in(jf))

        ENDDO
      ENDDO
    ENDDO

    CALL PCLOSE
    DEALLOCATE(lat_plot)
  ENDIF

!-------------------------------------------------------------------------------
! Section 3.2: Plot a channel/level -time hovmoeller diagram
!-------------------------------------------------------------------------------
  IF (.not.l_hov_lat) THEN

    CALL POPEN

    ALLOCATE(chan_plot(nselect+1))
    ALLOCATE(mask_chan(nselect))

    IF (TRIM(mode) == 'iasi' .OR. TRIM(mode) == 'airs') THEN
       narea=6
       ALLOCATE(nlat_area_start(narea))
       ALLOCATE(nlat_area_end(narea))
       ALLOCATE(ctitle_area(narea))

       nlat_area_start(1)=1
       nlat_area_start(2)=1
       nlat_area_start(3)=9
       nlat_area_start(4)=29
       nlat_area_start(5)=45
       nlat_area_start(6)=65

       nlat_area_end(1)=72
       nlat_area_end(2)=8
       nlat_area_end(3)=28
       nlat_area_end(4)=44
       nlat_area_end(5)=64
       nlat_area_end(6)=72


       ctitle_area(1)='Area: Global'
       ctitle_area(2)='Area: 70-90 N'
       ctitle_area(3)='Area: 20-70 N'
       ctitle_area(4)='Area: Tropics (20S - 20N)'
       ctitle_area(5)='Area: 20-70 S'
       ctitle_area(6)='Area: 70-90 S'
    ELSE
       narea=1
       ALLOCATE(nlat_area_start(narea))
       ALLOCATE(nlat_area_end(narea))

       nlat_area_start(1)=1
       nlat_area_end(1)=72
    ENDIF
    ALLOCATE(array_area(narea, nselect,ndates))
    ALLOCATE(array_area2(narea,nselect,ndates))
    ALLOCATE(array_area_mean(narea,nselect,ndates))
    ALLOCATE(array_area_meantot(narea,nselect,ndates))
    ALLOCATE(array_area_numtot(narea,nselect,ndates))
    ALLOCATE(nsum(narea,ndates))

    array_area(:,:,:)=0.
    array_area2(:,:,:)=0.
    array_area_mean(:,:,:)=0.
    array_area_meantot(:,:,:)=0.
    array_area_numtot(:,:,:)=0

    chan_plot(:)=0.

! set up y-axis values
!---------------------

    IF ( TRIM(MODE) == 'iasi' .OR. TRIM(MODE) == 'airs' ) THEN
       DO i=1,nselect
         chan_plot(i)=i
       ENDDO
       chan_plot(nselect+1)=nselect+1
    ELSE
       DO i=1,nselect
         chan_plot(i)=isel_chan(i)
       ENDDO
       chan_plot(nselect+1)=isel_chan(nselect)+1
    ENDIF

    pres_tt=pres_t(1)/100.
    pres_bb=pres_b(nselect)/100.
    WRITE(ctop,'(F7.2)') pres_tt
    WRITE(cbot,'(F7.2)') pres_bb
    chpres=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' hPa'

    DO f=1,nflag
   
      DO jf=1,nfields

        mask_chan(:)=.false.

! calculate global mean field from zonal means
!------------------------------------------------
        DO ichan=1,nselect
          DO iarea=1, narea
            nsum(iarea,:)=nlat_area_end(iarea)-nlat_area_start(iarea)+1
          ENDDO
          mask_chan(ichan)=.true.

          DO j=1,ndates

            DO iarea=1, narea
              DO i=nlat_area_start(iarea), nlat_area_end(iarea)
                IF (cfieldname(jf)(1:4) /= 'STDV') THEN
                  IF(array(i,ichan,f,j,jf) /= default) array_area(iarea,ichan,j) = array_area(iarea,ichan,j) + &
                           array(i,ichan,f,j,jf)
! if a latitude band has only missing data values or if there are no obs 
! reduce number of sum of latitude bands by 1
                  IF ((cfieldname(jf)(1:6) == 'Number' .and. array(i,ichan,f,j,jf) == 0) .or. &
                    array(i,ichan,f,j,jf) == default) THEN
                    nsum(iarea,j) = nsum(iarea,j) - 1
                  ENDIF
                ELSE
                  IF(array(i,ichan,f,j,jf) /= default) THEN
                    array_area(iarea,ichan,j) = &
                   & array_area(iarea,ichan,j) &
                   & + array(i,ichan,f,j,ind_number)*(array(i,ichan,f,j,ind_stdv)**2 &
                   & + array(i,ichan,f,j,ind_mean)**2)
                    array_area_numtot(iarea,ichan,j)  = &
                   & array_area_numtot(iarea,ichan,j)  + array(i,ichan,f,j,ind_number)
                    array_area_meantot(iarea,ichan,j) = &
                   & array_area_meantot(iarea,ichan,j) + array(i,ichan,f,j,ind_number)*array(i,ichan,f,j,ind_mean)
                  ENDIF
                ENDIF
              ENDDO
            ENDDO
          
          ENDDO


!normalize fields
!-----------------
      DO iarea=1, narea
        IF (cfieldname(jf)(1:6) /= 'Number') THEN
	      IF (cfieldname(jf)(1:4) /= 'STDV') THEN
              WHERE(nsum(iarea,:) > 0)
                array_area(iarea,ichan,:) = array_area(iarea,ichan,:)/REAL(nsum(iarea,:))
              ELSEWHERE
                array_area(iarea,ichan,:) = default
              ENDWHERE
	      ELSE
	       WHERE(array_area_numtot(iarea,ichan,:) > 0)
	        array_area_mean(iarea,ichan,:) = array_area_meantot(iarea,ichan,:)/REAL(array_area_numtot(iarea,ichan,:))
		    array_area(iarea,ichan,:)      = array_area(iarea,ichan,:)/REAL(array_area_numtot(iarea,ichan,:))
	        array_area(iarea,ichan,:)      = sqrt(array_area(iarea,ichan,:)-array_area_mean(iarea,ichan,:)**2)
	       ELSEWHERE
	        array_area_mean(iarea,ichan,:) = default
            array_area(iarea,ichan,:) = default
           ENDWHERE
	      ENDIF
        ENDIF
       ENDDO
      ENDDO

!set levels that have not been selected to default
!-----------------------------------------------------
        DO i=1,nselect  
          DO iarea=1, narea
            IF(.not.mask_chan(i)) array_area(iarea,i,:)=default
          ENDDO

! When levels are in Km (instead of hPa) we need to swap the y values
!--------------------------------------------------------------------	  
          IF (TRIM(mode) == 'gpsro') THEN
	         array_area2(:,i,:)=array_area(:,nselect+1-i,:)
          ELSE
	         array_area2=array_area
          ENDIF
        ENDDO

!set min values and itervals
!---------------------------
        WRITE(0,*) '!!',cfieldname_in(jf)
        IF (cfieldname_in(jf) == 'number') THEN
          cmin = cmin_1(1)
          cint = cint_1(1)
          contour(:)=contour_1(1:ncontours)
        ELSEIF (cfieldname_in(jf) == 'obs') THEN
          cmin = cmin_2(1)
          cint = cint_2(1)
          contour(:)=contour_2(1:ncontours)

        ELSEIF (cfieldname_in(jf) == 'fg_dep') THEN
          cmin = cmin_3(1)
          cint = cint_3(1)
        contour(:)=contour_3(1:ncontours)
        ELSEIF (cfieldname_in(jf) == 'per_fg_dep') THEN
          cmin = cmin_4(1)
          cint = cint_4(1)
          contour(:)=contour_4(1:ncontours)
        ELSEIF (cfieldname_in(jf) == 'an_dep') THEN
          cmin = cmin_5(1)
          cint = cint_5(1)
          contour(:)=contour_5(1:ncontours)
        ELSEIF (cfieldname_in(jf) == 'per_an_dep') THEN
          cmin = cmin_6(1)
          cint = cint_6(1)
          contour(:)=contour_6(1:ncontours)
        ELSEIF (cfieldname_in(jf) == 'bcor') THEN
          cmin = cmin_7(1)
          cint = cint_7(1)
          contour(:)=contour_7(1:ncontours)
      ELSEIF (cfieldname_in(jf) == 'obs_stdv') THEN
          cmin = cmin_8(1)
          cint = cint_8(1)
          contour(:)=contour_8(1:ncontours)
      ELSEIF (cfieldname_in(jf) == 'fg_stdv') THEN
          cmin = cmin_9(1)
          cint = cint_9(1)
          contour(:)=contour_9(1:ncontours)
      ELSEIF (cfieldname_in(jf) == 'per_fg_stdv') THEN
          cmin = cmin_10(1)
          cint = cint_10(1)
          contour(:)=contour_10(1:ncontours)
      ELSEIF (cfieldname_in(jf) == 'an_stdv') THEN
          cmin = cmin_11(1)
          cint = cint_11(1)
          contour(:)=contour_11(1:ncontours)
      ELSEIF (cfieldname_in(jf) == 'per_an_stdv') THEN
          cmin = cmin_12(1)
          cint = cint_12(1)
          contour(:)=contour_12(1:ncontours)
      ELSEIF (cfieldname_in(jf) == 'bcor_stdv') THEN
          cmin = cmin_13(1)
          cint = cint_13(1)
          contour(:)=contour_13(1:ncontours)
      ENDIF

! make up plot titles
!---------------------

      DO iarea=1, narea

        cunit_h=cunit
        if (cfieldname(jf)(1:6) == 'Number') cunit_h=" "
        if (cfieldname(jf)(1:4) == 'Mean') cunit_h="[%]"
        if (cfieldname(jf)(1:5) == 'Zonal') &
          cfieldname(jf)=cfieldname(jf)(6:LEN_TRIM(cfieldname(jf)))

        cdummy2=""
        SELECT CASE(mode)
        CASE('geos')
          ctitle1=TRIM(ctitle)
          ctitle2=TRIM(cfieldname(jf))//' '//cunit_h
          IF(ichan == 1) ctitle3='Channel = WV'
          IF(ichan == 2) ctitle3='Channel = IR'
    	CASE('noaa','dmsp','dmsprainy','rainyamsre','rainytmi','rainyssmis','ears',&
            & 'pacrars','tcwv','tcwvamsre','tcwvtmi','tcwvssmis','tmi','ssmis','amsre','meris','windsat','slmoist')
          write(cdummy,'(I5)') ichan
          ctitle=TRIM(ctitle)//', Level '//TRIM(ADJUSTL(cdummy))
          ctitle2=TRIM(cfieldname(jf))//' '//cunit_h
          ctitle3='Channel = '//TRIM(ADJUSTL(cdummy))
       CASE('iasi','airs')
            IF (LEN_TRIM(cflag(1)) > 0 .and. cflag(1)(1:5) /= 'basic') cdummy2=' '//TRIM(cflag(1))//''
            ctitle2='Channels set'       
            ctitle3=TRIM(cfieldname(jf))//' '//TRIM(cunit_h)//TRIM(cdummy2)//'. '//TRIM(ctitle_area(iarea))
        CASE('gpsro')
          IF (LEN_TRIM(cflag(1)) > 0 .and. cflag(1)(1:5) /= 'basic') cdummy2=' ('//TRIM(cflag(1))//')'
          ctitle2='Level = All'
          ctitle3='Global '//TRIM(cfieldname(jf))//' '//TRIM(cunit_h)//TRIM(cdummy2)
        CASE('o3','o3knmi','o3msg','pwc','no2','co2','so2','co','ch2o','go3','aerosol')
          IF (LEN_TRIM(cflag(1)) > 0 .and. cflag(1)(1:5) /= 'basic') cdummy2=' ('//TRIM(cflag(1))//')'
          ctitle2='Level = All, '//TRIM(chpres)
          ctitle3=TRIM(cfieldname(jf))//' '//TRIM(cunit_h)//TRIM(cdummy2)
        END SELECT
        ctitle4=TRIM(ctext)

!call plotting prog 
!-------------------

           CALL mag_hov(mode,array_area2(iarea,:,:),chan_plot,l_hov_lat,l_contour_list       ,&
                    cmin,cint,default,ndates,nselect,ncontours,contour ,&
                    cstart,cend,ctitle,ctitle2,ctitle3,ctitle4,cfieldname_in(jf))
      ENDDO


    ENDDO
  ENDDO
  CALL PCLOSE
  DEALLOCATE(chan_plot)
ENDIF

CONTAINS

!------------------------------------------------------------------------------
SUBROUTINE in_hov_nc(file_nc                                        ,&
                     maxchan,nlat_h,nselect,isel_chan,nflag,isel_flag,nfields,cfieldname ,&
                     date_start,date_end,ndates,delt                 ,&
                     satellite,sensor                               ,&
                     array,default,lat,pres_t,pres_b     ,&
                     ctitle,cflag,ind_chan,ind_flag)
!-------------------------------------------------------------------------------
!
! Description:
! Program for writing a new time slice to a netCDF file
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
!            20020530   Niels Bormann     Bugfix related to "mask" argument
!                                         (now dropped as it isn't used anyway)
!                        20020831  Antje Dethof        Changed reading sections to read 
!                                                                                  only the selected data
!                        20030624  Jonathan Smith now output values in ind_chan for AIRS 
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:    
!-------------------------------------------------------------------------------
!===============================================================================

IMPLICIT NONE

INCLUDE 'netcdf.inc'


!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------
! 1. Call variables
!-------------------------------------------------------------------------------

  INTEGER, INTENT(IN)   ::  &
    maxchan,nlat_h,nselect,isel_chan(nselect),nflag,isel_flag(nflag),nfields, &!
    ndates,delt,date_start,date_end

  CHARACTER (LEN=*), INTENT(IN):: file_nc   !file name

  CHARACTER (LEN=*), INTENT(INOUT) :: &
    cfieldname(nfields)    ! long_name of field to select

  CHARACTER (LEN=80), INTENT(OUT)  ::  ctitle
  CHARACTER (LEN=40), INTENT(OUT)  ::  cflag(maxflag)

  REAL, INTENT(OUT)     ::  &
     array(nlat_h,nselect,nflag,ndates,nfields)  ,&
     lat(nlat_h)    ,&
     default  ,&
     pres_t(nselect),pres_b(nselect)

  INTEGER, INTENT(OUT) ::         &
    ind_chan(maxchan)            ,&!
    ind_flag(nflag)              ,&
    satellite,sensor

! 2. Local variables
!-------------------------------------------------------------------------------
  INTEGER       :: &
    varid_field(nfields)                     ,&!
    yy1,mm1,dd1,hh1                          ,&!
    yy2,mm2,dd2,hh2                          ,&!
    indobs,indobs_stdv,indfg,indfg_stdv,indan,indan_stdv ,&!
    istart,iend                              ,&!
    ierr

  LOGICAL  :: lperc

  CHARACTER (LEN=80):: &
    cfieldname_h(nfields)  ,&! long_name of field to select
    cdum_name1=" "   ! selected fields

  INTEGER    ::  &
    ival1(maxchan)     
 
  INTEGER :: &
    index_t     ,&! array to hold the time index relative to date_start        
    index_s     ,&! index of first timeslot to read
    index_e     ,&! index of last timeslot to read
    iret        ,&! read code
    ncid        ,&! netCDF file handle
    ndims       ,&! # of dimensions
    nvars       ,&! # of variables
    natts       ,&! # of attributes
    recdim      ,&! record dimension
    varid       ,&! variable handle
    varid_t=-1     ,&! variable handle
    varid_lev=-1   ,&! variable handle
    varid_flag=-1  ,&! variable handle
    varid_lat=-1   ,&! variable handle
    varid_date=-1  ,&! variable handle
    varid_num=-1   ,&! variable handle
    varid_obs=-1   ,&! variable handle
    varid_fg_dep=-1,&! variable handle
    varid_an_dep=-1,&! variable handle
    varid_bcor=-1  ,&! variable handle
    vartyp      ,&! netCDF variable type
    var_size    ,&! variable handle
    varsize_t      ,&! variable handle
    varsize_lev    ,&! variable handle
    varsize_flag   ,&! variable handle
    varsize_lat    ,&! variable handle
    varsize_date   ,&! variable handle
    nvatts      ,&! # of attributes assoc to given var
    nvatts_t    ,&! # of attributes assoc to given var
    nvatts_l    ,&! # of attributes assoc to given var
    dimsiz      ,&! array holding dimension sizes
    nvdims      ,&! # of variable dimensions
    attype      ,&! netCDF attribute type
    attlen      ,&! attribute length
    start_t     ,&! index of first time slot to be read
    count_t     ,&! number of timeslots to be read
    nrec        ,&! new length of time dimension
    dtime       ,&!
    dstart      ,&!
    first_slot  ,&!
    time_new    ,&!
    ioffset     ,&! offset (length) of satQC text
    i,ii,j,jj,k,ich         ! loop indices

  INTEGER, DIMENSION(100) :: &
    vdims     ! variable dimensions


  CHARACTER (LEN=31) :: &
    dimnam  ,&!array holding dimension names
    varnam  ,&!array holding variable names
    attnam    !array holding dimension sizes

  CHARACTER (LEN=250) :: &
    cflag_all ,&! text of all possible flags
    text1

  CHARACTER (LEN=10) :: ctem,cdummy

  CHARACTER, DIMENSION(:), ALLOCATABLE :: &
    text    ! character data area

  REAL :: &
    factor       ,&
    miss_nc   ,&! default value in netCDF file
    rval1 ,&
    rval2(100)

  REAL, DIMENSION(:,:), ALLOCATABLE :: &
    data

  REAL, DIMENSION(:,:,:,:,:), ALLOCATABLE :: &
    array_in

  REAL, DIMENSION(:), ALLOCATABLE :: &
    rval    ,&! numerical data area
    field     ! data

  INTEGER, DIMENSION(:), ALLOCATABLE :: &
    times_in ,&! array to read in time slots from netCDF file
    ival     ,&! numerical data area
!    time    ,&! array to hold time dimension
    start    ,&! vector specifying where first data values will be written
    count     ! vector specifying the number of indices selected along
              ! each dimension

!-------------------------------------------------------------------------------
! Begin Subroutine in_hov_nc
!-------------------------------------------------------------------------------
 PRINT*,'BEGIN of in_hov_nc.f90'
  lperc=.false.
  cfieldname_h(:)=" "
   
  PRINT *,'Reading netcdf file :',file_nc
  ierr = 0

!-------------------------------------------------------------------------------
! Section 1: open netCDF file, Inquire about the global attributes
!            and carry out checks.
!-------------------------------------------------------------------------------
  iret = nf_open(file_nc,nf_nowrite,ncid)
  IF(iret /= nf_noerr) CALL check_err(iret)

PRINT*, "%%%%%%%%%%%%%%%%%%%%%%%%%%",ncid

  iret=nf_inq(ncid,ndims,nvars,natts,recdim)

  DO j=1,natts
    iret=nf_inq_attname(ncid,NF_GLOBAL,j,attnam)       ! Get attribute names.
    iret=nf_inq_atttype(ncid,NF_GLOBAL,attnam,attype)  ! Get attribute types
    iret=nf_inq_attlen(ncid,NF_GLOBAL,attnam,attlen)   ! Get attribute lengths

! read a global attribute
    ival1 = iundef
    rval1 = rundef
    text1 = ' '
    IF (attype.eq.2) THEN                                 ! charater attr. type
      allocate(text(attlen))
      iret=nf_get_att_text(ncid,NF_GLOBAL,attnam,text)
!      PRINT *,attnam,(text(k),k=1,attlen)
      DO k=1,attlen
        text1(k:k)=text(k)
      ENDDO
      deallocate(text)
    ELSEIF(attype.eq.4) THEN                              ! any numerical attr.
      allocate(ival(attlen))
      iret=nf_get_att_int(ncid,NF_GLOBAL,attnam,ival)
!      PRINT *,attnam,(ival(k),k=1,attlen)
      IF (attlen > maxchan ) STOP 'problem ival1: attlen larger nchan'
      ival1(1:attlen)=ival(1:attlen)
      deallocate(ival)
    ELSE                                                  ! any numerical attr.
      allocate(rval(attlen))
      iret=nf_get_att_real(ncid,NF_GLOBAL,attnam,rval)
!      PRINT *,attnam,(rval(k),k=1,attlen)
      rval1=rval(1)
      rval2=rval(1:attlen)
      deallocate(rval)
    ENDIF

    IF (attnam == 'satellite') THEN
       satellite=ival1(1)
    ELSEIF (attnam == 'sensor') THEN
       sensor=ival1(1)
    ELSEIF (attnam == 'nlat'.and. nlat_h /= ival1(1)) THEN
       STOP 'Wrong number of latitude lines in netCDF file grid'
    ELSEIF (attnam == 'levels') THEN
      ierr=0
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
!ADE ELSEIF (attnam == 'date_start' ) THEN
!ADE    IF (date_start < ival1(1)) THEN
!ADE       PRINT*, 'Requested date earlier than initial date',date_start,ival1(1)
!ADE       STOP
!ADE    ENDIF
!ADE ELSEIF (attnam == 'date_end' .and. date_end > ival1(1)) THEN
!ADE    PRINT*, 'Date later than last date',date_end,ival1(1)
!ADE    STOP
    ELSEIF (attnam == 'time_increment'.and. delt /= ival1(1)) THEN
       PRINT*, 'Wrong time increment in netCDF file grid',ival1(1),delt
       STOP
    ELSEIF (attnam == 'title') THEN
       WRITE(ctitle,'(a)') text1(1:attlen)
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
      WRITE(cdummy,'(i2)') maxflag+1
      WRITE (ctem,'(A,i2,A)') ', ',isel_flag(iflag),'='
      istart=INDEX(cflag_all,TRIM(ctem))+5
      WRITE(ctem,'(A,i2,A)') ', ',isel_flag+1,'='
      iend=INDEX(cflag_all//', '//TRIM(cdummy)//'=',TRIM(ctem))-1
      cflag(iflag)='('//cflag_all(istart:iend)//')'
    ENDIF
  ENDDO

!-------------------------------------------------------------------------------
! Section 2: get variable names, their types and their shapes.
!-------------------------------------------------------------------------------
  varsize_lat =-1
  varsize_lev =-1
  varsize_flag =-1
  varid_field(:)=-1

  varid_loop: DO i=1,nvars

    varid=i
    iret=nf_inq_var(ncid,varid,varnam,vartyp,nvdims,vdims,nvatts)
    IF(iret /= nf_noerr) CALL check_err(iret)

!-------------------------------------------------------------------------------
! Section 2a: get info about the dimension
!-------------------------------------------------------------------------------
    iret=nf_inq_var(ncid,varid,varnam,vartyp,nvdims,vdims,nvatts)
! get pointers and dimensions of the variables/field arrays
    IF(varnam == 'time' ) THEN
      IF (nvdims /= 1 ) STOP 'Error in dimension of time array'
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varid_t=varid
      varsize_t=dimsiz
      nvatts_t=nvatts
    ELSEIF(varnam == 'lat') THEN
      IF (nvdims /= 1 ) STOP 'Wrong number of dimension of hov lat arrays'
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varsize_lat=dimsiz
      varid_lat = varid
! check that dimensions of the different fields are as in current run
      IF (varsize_lat /= nlat_h) &
          STOP 'Error in dimension of hov lat array '
    ELSEIF(varnam == 'flag') THEN
      IF (nvdims /= 1 ) STOP 'Wrong number of dimension of hov flag arrays'
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varsize_flag=dimsiz
      varid_flag = varid
! check that dimensions of the different fields are as in current run
      IF (varsize_flag < nflag) &
          STOP 'More flags selected than available.'  
    ELSEIF(varnam == 'level') THEN
      IF (nvdims /= 1 ) STOP 'Wrong number of dimension of hov level arrays'
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varsize_lev=dimsiz
      IF(dimsiz < nselect)THEN
        STOP 'More channels/levels selected than available.'
      ENDIF
      varid_lev = varid
      nvatts_l=nvatts
! read level attributes to get top and bottom pressure of layers
      DO jj=1,nvatts_l
        iret=nf_inq_attname(ncid,varid_lev,jj,attnam)       ! Get attribute names.
        iret=nf_inq_atttype(ncid,varid_lev,attnam,attype)  ! Get attribute types
        iret=nf_inq_attlen(ncid,varid_lev,attnam,attlen)   ! Get attribute lengths
        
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
          rval2=rval(1:attlen)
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
               IF (isel_chan(ii) == k) pres_b(ii) = rval2(k)
            ENDDO
          ENDDO
        ENDIF
      ENDDO

    ELSEIF(varnam == 'date' ) THEN
      IF (nvdims /= 1 ) STOP 'Error in dimension of date array'
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varid_date=varid
      varsize_date=dimsiz
    ELSE
      IF (nvdims /= 4 ) STOP 'Wrong number of dimension of hov field arrays'
! assign pointers to fields
      IF(varnam == 'number' ) THEN
        varid_num=varid
! get missing data value
        iret=nf_get_att_real(ncid,varid_num,'missing_value',miss_nc)
!        PRINT *,'Missing data value from field ''number'' :',miss_nc
      ENDIF

      DO jf=1,nfields
         IF (cfieldname(jf) == varnam) THEN
            varid_field(jf)=varid
            iret=nf_get_att_text(ncid,varid,'long_name',cfieldname_h(jf))
         ELSEIF(cfieldname(jf) == 'per_fg_dep' .and. varnam == 'fg_dep' ) THEN
            lperc=.true.
            varid_field(jf)=varid
            cfieldname_h(jf)='Mean First Guess Departure'
         ELSEIF(cfieldname(jf) == 'per_an_dep' .and. varnam == 'an_dep' ) THEN
            lperc=.true.
            varid_field(jf)=varid
            cfieldname_h(jf)='Mean Analysis Departure'
	     ELSEIF(cfieldname(jf) == 'per_fg_dep_stdv' .and. varnam == 'fg_stdv' ) THEN
            lperc=.true.
            varid_field(jf)=varid
            cfieldname_h(jf)='STDV of Mean First Guess Departure'
         ELSEIF(cfieldname(jf) == 'per_an_dep_stdv' .and. varnam == 'an_stdv' ) THEN
            lperc=.true.
            varid_field(jf)=varid
            cfieldname_h(jf)='STDV of Mean Analysis Departure'
         ENDIF
      ENDDO

    ENDIF

  ENDDO varid_loop

! check if all needed field are there, assign long names to output cfieldname
  indan=0
  indfg=0
  indfg_stdv=0
  indan_stdv=0
  IF (lperc) THEN
     indobs=-1
     indobs_stdv=-1
  ELSE
     indobs=0
     indobs_stdv=0
  ENDIF
  DO jf=1,nfields
     PRINT *,'Requested field : ',TRIM( cfieldname(jf) ),varid_field(jf)
     IF(lperc .and. cfieldname(jf) == 'obs') indobs=jf
     IF(lperc .and. cfieldname(jf) == 'obs_stdv') indobs_stdv=jf
     IF(cfieldname(jf) == 'per_fg_dep') indfg=jf
     IF(cfieldname(jf) == 'per_an_dep') indan=jf
     IF(cfieldname(jf) == 'per_fg_dep_stdv') indfg_stdv=jf
     IF(cfieldname(jf) == 'per_an_dep_stdv') indan_stdv=jf
     cfieldname(jf)=TRIM(cfieldname_h(jf))
  ENDDO

  IF (MINVAL(varid_field) < 0) THEN
     PRINT *, 'Not all fields found in netCDF file, please check !'
     PRINT *, 'fields required  : ',isel_chan(1:nselect),cfieldname(1:nfields)
     STOP 'I stop'
  ENDIF

  default=miss_nc

!-------------------------------------------------------------------------------
! Section 3: Read the data 
!-------------------------------------------------------------------------------
! Section 3a: Read the times
!-------------------------------------------------------------------------------

!  PRINT *,'Number of timeslots to plot :',ndates
!  PRINT *,'Number of timeslots in netcdf file :',varsize_t
  IF(ndates > varsize_t) PRINT*,'IN_HOV_NC: THERE ARE MISSING TIME SLOTS IN NETCDF FILE !!!!!!!!!!'

  ALLOCATE(count(1))
  ALLOCATE(start(1))
  ALLOCATE(times_in(varsize_t))
  times_in(:) = 0

  start=1
  count=varsize_t

  iret=nf_get_vara_int(ncid, varid_date,start,count,times_in)

  DEALLOCATE(count)
  DEALLOCATE(start)

! Determine timeslots to read in
!-------------------------------
  IF(ndates == varsize_t .AND. date_start == times_in(1) .AND. &
                               date_end   == times_in(varsize_t)) THEN
     start_t=1           ! start_index
     count_t=varsize_t   ! number of timeslots to read

  ELSE
     index_s = 0
     index_e = 0
     DO i=1,varsize_t
        yy1=date_start/1000000
        mm1=(date_start - yy1*1000000)/10000
        dd1=(date_start - yy1*1000000 - mm1*10000)/100
        hh1=date_start - yy1*1000000 - mm1*10000 - dd1*100
        yy2=times_in(i)/1000000
        mm2=(times_in(i) - yy2*1000000)/10000
        dd2=(times_in(i) - yy2*1000000 - mm2*10000)/100
        hh2=times_in(i) - yy2*1000000 - mm2*10000 - dd2*100
        CALL HOURDIFF(yy2,mm2,dd2,hh2,yy1,mm1,dd1,hh1,dstart,ierr)
        IF(ierr /= 0) THEN
          PRINT *,' IN_HIST_NC: ERROR in call to HOURDIFF.'
          PRINT *,' Date 1 : ',yy1,mm1,dd1,hh1
          PRINT *,' Date 2 : ',yy2,mm2,dd2,hh2
          CALL EXIT(1)
        ENDIF
        index_t=dstart/delt+1
        IF(index_t >= 1 .AND. index_t <= ndates) THEN
            IF( index_s == 0 ) index_s = i
            index_e = i
        ENDIF
     ENDDO
     start_t = index_s
     count_t = index_e - index_s +1
  ENDIF

!-------------------------------------------------------------------------------
! Section 3b: Read the latitudes
!-------------------------------------------------------------------------------

  ALLOCATE(count(1))
  ALLOCATE(start(1))

  start=1
  count=nlat_h

  iret=nf_get_vara_real(ncid, varid_lat,start,count,lat)

  DEALLOCATE(count)
  DEALLOCATE(start)

!-------------------------------------------------------------------------------
! Section 3c: Read the fields
!-------------------------------------------------------------------------------
  ALLOCATE(count(4))
  ALLOCATE(start(4))
  ALLOCATE(array_in(varsize_lat,nselect,nflag,count_t,nfields))
  ALLOCATE ( data(varsize_lat,count_t) )

  DO ichan=1,nselect
     print*,'ichan',ichan
     
     DO iflag=1,nflag
        print*,'iflag',iflag
        start(1)=1
        start(2)=ind_chan(ichan)
	start(3)=ind_flag(iflag)
        start(4)=start_t

        count(1)=varsize_lat
        count(2)=1
	count(3)=1           
        count(4)=count_t

!  read all channels of requested field for selected channels
        DO jf=1,nfields
           PRINT *,'Read field: ',TRIM(cfieldname(jf)),varid_field(jf), '  from', ncid
           iret=nf_get_vara_real(ncid, varid_field(jf),start,count,data)
           call check_err(iret)

! set factor
           IF (cfieldname_in(jf) == 'number') THEN
             factor = fac(1)
           ELSEIF (cfieldname_in(jf) == 'obs') THEN
             factor = fac(2)
           ELSEIF (cfieldname_in(jf) == 'fg_dep') THEN
             factor = fac(3)
           ELSEIF (cfieldname_in(jf) == 'per_fg_dep') THEN
             factor = fac(4)
           ELSEIF (cfieldname_in(jf) == 'an_dep') THEN
             factor = fac(5)
           ELSEIF (cfieldname_in(jf) == 'per_an_dep') THEN
             factor = fac(6)
           ELSEIF (cfieldname_in(jf) == 'bcor') THEN
             factor = fac(7)
	   ELSEIF (cfieldname_in(jf) == 'obs_stdv') THEN
             factor = fac(8)
           ELSEIF (cfieldname_in(jf) == 'fg_stdv') THEN
             factor = fac(9)
           ELSEIF (cfieldname_in(jf) == 'per_fg_stdv') THEN
             factor = fac(10)
           ELSEIF (cfieldname_in(jf) == 'an_stdv') THEN
             factor = fac(11)
           ELSEIF (cfieldname_in(jf) == 'per_an_stdv') THEN
             factor = fac(12)
           ELSEIF (cfieldname_in(jf) == 'bcor_stdv') THEN
             factor = fac(13)
           ENDIF
           print*,'FACTOR ',factor

           array_in(:,ichan,iflag,:,jf) =  data(:,:)

! Scaling for plotting
           WHERE(array_in(:,ichan,iflag,:,jf) /= miss_nc) &
              array_in(:,ichan,iflag,:,jf) = array_in(:,ichan,iflag,:,jf) * factor

           zmin=MINVAL(array_in(:,ichan,iflag,:,jf),  &
               MASK=array_in(:,ichan,iflag,:,jf) /= miss_nc)
           zmax=MAXVAL(array_in(:,ichan,iflag,:,jf),  &
               MASK=array_in(:,ichan,iflag,:,jf) /= miss_nc)

           PRINT *,'   min/max of fac*field: ',zmin,zmax

        ENDDO
     ENDDO
  ENDDO

  DEALLOCATE(count)
  DEALLOCATE(start)
  DEALLOCATE(data)

!print*,'fields read'
!print*,'indan ',indan
!print*,'indfg',indfg
!-------------------------------------------------------------------------------
! Section 4: calculate % of fg_departure and ana departure
!-------------------------------------------------------------------------------
  IF (lperc) THEN

     IF(indan > 0) &
       WHERE (array_in(:,:,:,:,indan) /= default .and.                          &
              array_in(:,:,:,:,indobs) /= default .and. array_in(:,:,:,:,indobs) /=0.) &
         array_in(:,:,:,:,indan) = array_in(:,:,:,:,indan)/array_in(:,:,:,:,indobs)*100.

     IF(indfg  > 0)  &
       WHERE (array_in(:,:,:,:,indfg) /= default .and.                          &
              array_in(:,:,:,:,indobs) /= default .and. array_in(:,:,:,:,indobs) /=0.) &
         array_in(:,:,:,:,indfg) = array_in(:,:,:,:,indfg)/array_in(:,:,:,:,indobs)*100.

     IF(indan_stdv > 0) &
       WHERE (array_in(:,:,:,:,indan_stdv) /= default .and.                          &
              array_in(:,:,:,:,indobs_stdv) /= default .and. array_in(:,:,:,:,indobs_stdv) /=0.) &
         array_in(:,:,:,:,indan_stdv) = array_in(:,:,:,:,indan_stdv)/array_in(:,:,:,:,indobs_stdv)*100.

     IF(indfg_stdv  > 0)  &
       WHERE (array_in(:,:,:,:,indfg_stdv) /= default .and.                          &
              array_in(:,:,:,:,indobs_stdv) /= default .and. array_in(:,:,:,:,indobs_stdv) /=0.) &
         array_in(:,:,:,:,indfg_stdv) = array_in(:,:,:,:,indfg_stdv)/array_in(:,:,:,:,indobs_stdv)*100.

  ENDIF

!-------------------------------------------------------------------------------
! Section 5: close netcdf file
!-------------------------------------------------------------------------------
  PRINT *,'hovmoeller netcdf file read'
  PRINT *
  iret = nf_close(ncid)
  call check_err(iret)

!-------------------------------------------------------------------------------
! Section 6: Search for missing time slots and fill those slots with missing values
!-------------------------------------------------------------------------------
  array(:,:,:,:,:) = 1.e20         
  IF(ndates == varsize_t .AND. date_start == times_in(1) .AND. &
                               date_end   == times_in(varsize_t)) THEN
     array(:,:,:,:,:) = array_in(:,:,:,:,:)
  ELSE
  DO i=start_t,start_t+count_t-1
     ii=i-start_t+1
     yy1=date_start/1000000
     mm1=(date_start - yy1*1000000)/10000
     dd1=(date_start - yy1*1000000 - mm1*10000)/100
     hh1=date_start - yy1*1000000 - mm1*10000 - dd1*100
     yy2=times_in(i)/1000000
     mm2=(times_in(i) - yy2*1000000)/10000
     dd2=(times_in(i) - yy2*1000000 - mm2*10000)/100
     hh2=times_in(i) - yy2*1000000 - mm2*10000 - dd2*100
     CALL HOURDIFF(yy2,mm2,dd2,hh2,yy1,mm1,dd1,hh1,dstart,ierr)
     IF(ierr /= 0) THEN
       PRINT *,' IN_HOV_NC: ERROR in call to HOURDIFF.'
       PRINT *,' Date 1 : ',yy1,mm1,dd1,hh1
       PRINT *,' Date 2 : ',yy2,mm2,dd2,hh2
       CALL EXIT(1)
     ENDIF
     index_t=dstart/delt+1
     IF(index_t >= 1 .AND. index_t <= ndates) THEN
        array(:,:,:,index_t,:) = array_in(:,:,:,ii,:)
     ENDIF
  ENDDO
  ENDIF
  
  DEALLOCATE(array_in)
  DEALLOCATE(times_in)
  
RETURN
!---------------------------------------------------------------------------------
END SUBROUTINE in_hov_nc

! Subroutine for errors
!-------------------------------------------------------------------------------
SUBROUTINE check_err(iret)
  INTEGER iret
  INCLUDE 'netcdf.inc'
  IF (iret /= NF_NOERR) THEN
    print *, nf_strerror(iret)
    STOP
  ENDIF
RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE check_err

SUBROUTINE mag_hov(mode,array,yval_plot,l_hov_lat,l_contour_list          ,&
                   cmin,cint,defo,ndates,nyvals,ncontours,contour ,&
                   cstart,cend,ctitle,ctitle2,ctitle3,ctitle4, cfield_name)
!-------------------------------------------------------------------------------
!
! Description:
! plots a hovmoeller plot
!
!   Namelist parameters used:
!
! Method:
!
! Author : Antje Dethof
!
! History:
! Version    cdate       Name
! ---------- ---------- ----
! Initial    20001222   Antje Dethof
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:
!-------------------------------------------------------------------------------
!===============================================================================


USE  mod_sat_common

  IMPLICIT NONE

  INTEGER, INTENT(IN) :: &
    ndates         ,&!
    nyvals        ,&!
    ncontours  

  REAL, INTENT(IN) :: &
    array(nyvals,ndates) ,&!
    yval_plot(nyvals+1)         ,&
    contour(ncontours)         ,&
    defo                       ,&! missing data
    cmin,cint

  LOGICAL, INTENT(IN) :: &
    l_hov_lat   ,&
    l_contour_list

   CHARACTER (LEN=240), INTENT(IN) :: &
     cfield_name

  CHARACTER(LEN=*),INTENT(IN) :: mode,ctitle,ctitle2,ctitle3,ctitle4
  CHARACTER(LEN=12)   :: ctitle2_hsris_set(4)
  CHARACTER(LEN=80)   :: ctitle2_hsris

  CHARACTER(LEN=19) :: &
    cdate(ndates)  ,&
    cstart        ,&
    cend   

  CHARACTER(LEN=10) :: &
    ctem

  CHARACTER(LEN=2) :: &
    clev

  CHARACTER(LEN=80) :: &
    cyaxis=" "

  INTEGER :: &
    i,j,k,nlev1,num_valid, ij,ik

  INTEGER, ALLOCATABLE :: &
    lev_neg(:) ,&
    lev_pos(:)

  REAL :: &
    array_h(ndates,nyvals),data(ndates,nyvals)

  REAL :: ZCINT, ZCMIN


  LOGICAL :: &
    mask_h(ndates,nyvals)

! 2. specifications for plot layout
!-----------------------------------
    INTEGER, PARAMETER :: nplotx = 1        ! Number of plots in the x direction
    INTEGER, PARAMETER :: nploty = 1        ! Number of plots in the y direction
   INTEGER, SAVE      :: nplot=0
! page size and offset
    REAL, PARAMETER :: px = 29.7
    REAL, PARAMETER :: py = 21.0
    REAL, PARAMETER :: pxlev = 21.0
    REAL, PARAMETER :: pylev = 29.7
    REAL, PARAMETER :: xoffy = 0.0          ! Offset of each plot
    REAL, PARAMETER :: yoffx = 0.0
    REAL :: psubx, psuby, xpos, ypos

    INTEGER         :: IMAR(30)

    INTEGER, ALLOCATABLE         :: hsris_channels(:)              ! channel numbers
    INTEGER         :: hsris_chan_num
    REAL, ALLOCATABLE           :: hsris_wavelengths(:)           !  "    wavelengths (microns)
    REAL            :: wave_sel                       ! chosen wavelength (microns)

    INTEGER         :: nyval_hsris(4), nyval_hsris_off(4), chan_offset 
    INTEGER         :: jplot, nb_plots

    DATA IMAR/30*18/

    CHARACTER (LEN=80):: clist(21)

    CHARACTER*4, ALLOCATABLE :: yval_plot_chan(:), yval_plot_chan_Idx(:)

    LOGICAL              :: LAutoScale, LCALC_NEW_LIMITS, LAutoScale_Soft
    REAL                 :: SCF, ZRMEAN, ZRSDEV, TICK, YMAX, YMIN, ZMIN1, ZMAX1, ZMIN2, ZMAX2
    INTEGER              :: nval


    ZCINT=CINT
    ZCMIN=CMIN


    IF ( .not.l_hov_lat .and. (TRIM(MODE) == 'iasi' .or. TRIM(MODE) == 'airs')) then

      if ( TRIM(mode) == 'airs' ) then
         hsris_chan_num=airs_chan_num
         ALLOCATE(hsris_wavelengths(hsris_chan_num))
         ALLOCATE(hsris_channels(hsris_chan_num))
         call set_hsris_channels( 7, hsris_channels, hsris_wavelengths, hsris_chan_num, 122 )
         nyval_hsris(:)=81
         nyval_hsris_off(:)=0
         ctitle2_hsris_set(1)='001 - 081' 
         ctitle2_hsris_set(2)='082 - 163' 
         ctitle2_hsris_set(3)='185 - 243' 
         ctitle2_hsris_set(4)='244 - 324' 
      else if ( TRIM(mode) == 'iasi' ) then
         hsris_chan_num=iasi_chan_num
         ALLOCATE(hsris_wavelengths(hsris_chan_num))
         ALLOCATE(hsris_channels(hsris_chan_num))
         call set_hsris_channels( 16, hsris_channels, hsris_wavelengths, hsris_chan_num, 122 )
         nyval_hsris(1:3)=92
         nyval_hsris_off(:)=0
         nyval_hsris(4)=90
         nyval_hsris_off(4)=6
         ctitle2_hsris_set(1)='001 - 092' 
         ctitle2_hsris_set(2)='093 - 184' 
         ctitle2_hsris_set(3)='185 - 276' 
         ctitle2_hsris_set(4)='277 - 366' 
      end if

    ENDIF

    SELECT CASE(mode)
    CASE('o3','o3knmi','o3msg','temp','pwc','no2','co2','so2','co','ch2o','go3','aerosol')
      clist(1)='NAVY'
      clist(2)='BLUE'
      clist(3)='GREENISH_BLUE'
      clist(4)='CYAN'
      clist(5)='SKY'
      clist(6)='BLUISH_GREEN'
      clist(7)='YELLOWISH_GREEN'
      clist(8)='YELLOW'
      clist(9)='ORANGE_YELLOW'
      clist(10)='YELLOWISH_ORANGE'
      clist(11)='ORANGE'
      clist(12)='REDDISH_ORANGE'
      clist(13)='RED_ORANGE'
      clist(14)='RED'
      clist(15)='BRICK'
        CASE('amv_speed','amv_vd','amv_u','amv_v','amv_dir','dbamv_speed',&
         & 'dbamv_vd','dbamv_u','dbamv_v','dbamv_dir','scatt_speed','scatt_vd',&
         & 'scatt_u','scatt_v','scatt_dir')
      clist(1)='NAVY'
      clist(2)='BLUE'
      clist(3)='GREENISH_BLUE'
      clist(4)='CYAN'
      clist(5)='SKY'
      clist(6)='BLUISH_GREEN'
      clist(7)='YELLOWISH_GREEN'
      clist(8)='YELLOW'
      clist(9)='ORANGE_YELLOW'
      clist(10)='YELLOWISH_ORANGE'
      clist(11)='ORANGE'
      clist(12)='REDDISH_ORANGE'
      clist(13)='RED_ORANGE'
      clist(14)='RED'
      clist(15)='PURPLE_RED'
      clist(16)='PURPLE'
      clist(17)='PINK'
      clist(18)='PEACH'
      clist(19)='BEIGE'
      clist(20)='BRICK'   
     CASE DEFAULT
      clist(1)='NAVY'
      clist(2)='BLUE'
      clist(3)='GREENISH_BLUE'
      clist(4)='CYAN'
      clist(5)='SKY'
      clist(6)='BLUISH_GREEN'
      clist(7)='YELLOWISH_GREEN'
      clist(8)='YELLOW'
      clist(9)='ORANGE_YELLOW'
      clist(10)='YELLOWISH_ORANGE'
      clist(11)='ORANGE'
      clist(12)='REDDISH_ORANGE'
      clist(13)='RED_ORANGE'
      clist(14)='RED'
      clist(15)='PURPLE_RED'
      clist(16)='PURPLE'
      clist(17)='PINK'
      clist(18)='PEACH'
      clist(19)='BEIGE'
      clist(20)='BRICK'
      clist(21)='CHESTNUT'
    END SELECT


!-------------------------------------------------------------------------------
! Begin Subroutine mag_hov  
!-------------------------------------------------------------------------------
  IF (.not.l_hov_lat .and. (TRIM(MODE) == 'iasi' .OR. TRIM(MODE) == 'airs')) THEN
     nb_plots=4
  ELSE
     nb_plots=1
  ENDIF
  nplot=nplot+1
  PRINT *,'MAGPLT call ',nplot

  DO jplot=1, nb_plots

    cyaxis='Level'
    IF(l_hov_lat) cyaxis='Latitude'
    IF (.not.l_hov_lat .AND. (TRIM(MODE) == 'iasi' .OR. TRIM(MODE) == 'airs')) THEN
       ALLOCATE (yval_plot_chan(nyval_hsris(jplot)))
       ALLOCATE (yval_plot_chan_Idx(nyval_hsris(jplot)))
       chan_offset=nyval_hsris_off(jplot)+nyval_hsris(jplot)*(jplot-1)
       DO I=1, nyval_hsris(jplot)
         write(yval_plot_chan_Idx(i),'(I4)') hsris_channels(i+chan_offset)
         write(yval_plot_chan(i),'(I4)') I+chan_offset
       ENDDO
       DO i=1,ndates
         DO j=1,nyval_hsris(jplot)
           array_h(i,j)=array(j+chan_offset,i)
         ENDDO
       ENDDO
       nval=nyval_hsris(jplot)
    ELSE
       DO i=1,ndates
         DO j=1,nyvals
           array_h(i,j)=array(j,i)
         ENDDO
       ENDDO
       nval=nyvals
    ENDIF

    PRINT *,'mag_hov field to plot   : ',TRIM(ctitle)
    PRINT *,'mag_hov field to plot   : ',TRIM(ctitle2)
    PRINT *,'mag_hov field to plot   : ',TRIM(ctitle3)
    PRINT *,'mag_hov field to plot   : ',TRIM(ctitle4)
    PRINT *,'mag_hov contour int/min : ',cint, cmin
    IF (cint < 0.) THEN
       PRINT *,'field not plotted cint < 0.  , cint=',cint
       RETURN
    ENDIF


! get minmax of field
    mask_h(:,:)=.false.
    mask_h(:,1:nval)=.true.
    WHERE (array_h == defo) mask_h=.false.
    zmin=MINVAL(array_h,MASK=mask_h)
    zmax=MAXVAL(array_h,MASK=mask_h)
    data=1.
    zmean=SUM(array_h,MASK=mask_h)
    num_valid=SUM(data,MASK=mask_h)
    zmean=zmean/num_valid
    ZMAX1=ZMAX
    ZMIN1=ZMIN
    ZMAX2=NINT(ZMAX)
    ZMIN2=NINT(ZMIN)
    ZMAX2=CEILING(ZMAX)
    ZMIN2=FLOOR(ZMIN)
    PRINT *,'MAGPLT min/max of field: ',zmin,zmax,zmean,ZMAX1,ZMIN1,ZMAX2,ZMIN2

    LAutoScale=.true.            ! switch on/off the autoscaling
    LAutoScale_Soft=.true.       ! Soft autoscaling (Not Fully dynamic)
    LCALC_NEW_LIMITS=.true.      ! Key to calculate new upper and lower limits

    IF ( TRIM(mode) == 'gpsro' .OR. TRIM(mode) == 'amv_speed' .OR. TRIM(mode) == 'noaa'        &
             .OR. TRIM(mode) == 'dmsp'  .OR. TRIM(mode) == 'o3knmi' .OR. TRIM(mode) == 'o3msg' &
             .OR. TRIM(mode) == 'o3' .OR. TRIM(mode) == 'scatt_speed' ) THEN
        LAutoScale_Soft=.true.
    ENDIF


    IF ( LAutoScale ) THEN

     IF (.NOT.LAutoScale_Soft) THEN

!     Procedure to filter unusual values (determination of mean and Std and establishment of
!     new max and min values
!     -------------------------------------------------------------------------------------

        ZRMEAN=0.
        K=0
        DO J=1, nval
          DO I=1, ndates
             IF ( array_h(I,J) .NE. ZMAX .AND. array_h(I,J) .NE. ZMIN .AND. array_h(I,J) .NE. default  ) THEN
                ZRMEAN=ZRMEAN+array_h(I,J)
             ELSE
                K=K+1
             ENDIF
          ENDDO
        ENDDO
        ZRMEAN=ZRMEAN/((ndates*nval)-K)

        ZRSDEV=0.
        DO J=1, nval
          DO I=1, ndates
             IF ( array_h(I,J) .NE. ZMAX .AND. array_h(I,J) .NE. ZMIN .AND. array_h(I,J) .NE. default  ) THEN
                ZRSDEV=ZRSDEV+(array_h(I,J)-ZRMEAN)**2
             ENDIF
          ENDDO
        ENDDO
        ZRSDEV=ZRSDEV/((ndates*nval)-K)
        ZRSDEV=SQRT(ZRSDEV)

        IJ=INT(ABS(ZMAX/(ZRMEAN+ZRSDEV)))
        IK=INT(ABS(ZMIN/(ZRMEAN+ZRSDEV)))

        IF ( IJ .GE. 5 ) THEN
            ZMAX1=ZRMEAN+ZRSDEV   ! the factor 2 can be adjusted
        ENDIF
        IF ( IK .GE. 5 ) THEN
            ZMIN1=ZRMEAN-ZRSDEV   ! the factor 2 can be adjusted
        ENDIF
      ENDIF

!     When statistics are Missed : keep the default values
!     ----------------------------------------------------

      IF ( LCALC_NEW_LIMITS ) THEN
        IF ( ABS(ZMAX) .GT. 3.E+38 .AND. ABS(ZMIN) .GT. 3.E+10 ) THEN
            PRINT *, "No statistics found"
        ELSEIF ( cfield_name .ne. 'number' ) THEN

!         Factor for the definition of upper and lower limits
!         ---------------------------------------------------

            SCF=1

            IF ( ZMAX1 .LT. 0. ) THEN
               YMAX=0.
            ELSEIF ( ZMAX1 .LT. 02 ) THEN
               YMAX=0.5
            ELSEIF ( ZMAX1 .GE. 0.2 .AND. ZMAX1 .LE. 1. ) THEN
               YMAX=1.
            ELSE
               YMAX=NINT(SCF*ZMAX1)+1
            ENDIF

            IF ( ZMIN1 .LE. 0. ) THEN
               IF ( ZMIN1 .GT. -0.5 ) then
                   YMIN=-0.5
               ELSEIF ( ZMIN1 .LE. -0.5 .AND. ZMIN1 .GT. -1. ) THEN
                   YMIN=-1.
               ELSE
                   YMIN=NINT(SCF*ZMIN1)
               ENDIF
            ELSEIF ( ZMIN1 .LT. 1. ) THEN
               YMIN=0
            ELSE
               YMIN=NINT(ZMIN1/SCF)-1
            ENDIF
     
!         Definition of Y-Axis resolution
!         -------------------------------

            TICK=(YMAX-YMIN)/24
            IF ( TICK .LE. 0.1 ) THEN
                 TICK=0.1
            ELSEIF ( TICK .GT. 0.1 .AND. TICK .LE. 0.25 ) THEN
                 TICK=0.25
            ELSEIF ( TICK .GT. 0.25 .AND. TICK .LE. 0.5 ) THEN
                 TICK=0.5
            ELSEIF ( TICK .GT. 0.5 .AND. TICK .LE. 0.75 ) THEN
                 TICK=0.75
            ELSEIF ( TICK .GT. 0.75 .AND. TICK .LE. 1. ) THEN
                 TICK=1
            ELSEIF ( TICK .GE. 1. .AND. TICK .LT. 2. ) THEN
               TICK=1.5
            ELSEIF ( TICK .GE. 2. .AND. TICK .LT. 4. ) THEN
               TICK=3.
            ELSEIF ( TICK .GE. 4. .AND. TICK .LT. 6. ) THEN
               TICK=5
            ELSEIF ( TICK .GE. 6. .AND. TICK .LT. 10. ) THEN
               TICK=8
            ELSEIF ( TICK .GE. 10. .AND. TICK .LT. 20. ) THEN
               TICK=15
            ELSEIF ( TICK .GE. 20.) THEN
               TICK=20
            ENDIF

!         Additional adjustments of upper and lower limits
!         ------------------------------------------------

            IF ( YMAX .GT. 1. ) THEN
               YMAX=YMAX+TICK-MOD(YMAX,TICK)
               YMAX=YMAX+TICK*MOD(YMAX/TICK,2.)
            ENDIF

            IF ( YMIN .LE. -1.) THEN
              YMIN=YMIN-TICK+MOD(YMIN,TICK)
              YMIN=YMIN+TICK*MOD(YMIN/TICK,2.)
            ENDIF

!     Appropriate scaling for observations counts
!     -------------------------------------------

        ELSE
            SCF=1.05
            YMAX=10**(INT(LOG10(SCF*ZMAX1)))
            YMAX=(1+INT(ABS(ZMAX1)/YMAX))*YMAX

            IF ( YMAX/ZMAX1 .GT. 4. ) THEN
                  YMAX=YMAX/4
            ELSEIF ( YMAX/ZMAX1 .GT. 2. ) THEN
                  YMAX=YMAX/2
            ENDIF

            YMIN=1.

            TICK=YMAX/24
        ENDIF
     ENDIF
     
   ENDIF

!  End Autoscaling
!-------------------------------


!Initialise the MAGICS plot package
!-----------------------------------


      IF ( .not.l_hov_lat  .and. (TRIM(MODE) == 'iasi' .or. TRIM(MODE) == 'airs') ) THEN
        CALL PSETR('SUPER_PAGE_X_LENGTH',pxlev)
        CALL PSETR('SUPER_PAGE_Y_LENGTH',pylev)
        CALL PSETR('PAGE_X_LENGTH',pxlev/nplotx)
        CALL PSETR('PAGE_Y_LENGTH',pylev/nploty)
        CALL PSETR('SUBPAGE_X_POSITION',2.0)
        CALL PSETR('SUBPAGE_Y_POSITION',2.0)
        CALL PSETR('SUBPAGE_Y_LENGTH',22.5)   
        CALL PSETR('SUBPAGE_X_LENGTH',17.3)  
        ctitle2_hsris=(TRIM(ctitle2))//' '//(TRIM(ctitle2_hsris_set(jplot)))
        CALL PSETC('LAYOUT','AUTOMATIC')
        CALL PSETC('SUBPAGE_MAP_PROJECTION','NONE')
      ELSE
        CALL PSETR('SUPER_PAGE_X_LENGTH',px)
        CALL PSETR('SUPER_PAGE_Y_LENGTH',py)
        CALL PSETC('PAGE_FRAME_COLOUR','BLACK')
        CALL PSETR('PAGE_X_LENGTH',px/nplotx)
        CALL PSETR('PAGE_Y_LENGTH',py/nploty)
        CALL PSETR('SUBPAGE_Y_LENGTH',16.5)

        CALL PSETR('LEGEND_BOX_X_POSITION',18)
      ENDIF


      CALL PSETC('PAGE_ID_LINE','OFF')
      CALL PSETC('PAGE_FRAME','OFF')
      CALL PSETC('PAGE_FRAME_COLOUR','BLACK')
      CALL PSETR('PAGE_X_POSITION',0.0)


      CALL PSETC('SUBPAGE_FRAME','ON')
      CALL PSETR('SUBPAGE_Y_POSITION',2.0)

      CALL PSETC('SUBPAGE_FRAME_COLOUR','BLACK')

      CALL PSETC('LEGEND','ON')
      CALL PSETI('LEGEND_COLUMN_COUNT',10)
      CALL PSETR('LEGEND_TEXT_MAXIMUM_HEIGHT',0.5)
      CALL PSETR('LEGEND_BOX_Y_LENGTH',4.5)
      CALL PSETC('LEGEND_DISPLAY_TYPE','DISJOINT')

! Create the title text lines
!-----------------------------
      CALL PSETR('TEXT_REFERENCE_CHARACTER_HEIGHT',1.7)
      CALL PSETR('TEXT_REAL_1',zmin)
      CALL PSETR('TEXT_REAL_2',zmax)
      CALL PSETR('TEXT_REAL_3',zmean)
      CALL PSETC('TEXT_CHARACTER_1',TRIM(ctitle))
      IF ( .not.l_hov_lat  .and. (TRIM(MODE) == 'iasi' .or. TRIM(MODE) == 'airs') ) THEN
        CALL PSETC('TEXT_CHARACTER_2',TRIM(ctitle2_hsris))
      ELSE
        CALL PSETC('TEXT_CHARACTER_2',TRIM(ctitle2))
      ENDIF
      CALL PSETC('TEXT_CHARACTER_3',TRIM(ctitle3))
      CALL PSETC('TEXT_CHARACTER_4',TRIM(ctitle4))
 
      CALL PSETI('TEXT_LINE_COUNT',5)
      CALL PSETC('TEXT_LINE_1','<@TEXT_CHARACTER_1@')
      CALL PSETC('TEXT_LINE_2','<@TEXT_CHARACTER_2@')
      CALL PSETC('TEXT_LINE_3','<@TEXT_CHARACTER_3@')
      CALL PSETC('TEXT_LINE_4','<@TEXT_CHARACTER_4@')
      CALL PSETC('TEXT_LINE_5', '<M>in:   @TEXT_REAL_1@ '//&
                                '         '              //&
                                '<M>ax:   @TEXT_REAL_2@ '//&
                                '         '              //&
                                '<M>ean:   @TEXT_REAL_3@')

      CALL PTEXT


! setting and plotting of X axis
!-------------------------------

  CALL PSETC('AXIS_TYPE','DATE')
  CALL PSETC('AXIS_DATE_TYPE','DAYS')
  CALL PSETC('AXIS_HOURS_LABEL','OFF')
  CALL PSETC('AXIS_YEARS_LABEL','OFF')
  CALL PSETC('AXIS_DAYS_LABEL','ON')
  CALL PSETC('AXIS_DAYS_LABEL','NUMBER')
  CALL PSETC('AXIS_GRID','OFF')
  CALL PSETC('AXIS_ORIENTATION','HORIZONTAL')
  CALL PSETC('AXIS_POSITION','BOTTOM')
  CALL PSETC('AXIS_DATE_MIN_VALUE',cstart)
  CALL PSETC('AXIS_DATE_MAX_VALUE',cend)
  CALL PSETC('AXIS_TICK','ON')
  CALL PSETR('AXIS_TICK_INTERVAL',1.0)
  CALL PSETC('AXIS_TICK_LABEL_FIRST','ON')
  CALL PSETC('AXIS_TITLE','ON')
  CALL PSETI ('AXIS_LINE_THICKNESS',1)

  CALL PSETC('AXIS_LINE','ON')
  CALL PSETI('AXIS_LINE_THICKNESS',4)
  CALL PSETI('AXIS_TICK_THICKNESS',4)
  CALL PSETC('AXIS_TITLE','OFF')
  CALL PSETR('AXIS_DAYS_LABEL_HEIGHT',0.30)

  CALL PAXIS

! setting and plotting of y left axis
! (right axis is plotted after field because of griding lines
!-------------------------------------------------------------

      CALL PSETC('PAGE_ID_LINE','OFF')
      CALL PSETC('AXIS_ORIENTATION','VERTICAL')
      CALL PSETC('AXIS_POSITION','LEFT')

! Levels are in Km (not hPa)
!-------------------------------------------------------
      IF ( .not.l_hov_lat .and. TRIM(mode) == 'gpsro') THEN
        CALL PSETR('AXIS_MAX_VALUE',yval_plot(nyvals+1))
        CALL PSETR('AXIS_MIN_VALUE',yval_plot(1))
    	CALL PSETC('AXIS_TITLE_TEXT','Impact height')
      ELSEIF ( .not.l_hov_lat .and. (TRIM(mode) == 'iasi' .OR. TRIM(mode) == 'airs') ) THEN
        CALL PSETR('AXIS_MAX_VALUE',REAL(nyval_hsris(jplot)))
        CALL PSETR('AXIS_MIN_VALUE',1)
        CALL PSETR('AXIS_TITLE_HEIGHT',0.25)
        CALL PSETC('AXIS_TITLE_TEXT','Channels')
      ELSE
        CALL PSETR('AXIS_MIN_VALUE',yval_plot(nyvals+1))
        CALL PSETR('AXIS_MAX_VALUE',yval_plot(1))
        CALL PSETC('AXIS_TITLE_TEXT',TRIM(cyaxis))
      ENDIF

      CALL PSETC('AXIS_TYPE','REGULAR')
      IF ( .not.l_hov_lat .and. (TRIM(mode) == 'iasi' .OR. TRIM(mode) == 'airs') ) THEN
        CALL PSETC ('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
        CALL PSET1C('AXIS_TICK_LABEL_LIST',yval_plot_chan, nyval_hsris)
        CALL PSETR('AXIS_TICK_LABEL_HEIGHT',0.20)
        CALL PSETC('AXIS_TICK_LABEL_FIRST','ON')
        CALL PSETC('AXIS_TICK_LABEL_POSITION','INTER_TICK')
      ELSE
        CALL PSETC('AXIS_TICK_LABEL_FIRST','ON')
        CALL PSETR('AXIS_TICK_LABEL_HEIGHT',0.30)
        CALL PSETC('AXIS_TICK_LABEL_FIRST','OFF')
      ENDIF
      
      IF(l_hov_lat) THEN
        CALL PSETR('AXIS_TICK_INTERVAL',dlat_h)
        CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',4)
      ENDIF

      IF(.not.l_hov_lat) THEN
        CALL PSETR('AXIS_TICK_INTERVAL',1.)
        CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',2)
      ENDIF

      CALL PSETC('AXIS_TITLE','ON')
!     CALL PSETC('AXIS_GRID','ON')
!     CALL PSETC('AXIS_GRID_COLOUR','BLACK')
!     CALL PSETI('AXIS_GRID_THICKNESS',1)
!     CALL PSETC('AXIS_GRID_LINE_STYLE','DASH')


      CALL PAXIS

! plot field
!-----------
      IF ( .not.l_hov_lat  .and. (TRIM(MODE) == 'iasi' .or. TRIM(MODE) == 'airs') ) THEN
        call pset2r('INPUT_FIELD',array_h,ndates,nyval_hsris(jplot))
      ELSE
        call pset2r('INPUT_FIELD',array_h,ndates,nyvals)
      ENDIF
      call psetc('INPUT_FIELD_ORGANIZATION','FITTED')
      CALL PSETC('CONTOUR_SHADE','ON')           
      CALL PSETC('CONTOUR','OFF')           
      CALL PSETC('CONTOUR_HILO','OFF')           
      CALL PSETC('CONTOUR_SHADE_TECHNIQUE','CELL_SHADING')
      CALL PSETR('CONTOUR_REFERENCE_LEVEL',0.)
      CALL PSETC('CONTOUR_LEVEL_SELECTION_TYPE','LEVEL_LIST')          

  IF (.not.l_contour_list) THEN

      IF (cmin == -99.) THEN
         IF (LAutoScale) THEN
            IF (LAutoScale_Soft) THEN
               DO level=1,25
                  levels(level)=(-zcint*10.0)+((level-1)*zcint)
               ENDDO
               IF (levels(24) .lt. ZMAX2)  THEN
                  levels(24)=ZMAX2
                  levels(25)=ZMAX2+zcint
               ENDIF
               IF ( cfield_name .ne. 'number' ) THEN
                   IF ( levels(2) .gt. zmin2 ) THEN
                       levels(1)=zmin2-zcint
                       levels(2)=zmin2
                   ENDIF
               ELSE
                   levels(1)=1
               ENDIF
            ELSE
               ZCMIN=YMIN
               ZCINT=TICK
               DO level=1,25
             	   levels(level)=zcmin+zcint*(level-1)
               ENDDO
               if ( levels(2) .gt. zmin2 .and. cfield_name .ne. 'number') THEN
                   levels(1)=zmin2-zcint
                   levels(2)=zmin2
               ENDIF
               if ( levels(24) .lt. zmax2) THEN
                   levels(24)=zmax2
                   levels(25)=zmax2+zcint
               endif
            ENDIF
	        CALL PSET1R('CONTOUR_LEVEL_LIST', levels, 25)
            CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST',colours_n1,24)
            CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD','LIST')
            CALL PSETC ('LEGEND_DISPLAY_TYPE','CONTINUOUS')
         ELSE
            levels(1)=-1000.
            DO level=2,22
                levels(level)=(-zcint*10.0)+((level-2)*zcint)
            ENDDO
            levels(23)=1000.
	        CALL PSET1R('CONTOUR_LEVEL_LIST', levels, 23)
            CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST',colours1,22)
            CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD','LIST')
            CALL PSETC ('LEGEND_DISPLAY_TYPE','CONTINUOUS')
         ENDIF
         CALL PCONT
      ELSE
         IF ( LAutoSCale) THEN
            IF (LAutoScale_Soft) THEN
               DO level=1,25
                  levels(level)=zcmin+zcint*(level-1)
               ENDDO
               IF ( levels(24) .lt. ZMAX2 ) THEN
                  levels(24)=ZMAX2
                  levels(25)=ZMAX2+zcint
               ENDIF
               IF ( cfield_name .ne. 'number' ) THEN
                 if ( levels(2) .gt. zmin2 ) THEN
                   levels(1)=zmin2-zcint
                   levels(2)=zmin2
                 ENDIF
               ELSE
                 levels(1)=1
               ENDIF
            ELSE
               ZCMIN=YMIN
               ZCINT=TICK
               DO level=1,25
                  levels(level)=zcmin+zcint*(level-1)
               ENDDO
               if ( levels(2) .gt. zmin2 .and. cfield_name .ne. 'number') then
                  levels(1)=zmin2-zcint
                  levels(2)=zmin2
               endif
               if ( levels(24) .lt. zmax2) then
                  levels(24)=zmax2
                  levels(25)=zmax2+tick
               endif
            ENDIF
    	    CALL PSET1R('CONTOUR_LEVEL_LIST', levels, 25)
            CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST', colours_n1, 24)    
            CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD', 'LIST')
            CALL PSETC ('LEGEND_DISPLAY_TYPE','CONTINUOUS')
         ELSE
            DO level=1,22
               levels(level)=zcmin+zcint*(level-1)
            ENDDO
    	    CALL PSET1R('CONTOUR_LEVEL_LIST', levels, 22)
            CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST', colours2, 21)    
            CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD', 'LIST')
            CALL PSETC ('LEGEND_DISPLAY_TYPE','CONTINUOUS')
         ENDIF
         CALL PCONT
      ENDIF
  ENDIF

!ADE  IF (l_contour_list) THEN
!ADE      CALL PSETC('CONTOUR_LEVEL_SELECTION_TYPE','LEVEL_LIST')
!ADE      CALL PSET1R('CONTOUR_LEVEL_LIST',level,ncontours)
!ADE      CALL PSETC('CONTOUR_SHADE_MIN_LEVEL_COLOUR','BLUE')
!ADE      CALL PSETC('CONTOUR_SHADE_MAX_LEVEL_COLOUR','RED')
!ADE      CALL PSETC('CONTOUR_SHADE_COLOUR_DIRECTION','CLOCKWISE')
!ADE      CALL PCONT
!ADE  ENDIF

  IF (l_contour_list) THEN
      CALL PSET1R('CONTOUR_LEVEL_LIST',contour,ncontours)
      CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD','LIST')
      CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST',clist,ncontours)
      CALL PCONT
  ENDIF

! setting and plotting of right y-axis
!-------------------------------------

      CALL PSETC('PAGE_ID_LINE','OFF')
      CALL PSETC('AXIS_ORIENTATION','VERTICAL')
      CALL PSETC('AXIS_TYPE','REGULAR')

! Levels are in Km (not hPa)
!-------------------------------------------------------      
      IF (.not.l_hov_lat .and. TRIM(mode) == 'gpsro') THEN
        CALL PSETR('AXIS_MAX_VALUE',yval_plot(nyvals+1))
        CALL PSETR('AXIS_MIN_VALUE',yval_plot(1))
      ELSEIF (.not.l_hov_lat .and. (TRIM(MODE) == 'iasi' .OR. TRIM(MODE) == 'airs') ) THEN
        CALL PSETR('AXIS_MAX_VALUE',REAL(nyval_hsris(jplot)))
        CALL PSETR('AXIS_MIN_VALUE',1)
        CALL PSETC ('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
        CALL PSET1C('AXIS_TICK_LABEL_LIST',yval_plot_chan_Idx, nyval_hsris)
        CALL PSETR('AXIS_TITLE_HEIGHT',0.25)
        CALL PSETC('AXIS_TITLE_TEXT','Channels index')
      ELSE
        CALL PSETR('AXIS_MIN_VALUE',yval_plot(nyvals+1))
        CALL PSETR('AXIS_MAX_VALUE',yval_plot(1))
      ENDIF

      IF(l_hov_lat) THEN
        CALL PSETR('AXIS_TICK_INTERVAL',dlat_h)
        CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',4)
      ENDIF

      IF(.not.l_hov_lat) THEN
        CALL PSETR('AXIS_TICK_INTERVAL',1.)
        CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',2)
      ENDIF

      IF ( .not.l_hov_lat .and. (TRIM(MODE) == 'iasi' .OR. TRIM(MODE) == 'airs') ) THEN
        CALL PSETR('AXIS_TICK_LABEL_HEIGHT',0.20)
        CALL PSETC('AXIS_TICK_LABEL_FIRST','ON')
        CALL PSETC('AXIS_TITLE','ON')
      ELSE
        CALL PSETR('AXIS_TICK_LABEL_HEIGHT',0.30)
        CALL PSETC('AXIS_TICK_LABEL_FIRST','OFF')
        CALL PSETC('AXIS_TITLE','OFF')
      ENDIF
      CALL PSETC('AXIS_GRID','ON')
      CALL PSETC('AXIS_GRID_COLOUR','BLACK')
      CALL PSETI('AXIS_GRID_THICKNESS',1)
      CALL PSETC('AXIS_GRID_LINE_STYLE','SOLID')
      CALL PSETC('AXIS_POSITION','RIGHT')
      CALL PAXIS

! set new page
      CALL PNEW('PAGE')

 ENDDO


      RETURN
      END SUBROUTINE mag_hov

END PROGRAM sat_hov_plot
