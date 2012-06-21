PROGRAM sat_hov_plot

!-------------------------------------------------------------------------------
!
! Description:
!   Program to plot fields from netCDF hovmoeller file
!
!   - reads nerCDF file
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
!							do not have to be there at every time step 
!            20020831   Antje Dethof: Changes in subroutine in_hov_nc, so that
!                                     only requested fields and channels are read 
!                                     (not whole arrays).
!            20021031   Antje Dethof: Include modes temp and pwc.
!            20030205   Pauline Butterworth: include mode dmsp.
!            20030429   Jonathan Smith :  use of mod_sat_common added 
!===============================================================================
!
! Declarations:
!===============================================================================

! Module used:    
!-------------------------------------------------------------------------------

USE  mod_sat_common, ONLY : maxchan     ! maximal number of channels/levels for one single measurement

! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  IMPLICIT NONE

! 1. Variables for grid specification
!-------------------------------------------------------------------------------
  INTEGER, PARAMETER  :: iundef=-9999
  REAL, PARAMETER     :: rundef=-9999.


  INTEGER, PARAMETER  :: &
    maxfields=7,&!
    maxlev=20    ! maximum number of contour levels 

! 2. Namelist variables 
!-------------------------------------------------------------------------------
  INTEGER :: &
    nlat_h       ,&! number of latitudes in hovmoeller file
    nfields      ,&! number of fields to plot
    ncontours    ,&! number of contour levels to plot if l_contour_list=true
    nselect      ,&! number of channels/levels to treat
    isel_chan(maxchan)=0  ,&! list of channels/levels to treat
    date_start   ,&! first date to plot
    date_end     ,&! last date to plot
    delt           ! time increment in hours

  CHARACTER (LEN=240):: &
    class        ,&! experiment class (e4,od,rd)
    file_nc1=""  ,&! fb input file or ECMA file
    file_nc2=""  ,&! fb input file or ECMA file
    cfieldname(maxfields)=" "  ,&! selected fields
    cfieldname_in(maxfields)=" "  ,&! selected fields / input
    cfieldname2(maxfields)=" " ,&! selected fields
    cfieldname_stdv(maxfields)=" "  ,&! selected fields
    cfieldname_cor(maxfields)=" "     ! selected fields

  CHARACTER (LEN=10):: ctem,mode
  CHARACTER (LEN=2):: clev  
  CHARACTER (LEN=7):: ctop,cbot
  CHARACTER (LEN=19):: cstart, cend
  CHARACTER (LEN=40):: csat_qc(maxchan)=" "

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
    yy1,mm1,dd1,hh1        ,&! start date
    yy2,mm2,dd2,hh2        ,&! end date
    dtime,ndates,i,j,ierr

  INTEGER, ALLOCATABLE :: &
    nsum(:)

  REAL, ALLOCATABLE ::  &    
    array(:,:,:,:)  ,&! all data fields as (lat,lon,channels,field)
    array2(:,:,:,:) ,&! all data fields as (lat,lon,channels,field)
    array_glob(:,:)   ! array for global means (channels,time)

  REAL :: &
    default, default2, zmin,zmax,zmean,pres_bb,pres_tt ,&
    dlat_h        !latitude resolution of hovmoeller file

  REAL, ALLOCATABLE ::  &    
    lat(:)      ,&! latitude values
    lat_plot(:) ,&! latitude values
    chan_plot(:) ,&! latitude values
    contour(:),&
    pres_t(:),pres_b(:)

  CHARACTER (LEN=100):: ctitle=" ",ctitle1=" ", ctitle2=" ", ctitle3=" ",&
                       ctitle4=" ",ctext=" ",ctext_h
  CHARACTER (LEN=2) :: cdummy
  CHARACTER (LEN=50):: cdummy2
  CHARACTER (LEN=40):: chpres=""
  CHARACTER (LEN=10):: cdate_start, cdate_end

  LOGICAL, ALLOCATABLE :: &
    mask_chan(:)

! 4. Variables for plotting
!-------------------------------------------------------------------------------
  INTEGER   ::  ichan,jf,iana,ifg,iobs
  INTEGER   ::  ii, ist, ien

  REAL      :: &
    cmin=-99.,cint=-99.         ,&!
    cint_1(maxchan)=-99.   ,&! contour interval (for field 1 = number)
    cint_2(maxchan)=-99.   ,&! contour interval (for field 2 = obs)
    cint_3(maxchan)=-99.   ,&! contour interval (for field 3 = fg dep)
    cint_4(maxchan)=-99.   ,&! contour interval (for field 4 = fg dep in %)
    cint_5(maxchan)=-99.   ,&! contour interval (for field 5 = an dep)
    cint_6(maxchan)=-99.   ,&! contour interval (for field 6 = an dep in %)
    cint_7(maxchan)=-99.   ,&! contour interval (for field 7 = bcor)
    cmin_1(maxchan)=-99.   ,&! minimum value for field 1 (=-99. if +/- plot)
    cmin_2(maxchan)=-99.   ,&! minimum value for field 2 (=-99. if +/- plot)
    cmin_3(maxchan)=-99.   ,&! minimum value for field 3 (=-99. if +/- plot)
    cmin_4(maxchan)=-99.   ,&! minimum value for field 4 (=-99. if +/- plot)
    cmin_5(maxchan)=-99.   ,&! minimum value for field 5 (=-99. if +/- plot)
    cmin_6(maxchan)=-99.   ,&! minimum value for field 6 (=-99. if +/- plot)
    cmin_7(maxchan)=-99.   ,&! minimum value for field 7 (=-99. if +/- plot)
    fac(maxfields)=1.      ,&! scaling factor for plotting
    contour_1(maxlev)=0.   ,&!countour levels for plotting (field 1)
    contour_2(maxlev)=0.   ,&!countour levels for plotting (field 2)
    contour_3(maxlev)=0.   ,&!countour levels for plotting (field 3)
    contour_4(maxlev)=0.   ,&!countour levels for plotting (field 4)
    contour_5(maxlev)=0.   ,&!countour levels for plotting (field 5)
    contour_6(maxlev)=0.   ,&!countour levels for plotting (field 6)
    contour_7(maxlev)=0.     !countour levels for plotting (field 7)

  CHARACTER (LEN=20):: &
    cunit=" ",cunit_h=" "


  NAMELIST /input/mode,file_nc1,file_nc2,dlat_h
  NAMELIST /selection/nselect,isel_chan,nfields,cfieldname
  NAMELIST /dates/date_start,date_end,delt
  NAMELIST /plot/l_hov_lat,l_contour_list,cint_1,cint_2,cint_3,cint_4,cint_5,cint_6,cint_7,&
           cmin_1,cmin_2,cmin_3,cmin_4,cmin_5,cmin_6,cmin_7,&
           ncontours,contour_1,contour_2,contour_3,contour_4,contour_5,contour_6,contour_7, &
           ctext,fac,cunit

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

  cfieldname2=cfieldname
  cfieldname_in=cfieldname

  nlat_h= 180/2.5

  iobs=0
  ifg=0
  iana=0
  DO jf=1,nfields
     IF(cfieldname(jf) == 'obs') iobs=jf
     IF(cfieldname(jf) == 'per_fg_dep') ifg=jf
     IF(cfieldname(jf) == 'per_an_dep') iana=jf
  ENDDO
  IF (ifg  /= 0 .and. iobs == 0) STOP 'Select per_fg_dep AND obs to calculate percentages!!'
  IF (iana /= 0 .and. iobs == 0) STOP 'Select per_an_dep AND obs to calculate percentages!!'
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
  ALLOCATE(array(nlat_h,nselect,ndates,nfields))
  ALLOCATE(pres_t(nselect))
  ALLOCATE(pres_b(nselect))

  ALLOCATE(lat(nlat_h))

  lat(:)=0.
  pres_t(:)=0.;pres_b(:)=0.

  CALL in_hov_nc(file_nc1                                             ,&
                 maxchan,nlat_h,nselect,isel_chan,nfields,cfieldname  ,&
                 date_start,date_end,ndates,delt                       ,&
                 satellite,sensor                                     ,&
                 array,default,lat,pres_t,pres_b           ,&
                 ctitle,csat_qc)

  default=default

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
      WRITE(clev,'(I2.2)') ichan

      pres_tt=pres_t(i)/100.
      pres_bb=pres_b(i)/100.
      WRITE(ctop,'(F7.2)') pres_tt
      WRITE(cbot,'(F7.2)') pres_bb
      chpres=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' hPa'
      print*,'chpres ',chpres

      SELECT CASE(mode)
      CASE('o3','temp','pwc')
        WRITE(cdate_end,'(i10)') date_end
        WRITE(cdate_start,'(i10)') date_start
        ctext=TRIM(ctext)//', Data Period = '//cdate_start//' - '//cdate_end
      END SELECT

      DO jf=1,nfields

!set min values and intervals
!-------------------------------
        IF (cfieldname_in(jf) == 'number') THEN
          cmin = cmin_1(ichan)
          cint = cint_1(ichan)
          contour(:)=contour_1(1:ncontours)
        ELSEIF (cfieldname_in(jf) == 'obs') THEN
          cmin = cmin_2(ichan)
          cint = cint_2(ichan)
          contour(:)=contour_2(1:ncontours)
        ELSEIF (cfieldname_in(jf) == 'fg_dep') THEN
          cmin = cmin_3(ichan)
          cint = cint_3(ichan)
          contour(:)=contour_3(1:ncontours)
        ELSEIF (cfieldname_in(jf) == 'per_fg_dep') THEN
          cmin = cmin_4(ichan)
          cint = cint_4(ichan)
          contour(:)=contour_4(1:ncontours)
        ELSEIF (cfieldname_in(jf) == 'an_dep') THEN
          cmin = cmin_5(ichan)
          cint = cint_5(ichan)
          contour(:)=contour_5(1:ncontours)
        ELSEIF (cfieldname_in(jf) == 'per_an_dep') THEN
          cmin = cmin_6(ichan)
          cint = cint_6(ichan)
          contour(:)=contour_6(1:ncontours)
        ELSEIF (cfieldname_in(jf) == 'bcor') THEN
          cmin = cmin_7(ichan)
          cint = cint_7(ichan)
          contour(:)=contour_7(1:ncontours)
        ENDIF

        PRINT*, 'CONTOUR',cmin,cint,contour(1:ncontours)

! make up plot titles
!---------------------
        cunit_h=cunit
        if (cfieldname(jf)(1:6) == 'Number') cunit_h=" "
        if (cfieldname(jf)(1:4) == 'Mean') cunit_h="[%]"

        SELECT CASE(mode)
        CASE('geos')
          ctitle1=TRIM(ctitle)
          ctitle2=TRIM(cfieldname(jf))//' '//cunit_h
          write(cdummy,'(I2.2)') ichan
          ctitle3='Channel = '//cdummy
          cdummy2=""
          IF (TRIM(csat_qc(i)) /= "basic") cdummy2=TRIM(csat_qc(i))
          IF (satellite >= 50 .and. satellite < 60) THEN
             IF(ichan == 1) ctitle3='Channel = WV'
             IF(ichan == 2) ctitle3='Channel = IR'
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
 
        CASE('noaa','dmsp')
          ctitle1=TRIM(ctitle)
          ctitle2=TRIM(cfieldname(jf))//' '//cunit_h
          write(cdummy,'(I2.2)') ichan
          ctitle3='Channel = '//cdummy
          ctitle2=TRIM(ctitle2)//'  '//TRIM(csat_qc(i))

        CASE('o3','pwc')
!ADE          cdummy2=""
!ADE          IF (LEN_TRIM(csat_qc) > 0 .and. csat_qc(1:5) /= 'basic') &
!ADE              cdummy2=' ('//TRIM(csat_qc)//')'
!ADE          ctitle2='Layer = '//clev//', '//TRIM(chpres)
!ADE          ctitle3=TRIM(cfieldname(jf))//' '//TRIM(cunit_h)//cdummy2
          cdummy2=""
          print*,'csat_qc(i),i ',csat_qc(i),i
          IF (TRIM(csat_qc(i)) /= "(basic QC)") cdummy2=TRIM(csat_qc(i))
          ctitle2='Layer = '//clev//', '//TRIM(chpres)
          ctitle3=TRIM(cfieldname(jf))//' '//TRIM(cunit_h)//cdummy2
          print*,'ctitle2 ',ctitle2
          print*,'ctitle3 ',ctitle3
          print*,'cdummy2 ',cdummy2
        CASE('temp')
          cdummy2=""
          print*,'csat_qc(i),i ',csat_qc(i),i
          IF (TRIM(csat_qc(i)) /= "(basic QC)") cdummy2=TRIM(csat_qc(i))
          ctitle2='Level = '//clev//', '//TRIM(ADJUSTL(ctop))//' hPa'
          ctitle3=TRIM(cfieldname(jf))//' '//TRIM(cunit_h)//cdummy2
          print*,'ctitle2 ',ctitle2
          print*,'ctitle3 ',ctitle3
          print*,'cdummy2 ',cdummy2
        CASE('amv_speed','amv_vd','amv_u','amv_v','amv_dir')
          cdummy2=""
!         ien=-1
!         ist=-1
!         DO ii = 1, ichan
!           ist=ien+2
!           ien=INDEX(csat_qc(ist:LEN_TRIM(csat_qc))//',',',')-2+ist
!         ENDDO
          IF (TRIM(csat_qc(i)) /= "basic") cdummy2=TRIM(csat_qc(i))
          ctitle2='Level = '//TRIM(chpres)
!         ctitle3=TRIM(cfieldname(jf))//' '//TRIM(cunit_h)//'  ('//csat_qc(ist:ien)//')'
          ctitle3=TRIM(cfieldname(jf))//' '//TRIM(cunit_h)//'  ('//TRIM(cdummy2)//')'
        END SELECT
        ctitle4=TRIM(ctext)


!call plotting prog 
!-------------------
        CALL mag_hov(array(:,i,:,jf),lat_plot,l_hov_lat,l_contour_list  ,&
                     cmin,cint,default,ndates,nlat_h,ncontours,contour ,&
                     cstart,cend,ctitle,ctitle2,ctitle3,ctitle4)

      ENDDO
    ENDDO

    CALL PCLOSE
    DEALLOCATE(lat_plot)
  ENDIF

!-------------------------------------------------------------------------------
! Section 3.2: Plot a channel/level -time hovmoeller diagram
!-------------------------------------------------------------------------------
  IF (.not.l_hov_lat) THEN
    ALLOCATE(nsum(ndates))

    CALL POPEN

    ALLOCATE(chan_plot(nselect+1))
    ALLOCATE(array_glob(nselect,ndates))
    ALLOCATE(mask_chan(nselect))
    chan_plot(:)=0.
    array_glob(:,:)=0.

! set up y-axis values
!---------------------
    DO i=1,nselect
      chan_plot(i)=isel_chan(i)
    ENDDO
    chan_plot(nselect+1)=isel_chan(nselect)+1

    pres_tt=pres_t(1)/100.
    pres_bb=pres_b(nselect)/100.
    WRITE(ctop,'(F7.2)') pres_tt
    WRITE(cbot,'(F7.2)') pres_bb
    chpres=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' hPa'

    DO jf=1,nfields

      mask_chan(:)=.false.

! calculate global mean field from zonal means
!------------------------------------------------
      DO ichan=1,nselect
        nsum(:)=nlat_h
        mask_chan(ichan)=.true.

        DO j=1,ndates
          DO i=1,nlat_h
            IF(array(i,ichan,j,jf) /= default) array_glob(ichan,j) = array_glob(ichan,j) + &
                             array(i,ichan,j,jf)
! if a latitude band has only missing data values or if there are no obs 
! reduce number of sum of latitude bands by 1
            IF ((cfieldname(jf)(1:6) == 'Number' .and. array(i,ichan,j,jf) == 0) .or. &
                 array(i,ichan,j,jf) == default) THEN
                 nsum(j) = nsum(j) - 1
            ENDIF
          ENDDO
        ENDDO

!normalize fields
!-----------------
        IF (cfieldname(jf)(1:6) /= 'Number') THEN       
          WHERE(nsum > 0) 
            array_glob(ichan,:) = array_glob(ichan,:)/REAL(nsum(:))
          ELSEWHERE
            array_glob(ichan,:) = default
          ENDWHERE
        ENDIF
      ENDDO

!set levels that have not been selected to default
!-----------------------------------------------------
      DO i=1,nselect  
        IF(.not.mask_chan(i)) array_glob(i,:)=default
      ENDDO

!set min values and itervals
!---------------------------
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
      ENDIF

! make up plot titles
!---------------------
     cunit_h=cunit
     if (cfieldname(jf)(1:6) == 'Number') cunit_h=" "
     if (cfieldname(jf)(1:4) == 'Mean') cunit_h="[%]"
     if (cfieldname(jf)(1:5) == 'Zonal') &
        cfieldname(jf)='Global'//cfieldname(jf)(6:LEN_TRIM(cfieldname(jf)))

     cdummy2=""
     SELECT CASE(mode)
     CASE('geos')
       ctitle1=TRIM(ctitle)
       ctitle2=TRIM(cfieldname(jf))//' '//cunit_h
       IF(ichan == 1) ctitle3='Channel = WV'
       IF(ichan == 2) ctitle3='Channel = IR'
     CASE('noaa','dmsp')
       write(cdummy,'(I2.2)') ichan
       ctitle=TRIM(ctitle)//', Level '//TRIM(cdummy)
       ctitle2=TRIM(cfieldname(jf))//' '//cunit_h
       ctitle3='Channel = '//cdummy
     CASE('o3','pwc')
       IF (LEN_TRIM(csat_qc(1)) > 0 .and. csat_qc(1)(1:5) /= 'basic') &
          cdummy2=' ('//TRIM(csat_qc(1))//')'
       ctitle2='Layer = All, '//TRIM(chpres)
       ctitle3=TRIM(cfieldname(jf))//' '//TRIM(cunit_h)//TRIM(cdummy2)
     END SELECT
     ctitle4=TRIM(ctext)

!call plotting prog 
!-------------------
       CALL mag_hov(array_glob,chan_plot,l_hov_lat,l_contour_list       ,&
                    cmin,cint,default,ndates,nselect,ncontours,contour ,&
                    cstart,cend,ctitle,ctitle2,ctitle3,ctitle4)

       ENDDO

    CALL PCLOSE
    DEALLOCATE(chan_plot)
  ENDIF

CONTAINS

!------------------------------------------------------------------------------
SUBROUTINE in_hov_nc(file_nc                                        ,&
                     maxchan,nlat_h,nselect,isel,nfields,cfieldname ,&
                     date_start,date_end,ndates,delt                 ,&
                     satellite,sensor                               ,&
                     array,default,lat,pres_t,pres_b     ,&
                     ctitle,csat_qc)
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
!			 20020831  Antje Dethof        Changed reading sections to read 
!										   only the selected data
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
    maxchan,nlat_h,nselect,isel(nselect),nfields, &!
    ndates,delt,date_start,date_end

  CHARACTER (LEN=*), INTENT(IN):: file_nc   !file name

  CHARACTER (LEN=*), INTENT(INOUT) :: &
    cfieldname(nfields)    ! long_name of field to select

  CHARACTER (LEN=80), INTENT(OUT)  ::  ctitle
  CHARACTER (LEN=40), INTENT(OUT)  ::  csat_qc(nselect)

  REAL, INTENT(OUT)     ::  &
     array(nlat_h,nselect,ndates,nfields)  ,&
     lat(nlat_h)    ,&
     default  ,&
     pres_t(nselect),pres_b(nselect)

  INTEGER, INTENT(OUT) :: &
    satellite,sensor

! 2. Local variables
!-------------------------------------------------------------------------------
  INTEGER       :: &
    varid_field(nfields)         ,&!
    ind_chan(nselect)            ,&!
    yy1,mm1,dd1,hh1              ,&!
    yy2,mm2,dd2,hh2              ,&!
    indobs,indfg,indana          ,&!
    ierr

  LOGICAL  :: lana_fg

  CHARACTER (LEN=80):: &
    cfieldname_h(nfields)  ,&! long_name of field to select
    cdum_name1=" "  ,&! selected fields
    cdum_name2=" "    ! selected fields

  INTEGER    ::  &
    ival1(maxchan)     
 
  INTEGER :: &
    index       ,&! array to hold the time index relative to date_start        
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
    csat_qc_all ,&! text of satQC for all channels
    text1

  CHARACTER, DIMENSION(:), ALLOCATABLE :: &
    text    ! character data area

  REAL :: &
    factor       ,&
    miss_nc   ,&! default value in netCDF file
    rval1 ,&
    rval2(100)

  REAL, DIMENSION(:,:), ALLOCATABLE :: &
    data

  REAL, DIMENSION(:,:,:,:), ALLOCATABLE :: &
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
  lana_fg=.false.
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
    ELSEIF (attnam == 'QC_per_chan') THEN
      IF (attlen > 250) STOP "increase length of csat_qc_all string"
      csat_qc_all=text1(1:attlen)
      PRINT *,csat_qc
    ELSEIF (attnam == 'levels') THEN
      ierr=0
      DO i=1,nselect
        DO k=1,attlen
           IF (isel(i) == ival1(k)) THEN
               ind_chan(i) = k
               PRINT *,'Channel ',isel(i),'  found in netCDF file'
           ENDIF
        ENDDO
      ENDDO
      IF (MINVAL(ind_chan) < 0) THEN
         PRINT *, 'Channels In netCDF : ',ival1(1:attlen)
         PRINT *, 'Channels required  : ',isel(1:nselect)
         STOP 'I stop'
      ENDIF
!ADE    ELSEIF (attnam == 'date_start' ) THEN
!ADE       IF (date_start < ival1(1)) THEN
!ADE         PRINT*, 'Requested date earlier than initial date',date_start,ival1(1)
!ADE         STOP
!ADE       ENDIF
!ADE    ELSEIF (attnam == 'date_end' .and. date_end > ival1(1)) THEN
!ADE       PRINT*, 'Date later than last date',date_end,ival1(1)
!ADE       STOP
    ELSEIF (attnam == 'time_increment'.and. delt /= ival1(1)) THEN
       PRINT*, 'Wrong time increment in netCDF file grid',ival1(1),delt
       STOP
    ELSEIF (attnam == 'title') THEN
       WRITE(ctitle,'(a)') text1(1:attlen)
    ENDIF
  ENDDO

!-------------------------------------------------------------------------------
! Section 1a: get info on satQC applied for each channel
!-------------------------------------------------------------------------------
  ! for meteosat: length of QC comment is 15+comma
  IF (sensor == 20) ioffset=16
  ! for goes : length of QC comment is 11+comma
  IF (sensor == 21 .or. sensor == 22) ioffset=12
  ! for noaa,dmsp : length of QC comment is 5+comma
  IF (sensor == 0 .OR. sensor == 1 .OR.  &
      sensor == 3 .OR. sensor == 4 .OR. sensor == 6 ) ioffset=6
  ! noaa SSU, basic qc only
  IF (sensor == 2 ) ioffset=9
  ! for o3,pwc,temp : length of QC comment is 8+comma
  IF (TRIM(mode) == 'o3' .or. TRIM(mode) == 'pwc' .or.TRIM(mode) == 'temp') ioffset=9

  DO i=1,nselect
     j=(ind_chan(i)-1)*ioffset+1
     k=(ind_chan(i)-1)*ioffset+(ioffset-1)
     csat_qc(i)='('//csat_qc_all(j:k)//')'
     PRINT *,'iselect :',i,ind_chan(i),j,k,csat_qc(i)
  ENDDO

!-------------------------------------------------------------------------------
! Section 2: get variable names, their types and their shapes.
!-------------------------------------------------------------------------------
  varsize_lat =-1
  varsize_lev =-1

  varid_field(:)=-1

  varid_loop: DO i=1,nvars

    varid=i
    iret=nf_inq_var(ncid,varid,varnam,vartyp,nvdims,vdims,nvatts)
    IF(iret /= nf_noerr) CALL check_err(iret)

!-------------------------------------------------------------------------------
! Section 2a: get info about the dimension
!-------------------------------------------------------------------------------
    iret=nf_inq_var(ncid,varid,varnam,vartyp,nvdims,vdims,nvatts)
!    PRINT*,ncid,varid,varnam,vartyp,nvdims,vdims,nvatts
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
          IF (attlen > 100 ) STOP 'problem ival1: attlen larger nchan'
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
               IF (isel(ii) == k) pres_t(ii) = rval2(k)
            ENDDO
          ENDDO
        ELSEIF (attnam == 'level_bot') THEN
          ierr=0
          DO ii=1,nselect
            DO k=1,attlen
               IF (isel(ii) == k) pres_b(ii) = rval2(k)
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
      IF (nvdims /= 3 ) STOP 'Wrong number of dimension of hov field arrays'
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
            lana_fg=.true.
            varid_field(jf)=varid
            cfieldname_h(jf)='Mean First Guess Departure'
         ELSEIF(cfieldname(jf) == 'per_an_dep' .and. varnam == 'an_dep' ) THEN
            lana_fg=.true.
            varid_field(jf)=varid
            cfieldname_h(jf)='Mean Analysis Departure'
         ENDIF
      ENDDO

    ENDIF

  ENDDO varid_loop

! check if all needed field are there, assign long names to output cfieldname
  indana=0
  indfg=0
  IF (lana_fg) THEN
     indobs=-1
  ELSE
     indobs=0
  ENDIF
  DO jf=1,nfields
     PRINT *,'Requested field : ',TRIM( cfieldname(jf) ),varid_field(jf)
     IF(lana_fg .and. cfieldname(jf) == 'obs') indobs=jf
     IF(cfieldname(jf) == 'per_fg_dep') indfg=jf
     IF(cfieldname(jf) == 'per_an_dep') indana=jf
     cfieldname(jf)=TRIM(cfieldname_h(jf))
  ENDDO

  IF (MINVAL(varid_field) < 0) THEN
     PRINT *, 'Not all fields found in netCDF file, please check !'
     PRINT *, 'fields required  : ',isel(1:nselect),cfieldname(1:nfields)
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
        index=dstart/delt+1
        index=dstart/delt+1
        IF(index >= 1 .AND. index <= ndates) THEN
            IF( index_s == 0 ) index_s = i
            index_e = i
        ENDIF
     ENDDO
     IF (index_s==0 .AND. index_e==0) THEN
       PRINT*,'IN_HOV_NC: No data in netcdf file for selected time period.'
       PRINT*,'No plot produced.'
       CALL EXIT(1)
     ENDIF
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
  ALLOCATE(count(3))
  ALLOCATE(start(3))
  ALLOCATE(array_in(varsize_lat,nselect,count_t,nfields))
  ALLOCATE ( data(varsize_lat,count_t) )

  DO ichan=1,nselect
     print*,'ichan',ichan
     start(1)=1
     start(2)=ind_chan(ichan)
     start(3)=start_t

     count(1)=varsize_lat
     count(2)=1           
     count(3)=count_t

!  read all channels of requested field for selected channels
     DO jf=1,nfields
        PRINT *,'Read field: ',TRIM(cfieldname(jf)),varid_field(jf)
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
        ENDIF
        print*,'FACTOR ',factor

        array_in(:,ichan,:,jf) =  data(:,:)

! Scaling for plotting
        WHERE(array_in(:,ichan,:,jf) /= miss_nc) &
              array_in(:,ichan,:,jf) = array_in(:,ichan,:,jf) * factor

        zmin=MINVAL(array_in(:,ichan,:,jf),  &
               MASK=array_in(:,ichan,:,jf) /= miss_nc)
        zmax=MAXVAL(array_in(:,ichan,:,jf),  &
               MASK=array_in(:,ichan,:,jf) /= miss_nc)

        PRINT *,'   min/max of fac*field: ',zmin,zmax

     ENDDO
  ENDDO
  DEALLOCATE(count)
  DEALLOCATE(start)
  DEALLOCATE(data)

!print*,'fields read'
!print*,'indana ',indana
!print*,'indfg',indfg
!-------------------------------------------------------------------------------
! Section 4: calculate % of fg_departure and ana departure
!-------------------------------------------------------------------------------
  IF (lana_fg) THEN

     IF(indana > 0) &
       WHERE (array_in(:,:,:,indana) /= default .and.                          &
              array_in(:,:,:,indobs) /= default .and. array_in(:,:,:,indobs) /=0.) &
         array_in(:,:,:,indana) = array_in(:,:,:,indana)/array_in(:,:,:,indobs)*100.

     IF(indfg  > 0)  &
       WHERE (array_in(:,:,:,indfg) /= default .and.                          &
              array_in(:,:,:,indobs) /= default .and. array_in(:,:,:,indobs) /=0.) &
         array_in(:,:,:,indfg) = array_in(:,:,:,indfg)/array_in(:,:,:,indobs)*100.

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
  array(:,:,:,:) = 1.e20         
  IF(ndates == varsize_t .AND. date_start == times_in(1) .AND. &
                               date_end   == times_in(varsize_t)) THEN
     array(:,:,:,:) = array_in(:,:,:,:)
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
     index=dstart/delt+1
     IF(index >= 1 .AND. index <= ndates) THEN
        array(:,:,index,:) = array_in(:,:,ii,:)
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

SUBROUTINE mag_hov(array,yval_plot,l_hov_lat,l_contour_list          ,&
                   cmin,cint,defo,ndates,nyvals,ncontours,contour ,&
                   cstart,cend,ctitle,ctitle2,ctitle3,ctitle4)
!-------------------------------------------------------------------------------
!
! Description:
! plots a histogram plot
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

  CHARACTER(LEN=*),INTENT(IN) :: ctitle,ctitle2,ctitle3,ctitle4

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
    i,j,nlev1,num_valid

  INTEGER, ALLOCATABLE :: &
    lev_neg(:) ,&
    lev_pos(:)

  REAL :: &
    array_h(ndates,nyvals),data(ndates,nyvals)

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
!   REAL, PARAMETER :: px = 21.0
!   REAL, PARAMETER :: py = 29.7
    REAL, PARAMETER :: xoffy = 0.0          ! Offset of each plot
    REAL, PARAMETER :: yoffx = 0.0
    REAL :: psubx, psuby, xpos, ypos

    INTEGER         :: IMAR(30)

    DATA IMAR/30*18/
    CHARACTER (LEN=80):: clist(20)

    SELECT CASE(mode)
    CASE('o3','temp','pwc')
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
    CASE('geos','noaa','dmsp')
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
     CASE('amv_speed','amv_vd','amv_u','amv_v','amv_dir')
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
      PRINT*, 'Undefined mode'
      CALL EXIT(1)
    END SELECT


!-------------------------------------------------------------------------------
! Begin Subroutine mag_hov  
!-------------------------------------------------------------------------------

    cyaxis='Layer'
    IF(l_hov_lat) cyaxis='Latitude'
    DO i=1,ndates
    DO j=1,nyvals
      array_h(i,j)=array(j,i)
    ENDDO
    ENDDO

    PRINT *,'mag_hov field to plot   : ',TRIM(ctitle)
    PRINT *,'mag_hov field to plot   : ',TRIM(ctitle2)
    PRINT *,'mag_hov field to plot   : ',TRIM(ctitle3)
    PRINT *,'mag_hov field to plot   : ',TRIM(ctitle4)
    PRINT *,'mag_hov contour int/min : ',cint, cmin
    IF (cint < 0.) THEN
       PRINT *,'field not plotted cint < 0.  , cint=',cint
       RETURN
    ENDIF
    nplot=nplot+1
    PRINT *,'MAGPLT call ',nplot

! get minmax of field
    mask_h(:,:)=.true.
    WHERE (array_h == defo) mask_h=.false.
    zmin=MINVAL(array_h,MASK=mask_h)
    zmax=MAXVAL(array_h,MASK=mask_h)
    data=1.
    zmean=SUM(array_h,MASK=mask_h)
    num_valid=SUM(data,MASK=mask_h)
    zmean=zmean/num_valid
    PRINT *,'MAGPLT min/max of field: ',zmin,zmax,zmean


!Initialise the MAGICS plot package
!-----------------------------------

    IF (nplot == 1) THEN
      CALL PSETR('SUPER_PAGE_X_LENGTH',px)
      CALL PSETR('SUPER_PAGE_Y_LENGTH',py)

      CALL PSETC('PAGE_ID_LINE','OFF')
      CALL PSETC('PAGE_FRAME','OFF')
      CALL PSETC('PAGE_FRAME_COLOUR','BLACK')
      CALL PSETR('PAGE_X_LENGTH',px/nplotx)
      CALL PSETR('PAGE_Y_LENGTH',py/nploty)
      CALL PSETR('PAGE_X_POSITION',0.0)


      CALL PSETC('SUBPAGE_FRAME','ON')
      CALL PSETR('SUBPAGE_Y_POSITION',2.0)

      CALL PSETC('SUBPAGE_FRAME_COLOUR','BLACK')
      CALL PSETR('SUBPAGE_Y_LENGTH',16.5)

      CALL PSETC('LEGEND','ON')
      CALL PSETI('LEGEND_COLUMN_COUNT',10)
      CALL PSETR('LEGEND_TEXT_MAXIMUM_HEIGHT',0.5)
      CALL PSETR('LEGEND_BOX_Y_LENGTH',4.5)
      CALL PSETC('LEGEND_DISPLAY_TYPE','DISJOINT')
   ENDIF

! Create the title text lines
!-----------------------------
      CALL PSETR('TEXT_REFERENCE_CHARACTER_HEIGHT',1.7)
      CALL PSETR('TEXT_REAL_1',zmin)
      CALL PSETR('TEXT_REAL_2',zmax)
      CALL PSETR('TEXT_REAL_3',zmean)
      CALL PSETC('TEXT_CHARACTER_1',TRIM(ctitle))
      CALL PSETC('TEXT_CHARACTER_2',TRIM(ctitle2))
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
  CALL PSETC('AXIS_TICK','OFF')
  CALL PSETR('AXIS_TICK_INTERVAL',1.0)
  CALL PSETC('AXIS_TICK_LABEL_FIRST','ON')
  CALL PSETC('AXIS_TITLE','ON')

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

      CALL PSETR('AXIS_MIN_VALUE',yval_plot(nyvals+1))
      CALL PSETR('AXIS_MAX_VALUE',yval_plot(1))
      CALL PSETC('AXIS_TYPE','REGULAR')

      IF(l_hov_lat) THEN
        CALL PSETR('AXIS_TICK_INTERVAL',dlat_h)
        CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',4)
      ENDIF

      IF(.not.l_hov_lat) THEN
        CALL PSETR('AXIS_TICK_INTERVAL',1.)
        CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',1)
      ENDIF

      CALL PSETR('AXIS_TICK_LABEL_HEIGHT',0.30)
      CALL PSETC('AXIS_TICK_LABEL_FIRST','OFF')
      CALL PSETC('AXIS_TITLE','ON')
      CALL PSETC('AXIS_TITLE_ORIENTATION','VERTICAL')
      CALL PSETC('AXIS_TITLE_TEXT',TRIM(cyaxis))
!     CALL PSETC('AXIS_GRID','ON')
!     CALL PSETC('AXIS_GRID_COLOUR','BLACK')
!     CALL PSETI('AXIS_GRID_THICKNESS',1)
!     CALL PSETC('AXIS_GRID_LINE_STYLE','DASH')


      CALL PAXIS

! plot field
!-----------
      call pset2r('INPUT_FIELD',array_h,ndates,nyvals)
      call psetc('INPUT_FIELD_ORGANIZATION','FITTED')
      CALL PSETC('CONTOUR_SHADE','ON')           
      CALL PSETC('CONTOUR','OFF')           
      CALL PSETC('CONTOUR_HILO','OFF')           
      CALL PSETC('CONTOUR_SHADE_TECHNIQUE','CELL_SHADING')           
  IF (.not.l_contour_list) THEN
      CALL PSETC('CONTOUR_LEVEL_SELECTION_TYPE','INTERVAL')          

      IF (cmin == -99.) THEN
        print*,'contour list'
         CALL PSETR('CONTOUR_INTERVAL',cint)
         CALL PSETR('CONTOUR_REFERENCE_LEVEL',0.)
         SELECT CASE(mode)   
         CASE('geos','noaa','dmsp')
           CALL PSETR('CONTOUR_SHADE_MIN_LEVEL',-cint*10.0)
           CALL PSETR('CONTOUR_SHADE_MAX_LEVEL',cint*10.0)
           CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST',clist,20)
           CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD','LIST')
!          CALL PSETC('CONTOUR_SHADE_MIN_LEVEL_COLOUR','BLUE')
!          CALL PSETC('CONTOUR_SHADE_MAX_LEVEL_COLOUR','RED')
!          CALL PSETC('CONTOUR_SHADE_COLOUR_DIRECTION','CLOCKWISE')
         CASE('o3','temp','pwc')
           CALL PSETR('CONTOUR_SHADE_MIN_LEVEL',-cint*7.0)
           CALL PSETR('CONTOUR_SHADE_MAX_LEVEL',cint*8.0)
           CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST',clist(1:15),15)
           CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD','LIST')
         CASE('amv_speed','amv_vd','amv_u','amv_v','amv_dir')
           CALL PSETC('CONTOUR_SHADE_COLOUR_DIRECTION','CLOCKWISE')
           CALL PSETR('CONTOUR_SHADE_MIN_LEVEL',-cint*11.0)
           CALL PSETR('CONTOUR_SHADE_MAX_LEVEL',cint*12.0)
           CALL PSETC('CONTOUR_SHADE_MIN_LEVEL_COLOUR','PURPLE')
           CALL PSETC('CONTOUR_SHADE_MAX_LEVEL_COLOUR','RED')
         END SELECT
         CALL PCONT
      ELSE
         CALL PSETR('CONTOUR_INTERVAL',cint)
         CALL PSETR('CONTOUR_REFERENCE_LEVEL',cint)
         CALL PSETR('CONTOUR_SHADE_MIN_LEVEL',cmin)
         SELECT CASE(mode)   
         CASE('geos','noaa','dmsp')
           CALL PSETR('CONTOUR_SHADE_MAX_LEVEL',cmin+cint*20.0)
           CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST',clist(1:20),20)
           CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD','LIST')
!          CALL PSETC('CONTOUR_SHADE_MIN_LEVEL_COLOUR','BLUE')
!          CALL PSETC('CONTOUR_SHADE_MAX_LEVEL_COLOUR','RED')
!          CALL PSETC('CONTOUR_SHADE_COLOUR_DIRECTION','CLOCKWISE')           
         CASE('o3','temp','pwc')
           CALL PSETR('CONTOUR_SHADE_MAX_LEVEL',cmin+cint*15.0)
           CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST',clist,15)
           CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD','LIST')
         CASE('amv_speed','amv_vd','amv_u','amv_v','amv_dir')
           CALL PSETR('CONTOUR_INTERVAL',cint)
           CALL PSETR('CONTOUR_REFERENCE_LEVEL',cint)
           CALL PSETR('CONTOUR_SHADE_MIN_LEVEL',cmin)
           CALL PSETR('CONTOUR_SHADE_MAX_LEVEL',cmin+cint*21.0)
           CALL PSETC('CONTOUR_SHADE_MIN_LEVEL_COLOUR','PURPLE')
           CALL PSETC('CONTOUR_SHADE_MAX_LEVEL_COLOUR','RED')
           CALL PSETC('CONTOUR_SHADE_COLOUR_DIRECTION','CLOCKWISE')

!           CALL PSETR('CONTOUR_SHADE_MAX_LEVEL',cmin+cint*20.0)
!           CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST',clist(1:20),20)
!           CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD','LIST')
         END SELECT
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
      CALL PSETC('CONTOUR_LEVEL_SELECTION_TYPE','LEVEL_LIST')          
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

      CALL PSETR('AXIS_MIN_VALUE',yval_plot(nyvals+1))
      CALL PSETR('AXIS_MAX_VALUE',yval_plot(1))

      IF(l_hov_lat) THEN
        CALL PSETR('AXIS_TICK_INTERVAL',dlat_h)
        CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',4)
      ENDIF

      IF(.not.l_hov_lat) THEN
        CALL PSETR('AXIS_TICK_INTERVAL',1.)
        CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',1)
      ENDIF

      CALL PSETR('AXIS_TICK_LABEL_HEIGHT',0.30)
      CALL PSETC('AXIS_TICK_LABEL_FIRST','OFF')
      CALL PSETC('AXIS_GRID','ON')
      CALL PSETC('AXIS_GRID_COLOUR','BLACK')
      CALL PSETI('AXIS_GRID_THICKNESS',1)
      CALL PSETC('AXIS_GRID_LINE_STYLE','DASH')
      CALL PSETC('AXIS_POSITION','RIGHT')
      CALL PSETC('AXIS_TITLE','OFF')
      CALL PAXIS

! set new page
      CALL PNEW('PAGE')

      RETURN
      END SUBROUTINE mag_hov

END PROGRAM sat_hov_plot

