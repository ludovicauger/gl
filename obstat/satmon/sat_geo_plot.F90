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
!
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Module used:    
!-------------------------------------------------------------------------------

USE  mod_sat_common, ONLY : maxchan     ! maximal number of channels/levels for one single measurement
 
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
    nfields      ,&! number of fields to plot
    nselect      ,&! number of channels/levels to treat
    isel_chan(maxchan)=0   ! list of channels/levels to treat

  REAL    :: dotsize=0.12

  CHARACTER (LEN=240):: &
    mode         ,&! data type mode
!   expver       ,&! experiment ID
    file_nc1=""  ,&! fb input file or ECMA file
    file_nc2=""  ,&! fb input file or ECMA file
    cfieldname(maxfields)=" "  ,&! selected fields
    cfieldname2(maxfields)=" "  ,&  ! selected fields
    cfieldname_in(maxfields)=" " ,&  ! selected fields
    cfield_num(1)=" "   ! dummy for reading routine call

! LOGICAL         :: &
!   l_hourly       ! weekly/monthly file of geo means for each hour of the day


! 3. Data variables
!-------------------------------------------------------------------------------
  INTEGER  ::     &
    satellite    ,&! satellite to treat
    sensor         ! instrument to treat

  REAL, ALLOCATABLE ::  &    
    ndata(:,:,:,:)  ,&! number of data per grid box (needed for calculating means)
    ndata2(:,:,:,:) ,&! number of data per grid box
    array(:,:,:,:)  ,&! all data fields as (lat,lon,channels,field)
    array2(:,:,:,:) ,&! all data fields as (lat,lon,channels,field)
    pres_t(:),pres_b(:) ,&!top and bottom values of ozone layers as (channels)
    zmin(:,:),zmax(:,:),zmean(:,:),zmin2(:,:),zmax2(:,:),zmean2(:,:)  ! min,max,mean

  LOGICAL :: mask_lonlat(nlon,nlat),mask_latlon(nlat,nlon)
  REAL    :: default, default2, dummy(nlon,nlat), pres_bb,pres_tt

  CHARACTER (LEN=80):: ctitle=" ",ctitle1=" ", ctitle2=" ", ctitle3=" ",&
                       ctext=" ",ctext_h=" ",cpres=""
  CHARACTER (LEN=10):: cdate_start=" ", cdate_end=" "
  CHARACTER (LEN=7) :: ctop=" ",cbot=" "

  CHARACTER (LEN=6) :: chour=" "
  CHARACTER (LEN=4) :: cexp=" "
  CHARACTER (LEN=2) :: clev=" "
  CHARACTER (LEN=40):: csat_qc(maxchan)=" "

  CHARACTER (LEN=50)  :: cdummy=" "
  CHARACTER (LEN=50)  :: cdummy2=" "

! 4. Variables for plotting
!-------------------------------------------------------------------------------
  INTEGER   ::  i,ichan,jf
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
    cint_10(maxchan)=-99.   ,&! contour interval (for field 10)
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
    offset(maxfields)=0.   ,&! offset for each field
    fac(maxfields)=1.        ! scaling factor for plotting

  CHARACTER (LEN=80) :: unit=" "

!....oldies from original program, tidy up if some time left....
  LOGICAL :: plot_land = .true.

  NAMELIST /input/mode,file_nc1,file_nc2
  NAMELIST /selection/nselect,isel_chan,nfields,cfieldname
  NAMELIST /plot/anwlon,aselon,anwlat,aselat ,&
           cint_1,cint_2,cint_3,cint_4,cint_5,cint_6,cint_7,cint_8,cint_9,cint_10, &
           cmin_1,cmin_2,cmin_3,cmin_4,cmin_5,cmin_6,cmin_7,cmin_8,cmin_9,cmin_10, &
           ctext,fac,unit,offset,dotsize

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

PRINT *,'ind :',ind_fgdep,ind_andep,ind_bcor
PRINT *,cfieldname

  ALLOCATE (array(nlon,nlat,nselect,nfields) )
  ALLOCATE (ndata(nlon,nlat,nselect,1) )
  ALLOCATE (ndata2(nlon,nlat,nselect,1) )
  ALLOCATE(pres_t(nselect))
  ALLOCATE(pres_b(nselect))
  ALLOCATE(zmin(nselect,nfields))
  ALLOCATE(zmin2(nselect,nfields))
  ALLOCATE(zmax(nselect,nfields))
  ALLOCATE(zmax2(nselect,nfields))
  ALLOCATE(zmean(nselect,nfields))
  ALLOCATE(zmean2(nselect,nfields))

!-------------------------------------------------------------------------------
! Section 2b: Read the data
!-------------------------------------------------------------------------------
  cfield_num='number'
  CALL in_geo_nc(file_nc1   ,&
                 maxchan,nselect,isel_chan,nfields,cfieldname           ,&
                 pres_t,pres_b,cexp, csat_qc, satellite, sensor         ,&
                 array,default,ctitle,cdate_start,cdate_end,chour)
  CALL in_geo_nc(file_nc1   ,&
                 maxchan,nselect,isel_chan,1,cfield_num                 ,&
                 pres_t,pres_b,cexp, csat_qc, satellite, sensor         ,&
                 ndata,default,ctitle,cdate_start,cdate_end,chour)
  default = default

! compute any derived fields
  IF (ind_fgdep > 0 .or. ind_andep > 0) THEN
     mask_lonlat=.true.
     DO ichan=1,nselect
       IF (ind_fgdep > 0) THEN
          WHERE (array(:,:,ichan,ind_fgdep) == default ) mask_lonlat=.false.
          WHERE (mask_lonlat) &
          array(:,:,ichan,ind_fgdep)=array(:,:,ichan,ind_fgdep)-array(:,:,ichan,ind_bcor)
       ENDIF
       IF (ind_andep > 0) THEN
          WHERE (array(:,:,ichan,ind_andep) == default ) mask_lonlat=.false.
          WHERE (mask_lonlat) &
          array(:,:,ichan,ind_andep)=array(:,:,ichan,ind_andep)-array(:,:,ichan,ind_bcor)
       ENDIF
     ENDDO
     IF (LEN_TRIM(file_nc2) <=0 .and. ind_bcor > 0) nfields=nfields-1
  ENDIF

! compute min,max,means (=arithmetic mean taking number of data points per
!    grid box into account, for field=number straight mean of num per box)
  DO ichan=1,nselect
   DO jf=1,nfields
    mask_lonlat=.true.
    WHERE (array(:,:,ichan,jf) == default ) mask_lonlat=.false.
    zmin(ichan,jf)=MINVAL(array(:,:,ichan,jf),MASK=mask_lonlat)
    zmax(ichan,jf)=MAXVAL(array(:,:,ichan,jf),MASK=mask_lonlat)
    IF (INDEX(cfieldname_in(jf),'stdv') == 0) THEN
      PRINT *,'mean field ',INDEX(cfieldname_in(jf),'stdv'),cfieldname_in(jf)
      dummy(:,:) = array(:,:,ichan,jf) * ndata(:,:,ichan,1)
      zmean(ichan,jf)=  SUM(dummy,MASK=mask_lonlat)                &
!                    / SUM(ndata(:,:,ichan,jf),MASK=mask_lonlat)
                    / SUM(ndata(:,:,ichan,1),MASK=mask_lonlat)
    ELSE
      PRINT *,'stdv field ',INDEX(cfieldname_in(jf),'stdv'),cfieldname_in(jf)
      zmean(ichan,jf) = default
    ENDIF
    IF (INDEX(cfieldname_in(jf),'number') > 0) THEN
      zmean(ichan,jf)=  SUM(array(:,:,ichan,jf),MASK=mask_lonlat)
      dummy(:,:) = 1.
      zmean(ichan,jf)=  zmean(ichan,jf) &
                      / SUM(dummy(:,:),MASK=mask_lonlat) != number of valid boxes
    ENDIF
   ENDDO
  ENDDO

! compute difference fields if second filename given (only where both fields defined)
  IF (LEN_TRIM(file_nc2) > 0) THEN

     PRINT *,'Difference plot, read in second set of fields '
     ALLOCATE (array2(nlon,nlat,nselect,nfields) )
     cfield_num='number'
     CALL in_geo_nc(file_nc2   ,&
                 maxchan,nselect,isel_chan,nfields,cfieldname2          ,&
                 pres_t,pres_b,cexp, csat_qc, satellite, sensor                              ,&
                 array2,default2,ctitle,cdate_start,cdate_end,chour)
     CALL in_geo_nc(file_nc2   ,&
                 maxchan,nselect,isel_chan,1,cfield_num                 ,&
                 pres_t,pres_b,cexp, csat_qc, satellite, sensor         ,&
                 ndata2,default,ctitle,cdate_start,cdate_end,chour)

! compute any derived fields
     IF (ind_fgdep > 0 .or. ind_andep > 0) THEN
        mask_lonlat=.true.
        DO ichan=1,nselect
           WHERE (array2(:,:,ichan,ind_fgdep) == default ) mask_lonlat=.false.
           IF (ind_fgdep > 0) WHERE (mask_lonlat) &
               array2(:,:,ichan,ind_fgdep)=array2(:,:,ichan,ind_fgdep)-array2(:,:,ichan,ind_bcor)
           IF (ind_andep > 0) WHERE (mask_lonlat) &
               array2(:,:,ichan,ind_andep)=array2(:,:,ichan,ind_andep)-array2(:,:,ichan,ind_bcor)
        ENDDO
        IF (ind_bcor > 0) nfields=nfields-1
     ENDIF

! compute difference field and min,max,mean at points where both fields are defined
     DO jf=1,nfields
        DO ichan=1,nselect

           mask_lonlat=.true.
           WHERE (array(:,:,ichan,jf) == default ) mask_lonlat=.false.
           WHERE (array2(:,:,ichan,jf) == default2 ) mask_lonlat=.false.

           WHERE (mask_lonlat)
              array(:,:,ichan,jf) = array(:,:,ichan,jf) - array2(:,:,ichan,jf)
           ELSEWHERE
              array(:,:,ichan,jf) = default
           ENDWHERE
           zmin(ichan,jf)=MINVAL(array(:,:,ichan,jf),MASK=mask_lonlat)
           zmax(ichan,jf)=MAXVAL(array(:,:,ichan,jf),MASK=mask_lonlat)
           IF (INDEX(cfieldname_in(jf),'stdv') == 0) THEN
             PRINT *,'mean field ',INDEX(cfieldname_in(jf),'stdv'),cfieldname_in(jf)
             dummy(:,:) = array(:,:,ichan,jf) * ndata(:,:,ichan,jf)
             zmean(ichan,jf)=  SUM(dummy,MASK=mask_lonlat)                &
                             / SUM(ndata(:,:,ichan,jf),MASK=mask_lonlat)
             array2(:,:,ichan,jf) = array2(:,:,ichan,jf) * ndata2(:,:,ichan,jf)
             zmean2(ichan,jf)=  SUM(array2(:,:,ichan,jf),MASK=mask_lonlat)  &
                              / SUM(ndata2(:,:,ichan,jf),MASK=mask_lonlat)
             zmean(ichan,jf)=zmean(ichan,jf)-zmean2(ichan,jf)
           ELSE
             PRINT *,'stdv field ',INDEX(cfieldname_in(jf),'stdv'),cfieldname_in(jf)
             zmean(ichan,jf) = default
           ENDIF
           IF (INDEX(cfieldname_in(jf),'number') > 0) THEN
             zmean(ichan,jf)=  SUM(array(:,:,ichan,jf),MASK=mask_lonlat)
             dummy(:,:) = 1.
             zmean(ichan,jf)=  zmean(ichan,jf) &
                           / SUM(dummy(:,:),MASK=mask_lonlat) != number of valid boxes
           ENDIF
        ENDDO
     ENDDO

! Change csat_qc for difference plot
!    csat_qc='Difference plot'
  ENDIF

!-------------------------------------------------------------------------------
! Section 3: Plot the fields
!-------------------------------------------------------------------------------

  CALL POPEN

  DO i=1,nselect

     ichan=isel_chan(i)

     write(clev,'(I2.2)') ichan
     pres_tt=pres_t(i)/100.
     pres_bb=pres_b(i)/100.
     WRITE(ctop,'(F7.2)') pres_tt
     WRITE(cbot,'(F7.2)') pres_bb
     cpres=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' hPa'

     print*,'cpres ',cpres


     DO jf=1,nfields

     PRINT *,'Plot : Channel/Layer, field :',i,TRIM(cfieldname_in(jf))

     IF (cfieldname_in(jf) == 'number') THEN
       cmin = cmin_1(ichan)
       cint = cint_1(ichan)
     ELSEIF (cfieldname_in(jf) == 'obs') THEN
       cmin = cmin_2(ichan)
       cint = cint_2(ichan)
     ELSEIF (cfieldname_in(jf) == 'fg_dep') THEN
       cmin = cmin_3(ichan)
       cint = cint_3(ichan)
     ELSEIF (cfieldname_in(jf) == 'fg_dep_bcor') THEN
       cmin = cmin_3(ichan)
       cint = cint_3(ichan)
     ELSEIF (cfieldname_in(jf) == 'an_dep') THEN
       cmin = cmin_4(ichan)
       cint = cint_4(ichan)
     ELSEIF (cfieldname_in(jf) == 'an_dep_bcor') THEN
       cmin = cmin_4(ichan)
       cint = cint_4(ichan)
     ELSEIF (cfieldname_in(jf) == 'bcor') THEN
       cmin = cmin_5(ichan)
       cint = cint_5(ichan)
     ELSEIF (cfieldname_in(jf) == 'obs_stdv') THEN
       cmin = cmin_6(ichan)
       cint = cint_6(ichan)
     ELSEIF (cfieldname_in(jf) == 'fg_stdv') THEN
       cmin = cmin_7(ichan)
       cint = cint_7(ichan)
     ELSEIF (cfieldname_in(jf) == 'an_stdv') THEN
       cmin = cmin_8(ichan)
       cint = cint_8(ichan)
     ELSEIF (cfieldname_in(jf) == 'bcor_stdv') THEN
       cmin = cmin_9(ichan)
       cint = cint_9(ichan)
     ENDIF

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
       IF (TRIM(csat_qc(i)) /= "basic") cdummy2=TRIM(csat_qc(i))
       IF (satellite >= 50 .and. satellite < 60) THEN
          IF(ichan == 1) write(cdummy,'(a)')' ,  Channel = WV'
          IF(ichan == 2) write(cdummy,'(a)')' ,  Channel = IR'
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
     CASE('noaa')
       write(cdummy,'(a3,I2.2)')' - ',ichan
       ctitle1=TRIM(ctitle1)//TRIM(cdummy)
       cdummy2=""
       IF (TRIM(csat_qc(i)) /= "basic") cdummy2=TRIM(csat_qc(i))
       IF (ind_bcor > 0) ctitle2=TRIM(cfieldname(jf))//' (bcorr.)'
       ctitle2=TRIM(ctitle2)//' '//TRIM(unit)//' '//TRIM(cdummy2)
     CASE('dmsp')
       write(cdummy,'(a3,I2.2)')' - ',ichan
       ctitle1=TRIM(ctitle1)//TRIM(cdummy)
       cdummy2=""
       IF (TRIM(csat_qc(i)) /= "basic") cdummy2=TRIM(csat_qc(i))
       IF (ind_bcor > 0) ctitle2=TRIM(cfieldname(jf))//' (bcorr.)'
       ctitle2=TRIM(ctitle2)//' '//TRIM(unit)//' '//TRIM(cdummy2)
     CASE('o3','pwc')
       cdummy2=""
       IF (TRIM(csat_qc(i)) /= "(basic QC)") cdummy2=TRIM(csat_qc(i))
       IF (cfieldname_in(jf) == 'number') THEN
           ctitle2=TRIM(cfieldname(jf))//' '//cdummy2
       ELSE
           ctitle2=TRIM(cfieldname(jf))//' '//TRIM(unit)//' '//cdummy2
       ENDIF
       ctitle1=TRIM(ctitle1)//TRIM(cdummy)
       ctext_h='EXP = '//cexp//', Layer = '//clev//', '//TRIM(cpres)
     CASE('temp')
       cdummy2=""
       IF (TRIM(csat_qc(i)) /= "(basic QC)") cdummy2=TRIM(csat_qc(i))
       IF (cfieldname_in(jf) == 'number') THEN
           ctitle2=TRIM(cfieldname(jf))//' '//cdummy2
       ELSE
           ctitle2=TRIM(cfieldname(jf))//' '//TRIM(unit)//' '//cdummy2
       ENDIF
       ctitle1=TRIM(ctitle1)//TRIM(cdummy)
       ctext_h='EXP = '//cexp//', Level = '//clev//', '//TRIM(ADJUSTL(ctop))//' hPa'
     CASE('amv_speed','amv_vd','amv_u','amv_v','amv_dir')
       cdummy='Level = '//TRIM(cpres)
       ctext_h=TRIM(ctext_h)//', '//TRIM(cdummy)
       cdummy2=""
       IF (TRIM(csat_qc(i)) /= "basic") cdummy2=TRIM(csat_qc(i))
     END SELECT

! do the plotting for one channel and field
     array(:,:,i,jf) = array(:,:,i,jf) + offset(jf)
     CALL magplt(array(:,:,i,jf),zmin(i,jf),zmax(i,jf),zmean(i,jf) ,&
                 cmin,cint,dotsize,default                 ,&
                 plot_land,anwlon,aselon,anwlat,aselat     ,&
                 TRIM(ctitle1),TRIM(ctitle2),TRIM(ctitle3),TRIM(ctext_h))
  
     ENDDO
  ENDDO

  CALL PCLOSE

CONTAINS

!-------------------------------------------------------------------------------
SUBROUTINE in_geo_nc(file_nc                                         ,&
                     maxchan,nselect,isel,nfields,cfieldname         ,&
                     pres_t,pres_b, cexp, csat_qc, satellite, sensor ,&
                     array,default                                   ,&
                     ctitle,cdate_start,cdate_end,chour)
!-------------------------------------------------------------------------------

  IMPLICIT NONE

  INCLUDE  'netcdf.inc'

! 1. input/output variables
!-------------------------------------------------------------------------------
  CHARACTER (LEN=*), INTENT(IN) :: &
    file_nc       ! file_name

  CHARACTER (LEN=*), INTENT(INOUT) :: &
    cfieldname(nfields)    ! long_name of field to select

  INTEGER, INTENT(IN)   ::  &
    nfields,nselect,isel(nselect),maxchan

! LOGICAL, INTENT(IN)   :: l_hourly

  INTEGER, INTENT(OUT)   ::  &
    satellite    ,&! satellite to treat
    sensor         ! instrument to treat

  CHARACTER (LEN=80), INTENT(OUT)  ::  ctitle
  CHARACTER (LEN=10), INTENT(OUT)  ::  cdate_start,cdate_end
  CHARACTER (LEN=6),  INTENT(OUT)  ::  chour
  CHARACTER (LEN=4),  INTENT(OUT)  ::  cexp
  CHARACTER (LEN=40), INTENT(OUT)  ::  csat_qc(nselect)

  REAL, INTENT(OUT)     ::  &
     array(nlon,nlat,nselect,nfields)     ,&!
     pres_t(nselect),pres_b(nselect)      ,&!
     default

! 2. Local variables
!-------------------------------------------------------------------------------
  INTEGER       :: &
    varid_field(nfields)    ,&!
    ind_chan(nselect)       ,&! position of selected channel in netCDF file arrays
    i,j,k,ich,ii,jj, &!
    ioffset         ,&! length of string of sat_qc per channel (including comma)
    date_start   ,&! first date (time_start) in netCDF file/means
    ierr

! 3. Variables for netCDF
!-----------------------
  INTEGER       :: &
    ncid        ,&! current file unit
    iret        ,&! return code
    ndims       ,&! # of global dimensions in netCDF file
    nvars       ,&! # of ariables in netCDF file
    natts       ,&! # of global attributes
    recdim      ,&! record dimension
    start(3)    ,&! indices for start of each dimension of the 3D field arrays
    count(3)    ,&! size of each of the dimensionss of the 3D field arrays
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
    varsize_lon       ,&!
    varsize_lat       ,&!
    varsize_nchan      ,&!
    varsize_lev        ,&!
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
    csat_qc_all ,&! text of satQC for all channels
    text1

  CHARACTER, DIMENSION(:), ALLOCATABLE :: &
    text      ! text data area

  REAL, DIMENSION(:), ALLOCATABLE :: &
    rval      ! numerical data area

  REAL   :: zmin,zmax

  INTEGER, DIMENSION(:), ALLOCATABLE :: &
    ival        ! numerical data area

  REAL, ALLOCATABLE   ::  data(:,:)


!-------------------------------------------------------------------------------
! Begin Subroutine in_geo_nc
!-------------------------------------------------------------------------------
  PRINT *
  PRINT *,'Read averages on geographical grid'

  varid_field(1:nfields)=-1
  ind_chan(1:nselect)=-1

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
    ELSEIF (attnam == 'QC_per_chan') THEN
       IF (attlen > 250) STOP "increase length of csat_qc_all string"
       csat_qc_all=text1(1:attlen)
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
           IF (isel(i) == ival1(k)) ind_chan(i) = k
        ENDDO
      ENDDO
      IF (MINVAL(ind_chan(1:nselect)) < 0) THEN
         PRINT *, 'Channels In netCDF : ',ival1(1:attlen)
         PRINT *, 'Channels required  : ',isel(1:nselect)
         STOP 'I stop'
      ENDIF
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
! Section 1a: get info on satQC applied for each channel
!-------------------------------------------------------------------------------
  ! for meteosat: length of QC comment is 15+comma
  IF (sensor == 20) ioffset=16
  ! for goes : length of QC comment is 11+comma
  IF (sensor == 21 .OR. sensor == 22) ioffset=12
  ! for noaa : normal length of QC comment is 5+comma
  IF (sensor == 0 .OR. sensor == 1 .OR. sensor == 3 .OR. sensor == 4) ioffset=6
  ! for noaa SSU : length of QC comment is 8+comma
  IF (sensor == 2) ioffset=9
  ! for dmsp : length of QC comment is 5+comma
  IF (sensor == 6) ioffset=6
  ! for o3 : length of QC comment is 8+comma
  IF (TRIM(mode) == 'o3' .or. TRIM(mode) == 'pwc' .or.TRIM(mode) == 'temp') ioffset=9

  DO i=1,nselect
     j=(ind_chan(i)-1)*ioffset+1
     k=(ind_chan(i)-1)*ioffset+(ioffset-1)
     csat_qc(i)='('//csat_qc_all(j:k)//')'
!    PRINT *,'iselect :',i,ind_chan(i),j,k,csat_qc(i)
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
  varsize_nchan=-1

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
    ENDIF

! get pointers and dimensions of the variables/field arrays
    IF(varnam /= 'lon' .and. varnam /= 'lat' .and. varnam /= 'nchan' &
       .and. varnam /= 'date' .and. varnam /= 'num_tot' ) THEN
      IF (nvdims /= 3 ) STOP 'Wrong number of dimension of geo arrays (1)'
      DO j=1,nvdims
         iret=nf_inq_dim(ncid,vdims(j),dimnam,dimsiz)
         IF (dimnam == 'lon' .and. j== 3) varsize_lon=dimsiz
         IF (dimnam == 'lat' .and. j== 2) varsize_lat=dimsiz
         IF (dimnam == 'nchan' .and. j== 1) varsize_nchan=dimsiz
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
     PRINT *, 'fields required  : ',isel(1:nselect),cfieldname(1:nfields)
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
     PRINT *,'   selected channel indices:',ichan,isel(ichan),ind_chan(ichan)

     start(1)=ind_chan(ichan)
     start(2)=1
     start(3)=1
     count(1)=1
     count(2)=nlat
     count(3)=nlon

! read all chennels of requested field and select then channels required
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
          array(1:nlon,i,ichan,jf) = data(i,1:nlon)
        ENDDO
! check arrays
!       mask_latlon=.true.
!       WHERE (data(:,:) == miss_nc) mask_latlon=.false.
!       zmin=MINVAL(data(:,:),MASK=mask_latlon)
!       zmax=MAXVAL(data(:,:),MASK=mask_latlon)
!       PRINT *,'   min/max of field: ',zmin,zmax

        mask_lonlat=.true.
        WHERE (array(:,:,ichan,jf) == miss_nc) mask_lonlat=.false.
        WHERE (array(:,:,ichan,jf) /= miss_nc) array(:,:,ichan,jf) = array(:,:,ichan,jf) * factor

        zmin=MINVAL(array(:,:,ichan,jf),MASK=mask_lonlat)
        zmax=MAXVAL(array(:,:,ichan,jf),MASK=mask_lonlat)
        PRINT *,'   min/max of fac*field: ',zmin,zmax
        PRINT *,'   sum ',SUM(array(:,:,ichan,jf),MASK=mask_lonlat)
     ENDDO

  ENDDO

  DEALLOCATE ( data )
  iret = nf_close(ncid)

  END SUBROUTINE in_geo_nc

!---------------------------------------------------------------------------------
  SUBROUTINE MAGPLT(array,zmin,zmax,zmean                  ,&
                 cmin,cint,dotsize,defo                    ,&
                 plot_land,anwlon,aselon,anwlat,aselat     ,&
                 ctitle1,ctitle2,ctitle3,ctext)
!---------------------------------------------------------------------------------
    IMPLICIT NONE

! 1. in/output variables
!----------------------------------
    REAL        , INTENT(IN) ::  &
      array(nlon,nlat)          ,&!
      defo                      ,&! missing data
      cmin,cint                 ,&! 
      dotsize                   ,&!
      anwlon,aselon,anwlat,aselat ! section to plot

    LOGICAL,      INTENT(IN) :: plot_land  

    CHARACTER(LEN=*),INTENT(IN) :: ctitle1,ctitle2,ctitle3,ctext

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
    INTEGER         :: IMAR(30)

! 4. others
!------------
    INTEGER :: plt, i,j,num_valid
    REAL    :: zmin,zmax,zmean,data(nlon,nlat)
    LOGICAL :: mask(nlon,nlat)

    DATA IMAR/30*18/
  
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
!   mask=.true.
!   WHERE (array == defo) mask=.false.
!   zmin=MINVAL(array,MASK=mask)
!   zmax=MAXVAL(array,MASK=mask)
!   data=1.
!   zmean=SUM(array,MASK=mask)
!   num_valid=SUM(data,MASK=mask)
!   zmean=zmean/num_valid
    PRINT *,'MAGPLT min/max/mean of field: ',zmin,zmax,zmean
  
!Initialise the MAGICS plot package
!-----------------------------------

    IF (nplot == 1) THEN
      CALL PSETC('ps_device','ps_vax_c')                   !!! change to ps
!     CALL PSETR('ps_scale',0.8)                           !!! change to ps
!     CALL PSETC('LAYOUT','POSITIONAL')
!     CALL PSETC('PLOT_DIRECTION','HORIZONTAL')
!     CALL PSETC('PLOT_DIRECTION','VERTICAL')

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
      CALL PSETC('SUBPAGE_MAP_PROJECTION','CYLINDRICAL')
      CALL PSETR('SUBPAGE_Y_LENGTH',16.5)
!ck   CALL PSETR('SUBPAGE_X_LENGTH',23.)

!   rectangular section for geos : results in continuous legend
      IF (ABS(anwlat-aselat) <= 150.) THEN
        CALL PSETR('PAGE_Y_LENGTH',py/nploty)
!   global section : results in continuous legend, but why .... ?!?!?!
      ELSE
        CALL PSETR('PAGE_Y_LENGTH',(py-2.)/nploty)
        CALL PSETC('LEGEND_DISPLAY_TYPE','DISJOINT')
        CALL PSETR('PAGE_Y_POSITION',1.0)
        CALL PSETR('SUBPAGE_X_LENGTH',23.)
      ENDIF

      CALL PSETC('LEGEND','ON')
!      CALL PSETC('LEGEND_DISPLAY_TYPE','CONTINUOUS')
      CALL PSETC('LEGEND_TEXT_FORMAT','(F6.1)')
      CALL PSETI('LEGEND_COLUMN_COUNT',10)
      CALL PSETR('LEGEND_TEXT_MAXIMUM_HEIGHT',0.5)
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
      CALL PSETC('CONTOUR_LEVEL_SELECTION_TYPE','INTERVAL')
      CALL PSETC('CONTOUR_HILO','OFF')
      CALL PSETC('CONTOUR_SHADE','ON')
!     CALL PSETC('CONTOUR_SHADE_TECHNIQUE','CELL_SHADING')
      CALL PSETC('CONTOUR_SHADE_TECHNIQUE','MARKER')
      CALL PSETR('SYMBOL_HEIGHT',dotsize)
      CALL PSET1I('CONTOUR_SHADE_MARKER_TABLE',IMAR,30)
      CALL PSETC('CONTOUR_SHADE_COLOUR_DIRECTION','CLOCKWISE')
      CALL PSETC('CONTOUR_LABEL_QUALITY','HIGH')
      CALL PSETR('CONTOUR_LABEL_HEIGHT',0.15)
!     CALL PSETC('CONTOUR_GRID_VALUE_PLOT','ON')
  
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
!       negative contours
        IF (zmin < 0) THEN
         CALL PSETR('CONTOUR_INTERVAL',cint)
         CALL PSETR('CONTOUR_REFERENCE_LEVEL',0.)
         CALL PSETR('CONTOUR_SHADE_MIN_LEVEL',-cint*11.0)
         CALL PSETR('CONTOUR_SHADE_MAX_LEVEL',0.)
         CALL PSETC('CONTOUR_SHADE_MIN_LEVEL_COLOUR','PURPLE')
         CALL PSETC('CONTOUR_SHADE_MAX_LEVEL_COLOUR','YELLOW_GREEN')
         CALL PCONT
        ENDIF
!       positive contours
         CALL PSETR('CONTOUR_INTERVAL',cint)
         CALL PSETR('CONTOUR_REFERENCE_LEVEL',0.)
         CALL PSETR('CONTOUR_SHADE_MIN_LEVEL',0.)
         CALL PSETR('CONTOUR_SHADE_MAX_LEVEL',cint*12.0)
         CALL PSETC('CONTOUR_SHADE_MIN_LEVEL_COLOUR','YELLOW')
         CALL PSETC('CONTOUR_SHADE_MAX_LEVEL_COLOUR','RED')
         CALL PCONT

      ELSE
         CALL PSETR('CONTOUR_INTERVAL',cint)
         CALL PSETR('CONTOUR_REFERENCE_LEVEL',cint)
         CALL PSETR('CONTOUR_SHADE_MIN_LEVEL',cmin)
         CALL PSETR('CONTOUR_SHADE_MAX_LEVEL',cmin+cint*21.0)
         CALL PSETC('CONTOUR_SHADE_MIN_LEVEL_COLOUR','PURPLE')
         CALL PSETC('CONTOUR_SHADE_MAX_LEVEL_COLOUR','RED')
!        CALL PSETC('CONTOUR_SHADE_MIN_LEVEL_COLOUR','YELLOW')
!        CALL PSETC('CONTOUR_SHADE_MAX_LEVEL_COLOUR','RED')
         CALL PCONT
      ENDIF

! plot coastline
      if(.not. plot_land)CALL PCOAST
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

