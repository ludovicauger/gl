PROGRAM sat_hist_profile_plot

!-------------------------------------------------------------------------------
!
! Description:
!   Program to plot profiles of obs, fg, ana or departures from history netCDF files
!    produced by sat_monitor
!
!   - reads netCDF file
!   - plots a number of fields, selection is fixed in program
!
! Three different plot versions depending on namelist parameter:
!  NAMLIST : 1) curves=obs_fg_ana :
! ---------------------------------
!     Plot : OBS, FG, ANA                      | statistics for data for
!											   |   the selected flag
!  NAMLIST : 2) curves=dep_fg_an :
! --------------------------------
!     Plot : OBS-FG, OBS-AN                    |   statistics for data for
!            stdv( OBS-FG, OBS-AN )            |    the selected flag
!
!  NAMLIST : 2) curves=dep_fg_an_per :
! --------------------------------
!     Plot : % OBS-FG, OBS-AN                  |   statistics for data for
!            % stdv( OBS-FG, OBS-AN )          |    the selected flag
!
! Selection of channels, area, surface type through namelist
!
! Plot titles : Taken from FILE_NC global attributes
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20021015   sat_hist_plot.f90
!            20021015   Antje Dethof: Change sat_hist_plot.f90 into     
!							sat_hist_profile_plot.f90
!            20030429   Jonathan Smith :  use of mod_sat_common added 
!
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
    maxlines=5 ,& ! maximal number of lines per plot
    maxsurf=3  ,&! maximal number of surface types for one single measurement
    maxarea=15 ,&! maximal number of bands/areas for history file output
    maxflag=15 ,&! maximal number of flag types for history file output
    max_alldata_flag=10 ,&! maximal number of flag types for history file output
    maxfields=5 

! 2. Namelist variables 
!-------------------------------------------------------------------------------
  INTEGER :: &
    nfields      ,&! number of fields to plot
    nselect      ,&! number of channels/levels to treat 
    isel_chan(maxchan)=0  ,&! list of channels/levels to treat
    narea        ,&! number of areas to treat
    isel_area(maxarea)=0 ,&! list of areas to treat
    nsurf        ,&! number of surface types to treat
    isel_surf(maxsurf)=0 ,&! list of surface types to treat
    plot_flag    ,&! flag to plot fields for (in top 3 panels)
    date_start   ,&! first date to plot
    date_end     ,&! last date to plot
    delt           ! time increment in hours

  REAL :: &
    cint_x=-99.   ,&! contour interval (for field 1)
    cint_y=-99.   ,&! contour interval (for field 2)
    cmin_x=-99.   ,&! minimum value for field 1 (=-99. if +/- plot)
    cmin_y=-99.   ,&! minimum value for field 3 (=-99. if +/- plot)
    cmax_x=-99.   ,&! maximum value for field 1 (=-99. if +/- plot)
    cmax_y=-99.     ! maximum value for field 2 (=-99. if +/- plot)

  CHARACTER (LEN=80):: &
    caxis_type_x=""    ,&
    caxis_type_y=""

  CHARACTER (LEN=240):: &
    mode         ,&! calling mode / data type
    curves       ,&! choice between implemented versions of curves per panel
    file_nc1=""  ,&! netCDF input file
!   file_nc2=""  ,&! fb input file or ECMA file
    cfieldname(maxfields)=" "  ,&! selected fields
    cfieldname_stdv(maxfields)=" "  ,&! selected fields
    cfieldname_cor(maxfields)=" "    ! selected fields


! 3. Data variables
!-------------------------------------------------------------------------------
  INTEGER  :: &
    isel_flag(maxflag)=0 ,&! list of flags to read (= all flags in netCDF file)
    numflag              ,&! number of flags found in netcdf file 
    dtime,ndates,i,ierr

  INTEGER, ALLOCATABLE :: &
    times(:)

  REAL, ALLOCATABLE ::  &    
    array(:,:,:,:)      ,&! time mean data fields as (nselect,narea,nsurf,nfields)
    array_num(:,:,:,:)  ,&! time mean number of data  as (nselect,narea,nsurf,maxflag)
    array_stdv(:,:,:,:) ,&! time mean stdv fields as (nselect,narea,nsurf,nfields)
    array_cor(:,:,:,:)  ,&! time mean bias cor fields(nselect,narea,nsurf,nfields)
    pres_t(:),pres_b(:)       ! top and bottom values of ozone pressure layers

  REAL    :: default, zmin, zmax, pres_bb, pres_tt

  CHARACTER (LEN=80):: ctitle=" ", ctitle1=" ", ctitle2=" ", ctitle3=" ", ctext=" "
  CHARACTER (LEN=80):: caxis_title(2)="",caxis_type(2)=""
  CHARACTER (LEN=40):: chpres=""
  CHARACTER (LEN=7) :: ctop, cbot


  CHARACTER (LEN=80), ALLOCATABLE :: ctitle_area(:)

  LOGICAL, ALLOCATABLE :: &
    mask(:)

! 4. Variables for plotting
!-------------------------------------------------------------------------------
  INTEGER   ::  &
    ichan,isel,iarea,isurf,iflag,indflag,jf,jj    ,&
    yy1,mm1,dd1,hh1              ,&! start date
    yy2,mm2,dd2,hh2              ,&! end date
    ncurves

  INTEGER  :: ist, ien

  REAL      :: &
    cmin(2)=1.        ,&! min value for axes
    cmax(2)=1.        ,&! max value per axes
    cint(2)=1.        ,&! int value per axesl
    fac_data          ,&! scaling factor for all fields
    fac(maxfields)=1.   ! scaling factor for each field read

  REAL, ALLOCATABLE     :: &
    plot_num(:)        ,&!
    plotarray(:,:)

  CHARACTER (LEN=80):: &
    y_tit=" "

  CHARACTER (LEN=30):: cdata,clegend(maxlines), &
                             ccolor(maxlines)='BLUE'  ,&
                             cstyle(maxlines)='SOLID'
  CHARACTER (LEN=250) :: &
            csat_qc_all  ! text of satQC for all channels

  CHARACTER (LEN=10):: ctem,cstart,cend  

  NAMELIST /input/mode,file_nc1
  NAMELIST /selection/curves ,&
                      nselect,isel_chan,narea,isel_area,nsurf,isel_surf,plot_flag
  NAMELIST /dates/date_start,date_end,delt
  NAMELIST /plot/cint_x,cmin_x,cmax_x   ,&
                 cint_y,cmin_y,cmax_y   ,&
                 caxis_type_x,caxis_type_y    ,&
                 ctext,fac_data,y_tit

!-------------------------------------------------------------------------------
! Begin program sat_hist_profile_plot
!-------------------------------------------------------------------------------
 PRINT*,'BEGIN of sat_hist_profile_plot.f90'

!-------------------------------------------------------------------------------
! Section 1: Setup from namelist and definitions here
!-------------------------------------------------------------------------------
! Section 1.1: Read namelist input parameters and initialise fields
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

! Scaling factor
!---------------
  fac(:)=fac_data

!-------------------------------------------------------------------------------
! Section 1: Initialise fields to be plotted per panel (depending on 'choice')
!            Define panel legends (corresponding field selection is done
!                                  in plot section below, see plotarray(...)= )
!-------------------------------------------------------------------------------
  IF (TRIM(mode) /= 'o3' .AND. TRIM(mode) /= 'o3knmi' .AND. TRIM(mode) /= 'temp' .AND. TRIM(mode) /= 'pwc') THEN
     PRINT*,'sat_hist_profile_plot.f90 currently only designed for modes o3, temp, pwc'
     PRINT*,'You try to use it for mode= ',TRIM(mode)
     PRINT*,'Check the source code and modify for mode ',TRIM(mode)
     CALL EXIT(1)
  ENDIF

  SELECT CASE(TRIM(curves))
  CASE('obs_fg_an')
  ! fields to be retrieved from netCDF file
  !-----------------------------------------
    nfields=3
    cfieldname(1) = 'obs'
    cfieldname(2) = 'fg'
    cfieldname(3) = 'an'
!    cfieldname(4) = 'obs_std'
  
  ! 1st panel
  !-----------
    ncurves = 5
    clegend(1) = 'OBS'          ; ccolor(1)='KELLY_GREEN' ; cstyle(1)='SOLID'
    clegend(2) = 'FG'           ; ccolor(2)='BLUE'; cstyle(2)='SOLID'
    clegend(3) = 'ANA'          ; ccolor(3)='RED'  ; cstyle(3)='SOLID'
    clegend(4) = 'OBS+STDV'     ; ccolor(4)='GREEN'  ; cstyle(4)='DOT'
    clegend(5) = 'OBS-STDV'     ; ccolor(5)='GREEN'  ; cstyle(5)='DOT'

  CASE('dep_fg_an')
  ! fields to be retrieved from netCDF file
    nfields=2
    cfieldname(1) = 'fg_dep'
    cfieldname(2) = 'an_dep'
!    cfieldname(3) = 'fg_dep_cor_std'
!    cfieldname(4) = 'an_dep_cor_std'
  
  ! 1st panel
  !-----------
    ncurves = 4
    clegend(1) = 'OBS-FG'           ; ccolor(1)='BLUE' ; cstyle(1)='SOLID'
    clegend(2) = 'OBS-ANA'          ; ccolor(2)='RED'; cstyle(2)='SOLID'
    clegend(3) = 'stdv(OBS-FG)'     ; ccolor(3)='CYAN'  ; cstyle(3)='DOT'
    clegend(4) = 'stdv(OBS-AN)'     ; ccolor(4)='MAGENTA'  ; cstyle(4)='DOT'

  CASE('dep_fg_an_per')
  ! fields to be retrieved from netCDF file
    nfields=5
    cfieldname(1) = 'obs'
    cfieldname(2) = 'fg'
    cfieldname(3) = 'an'
    cfieldname(4) = 'fg_dep'
    cfieldname(5) = 'an_dep'
  
  ! 1st panel
  !-----------
    ncurves = 4
    clegend(1) = '(OBS-FG)/FG'         ; ccolor(1)='BLUE' ; cstyle(1)='SOLID'
    clegend(2) = '(OBS-ANA)/ANA'       ; ccolor(2)='RED'; cstyle(2)='SOLID'
    clegend(3) = 'stdv(OBS-FG)/FG'     ; ccolor(3)='CYAN'  ; cstyle(3)='DOT'
    clegend(4) = 'stdv(OBS-AN)/ANA'    ; ccolor(4)='MAGENTA'  ; cstyle(4)='DOT'

  END SELECT

!-------------------------------------------------------------------------------
! Section 2: Read the data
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
     PRINT *,'ERROR in HOURDIFF, date1/2 :',yy1,mm1,dd1,hh1,yy2,mm2,dd2,hh2
     CALL EXIT(1)
  ENDIF
  ndates=dtime/delt +1
  PRINT *,'Plot time series from/to ',date_start,' ',date_end, &
          ' with ',ndates,' time steps'

! Set up time array
!------------------
  ALLOCATE(times(ndates))
  times(1)=date_start
  yy1=date_start/1000000
  mm1=(date_start - yy1*1000000)/10000
  dd1=(date_start - yy1*1000000 - mm1*10000)/100
  hh1=date_start - yy1*1000000 - mm1*10000 - dd1*100
  DO i=2,ndates
     ierr=0
     CALL HOURINCR(yy1,mm1,dd1,hh1,delt,yy2,mm2,dd2,hh2,ierr)
     IF(ierr /= 0) THEN
       PRINT*,'SAT_HIST_PROFILE_PLOT: ERROR in call to HOURINCR. STOP.'
       CALL EXIT(1)
     ENDIF
     times(i)=yy2*1000000+mm2*10000+dd2*100+hh2
     yy1=yy2
     mm1=mm2
     dd1=dd2
     hh1=hh2
  ENDDO

! Set up data arrays
!-------------------
  ALLOCATE(array(nselect,narea,nsurf,nfields))
  ALLOCATE(array_stdv(nselect,narea,nsurf,nfields))
  ALLOCATE(array_cor(nselect,narea,nsurf,nfields))
  ALLOCATE(array_num(nselect,narea,nsurf,maxflag))      
  array=0.
  array_stdv=0.
  array_cor=0.
  array_num=0.

  ALLOCATE(pres_t(nselect))
  ALLOCATE(pres_b(nselect))
  ALLOCATE(mask(ndates))
  ALLOCATE(ctitle_area(narea))
  ctitle=" " ; ctitle_area=""
  pres_t(:)=0.;pres_b(:)=0.

! Flag types to be read in ( = all flags)
!-------------------------------------------
  DO iflag=1,maxflag
     isel_flag(iflag)=iflag
  ENDDO

! Check if stats for flag to be plotted are available
!----------------------------------------------------
  IF (.not. ANY(isel_flag == plot_flag)) THEN
     PRINT *,'Flag to be plotted not found , check !!'
     STOP
  ENDIF

! Read history file
!-------------------
  CALL in_hist_profile_nc(file_nc1                                                   ,&
                  maxchan,maxarea,maxsurf,maxflag,max_alldata_flag           ,&
                  nselect,isel_chan,nfields,cfieldname,narea,isel_area       ,&
                  nsurf,isel_surf,date_start,date_end,delt,ndates  ,&
                  fac(1:nfields),plot_flag,numflag,isel_flag,&
                  array,array_num,array_stdv,array_cor,default         ,&
                  pres_t,pres_b,cfieldname_stdv,cfieldname_cor                             ,&
                  ctitle,ctitle_area,csat_qc_all)

!-------------------------------------------------------------------------------
! Section 3: Plot the fields
!-------------------------------------------------------------------------------
  ALLOCATE(plotarray(nselect,maxlines))   ; plotarray=0.
  ALLOCATE(plot_num(nselect))   ; plot_num=0.

  CALL POPEN

!-------------------------------------------------------------------------------
! Titles (those that are independent of channel, area etc. selection)
!-------------------------------------------------------------------------------
  ctitle1=TRIM(ctitle)
  IF (plot_flag == 1) cdata='All Data'
  IF (plot_flag == 2) cdata='Active Data'
  IF (plot_flag == 3) cdata='Used Data'
  IF (plot_flag == 4) cdata='Varqc Rejected Data'
  IF (plot_flag == 5) cdata='Blacklisted Data'
  IF (plot_flag == 6) cdata='FG Rejected Data'
  IF (plot_flag == 7) cdata='Not Active Data'
  IF (plot_flag == 8) cdata='Failed Data'
  IF (plot_flag >= 11 .AND. plot_flag <= 15) THEN
    WRITE (ctem,'(A,i2,A)') ', ',plot_flag,'='
    ist=INDEX(csat_qc_all,TRIM(ctem))+5
    WRITE (ctem,'(A,i2,A)') ', ',plot_flag+1,'='
    ien=INDEX(csat_qc_all//', 16=',TRIM(ctem))-1
    cdata='Selected data: '//csat_qc_all(ist:ien)
  ENDIF

  write (cstart,'(i10)') date_start
  write (cend,'(i10)') date_end
  ctext=TRIM(ctext)//', Data Period = '//cstart//' - '//cend

! set index where to find field for selected plot_flag in array_num
!---------------------------------------------------------
!PRINT *,numflag
!PRINT *,isel_flag(1:numflag)
  DO i=1,numflag
     IF ( isel_flag(i) == plot_flag ) indflag=i
  ENDDO
print*,'indflag ',indflag

!-------------------------------------------------------------------------------
! Select and plot fields etc according to specifiation
!-------------------------------------------------------------------------------
  DO iarea=1,narea  
  DO isurf=1,nsurf  

!-------------------------------------------------------------------------------
! Section 3.1: Select scaling etc per panel
!-------------------------------------------------------------------------------
     isel=isel_chan(ichan)

     cmin(1)=cmin_x  ; cmax(1)=cmax_x  ; cint(1)=cint_x
     cmin(2)=cmin_y  ; cmax(2)=cmax_y  ; cint(2)=cint_y
     caxis_type(1)=caxis_type_x  ; caxis_type(2)=caxis_type_y 

!-------------------------------------------------------------------------------
! Section 3.2: Fill selection dependant titles 
!-------------------------------------------------------------------------------
! ozone version .... generalise using satellite/sensor identification....
     pres_t(:)=pres_t(:)/100.  ! pressure in hPa
     pres_b(:)=pres_b(:)/100.  ! pressure in hPa
     pres_tt=pres_t(1)
     pres_bb=pres_b(nselect)
     WRITE(ctop,'(F7.2)') pres_tt
     WRITE(cbot,'(F7.2)') pres_bb
     chpres=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' hPa'


     ctitle2=TRIM(ctitle2)//'  ,  '//TRIM(cdata)
     SELECT CASE (TRIM(mode))
     CASE('geos')
        WRITE(ctitle2,'(a,i2)') 'Channel = ',isel
        ctitle2=TRIM(ctitle2)//'  ,  '//TRIM(cdata)
     CASE('o3','o3knmi')
        WRITE(ctitle2,'(a,i2,a,i2,a,a)') 'Layers = ',1,' - ',nselect,', ',TRIM(chpres)
        ctitle2=TRIM(ctitle2)//'  ,  '//TRIM(cdata)
        caxis_title(1)='Ozone in '//TRIM(y_tit)
        caxis_title(2)='Pressure in hPa'
     CASE('pwc')
        WRITE(ctitle2,'(a,i2,a,i2,a,a)') 'Layers = ',1,' - ',nselect,', ',TRIM(chpres)
        ctitle2=TRIM(ctitle2)//'  ,  '//TRIM(cdata)
        caxis_title(1)='Integrated Water Vapour in '//TRIM(y_tit)
        caxis_title(2)='Pressure in hPa'
     CASE('temp')
        WRITE(ctitle2,'(a,i2,a,i2,a,a)') 'Levels = ',1,' - ',nselect,', ',TRIM(chpres)
        ctitle2=TRIM(ctitle2)//'  ,  '//TRIM(cdata)
        caxis_title(1)='Temperature in '//TRIM(y_tit)
        caxis_title(2)='Pressure in hPa'
     CASE('amv_speed','amv_vd','amv_u','amv_v','amv_dir')
        WRITE(ctitle2,'(a,a)') 'Level = ',TRIM(chpres)
        ctitle2=TRIM(ctitle2)//',  '//TRIM(cdata)
     END SELECT

     SELECT CASE(TRIM(curves))
     CASE('dep_fg_an_per')
        caxis_title(1)=TRIM(y_tit)
     END SELECT

     IF (isel_surf(isurf) == 1) ctitle3=TRIM(ctitle_area(iarea))//' (all surface types)'
     IF (isel_surf(isurf) == 2) ctitle3=TRIM(ctitle_area(iarea))//' (over land)'
     IF (isel_surf(isurf) == 3) ctitle3=TRIM(ctitle_area(iarea))//' (over sea)'

!-------------------------------------------------------------------------------
! Section 3.2: Fill in the fields
!-------------------------------------------------------------------------------
     PRINT *,'Plot the profiles for selection ichan/iarea/isurf :',isel,iarea,isurf

     print*

     plot_num(:)=array_num(:,iarea,isurf,indflag)
     SELECT CASE(TRIM(curves))
     CASE('obs_fg_an')
        plotarray(:,1)=array(:,iarea,isurf,1)    ! obs
        plotarray(:,2)=array(:,iarea,isurf,2)    ! fg
        plotarray(:,3)=array(:,iarea,isurf,3)    ! an
        plotarray(:,4)=array(:,iarea,isurf,1) + array_stdv(:,iarea,isurf,1)    ! obs + stdv
        plotarray(:,5)=array(:,iarea,isurf,1) - array_stdv(:,iarea,isurf,1)    ! obs - stdv

     CASE('dep_fg_an')
        plotarray(:,1)=array(:,iarea,isurf,1)    ! fg_dep
        plotarray(:,2)=array(:,iarea,isurf,2)    ! an_dep
        plotarray(:,3)=array_stdv(:,iarea,isurf,1) ! STDV(fg_dep)
        plotarray(:,4)=array_stdv(:,iarea,isurf,2) ! STDV(an_dep)

     CASE('dep_fg_an_per')
        WHERE(array(:,iarea,isurf,4) /= default .AND. array(:,iarea,isurf,2) /= default ) 
           plotarray(:,1)=array(:,iarea,isurf,4)/array(:,iarea,isurf,2)*100.    ! fg_dep in %
        ELSEWHERE
           plotarray(:,1)=default
        ENDWHERE
        WHERE(array(:,iarea,isurf,5) /= default .AND. array(:,iarea,isurf,3) /= default ) 
           plotarray(:,2)=array(:,iarea,isurf,5)/array(:,iarea,isurf,3)*100.    ! an_dep in %
        ELSEWHERE
           plotarray(:,2)=default
        ENDWHERE
        WHERE(array(:,iarea,isurf,4) /= default .AND. array_stdv(:,iarea,isurf,2) /= default ) 
           plotarray(:,3)=array_stdv(:,iarea,isurf,4)/array(:,iarea,isurf,2)*100.    ! fg_dep in %
        ELSEWHERE
           plotarray(:,3)=default
        ENDWHERE
        WHERE(array(:,iarea,isurf,5) /= default .AND. array_stdv(:,iarea,isurf,3) /= default ) 
           plotarray(:,4)=array_stdv(:,iarea,isurf,5)/array(:,iarea,isurf,3)*100.    ! fg_dep in %
        ELSEWHERE
           plotarray(:,4)=default
        ENDWHERE
     END SELECT

     
     CALL mag_profile_plot(maxlines,plotarray,plot_num,pres_t,pres_b,nselect,ncurves  ,&
                       cint,cmin,cmax,ccolor,cstyle,clegend,mode     ,&
                       ctitle1,ctitle2,ctitle3,ctext,caxis_title)

  ENDDO
  ENDDO

  CALL PCLOSE

CONTAINS
!------------------------------------------------------------------------------

SUBROUTINE in_hist_profile_nc(file_nc                                            ,&
                     maxchan,maxarea,maxsurf,maxflag,max_alldata_flag    ,&
                     nselect,isel,nfields,cfieldname,narea,isel_a        ,&
                     nsurf,isel_s,date_start,date_end,delt,ndates ,&
                     fac,plot_flag,numflag,isel_f,&
                     array,array_num,array_stdv,array_cor,default   ,&
                     pres_t,pres_b,cfieldname_stdv,cfieldname_cor         ,&
                     ctitle,ctitle_area,csat_qc_all)
!-------------------------------------------------------------------------------
! Read requested fields from history netCDF file
!
! Author : Antje Dethof, std
!
! History : 
!  Dec 2000  std   Initial
!  Jan 2001  stc   Updated to also produce AN and FG from OBS and fg-dep,an-dep
!  20010813  stc   Updated to hand back fields for the available flags, if not
!                          all requested flags present in netCDF file
!  20020409  Antje Dethof: Introduced flexible time interval. Netcdf data do not
!                          have to be there at every time step.
!  20020730  Antje Dethof: Changed reading sections to read only the selected data
!  20021015  Antje Dethof: Calculate time means from selected data for profile plot
!-------------------------------------------------------------------------------

  IMPLICIT NONE

  INCLUDE  'netcdf.inc'

! 1. in/output variables
!----------------------------------
  CHARACTER (LEN=*), INTENT(IN) :: &
!   expver      ,&! experiment ID
    file_nc       ! file_name

  CHARACTER (LEN=*), INTENT(INOUT) :: &
    cfieldname(nfields)    ! long_name of field to select

  REAL, INTENT(IN)     ::  &
    fac(nfields)

  INTEGER, INTENT(IN)   ::  &
!   satellite, sensor, codetype,ihour
    maxchan,maxarea,maxsurf,maxflag,max_alldata_flag  ,&!
    nselect,isel(nselect),nfields,narea,isel_a(narea) ,&!
!   numflag,isel_f(numflag),nsurf,isel_s(nsurf)       ,&!
    nsurf,isel_s(nsurf)                               ,&!
    plot_flag                                         ,&!
    date_start,date_end,ndates,delt

  INTEGER, INTENT(INOUT)  :: &
    isel_f(maxflag)

  INTEGER, INTENT(OUT)  :: &
    numflag

  CHARACTER (LEN=80), INTENT(OUT)  ::  ctitle
  CHARACTER (LEN=80), INTENT(OUT)  ::  ctitle_area(narea)
  CHARACTER (LEN=*), INTENT(OUT) :: &
            csat_qc_all  ! text of satQC for all channels

  REAL, INTENT(OUT)     ::  &
     array(nselect,narea,nsurf,nfields)  ,&
     array_num(nselect,narea,nsurf,maxflag)  ,&
     array_stdv(nselect,narea,nsurf,nfields)  ,&
     array_cor(nselect,narea,nsurf,nfields)  ,&
     pres_t(nselect),pres_b(nselect) ,&
     default

  CHARACTER (LEN=*), INTENT(OUT) :: &
    cfieldname_stdv(nfields)  ,&! long_name of field to select
    cfieldname_cor(nfields)     ! long_name of field to select

! 2. Local variables
!-------------------------------------------------------------------------------
  INTEGER       :: &
    varid_field(nfields)         ,&!
    varid_field_stdv(nfields)    ,&!
    varid_field_cor(nfields)     ,&!
    ind_chan(nselect)            ,&!
    ind_surf(nsurf)              ,&!
    ind_flag(maxflag)            ,&!
    ich                          ,&!
    yy1,mm1,dd1,hh1              ,&!
    yy2,mm2,dd2,hh2              ,&!
    indobs,indfg,indana          ,&!
    ipflag                       ,&!
    ierr

  LOGICAL  :: lana_fg

  CHARACTER (LEN=80):: &
    cfieldname_h(nfields)  ,&! long_name of field to select
    cdum_name1=" "         ,&! selected fields
    cdum_name2=" "           ! selected fields

! 3. Variables for netCDF
!----------------------
  INTEGER :: &
    index       ,&! index of time relative to date_start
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
    varid_area=-1  ,&! variable ids
    varid_surf=-1  ,&! variable ids
    varid_flag=-1  ,&!
    varid_date=-1  ,&! variable handle
    varid_num=-1   ,&! variable handle
    varid_alldata_flag=-1,&! variable ids
    varid_alldata_flag_id=-1,&! variable ids
    vartyp      ,&! netCDF variable type
    var_size    ,&! variable handle
    varsize_t      ,&! variable handle
    varsize_lev    ,&! variable handle
    varsize_area   ,&! variable handle
    varsize_surf   ,&! variable handle
    varsize_flag   ,&! variable handle
    varsize_alldata_flag_id   ,&! variable handle
    varsize_date   ,&! variable handle
    ival1(maxchan) ,&!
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
    nlat_h      ,&!
    delt_nc     ,&!
    dtime       ,&!
    dstart      ,&!
    time_new    ,&!
    first_slot  ,&!
    i,ii,j,k,ia,if,is  ! loop indices

  INTEGER, DIMENSION(100) :: &
    vdims     ! variable dimensions


  CHARACTER (LEN=31) :: &
    dimnam  ,&!array holding dimension names
    varnam  ,&!array holding variable names
    attnam    !array holding dimension sizes

  CHARACTER (LEN=250) :: &
    text1

!  CHARACTER (LEN=6) :: &
  CHARACTER (LEN=40) :: &
    carea(4,narea)

 
  CHARACTER, DIMENSION(:), ALLOCATABLE :: &
    text    ! character data area

  REAL :: &
    lon_w(narea) ,&!
    lon_e(narea) ,&!
    lat_n(narea) ,&!
    lat_s(narea) ,&!
    miss_nc      ,&! default value in netCDF file
    rval2(100  ) ,&!
    rval1

  REAL, DIMENSION(:), ALLOCATABLE :: &
    rval    ,&! numerical data area
    field     ! data

  REAL, DIMENSION(:,:,:,:,:), ALLOCATABLE :: &
    array_num_in   

  REAL, DIMENSION(:), ALLOCATABLE :: &
    data

  REAL, DIMENSION(:,:), ALLOCATABLE :: &
    data_num

  REAL, DIMENSION(:,:,:,:,:), ALLOCATABLE :: &
    array_in,array_stdv_in,array_cor_in

  LOGICAL, DIMENSION(:), ALLOCATABLE :: &
    maskt  

  LOGICAL, DIMENSION(:,:), ALLOCATABLE :: &
    maskt_num  

  Integer, DIMENSION(:,:,:,:), ALLOCATABLE :: &
    alldata_flag

  Integer, DIMENSION(:,:,:,:,:), ALLOCATABLE :: &
    number 

  INTEGER, DIMENSION(:), ALLOCATABLE :: &
    times_in ,&! array to read in time slots from netCDF file
    count     ,&
    start     ,&!
    ival      ! numerical data area

!-------------------------------------------------------------------------------
! Begin program in_hist_profile_nc
!-------------------------------------------------------------------------------
  PRINT *,'Reading netCDF history file'

  PRINT *,'Read channels :',nselect,isel(1:nselect)
  PRINT *,'Read areas    :',narea,isel_a(1:narea)
  PRINT *,'Read surfaces :',nsurf,isel_s(1:nsurf)

  lana_fg=.false.
  indana=-1 ; indfg=-1
  ind_flag=-1
  cfieldname_h(:)=" "
  ierr = 0

!------------------------------------------------------------------------------
! Section 1: open netCDF file, Inquire about the global attributes
!            and carry out checks.
!------------------------------------------------------------------------------
  iret = nf_open(file_nc,nf_nowrite,ncid)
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
      DO k=1,MIN(attlen,LEN(text1))
        text1(k:k)=text(k)
      ENDDO
      deallocate(text)
    ELSEIF(attype.eq.4) THEN                              ! any numerical attr.
      allocate(ival(attlen))
      iret=nf_get_att_int(ncid,NF_GLOBAL,attnam,ival)
      PRINT *,attnam,(ival(k),k=1,attlen)
      IF (attlen > 100 ) STOP 'problem ival1: attlen larger nchan'
      ival1(1:attlen)=ival(1:attlen)
      deallocate(ival)
    ELSE                                                  ! any numerical attr.
      allocate(rval(attlen))
      iret=nf_get_att_real(ncid,NF_GLOBAL,attnam,rval)
      PRINT *,attnam,(rval(k),k=1,attlen)
      rval1=rval(1)
      rval2=rval(1:attlen)
      deallocate(rval)
    ENDIF

! check file contents (satellite, sensor, grid position, size)
!    IF (attnam == 'satellite' .and. satellite /= ival1(1)) THEN
!       STOP 'Wrong satellite in netCDF file'
!    ELSEIF (attnam == 'sensor' .and. sensor /= ival1(1)) THEN
!       STOP 'Wrong sensor in netCDF file'
!    ELSEIF (attnam == 'expver' .and. TRIM(expver) /= text1(1:attlen)) THEN
!      STOP 'Wrong expver in netCDF file'
!    ENDIF
!nb    IF (attnam == 'date_start' ) THEN
!nb      IF (date_start < ival1(1)) THEN
!nb        PRINT*, 'Requested date earlier than initial date',date_start,ival1(1)
!nb        STOP
!nb      ENDIF
!nb    ELSEIF (attnam == 'date_end' .and. date_end > ival1(1)) THEN
!nb      PRINT*, 'Date later than last date',date_end,ival1(1)
!nb      STOP
!nb    ENDIF
    IF (attnam == 'lon_west') THEN
      IF (attlen < narea) THEN
        PRINT*,'area index larger than total number of areas in file'
        STOP
      ELSE
        DO i=1,attlen
        DO k=1,narea 
          IF (isel_a(k) == i) lon_w(k) = rval2(i)
        ENDDO
        ENDDO
      ENDIF
    ELSEIF (attnam == 'lon_east') THEN
      IF (attlen < narea) THEN
        PRINT*,'area index larger than total number of areas in file'
        STOP
      ELSE
        DO i=1,attlen
        DO k=1,narea 
          IF (isel_a(k) == i) lon_e(k) = rval2(i)
        ENDDO
        ENDDO
      ENDIF
    ELSEIF (attnam == 'lat_north') THEN
      IF (attlen < narea) THEN
        PRINT*,'area index larger than total number of areas in file'
        STOP
      ELSE
        DO i=1,attlen
        DO k=1,narea 
          IF (isel_a(k) == i) lat_n(k) = rval2(i)
        ENDDO
        ENDDO
      ENDIF
    ELSEIF (attnam == 'lat_south') THEN
      IF (attlen < narea) THEN
        PRINT*,'area index larger than total number of areas in file'
        STOP
      ELSE
        DO i=1,attlen
        DO k=1,narea 
          IF (isel_a(k) == i) lat_s(k) = rval2(i)
        ENDDO
        ENDDO
      ENDIF
    ELSEIF (attnam == 'levels') THEN
      ierr=0
      DO i=1,nselect
        DO k=1,attlen
           IF (isel(i) == ival1(k)) ind_chan(i) = k
        ENDDO
      ENDDO
      IF (MINVAL(ind_chan) < 0) THEN
         PRINT *, 'Channels In netCDF : ',ival1(1:attlen)
         PRINT *, 'Channels required  : ',isel(1:nselect)
         STOP 'I stop'
      ENDIF
    ELSEIF (attnam == 'narea') THEN
      ierr = 0
      DO k=1,narea
         IF (isel_a(k) > ival1(1)) ierr = 1
      ENDDO
      IF (ierr /= 0) THEN
        PRINT*, 'Requested area number larger than total number of areas',isel_a(1:narea),ival1(1)
        STOP
      ENDIF
    ELSEIF (attnam == 'surface_types') THEN
      ierr=0
      DO i=1,nsurf 
        DO k=1,attlen
           IF (isel_s(i) == ival1(k)) ind_surf(i) = k
        ENDDO
      ENDDO
      IF (MINVAL(ind_surf) < 0) THEN
         PRINT *, 'Channels In netCDF : ',ival1(1:attlen)
         PRINT *, 'Channels required  : ',isel_s(1:nsurf)
         STOP 'I stop'
      ENDIF
    ELSEIF (attnam == 'flag_types') THEN
      ierr=0
      DO i=1,maxflag 
        DO k=1,attlen
           IF (isel_f(i) == ival1(k)) ind_flag(i) = k
        ENDDO
      ENDDO
      IF(attlen > maxflag) THEN
         PRINT *, 'Flags in netCDF files :',attlen
         PRINT *, 'maxflag in sat_hist_profile_plot :', maxflag
         PRINT *, 'maxflag too small. Increase maxflag and run again.'
         STOP 'I stop'
      ENDIF
      IF (MINVAL(ind_flag) < 0) THEN
         PRINT *, 'Flags In netCDF : ',ival1(1:attlen)
         PRINT *, 'Flags required  : ',isel_f(1:maxflag)
         PRINT *, 'Resetting requested flags to flags found !! '
         isel_f=-1
         isel_f(1:attlen)=ival1(1:attlen)
         DO i=1,attlen
            ind_flag(i)=i
         ENDDO
         numflag=attlen
      ENDIF
    ELSEIF (attnam == 'time_increment') THEN
       delt_nc=ival1(1)
       IF (delt_nc /= delt) THEN
          PRINT *,'Warning : different time increment specified than in netCDF !'
          PRINT*,'           requested/found in file : ',delt,delt_nc
!          PRINT *,'Selection of a sampled subset of times not implemented !'
!          CALL EXIT(1)
       ENDIF
    ELSEIF (attnam == 'title') THEN
       WRITE(ctitle,'(a)') text1(1:attlen)
    ELSEIF (attnam == 'flag_types_info') THEN
       IF (attlen > LEN(csat_qc_all)) STOP "increase length of csat_qc_all string"
       WRITE(csat_qc_all,'(a)') text1(1:attlen)
    ENDIF
  ENDDO

  DO i=1,numflag
     IF ( isel_f(i) == plot_flag ) ipflag=i
  ENDDO
  IF (ipflag == 0) THEN
     PRINT *,'Flag to be plotted not found in netCDF-file !'
     CALL EXIT(1)
  ENDIF

  PRINT *,'Read: Number of flags  :',numflag
  PRINT *,'      Requested flags  :',isel_f(1:numflag)
  PRINT *,'      Indices of flags :',ind_flag(1:numflag)
  PRINT *,'      Index of plotflag:',ipflag
  PRINT *,'Read: Number of chan   :',nselect
  PRINT *,'      Requested chans  :',isel(1:nselect)
  PRINT *,'      Indices of chans :',ind_chan(1:nselect)

  DO iarea=1,narea
    write(carea(1,iarea),'(F6.1)') lon_w(iarea)
    write(carea(2,iarea),'(F6.1)') lon_e(iarea)
    write(carea(3,iarea),'(F6.1)') lat_n(iarea)
    write(carea(4,iarea),'(F6.1)') lat_s(iarea)
    ctitle_area(iarea)='Area: lon_w='//TRIM(carea(1,iarea))//', lon_e='//TRIM(carea(2,iarea))// &
    ', lat_n='//TRIM(carea(3,iarea))//', lat_s='//TRIM(carea(4,iarea))
  ENDDO

!-------------------------------------------------------------------------------
! Section 2: Loop over the var ids, get info about dimension, set pointers
!-------------------------------------------------------------------------------
  varsize_lev =-1
  varsize_area =-1
  varsize_surf =-1
  varsize_flag =-1

  varid_field(:)=-1
  varid_field_stdv(:)=-1
  varid_field_cor(:)=-1

  varid_loop: DO i=1,nvars

    varid=i
    iret=nf_inq_var(ncid,varid,varnam,vartyp,nvdims,vdims,nvatts)
    IF(iret /= nf_noerr) CALL check_err(iret)

!-------------------------------------------------------------------------------
! Section 2.1: get info about the dimension
!-------------------------------------------------------------------------------
    iret=nf_inq_var(ncid,varid,varnam,vartyp,nvdims,vdims,nvatts)
!   PRINT*,'Input field :',varid,varnam
! get pointers and dimensions of the variables/field arrays
    IF(varnam == 'time' ) THEN
      IF (nvdims /= 1 ) STOP 'Error in dimension of time array'
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varid_t=varid
      varsize_t=dimsiz
      nvatts_t=nvatts
    ELSEIF(varnam == 'area') THEN
      IF (nvdims /= 1 ) STOP 'Wrong number of dimension of hist area arrays'
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varsize_area=dimsiz
      varid_area = varid
    ELSEIF(varnam == 'surface') THEN
      IF (nvdims /= 1 ) STOP 'Wrong number of dimension of hist surface arrays'
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varsize_surf=dimsiz
      varid_surf = varid
    ELSEIF(varnam == 'flag') THEN
      IF (nvdims /= 1 ) STOP 'Wrong number of dimension of hist flag arrays'
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varsize_flag=dimsiz
      varid_flag = varid
    ELSEIF(varnam == 'alldata_flag_id') THEN
      IF (nvdims /= 1 ) STOP 'Wrong number of dimension of hist area arrays'
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varsize_alldata_flag_id=dimsiz
      varid_alldata_flag_id = varid
    ELSEIF(varnam == 'level') THEN
      IF (nvdims /= 1 ) STOP 'Wrong number of dimension of hist level arrays'
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varsize_lev=dimsiz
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
    ELSEIF(varnam == 'alldata_flag' ) THEN
      IF (nvdims /= 4 ) STOP 'Error in dimension of alldata_flag array'
      iret=nf_inq_dim(ncid,vdims,dimnam,dimsiz)
      varid_alldata_flag=varid
    ELSE
      IF (nvdims /= 5 ) STOP 'Wrong number of dimension of hist field arrays'
!-------------------------------------------------------------------------------
! Section 2.2: Assign pointers
!-------------------------------------------------------------------------------
! assign pointers to fields
      IF(varnam == 'number' ) THEN
        varid_num=varid
! get missing data value
        iret=nf_get_att_real(ncid,varid_num,'missing_value',miss_nc)
!        PRINT *,'Missing data value from field ''number'' :',miss_nc
      ENDIF

! assign pointers for stdev of requested fields
      DO jf=1,nfields
        cdum_name1=TRIM(cfieldname(jf))//'_std'
        cdum_name2=TRIM(cfieldname(jf))//'_cor_std'
         IF (cdum_name1 == varnam .or. cdum_name2 == varnam) THEN
            varid_field_stdv(jf)=varid
            iret=nf_get_att_text(ncid,varid,'long_name',cfieldname_stdv(jf))
         ENDIF
      ENDDO

! assign pointers for the bias corrected requested fields
      DO jf=1,nfields
        cdum_name1=TRIM(cfieldname(jf))//'_cor'
         IF (cdum_name1 == varnam) THEN
            varid_field_cor(jf)=varid
            iret=nf_get_att_text(ncid,varid,'long_name',cfieldname_cor(jf))
         ENDIF
      ENDDO

! assign pointers for requested fields
      DO jf=1,nfields
         IF (cfieldname(jf) == varnam) THEN
            varid_field(jf)=varid
            iret=nf_get_att_text(ncid,varid,'long_name',cfieldname_h(jf))
         ELSEIF(cfieldname(jf) == 'fg' .and. varnam == 'fg_dep' ) THEN
            lana_fg=.true.
            varid_field(jf)=varid
            cfieldname_h(jf)='Mean First Guess Value'
         ELSEIF(cfieldname(jf) == 'an' .and. varnam == 'an_dep' ) THEN
            lana_fg=.true.
            varid_field(jf)=varid
            cfieldname_h(jf)='Mean Analysis Value'
         ENDIF
      ENDDO

    ENDIF

  ENDDO varid_loop

!-------------------------------------------------------------------------------
! Section 3: check if all needed field are there, assign long names to output cfieldname
!-------------------------------------------------------------------------------
  IF (lana_fg) THEN
     indobs=-1
  ELSE
     indobs=0
  ENDIF
  DO jf=1,nfields
     PRINT *,'Requested field : ',TRIM( cfieldname(jf) ),varid_field(jf)
     IF(lana_fg .and. cfieldname(jf) == 'obs') indobs=jf
     IF(cfieldname(jf) == 'fg') indfg=jf
     IF(cfieldname(jf) == 'an') indana=jf
     cfieldname(jf)=TRIM(cfieldname_h(jf))
  ENDDO

  IF (MINVAL(varid_field) < 0 .or. indobs < 0) THEN
     print*,'MINVAL(varid_field) ',MINVAL(varid_field)
     print*,'indobs ',indobs
     PRINT *, 'Not all fields found in netCDF file, please check !'
     PRINT *, 'fields required  : ',isel(1:nselect),cfieldname(1:nfields)
     STOP 'I stop'
  ENDIF

  default=miss_nc

!-------------------------------------------------------------------------------
! Section 4: Read the times
!-------------------------------------------------------------------------------

  PRINT *,'Number of timeslots to plot :',ndates
  PRINT *,'Number of timeslots in netcdf file :',varsize_t
  IF(ndates > varsize_t) PRINT*,'IN_HIST_PROFILE_NC: THERE ARE MISSING TIME SLOTS IN NETCDF FILE !!!!!!!!!!'

  ALLOCATE(times_in(varsize_t))
  ALLOCATE(count(1))
  ALLOCATE(start(1))

  start=1           
  count=varsize_t

  iret=nf_get_vara_int(ncid, varid_date,start,count,times_in)

  DEALLOCATE(count)
  DEALLOCATE(start)

! Determine timeslots to read in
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
          PRINT *,' IN_HIST_PROFILE_NC: ERROR in call to HOURDIFF.'
          PRINT *,' Date 1 : ',yy1,mm1,dd1,hh1
          PRINT *,' Date 2 : ',yy2,mm2,dd2,hh2
          CALL EXIT(1)
        ENDIF
        index=dstart/delt+1
        IF(index >= 1 .AND. index <= ndates) THEN
            IF( index_s == 0 ) index_s = i
            index_e = i
        ENDIF
     ENDDO
     start_t = index_s
     count_t = index_e - index_s +1
  ENDIF

!-------------------------------------------------------------------------------
! Section 5: Read the fields
!-------------------------------------------------------------------------------

  ALLOCATE(count(5))
  ALLOCATE(start(5))
  ALLOCATE(array_num_in(nselect,narea,nsurf,varsize_flag,count_t))
  ALLOCATE(array_in(nselect,narea,nsurf,count_t,nfields))
  ALLOCATE(array_stdv_in(nselect,narea,nsurf,count_t,nfields))
  ALLOCATE(array_cor_in(nselect,narea,nsurf,count_t,nfields))

!-------------------------------------------------------------------------------
! Section 5.1: Read the numbers
!-------------------------------------------------------------------------------

  ALLOCATE (data_num(varsize_flag,count_t) )
  ALLOCATE(maskt_num(varsize_flag,count_t) ) 
  maskt_num=.true.

  DO ichan=1,nselect
  DO iarea=1,narea  
  DO isurf=1,nsurf  

     start(1)=ind_chan(ichan)
     start(2)=isel_a(iarea)
     start(3)=ind_surf(isurf)
     start(4)=1
     start(5)=start_t

     count(1)=1
     count(2)=1
     count(3)=1
     count(4)=varsize_flag
     count(5)=count_t

! read the numbers (read all the flags, because several flags are used in number plot)
!     PRINT *,'Read the numbers (qc-ed)'
     iret=nf_get_vara_real(ncid, varid_num,start,count,data_num)
     call check_err(iret)
!     WHERE(data_num(:,:) == miss_nc) maskt=.false.
!     zmin=MINVAL( data_num, MASK=maskt_num)
!     zmax=MAXVAL( data_num, MASK=maskt_num)
!     PRINT *,' min/max of data_num: ',zmin,zmax

     DO iflag=1,numflag
        array_num_in(ichan,iarea,isurf,iflag,:) = &
            data_num(ind_flag(iflag),:)

         mask=.true.
!         WHERE(array_num(ichan,iarea,isurf,iflag,:) == miss_nc) mask=.false.
!         zmin=MINVAL(array_num(ichan,iarea,isurf,iflag,:),MASK=mask)
!         zmax=MAXVAL(array_num(ichan,iarea,isurf,iflag,:),MASK=mask)
!         PRINT *,'   min/max of numbers: ',zmin,zmax
     ENDDO

  ENDDO
  ENDDO
  ENDDO

  DEALLOCATE (data_num)
  DEALLOCATE(maskt_num) 

!-------------------------------------------------------------------------------
! Section 5.2: Read other fields. Read the selected channels of the requested field
!-------------------------------------------------------------------------------
  ALLOCATE (data(count_t) )
  ALLOCATE(maskt(count_t) ) 
  maskt=.true.

  DO ichan=1,nselect
  DO iarea=1,narea  
  DO isurf=1,nsurf  

     start(1)=ind_chan(ichan)
     start(2)=isel_a(iarea)
     start(3)=ind_surf(isurf)
     start(4)=ind_flag(ipflag)
     start(5)=start_t

     count(1)=1
     count(2)=1
     count(3)=1
     count(4)=1            
     count(5)=count_t

! read all channels of requested field and select then channels required
     DO jf=1,nfields

        PRINT *,'Read field: ',TRIM(cfieldname(jf)),varid_field(jf)
        iret=nf_get_vara_real(ncid, varid_field(jf),start,count,data)
        call check_err(iret)
!        WHERE(data(:) == miss_nc) maskt=.false.
!        zmin=MINVAL( data, MASK=maskt)
!        zmax=MAXVAL( data, MASK=maskt)
!        PRINT *,' min/max of data: ',zmin,zmax

!         PRINT *,'   selected channel indices:',ichan,isel(ichan),ind_chan(ichan)
!         PRINT *,'   selected area indices:',iarea,isel_a(iarea)
!         PRINT *,'   selected surface indices:',isurf,isel_s(isurf),ind_surf(isurf)
         array_in(ichan,iarea,isurf,:,jf) =  data(:)

! Scaling for plotting
        WHERE(array_in(ichan,iarea,isurf,:,jf) /= miss_nc) &
               array_in(ichan,iarea,isurf,:,jf) = array_in(ichan,iarea,isurf,:,jf) * fac(jf)
        if (jf == 1) print*,array_in(ichan,iarea,isurf,:,jf)

         maskt=.true.
!        WHERE(array_in(ichan,iarea,isurf,:,jf) == miss_nc) maskt=.false.
!        zmin=MINVAL(array_in(ichan,iarea,isurf,:,jf),MASK=maskt)
!        zmax=MAXVAL(array_in(ichan,iarea,isurf,:,jf),MASK=maskt)
!        PRINT *,'   min/max of fac*field: ',zmin,zmax

! read stdv of requested field and select then channels required

        IF (varid_field_stdv(jf) /= -1) THEN
           PRINT *,'Read field: ',TRIM(cfieldname_stdv(jf)),varid_field_stdv(jf)
           iret=nf_get_vara_real(ncid, varid_field_stdv(jf),start,count,data)
           call check_err(iret)

!           PRINT *,'   selected channel indices:',ichan,isel(ichan),ind_chan(ichan)
!           PRINT *,'   selected area indices:',iarea,isel_a(iarea)
!           PRINT *,'   selected surface indices:',isurf,isel_s(isurf),ind_surf(isurf)
           array_stdv_in(ichan,iarea,isurf,:,jf) = data(:)

! Scaling for plotting
           WHERE(array_stdv_in(ichan,iarea,isurf,:,jf) /= miss_nc) &
                 array_stdv_in(ichan,iarea,isurf,:,jf) = &
                           array_stdv_in(ichan,iarea,isurf,:,jf) * fac(jf)

           maskt=.true.
!          WHERE(array_stdv_in(ichan,iarea,isurf,:,jf) == miss_nc) maskt=.false.
!          zmin=MINVAL(array_stdv_in(ichan,iarea,isurf,:,jf),MASK=maskt)
!          zmax=MAXVAL(array_stdv_in(ichan,iarea,isurf,:,jf),MASK=maskt)
!          PRINT *,'   min/max of fac*field: ',zmin,zmax
        ENDIF

! read bias correction of requested field and select then channels required

        IF (varid_field_cor(jf) /= -1) THEN
           PRINT *,'Read field: ',TRIM(cfieldname_cor(jf)),varid_field_cor(jf)
           iret=nf_get_vara_real(ncid, varid_field_cor(jf),start,count,data)
           call check_err(iret)

!           PRINT *,'   selected channel indices:',ind_chan(ichan)
!           PRINT *,'   selected area indices:',isel_a(iarea)
!           PRINT *,'   selected surface indices:',ind_surf(isurf)
           array_cor_in(ichan,iarea,isurf,:,jf) = data(:)

! Scaling for plotting
           WHERE(array_cor_in(ichan,iarea,isurf,:,jf) /= miss_nc) &
                 array_cor_in(ichan,iarea,isurf,:,jf) =  &
                        array_cor_in(ichan,iarea,isurf,:,jf) * fac(jf)

           maskt=.true.
!           WHERE(array_cor_in(ichan,iarea,isurf,:,jf) == miss_nc) maskt=.false.
!           zmin=MINVAL(array_cor_in(ichan,iarea,isurf,:,jf),MASK=maskt)
!           zmax=MAXVAL(array_cor_in(ichan,iarea,isurf,:,jf),MASK=maskt)
!           PRINT *,'   min/max of fac*field: ',zmin,zmax
        ELSE
           array_cor_in(:,:,:,:,jf) = array_in(:,:,:,:,jf)
        ENDIF
     ENDDO
  ENDDO
  ENDDO
  ENDDO
  DEALLOCATE(data)
  DEALLOCATE(maskt)
!-------------------------------------------------------------------------------
! Section 5.3: close netcdf file
!-------------------------------------------------------------------------------
  iret = nf_close(ncid)

!-------------------------------------------------------------------------------
! Section 6: compute fg or analysis value if requested
!-------------------------------------------------------------------------------

  IF (lana_fg) THEN
    PRINT *,indana,indobs
    PRINT *,indfg,indobs
     IF(indana > 0) WHERE (array_in(:,:,:,:,indana) /= default) &
         array_in(:,:,:,:,indana) = array_in(:,:,:,:,indobs)-array_in(:,:,:,:,indana)
              
     IF(indfg  > 0) WHERE (array_in(:,:,:,:,indfg) /= default ) &
         array_in(:,:,:,:,indfg)= array_in(:,:,:,:,indobs)-array_in(:,:,:,:,indfg)
  ENDIF  

!-------------------------------------------------------------------------------
! Section 7: Calculate mean values for selected time period
!-------------------------------------------------------------------------------
  array(:,:,:,:)=0.
  array_stdv(:,:,:,:)=0.
  array_cor(:,:,:,:)=0.
  DO i=1,count_t
     WHERE(array_num_in(:,:,:,:,i) /= miss_nc) &
       array_num(:,:,:,:)=array_num(:,:,:,:)+array_num_in(:,:,:,:,i)
  ENDDO
  DO jf=1,nfields
  DO i=1,count_t
     WHERE(array_in(:,:,:,i,jf) /= miss_nc) & 
       array(:,:,:,jf)=array(:,:,:,jf)+array_in(:,:,:,i,jf)*array_num_in(:,:,:,ind_flag(ipflag),i)
!     WHERE(array_num_in(:,:,:,:,i) /= miss_nc) & 
!       array_num(:,:,:,:)=array_num(:,:,:,:)+array_num_in(:,:,:,:,i)
     WHERE(array_stdv_in(:,:,:,i,jf) /= miss_nc) & 
       array_stdv(:,:,:,jf)=array_stdv(:,:,:,jf) + array_num_in(:,:,:,ind_flag(ipflag),i)* &
       (array_stdv_in(:,:,:,i,jf)*array_stdv_in(:,:,:,i,jf)+array_in(:,:,:,i,jf)*array_in(:,:,:,i,jf))
     WHERE(array_cor_in(:,:,:,i,jf) /= miss_nc) & 
       array_cor(:,:,:,jf)=array_cor(:,:,:,jf)+array_cor_in(:,:,:,i,jf)*array_num_in(:,:,:,ind_flag(ipflag),i)
  ENDDO
  WHERE(array_num(:,:,:,ind_flag(ipflag)) /= 0.) 
     array(:,:,:,jf) = array(:,:,:,jf)/array_num(:,:,:,ind_flag(ipflag))
     array_stdv(:,:,:,jf) = array_stdv(:,:,:,jf)/array_num(:,:,:,ind_flag(ipflag))                ! rms^2
     array_stdv(:,:,:,jf) = array_stdv(:,:,:,jf) - array(:,:,:,jf)*array(:,:,:,jf)   ! std^2
     array_stdv(:,:,:,jf) = SQRT(MAX(0.0,array_stdv(:,:,:,jf)))
     array_cor(:,:,:,jf) = array_cor(:,:,:,jf)/array_num(:,:,:,ind_flag(ipflag))
  ELSEWHERE
     array(:,:,:,jf)      = 1.e20
     array_stdv(:,:,:,jf) = 1.e20
     array_cor(:,:,:,jf)  = 1.e20
  ENDWHERE

  ENDDO

!-------------------------------------------------------------------------------
! Section 8: Deallocate arrays; return
!-------------------------------------------------------------------------------
  DEALLOCATE(array_in)
  DEALLOCATE(array_num_in)
  DEALLOCATE(array_stdv_in)
  DEALLOCATE(array_cor_in)
  DEALLOCATE(times_in)

RETURN
!---------------------------------------------------------------------------------
END SUBROUTINE in_hist_profile_nc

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

SUBROUTINE mag_profile_plot(nlines,array,numbers,pres,pres_b,nselect,ncurves    ,&
                       cint,cmin,cmax,ccolor,cstyle,clegend,mode      ,&
                       ctitle1,ctitle2,ctitle3,ctext,caxis_title)

!-------------------------------------------------------------------------------
!
! Description:
! plots ozone layers from radiosonde,satellite data and model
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
! Initial    20010613   Antje Dethof
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:
!-------------------------------------------------------------------------------
!===============================================================================

  REAL, INTENT(IN) :: &
    array(nselect,nlines) ,&!
    numbers(nselect)      ,&!
    pres(nselect)         ,&!
    pres_b(nselect)         ,&!
    cint(2),cmin(2),cmax(2) 

  INTEGER, INTENT(IN) :: &
    nselect   ,&!      
    nlines    ,&!
    ncurves  

  CHARACTER(LEN=*),INTENT(IN) :: ctitle1,ctitle2,ctitle3,ctext,&
                                 caxis_title(2)

  CHARACTER(LEN=*),INTENT(IN) :: clegend(nlines), mode,&
                                 ccolor(nlines),cstyle(nlines)

  CHARACTER(LEN=11) :: lpap
  INTEGER, PARAMETER :: nplotx = 1        ! Number of plots in the x direction
  INTEGER, PARAMETER :: nploty = 4        ! Number of plots in the y direction
  REAL, PARAMETER :: xoffy = 2.8          ! Offset of each plot
  REAL, PARAMETER :: yoffx = 1.0
  REAL            :: yleg, psubx, psuby, tick
  CHARACTER(LEN=10) :: ctem 
  CHARACTER (LEN=40):: chpres=""
  CHARACTER (LEN=7) :: ctop(nselect), cbot(nselect),cnum(nselect)
  CHARACTER(LEN=10):: ctick_list(nselect)
  CHARACTER (LEN=80):: &
    txt1=" "        ! help string

  INTEGER ::  icontlev,iplot,jx,jy,isymbol,i,j,ii,il

  REAL :: xx(nselect*2), yy(nselect*2),xpos,ypos,px(2),py(2),&
          xxt(nselect),yyt(nselect),pres_num(nselect)

!-------------------------------------------------------------------------------
! Begin Subroutine mag_profile_plot
!-------------------------------------------------------------------------------
  PRINT*,'Begin mag_profile_plot.f90'

!-------------------------------------------------------------------------------
! Section 1: Set up
!-------------------------------------------------------------------------------
! Section 1.1: Set up super_page layout
!-------------------------------------------------------------------------------
  CALL PSETC('PS_DEVICE','ps_a4')
  CALL PSETR('SUPER_PAGE_X_LENGTH',29.7)
  CALL PSETR('SUPER_PAGE_Y_LENGTH',21.)
  CALL PSETC('SUPER_PAGE_FRAME','OFF')
  CALL PSETC('PAGE_FRAME_COLOUR','BLACK')
  CALL PSETC('PAGE_ID_LINE','OFF')
  CALL PSETC('PAGE_ID_LINE_SYSTEM_PLOT','OFF')
  CALL PSETC('PAGE_ID_LINE_DATE_PLOT','OFF')
  CALL PSETC('PAGE_ID_LINE_ERRORS_PLOT','OFF')
  CALL PSETC('PAGE_ID_LINE_LOGO_PLOT','OFF')
  CALL PSETR('PAGE_ID_LINE_HEIGHT',0.25)
  CALL PSETC('SUBPAGE_MAP_PROJECTION','NONE')
  CALL PSETC('LEGEND','ON')

!-------------------------------------------------------------------------------
! Section 1.2: Set up page layout
!-------------------------------------------------------------------------------
  xpos =  0.
  ypos = 0.
  CALL PSETR('PAGE_X_LENGTH',20.)
  CALL PSETR('PAGE_Y_LENGTH',21.)
  CALL PSETR('PAGE_X_POSITION',xpos)
  CALL PSETR('PAGE_Y_POSITION',ypos)
  CALL PSETC ('PAGE_FRAME' ,'OFF')
  CALL PSETC ('PAGE_FRAME_COLOUR' ,'BLACK')
!-------------------------------------------------------------------------------
! Section 1.3: Set up sub_page layout
!-------------------------------------------------------------------------------
  CALL PSETR('SUBPAGE_X_LENGTH',15.)
!  CALL PSETR('SUBPAGE_Y_LENGTH',15.)
!  CALL PSETR('SUBPAGE_X_POSITION',4.)
!  CALL PSETR('SUBPAGE_Y_POSITION',2.)
  CALL PSETR('SUBPAGE_Y_LENGTH',14.)
  CALL PSETR('SUBPAGE_X_POSITION',3.)
  CALL PSETR('SUBPAGE_Y_POSITION',3.)
  CALL PSETC ('SUBPAGE_FRAME' ,'on')
  CALL PSETC ('SUBPAGE_FRAME_COLOUR' ,'BLACK')
  CALL PSETC('PAGE_ID_LINE','OFF')
  CALL PSETC('PAGE_ID_LINE_SYSTEM_PLOT','OFF')
  CALL PSETC('PAGE_ID_LINE_DATE_PLOT','OFF')
  CALL PSETC('PAGE_ID_LINE_ERRORS_PLOT','OFF')
  CALL PSETC('PAGE_ID_LINE_LOGO_PLOT','OFF')

  call psetc('SUBPAGE_MAP_PROJECTION','NONE')


!-------------------------------------------------------------------------------
! Section 2.: Plot axis
!-------------------------------------------------------------------------------
!bottom axis
!-----------
  CALL PSETC('AXIS_TYPE',caxis_type_x)
  CALL PSETC('AXIS_ORIENTATION','HORIZONTAL')
  CALL PSETC('AXIS_POSITION','BOTTOM')
  CALL PSETR('AXIS_MIN_VALUE',cmin(1))
  CALL PSETR('AXIS_MAX_VALUE',cmax(1))
  CALL PSETC('AXIS_TICK_LABEL','ON')
  IF (TRIM(caxis_type_x) == 'REGULAR') CALL PSETR('AXIS_TICK_INTERVAL',cint(1))
  CALL PSETC('AXIS_TICK_LABEL_TYPE','NUMBER')
  CALL PSETC('AXIS_TICK_LABEL_LAST','ON')
  CALL PSETC('AXIS_TITLE','ON')
  CALL PSETC('AXIS_TITLE_TEXT',TRIM(caxis_title(1)))
  CALL PSETC('AXIS_TIP_TITLE','OFF')
  CALL PSETC('AXIS_TIP_TITLE_TEXT','hPa')
  CALL PAXIS

!top axis
!-----------
  CALL PSETC('AXIS_TYPE',caxis_type_x)
  CALL PSETC('AXIS_ORIENTATION','HORIZONTAL')
  CALL PSETC('AXIS_POSITION','TOP')
  CALL PSETR('AXIS_MIN_VALUE',cmin(1))
  CALL PSETR('AXIS_MAX_VALUE',cmax(1))
  CALL PSETC('AXIS_TICK_LABEL','OFF')
  CALL PSETC('AXIS_TITLE','OFF')
  CALL PSETC('AXIS_TIP_TITLE','OFF')
  CALL PAXIS

!normal right axis
!-----------
  CALL PSETC('AXIS_TYPE',caxis_type_y)
  CALL PSETC('AXIS_ORIENTATION','VERTICAL')
  CALL PSETC('AXIS_POSITION','RIGHT')
  CALL PSETR('AXIS_MIN_VALUE',cmin(2))
  CALL PSETR('AXIS_MAX_VALUE',cmax(2))
  CALL PSETC('AXIS_TITLE','OFF')

  CALL PSETC('AXIS_TICK','ON')
  CALL PSETC('AXIS_TICK_LABEL','OFF')
  CALL PSETR('AXIS_TICK_INTERVAL',cint(2))
  CALL PSETC('AXIS_MINOR_TICK','OFF')
  CALL PSETC('AXIS_TITLE','OFF')
  CALL PAXIS

!left axis
!-----------
  CALL PSETC('AXIS_TYPE',caxis_type_y)
!  CALL PSETC('AXIS_TYPE','REGULAR')
  CALL PSETC('AXIS_ORIENTATION','VERTICAL')
  CALL PSETC('AXIS_POSITION','LEFT')
  CALL PSETR('AXIS_MIN_VALUE',cmin(2))
  CALL PSETR('AXIS_MAX_VALUE',cmax(2))
  IF (TRIM(caxis_type_y) == 'REGULAR') CALL PSETR('AXIS_TICK_INTERVAL',cint(2))
  CALL PSETC('AXIS_TITLE','OFF')

  CALL PSETC('AXIS_TICK','ON')
  CALL PSETC('AXIS_TICK_LABEL','ON')
  CALL PSETC('AXIS_TICK_LABEL_TYPE','NUMBER')
  CALL PSETC('AXIS_TICK_LABEL_TYPE','NUMBER')
  CALL PSETC('AXIS_TICK_LABEL_LAST','ON')
  CALL PSETC('AXIS_MINOR_TICK','OFF')
  CALL PSETC('AXIS_TITLE','ON')
  CALL PSETC('AXIS_TITLE_TEXT',TRIM(caxis_title(2)))
  CALL PAXIS


!-------------------------------------------------------------------------------
! Section 3: Plot graph
!-------------------------------------------------------------------------------
  SELECT CASE (TRIM(mode))
  CASE('o3','o3knmi','pwc')
     DO i=1,ncurves
        DO j=1,nselect
           jj=2*j
           xx(jj-1)=array(j,i)
           xx(jj)=array(j,i)
           xx(jj)=array(j,i)
           IF (xx(jj) > cmax(1) .AND. xx(jj) < 100000.) xx(jj)=cmax(1)
           IF (xx(jj-1) > cmax(1)) xx(jj-1)=cmax(1)
           IF (xx(jj) < cmin(1)) xx(jj)=cmin(1)
           IF (xx(jj-1) < cmin(1)) xx(jj-1)=cmin(1)
           yy(jj-1)=pres(j)
           yy(jj)=pres_b(j)
        ENDDO
        CALL PSETC('GRAPH_TYPE','CURVE')
        CALL PSETC('GRAPH_SYMBOL','OFF')
        CALL PSETC('GRAPH_LINE_STYLE',cstyle(i))
        CALL PSETC('GRAPH_LINE_COLOUR',ccolor(i))
        CALL PSETI('GRAPH_LINE_THICKNESS',3)
        CALL PSET1R('GRAPH_CURVE_X_VALUES',xx,nselect*2)
        CALL PSET1R('GRAPH_CURVE_Y_VALUES',yy,nselect*2)
        CALL PSETR('GRAPH_X_SUPPRESS_ABOVE',10000.)
        CALL PSETC('LEGEND_ENTRY','ON')
        CALL PSETC('LEGEND_TEXT_COLOUR',ccolor(i))
        CALL PSETC('LEGEND_USER_TEXT',clegend(i))
        CALL PGRAPH
  ENDDO
  CASE('temp')
     DO i=1,ncurves
        DO j=1,nselect
           xxt(j)=array(j,i)
           yyt(j)=pres(j)
        ENDDO
        CALL PSETC('GRAPH_TYPE','CURVE')
        CALL PSETC('GRAPH_SYMBOL','OFF')
        CALL PSETC('GRAPH_LINE_STYLE',cstyle(i))
        CALL PSETC('GRAPH_LINE_COLOUR',ccolor(i))
        CALL PSETI('GRAPH_LINE_THICKNESS',3)
        CALL PSET1R('GRAPH_CURVE_X_VALUES',xxt,nselect)
        CALL PSET1R('GRAPH_CURVE_Y_VALUES',yyt,nselect)
        CALL PSETR('GRAPH_X_SUPPRESS_ABOVE',10000.)
        CALL PSETC('LEGEND_ENTRY','ON')
        CALL PSETC('LEGEND_TEXT_COLOUR',ccolor(i))
        CALL PSETC('LEGEND_USER_TEXT',clegend(i))
        CALL PGRAPH
     ENDDO
  END SELECT

  IF(cmin(1) < 0.) THEN
     px(1)=0.
     px(2)=0.
     py(1)=cmin(2) 
     py(2)=cmax(2)       
     CALL PSETC('GRAPH_TYPE','CURVE')
     CALL PSETC('GRAPH_SYMBOL','OFF')
     CALL PSETC('GRAPH_LINE_STYLE','SOLID')
     CALL PSETC('GRAPH_LINE_COLOUR','BLACK')
     CALL PSETI('GRAPH_LINE_THICKNESS',1)
     CALL PSET1R('GRAPH_CURVE_X_VALUES',px,2)
     CALL PSET1R('GRAPH_CURVE_Y_VALUES',py,2)
     CALL PSETC('LEGEND_ENTRY','OFF')
     CALL PGRAPH
  ENDIF

!-------------------------------------------------------------------------------
! Section 4: Plot title
!-------------------------------------------------------------------------------
  CALL PSETC('TEXT_COLOUR','BLACK')
  CALL PSETR('TEXT_REFERENCE_CHARACTER_HEIGHT',1.0)
  CALL PSETR('TEXT_LINE_SPACE_RATIO',2.0)
  CALL PSETI('TEXT_LINE_COUNT',4)

  CALL PSETR('TEXT_LINE_HEIGHT_RATIO_1',0.7)
  CALL PSETC('TEXT_LINE_1',TRIM(ctitle1))
  CALL PSETR('TEXT_LINE_HEIGHT_RATIO_2',0.6)
  CALL PSETC('TEXT_LINE_2',TRIM(ctitle2))
  CALL PSETR('TEXT_LINE_HEIGHT_RATIO_3',0.5)
  CALL PSETC('TEXT_LINE_3',TRIM(ctitle3))
  CALL PSETR('TEXT_LINE_HEIGHT_RATIO_4',0.5)
  CALL PSETC('TEXT_LINE_4',TRIM(ctext))

  call ptext

!-------------------------------------------------------------------------------
! Section 2.2: Plot number of obs per layer
!-------------------------------------------------------------------------------
! Section 2.2a: Set up new page and textbox
!-------------------------------------------------------------------------------
  CALL PNEW('PAGE')
  CALL PSETR ('PAGE_X_GAP' ,0.)
  CALL PSETR ('PAGE_Y_GAP' ,0.)

  CALL PSETR ('PAGE_X_POSITION' ,19.)
  CALL PSETR ('PAGE_Y_POSITION' ,3.)
  CALL PSETR ('PAGE_X_LENGTH' ,9.)
  CALL PSETR ('PAGE_Y_LENGTH' ,17.)

  CALL PSETC ('PAGE_FRAME' ,'off')
  CALL PSETC ('PAGE_FRAME_COLOUR' ,'BLACK')
  CALL PSETC ('PAGE_ID_LINE', 'off')
  CALL PSETR ('PAGE_ID_LINE_HEIGHT' ,.2)

  CALL PSETR ('SUBPAGE_X_POSITION' ,0.)
  CALL PSETR ('SUBPAGE_Y_POSITION' ,0.)
  CALL PSETR ('SUBPAGE_X_LENGTH' ,9.)
  CALL PSETR ('SUBPAGE_Y_LENGTH' ,17.)
  CALL PSETC ('SUBPAGE_FRAME' ,'off')
  CALL PSETC ('SUBPAGE_FRAME_COLOUR' ,'BLACK')

  CALL PSETC ('TEXT_COLOUR', 'BLACK')
  CALL PSETC ('TEXT_MODE', 'POSITIONAL')
  CALL PSETC ('TEXT_JUSTIFICATION', 'LEFT')
  CALL PSETC ('TEXT_BORDER', 'OFF')

! first text box: write title
  CALL PSETR ('TEXT_BOX_Y_POSITION', 11.5)
  CALL PSETR ('TEXT_BOX_Y_LENGTH', 1.)
  CALL PSETR ('TEXT_BOX_X_POSITION', 1.0)
  CALL PSETR ('TEXT_BOX_X_LENGTH', 8.)
  CALL PSETI ('TEXT_LINE_COUNT', 1)
  CALL PSETR ('TEXT_REFERENCE_CHARACTER_HEIGHT', 1.0)
  CALL PSETC ('TEXT_QUALITY', 'MEDIUM')
  CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_1', 1.)
  WRITE(TXT1,'(''Number of obs: '')') 
  CALL PSETC ('TEXT_LINE_1', TRIM(TXT1))
  CALL PTEXT

! preparations for text box 2 and 3
  Do i=1,nselect
     WRITE(ctop(i),'(F7.2)') pres(i)
     WRITE(cbot(i),'(F7.2)') pres_b(i)
     WRITE(cnum(i),'(I7)') INT(numbers(i))
  ENDDO
  Do i=nselect+1,16
     ctop(i)=""
     cbot(i)=""
     cnum(i)=""
  ENDDO

  CALL PSETI ('TEXT_LINE_COUNT', 8)
  CALL PSETR ('TEXT_REFERENCE_CHARACTER_HEIGHT', 1.0)
  CALL PSETC ('TEXT_QUALITY', 'MEDIUM')
  CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_1', 1.5)
  CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_2', 1.5)
  CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_3', 1.5)
  CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_4', 1.5)
  CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_5', 1.5)
  CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_6', 1.5)
  CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_7', 1.5)
  CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_8', 1.5)


  SELECT CASE (TRIM(mode))
  CASE('o3','o3knmi','pwc')
!second text box: write first 7 layers
     CALL PSETR ('TEXT_BOX_Y_POSITION', 7.5)
     CALL PSETR ('TEXT_BOX_Y_LENGTH', 4.0)
     CALL PSETR ('TEXT_BOX_X_POSITION', 1.0)
     CALL PSETR ('TEXT_BOX_X_LENGTH', 8.)
     TXT1=TRIM(ADJUSTL(ctop(1)))//' - '//TRIM(ADJUSTL(cbot(1)))//' hPa: '//TRIM(cnum(1))
     CALL PSETC ('TEXT_LINE_1', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(2)))//' - '//TRIM(ADJUSTL(cbot(2)))//' hPa: '//TRIM(cnum(2))
     CALL PSETC ('TEXT_LINE_2', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(3)))//' - '//TRIM(ADJUSTL(cbot(3)))//' hPa: '//TRIM(cnum(3))
     CALL PSETC ('TEXT_LINE_3', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(4)))//' - '//TRIM(ADJUSTL(cbot(4)))//' hPa: '//TRIM(cnum(4))
     CALL PSETC ('TEXT_LINE_4', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(5)))//' - '//TRIM(ADJUSTL(cbot(5)))//' hPa: '//TRIM(cnum(5))
     CALL PSETC ('TEXT_LINE_5', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(6)))//' - '//TRIM(ADJUSTL(cbot(6)))//' hPa: '//TRIM(cnum(6))
     CALL PSETC ('TEXT_LINE_6', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(7)))//' - '//TRIM(ADJUSTL(cbot(7)))//' hPa: '//TRIM(cnum(7))
     CALL PSETC ('TEXT_LINE_7', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(8)))//' - '//TRIM(ADJUSTL(cbot(8)))//' hPa: '//TRIM(cnum(8))
     CALL PSETC ('TEXT_LINE_8', TRIM(TXT1))
     CALL PTEXT

!third text box: write last 7 or 8  layers
     CALL PSETR ('TEXT_BOX_Y_POSITION', 3.5)
     CALL PSETR ('TEXT_BOX_X_POSITION', 1.0)
     CALL PSETR ('TEXT_BOX_X_LENGTH', 5.)
     CALL PSETR ('TEXT_BOX_Y_LENGTH', 4.0)

     TXT1=TRIM(ADJUSTL(ctop(9)))//' - '//TRIM(ADJUSTL(cbot(9)))//' hPa: '//TRIM(cnum(9))
     CALL PSETC ('TEXT_LINE_1', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(10)))//' - '//TRIM(ADJUSTL(cbot(10)))//' hPa: '//TRIM(cnum(10))
     CALL PSETC ('TEXT_LINE_2', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(11)))//' - '//TRIM(ADJUSTL(cbot(11)))//' hPa: '//TRIM(cnum(11))
     CALL PSETC ('TEXT_LINE_3', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(12)))//' - '//TRIM(ADJUSTL(cbot(12)))//' hPa: '//TRIM(cnum(12))
     CALL PSETC ('TEXT_LINE_4', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(13)))//' - '//TRIM(ADJUSTL(cbot(13)))//' hPa: '//TRIM(cnum(13))
     CALL PSETC ('TEXT_LINE_5', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(14)))//' - '//TRIM(ADJUSTL(cbot(14)))//' hPa: '//TRIM(cnum(14))
     CALL PSETC ('TEXT_LINE_6', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(15)))//' - '//TRIM(ADJUSTL(cbot(15)))//' hPa: '//TRIM(cnum(15))
     CALL PSETC ('TEXT_LINE_7', TRIM(TXT1))
     TXT1=""
     CALL PSETC ('TEXT_LINE_8', TRIM(TXT1))
     CALL PTEXT
  CASE('temp')
!second text box: write first 8 layers
     CALL PSETR ('TEXT_BOX_Y_POSITION', 7.5)
     CALL PSETR ('TEXT_BOX_Y_LENGTH', 4.0)
     CALL PSETR ('TEXT_BOX_X_POSITION', 1.0)
     CALL PSETR ('TEXT_BOX_X_LENGTH', 8.)
     TXT1=TRIM(ADJUSTL(ctop(1)))//' hPa: '//TRIM(cnum(1))
     CALL PSETC ('TEXT_LINE_1', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(2)))//' hPa: '//TRIM(cnum(2))
     CALL PSETC ('TEXT_LINE_2', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(3)))//' hPa: '//TRIM(cnum(3))
     CALL PSETC ('TEXT_LINE_3', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(4)))//' hPa: '//TRIM(cnum(4))
     CALL PSETC ('TEXT_LINE_4', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(5)))//' hPa: '//TRIM(cnum(5))
     CALL PSETC ('TEXT_LINE_5', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(6)))//' hPa: '//TRIM(cnum(6))
     CALL PSETC ('TEXT_LINE_6', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(7)))//' hPa: '//TRIM(cnum(7))
     CALL PSETC ('TEXT_LINE_7', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(8)))//' hPa: '//TRIM(cnum(8))
     CALL PSETC ('TEXT_LINE_8', TRIM(TXT1))
     CALL PTEXT

!third text box: write last 8 layers
     CALL PSETR ('TEXT_BOX_Y_POSITION', 3.5)
     CALL PSETR ('TEXT_BOX_X_POSITION', 1.0)
     CALL PSETR ('TEXT_BOX_X_LENGTH', 5.)
     CALL PSETR ('TEXT_BOX_Y_LENGTH', 4.0)

     TXT1=TRIM(ADJUSTL(ctop(9)))//' hPa: '//TRIM(cnum(9))
     CALL PSETC ('TEXT_LINE_1', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(10)))//' hPa: '//TRIM(cnum(10))
     CALL PSETC ('TEXT_LINE_2', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(11)))//' hPa: '//TRIM(cnum(11))
     CALL PSETC ('TEXT_LINE_3', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(12)))//' hPa: '//TRIM(cnum(12))
     CALL PSETC ('TEXT_LINE_4', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(13)))//' hPa: '//TRIM(cnum(13))
     CALL PSETC ('TEXT_LINE_5', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(14)))//' hPa: '//TRIM(cnum(14))
     CALL PSETC ('TEXT_LINE_6', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(15)))//' hPa: '//TRIM(cnum(15))
     CALL PSETC ('TEXT_LINE_7', TRIM(TXT1))
     TXT1=TRIM(ADJUSTL(ctop(16)))//' hPa: '//TRIM(cnum(16))
     CALL PSETC ('TEXT_LINE_8', TRIM(TXT1))
     CALL PTEXT
  END SELECT
RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE mag_profile_plot

SUBROUTINE PCURVE(XFIELD,IXLEN,YFIELD,IYLEN,YFL2,    &
               XXF,JXLEN,YYF,JYLEN,XX,YY,XXX,YYY)
!
!     PCURVE - PLOT X/Y CURVES
!
!     INPUT:
!        XFIELD:  ARRAY HOLDING X VALUES OF CURVE
!        IXLEN:   LENGTH OF XFIELD
!        YFIELD:  ARRAY HOLDING Y VALUES OF CURVE
!        IYLEN:   LENGTH OF YFIELD
!
!     CALLS:
!        PENQR
!        PENQC
!        PENQI
!        PSMOOD
!        GSPLCI
!        GSTXCI
!        GPL
!        PPLSYM
!        PBLAN
!        PGRXY
!        PGRDTE
!
!     CALLED BY:
!        PGRAPH
!
!*    WRITTEN: P O'SULLIVAN 19 APRIL 1991
!*
!*    MODIFIED: P O SULLIVAN 6/8/91 (MAKE XXXLEN FROM AXMIN/AXMAX)
!*              P O SULLIVAN 6/8/91 (ADD SUPPRESS_X/Y)
!*              P O SULLIVAN 14/8/91 (ADD PGRXY)
!*              P O SULLIVAN 14/8/91 (XXF/YYF FOR ONE SYMBOL ONLY)
!*              P O SULLIVAN 2/9/91 (ADD JXLEN/JYLEN)
!*              P O SULLIVAN 22/10/91 (CHAINDOT=CHAIN_DOT)
!*              P O SULLIVAN 22/10/91 (MIN>MAX)
!*              P O SULLIVAN 22/11/91 (INCLUDE DATE/TIME AXIS)
!*              P O SULLIVAN 30/1/92 (INCREASE EPSTO 0.0005)
!*              P O SULLIVAN  2/4/92 (CHANGE 'DROP' OPTION)
!*              P O SULLIVAN 25/11/92 (SAVE TEXT COMPOSITION)
!*              P O SULLIVAN 18/1/93 (USE XMIN AND XMAX FOR OUT_OF_RANGE)
!*              P O SULLIVAN 25/4/95 (ADD MODE=GEOGRAPHIC)
!*              P O SULLIVAN 25/4/95 (ORRECT LEGEND PROB WITH SYMBOLS)
!*              P O SULLIVAN 22/8/95 (ADD LEGEND_TYPE=75)
!*              P O SULLIVAN 29/3/96 (ADD DYN MEM FOR BLANKING)
!*              P O SULLIVAN 11/10/96 (CORR LABEL_UNITS= USER)
!*              P O SULLIVAN 11/10/96 (NEW PSMOOD+ DYNAMIC MEMORY)
!*              P O SULLIVAN 6/10/98 (NEW DATE/TIME STYLE)
!*              P O SULLIVAN 6/1/99 (CORRECT COLOUR ALLOCATION)
!*              P O SULLIVAN 15/4/99 (DATE on Y axis)
!*
      CHARACTER*3 GBLANK,LEGON,LEGTRY,LINON
      CHARACTER*40 COL,MCOLR,TCXPOS,TCYPOS,SYMB,UTEX
      CHARACTER*10 MMODE,STYL,MSTYL,CINTER,PMODE,LUNH,LUNV
      CHARACTER*16 CMETH
      REAL COLRED,COLGREEN,COLBLUE
      REAL CCOLRED,CCOLGREEN,CCOLBLUE
      DIMENSION XFIELD(IXLEN),YFIELD(IYLEN),XXF(JXLEN),YYF(JYLEN)
      DIMENSION XXXF(4),YYYF(4),YFL2(*)
      LOGICAL PIFSET
!
!
!     COMMON BLOCKS PCOMVC, PCOMVR, PCOMVI, PCOMSI, PCOMSC AND PCOMSP
!   Modified: Arne Jorgensen 9/12/1997:
!       NEW COMMON BLOCK PCOMCC for Colours
!           Arne Jorgensen 18 August 1999
!           Set MAXPAR to 2000
!
!           *     THESE CONTAIN THE CURRENT AND DEFAULT VALUES OF ALL PARAMETERS,
!     AND THEIR NAMES, POINTERS AND CONTROL INFORMATION.
!
!
!     MAXPAR   THE MAXIMUM NUMBER OF PARAMETERS
!
!     NPAR     THE CURRENT NUMBER OF PARAMETERS
!
!     IVAL     CURRENT VALUES OF INTEGER PARAMETERS
!     RVAL     CURRENT VALUES OF REAL PARAMETERS
!     CVAL     CURRENT VALUES OF CHARACTER PARAMETERS
!
!     IDEF     DEFAULT VALUES OF INTEGER PARAMETERS
!     RDEF     DEFAULT VALUES OF REAL PARAMETERS
!     CDEF     DEFAULT VALUES OF CHARACTER PARAMETERS
!
!     POINT    IS AN ARRAY OF POINTERS FOR THE PARAMETERS
!              THE POINTER IS RELATIVE TO THE ?VAL AND SIZE? ARRAYS.
!
!     APNT     POINTER TO THE ACTUAL ARRAY (RELATIVE TO PCOMA ARRAYS)
!              OF ARRAY PARAMETERS.
!
!     ISIZE1   SIZE OF 1ST DIMENSION OF ARRAYS
!     ISIZE2   SIZE OF 2ND DIMENSION OF ARRAYS
!     ISIZE3   SIZE OF 3RD DIMENSION OF ARRAYS
!     ICHLEN   LENGTH OF ELEMENT IN CHARACTER ARRAY
!
!     NAMES    IS A LIST OF THE KNOWN PARAMETER NAMES
!
!     CONT     IS A CONTROL ARRAY INDICATING WHAT THE STATE OF THE
!              PARAMETER IS AS DESCRIBED BELOW
!
!     (1:1)    THE TYPE OF THE PARAMETER (I, R, C) OR
!              THE DIMENSIONALITY OF AN ARRAY PARAMETER
!     (2:2)    STATE OF THE PARAMETER (N=NOT SET, S=SET)
!     (3:3)    THE TYPE OF DIMENSIONED PARAMETERS
!
      INTEGER        MAXPAR
      PARAMETER      ( MAXPAR = 2000 )

      REAL            RVAL, RDEF, COLOURRED,COLOURGREEN,COLOURBLUE
      INTEGER         POINT, APNT, IVAL, IDEF, NPAR, PPOINT
      CHARACTER*8     CONT
      CHARACTER*32    NAMES
      CHARACTER*200   CVAL, CDEF

      COMMON /PCOMSC/ NAMES(MAXPAR),CONT(MAXPAR)
      COMMON /PCOMSI/ POINT(MAXPAR), PPOINT(MAXPAR)
      COMMON /PCOMSP/ NPAR, APNT(MAXPAR),    &
                     ISIZE1(MAXPAR), ISIZE2(MAXPAR), ISIZE3(MAXPAR),  &
                     ICHLEN(MAXPAR)

      COMMON /PCOMVC/ CVAL(MAXPAR), CDEF(MAXPAR)
      COMMON /PCOMVR/ RVAL(MAXPAR), RDEF(MAXPAR)
      COMMON /PCOMVI/ IVAL(MAXPAR), IDEF(MAXPAR)
    COMMON /PCOMCC/ COLOURRED,COLOURGREEN,COLOURBLUE
!
!     COMMON DECK PCOMA - ARRAYS FOR POINTER OFFSETS AND DYNAMIC
!                         MEMORY MANAGEMENT
!
      REAL         RPARR
      INTEGER      IPARR, IFRAG, RFRAG, CFRAG
      CHARACTER*1  CPARR

      INTEGER jylen,jxlen,ixlen,iylen,jk,numv,numval,numj,lshdcn,jband,nnum,ibreak,&
            mthk,mstyle,mindex,hgt,legin,legut,jbot,jtop,numc,jlef,jrig,ilef,irig,&
            ibot,itop,iptr2,jleg,ispace,iptr,j,ggap,isize3,ichlen,isize1,isize2,eps,idatxx,&
            ixrev,istyle,iyrev,ithk

      REAL xx,yyf,yyy,xxx,yy,yfield,xfield,xxf,yfl2,x2,yymin,yymax,y2,yydrop,xxxf,yyyf,xxdrop,&
            y1,x1,ydrop,xdrop,xxmax,yyylen,xxxlen,xlen,ylen,rylen,rxlen,rynlen,xxmin,rxnlen,&
            xmin,xmax,xlog,ylog,ymin,ymax,axmin,axmax,aymin,aymax

      COMMON      /PCOMAI/ IPARR(1)
      COMMON      /PCOMAR/ RPARR(1)
      COMMON      /PCOMAC/ CPARR(1)
      COMMON      /PCOMFI/ IFRAG(1)
      COMMON      /PCOMFR/ RFRAG(1)
      COMMON      /PCOMFC/ CFRAG(1)


      EPS=0.0005
!
!     CHECK ARRAY LENGTHS
!     -------------------
      IF(IXLEN.GT.JXLEN.OR.IYLEN.GT.JYLEN)THEN
          CALL PERRH2(4508,'ARRAY SIZE TOO BIG FOR CURVE PLOTTING ', &
              'GRAPH_INPUT_X_VALUES','SERIOUS','PCURVE',IERR)
          RETURN
      ENDIF
!
!     GET MAGICS PARAMETERS
!     ---------------------
      CALL PENQI('$AXIS_DATE_FORMAT',IDATXX)
      CALL PENQR('$SUBPAGE_X_LENGTH',XLEN)
      CALL PENQR('$SUBPAGE_Y_LENGTH',YLEN)
      CALL PENQC('$GRAPH_TICK_X_POSITIONING',TCXPOS)
      CALL PENQC('$GRAPH_TICK_Y_POSITIONING',TCYPOS)
      CALL PENQC('GRAPH_SYMBOL',SYMB)
      CALL PENQC('GRAPH_LINE',LINON)
      CALL PENQC('GRAPH_BLANKING',GBLANK)
      CALL PENQR('GRAPH_BLANKING_GAP',GGAP)
      CALL PENQC('GRAPH_CURVE_METHOD',CMETH)
      CALL PENQC('GRAPH_CURVE_INTERPOLATION',CINTER)
      CALL PENQC('LEGEND',LEGON)
      CALL PENQC('LEGEND_ENTRY',LEGTRY)
      CALL PENQC('GRAPH_POSITION_MODE',PMODE)
      CALL PENQC('$GRAPH_X_LABEL_UNITS',LUNH)
      CALL PENQC('$GRAPH_Y_LABEL_UNITS',LUNV)
      IF(LINON.EQ.'OFF'.AND.SYMB.EQ.'OFF')RETURN
      IF(GBLANK.EQ.'ON')THEN
         ISPACE=IXLEN*4+120
         CALL PGTA1R(IPTR,ISPACE,IERR)
         IF(IERR.NE.0)GBLANK='OFF'
         IPTR2=IPTR+IXLEN*2+60
      ENDIF
!
!     SYMBOLS ONLY
!     ------------
      JLEG=0
      IF(SYMB.EQ.'SYMBOLS_ONLY')THEN
         LINON='OFF'
         SYMB='ON'
         JLEG=75
      ENDIF
!
!     COPY THE X ARRAY
!     ----------------
      DO 100 J=1,IXLEN
         XXF(J)=XFIELD(J)
100   CONTINUE
!
!     COPY THE Y ARRAY
!     ----------------
      DO 110 J=1,IYLEN
         YFIELD(J)=YFL2(J)
110   CONTINUE
!
!     IF DATA HAS TO BE TRANSLATED
!     ----------------------------
      IF(PMODE.EQ.'GEOGRAPHIC')THEN
         CALL PAPROJ(XXF,YFIELD,IXLEN)
      ENDIF
!
!     DATE/TIME AXIS? - CONVERT TO REGULAR
!     ------------------------------------
      IF(IDATXX.EQ.1.AND.   &
         (TCXPOS.EQ.'DAYS'.OR.TCXPOS.EQ.'MONTHS'.OR.  &
         TCXPOS.EQ.'HOURS'.OR.TCXPOS.EQ.'YEARS'))THEN
         CALL PGRDTE(XXF,IXLEN)
      ENDIF
!
!     CALCULATE UNIT GRAPH LENGTH
!     ---------------------------
      CALL PGRXY(XXXLEN,YYYLEN,AXMIN,AXMAX,AYMIN,AYMAX, &
                       XMIN,XMAX,YMIN,YMAX,XLOG,YLOG)
!
!     FIX-UP FOR POSITION LIST
!     ------------------------
      IF(TCXPOS.EQ.'POSITION_LIST')THEN
         CALL PENQR('$GRAPH_X_MIN',XMIN)
         CALL PENQR('$GRAPH_X_MAX',XMAX)
         RXNLEN=0.0
         RXLEN=XLEN
         IF (LUNH.EQ.'USER') THEN
            CALL PENQR('$GRAPH_X_MIN',RXNLEN)
            CALL PENQR('$GRAPH_X_MAX',RXLEN)
         ENDIF
      ELSE IF(TCYPOS.EQ.'POSITION_LIST')THEN
         CALL PENQR('$GRAPH_Y_MIN',YMIN)
         CALL PENQR('$GRAPH_Y_MAX',YMAX)
         RYNLEN=0.0
         RYLEN=YLEN
         IF (LUNV.EQ.'USER') THEN
            CALL PENQR('$GRAPH_Y_MIN',RYNLEN)
            CALL PENQR('$GRAPH_Y_MAX',RYLEN)
         ENDIF
      ENDIF
!
!     CONVERT MAX/MIN TO REGULAR IF DATE/TIME AXIS
!     --------------------------------------------
      IF(TCXPOS.EQ.'DAYS'.OR.TCXPOS.EQ.'MONTHS'.OR. &
         TCXPOS.EQ.'HOURS'.OR.TCXPOS.EQ.'YEARS')THEN
         IF(IDATXX.EQ.1)THEN
            CALL PGRDTE(AXMIN,1)
            CALL PGRDTE(AXMAX,1)
            CALL PGRDTE(XMIN,1)
            CALL PGRDTE(XMAX,1)
            XXXLEN=XLEN/(AXMAX-AXMIN)
         ENDIF
         TCXPOS='REGULAR'
      ENDIF
      IF(TCYPOS.EQ.'DAYS'.OR.TCYPOS.EQ.'MONTHS'.OR. &
         TCYPOS.EQ.'HOURS'.OR.TCYPOS.EQ.'YEARS')THEN
         IF(IDATXX.EQ.1)THEN
            CALL PGRDTE(AXMIN,1)
            CALL PGRDTE(AXMAX,1)
            CALL PGRDTE(XMIN,1)
            CALL PGRDTE(XMAX,1)
            XXXLEN=XLEN/(AXMAX-AXMIN)
         ENDIF
         TCYPOS='REGULAR'
      ENDIF
!
!     CHECK FOR REVERSE AXES (XMIN>XMAX)
!     ---------------------------------
      IXREV=0
      IF(AXMIN.GT.AXMAX)THEN
        IXREV=1
        XMIN=XMIN+EPS
        XMAX=XMAX-EPS
      ELSE
        IXREV=0
        XMIN=XMIN-EPS
        XMAX=XMAX+EPS
      ENDIF
      IF(AYMIN.GT.AYMAX)THEN
        IYREV=1
        YMIN=YMIN+EPS
        YMAX=YMAX-EPS
      ELSE
        IYREV=0
        YMIN=YMIN-EPS
        YMAX=YMAX+EPS
      ENDIF
!
!     GET NORMAL CURVE ATTRIBUTES
!     ---------------------------
      CALL PENQC('GRAPH_LINE_COLOUR',COL)
      CALL PENQC('GRAPH_LINE_STYLE',STYL)
      CALL PENQI('GRAPH_LINE_THICKNESS',ITHK)
      CALL MFINDCOLOUR(COL,CCOLRED,CCOLGREEN,CCOLBLUE)
      IF(STYL.EQ.'SOLID')THEN
        ISTYLE=0
      ELSE IF(STYL.EQ.'DOT')THEN
        ISTYLE=1
      ELSE IF(STYL.EQ.'DASH')THEN
        ISTYLE=2
      ELSE IF(STYL.EQ.'CHAIN_DOT')THEN
        ISTYLE=3
      ELSE IF(STYL.EQ.'CHAIN_DASH')THEN
        ISTYLE=4
      ENDIF
!
!     GET MISSING DATA ATTRIBUTES
!     ---------------------------
      CALL PENQC('GRAPH_MISSING_DATA_MODE',MMODE)
      IF(MMODE.NE.'IGNORE')THEN
         CALL PENQR('$GRAPH_X_MIN',XXMIN)
         CALL PENQR('$GRAPH_X_MAX',XXMAX)
         CALL PENQR('$GRAPH_Y_MIN',YYMIN)
         CALL PENQR('$GRAPH_Y_MAX',YYMAX)
         CALL PENQC('GRAPH_MISSING_DATA_STYLE',MSTYL)
         CALL PENQC('GRAPH_MISSING_DATA_COLOUR',MCOLR)
         CALL PENQI('GRAPH_MISSING_DATA_THICKNESS',MTHK)
         CALL MFINDCOLOUR(MCOLR,COLRED,COLGREEN,COLBLUE)
         IF(MSTYL.EQ.'SOLID')THEN
           MSTYLE=0
         ELSE IF(MSTYL.EQ.'DOT')THEN
           MSTYLE=1
         ELSE IF(MSTYL.EQ.'DASH')THEN
           MSTYLE=2
         ELSE IF(MSTYL.EQ.'CHAIN_DOT')THEN
           MSTYLE=3
         ELSE IF(MSTYL.EQ.'CHAIN_DASH')THEN
           MSTYLE=4
         ENDIF
      ENDIF
!
!     IF LEGEND REQUIRED - STORE INFORMATION
!     --------------------------------------
      IF(LEGON.EQ.'ON'.AND.LEGTRY.EQ.'ON')THEN
         CALL PENQI('$LEGEND_COUNT',LEGIN)
         LEGUT=LEGIN+1
         CALL PSAVI('$LEGEND_COUNT',LEGUT)
         CALL PSAVC('$LEGEND_LINE_COLOUR',COL)         
         CALL PSAVC('$LEGEND_LINE_STYLE',STYL)
         CALL PSAVI('$LEGEND_LINE_THICKNESS',ITHK)
         CALL PENQC('LEGEND_TEXT_COMPOSITION',UTEX)
         CALL PSAVC('LEGEND_TEXT_COMPOSITION','USER_TEXT_ONLY')
         IF(SYMB.NE.'OFF')THEN
            CALL PENQC('GRAPH_SYMBOL_COLOUR',MCOLR)
            CALL PSAVC('$LEGEND_SYMBOL_COLOUR',MCOLR)
            CALL PENQI('GRAPH_SYMBOL_MARKER_INDEX',MINDEX)
            CALL PSAVI('$LEGEND_SYMBOL_MARKER',MINDEX)
            CALL PENQR('GRAPH_SYMBOL_HEIGHT',HGT)
            CALL PSAVR('$LEGEND_SYMBOL_HEIGHT',HGT)
            CALL PSAVI('$LEGEND_TYPE',71)
            IF(JLEG.EQ.75.OR.LINON.EQ.'OFF')THEN
               CALL PSAVI('$LEGEND_TYPE',75)
            ENDIF
         ELSE
            CALL PSAVI('$LEGEND_TYPE',70)
         ENDIF
         CALL PLEGST
         CALL PSAVC('LEGEND_TEXT_COMPOSITION',UTEX)
      ENDIF
      IBREAK=0
      NUMVAL=0
      NUMJ=0
!
!     MAJOR LOOP - TAKE EACH POINT IN TURN
!     ------------------------------------

      DO 224 JK=1,IXLEN
!
!      TEST FOR BREAK IN DATA - I.E. OUTSIDE GRAPH
!      -------------------------------------------
       IF(((XXF(JK).LT.XMIN.OR.XXF(JK).GT.XMAX).AND.IXREV.EQ.0) &
       .OR.((XXF(JK).GT.XMIN.OR.XXF(JK).LT.XMAX).AND.IXREV.EQ.1) &
       .OR.((YFIELD(JK).LT.YMIN.OR.YFIELD(JK).GT.YMAX).AND.IYREV.EQ.0) &
       .OR.((YFIELD(JK).GT.YMIN.OR.YFIELD(JK).LT.YMAX).AND.IYREV.EQ.1)) &
        THEN
!
!           POINT OUT OF RANGE - HANDLE MISSING DATA
!           ----------------------------------------
            IF(NUMVAL.GT.1)THEN
               NUMV=NUMVAL
!
!              BLANK AROUND CURVE IF REQUIRED
!              -----------------------------
               IF(GBLANK.EQ.'ON'.AND.LINON.EQ.'ON')THEN
                  CALL PBLAN(NUMV,XXF,YYF,GGAP,RPARR(IPTR+1), &
                             RPARR(IPTR2+1))
               ENDIF
!
!              SET UP NORMAL COLOUR, STYLE  ETC
!              --------------------------------
               IF(LINON.EQ.'ON')THEN
                  CALL PLATTR(ITHK,ISTYLE)
                  CALL MSETTEXTCOLOUR(CCOLRED,CCOLGREEN,CCOLBLUE)
                  CALL MSETPOLYLINECOLOUR(CCOLRED,CCOLGREEN,CCOLBLUE)
                  IF(CMETH.EQ.'ROUNDED')THEN
                     JBAND=1
                     CALL PSMOOD(NUMV,XXF,YYF,XX,YY,XXX,YYY,NNUM)
                     CALL MPOLYLINE(NNUM,XX,YY)
                  ELSE IF(CMETH.EQ.'BROKEN_STRAIGHT')THEN
                     DO I=1,NUMV,2
                        CALL MPOLYLINE(2,XXF(I),YYF(I))
                     END DO
                  ELSE
                     CALL MPOLYLINE(NUMV,XXF,YYF)
                  ENDIF
               ENDIF
!
!              PLOT SYMBOLS ON CURVE IF REQUIRED
!              ---------------------------------
               IF(SYMB.EQ.'ON')THEN
                  CALL PENQI('$LEGEND_SHADE_COUNT',LSHDCN)
                  CALL PPLSYM(XXF,YYF,NUMV)
                  CALL PSAVI('$LEGEND_SHADE_COUNT',LSHDCN)
               ENDIF
            ELSE IF(NUMVAL.EQ.1)THEN
               NUMV=NUMVAL
               IF(SYMB.EQ.'ON')THEN
                  CALL PENQI('$LEGEND_SHADE_COUNT',LSHDCN)
                  CALL PPLSYM(XXF,YYF,NUMV)
                  CALL PSAVI('$LEGEND_SHADE_COUNT',LSHDCN)
               ENDIF
            ENDIF
!
!           MISSING DATA TO BE DROPPED - SET DROP POINT
!           -------------------------------------------
            IF((MMODE.EQ.'DROP'.or.MMODE.EQ.'IGNORE') &
               .AND.IBREAK.EQ.0.AND.NUMVAL.GE.1)THEN
               IF(TCXPOS.EQ.'REGULAR')THEN
                  X2=(XXF(JK)-AXMIN)*XXXLEN
               ELSE IF(TCXPOS.EQ.'LOGARITHMIC')THEN
                  X2=(LOG10(XXF(JK))-LOG10(AXMIN))/XLOG*XLEN
               ELSE IF(TCXPOS.EQ.'POSITION_LIST')THEN
                  X2=(XXF(JK)-RXNLEN)/(RXLEN-RXNLEN)*XLEN
               ENDIF
               IF(TCYPOS.EQ.'REGULAR')THEN
                  Y2=(YFIELD(JK)-AYMIN)*YYYLEN
               ELSE IF(TCYPOS.EQ.'LOGARITHMIC')THEN
                  Y2=(LOG10(YFIELD(JK))-LOG10(AYMIN))/YLOG*YLEN
               ELSE IF(TCYPOS.EQ.'POSITION_LIST')THEN
                  Y2=(YFIELD(JK)-RYNLEN)/(RYLEN-RYNLEN)*YLEN
               ENDIF
               IBOT=0
               ITOP=0
               ILEF=0
               IRIG=0
               IF(XXF(JK).LT.XMIN)ILEF=1
               IF(XXF(JK).GT.XMAX)IRIG=1
               IF(YFIELD(JK).LT.YMIN)IBOT=1
               IF(YFIELD(JK).GT.YMAX)ITOP=1
               IF(IBOT.EQ.1.AND.(ILEF.EQ.1.OR.IRIG.EQ.1))IBOT=0
               IF(ITOP.EQ.1.AND.(ILEF.EQ.1.OR.IRIG.EQ.1))ITOP=0
               YDROP=YYF(NUMVAL)
               XDROP=XXF(NUMVAL)
               Y1=YYF(NUMVAL)
               X1=XXF(NUMVAL)
               IF(IRIG.EQ.1)THEN
                  YYYF(1)=Y1
                  XXXF(1)=X1
                  YYYF(2)= Y1 - (X1-XLEN)*(Y1-Y2)/(X1-X2)
                  XXXF(2)=XLEN
               ELSE IF(ILEF.EQ.1)THEN
                  YYYF(1)=Y1
                  XXXF(1)=X1
                  YYYF(2)=Y1 -(X1)*(Y1-Y2)/(X1-X2)
                  XXXF(2)=0.0
               ELSE IF(IBOT.EQ.1)THEN
                  YYYF(1)=Y1
                  XXXF(1)=X1
                  XXXF(2)=X1 - (Y1)*(X1-X2)/(Y1-Y2)
                  YYYF(2)=0.0
               ELSE IF(ITOP.EQ.1)THEN
                  YYYF(1)=Y1
                  XXXF(1)=X1
                  XXXF(2)=X1 - (Y1-YLEN)*(X1-X2)/(Y1-Y2)
                  YYYF(2)=YLEN
               ENDIF
!
!              BLANK AROND CURVE IF REQUIRED
!              -----------------------------
               IF(GBLANK.EQ.'ON')THEN
                  CALL PBLAN(2,XXXF,YYYF,GGAP,RPARR(IPTR+1),   &
                             RPARR(IPTR2+1))
               ENDIF
!
!              SET UP MISSING DATA COLOUR, STYLE  ETC
!              --------------------------------------
               IF(MMODE.EQ.'DROP') then
                     CALL PLATTR(MTHK,MSTYLE)
                     CALL MSETTEXTCOLOUR(COLRED,COLGREEN,COLBLUE)
                     CALL MSETPOLYLINECOLOUR(COLRED,COLGREEN,COLBLUE)
               endif
               CALL MPOLYLINE(2,XXXF,YYYF)
            ENDIF

!
!           MISSING DATA TO BE JOINED - SET JOIN POINT
!           ------------------------------------------
            IF(MMODE.EQ.'JOIN'.AND.IBREAK.EQ.0)THEN
               IF(JK.GT.1)THEN
                   XXDROP=XXF(NUMVAL)
                   YYDROP=YYF(NUMVAL)
               ELSE
                   XXDROP=0.0
                   YYDROP=0.0
               ENDIF
            ENDIF
            NUMVAL=0
            IBREAK=1
         ELSE
!
!           POSITION INSIDE LIMITS - IF THERE HAS BEEN A BREAK
!           PLOT NOW - ALSO COLLECT NEW POINT
!           --------------------------------------------------
            IF((MMODE.EQ.'DROP'.or.MMODE.EQ.'IGNORE')   &
               .AND.IBREAK.EQ.1.AND.LINON.EQ.'ON')THEN

               NUMC=2
               JBOT=0
               JTOP=0
               JLEF=0
               JRIG=0
               IF(XXF(JK-1).LT.XMIN)JLEF=1
               IF(XXF(JK-1).GT.XMAX)JRIG=1
               IF(YFIELD(JK-1).LT.YMIN)JBOT=1
               IF(YFIELD(JK-1).GT.YMAX)JTOP=1
               IF(JBOT.EQ.1.AND.(JLEF.EQ.1.OR.JRIG.EQ.1))JBOT=0
               IF(JTOP.EQ.1.AND.(JLEF.EQ.1.OR.JRIG.EQ.1))JTOP=0
               IF(TCXPOS.EQ.'REGULAR')THEN
                  X1=(XXF(JK-1)-AXMIN)*XXXLEN
               ELSE IF(TCXPOS.EQ.'LOGARITHMIC')THEN
                  X1=(LOG10(XXF(JK-1))-LOG10(AXMIN))/XLOG*XLEN
               ELSE IF(TCXPOS.EQ.'POSITION_LIST')THEN
                  X1=(XXF(JK-1)-RXNLEN)/(RXLEN-RXNLEN)*XLEN
               ENDIF
               IF(TCYPOS.EQ.'REGULAR')THEN
                  Y1=(YFIELD(JK-1)-AYMIN)*YYYLEN
               ELSE IF(TCYPOS.EQ.'LOGARITHMIC')THEN
                  Y1=(LOG10(YFIELD(JK-1))-LOG10(AYMIN))/YLOG*YLEN
               ELSE IF(TCYPOS.EQ.'POSITION_LIST')THEN
                  Y1=(YFIELD(JK-1)-RYNLEN)/(RYLEN-RYNLEN)*YLEN
               ENDIF
            ENDIF
            NUMVAL=NUMVAL+1
            IF(TCXPOS.EQ.'REGULAR')THEN
               XXF(NUMVAL)=(XXF(JK)-AXMIN)*XXXLEN
            ELSE IF(TCXPOS.EQ.'LOGARITHMIC')THEN
               XXF(NUMVAL)=(LOG10(XXF(JK))-LOG10(AXMIN))/XLOG*XLEN
            ELSE IF(TCXPOS.EQ.'POSITION_LIST')THEN
               XXF(NUMVAL)=(XXF(JK)-RXNLEN)/(RXLEN-RXNLEN)*XLEN
            ENDIF
            IF(TCYPOS.EQ.'REGULAR')THEN
               YYF(NUMVAL)=(YFIELD(JK)-AYMIN)*YYYLEN
            ELSE IF(TCYPOS.EQ.'LOGARITHMIC')THEN
               YYF(NUMVAL)=(LOG10(YFIELD(JK))-LOG10(AYMIN))/YLOG*YLEN
            ELSE IF(TCYPOS.EQ.'POSITION_LIST')THEN
               YYF(NUMVAL)=(YFIELD(JK)-RYNLEN)/(RYLEN-RYNLEN)*YLEN
            ENDIF
            IF((MMODE.EQ.'DROP'.or.MMODE.EQ.'IGNORE') &
               .and.LINON.EQ.'ON'.AND.IBREAK.EQ.1)THEN
               Y2=YYF(NUMVAL)
               X2=XXF(NUMVAL)
               IF(JRIG.EQ.1)THEN
                  IF(IRIG.EQ.0)THEN
                    WRITE(*,*)' AMBIGUOUS DROP OF CURVE'
                  ENDIF
                  YYYF(1)=Y2
                  XXXF(1)=X2
                  YYYF(2)= Y1 - (X1-XLEN)*(Y1-Y2)/(X1-X2)
                  XXXF(2)=XLEN
               ELSE IF(JLEF.EQ.1)THEN
                  IF(ILEF.EQ.0)THEN
                    WRITE(*,*)' AMBIGUOUS DROP OF CURVE'
                  ENDIF
                  YYYF(1)=Y2
                  XXXF(1)=X2
                  YYYF(2)= Y1 - (X1)*(Y1-Y2)/(X1-X2)
                  XXXF(2)=0.0
               ELSE IF(JBOT.EQ.1)THEN
                  IF(IBOT.EQ.0)THEN
                    WRITE(*,*)' AMBIGUOUS DROP OF CURVE'
                  ENDIF
                  YYYF(1)=Y2
                  XXXF(1)=X2
                  XXXF(2)=X1 - (Y1)*(X1-X2)/(Y1-Y2)
                  YYYF(2)=0.0
               ELSE IF(JTOP.EQ.1)THEN
                  IF(ITOP.EQ.0)THEN
                    WRITE(*,*)' AMBIGUOUS DROP OF CURVE'
                  ENDIF
                  YYYF(1)=Y2
                  XXXF(1)=X2
                  XXXF(2)=X1 - (Y1-YLEN)*(X1-X2)/(Y1-Y2)
                  YYYF(2)=YLEN
               ELSE
                  YYYF(1)=YDROP
                  XXXF(2)=XDROP
                  YYYF(2)=0.05
                  XXXF(2)=XDROP
                  YYYF(3)=0.05
                  XXXF(3)=XXF(NUMVAL)
                  YYYF(4)=YYF(NUMVAL)
                  XXXF(4)=XXF(NUMVAL)
                  NUMC=4
               ENDIF
!
!              BLANK AROUND CURVE IF REQUIRED
!              ------------------------------
               IF(GBLANK.EQ.'ON')THEN
                  CALL PBLAN(NUMC,XXXF,YYYF,GGAP,RPARR(IPTR+1), &
                             RPARR(IPTR2+1))
               ENDIF
!
!              SET UP MISSING DATA COLOUR, STYLE  ETC
!              --------------------------------------
               if (MMODE.EQ.'DROP') then
                     CALL PLATTR(MTHK,MSTYLE)
                     CALL MSETTEXTCOLOUR(COLRED,COLGREEN,COLBLUE)
                     CALL MSETPOLYLINECOLOUR(COLRED,COLGREEN,COLBLUE)
               endif
               CALL MPOLYLINE(NUMC,XXXF,YYYF)
               IBREAK=0
            ENDIF
            IF(LINON.EQ.'ON'.AND.MMODE.EQ.'JOIN'.AND.IBREAK.EQ.1)THEN
               XXXF(1)=XXDROP
               YYYF(1)=YYDROP
               XXXF(2)=XXF(NUMVAL)
               YYYF(2)=YYF(NUMVAL)
!
!              BLANK AROND CURVE IF REQUIRED
!              -----------------------------
               IF(GBLANK.EQ.'ON')THEN
                  CALL PBLAN(2,XXXF,YYYF,GGAP,RPARR(IPTR+1),  &
                             RPARR(IPTR2+1))
               ENDIF
!
!              SET UP MISSING DATA COLOUR, STYLE  ETC
!              --------------------------------------
               CALL PLATTR(MTHK,MSTYLE)
               CALL MSETTEXTCOLOUR(COLRED,COLGREEN,COLBLUE)
               CALL MSETPOLYLINECOLOUR(COLRED,COLGREEN,COLBLUE)
               CALL MPOLYLINE(2,XXXF,YYYF)
               IBREAK=0
               NUMJ=0
            ENDIF
!
!           IF ALL VALUES CALCULATED - PLOT CURVE
!           -------------------------------------
            IF(JK.EQ.IXLEN)THEN
               IF(NUMVAL.GT.1)THEN
                  NUMV=NUMVAL
!
!                 BLANK AROUND CURVE IF REQUIRED
!                 ------------------------------
                  IF(GBLANK.EQ.'ON'.AND.LINON.EQ.'ON')THEN
                     CALL PBLAN(NUMV,XXF,YYF,GGAP,RPARR(IPTR+1),  &
                             RPARR(IPTR2+1))
                  ENDIF
!
!                 SET UP NORMAL COLOUR, STYLE  ETC
!                 --------------------------------
                  IF(LINON.EQ.'ON')THEN
                     CALL PLATTR(ITHK,ISTYLE)
                     CALL MSETTEXTCOLOUR(CCOLRED,CCOLGREEN,CCOLBLUE)
                     CALL MSETPOLYLINECOLOUR(CCOLRED,CCOLGREEN,CCOLBLUE)
!
!                    APPLY SMOOTHING IF REQUIRED
!                    ---------------------------
                     IF(CMETH.EQ.'ROUNDED')THEN
                        JBAND=1
                        CALL PSMOOD(NUMV,XXF,YYF,XX,YY,XXX,YYY,NNUM)
                        CALL MPOLYLINE(NNUM,XX,YY)
                     ELSE IF(CMETH.EQ.'BROKEN_STRAIGHT') THEN
                        DO I=1,NUMV,2
                           CALL MPOLYLINE(2,XXF(I),YYF(I))
                        END DO
                     ELSE
                        CALL MPOLYLINE(NUMV,XXF,YYF)
                     ENDIF
                  ENDIF
!
!                 PLOT SYMBOLS ON CURVE IF REQUIRED
!                 ---------------------------------
                  IF(SYMB.EQ.'ON')THEN
                     CALL PENQI('$LEGEND_SHADE_COUNT',LSHDCN)
                     CALL PPLSYM(XXF,YYF,NUMV)
                     CALL PSAVI('$LEGEND_SHADE_COUNT',LSHDCN)
                  ENDIF
               ELSE IF(NUMVAL.EQ.1) THEN
                  NUMV=NUMVAL
                  IF(SYMB.EQ.'ON')THEN
                     CALL PENQI('$LEGEND_SHADE_COUNT',LSHDCN)
                     CALL PPLSYM(XXF,YYF,NUMV)
                     CALL PSAVI('$LEGEND_SHADE_COUNT',LSHDCN)
                  ENDIF
               ENDIF
            ENDIF
         ENDIF

224   CONTINUE
      IF(GBLANK.EQ.'ON')THEN
         CALL PRLA1R(IPTR)
      ENDIF
      RETURN
END SUBROUTINE PCURVE

END PROGRAM sat_hist_profile_plot
