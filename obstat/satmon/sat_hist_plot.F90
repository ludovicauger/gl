PROGRAM sat_hist_plot

!-------------------------------------------------------------------------------

! Description:
!   Program to plot standard OBS-FG plot from history netCDF files
!    produced by sat_monitor
!
!   - reads netCDF file
!   - plots a number of fields fields, selection is fixed in program
!
! Different plot versions depending on namelist parameter:
!    The following is valid for all data except radiances. Panels will be plotted
!    in a different order for those modes.
!
!  NAMLIST : 1) curves=obs_fg :
! -----------------------------
!     1st panel : OBS, FG                      |
!     2nd panel : OBS-FG, bias corr. OBS-FG    |   statistics for data for
!     3rd panel : stdv(OBS-FG)                 |
!     4th panel : n_all,n_displayed, n_active, n_used
!     4th panel if mode==o3 : n_all,n_displayed, n_active, n_used, n_not_active
!  NAMLIST : 2) curves=obs_fg_an :
! --------------------------------
!     1st panel : OBS, FG, ANA                 |
!     2nd panel : OBS-FG                       |   statistics for data for
!                 OBS-AN                       |    the selected flag
!     3rd panel : stdv(OBS-FG), stdv(OBS-AN)   |
!     4th panel : n_all,n_displayed, n_active, n_used
!     4th panel if mode==o3 : n_all,n_displayed, n_active, n_used, n_not_active
!  NAMLIST : 3) curves=obs_fg_an_bcor :
! -------------------------------------
!     1st panel : OBS, FG, ANA                 |
!     2nd panel : OBS-FG, bias corr. OBS-FG    |   statistics for data for
!                 OBS-AN, bias corr. OBS-AN    |    the selected flag
!     3rd panel : stdv(OBS-FG), stdv(OBS-AN)                 |
!     4th panel : n_all,n_displayed, n_active, n_used
!     4th panel if mode==o3 : n_all,n_displayed, n_active, n_used, n_not_active
!  NAMLIST : 4) curves=obs_fg_bcor :
! -------------------------------------
!     1st panel : OBS, FG,                     |
!     2nd panel : OBS-FG, bias corr. OBS-FG    |   statistics for data for
!     3rd panel : stdv(OBS-FG)                |
!     4th panel : n_all,n_displayed, n_active, n_used
!
!
! Selection of channels, area, surface type through namelist
!
! Plot titles : Taken from FILE_NC global attributes
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20010812   Christina K"opken
! update IBM 20020204   Christina K"opken
!            20020409   Antje Dethof: Introduced flexible time interval. 
!                                     Netcdf data do not have to be there 
!                                     at every time step.
!            20020419   Antje Dethof: Combine Christina's and Antje's versions
!            20020529   Niels Bormann: Added obs_fg_bcor plotting option
!            20020730   Antje Dethof: Changes in subroutine in_hist_nc, so that
!                            only requested fields are read (not whole arrays). 
!                            Changes in main program to plotarray, which now only
!                            contains data for requested plot_flag.
!            20021031   Antje Dethof: Include modes temp and pwc.
!            20021204   Niels Bormann: Bugfixes regarding time arrays/selection.
!            20030205   Pauline Butterworth: order of panels changed for radiances,
!                            maxsurf is increased to 4.
!            20030408   Matt Szyndel : Alter channel frequencies for GOES-12 on
!            20030429   Jonathan Smith :  use of mod_sat_common added  
!            20030617   Jonathan Smith :  changes made for mode = 'airs'  
!            20030807   Matt Szyndel : Bug fix on array_num = array_num_in 
!            20040729   Antje Dethof : added new mode o3knmi
!            20050323   Matt_Szyndel : added MTSAT
!            20060926   Rossana Dragani : added new mode o3msg
!            20071114   Niels Bormann: added mode pacrars, dbamv
!            20080301   M. DAHOUI    : implementation of a dynamical scaling (activated by LAutoScale in panel_plot routine)
!            20080429   M. DAHOUI    : add TCWV and RAINY from AMSRE, TMI and SSMIS
!            20080704   M. DAHOUI    : add MERIS TCWV
!            20090511   M. DAHOUI    : add SCATT 
!            20090511   M. DAHOUI    : add WINDSAT
!            20090708   M. DAHOUI    : add SOIL MOISTURE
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
    npanel=4   ,& ! number of panels on plot page (currently fixed)
    maxlines=5 ,& ! maximal number of lines per panel
    maxsurf=4  ,&! maximal number of surface types for one single measurement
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
    ind_chan(maxchan)     ,&! array positions of found channels
    narea        ,&! number of areas to treat
    isel_area(maxarea)=0 ,&! list of areas to treat
    nsurf        ,&! number of surface types to treat
    isel_surf(maxsurf)=0 ,&! list of surface types to treat
    plot_flag    ,&! flag to plot fields for (in top 3 panels)
    date_start   ,&! first date to plot
    date_end     ,&! last date to plot
    delt           ! time increment in hours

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
    sensor               ,&! sensor number (read from netCDF file)
    satellite            ,&! satellite number (read from netCDF file)
    isel_flag(maxflag)=0 ,&! list of flags to read (= all flags in netCDF file)
    numflag              ,&! number of flags found in netcdf file 
    dtime,ndates,i,ierr

  INTEGER, ALLOCATABLE :: &
    times(:)

  REAL, ALLOCATABLE ::  &    
    array(:,:,:,:,:)      ,&! all data fields as (nselect,narea,nsurf,ndates,nfields)
    array_num(:,:,:,:,:)    ,&! number of data  as (nselect,narea,nsurf,maxflag,ndates)
    array_stdv(:,:,:,:,:) ,&! all stdv fields as (nselect,narea,nsurf,ndates,nfields)
    array_cor(:,:,:,:,:)  ,&! all bias cor fields(nselect,narea,nsurf,ndates,nfields)
    pres_t(:),pres_b(:)       ! top and bottom values of ozone pressure layers

  REAL    :: default, zmin, zmax, pres_bb, pres_tt

  CHARACTER (LEN=80):: ctitle=" ", ctitle1=" ", ctitle2=" ", ctitle3=" ", ctext=" "
  CHARACTER (LEN=40):: chpres=""
  CHARACTER (LEN=10):: cdate_start, cdate_end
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
    chan_index,                   &! index for plot ranges (needed for AIRS/IASI with "missing" channels) 
    ncurves(npanel)

  INTEGER  :: ist, ien, ii

  REAL      :: &
    cint_1(maxchan)=-99.   ,&! contour interval (for field 1)
    cint_2(maxchan)=-99.   ,&! contour interval (for field 2)
    cint_3(maxchan)=-99.   ,&! contour interval (for field 3)
    cint_4(maxchan)=-99.   ,&! contour interval (for field 4)
    cmin_1(maxchan)=-99.   ,&! minimum value for field 1 (=-99. if +/- plot)
    cmax_1(maxchan)=-99.   ,&! maximum value for field 1 (=-99. if +/- plot)
    cmin_2(maxchan)=-99.   ,&! minimum value for field 2 (=-99. if +/- plot)
    cmax_2(maxchan)=-99.   ,&! maximum value for field 2 (=-99. if +/- plot)
    cmin_3(maxchan)=-99.   ,&! minimum value for field 3 (=-99. if +/- plot)
    cmax_3(maxchan)=-99.   ,&! maximum value for field 3 (=-99. if +/- plot)
    cmin_4(maxchan)=-99.   ,&! minimum value for field 4 (=-99. if +/- plot)
    cmax_4(maxchan)=-99.   ,&! maximum value for field 4 (=-99. if +/- plot)
    fac_data=1.            ,&! scaling factor for all fields
    fac(maxfields)=1.        ! scaling factor for each field read

  REAL      :: &           ! to hold above values before swapping order
    cintdummy_1(maxchan)   ,&! contour interval (for field 1)
    cintdummy_2(maxchan)   ,&! contour interval (for field 2)
    cintdummy_3(maxchan)   ,&! contour interval (for field 3)
    cmindummy_1(maxchan)   ,&! minimum value for field 1 
    cmaxdummy_1(maxchan)   ,&! maximum value for field 1 
    cmindummy_2(maxchan)   ,&! minimum value for field 2 
    cmaxdummy_2(maxchan)   ,&! maximum value for field 2 
    cmindummy_3(maxchan)   ,&! minimum value for field 3 
    cmaxdummy_3(maxchan)     ! maximum value for field 3 

  REAL      :: &
    cmin(npanel)=1.        ,&! min value per panel
    cmax(npanel)=1.        ,&! max value per panel
    cint(npanel)=1.          ! int value per panel

  REAL, ALLOCATABLE     :: &
    plotarray(:,:,:)

  CHARACTER (LEN=80):: &
    y_tit(npanel)=" "

  CHARACTER (LEN=30):: cdata,clegend(npanel,maxlines), &
                             ccolor(npanel,maxlines)='BLUE'  ,&
                             cstyle(npanel,maxlines)='SOLID', &
                             clr_active 
  CHARACTER (LEN=250) :: &
            csat_qc_all  ! text of satQC for all channels

  CHARACTER (LEN=10):: ctem  
  CHARACTER (LEN=19):: &
    cstart  ,&
    cend

  NAMELIST /input/mode,file_nc1
  NAMELIST /selection/curves ,&
                      nselect,isel_chan,narea,isel_area,nsurf,isel_surf,plot_flag
  NAMELIST /dates/date_start,date_end,delt
  NAMELIST /plot/cint_1,cint_2,cint_3,cint_4,  &
                 cmin_1,cmin_2,cmin_3,cmin_4,  &
                 cmax_1,cmax_2,cmax_3,cmax_4,  &
                 ctext,fac_data,y_tit

!-------------------------------------------------------------------------------
! Begin program sat_hist_plot
!-------------------------------------------------------------------------------
 WRITE(0,*) 'BEGIN of sat_hist_plot.f90'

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
! Section 0.1: Change cint_1 etc values into correctly named array for radiance
!              modes. This is due to panels shifting places.  Have done this way to
!              avoid the editing of 
!              established plot-options files.
!-------------------------------------------------------------------------------

  SELECT CASE(TRIM(mode))
    CASE('noaa','geos','dmsp','dmsprainy','airs','ears','tcwv',&
     &  'rainyamsre','rainytmi','rainyssmis',&
     &  'tcwvamsre','tcwvtmi','tcwvssmis',&
     &  'amsre','tmi','ssmis','iasi','pacrars','meris','windsat','slmoist')
      PRINT*,'Swapping axis parameters'
      DO ii=1,maxchan

      cintdummy_3(ii)=cint_1(ii)
      cintdummy_1(ii)=cint_2(ii)
      cintdummy_2(ii)=cint_3(ii)
      cmindummy_3(ii)=cmin_1(ii)
      cmindummy_1(ii)=cmin_2(ii)
      cmindummy_2(ii)=cmin_3(ii)
      cmaxdummy_3(ii)=cmax_1(ii)
      cmaxdummy_1(ii)=cmax_2(ii)
      cmaxdummy_2(ii)=cmax_3(ii)

      cint_1(ii)=cintdummy_1(ii)
      cint_2(ii)=cintdummy_2(ii)
      cint_3(ii)=cintdummy_3(ii)
      cmin_1(ii)=cmindummy_1(ii)
      cmin_2(ii)=cmindummy_2(ii)
      cmin_3(ii)=cmindummy_3(ii)
      cmax_1(ii)=cmaxdummy_1(ii)
      cmax_2(ii)=cmaxdummy_2(ii)
      cmax_3(ii)=cmaxdummy_3(ii)

      ENDDO
   END SELECT

!-------------------------------------------------------------------------------
! Section 1: Initialise fields to be plotted per panel (depending on 'choice')
!            Define panel legends (corresponding field selection is done
!                                  in plot section below, see plotarray(...)= )
!-------------------------------------------------------------------------------

  IF (TRIM(mode) == 'airs' .or. TRIM(mode) == 'iasi') THEN 
    clr_active = 'n_clear'
  ELSE 
    clr_active = 'n_active'
  END IF
  SELECT CASE(TRIM(curves))
!==============================
  CASE('obs_fg_an')
  ! fields to be retrieved from netCDF file
  !-----------------------------------------
    nfields=5
    cfieldname(1) = 'obs'
    cfieldname(2) = 'fg'
    cfieldname(3) = 'an'
    cfieldname(4) = 'fg_dep'
    cfieldname(5) = 'an_dep'

   SELECT CASE(TRIM(mode))
    CASE ('noaa','geos','dmsp','dmsprainy','airs','ears','tcwv',&
     &  'rainyamsre','rainytmi','rainyssmis','tcwvamsre',&
     &  'tcwvtmi','tcwvssmis',&
     &  'amsre','tmi','ssmis','iasi','pacrars','meris','windsat','slmoist')
  ! 1st panel
  !-----------
    ncurves(1) = 2
    clegend(1,1) = 'OBS-FG'       ; ccolor(1,1)='BLUE'    ; cstyle(1,1)='SOLID'
    clegend(1,2) = 'OBS-AN'       ; ccolor(1,2)='RED'      ; cstyle(1,2)='SOLID'

  ! 2nd panel
  !-----------
    ncurves(2) = 2
    clegend(2,1) = 'stdv(OBS-FG)' ; ccolor(2,1)='BLUE' ; cstyle(2,1)='SOLID'
    clegend(2,2) = 'stdv(OBS-AN)' ; ccolor(2,2)='RED'   ; cstyle(2,2)='SOLID'
    ! Do not plot STDV(OBS) anymore as this is very small compared to stdv(OBS-FG) and stdv(OBS-AN).
    ! If plotted it affects the scaling heavily (GvdG)
    ! clegend(2,3) = 'stdv(OBS)'    ; ccolor(2,3)='KELLY_GREEN'  ; cstyle(2,3)='SOLID'

  ! 3rd panel
  !-----------

    ncurves(3) = 3
    clegend(3,1) = 'OBS'          ; ccolor(3,1)='KELLY_GREEN' ; cstyle(3,1)='SOLID'
    clegend(3,2) = 'FG'           ; ccolor(3,2)='BLUE'; cstyle(3,2)='SOLID'
    clegend(3,3) = 'ANA'          ; ccolor(3,3)='RED'  ; cstyle(3,3)='SOLID'

  ! 4th panel
  !-----------
    ncurves(4) = 4      ! this is updated below if not all flags are found in file !
    clegend(4,1) = 'n_displayed'  ; ccolor(4,1)='MAGENTA'     ; cstyle(4,1)='SOLID'
    clegend(4,2) = 'n_all'        ; ccolor(4,2)='BLUE'        ; cstyle(4,2)='DASH'
    clegend(4,3) = clr_active     ; ccolor(4,3)='RED'         ; cstyle(4,3)='DOT'
    clegend(4,4) = 'n_used'       ; ccolor(4,4)='KELLY_GREEN' ; cstyle(4,4)='DOT'
   !clegend(4,5) = 'n_not_active' ; ccolor(4,5)='CYAN'        ; cstyle(4,5)='DOT'

  CASE('amv_speed','amv_vd','amv_u','amv_v','amv_dir','dbamv_speed','dbamv_vd',&
   &   'dbamv_u','dbamv_v','dbamv_dir','scatt_speed','scatt_vd','scatt_u',&
   &   'scatt_v','scatt_dir')
    ! The difference with DEFAULT is that for AMVs the STDV(OBS) is plotted.
  ! 1st panel
  !-----------
    ncurves(1) = 3
    clegend(1,1) = 'OBS'          ; ccolor(1,1)='KELLY_GREEN' ; cstyle(1,1)='SOLID'
    clegend(1,2) = 'FG'           ; ccolor(1,2)='BLUE'; cstyle(1,2)='SOLID'
    clegend(1,3) = 'ANA'          ; ccolor(1,3)='RED'  ; cstyle(1,3)='SOLID'

  ! 2nd panel
  !-----------
    ncurves(2) = 2
    clegend(2,1) = 'OBS-FG'       ; ccolor(2,1)='BLUE'    ; cstyle(2,1)='SOLID'
    clegend(2,2) = 'OBS-AN'       ; ccolor(2,2)='RED'      ; cstyle(2,2)='SOLID'

  ! 3rd panel
  !-----------
    ncurves(3) = 3
    clegend(3,1) = 'stdv(OBS-FG)' ; ccolor(3,1)='BLUE' ; cstyle(3,1)='SOLID'
    clegend(3,2) = 'stdv(OBS-AN)' ; ccolor(3,2)='RED'   ; cstyle(3,2)='SOLID'
    clegend(3,3) = 'stdv(OBS)'    ; ccolor(3,3)='KELLY_GREEN'  ; cstyle(3,3)='SOLID'

  ! 4th panel
  !-----------
    ncurves(4) = 5      ! this is updated below if not all flags are found in file !
    clegend(4,1) = 'n_displayed'  ; ccolor(4,1)='MAGENTA'     ; cstyle(4,1)='SOLID'
    clegend(4,2) = 'n_all'        ; ccolor(4,2)='BLUE'        ; cstyle(4,2)='DASH'
    clegend(4,3) = clr_active     ; ccolor(4,3)='RED'         ; cstyle(4,3)='DOT'
    clegend(4,4) = 'n_used'       ; ccolor(4,4)='KELLY_GREEN' ; cstyle(4,4)='DOT'
    clegend(4,5) = 'n_not_active' ; ccolor(4,5)='CYAN'        ; cstyle(4,5)='DOT'

  CASE('gpsro')
  ! 1st panel
  !-----------
    ncurves(1) = 3
    clegend(1,1) = 'OBS'          ; ccolor(1,1)='KELLY_GREEN' ; cstyle(1,1)='SOLID'
    clegend(1,2) = 'FG'           ; ccolor(1,2)='BLUE'; cstyle(1,2)='SOLID'
    clegend(1,3) = 'ANA'          ; ccolor(1,3)='RED'  ; cstyle(1,3)='SOLID'

  ! 2nd panel
  !-----------
    ncurves(2) = 2
    clegend(2,1) = 'OBS-FG'       ; ccolor(2,1)='BLUE'    ; cstyle(2,1)='SOLID'
    clegend(2,2) = 'OBS-AN'       ; ccolor(2,2)='RED'      ; cstyle(2,2)='SOLID'

  ! 3rd panel
  !-----------
    ncurves(3) = 2
    clegend(3,1) = 'stdv(OBS-FG)' ; ccolor(3,1)='BLUE' ; cstyle(3,1)='SOLID'
    clegend(3,2) = 'stdv(OBS-AN)' ; ccolor(3,2)='RED'   ; cstyle(3,2)='SOLID'

  ! 4th panel
  !-----------
    ncurves(4) = 5      ! this is updated below if not all flags are found in file !
    clegend(4,1) = 'n_displayed'  ; ccolor(4,1)='MAGENTA'     ; cstyle(4,1)='SOLID'
    clegend(4,2) = 'n_all'        ; ccolor(4,2)='BLUE'        ; cstyle(4,2)='DASH'
    clegend(4,3) = clr_active     ; ccolor(4,3)='RED'         ; cstyle(4,3)='DOT'
    clegend(4,4) = 'n_used'       ; ccolor(4,4)='KELLY_GREEN' ; cstyle(4,4)='DOT'
    clegend(4,5) = 'pass_fgcheck' ; ccolor(4,5)='CYAN'        ; cstyle(4,5)='DOT'

  CASE DEFAULT
   ! 1st panel
  !-----------
    ncurves(1) = 3
    clegend(1,1) = 'OBS'          ; ccolor(1,1)='KELLY_GREEN' ; cstyle(1,1)='SOLID'
    clegend(1,2) = 'FG'           ; ccolor(1,2)='BLUE'; cstyle(1,2)='SOLID'
    clegend(1,3) = 'ANA'          ; ccolor(1,3)='RED'  ; cstyle(1,3)='SOLID'

  ! 2nd panel
  !-----------
    ncurves(2) = 2
    clegend(2,1) = 'OBS-FG'       ; ccolor(2,1)='BLUE'    ; cstyle(2,1)='SOLID'
    clegend(2,2) = 'OBS-AN'       ; ccolor(2,2)='RED'      ; cstyle(2,2)='SOLID'

  ! 3rd panel
  !-----------
    ncurves(3) = 2
    clegend(3,1) = 'stdv(OBS-FG)' ; ccolor(3,1)='BLUE' ; cstyle(3,1)='SOLID'
    clegend(3,2) = 'stdv(OBS-AN)' ; ccolor(3,2)='RED'   ; cstyle(3,2)='SOLID'
    ! clegend(3,3) = 'stdv(OBS)'    ; ccolor(3,3)='KELLY_GREEN'  ; cstyle(3,3)='SOLID'

  ! 4th panel
  !-----------
    ncurves(4) = 5      ! this is updated below if not all flags are found in file !
    clegend(4,1) = 'n_displayed'  ; ccolor(4,1)='MAGENTA'     ; cstyle(4,1)='SOLID'
    clegend(4,2) = 'n_all'        ; ccolor(4,2)='BLUE'        ; cstyle(4,2)='DASH'
    clegend(4,3) = clr_active     ; ccolor(4,3)='RED'         ; cstyle(4,3)='DOT'
    clegend(4,4) = 'n_used'       ; ccolor(4,4)='KELLY_GREEN' ; cstyle(4,4)='DOT'
    clegend(4,5) = 'n_not_active' ; ccolor(4,5)='CYAN'        ; cstyle(4,5)='DOT'

    END SELECT

!==============================
  CASE('obs_fg_an_bcor')

  ! fields to be retrieved from netCDF file
    nfields=5
    cfieldname(1) = 'obs'
    cfieldname(2) = 'fg'
    cfieldname(3) = 'an'
    cfieldname(4) = 'fg_dep'
    cfieldname(5) = 'an_dep'
   
   SELECT CASE(TRIM(mode))
   CASE ('noaa','geos','dmsp','dmsprainy','airs','ears','tcwv',&
     &  'rainyamsre','rainytmi','rainyssmis','tcwvamsre',&
     &  'tcwvtmi','tcwvssmis',&
     &  'amsre','tmi','ssmis','iasi','pacrars','meris','windsat','slmoist')

     ! 1st panel
     !-----------
       ncurves(1) = 4
       clegend(1,1) = 'OBS-FG'       ; ccolor(1,1)='BLUE'     ; cstyle(1,1)='SOLID'
       clegend(1,2) = 'OBS-AN'       ; ccolor(1,2)='RED'      ; cstyle(1,2)='SOLID'
       clegend(1,3) = 'bcor OBS-FG'  ; ccolor(1,3)='BLUE'     ; cstyle(1,3)='DOT'
       clegend(1,4) = 'bcor OBS-AN'  ; ccolor(1,4)='RED'      ; cstyle(1,4)='DOT'

     ! 2nd panel
     !-----------
       ncurves(2) = 2
       clegend(2,1) = 'stdv(OBS-FG)' ; ccolor(2,1)='BLUE'        ; cstyle(2,1)='SOLID'
       clegend(2,2) = 'stdv(OBS-AN)' ; ccolor(2,2)='RED'         ; cstyle(2,2)='SOLID'
       ! Do not plot STDV(OBS) anymore as this is very small compared to stdv(OBS-FG) and stdv(OBS-AN).
       ! If plotted it affects the scaling heavily (GvdG)
       ! clegend(2,3) = 'stdv(OBS)'    ; ccolor(2,3)='KELLY_GREEN' ; cstyle(2,3)='SOLID'

     ! 3rd panel
     !-----------
       ncurves(3) = 3
       clegend(3,1) = 'OBS'          ; ccolor(3,1)='KELLY_GREEN' ; cstyle(3,1)='SOLID'
       clegend(3,2) = 'FG'           ; ccolor(3,2)='BLUE'        ; cstyle(3,2)='SOLID'
       clegend(3,3) = 'ANA'          ; ccolor(3,3)='RED'         ; cstyle(3,3)='SOLID'

     ! 4th panel
     !-----------
       ncurves(4) = 4      ! this is updated below if not all flags are found in file !
       clegend(4,1) = 'n_displayed'  ; ccolor(4,1)='MAGENTA'     ; cstyle(4,1)='SOLID'
       clegend(4,2) = 'n_all'        ; ccolor(4,2)='BLUE'        ; cstyle(4,2)='DASH'
       clegend(4,3) = clr_active     ; ccolor(4,3)='RED'         ; cstyle(4,3)='DOT'
       clegend(4,4) = 'n_used'       ; ccolor(4,4)='KELLY_GREEN' ; cstyle(4,4)='DOT'
      !clegend(4,5) = 'n_not_active' ; ccolor(4,5)='CYAN'        ; cstyle(4,5)='DOT'

   CASE('amv_speed','amv_vd','amv_u','amv_v','amv_dir','dbamv_speed',&
    &   'dbamv_vd','dbamv_u','dbamv_v','dbamv_dir','scatt_speed','scatt_vd',&
    &   'scatt_u','scatt_v','scatt_dir') 
    ! The difference with DEFAULT is that for AMVs the STDV(OBS) is plotted.

     ! 1st panel   
     !-----------
       ncurves(1) = 3
       clegend(1,1) = 'OBS'          ; ccolor(1,1)='KELLY_GREEN'   ; cstyle(1,1)='SOLID'
       clegend(1,2) = 'FG'           ; ccolor(1,2)='BLUE'          ; cstyle(1,2)='SOLID'
       clegend(1,3) = 'ANA'          ; ccolor(1,3)='RED'           ; cstyle(1,3)='SOLID'
     ! 2nd panel
     !-----------
       ncurves(2) = 4
       clegend(2,1) = 'OBS-FG'       ; ccolor(2,1)='BLUE'     ; cstyle(2,1)='SOLID'
       clegend(2,2) = 'OBS-AN'       ; ccolor(2,2)='RED'      ; cstyle(2,2)='SOLID'
       clegend(2,3) = 'bcor OBS-FG'  ; ccolor(2,3)='BLUE'     ; cstyle(2,3)='DOT'
       clegend(2,4) = 'bcor OBS-AN'  ; ccolor(2,4)='RED'      ; cstyle(2,4)='DOT'
     ! 3rd panel
     !-----------
       ncurves(3) = 3
       clegend(3,1) = 'stdv(OBS-FG)' ; ccolor(3,1)='BLUE'         ; cstyle(3,1)='SOLID'
       clegend(3,2) = 'stdv(OBS-AN)' ; ccolor(3,2)='RED'          ; cstyle(3,2)='SOLID'
       clegend(3,3) = 'stdv(OBS)'    ; ccolor(3,3)='KELLY_GREEN'  ; cstyle(3,3)='SOLID'

      ! 4th panel
      !-----------
       ncurves(4) = 5      ! this is updated below if not all flags are found in file !
       clegend(4,1) = 'n_displayed'  ; ccolor(4,1)='MAGENTA'     ; cstyle(4,1)='SOLID'
       clegend(4,2) = 'n_all'        ; ccolor(4,2)='BLUE'        ; cstyle(4,2)='DASH'
       clegend(4,3) = clr_active     ; ccolor(4,3)='RED'         ; cstyle(4,3)='DOT'
       clegend(4,4) = 'n_used'       ; ccolor(4,4)='KELLY_GREEN' ; cstyle(4,4)='DOT'
       clegend(4,5) = 'n_not_active' ; ccolor(4,5)='CYAN'        ; cstyle(4,5)='DOT'

   CASE('gpsro') 

     ! 1st panel   
     !-----------
       ncurves(1) = 3
       clegend(1,1) = 'OBS'          ; ccolor(1,1)='KELLY_GREEN'   ; cstyle(1,1)='SOLID'
       clegend(1,2) = 'FG'           ; ccolor(1,2)='BLUE'          ; cstyle(1,2)='SOLID'
       clegend(1,3) = 'ANA'          ; ccolor(1,3)='RED'           ; cstyle(1,3)='SOLID'
     ! 2nd panel
     !-----------
       ncurves(2) = 4
       clegend(2,1) = 'OBS-FG'       ; ccolor(2,1)='BLUE'     ; cstyle(2,1)='SOLID'
       clegend(2,2) = 'OBS-AN'       ; ccolor(2,2)='RED'      ; cstyle(2,2)='SOLID'
       clegend(2,3) = 'bcor OBS-FG'  ; ccolor(2,3)='BLUE'     ; cstyle(2,3)='DOT'
       clegend(2,4) = 'bcor OBS-AN'  ; ccolor(2,4)='RED'      ; cstyle(2,4)='DOT'
     ! 3rd panel
     !-----------
       ncurves(3) = 2
       clegend(3,1) = 'stdv(OBS-FG)' ; ccolor(3,1)='BLUE'         ; cstyle(3,1)='SOLID'
       clegend(3,2) = 'stdv(OBS-AN)' ; ccolor(3,2)='RED'          ; cstyle(3,2)='SOLID'

      ! 4th panel
      !-----------
       ncurves(4) = 5      ! this is updated below if not all flags are found in file !
       clegend(4,1) = 'n_displayed'  ; ccolor(4,1)='MAGENTA'     ; cstyle(4,1)='SOLID'
       clegend(4,2) = 'n_all'        ; ccolor(4,2)='BLUE'        ; cstyle(4,2)='DASH'
       clegend(4,3) = clr_active     ; ccolor(4,3)='RED'         ; cstyle(4,3)='DOT'
       clegend(4,4) = 'n_used'       ; ccolor(4,4)='KELLY_GREEN' ; cstyle(4,4)='DOT'
       clegend(4,5) = 'pass_fgcheck' ; ccolor(4,5)='CYAN'        ; cstyle(4,5)='DOT'

    CASE DEFAULT
 
     ! 1st panel   
     !-----------
       ncurves(1) = 3
       clegend(1,1) = 'OBS'          ; ccolor(1,1)='KELLY_GREEN'   ; cstyle(1,1)='SOLID'
       clegend(1,2) = 'FG'           ; ccolor(1,2)='BLUE'          ; cstyle(1,2)='SOLID'
       clegend(1,3) = 'ANA'          ; ccolor(1,3)='RED'           ; cstyle(1,3)='SOLID'
     ! 2nd panel
     !-----------
       ncurves(2) = 4
       clegend(2,1) = 'OBS-FG'       ; ccolor(2,1)='BLUE'     ; cstyle(2,1)='SOLID'
       clegend(2,2) = 'OBS-AN'       ; ccolor(2,2)='RED'      ; cstyle(2,2)='SOLID'
       clegend(2,3) = 'bcor OBS-FG'  ; ccolor(2,3)='BLUE'     ; cstyle(2,3)='DOT'
       clegend(2,4) = 'bcor OBS-AN'  ; ccolor(2,4)='RED'      ; cstyle(2,4)='DOT'
     ! 3rd panel
     !-----------
       ncurves(3) = 2
       clegend(3,1) = 'stdv(OBS-FG)' ; ccolor(3,1)='BLUE'         ; cstyle(3,1)='SOLID'
       clegend(3,2) = 'stdv(OBS-AN)' ; ccolor(3,2)='RED'          ; cstyle(3,2)='SOLID'
       ! clegend(3,3) = 'stdv(OBS)'    ; ccolor(3,3)='KELLY_GREEN'  ; cstyle(3,3)='SOLID'

      ! 4th panel
      !-----------
       ncurves(4) = 5      ! this is updated below if not all flags are found in file !
       clegend(4,1) = 'n_displayed'  ; ccolor(4,1)='MAGENTA'     ; cstyle(4,1)='SOLID'
       clegend(4,2) = 'n_all'        ; ccolor(4,2)='BLUE'        ; cstyle(4,2)='DASH'
       clegend(4,3) = clr_active     ; ccolor(4,3)='RED'         ; cstyle(4,3)='DOT'
       clegend(4,4) = 'n_used'       ; ccolor(4,4)='KELLY_GREEN' ; cstyle(4,4)='DOT'
       clegend(4,5) = 'n_not_active' ; ccolor(4,5)='CYAN'        ; cstyle(4,5)='DOT'

    END SELECT

!==============================
  CASE('obs_fg_bcor')
  ! fields to be retrieved from netCDF file
  !-----------------------------------------
    nfields=3
    cfieldname(1) = 'obs'
    cfieldname(2) = 'fg'
    cfieldname(3) = 'fg_dep'
  
   SELECT CASE(TRIM(mode))
   CASE ('noaa','geos','dmsp','dmsprainy','airs','ears','tcwv',&
     &  'rainyamsre','rainytmi','rainyssmis','tcwvamsre',&
     &  'tcwvtmi','tcwvssmis',&
     &  'amsre','tmi','ssmis','iasi','pacrars','meris','windsat','slmoist')

  ! 1st panel
  !-----------
    ncurves(1) = 2
    clegend(1,1) = 'OBS-FG'       ; ccolor(1,1)='BLUE'    ; cstyle(1,1)='SOLID'
    clegend(1,2) = 'bcor OBS-FG'  ; ccolor(1,2)='BLUE'     ; cstyle(1,2)='DOT'

  ! 2nd panel
  !-----------
    ncurves(2) = 1
    clegend(2,1) = 'stdv(OBS-FG)' ; ccolor(2,1)='BLUE' ; cstyle(2,1)='SOLID'
    ! Do not plot STDV(OBS) anymore as this is very small compared to stdv(OBS-FG) and stdv(OBS-AN).
    ! If plotted it affects the scaling heavily (GvdG)
    ! clegend(2,2) = 'stdv(OBS)'    ; ccolor(2,2)='KELLY_GREEN'  ; cstyle(2,2)='SOLID'

  ! 3rd panel
  !-----------
    ncurves(3) = 2
    clegend(3,1) = 'OBS'          ; ccolor(3,1)='KELLY_GREEN' ; cstyle(3,1)='SOLID'
    clegend(3,2) = 'FG'          ; ccolor(3,2)='BLUE'  ; cstyle(3,2)='SOLID'

   CASE('amv_speed','amv_vd','amv_u','amv_v','amv_dir','dbamv_speed',&
    &   'dbamv_vd','dbamv_u','dbamv_v','dbamv_dir','scatt_speed','scatt_vd',&
    &   'scatt_u','scatt_v','scatt_dir')
    ! The difference with DEFAULT is that for AMVs the STDV(OBS) is plotted.

  ! 1st panel
  !-----------
    ncurves(1) = 2
    clegend(1,1) = 'OBS'          ; ccolor(1,1)='KELLY_GREEN' ; cstyle(1,1)='SOLID'
    clegend(1,2) = 'FG'          ; ccolor(1,2)='BLUE'  ; cstyle(1,2)='SOLID'

  ! 2nd panel
  !-----------
    ncurves(2) = 2
    clegend(2,1) = 'OBS-FG'       ; ccolor(2,1)='BLUE'    ; cstyle(2,1)='SOLID'
    clegend(2,2) = 'bcor OBS-FG'  ; ccolor(2,2)='BLUE'     ; cstyle(2,2)='DOT'

  ! 3rd panel
  !-----------
    ncurves(3) = 2
    clegend(3,1) = 'stdv(OBS-FG)' ; ccolor(3,1)='BLUE' ; cstyle(3,1)='SOLID'
    clegend(3,2) = 'stdv(OBS)'    ; ccolor(3,2)='KELLY_GREEN'  ; cstyle(3,2)='SOLID'

    CASE DEFAULT

  ! 1st panel
  !-----------
    ncurves(1) = 2
    clegend(1,1) = 'OBS'          ; ccolor(1,1)='KELLY_GREEN' ; cstyle(1,1)='SOLID'
    clegend(1,2) = 'FG'          ; ccolor(1,2)='BLUE'  ; cstyle(1,2)='SOLID'

  ! 2nd panel
  !-----------
    ncurves(2) = 2
    clegend(2,1) = 'OBS-FG'       ; ccolor(2,1)='BLUE'    ; cstyle(2,1)='SOLID'
    clegend(2,2) = 'bcor OBS-FG'  ; ccolor(2,2)='BLUE'     ; cstyle(2,2)='DOT'

  ! 3rd panel
  !-----------
    ncurves(3) = 1
    clegend(3,1) = 'stdv(OBS-FG)' ; ccolor(3,1)='BLUE' ; cstyle(3,1)='SOLID'
    ! clegend(3,2) = 'stdv(OBS)'    ; ccolor(3,2)='KELLY_GREEN'  ; cstyle(3,2)='SOLID'

   END SELECT

  ! 4th panel   this panel same for all modes for this option
  !-----------
    ncurves(4) = 4      ! this is updated below if not all flags are found in file !
    clegend(4,1) = 'n_displayed'  ; ccolor(4,1)='MAGENTA'     ; cstyle(4,1)='SOLID'
    clegend(4,2) = 'n_all'        ; ccolor(4,2)='BLUE'        ; cstyle(4,2)='DASH'
    clegend(4,3) = clr_active     ; ccolor(4,3)='RED'         ; cstyle(4,3)='DOT'
    clegend(4,4) = 'n_used'       ; ccolor(4,4)='KELLY_GREEN' ; cstyle(4,4)='DOT'
   !clegend(4,5) = 'n_not_active' ; ccolor(4,5)='CYAN'        ; cstyle(4,5)='DOT'


!==============================
  CASE('obs_fg')
  ! fields to be retrieved from netCDF file
  !-----------------------------------------
    nfields=3
    cfieldname(1) = 'obs'
    cfieldname(2) = 'fg'
    cfieldname(3) = 'fg_dep'

   SELECT CASE(TRIM(mode))

   CASE ('noaa','geos','dmsp','dmsprainy','airs','ears','tcwv', &
     &  'rainyamsre','rainytmi','rainyssmis','tcwvamsre',&
     &  'tcwvtmi','tcwvssmis',&
        'amsre','tmi','ssmis','iasi','pacrars','meris','windsat','slmoist')

  ! 1st panel
  !-----------
    ncurves(1) = 1
    clegend(1,1) = 'OBS-FG'       ; ccolor(1,1)='BLUE'    ; cstyle(1,1)='SOLID'

  ! 2nd panel
  !-----------
    ncurves(2) = 2
    clegend(2,1) = 'stdv(OBS)'    ; ccolor(2,1)='KELLY_GREEN'  ; cstyle(2,1)='SOLID'
    clegend(2,2) = 'stdv(OBS-FG)' ; ccolor(2,2)='BLUE' ; cstyle(2,2)='SOLID'

  ! 3rd panel
  !-----------
    ncurves(3) = 2
    clegend(3,1) = 'OBS'          ; ccolor(3,1)='KELLY_GREEN' ; cstyle(3,1)='SOLID'
    clegend(3,2) = 'FG'           ; ccolor(3,2)='BLUE'; cstyle(3,2)='SOLID'


  ! 4th panel
  !-----------
    ncurves(4) = 4      ! this is updated below if not all flags are found in file !
    clegend(4,1) = 'n_displayed'  ; ccolor(4,1)='MAGENTA'     ; cstyle(4,1)='SOLID'
    clegend(4,2) = 'n_all'        ; ccolor(4,2)='BLUE'        ; cstyle(4,2)='DASH'
    clegend(4,3) = clr_active     ; ccolor(4,3)='RED'         ; cstyle(4,3)='DOT'
    clegend(4,4) = 'n_used'       ; ccolor(4,4)='KELLY_GREEN' ; cstyle(4,4)='DOT'
   !clegend(4,5) = 'n_not_active' ; ccolor(4,5)='CYAN'        ; cstyle(4,5)='DOT'

    CASE DEFAULT

  ! 1st panel
  !-----------
    ncurves(1) = 2
    clegend(1,1) = 'OBS'          ; ccolor(1,1)='KELLY_GREEN' ; cstyle(1,1)='SOLID'
    clegend(1,2) = 'FG'           ; ccolor(1,2)='BLUE'; cstyle(1,2)='SOLID'

  ! 2nd panel
  !-----------
    ncurves(2) = 1
    clegend(2,1) = 'OBS-FG'       ; ccolor(2,1)='BLUE'    ; cstyle(2,1)='SOLID'
  ! 3rd panel
  !-----------
    ncurves(3) = 2
    clegend(3,1) = 'stdv(OBS)'    ; ccolor(3,1)='KELLY_GREEN'  ; cstyle(3,1)='SOLID'
    clegend(3,2) = 'stdv(OBS-FG)' ; ccolor(3,2)='BLUE' ; cstyle(3,2)='SOLID'

  ! 4th panel
  !-----------
    ncurves(4) = 5      ! this is updated below if not all flags are found in file !
    clegend(4,1) = 'n_displayed'  ; ccolor(4,1)='MAGENTA'     ; cstyle(4,1)='SOLID'
    clegend(4,2) = 'n_all'        ; ccolor(4,2)='BLUE'        ; cstyle(4,2)='DASH'
    clegend(4,3) = clr_active     ; ccolor(4,3)='RED'         ; cstyle(4,3)='DOT'
    clegend(4,4) = 'n_used'       ; ccolor(4,4)='KELLY_GREEN' ; cstyle(4,4)='DOT'
    clegend(4,5) = 'n_not_active' ; ccolor(4,5)='CYAN'        ; cstyle(4,5)='DOT'


    END SELECT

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

  ALLOCATE(times(ndates))

! Set up data arrays
!-------------------
  ALLOCATE(array(nselect,narea,nsurf,ndates,nfields))
  ALLOCATE(array_stdv(nselect,narea,nsurf,ndates,nfields))
  ALLOCATE(array_cor(nselect,narea,nsurf,ndates,nfields))
  ALLOCATE(array_num(nselect,narea,nsurf,maxflag,ndates))      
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
  CALL in_hist_nc(file_nc1                                                   ,&
                  satellite                                                  ,&
                  maxchan,maxarea,maxsurf,maxflag,max_alldata_flag           ,&
                  nselect,isel_chan,nfields,cfieldname,narea,isel_area       ,&
                  nsurf,isel_surf,date_start,date_end,delt,ndates            ,&
                  fac(1:nfields),plot_flag,numflag,isel_flag                 ,&
                  array,array_num,array_stdv,array_cor,default               ,&
                  pres_t,pres_b,cfieldname_stdv,cfieldname_cor               ,&
                  ctitle,ctitle_area,csat_qc_all,times,sensor, ind_chan  )

!-------------------------------------------------------------------------------
! Section 3: Plot the fields
!-------------------------------------------------------------------------------
  ALLOCATE(plotarray(ndates,maxlines,npanel))   ; plotarray=0.

  CALL POPEN

!-------------------------------------------------------------------------------
! Time range
!-------------------------------------------------------------------------------
  write (ctem,'(i10)') date_start
  cstart=ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'
  write (ctem,'(i10)') date_end
  cend  =ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'

!-------------------------------------------------------------------------------
! Titles (those that are independent of channel, area etc. selection)
!-------------------------------------------------------------------------------
  ctitle1=TRIM(ctitle)
  IF (plot_flag == 1) cdata='All Data'
  IF (plot_flag == 2) cdata='Active Data'
  IF (plot_flag == 3) cdata='Used Data'
  IF (plot_flag == 4) cdata='Varqc Rejected Data'
  IF (plot_flag == 5) cdata='Blacklisted Data'
  IF (TRIM(mode) == 'gpsro') THEN
    IF (plot_flag == 6) cdata='Obs Passed FG check'
  ELSE
    IF (plot_flag == 6) cdata='FG Rejected Data'
  ENDIF
  IF (plot_flag == 7) cdata='Not Active Data'
  IF (plot_flag == 8) cdata='Failed Data'
  IF (plot_flag >= 11 .AND. plot_flag <= 15) THEN
    WRITE (ctem,'(A,i2,A)') ', ',plot_flag,'='
    ist=INDEX(csat_qc_all,TRIM(ctem))+5
    WRITE (ctem,'(A,i2,A)') ', ',plot_flag+1,'='
    ien=INDEX(csat_qc_all//', 16=',TRIM(ctem))-1
    cdata='Selected data: '//csat_qc_all(ist:ien)
  ENDIF

  ncurves(4) = 2
  IF (ANY(isel_flag == 2)) THEN
     ncurves(4) = ncurves(4) + 1
  ENDIF
  IF (ANY(isel_flag == 3)) THEN
      ncurves(4) = ncurves(4) + 1
  ENDIF
  IF (TRIM(mode) == 'o3' .or. TRIM(mode) == 'o3knmi' .or. TRIM(mode) == 'o3msg' .or. &
     TRIM(mode) == 'temp' .or. TRIM(mode) == 'pwc' .or. &
     TRIM(mode) == 'gpsro') THEN
     IF (ANY(isel_flag == 4)) THEN
        ncurves(4) = ncurves(4) + 1
     ENDIF
     WRITE(cdate_end,'(i10)') times(ndates)
     WRITE(cdate_start,'(i10)') times(1)
     ctext=TRIM(ctext)//', Data Period = '//cdate_start//' - '//cdate_end
   ENDIF

! set index where to find field for selected plot_flag in array_num
!---------------------------------------------------------
!PRINT *,numflag
!PRINT *,isel_flag(1:numflag)
  DO i=1,numflag
     IF ( isel_flag(i) == plot_flag ) indflag=i
  ENDDO
!print*,'indflag ',indflag

!-------------------------------------------------------------------------------
! Select and plot fields etc according to specifiation
!-------------------------------------------------------------------------------
  DO ichan=1,nselect
  DO iarea=1,narea  
  DO isurf=1,nsurf  

!-------------------------------------------------------------------------------
! Section 3.1: Select scaling etc per panel
!-------------------------------------------------------------------------------
     isel=isel_chan(ichan)

     if (TRIM(mode) == 'airs' .or. TRIM(mode) == 'iasi') then  !for AIRS/IASI use array index to get scaling (set out of 324, not 2377)
       chan_index = ind_chan(ichan) 
     else 
       chan_index = isel 
     end if 
    
     cmin(1)=cmin_1(chan_index)  ; cmax(1)=cmax_1(chan_index)  ; cint(1)=cint_1(chan_index)
     cmin(2)=cmin_2(chan_index)  ; cmax(2)=cmax_2(chan_index)  ; cint(2)=cint_2(chan_index)
     cmin(3)=cmin_3(chan_index)  ; cmax(3)=cmax_3(chan_index)  ; cint(3)=cint_3(chan_index)
     cmin(4)=cmin_4(chan_index)  ; cmax(4)=cmax_4(chan_index)  ; cint(4)=cint_4(chan_index)

!-------------------------------------------------------------------------------
! Section 3.2: Fill selection dependant titles 
!-------------------------------------------------------------------------------
! ozone version .... generalise using satellite/sensor identification....
     
     WRITE(ctitle2,'(i6)') isel
     ctitle2='Channel = '//TRIM(ADJUSTL(ctitle2))//',  '//TRIM(cdata)
     SELECT CASE (TRIM(mode))
     CASE('geos')
        IF  (satellite >= 50 .and. satellite < 55) THEN
          IF(isel == 1) write(ctitle2,'(a)')'Channel = WV'
          IF(isel == 2) write(ctitle2,'(a)')'Channel = IR'
	ELSEIF ((satellite >= 55 .and. satellite < 59)  .OR. &
                (satellite >= 71 .and. satellite < 75)) THEN
          IF(isel == 1) write(ctitle2,'(a)')'Channel = IR3.9'
          IF(isel == 2) write(ctitle2,'(a)')'Channel = WV6.2'
          IF(isel == 3) write(ctitle2,'(a)')'Channel = WV7.3'
          IF(isel == 4) write(ctitle2,'(a)')'Channel = IR8.7'
          IF(isel == 5) write(ctitle2,'(a)')'Channel = IR9.7'
          IF(isel == 6) write(ctitle2,'(a)')'Channel = IR10.8'
          IF(isel == 7) write(ctitle2,'(a)')'Channel = IR12.1'
          IF(isel == 8) write(ctitle2,'(a)')'Channel = IR13.4'
        ELSEIF (satellite >=171 .and. satellite <= 172) THEN ! MTSAT
          IF(isel == 1) write(ctitle2,'(a)')'Channel = 10.8'
          IF(isel == 2) write(ctitle2,'(a)')'Channel = 12.0'
          IF(isel == 3) write(ctitle2,'(a)')'Channel = 6.8'
          IF(isel == 4) write(ctitle2,'(a)')'Channel = 3.8'
        ELSEIF (satellite >=250 .and. satellite <= 255) THEN
          IF(isel == 1) write(ctitle2,'(a)')'Channel = IR3.9'
          IF(isel == 2) write(ctitle2,'(a)')'Channel = WV6.7'
          IF(isel == 3) write(ctitle2,'(a)')'Channel = IR10.7'
          IF(isel == 4) write(ctitle2,'(a)')'Channel = IR12.0'
        ELSEIF (satellite >=256 .and. satellite < 260) THEN
          IF(isel == 1) write(ctitle2,'(a)')'Channel = IR3.9'
          IF(isel == 2) write(ctitle2,'(a)')'Channel = WV6.7'
          IF(isel == 3) write(ctitle2,'(a)')'Channel = IR10.7'
          IF(isel == 4) write(ctitle2,'(a)')'Channel = IR13.3'
        ENDIF
        ctitle2=TRIM(ctitle2)//',  '//TRIM(cdata)
     CASE('o3','o3knmi','o3msg','pwc')
        pres_tt=pres_t(ichan)/100.
        pres_bb=pres_b(ichan)/100.
        WRITE(ctop,'(F7.2)') pres_tt
        WRITE(cbot,'(F7.2)') pres_bb
        chpres=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' hPa'
        WRITE(ctitle2,'(a,i2,a)') 'Level = ',isel,', '//TRIM(chpres)
        ctitle2=TRIM(ctitle2)//',  '//TRIM(cdata)
     CASE('gpsro')
        WRITE(ctitle2,'(a,i2,a)') 'Impact height = ',isel,' '//'km'
        ctitle2=TRIM(ctitle2)//',  '//TRIM(cdata)
     CASE('temp')
        pres_tt=pres_t(ichan)/100.
        WRITE(ctop,'(F7.2)') pres_tt
        WRITE(ctitle2,'(a,i2,a)') 'Level = ',isel,', '//TRIM(ctop)//' hPa'
        ctitle2=TRIM(ctitle2)//',  '//TRIM(cdata)
     CASE('amv_speed','amv_vd','amv_u','amv_v','amv_dir','dbamv_speed',&
      &   'dbamv_vd','dbamv_u','dbamv_v','dbamv_dir','scatt_speed','scatt_vd',&
      &   'scatt_u','scatt_v','scatt_dir')
        pres_tt=pres_t(ichan)/100.
        pres_bb=pres_b(ichan)/100.
        WRITE(ctop,'(F7.2)') pres_tt
        WRITE(cbot,'(F7.2)') pres_bb
        chpres=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' hPa'
        WRITE(ctitle2,'(a,a)') 'Level = ',TRIM(chpres)
        ctitle2=TRIM(ctitle2)//',  '//TRIM(cdata)
     END SELECT
     IF (isel_surf(isurf) == 1) ctitle3=TRIM(ctitle_area(iarea))//' (all surface types)'
     IF (isel_surf(isurf) == 2) ctitle3=TRIM(ctitle_area(iarea))//' (over land)'
     IF (isel_surf(isurf) == 3) ctitle3=TRIM(ctitle_area(iarea))//' (over sea)'
     IF (isel_surf(isurf) == 4) ctitle3=TRIM(ctitle_area(iarea))//' (over sea-ice)'

!-------------------------------------------------------------------------------
! Section 3.2: Fill in the fields
!-------------------------------------------------------------------------------
     PRINT *,'Plot the fields for selection ichan/iarea/isurf :',isel,iarea,isurf
     PRINT*

     SELECT CASE(TRIM(curves))

     CASE('obs_fg_an')
      fill_obs_fg_an : DO jj=1,ndates

       SELECT CASE(TRIM(mode))

       CASE ('noaa','geos','dmsp','dmsprainy','airs','ears','tcwv',&
     &  'rainyamsre','rainytmi','rainyssmis','tcwvamsre',&
     &  'tcwvtmi','tcwvssmis',&
     &  'amsre','tmi','ssmis','iasi','pacrars','meris','windsat','slmoist')

           plotarray(jj,1,1)=array(ichan,iarea,isurf,jj,4)    ! fg_dep
           plotarray(jj,2,1)=array(ichan,iarea,isurf,jj,5)    ! an_dep

           plotarray(jj,1,2)=array_stdv(ichan,iarea,isurf,jj,4) ! stdv fg_dep
           plotarray(jj,2,2)=array_stdv(ichan,iarea,isurf,jj,5) ! stdv an_dep
           plotarray(jj,3,2)=array_stdv(ichan,iarea,isurf,jj,1) ! stdv obs

           plotarray(jj,1,3)=array(ichan,iarea,isurf,jj,1)    ! obs
           plotarray(jj,2,3)=array(ichan,iarea,isurf,jj,2)    ! fg
           plotarray(jj,3,3)=array(ichan,iarea,isurf,jj,3)    ! an

           plotarray(jj,1,4)=array_num(ichan,iarea,isurf,indflag,jj)    ! number in sel. stats
           plotarray(jj,2,4)=array_num(ichan,iarea,isurf,1,jj)        ! all

           IF (ANY(isel_flag == 2)) plotarray(jj,3,4)=array_num(ichan,iarea,isurf,2,jj)  ! active
           IF (ANY(isel_flag == 3)) plotarray(jj,4,4)=array_num(ichan,iarea,isurf,3,jj)  ! used

        CASE DEFAULT

           plotarray(jj,1,1)=array(ichan,iarea,isurf,jj,1)    ! obs
           plotarray(jj,2,1)=array(ichan,iarea,isurf,jj,2)    ! fg
           plotarray(jj,3,1)=array(ichan,iarea,isurf,jj,3)    ! an

           plotarray(jj,1,2)=array(ichan,iarea,isurf,jj,4)    ! fg_dep
           plotarray(jj,2,2)=array(ichan,iarea,isurf,jj,5)    ! an_dep

           plotarray(jj,1,3)=array_stdv(ichan,iarea,isurf,jj,4) ! stdv fg_dep
           plotarray(jj,2,3)=array_stdv(ichan,iarea,isurf,jj,5) ! stdv an_dep
           plotarray(jj,3,3)=array_stdv(ichan,iarea,isurf,jj,1) ! stdv obs

           plotarray(jj,1,4)=array_num(ichan,iarea,isurf,indflag,jj)    ! number in sel. stats
           plotarray(jj,2,4)=array_num(ichan,iarea,isurf,1,jj)        ! all

           IF (ANY(isel_flag == 2)) plotarray(jj,3,4)=array_num(ichan,iarea,isurf,2,jj)  ! active
           IF (ANY(isel_flag == 3)) plotarray(jj,4,4)=array_num(ichan,iarea,isurf,3,jj)  ! used

           IF (TRIM(mode) == 'o3' .or. TRIM(mode) == 'o3knmi' .or. TRIM(mode) == 'o3msg' .or. &
             TRIM(mode) == 'temp' .or. TRIM(mode) == 'pwc' .or. &
	     TRIM(mode) == 'gpsro') THEN
              IF (ANY(isel_flag == 6)) plotarray(jj,5,4)=array_num(ichan,iarea,isurf,6,jj)  ! obs passed fg check
           ENDIF

        END SELECT

      ENDDO fill_obs_fg_an

!==================================
     CASE('obs_fg_an_bcor')
      fill_obs_fg_an_bcor : DO jj=1,ndates

       SELECT CASE(TRIM(mode))
         CASE ('noaa','geos','dmsp','dmsprainy','airs','ears','tcwv',&
     &  'rainyamsre','rainytmi','rainyssmis','tcwvamsre',&
     &  'tcwvtmi','tcwvssmis',&
     &  'amsre','tmi','ssmis','iasi','pacrars','meris','windsat','slmoist')

           plotarray(jj,1,1)=array(ichan,iarea,isurf,jj,4)    ! fg_dep
           plotarray(jj,2,1)=array(ichan,iarea,isurf,jj,5)    ! an_dep
           plotarray(jj,3,1)=array_cor(ichan,iarea,isurf,jj,4) ! bcor fg_dep
           plotarray(jj,4,1)=array_cor(ichan,iarea,isurf,jj,5) ! bcor an_dep

           plotarray(jj,1,2)=array_stdv(ichan,iarea,isurf,jj,4) ! stdv fg_dep
           plotarray(jj,2,2)=array_stdv(ichan,iarea,isurf,jj,5) ! stdv an_dep
           plotarray(jj,3,2)=array_stdv(ichan,iarea,isurf,jj,1) ! stdv obs

           plotarray(jj,1,3)=array(ichan,iarea,isurf,jj,1)    ! obs
           plotarray(jj,2,3)=array(ichan,iarea,isurf,jj,2)    ! fg
           plotarray(jj,3,3)=array(ichan,iarea,isurf,jj,3)    ! an
   
           plotarray(jj,1,4)=array_num(ichan,iarea,isurf,indflag,jj)    ! number in sel. stats
           plotarray(jj,2,4)=array_num(ichan,iarea,isurf,1,jj)        ! all

           IF (ANY(isel_flag == 2)) plotarray(jj,3,4)=array_num(ichan,iarea,isurf,2,jj)  ! active
           IF (ANY(isel_flag == 3)) plotarray(jj,4,4)=array_num(ichan,iarea,isurf,3,jj)  ! used

         CASE DEFAULT

           plotarray(jj,1,1)=array(ichan,iarea,isurf,jj,1)    ! obs
           plotarray(jj,2,1)=array(ichan,iarea,isurf,jj,2)    ! fg
           plotarray(jj,3,1)=array(ichan,iarea,isurf,jj,3)    ! an

           plotarray(jj,1,2)=array(ichan,iarea,isurf,jj,4)    ! fg_dep
           plotarray(jj,2,2)=array(ichan,iarea,isurf,jj,5)    ! an_dep
           plotarray(jj,3,2)=array_cor(ichan,iarea,isurf,jj,4) ! bcor fg_dep
           plotarray(jj,4,2)=array_cor(ichan,iarea,isurf,jj,5) ! bcor an_dep

           plotarray(jj,1,3)=array_stdv(ichan,iarea,isurf,jj,4) ! stdv fg_dep
           plotarray(jj,2,3)=array_stdv(ichan,iarea,isurf,jj,5) ! stdv an_dep
           plotarray(jj,3,3)=array_stdv(ichan,iarea,isurf,jj,1) ! stdv obs

           plotarray(jj,1,4)=array_num(ichan,iarea,isurf,indflag,jj)    ! number in sel. stats
           plotarray(jj,2,4)=array_num(ichan,iarea,isurf,1,jj)        ! all

           IF (ANY(isel_flag == 2)) plotarray(jj,3,4)=array_num(ichan,iarea,isurf,2,jj)  ! active
           IF (ANY(isel_flag == 3)) plotarray(jj,4,4)=array_num(ichan,iarea,isurf,3,jj)  ! used

           IF (TRIM(mode) == 'o3' .or. TRIM(mode) == 'o3knmi' .or. TRIM(mode) == 'o3msg' .or. &
             TRIM(mode) == 'temp' .or. TRIM(mode) == 'pwc' .or. &
	     TRIM(mode) == 'gpsro') THEN
              IF (ANY(isel_flag == 6)) plotarray(jj,5,4)=array_num(ichan,iarea,isurf,6,jj)  ! obs passed fg check
           ENDIF

        END SELECT


      ENDDO fill_obs_fg_an_bcor

!==================================
     CASE('obs_fg_bcor')
      fill_obs_fg_bcor : DO jj=1,ndates

      SELECT CASE(TRIM(mode))

       CASE ('noaa','geos','dmsp','dmsprainy','airs','ears','tcwv',&
     &  'rainyamsre','rainytmi','rainyssmis','tcwvamsre',&
     &  'tcwvtmi','tcwvssmis',&
     &  'amsre','tmi','ssmis','iasi','pacrars','meris','windsat','slmoist')  

        plotarray(jj,1,1)=array(ichan,iarea,isurf,jj,3)    ! fg_dep
        plotarray(jj,2,1)=array_cor(ichan,iarea,isurf,jj,3) ! bcor fg_dep

        plotarray(jj,1,2)=array_stdv(ichan,iarea,isurf,jj,3) ! stdv fg_dep
        plotarray(jj,2,2)=array_stdv(ichan,iarea,isurf,jj,1) ! stdv obs


        plotarray(jj,1,3)=array(ichan,iarea,isurf,jj,1)    ! obs
        plotarray(jj,2,3)=array(ichan,iarea,isurf,jj,2)    ! fg

        plotarray(jj,1,4)=array_num(ichan,iarea,isurf,indflag,jj)    ! number in sel. stats
        plotarray(jj,2,4)=array_num(ichan,iarea,isurf,1,jj)        ! all

        IF (ANY(isel_flag == 2)) plotarray(jj,3,4)=array_num(ichan,iarea,isurf,2,jj)  ! active
        IF (ANY(isel_flag == 3)) plotarray(jj,4,4)=array_num(ichan,iarea,isurf,3,jj)  ! used
        
        CASE DEFAULT
 
        plotarray(jj,1,1)=array(ichan,iarea,isurf,jj,1)    ! obs
        plotarray(jj,2,1)=array(ichan,iarea,isurf,jj,2)    ! fg

        plotarray(jj,1,2)=array(ichan,iarea,isurf,jj,3)    ! fg_dep
        plotarray(jj,2,2)=array_cor(ichan,iarea,isurf,jj,3) ! bcor fg_dep

        plotarray(jj,1,3)=array_stdv(ichan,iarea,isurf,jj,3) ! stdv fg_dep
        plotarray(jj,2,3)=array_stdv(ichan,iarea,isurf,jj,1) ! stdv obs

        plotarray(jj,1,4)=array_num(ichan,iarea,isurf,indflag,jj)    ! number in sel. stats
        plotarray(jj,2,4)=array_num(ichan,iarea,isurf,1,jj)        ! all

        IF (ANY(isel_flag == 2)) plotarray(jj,3,4)=array_num(ichan,iarea,isurf,2,jj)  ! active
        IF (ANY(isel_flag == 3)) plotarray(jj,4,4)=array_num(ichan,iarea,isurf,3,jj)  ! used

       END SELECT

      ENDDO fill_obs_fg_bcor

!==================================
     CASE('obs_fg')
      fill_obs_fg : DO jj=1,ndates

       SELECT CASE(TRIM(mode))
       CASE ('noaa','geos','dmsp','dmsprainy','airs','ears','tcwv',&
     &  'rainyamsre','rainytmi','rainyssmis','tcwvamsre',&
     &  'tcwvtmi','tcwvssmis',&
     &  'amsre','tmi','ssmis','iasi','pacrars','meris','windsat','slmoist')   

           plotarray(jj,1,1)=array(ichan,iarea,isurf,jj,3)    ! fg_dep

           plotarray(jj,1,2)=array_stdv(ichan,iarea,isurf,jj,1) ! stdv obs
           plotarray(jj,2,2)=array_stdv(ichan,iarea,isurf,jj,3) ! stdv fg_dep

           plotarray(jj,1,3)=array(ichan,iarea,isurf,jj,1)    ! obs
           plotarray(jj,2,3)=array(ichan,iarea,isurf,jj,2)    ! fg

           plotarray(jj,1,4)=array_num(ichan,iarea,isurf,indflag,jj)    ! number in sel. stats
           plotarray(jj,2,4)=array_num(ichan,iarea,isurf,1,jj)        ! all

           IF (ANY(isel_flag == 2)) plotarray(jj,3,4)=array_num(ichan,iarea,isurf,2,jj)  ! active
           IF (ANY(isel_flag == 3)) plotarray(jj,4,4)=array_num(ichan,iarea,isurf,3,jj)  ! used

        
        CASE DEFAULT

           plotarray(jj,1,1)=array(ichan,iarea,isurf,jj,1)    ! obs
           plotarray(jj,2,1)=array(ichan,iarea,isurf,jj,2)    ! fg

           plotarray(jj,1,2)=array(ichan,iarea,isurf,jj,3)    ! fg_dep

           plotarray(jj,1,3)=array_stdv(ichan,iarea,isurf,jj,1) ! stdv obs
           plotarray(jj,2,3)=array_stdv(ichan,iarea,isurf,jj,3) ! stdv fg_dep

           plotarray(jj,1,4)=array_num(ichan,iarea,isurf,indflag,jj)    ! number in sel. stats
           plotarray(jj,2,4)=array_num(ichan,iarea,isurf,1,jj)        ! all

           IF (ANY(isel_flag == 2)) plotarray(jj,3,4)=array_num(ichan,iarea,isurf,2,jj)  ! active
           IF (ANY(isel_flag == 3)) plotarray(jj,4,4)=array_num(ichan,iarea,isurf,3,jj)  ! used

           IF (TRIM(mode) == 'o3' .or. TRIM(mode) == 'o3knmi' .or. TRIM(mode) == 'o3msg' .or. &
             TRIM(mode) == 'temp' .or. TRIM(mode) == 'pwc' .or. &
	     TRIM(mode) == 'gpsro') THEN
              IF (ANY(isel_flag == 6)) plotarray(jj,5,4)=array_num(ichan,iarea,isurf,6,jj)  ! obs passed fg check
           ENDIF

        END SELECT

      ENDDO fill_obs_fg

     END SELECT

 !----------------------

     CALL mag_hist_plot(MODE,ndates,maxlines,npanel,plotarray,clegend  ,&
                       cint,cmin,cmax,ncurves,ccolor,cstyle      ,&
                       cstart,cend,times                         ,&
                       ctitle1,ctitle2,ctitle3,ctext,y_tit)

  ENDDO
  ENDDO
  ENDDO

  CALL PCLOSE

CONTAINS
!------------------------------------------------------------------------------

SUBROUTINE in_hist_nc(file_nc                                            ,&
                     satellite                                           ,&
                     maxchan,maxarea,maxsurf,maxflag,max_alldata_flag    ,&
                     nselect,isel,nfields,cfieldname,narea,isel_a        ,&
                     nsurf,isel_s,date_start,date_end,delt,ndates        ,&
                     fac,plot_flag,numflag,isel_f                        ,&
                     array,array_num,array_stdv,array_cor,default        ,&
                     pres_t,pres_b,cfieldname_stdv,cfieldname_cor        ,&
                     ctitle,ctitle_area,csat_qc_all,times,sensor,ind_chan )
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
!  20030205  Pauline Butterworth: coded some obvious area names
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
    numflag            ,&
    ind_chan(nselect)            ,&!
    times(ndates)      ,&
    sensor             ,&
    satellite

  CHARACTER (LEN=80), INTENT(OUT)  ::  ctitle
  CHARACTER (LEN=80), INTENT(OUT)  ::  ctitle_area(narea)
  CHARACTER (LEN=*), INTENT(OUT) :: &
            csat_qc_all  ! text of satQC for all channels

  REAL, INTENT(OUT)     ::  &
     array(nselect,narea,nsurf,ndates,nfields)  ,&
     array_num(nselect,narea,nsurf,maxflag,ndates)  ,&
     array_stdv(nselect,narea,nsurf,ndates,nfields)  ,&
     array_cor(nselect,narea,nsurf,ndates,nfields)  ,&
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
    ind_surf(nsurf)              ,&!
    ind_flag(maxflag)            ,&!
    ich                          ,&!
    yy1,mm1,dd1,hh1              ,&!
    yy2,mm2,dd2,hh2              ,&!
    indobs,indfg,indana          ,&!
    ipflag                       ,&!
    ierr

  LOGICAL  :: lana_fg

  CHARACTER (LEN=200):: &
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
! Begin program in_hist_nc
!-------------------------------------------------------------------------------
  PRINT *,'Reading netCDF history file : ', file_nc 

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
      PRINT *, attnam, (text(k),k=1,attlen)
      DO k=1,MIN(attlen,LEN(text1))
        text1(k:k)=text(k)
      ENDDO
      deallocate(text)
    ELSEIF(attype.eq.4) THEN                              ! any numerical attr.
      allocate(ival(attlen))
      iret=nf_get_att_int(ncid,NF_GLOBAL,attnam,ival)
      PRINT *,attnam,(ival(k),k=1,attlen)
      IF (attlen > maxchan ) STOP 'problem ival1: attlen larger nchan'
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

! check/get information on file contents (satellite, sensor, grid position, size)
     IF (attnam == 'sensor') THEN
        sensor=ival1(1)
     ENDIF
     IF (attnam == 'satellite') THEN
        satellite=ival1(1)
     ENDIF
!    IF (attnam == 'expver' .and. TRIM(expver) /= text1(1:attlen)) THEN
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
         PRINT *, 'maxflag in sat_hist_plot :', maxflag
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
       ENDIF
    ELSEIF (attnam == 'title') THEN
       WRITE(ctitle,'(a)') text1(1:attlen)
    ELSEIF (attnam == 'flag_types_info') THEN
       IF (attlen > LEN(csat_qc_all)) STOP "increase length of csat_qc_all string"
       WRITE(csat_qc_all,'(a)') text1(1:attlen)
    ENDIF
  ENDDO

  ipflag = 0
  DO i=1,numflag
     IF ( isel_f(i) == plot_flag ) ipflag=i
  ENDDO
  IF (ipflag == 0) THEN
     PRINT *,'Flag to be plotted (',plot_flag,') not found in netCDF-file !'
     PRINT *,'Flags found: ',isel_f
     CALL EXIT(1)
  ENDIF

  PRINT *,'Read: Number of flags  :',numflag
  PRINT *,'      Requested flags  :',isel_f(1:numflag)
  PRINT *,'      Indices of flags :',ind_flag(1:numflag)
  PRINT *,'      Plotflag/Index of plotflag:',plot_flag,ipflag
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
          IF (attlen > maxchan ) STOP 'problem ival1: attlen larger nchan'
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
  IF(ndates > varsize_t) PRINT*,'IN_HIST_NC: THERE ARE MISSING TIME SLOTS IN NETCDF FILE !!!!!!!!!!'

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
     yy1=date_start/1000000
     mm1=(date_start - yy1*1000000)/10000
     dd1=(date_start - yy1*1000000 - mm1*10000)/100
     hh1=date_start - yy1*1000000 - mm1*10000 - dd1*100
     DO i=1,varsize_t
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
        IF(index >= 1 .AND. index <= ndates ) THEN
	    IF( index_s == 0 ) index_s = i
	    index_e = i
        ENDIF
     ENDDO
     IF (index_s==0 .AND. index_e==0) THEN
       PRINT*,'IN_HIST_NC: No data in netcdf file for selected time period.'
       PRINT*,'No plot produced.'
       CALL EXIT(1)
     ENDIF
     start_t = index_s
     count_t = index_e - index_s +1
  ENDIF

  ! Set up time array (regular time intervals - netCDF file
  ! may contain missing time slots; take care of possible offsets
  ! in the time slots here)
  !--------------------------------------------------------------
  yy1=date_start/1000000
  mm1=(date_start - yy1*1000000)/10000
  dd1=(date_start - yy1*1000000 - mm1*10000)/100
  hh1=date_start - yy1*1000000 - mm1*10000 - dd1*100
  yy2=times_in(start_t)/1000000
  mm2=(times_in(start_t) - yy2*1000000)/10000
  dd2=(times_in(start_t) - yy2*1000000 - mm2*10000)/100
  hh2=times_in(start_t) - yy2*1000000 - mm2*10000 - dd2*100

  CALL HOURDIFF(yy2,mm2,dd2,hh2,yy1,mm1,dd1,hh1,dtime,ierr)
  IF(ierr /= 0) THEN
    PRINT *,' IN_HIST_NC: ERROR in call to HOURDIFF.'
    PRINT *,' Date 1 : ',yy1,mm1,dd1,hh1
    PRINT *,' Date 2 : ',yy2,mm2,dd2,hh2
    CALL EXIT(1)
  ENDIF
  dtime = MOD(dtime,delt)

  CALL HOURINCR(yy1,mm1,dd1,hh1,dtime,yy2,mm2,dd2,hh2,ierr)
  IF(ierr /= 0) THEN
    PRINT *,' IN_HIST_NC: ERROR in call to HOURINCR.'
    PRINT *,' Date 1 : ',yy1,mm1,dd1,hh1
    PRINT *,' Date 2 : ',yy2,mm2,dd2,hh2
    CALL EXIT(1)
  ENDIF

  times(1)=yy2*1000000+mm2*10000+dd2*100+hh2
  yy1=times(1)/1000000
  mm1=(times(1) - yy1*1000000)/10000
  dd1=(times(1) - yy1*1000000 - mm1*10000)/100
  hh1=times(1) - yy1*1000000 - mm1*10000 - dd1*100
  DO i=2,ndates
     ierr=0
     CALL HOURINCR(yy1,mm1,dd1,hh1,delt,yy2,mm2,dd2,hh2,ierr)
     IF(ierr /= 0) THEN
       PRINT*,'SAT_HIST_PLOT: ERROR in call to HOURINCR. STOP.'
       CALL EXIT(1)
     ENDIF
     times(i)=yy2*1000000+mm2*10000+dd2*100+hh2
     yy1=yy2
     mm1=mm2
     dd1=dd2
     hh1=hh2
  ENDDO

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

         print*,'array_num_in ',array_num_in(ichan,iarea,isurf,iflag,1)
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
!    PRINT *,indana,indobs
!    PRINT *,indfg,indobs
     IF(indana > 0) WHERE (array_in(:,:,:,:,indana) /= default) &
         array_in(:,:,:,:,indana) = array_in(:,:,:,:,indobs)-array_in(:,:,:,:,indana)
              
     IF(indfg  > 0) WHERE (array_in(:,:,:,:,indfg) /= default ) &
         array_in(:,:,:,:,indfg)= array_in(:,:,:,:,indobs)-array_in(:,:,:,:,indfg)
  ENDIF  

!-------------------------------------------------------------------------------
! Section 7: Search for missing time slots and fill those slots with missing values
!-------------------------------------------------------------------------------
  IF(ndates == varsize_t .AND. date_start == times_in(1) .AND. &
                               date_end   == times_in(varsize_t)) THEN
     array(:,:,:,:,:) = array_in(:,:,:,:,:)
     DO i=1,numflag
        array_num(:,:,:,isel_f(i),:) = array_num_in(:,:,:,i,:)
     END DO
     array_stdv(:,:,:,:,:) = array_stdv_in(:,:,:,:,:)
     array_cor(:,:,:,:,:) = array_cor_in(:,:,:,:,:)
  ELSE
     array(:,:,:,:,:) = 1.e20
     array_num(:,:,:,:,:) = 1.e20
     array_stdv(:,:,:,:,:) = 1.e20
     array_cor(:,:,:,:,:) = 1.e20
     yy1=times(1)/1000000
     mm1=(times(1) - yy1*1000000)/10000
     dd1=(times(1) - yy1*1000000 - mm1*10000)/100
     hh1=times(1) - yy1*1000000 - mm1*10000 - dd1*100
     DO i=start_t,start_t+count_t-1   
        ii=i-start_t+1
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
        IF (MOD(dstart,delt) == 0) THEN
           index=dstart/delt+1
        ELSE
           index=-1             ! data not selected
        ENDIF
        IF(index >= 1 .AND. index <= ndates) THEN
           array(:,:,:,index,:) = array_in(:,:,:,ii,:)
              DO j=1,numflag
                 array_num(:,:,:,isel_f(j),index) = array_num_in(:,:,:,j,ii)
              END DO
           array_num(:,:,:,:,index) = array_num_in(:,:,:,:,ii)
           array_stdv(:,:,:,index,:) = array_stdv_in(:,:,:,ii,:)
           array_cor(:,:,:,index,:) = array_cor_in(:,:,:,ii,:)
        ENDIF
     ENDDO
  ENDIF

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
END SUBROUTINE in_hist_nc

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

SUBROUTINE mag_hist_plot(MODE,ndates,nlines,npanels,array,clegend  ,&
                       cint,cmin,cmax,ncurves,ccolor,cstyle   ,&
                       cstart,cend,times                      ,&
                       ctitle1,ctitle2,ctitle3,ctext,y_tit)

!-------------------------------------------------------------------------------
!
! Description:
!   Plots four panels of timeseries with the given arrays, legends, y-text
!   (Based on old plotroutines, more generalized here)
!
! Author : Christina K"opken
!
! History:
! Version    cdate       Name
! ---------- ---------- ----
! Initial    20010813   Christina K"opken
!            20030313   mod   Removing drop out of missing data from geos
!===============================================================================
!
! Declarations:
!===============================================================================

!IMPLICIT NONE

  REAL, INTENT(INOUT) :: &
    array(ndates,nlines,npanels) ,&!
    cmin(npanels),cmax(npanels),cint(npanels)

  INTEGER, INTENT(IN) :: &
    npanels            ,&!
    nlines             ,&!
    ndates             ,&!
    ncurves(npanels)   ,&!
    times(ndates)

  CHARACTER(LEN=*),INTENT(IN) :: MODE,ctitle1,ctitle2,ctitle3,ctext
  CHARACTER(LEN=*),INTENT(IN) :: y_tit(npanels)
  CHARACTER(LEN=30),INTENT(IN) :: clegend(npanel,nlines), &
                                  ccolor(npanel,nlines),cstyle(npanel,nlines)

! Local variables
!----------------------
  CHARACTER(LEN=19) :: &
    cdate(ndates)  ,&
    axis_date_position(ndates),&
    cstart        ,&
    cend          

  CHARACTER(LEN=11) :: lpap
  INTEGER, PARAMETER :: nplotx = 1        ! Number of plots in the x direction
  INTEGER, PARAMETER :: nploty = 4        ! Number of plots in the y direction
  REAL, PARAMETER :: xoffy = 2.8          ! Offset of each plot
  REAL, PARAMETER :: yoffx = 1.0
  REAL            :: px, py, yleg, psubx, psuby, tick
  REAL    :: xpos(100), ypos(100)
  INTEGER :: mi(12) = (/31,28,31,30,31,30,31,31,30,31,30,31/)
  CHARACTER(LEN=10) :: ctem,grid_date 

  INTEGER :: & 
    nplot    ,&!
    i,j,jj,ngrid

!-------------------------------------------------------------------------------
! Begin Subroutine mag_hist_plot
!-------------------------------------------------------------------------------

   IF (npanels > 4) THEN
     PRINT *,'mag_hist_plot is done for 4 panels, fixed, sorry'
     PRINT *,'Needs modifying of page layout !'
     STOP
   ENDIF

!------------------------------------------------------------------------------
! Section 3: INITIALIZE PLOTTING
!------------------------------------------------------------------------------
 lpap='A4'
  IF ((lpap(1:1) == 't') .OR. (lpap(1:1) == 'T')) THEN
    lpap = 'PS_COL'
    px = 29.7
    py = 21.0
  ELSEIF ((lpap(1:2) == 'A4') .OR. (lpap(1:2) == 'a4')) THEN
    lpap = 'PS_COL'
    py = 29.7
    px = 21.0
  ELSEIF ((lpap(1:2) == 'A3') .OR. (lpap(1:2) == 'a3')) THEN
    lpap = 'PS_COL_A3'
    px = 29.7
    py = 42.0
  ELSE
    WRITE(6,*) 'Illegal plot option...abort'
    STOP
  ENDIF
  CALL PSETC('WORKSTATION_1',lpap)
  CALL PSETC('LAYOUT','POSITIONAL')
  CALL PSETC('PLOT_START','TOP')
  CALL PSETR('SUPER_PAGE_Y_LENGTH',py)
  CALL PSETR('SUPER_PAGE_X_LENGTH',px)
  CALL PSETC('PAGE_FRAME_COLOUR','BLACK')
  CALL PSETC('PAGE_ID_LINE','OFF')
  CALL PSETC('PAGE_ID_LINE_SYSTEM_PLOT','OFF')
  CALL PSETC('PAGE_ID_LINE_DATE_PLOT','OFF')
  CALL PSETC('PAGE_ID_LINE_ERRORS_PLOT','OFF')
  CALL PSETC('PAGE_ID_LINE_LOGO_PLOT','OFF')
  CALL PSETR('PAGE_ID_LINE_HEIGHT',0.25)
  CALL PSETC('SUBPAGE_MAP_PROJECTION','NONE')
 
  YLEG = 5.0                              ! y - length of legend at top of page

! Now set the subpage size
!-----------------------------
  psubx = (px/REAL(nplotx))
  psuby = ((py-yleg)/REAL(nploty))
 
!! Now calculate the page positions for each plot in arrays xpos,ypos
!! Top -> Bottom, Top -> Bottom etc
!-----------------------------
  nplot = 0
  DO i=1, nplotx
    DO j=1, nploty
      nplot = nplot + 1
      xpos(nplot) =  0.
      ypos(nplot) = (py-yleg) - REAL(j)*psuby
    ENDDO
  ENDDO
  CALL PSETR('SUBPAGE_X_LENGTH',psubx-2.*xoffy)
  CALL PSETR('SUBPAGE_Y_LENGTH',psuby-2.*yoffx)
  CALL PSETR('SUBPAGE_X_POSITION',xoffy)
  CALL PSETR('SUBPAGE_Y_POSITION',yoffx)

!--------------------------------------------------------------------
! Set titles : Plot 2xmax_chan radiance curves for each satid.
!              Legend for whole page.
!------------------------------------------------------------------------------

  CALL PSETC('SUBPAGE_FRAME','OFF')
  CALL PSETC('PAGE_FRAME','OFF')
  CALL PSETC('LEGEND','ON')
  CALL PSETC('TEXT_BORDER','OFF')
  CALL PSETI('TEXT_LINE_COUNT',2)
  CALL PSETC('TEXT_QUALITY','HIGH')

!------------------------------------------------------------------------------
! Section 4: Do the plotting
!------------------------------------------------------------------------------

  PRINT *,'mag_hist_plot ',TRIM(ctitle1)
  PRINT *,'mag_hist_plot ',TRIM(ctitle2)
  PRINT *,'mag_hist_plot ',TRIM(ctitle3)
  PRINT *,'mag_hist_plot ',TRIM(ctext)

! Plot fields    
!------------------------------------------------------------------------------

! Set time axis
  ngrid=0
  grid_date='00'
  DO jj=1, ndates
     write (ctem,'(i10)') times(jj)
     IF (ctem(7:8) /= grid_date) THEN
       ngrid=ngrid+1
       axis_date_position(ngrid)=ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'
       grid_date=ctem(7:8)
     ENDIF
!     IF (ctem(9:10) == "00") THEN
!       ngrid=ngrid+1
!       axis_date_position(ngrid)=ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'
!     ENDIF
     cdate(jj)=ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'
  ENDDO

  DO nplot = 1,npanels
! 1st panel

    IF (nplot == 1) THEN
       CALL PSETR('PAGE_X_LENGTH',psubx)
       CALL PSETR('PAGE_Y_LENGTH',psuby+yleg)
       CALL PSETR('PAGE_X_POSITION',xpos(nplot))
       CALL PSETR('PAGE_Y_POSITION',ypos(nplot))
     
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
       CALL PTEXT
    ELSE
       CALL PSETR('PAGE_X_POSITION',xpos(nplot))
       CALL PSETR('PAGE_Y_POSITION',ypos(nplot))
    ENDIF

    IF (ncurves(nplot) > 0)  &
    CALL panel_plot(MODE,xpos(nplot),ypos(nplot),ndates,cstart,cend,axis_date_position(1:ngrid),ngrid ,&
                  cmin(nplot),cmax(nplot),cint(nplot),ncurves(nplot)   ,&
                  array(1:ndates,1:ncurves(nplot),nplot), &
                  cdate,ccolor(nplot,1:ncurves(nplot))   ,&
                        cstyle(nplot,1:ncurves(nplot))   ,&
                  y_tit(nplot)," ",clegend(nplot,1:ncurves(nplot)))

    IF (nplot == 1) CALL PSETR('PAGE_Y_LENGTH',psuby)

  ENDDO

! set new page
  CALL PNEW('SUPER_PAGE')

RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE mag_hist_plot

!-------------------------------------------------------------------------------
SUBROUTINE panel_plot(MODE,xpos,ypos,ndates,cstart,cend,axis_date_position,ngrid,ymin,ymax,tick,&
                      ncurves,z,cdate,ccolor,cstyle              ,&
                      cylab,cy2lab,clegend)
!------------------------------------------------------------------------------
! This subroutine plots one panel on a subpage using magics suibroutine
!-------------------------------------------------------------------------------

  IMPLICIT NONE

  INTEGER, INTENT(IN)    :: ndates,ncurves,ngrid
  REAL,    INTENT(INOUT) :: z(ndates,ncurves)
  REAL,    INTENT(IN)    :: xpos,ypos
  REAL,    INTENT(INOUT) :: ymin,ymax,tick


  CHARACTER(LEN=30),INTENT(IN):: clegend(ncurves)
  CHARACTER(LEN=30),INTENT(IN):: ccolor(ncurves),cstyle(ncurves)
  CHARACTER(LEN=*), INTENT(IN):: MODE,cylab,cy2lab
  CHARACTER(LEN=19),INTENT(IN):: cstart,cend,cdate(ndates),axis_date_position(ndates)


  CHARACTER(LEN=19)    :: czz2(2)
  CHARACTER(LEN=19)    :: axis_date_position_list(ngrid)
  CHARACTER            :: STR_Z*10

  INTEGER              :: i,j,k,ij,ik
  LOGICAL              :: mask(ndates,ncurves)
  LOGICAL              :: LAutoScale, LCALC_NEW_LIMITS
  REAL                 :: SCF, ZRMEAN, ZRSDEV

  REAL :: zz1(2)

!---------------------------
! Beginning of Routine
!---------------------------
   mask=.true.
   LAutoScale=.true.       ! switch on/off the autoscaling
   LCALC_NEW_LIMITS=.true. ! Key to calculate new upper and lower limits
   WHERE (z == default) mask=.false.
   WHERE (abs(z) .gt. 1.E+6) mask=.false. ! Deal with unset parameters
   zmin=MINVAL(z,MASK=mask)
   zmax=MAXVAL(z,MASK=mask)
   PRINT *,'panel_plot : time range : ',cstart,cend
   PRINT *,'panel_plot : min,max,tick',ymin,ymax,tick
   PRINT *,'Min/max of data : ',zmin,zmax
   PRINT *,clegend(1:ncurves)
   PRINT *,ccolor(1:ncurves)
   PRINT *,cstyle(1:ncurves)

!---------------------------
!  Autoscaling (controlled by LAutoScale switch)
!---------------------------

   IF ( LAutoScale ) THEN

!     Procedure to filter unusual values (determination of Mean and Std and establishment of
!     new max and min values
!     -------------------------------------------------------------------------------------
      ZRMEAN=0.
      K=0
      DO J=1, ncurves
        DO I=1, ndates
           IF ( Z(I,J) .NE. ZMAX .AND. Z(I,J) .NE. ZMIN .AND. Z(I,J) .NE. default  ) THEN
              ZRMEAN=ZRMEAN+Z(I,J)
           ELSE
              K=K+1
           ENDIF
        ENDDO
      ENDDO
      ZRMEAN=ZRMEAN/((ndates*ncurves)-K)

      ZRSDEV=0.
      DO J=1, ncurves
        DO I=1, ndates
           IF ( Z(I,J) .NE. ZMAX .AND. Z(I,J) .NE. ZMIN .AND. Z(I,J) .NE. default  ) THEN
              ZRSDEV=ZRSDEV+(Z(I,J)-ZRMEAN)**2
           ENDIF
        ENDDO
      ENDDO
      ZRSDEV=ZRSDEV/((ndates*ncurves)-K)
      ZRSDEV=SQRT(ZRSDEV)

      IJ=INT(ABS(ZMAX/(ZRMEAN+ZRSDEV)))
      IK=INT(ABS(ZMIN/(ZRMEAN+ZRSDEV)))

      IF ( IJ .GE. 10 .and. (TRIM(mode) == 'o3' .or. TRIM(mode) == 'gpsro' .or. TRIM(mode) == 'pwc') ) THEN
          LCALC_NEW_LIMITS=.FALSE.
      ELSEIF ( IJ .GE. 5 ) THEN
          ZMAX=ZRMEAN+ZRSDEV*2   ! the factor 2 can be adjusted
      ENDIF
      IF ( IJ .GE. 10 .and. (TRIM(mode) == 'o3' .or. TRIM(mode) == 'gpsro' .or. TRIM(mode) == 'pwc') ) THEN
          LCALC_NEW_LIMITS=.FALSE.
      ELSEIF ( IK .GE. 5 ) THEN
          ZMIN=ZRMEAN-ZRSDEV*2   ! the factor 2 can be adjusted
      ENDIF

!     When statistics are Missed : keep the default values
!     ----------------------------------------------------

      IF ( LCALC_NEW_LIMITS ) THEN
        IF ( ABS(ZMAX) .GT. 3.E+38 .AND. ABS(ZMIN) .GT. 3.E+10 ) THEN
            PRINT *, "No statistics found"
        ELSEIF ( ABS(ZMAX) .LT. 1000 ) THEN

!         Factor for the definition of upper and lower limits
!         ---------------------------------------------------

            IF ( ABS(ZMAX) .LT. 1. ) THEN
               SCF=1.5
            ELSE
               SCF=1.1
            ENDIF

            IF ( ZMAX .LT. 0. ) THEN
               YMAX=0.
            ELSEIF ( ZMAX .LT. 0.2 ) THEN
               YMAX=0.5
            ELSEIF ( ZMAX .GE. 0.2 .AND. ZMAX .LE. 1. ) THEN
               YMAX=1.
            ELSE
               YMAX=NINT(SCF*ZMAX)+1
            ENDIF


            IF ( ZMIN .LE. 0. ) THEN
               IF ( ZMIN .GT. -0.5 ) then
                   YMIN=-0.5
               ELSEIF ( ZMIN .LE. -0.5 .AND. ZMIN .GT. -1. ) THEN
                   YMIN=-1.
               ELSE
                   YMIN=NINT(SCF*ZMIN)
               ENDIF
            ELSEIF ( ZMIN .LT. 1. ) THEN
               YMIN=0
            ELSE
               YMIN=NINT(ZMIN/SCF)-1
            ENDIF
            PRINT *, "PLOT TEST=", YMAX, YMIN

!         Definition of Y-Axis resolution
!         -------------------------------

            TICK=(YMAX-YMIN)/10
            IF ( TICK .LE. 0.1 ) THEN
                 TICK=0.1
            ELSEIF ( TICK .GT. 0.1 .AND. TICK .LE. 0.2 ) THEN
                 TICK=0.2
            ELSEIF ( TICK .GT. 0.2 .AND. TICK .LT. 1. ) THEN
                 TICK=0.5
            ELSEIF ( TICK .GE. 1. .AND. TICK .LT. 2. ) THEN
               TICK=1
            ELSEIF ( TICK .GE. 2. .AND. TICK .LT. 4. ) THEN
               TICK=2
            ELSEIF ( TICK .GE. 4. .AND. TICK .LT. 10. ) THEN
               TICK=5
            ELSEIF ( TICK .GE. 10. .AND. TICK .LT. 20. ) THEN
               TICK=10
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

!     Appropriate scaling for observations counts (generally high values)
!     -------------------------------------------------------------------

        ELSE
            SCF=1.05
            YMAX=10**(INT(LOG10(SCF*ZMAX)))
            YMAX=(1+INT(ABS(ZMAX)/YMAX))*YMAX

            IF ( YMAX/ZMAX .GT. 4. ) THEN
                  YMAX=YMAX/4
            ELSEIF ( YMAX/ZMAX .GT. 2. ) THEN
                  YMAX=YMAX/2
            ENDIF

            YMIN=0.

            TICK=YMAX/10
        ENDIF
     ENDIF

!     Assign unusual values to upper/lower limits (with Magic++, this procedure is not needed)
!     ---------------------------------------------------------------------

      DO J=1, ncurves
        DO I=1, ndates
           IF ( Z(I,J) .GT. YMAX .AND. Z(I,J) .NE. DEFAULT ) THEN
              Z(I,J) = YMAX
           ENDIF
           IF ( Z(I,J) .LT. YMIN .AND. Z(I,J) .NE. DEFAULT ) THEN
              Z(I,J) = YMIN
           ENDIF
        ENDDO
     ENDDO
   ENDIF

!  End Autoscaling
!-------------------------------

! setting and plotting of X axis
!-------------------------------

! from : /home/rd/stc/job/met_monitor/plot_meteo_metops.f90
  CALL PSETC('AXIS_TYPE','DATE')
  CALL PSETC('AXIS_ORIENTATION','HORIZONTAL')
  CALL PSETC('AXIS_POSITION','BOTTOM')
  CALL PSETC('AXIS_DATE_MIN_VALUE',cstart)
  CALL PSETC('AXIS_DATE_MAX_VALUE',cend)
  CALL PSETC('AXIS_DATE_TYPE','HOURS')
  CALL PSETC('AXIS_DATE_GRID_POSITIONING','POSITIONAL')
  CALL PSET1C('AXIS_DATE_GRID_POSITION_LIST',axis_date_position,ngrid)
! CALL PSETC('AXIS_TITLE','OFF')
  CALL PSETC('AXIS_HOURS_LABEL','OFF')
  CALL PSETC('AXIS_YEARS_LABEL','OFF')
! CALL PSETC('AXIS_DAYS_LABEL','ON')
  CALL PSETC('AXIS_DAYS_LABEL','NUMBER')

  CALL PSETC('AXIS_TICK','OFF')
  CALL PSETC('AXIS_TICK_LABEL','ON')
  CALL PSETR('AXIS_TICK_INTERVAL',6.0)
  CALL PSETC('AXIS_MINOR_TICK','OFF')       ! makes sense if AXIS_DATE_TYPE=DAYS
! CALL PSETI('AXIS_MINOR_TICK_COUNT',4)
  CALL PSETC('AXIS_GRID','ON')
  CALL PSETC('AXIS_GRID_COLOUR','GREY')

  CALL PSETC('AXIS_LINE','ON')
  CALL PSETI('AXIS_LINE_THICKNESS',4)
  CALL PSETI('AXIS_TICK_THICKNESS',4)
  CALL PSETC('AXIS_TITLE','OFF')
  CALL PSETR('AXIS_DAYS_LABEL_HEIGHT',0.25)
!##########################

!ADE  CALL PSETC('AXIS_TYPE','DATE')
!ADE  CALL PSETC('AXIS_DATE_TYPE','DAYS')
!ADE  CALL PSETC('AXIS_HOURS_LABEL','OFF')
!ADE  CALL PSETC('AXIS_YEARS_LABEL','OFF')
!ADE  CALL PSETC('AXIS_DAYS_LABEL','NUMBER')
!ADE  CALL PSETC('AXIS_GRID','OFF')
!ADE  CALL PSETC('AXIS_ORIENTATION','HORIZONTAL')
!ADE  CALL PSETC('AXIS_POSITION','BOTTOM')
!ADE  CALL PSETC('AXIS_DATE_MIN_VALUE',cstart)
!ADE  CALL PSETC('AXIS_DATE_MAX_VALUE',cend)
!ADE  CALL PSETC('AXIS_TICK','OFF')
!ADE  CALL PSETR('AXIS_TICK_INTERVAL',1.0)

!ADE  CALL PSETC('AXIS_LINE','ON')
!ADE  CALL PSETI('AXIS_LINE_THICKNESS',4)
!ADE  CALL PSETI('AXIS_TICK_THICKNESS',4)
!ADE  CALL PSETC('AXIS_TITLE','OFF')
!ADE  CALL PSETR('AXIS_DAYS_LABEL_HEIGHT',0.20)

  CALL PAXIS

  CALL PSETR('AXIS_TICK_LABEL_HEIGHT',0.25)

  CALL PSETC('AXIS_ORIENTATION','VERTICAL')
  CALL PSETC('AXIS_TYPE','REGULAR')
  CALL PSETC('AXIS_POSITION','LEFT')
  CALL PSETR('AXIS_MIN_VALUE',ymin)
  CALL PSETR('AXIS_MAX_VALUE',ymax)
  CALL PSETC('AXIS_TICK_POSITIONING','REGULAR')
  CALL PSETC('AXIS_TICK','ON')
  CALL PSETR('AXIS_TICK_INTERVAL',tick)

  CALL PSETC('AXIS_TICK_LABEL_TYPE','NUMBER')
  IF (TRIM(cylab) == 'Number' .or. TRIM(cylab) == 'number' .or. TRIM(cylab) == 'NUMBER' ) &
      CALL PSETC('AXIS_TICK_LABEL_FORMAT','(I6)')

  CALL PSETC('AXIS_TICK_LABEL_POSITION','ON_TICK')
  CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',2)
  CALL PSETC('AXIS_TICK_LABEL_QUALITY','MEDIUM')
  CALL PSETC('AXIS_MINOR_TICK','OFF')
  CALL PSETI('AXIS_MINOR_TICK_COUNT',1)

  CALL PSETC('AXIS_GRID','ON')                    ! Gridding Lines
  CALL PSETC('AXIS_GRID_COLOUR','GREY')
  CALL PSETI('AXIS_GRID_THICKNESS',1)
  CALL PSETC('AXIS_GRID_LINE_STYLE','SOLID')

  CALL PSETC('AXIS_LINE','ON')
  CALL PSETI('AXIS_LINE_THICKNESS',4)
  CALL PSETI('AXIS_TICK_THICKNESS',4)
  CALL PSETC('AXIS_TICK','ON')
  CALL PSETC('AXIS_TICK_LABEL','ON')
  CALL PSETC('AXIS_TITLE','ON')
  CALL PSETC('AXIS_TITLE_ORIENTATION','VERTICAL')
  CALL PSETR('AXIS_TITLE_HEIGHT',0.25)
  CALL PSETC('AXIS_TITLE_QUALITY','MEDIUM')
  IF (TRIM(mode) == 'gpsro' .and. TRIM(cylab) /= 'Number' .and. TRIM(cylab) /= 'number' .and. TRIM(cylab) /= 'NUMBER') THEN
    CALL PSETC('AXIS_TITLE_TEXT','normalised')
  ELSE
    CALL PSETC('AXIS_TITLE_TEXT',cylab)
  END IF
  CALL PAXIS

 CALL PSETC('AXIS_POSITION','RIGHT')
 CALL PSETC('AXIS_TICK','OFF')
 CALL PSETC('AXIS_TICK_LABEL','OFF')
 CALL PSETC('AXIS_TITLE','ON')
 CALL PSETC('AXIS_TITLE_ORIENTATION','VERTICAL')
 CALL PSETR('AXIS_TITLE_HEIGHT',0.25)
 CALL PSETC('AXIS_TITLE_QUALITY','MEDIUM')
 CALL PSETC('AXIS_TITLE_TEXT',cy2lab)
 CALL PAXIS

  CALL PSETC('AXIS_TICK_LABEL','ON')

  CALL PSETR('AXIS_TICK_INTERVAL',1.0)


!  CALL PSETC('TEXT_QUALITY','HIGH')
!  CALL PSETC('TEXT_COLOUR','BLACK')

! Graph
!--------

  CALL PSETC('GRAPH_LINE','ON')
  CALL PSETC('GRAPH_TYPE','CURVE')
  CALL PSETC('GRAPH_SYMBOL','OFF')
  CALL PSETC('GRAPH_CURVE_METHOD','STRAIGHT')
  CALL PSETR('GRAPH_Y_SUPPRESS_BELOW',ymin)
  CALL PSETR('GRAPH_Y_SUPPRESS_ABOVE',ymax)


! Zero line
!-----------
  zz1(1) = 0.0
  zz1(2) = 0.0
  czz2(1) = cstart
  czz2(2) = cend
  CALL PSETC('LEGEND_ENTRY','OFF')
  CALL PSET1C('GRAPH_CURVE_DATE_X_VALUES',czz2,2)
  CALL PSET1R('GRAPH_CURVE_Y_VALUES',zz1,2)
  CALL PSETI('GRAPH_LINE_THICKNESS',4)
  CALL PSETC('GRAPH_LINE_COLOUR','BLACK')
  CALL PGRAPH


! Curves
!-------
  DO i=1,ncurves
     CALL PSET1C('GRAPH_CURVE_DATE_X_VALUES',cdate,ndates)

    IF (     (TRIM(MODE) == 'geos') &
        .OR. (TRIM(MODE) == 'noaa') &
    .OR. (TRIM(MODE) == 'ears') &
    .OR. (TRIM(MODE) == 'pacrars') &
        .OR. (TRIM(MODE) == 'airs') &
    .OR. (TRIM(MODE) == 'iasi') &
        .OR. (TRIM(MODE) == 'dmsp') &
    .OR. (TRIM(MODE) == 'dmsprainy') &
    .OR. (TRIM(MODE) == 'tcwv') &
    .OR. (TRIM(MODE) == 'meris') &
    .OR. (TRIM(MODE) == 'slmoist') &
    .OR. (TRIM(MODE) == 'rainyamsre') &
    .OR. (TRIM(MODE) == 'tcwvamsre') &
    .OR. (TRIM(MODE) == 'rainytmi') &
    .OR. (TRIM(MODE) == 'tcwvtmi') &
    .OR. (TRIM(MODE) == 'rainyssmis') &
    .OR. (TRIM(MODE) == 'tcwvssmis') &
    .OR. (TRIM(MODE) == 'pwc') &
        .OR. (TRIM(MODE) == 'temp') &
        .OR. (TRIM(MODE) == 'o3knmi') &
        .OR. (TRIM(MODE) == 'o3') &
    .OR. (TRIM(MODE) == 'o3msg') &
    .OR. (TRIM(MODE) == 'gpsro') &
    .OR. (TRIM(MODE) == 'amv_speed') &
    .OR. (TRIM(MODE) == 'scatt_speed') &
    .OR. (TRIM(MODE) == 'dbamv_speed'))  THEN
      CALL PSETC('GRAPH_MISSING_DATA_MODE','IGNORE')  ! set missing data to white
                                                      !   space in radiance departures
                                                      !   for geos only
    ELSE
      CALL PSETC('GRAPH_MISSING_DATA_MODE','IGNORE')
      CALL PSETI('GRAPH_MISSING_DATA_THICKNESS',1)
      CALL PSETC('GRAPH_MISSING_DATA_STYLE',cstyle(i))
      CALL PSETC('GRAPH_MISSING_DATA_COLOUR',ccolor(i))
    ENDIF

     CALL PSETI('GRAPH_LINE_THICKNESS',4)
     CALL PSETC('GRAPH_LINE_STYLE',cstyle(i))
     CALL PSETC('GRAPH_LINE_COLOUR',ccolor(i))
     CALL PSETC('LEGEND_ENTRY','ON')
     CALL PSETC('LEGEND_USER_TEXT',clegend(i))
!     CALL PSET1R('GRAPH_CURVE_Y_VALUES',z(:,i),ndates)
     CALL PSET1R('GRAPH_CURVE_Y_VALUES',z(1,i),ndates)
     CALL PGRAPH
  ENDDO

  CALL PSETC('SUBPAGE_FRAME','ON')
  CALL PNEW('PAGE')

  RETURN
  END SUBROUTINE panel_plot


END PROGRAM sat_hist_plot
