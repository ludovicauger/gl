PROGRAM sat_overview_hist_plot

!-------------------------------------------------------------------------------
!
! Description:
!   Program to plot radiance bias time series from history netCDF files
!    produced by sat_monitor
!
!   - reads netCDF file
!   - plots a number of fields, selection is fixed in program:
!        For all selections, uncorrected O-FG, bias corrected O-FG,
!                    +/- 1 STDEV
!        For all selections, number plots (displayed, total, used, active)
!
! Selection of channels, area, surface type, flags through namelist
!
! Plot titles : Taken from FILE_NC global attributes and modified accordingly
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20030207   P. Butterworth: adapted from sat_hist_plot
!            20030429   Jonathan Smith :  use of mod_sat_common added 
!            20030617   Jonathan Smith :  changes made for mode = 'airs'  
!            20030804   G. v/d Grijn: Adapted to cope with 20 plots on one page
!            20040729   Antje Dethof: Added new mode o3knmi
!            20060926   Rossana Dragani: Added new mode o3msg
!            20071114   Niels Bormann: Added PACRARS, DBAMV
!            20080225   Mohamed DAHOUI : implementation of a dynamical scaling (activated by LAutoScale in panel_plot routine)
!
!===============================================================================
!
! Declarations:
!===============================================================================

! Module used:    
!-------------------------------------------------------------------------------

USE  mod_sat_common

! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

  IMPLICIT NONE

! 1. Variables for grid specification
!-------------------------------------------------------------------------------
  INTEGER, PARAMETER  :: iundef=-9999
  REAL, PARAMETER     :: rundef=-9999.


  INTEGER, PARAMETER  :: &
    npanel=2            ,&! number of different plot panels on plot page (currently fixed)
    maxlines=4          ,&! maximal number of lines per panel
    maxsurf=4           ,&! maximal number of surface types for one single measurement
    nsurf=1             ,&! only 1 surface per channel allowed here
    maxarea=20          ,&! maximal number of bands/areas for history file output
!    maxflag=20          ,&! maximal number of flag types for history file output
    max_alldata_flag=10 ,&! maximal number of flag types for history file output
    maxfields=10        ,&! 
    maxncf=10           ,&! maximum number of netcdf files allowed in one call
    nfields=3
    
! 2. Namelist variables 
!-------------------------------------------------------------------------------
  INTEGER :: &
    satids(maxncf)               ,&! satid no. 
    sensors(maxncf)              ,&! sensor no. 
    no_files                     ,&! no. of netcdf files in input call
!   nfields                      ,&! number of fields to plot
    nchanns(maxncf)              ,&! number of channels/levels to treat 
    sel_channs(maxchan+maxncf+(2*maxncf))=0 ,&! list of channels/levels to treat
    narea                        ,&! number of areas to treat
    isel_area(maxarea)=0         ,&! list of areas to treat
    sel_surfs(maxchan+maxncf+(2*maxncf))=0   ,&! list of surface for each chan of each ncfile
    sel_flags(maxchan+maxncf+(2*maxncf))=0   ,&! flag for each chan of each ncfile to be plotted
    date_start                   ,&! first date to plot
    date_end                     ,&! last date to plot
    delt                         ,&! time increment in hours
    tot_chans(maxncf)=0            ! no. of channs for each sensor requested

  CHARACTER (LEN=500):: &
    mode                            ,&! calling mode / data type
    files_nc=""                     ,&! list of netCDF input files
    cfieldname(maxfields)=" "       ,&! selected fields
    cfieldname_stdv(maxfields)=" "  ,&! selected fields
    cfieldname_cor(maxfields)=" "     ! selected fields

  CHARACTER (LEN=10):: &
     imps(maxchan*maxncf)    ,&!      !set y if channel no. to be plotted in red
     imp(maxchan)

! 3. Data variables
!-------------------------------------------------------------------------------
  INTEGER  :: &
    isel_chan(maxchan)     ,&! list of channs required per netcdf file
    isel_flag(maxflag)=0   ,&! list of flags to read (= all flags in netCDF file)
    wanted_flag(maxchan)=0 ,&! list of flags required per netcdf file matching each channel
    isel_surf(maxchan)     ,&! list of surfs required per netcdf file matching each channel
    isel_s(nsurf)          ,&! surface per channel per ncfile
    plot_flag=0            ,&! flag per channel per ncfile
    satid                  ,&! satid per ncfile
    sensor                 ,&! sensor per ncfile
    numflag                ,&! number of flags found in netcdf file
    runthrough             ,&! runs through plots, 1=radiance, 2=numbers 
    firstnumpanel=0        ,&! counter to start new page for number plots, will become 1 for first
    nselect                ,&! no. of channs per netcdf file
    dtime,ndates,i,ierr,ncf

  INTEGER, ALLOCATABLE :: &
    ind_chan(:)          ,&
    times(:)

  INTEGER   :: noverview=1

  REAL, ALLOCATABLE ::  &    
    array(:,:,:,:,:)      ,&! all data fields as (nselect,narea,nsurf,ndates,nfields)
    array_num(:,:,:,:,:)    ,&! number of data  as (nselect,narea,nsurf,maxflag,ndates)
    array_stdv(:,:,:,:,:) ,&! all stdv fields as (nselect,narea,nsurf,ndates,nfields)
    array_cor(:,:,:,:,:)  ,&! all bias cor fields(nselect,narea,nsurf,ndates,nfields)
    pres_t(:),pres_b(:)       ! top and bottom values of ozone pressure layers

  REAL    :: default, zmin, zmax, pres_bb, pres_tt, miss_nc

  CHARACTER (LEN=240):: file_nc1=" "
  CHARACTER (LEN=200):: ctitle=" ", ctitle1=" ", ctitle2=" ", ctitle3=" ", ctext=" "
  CHARACTER (LEN=40):: chpres="",chan_title=""
  CHARACTER (LEN=10):: cdate_start, cdate_end
  CHARACTER (LEN=7) :: ctop, cbot


  CHARACTER (LEN=80), ALLOCATABLE :: ctitle_area(:)

  LOGICAL, ALLOCATABLE :: &
    mask(:)
!AIRS temporary fix for wavelength 
  INTEGER  :: hsris_channels(maxchan)            ! channel numbers - out of 2,378  
  REAL  :: hsris_wavelengths(maxchan)            !    "    wavelengths (microns) 
  REAL  :: wave_sel                             ! chosen wavelength (microns) 

! 4. Variables for plotting
!-------------------------------------------------------------------------------
  INTEGER   ::  &
    ichan,isel,iarea,isurf,iflag,indflag,jf,jj    ,&
    yy1,mm1,dd1,hh1              ,&! start date
    yy2,mm2,dd2,hh2              ,&! end date
    chan_index                   ,&! index for plot ranges (needed for AIRS with "missing" channels) 
    ncurves(npanel)             

  INTEGER  :: ist, ien,newchan,startchan,endofnc,startofnc,firstfile,manip,flagcount

  REAL      :: &         ! from namelist
    cints_1(maxchan*maxncf)=-99.   ,&! contour interval (for field 1)
    cints_2(maxchan*maxncf)=-99.   ,&! contour interval (for field 2)
    cmins_1(maxchan*maxncf)=-99.   ,&! minimum value for field 1 (=-99. if +/- plot)
    cmaxs_1(maxchan*maxncf)=-99.   ,&! maximum value for field 1 (=-99. if +/- plot)
    cmins_2(maxchan*maxncf)=-99.   ,&! minimum value for field 2 (=-99. if +/- plot)
    cmaxs_2(maxchan*maxncf)=-99.   ,&! maximum value for field 2 (=-99. if +/- plot)
    facs_data(maxncf)=1.          ,&! scaling factor for all fields
    facs(maxfields*maxncf)=1.        ! scaling factor for each field read

  REAL      :: &         ! for plotting
    cint_1(maxchan)=-99.   ,&! contour interval (for field 1)
    cint_2(maxchan)=-99.   ,&! contour interval (for field 2)
    cmin_1(maxchan)=-99.   ,&! minimum value for field 1 (=-99. if +/- plot)
    cmax_1(maxchan)=-99.   ,&! maximum value for field 1 (=-99. if +/- plot)
    cmin_2(maxchan)=-99.   ,&! minimum value for field 2 (=-99. if +/- plot)
    cmax_2(maxchan)=-99.   ,&! maximum value for field 2 (=-99. if +/- plot)
    fac_data=1.            ,&! scaling factor for all fields
    fac(maxfields)=1.        ! scaling factor for each field read



  REAL      :: &
    cmin(npanel)=1.        ,&! min value per panel
    cmax(npanel)=1.        ,&! max value per panel
    cint(npanel)=1.          ! int value per panel

  REAL, ALLOCATABLE     :: &
    plotarray(:,:,:)

  CHARACTER (LEN=80):: &
    y_tit=" "             ,&
    ys_tit(maxncf)=" "   

  CHARACTER (LEN=60):: cdata,clegend(npanel,maxlines) ,&
                             ccolor(npanel,maxlines)  ,&
                             cstyle(npanel,maxlines)
  CHARACTER (LEN=250) :: &
            csat_qc_all    ! text of satQC for all channels
            

  CHARACTER (LEN=10):: ctem,red_chan  
  CHARACTER (LEN=19):: &
    cstart  ,&
    cend, chold, chold2

  NAMELIST /input/mode,files_nc,no_files
  NAMELIST /selection/   &
                 satids,sensors,nchanns,sel_channs,narea, &
                 isel_area,sel_surfs,sel_flags
  NAMELIST /dates/date_start,date_end,delt
  NAMELIST /plot/tot_chans,cints_1,cints_2,  &
                 cmins_1,cmaxs_1,cmins_2,cmaxs_2,  &
                 imps,ctext,facs_data,ys_tit

!-------------------------------------------------------------------------------
! Begin program sat_overview_hist_plot
!-------------------------------------------------------------------------------
 PRINT*,'BEGIN of sat_overview_hist_plot.f90'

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

if ( TRIM(mode) == 'airs' ) then
    call set_hsris_channels( 7, hsris_channels, hsris_wavelengths, airs_chan_num, 122 )
else if ( TRIM(mode) == 'iasi' ) then 
    call set_hsris_channels( 16, hsris_channels, hsris_wavelengths, iasi_chan_num, 122 )
end if

!-------------------------------------------------------------------------------
! Section 1.2: Set up the date information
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
     PRINT *,'sat_overview_hist_plot: ERROR in HOURDIFF, date1/2 :',yy1,mm1,dd1,hh1,yy2,mm2,dd2,hh2
     CALL EXIT(1)
  ENDIF
  ndates=dtime/delt +1
  PRINT *,'Plot time series from/to ',date_start,' ',date_end, &
          ' with ',ndates,' time steps'

! Set up time array
!------------------
  PRINT*,'Allocating times'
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
       PRINT*,'sat_overview_hist_plot: ERROR in call to HOURINCR. STOP.'
       CALL EXIT(1)
     ENDIF
     times(i)=yy2*1000000+mm2*10000+dd2*100+hh2
     yy1=yy2
     mm1=mm2
     dd1=dd2
     hh1=hh2
  ENDDO


!--------------------------------------------------------------------------
! Start Magics
!--------------------------------------------------------------------------
  CALL POPEN

!-------------------------------------------------------------------------- 
! Section 2: Start cycling through the files to extract info from netcdf files           
!            Run through each netcdf file twice, first time radiances, second numbers
!--------------------------------------------------------------------------

  DO runthrough=1,2

! counters for loop through ncfiles
    startchan=0
    newchan=0
    firstfile=1
    endofnc=0

    for_each_ncfile:  DO ncf=1,no_files

      nselect=0
      plot_flag=0
      satid=0
      sensor=0
 
!-------------------------------------------------------------------------- 
! Section 2.1: Setting up the necessary parameters from the namelist input
!--------------------------------------------------------------------------

  ! Name of each netCDF file
  !-----------------------------------------
     startofnc=INDEX(TRIM(files_nc(firstfile:)),'/')
     endofnc=INDEX(TRIM(files_nc(firstfile+startofnc-1:)),'.nc')

     file_nc1=TRIM(files_nc(firstfile+startofnc-1:firstfile+startofnc-1+endofnc+2))

     firstfile=firstfile+startofnc+endofnc
     PRINT*,''
     PRINT*,'FILE=',file_nc1

  ! Satellite details 
  !-----------------------------------------
     satid   = satids(ncf)       
     sensor  = sensors(ncf) 
     nselect = nchanns(ncf)    ! no. of channs for each ncfile

  ! Make the channel/flags/surface selection array for each ncfile and tidy up
  !---------------------------------------------------------------------------
     isel_chan(1:nselect)  = sel_channs(startchan+1:startchan+nselect)  
     wanted_flag(1:nselect)= sel_flags(startchan+1:startchan+nselect)
     isel_surf(1:nselect)  = sel_surfs(startchan+1:startchan+nselect)

     isel_chan(nselect+1:0)  = 0 
     wanted_flag(nselect+1:0)= 0 
     isel_surf(nselect+1:0)  = 0 


  !        cycle through loop index for next ncf file
  !----------------------------------------------------------------
     startchan = startchan+nselect+1   ! add 1 to jump over -99

  ! But can't have more channs selected than available
  !---------------------------------------------------
     IF (nselect > tot_chans(ncf)) THEN
        nselect = tot_chans(ncf)
        PRINT*,'You have chosen more channels than are available, truncating...'
     ENDIF

  ! And can't have channel selection greater than no. of channs
  !------------------------------------------------------------

!     IF (ANY(isel_chan(1:nselect) > tot_chans(ncf))) THEN
!        PRINT*,'Your channel selection contains an invalid number:',isel_chan(1:nselect)
!        PRINT*,'Total number of channels is', tot_chans(ncf)
 !       CALL EXIT(1)
 !    ENDIF

 
  ! Set up the plotting scales etc
  !-------------------------------
     cint_1(:)=cints_1(newchan+1:newchan+tot_chans(ncf))
     cint_2(:)=cints_2(newchan+1:newchan+tot_chans(ncf))   
     cmin_1(:)=cmins_1(newchan+1:newchan+tot_chans(ncf))
     cmax_1(:)=cmaxs_1(newchan+1:newchan+tot_chans(ncf))  
     cmin_2(:)=cmins_2(newchan+1:newchan+tot_chans(ncf))
     cmax_2(:)=cmaxs_2(newchan+1:newchan+tot_chans(ncf)) 
      
     imp(:)=imps(newchan+1:newchan+tot_chans(ncf)) 

 
  !        cycle through loop index for next set of scaling parameters
  !-------------------------------------------------------------------
     newchan =newchan+tot_chans(ncf)

   ! Scaling factor  !! not sure is correct!
   !---------------
     fac=facs(ncf)
     fac_data=facs_data(ncf)


!-------------------------------------------------------------------------- 
! Section 2.2: Can only select one flag for each netcdf file read, so set
!                   here and cycle through data input/plotting for each flag
!--------------------------------------------------------------------------

   DO flagcount=1, nselect  ! for each flag selection

     plot_flag = wanted_flag(flagcount)   ! one flag for each chann for each ncfile

     isel_s(nsurf) = isel_surf(flagcount) ! one surface for each chann for each ncfile
                                          ! nsurf=1

!     IF ((isel_s(nsurf) > maxsurf) .OR. (isel_s(nsurf) <0)) THEN 
!        PRINT*,'Surface',isel_s(nsurf), 'is not valid. Max. no. is',maxsurf 
!        CALL EXIT(1)
!     ENDIF


   ! Set up data arrays
   !-------------------
     PRINT*,'Allocating data arrays'
     ALLOCATE(array(nselect,narea,nsurf,ndates,nfields))
     ALLOCATE(array_stdv(nselect,narea,nsurf,ndates,nfields))
     ALLOCATE(array_cor(nselect,narea,nsurf,ndates,nfields))
     ALLOCATE(array_num(nselect,narea,nsurf,maxflag,ndates))      
     array=0.
     array_stdv=0.
     array_cor=0.
     array_num=0.

     PRINT*,'Allocating pres_t etc'
     ALLOCATE(ind_chan(nselect))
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
     PRINT *,'Flag',plot_flag, 'to be plotted not found!'
     PRINT *,'Max flags possible:', maxflag
     STOP
  ENDIF


!-------------------------------------------------------------------------------
! Section 2.3: Define panel legends (corresponding field selection is done
!                              in plot section below, see plotarray(...)=...)
!-------------------------------------------------------------------------------

  ! fields to be retrieved from netCDF file
  !-----------------------------------------
!   nfields=3
    cfieldname(1) = 'fg_dep'
    cfieldname(2) = 'fg_dep_cor'
    cfieldname(3) = 'fg_dep_cor_std'

  ! Panel details
  !-----------
  ! 1st type of panel is radiance plot
    ncurves(1) = 4
    clegend(1,1) = 'OBS-FG'               ; ccolor(1,1)='BLUE'    ; cstyle(1,1)='SOLID'
    clegend(1,2) = 'bcor OBS-FG'          ; ccolor(1,2)='RED'     ; cstyle(1,2)='SOLID'
    clegend(1,3) = '+stdv'                ; ccolor(1,3)='ROSE'    ; cstyle(1,3)='DOT'
    clegend(1,4) = '-stdv'                ; ccolor(1,4)='ROSE'    ; cstyle(1,4)='DOT'

  ! 2nd type of panel is number plot
    ncurves(2) = 5      ! this is updated below if not all flags are found in file !
    clegend(2,1) = 'n_displayed'  ; ccolor(2,1)='MAGENTA'     ; cstyle(2,1)='SOLID'
    clegend(2,2) = 'n_all'        ; ccolor(2,2)='BLUE'        ; cstyle(2,2)='DOT'
    clegend(2,3) = 'n_active'     ; ccolor(2,3)='RED'         ; cstyle(2,3)='DASH'
    clegend(2,4) = 'n_used'       ; ccolor(2,4)='KELLY_GREEN' ; cstyle(2,4)='DOT'
!   clegend(2,5) = 'n_not_active' ; ccolor(2,5)='CYAN'        ; cstyle(2,5)='DOT'

! Read history file
!-------------------
    CALL in_hist_nc(file_nc1                                                   ,&
                  maxchan,maxarea,maxsurf,maxflag,max_alldata_flag           ,&
                  nselect,isel_chan,nfields,cfieldname,narea,isel_area       ,&
                  nsurf,isel_s,date_start,date_end,delt,ndates               ,&
                  fac(1:nfields),plot_flag,numflag,isel_flag                  ,&
                  array,array_num,array_stdv,array_cor,default                ,&
                  pres_t,pres_b,cfieldname_stdv,cfieldname_cor                ,&
                  ctitle,ctitle_area,csat_qc_all,miss_nc, ind_chan)


!-------------------------------------------------------------------------------
! Section 3: Getting ready to go into plotting now data available
!-------------------------------------------------------------------------------

  PRINT*,'Allocating plotarray'
  ALLOCATE(plotarray(ndates,maxlines,npanel))   ; plotarray=0.


!-------------------------------------------------------------------------------
! Section 3.1: Setting up necessary plotting parameters
!-------------------------------------------------------------------------------

! Time range
!-------------------------------------------------------------------------------
  write (ctem,'(i10)') date_start
  cstart=ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'
  write (ctem,'(i10)') date_end
  cend  =ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'

! Titles (those that are independent of channel, area etc. selection)
!-------------------------------------------------------------------------------
  IF (no_files == 1) THEN
      ctitle1=TRIM(ctitle)
  ELSE   ! adjust top title if more than one ncfile
     ist=INDEX(TRIM(ctitle),'from')
     IF(TRIM(mode)=='geos') &
         ctitle1=(TRIM(ctitle(:ist+4)))//' Geostationary Satellites'
     IF((TRIM(mode)=='noaa') .OR. (TRIM(mode)=='dmsp') .OR. (TRIM(mode)=='ears').OR. (TRIM(mode)=='pacrars')&
        .OR. TRIM(mode)=='amsre' .OR. TRIM(mode)=='tmi' .OR. TRIM(mode)=='ssmis')&
         ctitle1=(TRIM(ctitle(:ist+4)))//' Polar-orbiting Satellites'
  ENDIF

! Check if any used/active
!-------------------------------------------------------------------------------
  ncurves(2) = 2
  IF (ANY(isel_flag == 2)) THEN
     ncurves(2) = ncurves(2) + 1
  ENDIF
  IF (ANY(isel_flag == 3)) THEN
     ncurves(2) = ncurves(2) + 1
  ENDIF
  IF(TRIM(mode) == 'o3' .OR. TRIM(mode) == 'o3knmi' .OR. TRIM(mode) == 'o3msg') THEN
     IF (ANY(isel_flag == 7)) THEN
        ncurves(2) = ncurves(2) + 1
     ENDIF
  ENDIF

!-------------------------------------------------------------------------------
! Section 3.2: Cycling through flags and set up more parameters
!-------------------------------------------------------------------------------
!   DO ichan=1,nselect  ! replaced by stepping through flags - same result  

 
  DO isurf=1,nsurf       ! effectively redundant here since only one surf allowed  
    DO iarea=1,narea     ! effectively redundant here since only one area allowed 

      ichan=flagcount

! Set data usage text
!-----------------------------------------------

        IF (plot_flag == 1) cdata='All data'
        IF (plot_flag == 2) THEN 
          IF(TRIM(mode) == 'airs' .or. TRIM(mode) == 'iasi') THEN
            cdata='Clear data'
          ELSE 
            cdata='Active data'
          END IF
        END IF
        IF (plot_flag == 3) cdata='Used data'
        IF (plot_flag == 4) cdata='Varqc rej data'
        IF (plot_flag == 5) cdata='Blackl data'
        IF (plot_flag == 6) cdata='FG rej data'
        IF (plot_flag == 7) cdata='Not active data'
        IF (plot_flag == 8) cdata='Failed data'
        IF (plot_flag >= 11 .AND. plot_flag <= maxflag) THEN
           WRITE (ctem,'(A,i2,A)') ', ',plot_flag,'='
            ist=INDEX(csat_qc_all,TRIM(ctem))+5

           WRITE (ctem,'(A,i2,A)') ', ',plot_flag+1,'='
           ien=INDEX(csat_qc_all//', 16=',TRIM(ctem))-1
!          cdata='Displayed data: '//csat_qc_all(ist:ien)
           cdata=csat_qc_all(ist:ien)
        ENDIF


! Set index where to find field for selected plot_flag in array_num
!---------------------------------------------------------
!         PRINT *,'Numflag=', numflag
!         PRINT *,'isel_flags = ', isel_flag(1:numflag)
          DO i=1,numflag
             IF ( isel_flag(i) == plot_flag ) indflag=i
          ENDDO


! Select scaling per channel for radiances               
! See if channel needs plotting in red using imp
!-------------------------------------------------------------------------------
     isel=isel_chan(ichan)
! print *, isel, ichan, isel_chan(ichan)
     if (TRIM(mode) == 'airs' .or. TRIM(mode) == 'iasi') then  !for AIRS use array index to get scaling (set out of 324, not 2377)
       chan_index = ind_chan(ichan) 
     else 
       chan_index = isel 
     end if 
 
     cmin(1)=cmin_1(chan_index)    ; cmax(1)=cmax_1(chan_index)  ; cint(1)=cint_1(chan_index)
     cmin(2)=cmin_2(chan_index)    ; cmax(2)=cmax_2(chan_index)  ; cint(2)=cint_2(chan_index)
     red_chan=imp(chan_index) 

 
!  Fill selection dependant titles 
!-------------------------------------------------------------------------------
! ozone version .... generalise using satellite/sensor identification....
     pres_tt=pres_t(ichan)/100. ! channel read from netCDF in selected order
     pres_bb=pres_b(ichan)/100.
     WRITE(ctop,'(F7.2)') pres_tt
     WRITE(cbot,'(F7.2)') pres_bb
     chpres=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' hPa'


!   Set y-axis title for each sub plot = chan_title
!-------------------------------------------------------------------------------

     ! basic title is channel no.   
     WRITE(chan_title,'(i5)') isel  
     chan_title = TRIM(ADJUSTL(chan_title))

     chold=" "
     chold2=" "
     SELECT CASE (TRIM(mode))
     CASE('airs','iasi')
!       forall (jj=1:maxchan,  hsris_channels(jj) == isel ) 
!         wave_sel = hsris_wavelengths(jj)
!       end forall
       do jj=1,maxchan
         if ( hsris_channels(jj) == isel ) then
           wave_sel = hsris_wavelengths(jj)
         endif
       enddo
       write(chold,'(F7.3)') wave_sel
       chold2 = "\\HG0.7\\ \\CLGREY\\" 
       chan_title = TRIM(ADJUSTL(chan_title)) // " " // TRIM(ADJUSTL(chold2)) // TRIM(ADJUSTL(chold)) // " #265m"
       print *, chan_title, mode, chold, isel
       !stop

     CASE('geos')
       IF (satid >= 50 .and. satid < 60) THEN  !Meteosats
          IF      (satid == 52) THEN
           chold='M5-'
          ELSE IF (satid == 53) THEN
           chold='M6-'
          ELSE IF (satid == 54) THEN
           chold='M7-'
          ELSE
           PRINT*,'sat_overview_hist_plot: Need to code title details for satid ',satid
          ENDIF

! Manipulating data selection titles to catch symbols for <,> and
!     clarifying clear % for IR/WV
!-------------------------------------------------------------------------------

          IF(isel == 1) THEN
            chan_title=TRIM(chold)//'WV'
            manip=0
            manip=INDEX(cdata,'70%')
            IF (manip /= 0) THEN
               IF (plot_flag == 12) THEN   !clear >= 70%
                 chold2=TRIM(cdata(:manip-3))//'#076'//TRIM(cdata(manip-2:manip+2))
               ELSE IF (plot_flag == 11) THEN  !clear < 70%
                 chold2=TRIM(cdata(:manip-4))//'#074'//TRIM(cdata(manip:manip+2))
               ENDIF
              cdata=TRIM(chold2)
            ENDIF
          ENDIF

          IF(isel == 2)  THEN
            chan_title=TRIM(chold)//'IR'
            manip=0
            manip=INDEX(cdata,'70%')
            IF (manip /= 0) THEN
              IF (plot_flag == 12) THEN   !clear >= 80%
                 chold2=TRIM(cdata(:manip-3))//'#076'//'= '//TRIM(cdata(manip+4:manip+6))
              ELSE IF (plot_flag == 11) THEN  !clear < 80%
                 chold2=TRIM(cdata(:manip-4))//'#074'//TRIM(cdata(manip+4:manip+6))
              ENDIF
              cdata=TRIM(chold2)
            ENDIF
          ENDIF


       ! MSG!!?

       ELSEIF (satid >= 250 .and. satid < 260) THEN  !GOES
          IF      (satid == 252) THEN
            chold='G8-'
          ELSE IF (satid == 253) THEN
            chold='G9-'
          ELSE IF (satid == 254) THEN
            chold='G10-'
          ELSE IF (satid == 255) THEN
            chold='G11-'
          ELSE IF (satid == 256) THEN
            chold='G12-'
          ELSE
           PRINT*,'sat_overview_hist_plot: Need to code title details for satid ',satid
          ENDIF

          IF(isel == 1) chan_title=TRIM(chold)//'IR3.9'
          IF(isel == 2) chan_title=TRIM(chold)//'WV6.7'
          IF(isel == 3) chan_title=TRIM(chold)//'IR10.7'
          IF(isel == 4) chan_title=TRIM(chold)//'IR12.0'

          manip=0
          manip=INDEX(cdata,'70%')
          IF (manip /= 0) THEN
             chold2=TRIM(cdata(:manip-3))//'#076'//TRIM(cdata(manip-2:))
             cdata=TRIM(chold2)
          ENDIF
          manip=0
          manip=INDEX(cdata,'40%')
          IF (manip /= 0) THEN
             chold2=TRIM(cdata(:manip-3))//'#076'//TRIM(cdata(manip-2:))
             cdata=TRIM(chold2)
          ENDIF

      ELSE
         PRINT*,'sat_overview_hist_plot: Need to code title details for satid ',satid
      ENDIF

     CASE('noaa','ears','pacrars')
       IF      (satid == 222) THEN
          chold='AQUA-'
       ELSE IF (satid == 209) THEN
          chold='N18-'
       ELSE IF (satid == 208) THEN
          chold='N17-'
       ELSE IF (satid == 207) THEN
         chold='N16-'
       ELSE IF (satid == 206) THEN
         chold='N15-'
       ELSE IF (satid == 205) THEN
         chold='N14-'
       ELSE
           PRINT*,'sat_overview_hist_plot: Need to code title details for satid ',satid
       ENDIF

       IF (sensor == 000) WRITE(chan_title,'(a,a,i2)') TRIM(chold),'H',isel  !HIRS
       IF (sensor == 001) WRITE(chan_title,'(a,a,i2)') TRIM(chold),'M',isel  !MSU
       IF (sensor == 002) WRITE(chan_title,'(a,a,i2)') TRIM(chold),'S',isel  !SSU
       IF (sensor == 003) WRITE(chan_title,'(a,a,i2)') TRIM(chold),'AA',isel !AMSU-A
       IF (sensor == 004) WRITE(chan_title,'(a,a,i2)') TRIM(chold),'AB',isel !AMSU-B
       
     CASE('tmi')
       IF      (satid == 282) THEN
          chold='TRMM-'
       ELSE
           PRINT*,'sat_overview_hist_plot: Need to code title details for satid ',satid
       ENDIF

       IF (sensor == 009) WRITE(chan_title,'(a,a,i2)') TRIM(chold),'TMI',isel

     CASE('amsre')
       IF      (satid == 784) THEN
          chold='AQ-'
       ELSE
           PRINT*,'sat_overview_hist_plot: Need to code title details for satid ',satid
       ENDIF

       IF (sensor == 017) WRITE(chan_title,'(a,a,i2)') TRIM(chold),'AMSRE',isel

     CASE('dmsp','ssmis')
       IF      (satid == 249) THEN
          chold='F16-'
       ELSE IF (satid == 248) THEN
          chold='F15-'
       ELSE IF (satid == 247) THEN
          chold='F14-'
       ELSE IF (satid == 246) THEN
          chold='F13-'
       ELSE
           PRINT*,'sat_overview_hist_plot: Need to code title details for satid ',satid
       ENDIF

       IF (sensor == 006 .or. sensor == 010) WRITE(chan_title,'(a,a,i2)') TRIM(chold),'SS',isel  !SSMI


!---------------------------------------------------
! This type of plot not optimum for level data - needs work if required
     CASE('o3','o3knmi','o3msg','pwc')
!        WRITE(chan_title,'(a,i2,a)') 'Layer = ',isel,', '//TRIM(chpres)
        WRITE(chan_title,'(a)') TRIM(chpres)
        ctitle2=TRIM(cdata)
     CASE('temp')
!        WRITE(chan_title,'(a,i2,a)') 'Level = ',isel,', '//TRIM(ctop)//' hPa'
        WRITE(chan_title,'(a)') TRIM(ctop)
        ctitle2=TRIM(cdata)
     CASE('amv_speed','amv_vd','amv_u','amv_v','amv_dir','dbamv_speed',&
      & 'dbamv_vd','dbamv_u','dbamv_v','dbamv_dir','scatt_speed','scatt_vd',&
      & 'scatt_u','scatt_v','scatt_dir')
        WRITE(chan_title,'(a)') TRIM(chpres)
        ctitle2=TRIM(cdata)
!----------------------------------------------------

     END SELECT
     
     IF (TRIM(ctext) == 'EXP = 0001') ctext='Operational Suite (0001)'
     ctitle2=TRIM(ctext)
     ctitle3=TRIM(ctitle_area(iarea))

     IF (isel_s(isurf) == 1) cdata=TRIM(cdata)//' (all surfaces)'
     IF (isel_s(isurf) == 2) cdata=TRIM(cdata)//' (over land)'
     IF (isel_s(isurf) == 3) cdata=TRIM(cdata)//' (over sea)'
     IF (isel_s(isurf) == 4) cdata=TRIM(cdata)//' (over sea-ice)'

!-------------------------------------------------------------------------------
! Section 3.3: Fill in the plotting fields
!-------------------------------------------------------------------------------
    PRINT *,'Plot the fields for selection chan/surf/area/flag :',&
             isel,isel_s(isurf),isel_area(iarea),plot_flag

      DO jj=1,ndates

        plotarray(jj,1,1)=array(ichan,iarea,isurf,jj,1)        ! fg_dep
        plotarray(jj,2,1)=array_cor(ichan,iarea,isurf,jj,1)    ! bcor fg_dep


!-------------------------------------------------------------------------------
       ! bias corrected FG dep +- STDV FG dep
       ! take note of missing data
!-------------------------------------------------------------------------------

       IF ((array_cor(ichan,iarea,isurf,jj,1) /= miss_nc) .AND. &
           (array_stdv(ichan,iarea,isurf,jj,1) /= miss_nc)) THEN 

            plotarray(jj,3,1)=array_cor(ichan,iarea,isurf,jj,1) +     &
                          array_stdv(ichan,iarea,isurf,jj,1)   

            plotarray(jj,4,1)=array_cor(ichan,iarea,isurf,jj,1) - &
                          array_stdv(ichan,iarea,isurf,jj,1)  
       ELSE
            plotarray(jj,3,1) = miss_nc
            plotarray(jj,4,1) = miss_nc
       ENDIF
 
 

        plotarray(jj,1,2)=array_num(ichan,iarea,isurf,indflag,jj)    ! number in sel. stats

        plotarray(jj,2,2)=array_num(ichan,iarea,isurf,1,jj)          ! all

        IF (ANY(isel_flag == 2)) plotarray(jj,3,2)=array_num(ichan,iarea,isurf,2,jj)  ! active
        IF (ANY(isel_flag == 3)) plotarray(jj,4,2)=array_num(ichan,iarea,isurf,3,jj)  ! used
!       IF (ANY(isel_flag == 7)) plotarray(jj,5,2)=array_num(ichan,iarea,isurf,7,jj)  ! not active

       ENDDO

       print*,'noverview=', noverview

       IF (runthrough == 1) THEN 
          PRINT*,'Plotting departures'
       ELSE         
          PRINT*,'Plotting numbers'
          y_tit='Number'
          IF ((ichan==1) .AND. (ncf==1)) THEN
              firstnumpanel=1    ! force new page for number plotting 
          ELSE
              firstnumpanel=0
          ENDIF
       ENDIF


!-------------------------------------------------------------------------------
! Section 3.4: Call the plotting program at last!
!-------------------------------------------------------------------------------

       CALL mag_hist_plot(MODE,ndates,maxlines,npanel,plotarray,clegend,&
                       cint,cmin,cmax,ncurves,ccolor,cstyle      ,&
                       cstart,cend,times,cdata                   ,&
                       ctitle1,ctitle2,ctitle3,chan_title        ,&
                       y_tit,red_chan,noverview,firstnumpanel)

       noverview=noverview+1  !move on to next plot
  
     ENDDO   ! for cycling through area
   ENDDO  ! for cycling through surf

!     ENDDO

!-------------------------------------------------------------------------------
! Section 3.5: Tidy up plotting arrays ready for next cycle
!-------------------------------------------------------------------------------
  DEALLOCATE(plotarray)
  DEALLOCATE(ind_chan)
  DEALLOCATE(pres_t)
  DEALLOCATE(pres_b)
  DEALLOCATE(mask)
  DEALLOCATE(ctitle_area)

  DEALLOCATE(array)
  DEALLOCATE(array_stdv)
  DEALLOCATE(array_cor)
  DEALLOCATE(array_num)   
   
  ENDDO ! for cycling through flags/channels
 

! leave empty space between ncfiles unless at beginning of column
! based on 14 page ps file. At the moment commented out because of change to 20
! plots on one page.
!-------------------------------------------------------------------------------
  PRINT*, 'finished one ncfile'
  PRINT*, 'noverview=',noverview
  

!  IF ((noverview /= 1) .AND. (noverview /= 8) .AND. (noverview /= 15))  noverview=noverview+1 
!  PRINT*, 'finished increment, noverview=',noverview

 

  ENDDO  for_each_ncfile

ENDDO  ! for 2 runs through


!  Close Magics
!-------------------------
CALL PCLOSE


!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
CONTAINS
!------------------------------------------------------------------------------

SUBROUTINE in_hist_nc(file_nc                                            ,&
                     maxchan,maxarea,maxsurf,maxflag,max_alldata_flag    ,&
                     nselect,isel,nfields,cfieldname,narea,isel_a        ,&
                     nsurf,isel_s,date_start,date_end,delt,ndates ,&
                     fac,plot_flag,numflag,isel_f,&
                     array,array_num,array_stdv,array_cor,default   ,&
                     pres_t,pres_b,cfieldname_stdv,cfieldname_cor         ,&
                     ctitle,ctitle_area,csat_qc_all,miss_nc, ind_chan)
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
!  2003xxxx  P. Butterworth: Set some text area strings for popular areas
!  20030603  Jonathan Smith: now output ind_chan (needed for AIRS) 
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
    ind_chan(nselect)            ,&! indices of channels requested 
    numflag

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

  REAL, INTENT(OUT)     :: &
     miss_nc      ! default value in netCDF file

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
    ipflag                      ,&!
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
  PRINT *,'Reading netCDF history file'

  PRINT *,'Read channels :',nselect,isel(1:nselect)
  PRINT *,'Read areas    :',narea,isel_a(1:narea)
  PRINT *,'Read surfaces :',nsurf,isel_s(1:nsurf)
  PRINT *,'Read flag     :',plot_flag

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
      IF (attlen > maxchan ) STOP 'problem ival1: attlen larger maxchan'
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
        ind_chan(i)=-99
        DO k=1,attlen
           IF (isel(i) == ival1(k)) ind_chan(i) = k
        ENDDO
      ENDDO
      IF (MINVAL(ind_chan) < 0) THEN
         PRINT *, '!!Wrong channel(s) requested  : ',isel(1:nselect)
         PRINT *, 'Channels available in netCDF : ',ival1(1:attlen)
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
        ind_surf(i) = -99
        DO k=1,attlen
          IF (isel_s(i) == ival1(k)) ind_surf(i) = k
        ENDDO
      ENDDO
      IF (MINVAL(ind_surf) < 0) THEN
         PRINT *, '!!Wrong surface(s) requested  : ',isel_s(1:nsurf)
         PRINT *, 'Surfaces available in netCDF : ',ival1(1:attlen)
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
         PRINT *, 'Flags in netCDF : ',ival1(1:attlen)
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

  ipflag=0
  DO i=1,numflag
     IF ( isel_f(i) == plot_flag ) ipflag=i
  ENDDO
  IF (ipflag == 0) THEN
     PRINT *,'Flag',plot_flag,'to be plotted is not stored in the netCDF-file !'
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

   !shorthand names for obvious areas,including Magics code for degree symbol
   !            and +/- sign

   IF ((lon_w(iarea)==0.0)  .AND. (lon_e(iarea)==360.0)) THEN

       IF ((lat_n(iarea)==90.0) .AND. (lat_s(iarea)==-90.0)) THEN
          ctitle_area(iarea)='Area: Global'

       ELSE IF ((lat_n(iarea)==90.0) .AND. (lat_s(iarea)==70.0)) THEN
          ctitle_area(iarea)='Area: 70-90@TEXT_CHARACTER_1@N'

       ELSE IF ((lat_n(iarea)==90.0) .AND. (lat_s(iarea)==60.0)) THEN
          ctitle_area(iarea)='Area: 60-90@TEXT_CHARACTER_1@N'

       ELSE IF ((lat_n(iarea)==70.0) .AND. (lat_s(iarea)==20.0)) THEN
          ctitle_area(iarea)='Area: 20-70@TEXT_CHARACTER_1@N'

       ELSE IF ((lat_n(iarea)==60.0) .AND. (lat_s(iarea)==20.0)) THEN
          ctitle_area(iarea)='Area: 20-60@TEXT_CHARACTER_1@N'

       ELSE IF ((lat_n(iarea)==60.0) .AND. (lat_s(iarea)==30.0)) THEN
          ctitle_area(iarea)='Area: 30-60@TEXT_CHARACTER_1@N'

       ELSE IF ((lat_n(iarea)==20.0) .AND. (lat_s(iarea)==-20.0)) THEN
          ctitle_area(iarea)='Area: Tropics (@TEXT_CHARACTER_2@ 20@TEXT_CHARACTER_1@)'

       ELSE IF ((lat_n(iarea)==30.0) .AND. (lat_s(iarea)==-30.0)) THEN
          ctitle_area(iarea)='Area: Tropics (@TEXT_CHARACTER_2@ 30@TEXT_CHARACTER_1@)'

       ELSE IF ((lat_n(iarea)==-20.0) .AND. (lat_s(iarea)==-60.0)) THEN
          ctitle_area(iarea)='Area: 20-60@TEXT_CHARACTER_1@S'

       ELSE IF ((lat_n(iarea)==-20.0) .AND. (lat_s(iarea)==-70.0)) THEN
          ctitle_area(iarea)='Area: 20-70@TEXT_CHARACTER_1@S'

       ELSE IF ((lat_n(iarea)==-30.0) .AND. (lat_s(iarea)==-60.0)) THEN
          ctitle_area(iarea)='Area: 30-60@TEXT_CHARACTER_1@S'

       ELSE IF ((lat_n(iarea)==-60.0) .AND. (lat_s(iarea)==-90.0)) THEN
          ctitle_area(iarea)='Area: 60-90@TEXT_CHARACTER_1@S'

       ELSE IF ((lat_n(iarea)==-70.0) .AND. (lat_s(iarea)==-90.0)) THEN
          ctitle_area(iarea)='Area: 70-90@TEXT_CHARACTER_1@S'

       ENDIF

   ELSE IF ((lon_w(iarea)==10.0)  .AND. (lon_e(iarea)==55.0) .AND. &
       (lat_n(iarea)==30.0) .AND. (lat_s(iarea)==-30.0)) THEN
       ctitle_area(iarea)='Area: Meteosat overlap region'

   ELSE IF ((lon_w(iarea)==-55.0)  .AND. (lon_e(iarea)==-30.0) .AND. &
       (lat_n(iarea)==30.0) .AND. (lat_s(iarea)==-20.0)) THEN
       ctitle_area(iarea)='Area: Meteosat/Goes-E overlap region'

   ELSE

    write(carea(1,iarea),'(F6.1)') lon_w(iarea)
    write(carea(2,iarea),'(F6.1)') lon_e(iarea)
    write(carea(3,iarea),'(F6.1)') lat_n(iarea)
    write(carea(4,iarea),'(F6.1)') lat_s(iarea)
    ctitle_area(iarea)='Area: lon_w='//TRIM(carea(1,iarea))//', lon_e='//TRIM(carea(2,iarea))// &
    ', lat_n='//TRIM(carea(3,iarea))//', lat_s='//TRIM(carea(4,iarea))

    ENDIF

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
          IF (attlen > maxchan ) STOP 'problem ival1: attlen larger maxchan'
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
  ALLOCATE(maskt(count_t) ) 
  maskt=.true.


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

     iret=nf_get_vara_real(ncid, varid_num,start,count,data_num)
     call check_err(iret)
     maskt_num = .true.
     WHERE(data_num(:,:) == miss_nc) maskt_num=.false.
     zmin=MINVAL( data_num, MASK=maskt_num)
     zmax=MAXVAL( data_num, MASK=maskt_num)
     PRINT *,' min/max of data_num: ',zmin,zmax

     DO iflag=1,numflag
        array_num_in(ichan,iarea,isurf,iflag,:) = &
            data_num(ind_flag(iflag),:)

         print*,'array_num_in ',array_num_in(ichan,iarea,isurf,iflag,1)
         maskt = .true.
          WHERE(array_num(ichan,iarea,isurf,iflag,:) == miss_nc) maskt=.false.
          zmin=MINVAL(array_num(ichan,iarea,isurf,iflag,:),MASK=maskt)
          zmax=MAXVAL(array_num(ichan,iarea,isurf,iflag,:),MASK=maskt)
         PRINT *, iflag, '   min/max of numbers: ',zmin,zmax
     ENDDO

  ENDDO
  ENDDO
  ENDDO

  DEALLOCATE (data_num)
  DEALLOCATE(maskt_num) 
  DEALLOCATE(maskt) 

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
         WHERE(data(:) == miss_nc) maskt=.false.
         zmin=MINVAL( data, MASK=maskt)
         zmax=MAXVAL( data, MASK=maskt)
         PRINT *,' min/max of data: ',zmin,zmax

          PRINT *,'   selected channel indices:',ichan,isel(ichan),ind_chan(ichan)
          PRINT *,'   selected area indices:',iarea,isel_a(iarea)
          PRINT *,'   selected surface indices:',isurf,isel_s(isurf),ind_surf(isurf)
         array_in(ichan,iarea,isurf,:,jf) =  data(:)

! Scaling for plotting
        WHERE(array_in(ichan,iarea,isurf,:,jf) /= miss_nc) &
               array_in(ichan,iarea,isurf,:,jf) = array_in(ichan,iarea,isurf,:,jf) * fac(jf)

         maskt=.true.
         WHERE(array_in(ichan,iarea,isurf,:,jf) == miss_nc) maskt=.false.
         zmin=MINVAL(array_in(ichan,iarea,isurf,:,jf),MASK=maskt)
         zmax=MAXVAL(array_in(ichan,iarea,isurf,:,jf),MASK=maskt)
         PRINT *,'   min/max of fac*field: ',zmin,zmax

! read stdv of requested field and select then channels required

        IF (varid_field_stdv(jf) /= -1) THEN
           PRINT *,'Read field: ',TRIM(cfieldname_stdv(jf)),varid_field_stdv(jf)
           iret=nf_get_vara_real(ncid, varid_field_stdv(jf),start,count,data)
           call check_err(iret)

            PRINT *,'   selected channel indices:',ichan,isel(ichan),ind_chan(ichan)
            PRINT *,'   selected area indices:',iarea,isel_a(iarea)
            PRINT *,'   selected surface indices:',isurf,isel_s(isurf),ind_surf(isurf)
           array_stdv_in(ichan,iarea,isurf,:,jf) = data(:)

! Scaling for plotting
           WHERE(array_stdv_in(ichan,iarea,isurf,:,jf) /= miss_nc) &
                 array_stdv_in(ichan,iarea,isurf,:,jf) = &
                           array_stdv_in(ichan,iarea,isurf,:,jf) * fac(jf)

           maskt=.true.
           WHERE(array_stdv_in(ichan,iarea,isurf,:,jf) == miss_nc) maskt=.false.
           zmin=MINVAL(array_stdv_in(ichan,iarea,isurf,:,jf),MASK=maskt)
           zmax=MAXVAL(array_stdv_in(ichan,iarea,isurf,:,jf),MASK=maskt)
           PRINT *,'   min/max of fac*field: ',zmin,zmax
        ENDIF

! read bias correction of requested field and select then channels required

        IF (varid_field_cor(jf) /= -1) THEN
           PRINT *,'Read field: ',TRIM(cfieldname_cor(jf)),varid_field_cor(jf)
           iret=nf_get_vara_real(ncid, varid_field_cor(jf),start,count,data)
           call check_err(iret)

            PRINT *,'   selected channel indices:',ind_chan(ichan)
            PRINT *,'   selected area indices:',isel_a(iarea)
            PRINT *,'   selected surface indices:',ind_surf(isurf)
           array_cor_in(ichan,iarea,isurf,:,jf) = data(:)

! Scaling for plotting
           WHERE(array_cor_in(ichan,iarea,isurf,:,jf) /= miss_nc) &
                 array_cor_in(ichan,iarea,isurf,:,jf) =  &
                        array_cor_in(ichan,iarea,isurf,:,jf) * fac(jf)

           maskt=.true.
            WHERE(array_cor_in(ichan,iarea,isurf,:,jf) == miss_nc) maskt=.false.
            zmin=MINVAL(array_cor_in(ichan,iarea,isurf,:,jf),MASK=maskt)
            zmax=MAXVAL(array_cor_in(ichan,iarea,isurf,:,jf),MASK=maskt)
            PRINT *,'   min/max of fac*field: ',zmin,zmax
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
  print *, 'ndates / varsize_t /date_start / times_in(1) / date_end / times_in(varsize_t)'
  print *, ndates,  varsize_t , date_start , times_in(1) , date_end , times_in(varsize_t) 
  IF(ndates == varsize_t .AND. date_start == times_in(1) .AND. &
                               date_end   == times_in(varsize_t)) THEN
     array(:,:,:,:,:) = array_in(:,:,:,:,:)
     array_num(:,:,:,:,:) = array_num_in(:,:,:,:,:)
     array_stdv(:,:,:,:,:) = array_stdv_in(:,:,:,:,:)
     array_cor(:,:,:,:,:) = array_cor_in(:,:,:,:,:)
  ELSE
     print *, 'Setting missing time slots as missing data'
     array(:,:,:,:,:) = 1.e20
     array_num(:,:,:,:,:) = 1.e20
     array_stdv(:,:,:,:,:) = 1.e20
     array_cor(:,:,:,:,:) = 1.e20
     yy1=date_start/1000000
     mm1=(date_start - yy1*1000000)/10000
     dd1=(date_start - yy1*1000000 - mm1*10000)/100
     hh1=date_start - yy1*1000000 - mm1*10000 - dd1*100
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
                       cstart,cend,times,cdata                ,&
                       ctitle1,ctitle2,ctitle3,chan_title     ,&
                       y_tit,red_chan,noverview,firstnumpanel)

!-------------------------------------------------------------------------------
!
! Description:
!   Plots timeseries with the given arrays, legends, y-text
!   (Based on old plotroutines, more generalized here)
!
! Author : Christina K"opken
!
! History:
! Version    cdate       Name
! ---------- ---------- ----
! Initial    20010813   Christina K"opken
!            20030213   P. Butterworth. Altered based on ATOVS bias plots
!===============================================================================
!
! Declarations:
!===============================================================================

IMPLICIT NONE

  REAL, INTENT(INOUT) :: &
    array(ndates,nlines,npanels) ,&!
    cint(npanels),cmin(npanels),cmax(npanels) 

  INTEGER, INTENT(IN) :: &
    npanels            ,&!
    nlines             ,&!
    ndates             ,&!
    ncurves(npanels)   ,&!
    times(ndates)      ,&!
    firstnumpanel 

  INTEGER, INTENT(INOUT) :: &
    noverview

  CHARACTER(LEN=*),INTENT(IN)    :: MODE,cdata,ctitle1,ctitle2,ctitle3,chan_title,red_chan
  CHARACTER(LEN=*),INTENT(INOUT) :: y_tit
  CHARACTER(LEN=*),INTENT(IN)   :: clegend(npanels,nlines), &
                                    ccolor(npanels,nlines),cstyle(npanels,nlines)

! Local variables
!----------------------
  CHARACTER(LEN=19) :: &
    cdate(ndates), cstart, cend

  CHARACTER(LEN=11) :: lpap
  INTEGER, PARAMETER :: nplotx = 4        ! Number of plots in the x direction
  INTEGER, PARAMETER :: nploty = 5        ! Number of plots in the y direction
  REAL, PARAMETER :: xoffy = 1.4          ! Offset of each plot
  REAL, PARAMETER :: yoffx = 0.6
  REAL            :: px, py, yleg, psubx, psuby, tick
  REAL    :: xpos(100), ypos(100)
  INTEGER :: mi(12) = (/31,28,31,30,31,30,31,31,30,31,30,31/)
  CHARACTER(LEN=10) :: ctem       
  CHARACTER(LEN=2) :: chold3,cstartday,cendday 
  CHARACTER(LEN=3) :: cstartmonth,cendmonth,   &
   cmonth(12)=(/'Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'/)

  INTEGER :: & 
    nplot    ,&!
    i,j,jj, type_plot

  CHARACTER(LEN=30) :: ctimetitle       

!-------------------------------------------------------------------------------
! Begin Subroutine mag_hist_plot
!-------------------------------------------------------------------------------

!-------------------------------------
! Check paper sizes
!-------------------------------------------------------------------------------

 lpap='t'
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

PRINT*, 'arriving in mag_hist_plot'


!--------------------------------------------------------------------
! Calculate the subpage positions for each plot in arrays xpos,ypos
! Top -> Bottom, Top -> Bottom etc
!-------------------------------------------------------------------

  yleg = 3.0                              ! y - length of legend at top of page

  psubx = (px/REAL(nplotx)) - 2.0*xoffy
  psuby = ((py-yleg)/REAL(nploty)) - 2.0*yoffx
  nplot = 0
  DO i=1, nplotx
    DO j=1, nploty
      nplot = nplot + 1
      xpos(nplot) = xoffy + px*(REAL(i-1)/REAL(nplotx))
      ypos(nplot) = (py-yleg) - REAL(j)*(psuby + 2.0*yoffx) + yoffx + 0.5
    ENDDO
  ENDDO


!--------------------------------------------------------------------
! Make timetitle string
!--------------------------------------------------------------------
! e.g. cstart=2003-01-15 00:00:00

  cstartmonth=" " 
  cendmonth=" " 

  DO i=1,12
    IF (i < 10) THEN
       WRITE(chold3,'(i1)') i
       IF (cstart(6:7) == '0'//TRIM(chold3)) cstartmonth = cmonth(i)
       IF (cend(6:7) == '0'//TRIM(chold3)) cendmonth = cmonth(i)
    ELSE
       WRITE(chold3,'(i2)') i
       IF (cstart(6:7) == TRIM(chold3)) cstartmonth = cmonth(i)
       IF (cend(6:7) == TRIM(chold3)) cendmonth = cmonth(i)
    ENDIF
  ENDDO

  ! tidy up single digit days
     IF (cstart(9:9) == '0') cstartday=cstart(10:10)
     IF (cstart(9:9) /= '0') cstartday=cstart(9:10)
     IF (cend(9:9) == '0') cendday=cend(10:10)
     IF (cend(9:9) /= '0') cendday=cend(9:10)

  IF (TRIM(cstart(1:4)) == TRIM(cend(1:4))) THEN        ! same year 
    IF (TRIM(cstartmonth) == TRIM(cendmonth)) THEN    ! same month

      ctimetitle=TRIM(cstartday)//' - '//TRIM(cendday)//' '// &
                       cstartmonth//' '//cstart(1:4)
  
    ELSE  ! different month, same year
      ctimetitle=TRIM(cstartday)//' '//cstartmonth//' - '// &
                  TRIM(cendday)//' '//cendmonth//' '//cstart(1:4)

    ENDIF
  ELSE    ! different year therefore different month
    ctimetitle=TRIM(cstartday)//' '//cstartmonth//' '//cstart(1:4)//' - '// &
               TRIM(cendday)//' '//cendmonth//' '//cend(1:4)
  ENDIF 

!--------------------------------------------------------------------
! Test for radiance or number panel based on y_tit
!--------------------------------------------------------------------
  IF ((TRIM(y_tit)=='Number') .OR. (TRIM(y_tit)=='number') .OR. (TRIM(y_tit)=='NUMBER')) THEN
    type_plot=2    !number
  ELSE
    type_plot=1    !radiance
  ENDIF

PRINT*,'type_plot=',type_plot
PRINT*,'noverview=',noverview


!-------------------------------------------------------------------------------
! Set up superpage parameters for very first plot and titles for each page
!-------------------------------------------------------------------------------

   IF ((noverview == 1) .OR. (firstnumpanel == 1) .OR. (noverview == (nplotx*nploty+1)))  THEN 
 
     IF (noverview == 1)    THEN   ! details for very first plot only

       PRINT*,'Setting up superpage parameters'
       CALL PSETR('SUPER_PAGE_Y_LENGTH',py)
       CALL PSETR('SUPER_PAGE_X_LENGTH',px)
       CALL PSETC('WORKSTATION_1',lpap)
       CALL PSETC('LAYOUT','AUTOMATIC')

       CALL PSETC('PAGE_FRAME','OFF')
       CALL PSETC('PAGE_ID_LINE','OFF')
       CALL PSETC('PAGE_ID_LINE_SYSTEM_PLOT','OFF')
       CALL PSETC('PAGE_ID_LINE_DATE_PLOT','OFF')
       CALL PSETC('PAGE_ID_LINE_ERRORS_PLOT','OFF')
       CALL PSETC('PAGE_ID_LINE_LOGO_PLOT','OFF')
       CALL PSETR('PAGE_ID_LINE_HEIGHT',0.25)
       CALL PSETC('SUBPAGE_MAP_PROJECTION','NONE')
 
       CALL PSETR('PAGE_Y_LENGTH',py)
       CALL PSETR('PAGE_X_LENGTH',px)

!-----------------------------
! Now set the subpage size
!-----------------------------
!       psubx = (px/REAL(nplotx)) - 2.0*xoffy
!       psuby = ((py-yleg)/REAL(nploty)) - 2.0*yoffx

       CALL PSETR('SUBPAGE_X_LENGTH',psubx)
       CALL PSETR('SUBPAGE_Y_LENGTH',psuby)

!       CALL PSETR('SUBPAGE_X_POSITION',xoffy)
!       CALL PSETR('SUBPAGE_Y_POSITION',yoffx)
!       CALL PSETR('PAGE_X_POSITION',xpos(noverview))
!       CALL PSETR('PAGE_Y_POSITION',ypos(noverview))

       PRINT *,'mag_hist_plot ',TRIM(ctitle1)
       PRINT *,'mag_hist_plot ',TRIM(ctitle3)
       PRINT *,'mag_hist_plot ',TRIM(ctitle2)
       PRINT *,'mag_hist_plot ',TRIM(cdata)
     ELSE

!-------------------------------------------------------------------------------
! Resetting noverview back to one if have reached max no. of plots on page
!       (to start new page) or if begining the number plots
!-------------------------------------------------------------------------------
       noverview=1                        
       CALL PNEW('PAGE')
     ENDIF

     CALL PSETC('SUBPAGE_FRAME','OFF')
     CALL PSETC('TEXT_CHARACTER_1','#260')  ! degree symbol
     CALL PSETC('TEXT_CHARACTER_2','#261')  ! +/- symbol
     CALL PSETC('TEXT_MODE','POSITIONAL')
     CALL PSETR('TEXT_BOX_X_POSITION',xoffy) 
     CALL PSETR('TEXT_BOX_Y_POSITION',py-2.5)
     CALL PSETR('TEXT_BOX_X_LENGTH',px-2.0*xoffy)
     CALL PSETR('TEXT_BOX_Y_LENGTH',1.9)
     CALL PSETC('TEXT_BORDER','OFF')
!     CALL PSETR('TEXT_LINE_SPACE_RATIO',2.0)
     CALL PSETI('TEXT_LINE_COUNT',4)
     CALL PSETC('TEXT_QUALITY','HIGH')
     CALL PSETC('TEXT_COLOUR','BLACK')
!     CALL PSETR('TEXT_LINE_HEIGHT_RATIO_1',0.7)
     CALL PSETC('TEXT_LINE_1', TRIM(ctitle1))
!     CALL PSETR('TEXT_LINE_HEIGHT_RATIO_2',0.6)
     CALL PSETC('TEXT_LINE_2', TRIM(ctitle3)//',  '//TRIM(ctimetitle))
!     CALL PSETR('TEXT_LINE_HEIGHT_RATIO_3',0.6)
     CALL PSETC('TEXT_LINE_3', TRIM(ctitle2))
!     CALL PSETR('TEXT_LINE_HEIGHT_RATIO_4',0.6)
     IF (type_plot == 1) &
      CALL PSETC('TEXT_LINE_4',&
         'Departures: blue = uncorrected, red = bias corrected @TEXT_CHARACTER_2@1 SD (dots)')
     IF (type_plot == 2) THEN 
       IF(TRIM(mode) == 'airs' .or. TRIM(mode) == 'iasi') THEN
         CALL PSETC('TEXT_LINE_4','Numbers:  pink = displayed, blue = total, red = clear, green = used')
       ELSE 
         CALL PSETC('TEXT_LINE_4','Numbers:  pink = displayed, blue = total, red = active, green = used')
       END IF
     END IF
     CALL PTEXT
     CALL PRESET('TEXT_MODE')
     CALL PNEW('SUBPAGE')
   ENDIF


!------------------------------------------------------------------------------
! Set up time axes
!------------------------------------------------------------------------------

! Set time axis
  DO jj=1, ndates
     write (ctem,'(i10)') times(jj)
     cdate(jj)=ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'
  ENDDO


!------------------------------------------------------------------------------
! Plot fields    
!------------------------------------------------------------------------------

    CALL panel_plot(MODE,xpos(noverview),ypos(noverview),ndates,cstart,cend       ,&
                  cmin(type_plot),cmax(type_plot),cint(type_plot),ncurves(type_plot)   ,&
                  array(1:ndates,1:ncurves(type_plot),type_plot) ,&
                  cdata,cdate,ccolor(type_plot,1:ncurves(type_plot))   ,&
                  cstyle(type_plot,1:ncurves(type_plot))         ,&
                  y_tit," ",clegend(type_plot,1:ncurves(type_plot)),chan_title,red_chan)



RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE mag_hist_plot
!-------------------------------------------------------------------------------


SUBROUTINE panel_plot(MODE,xpos,ypos,ndates,cstart,cend,ymin,ymax,tick,&
                      ncurves,z,cdata,cdate,ccolor,cstyle              ,&
                      cylab,cy2lab,clegend,chan_title,red_chan)
!-------------------------------------------------------------------------------
! This subroutine plots one panel on a subpage using magics suibroutine
!-------------------------------------------------------------------------------

  IMPLICIT NONE

  INTEGER, INTENT(IN) :: ndates,ncurves
  REAL,    INTENT(INOUT) :: z(ndates,ncurves)
  REAL,    INTENT(IN) :: xpos,ypos
  REAL,    INTENT(INOUT) :: tick, ymin,ymax

  CHARACTER(LEN=*),INTENT(IN):: MODE,clegend(ncurves)
  CHARACTER(LEN=*),INTENT(IN):: ccolor(ncurves),cstyle(ncurves)
  CHARACTER(LEN=*),INTENT(IN):: cylab,cy2lab
  CHARACTER(LEN=*),INTENT(IN):: cstart,cend,cdate(ndates),cdata
  CHARACTER(LEN=*),INTENT(IN):: chan_title,red_chan


  CHARACTER(LEN=19)    :: czz2(2)
  INTEGER              :: i,space
  LOGICAL              :: mask(ndates,ncurves)
  LOGICAL              :: LAutoScale
  REAL                 :: SCF

  REAL :: zz1(2)

!---------------------------
! Beginning of Routine
!---------------------------

PRINT*,'In subroutine panel_plot'

   mask=.true.
   LAutoScale=.true.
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
   PRINT*, 'xpos=',xpos
   PRINT*, 'ypos=',ypos

   IF (ABS(zmin)>1E12 .OR. ABS(zmax)>1E12) THEN ! GvdG This is a temporary setting to avoid failure when using zmin/zmax to determine scaling
      zmin=0
      zmax=0
   ENDIF

!---------------------------
!  Autoscaling
!---------------------------
   IF ( LAutoScale ) THEN
      IF ( ABS(ZMAX) .GT. 3.E+38 .AND. ABS(ZMIN) .GT. 3.E+38 ) THEN
          PRINT *, "No statistics found"
      ELSEIF ( ABS(ZMAX) .LT. 1000 ) THEN

!         Factor for the definition of upper and lower limits
!         ---------------------------------------------------

          IF ( ABS(ZMAX) .LT. 1. ) THEN
             SCF=1.5
          ELSE
             SCF=1.2
          ENDIF

          IF ( ZMAX .LT. 0. ) THEN
             YMAX=0.
          ELSEIF ( ZMAX .LT. 0.5 ) THEN
             YMAX=0.5
          ELSEIF ( ZMAX .GE. 0.5 .AND. ZMAX .LE. 1. ) THEN
             YMAX=1.
          ELSE
             YMAX=NINT(SCF*ZMAX)+1
          ENDIF
          IF ( ZMIN .LT. 0. ) THEN
             IF ( ZMIN .GT. -0.5 ) THEN
                 YMIN=-0.5
             ELSEIF ( ZMIN .GE. -1. .AND. ZMIN .LE. -0.5 ) THEN
                 YMIN=-1.
             ELSE
                 YMIN=NINT(SCF*ZMIN)
             ENDIF
          ELSEIF ( ZMIN .GE. 0. ) THEN
             YMIN=NINT(ZMIN/SCF)
          ENDIF

!         Definition of Y-Axis resolution
!         -------------------------------

          TICK=(YMAX-YMIN)/5
          IF ( TICK .GT. 0.1 .AND. TICK .LE. 0.2 ) THEN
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

!     Appropriate scaling for observations counts (generally high values)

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

          TICK=YMAX/5
      ENDIF
   ENDIF

!  End Autoscaling
!-------------------------------

 
! x-axis details
!---------------

  CALL PSETR('SUBPAGE_X_POSITION',xpos)
  CALL PSETR('SUBPAGE_Y_POSITION',ypos)
  CALL PSETC('AXIS_TYPE','DATE')
  CALL PSETC('AXIS_DATE_TYPE','DAYS')
  CALL PSETR('AXIS_YEARS_LABEL_HEIGHT',0.0) ! since clashes with titles
  CALL PSETC('AXIS_DAYS_LABEL','NUMBER')

  CALL PSETC('AXIS_GRID','ON')
  CALL PSETC('AXIS_GRID_COLOUR','GREY')
  CALL PSETC('AXIS_ORIENTATION','HORIZONTAL')
  CALL PSETC('AXIS_POSITION','BOTTOM')
  CALL PSETC('AXIS_DATE_MIN_VALUE',cstart)
  CALL PSETC('AXIS_DATE_MAX_VALUE',cend)
  CALL PSETC('AXIS_TICK','ON')
  CALL PSETR('AXIS_TICK_INTERVAL',1.0)
  CALL PSETC('AXIS_LINE','ON')
  CALL PSETI('AXIS_LINE_THICKNESS',4)
  CALL PSETI('AXIS_TICK_THICKNESS',4)
  CALL PSETC('AXIS_TITLE','OFF')

  CALL PAXIS

!  CALL PRESET('AXIS_TICK_LABEL_HEIGHT')

! y-axis details
!---------------
  CALL PSETC('AXIS_TICK_LABEL_COLOUR','BLACK')
  CALL PSETC('AXIS_ORIENTATION','VERTICAL')
  CALL PSETC('AXIS_POSITION','LEFT')
  CALL PSETC('AXIS_TYPE','REGULAR')
  CALL PSETR('AXIS_MIN_VALUE',ymin) ! was ymin GvdG
  CALL PSETR('AXIS_MAX_VALUE',ymax) ! was ymax GvdG
  CALL PSETC('AXIS_TICK','ON')
  CALL PSETR('AXIS_TICK_INTERVAL',tick)
  CALL PSETC('AXIS_TICK_LABEL_TYPE','NUMBER')
  CALL PSETC('AXIS_TICK_LABEL_POSITION','ON_TICK')
  CALL PSETR('AXIS_TICK_LABEL_HEIGHT',0.2)
  CALL PSETC('AXIS_TICK_POSITIONING','REGULAR')
  CALL PSETC('AXIS_TITLE_ORIENTATION','VERTICAL')
  CALL PSETR('AXIS_TITLE_HEIGHT',0.21)

  IF (TRIM(cylab) == 'Number') THEN   !title of y-axis
      CALL PSETC('AXIS_TICK_LABEL_FORMAT','(I6)')
      CALL PSETC('AXIS_TITLE_TEXT',TRIM(chan_title))
  ELSE
      CALL PSETC('AXIS_TITLE_TEXT',TRIM(chan_title))
  ENDIF  
    
  IF (TRIM(red_chan) == 'Y' .OR. TRIM(red_chan) == 'y') THEN
      CALL PSETC('AXIS_TITLE_COLOUR','RED')
  ELSE
      CALL PSETC('AXIS_TITLE_COLOUR','BLACK')
  ENDIF      

  CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',1)
  CALL PSETC('AXIS_TICK_LABEL_QUALITY','MEDIUM')
  CALL PSETC('AXIS_MINOR_TICK','ON') ! was off GvdG
  CALL PSETI('AXIS_MINOR_TICK_COUNT',3) ! was 1 GvdG

  CALL PSETC('AXIS_GRID','ON')                    ! Gridding Lines
  CALL PSETC('AXIS_GRID_COLOUR','GREY')
  CALL PSETI('AXIS_GRID_THICKNESS',1)
  CALL PSETC('AXIS_GRID_LINE_STYLE','SOLID')

  CALL PSETC('AXIS_LINE','ON')
  CALL PSETI('AXIS_LINE_THICKNESS',4)
  CALL PSETI('AXIS_TICK_THICKNESS',4)
  CALL PSETC('AXIS_TITLE','ON')

  CALL PSETC('AXIS_TITLE_QUALITY','MEDIUM')

  CALL PAXIS

!  CALL PSETR('AXIS_TICK_INTERVAL',1.0)
!  CALL PSETC('TEXT_QUALITY','HIGH')
!  CALL PSETC('TEXT_COLOUR','BLACK')
!  CALL PSETC('LEGEND','ON')


! print text on data selection
!------------------------------
  CALL PSETC('TEXT_MODE','POSITIONAL')
  CALL PSETI('TEXT_LINE_COUNT',1)
  CALL PSETC('TEXT_LINE_1',cdata)
  CALL PSETR('TEXT_REFERENCE_CHARACTER_HEIGHT',0.25)
  CALL PSETR('TEXT_LINE_HEIGHT_RATIO_1', 1.0)
  CALL PSETR('TEXT_LINE_SPACE_RATIO', 0.1)

  CALL PSETR('TEXT_BOX_X_POSITION',xpos)  ! optimised for 20 plots on page!
  CALL PSETR('TEXT_BOX_Y_POSITION',ypos+2.56)
  CALL PSETR('TEXT_BOX_X_LENGTH', 5.5)
  CALL PSETR('TEXT_BOX_Y_LENGTH', 0.3)
  CALL PTEXT

  CALL PRESET('TEXT_MODE')
  CALL PRESET('TEXT_REFERENCE_CHARACTER_HEIGHT')
  CALL PRESET('TEXT_LINE_HEIGHT_RATIO_1')
  CALL PRESET('TEXT_LINE_SPACE_RATIO')


! Zero line
!-----------
  zz1(1) = 0.0
  zz1(2) = 0.0
  czz2(1) = cstart
  czz2(2) = cend
  CALL PSETC('LEGEND_ENTRY','OFF')
  CALL PSET1C('GRAPH_CURVE_DATE_X_VALUES',czz2,2)
  CALL PSET1R('GRAPH_CURVE_Y_VALUES',zz1,2)
  CALL PSETI('GRAPH_LINE_THICKNESS',2)
  CALL PSETC('GRAPH_LINE_COLOUR','BLACK')
  CALL PSETC('GRAPH_LINE_STYLE','SOLID')
  CALL PGRAPH

! Curves
!-------

  DO i=1,ncurves


    CALL PSETC('GRAPH_SYMBOL','OFF')
    CALL PSETC('GRAPH_CURVE_METHOD','STRAIGHT')
    CALL PSETR('GRAPH_Y_SUPPRESS_BELOW',zmin) ! was ymin GvdG
    CALL PSETR('GRAPH_Y_SUPPRESS_ABOVE',zmax) ! was ymax GvdG


    IF (      (TRIM(MODE) == 'geos')  & 
         .OR. (TRIM(MODE) == 'noaa')  &
	 .OR. (TRIM(MODE) == 'ears')  &
         .OR. (TRIM(MODE) == 'pacrars') &
         .OR. (TRIM(MODE) == 'dmsp')  &
	 .OR. (TRIM(MODE) == 'ssmis') &
	 .OR. (TRIM(MODE) == 'amsre') &
         .OR. (TRIM(MODE) == 'tmi')   &
         .OR. (TRIM(MODE) == 'airs')  &
         .OR. (TRIM(MODE) == 'iasi') )   THEN
      CALL PSETC('GRAPH_MISSING_DATA_MODE','IGNORE')  ! set missing data to white 
                                                      !   space in radiance departures
                                                      !    geos only
    ELSE
      CALL PSETC('GRAPH_MISSING_DATA_MODE','IGNORE')
      CALL PSETI('GRAPH_MISSING_DATA_THICKNESS',1)
      CALL PSETC('GRAPH_MISSING_DATA_STYLE',cstyle(i))
      CALL PSETC('GRAPH_MISSING_DATA_COLOUR',ccolor(i))
    ENDIF

    CALL PSETC('GRAPH_TYPE','CURVE')
    CALL PSETC('GRAPH_LINE','ON')
    CALL PSET1C('GRAPH_CURVE_DATE_X_VALUES',cdate,ndates)
    CALL PSETI('GRAPH_LINE_THICKNESS',4)
    CALL PSETC('GRAPH_LINE_STYLE',cstyle(i))
    CALL PSETC('GRAPH_LINE_COLOUR',ccolor(i))
    CALL PSET1R('GRAPH_CURVE_Y_VALUES',z(1,i),ndates)
    CALL PGRAPH
  ENDDO


  CALL PSETC('SUBPAGE_FRAME','ON')
  CALL PNEW('SUBPAGE')

  RETURN
  END SUBROUTINE panel_plot

END PROGRAM sat_overview_hist_plot
