PROGRAM sat_summary_plot

!-------------------------------------------------------------------------------
!
! Description:
!   Program to plot AIRS radiance bias time series from history netCDF files
!   produced by sat_monitor
!
!   - reads netCDF file
!   - plots a number of fields, for all channels :
!        For each uncorrected O-FG, bias corrected O-FG, cor.O-FG STDEV
!
! Selection of channels, area, surface type, flags through namelist
!
! Plot titles : Taken from FILE_NC global attributes and modified accordingly
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20030711   Jonathan Smith :  based on sat_overview_hist_plot.F90 
!  1.1       20030917   Jonathan Smith :  added wavelength band scales
!            20040728   Gerald van der Grijn: added mode EARS
!            20040729   Antje Dethof: added new mode o3knmi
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
    maxarea=15          ,&! maximal number of bands/areas for history file output
    max_alldata_flag=10 ,&! maximal number of flag types for history file output
    maxfields=10        ,&! 
    maxncf=10           ,&! maximum number of netcdf files allowed in one call
    nfields=3
    
! 2. Namelist variables 
!-------------------------------------------------------------------------------
  INTEGER :: &
    satids(maxncf)               ,&! satid no. 
    sensors(maxncf)              ,&! sensor no. 
    nchanns                      ,&
    no_files                     ,&! no. of netcdf files in input call
!   nfields                      ,&! number of fields to plot
    sel_channs(maxchan+maxncf+(2*maxncf))=0 ,&! list of channels/levels to treat
    narea                        ,&! number of areas to treat
    isel_area(maxarea)=0         ,&! list of areas to treat
    sel_surfs(maxchan+maxncf+(2*maxncf))=0   ,&! list of surface for each chan of each ncfile
    sel_flags(maxchan+maxncf+(2*maxncf))=0   ,&! flag for each chan of each ncfile to be plotted
    date_start                   ,&! first date to plot
    date_end                     ,&! last date to plot
    delt                         ,&! time increment in hours
    tot_chans(maxncf)=0            ! no. of channs for each sensor requested

  CHARACTER (LEN=360):: &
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
    dtime,ndates,i,ierr,ncf

  INTEGER, ALLOCATABLE :: &
    ind_chan(:)          ,&
    times(:)

  INTEGER   :: noverview=1, unit_hsris=122

  REAL, ALLOCATABLE ::  &    
    array(:,:,:,:,:)      ,&! all data fields as (hsris_chan_num,narea,nsurf,ndates,nfields)
    array_num(:,:,:,:,:)    ,&! number of data  as (hsris_chan_num,narea,nsurf,maxflag,ndates)
    array_stdv(:,:,:,:,:) ,&! all stdv fields as (hsris_chan_num,narea,nsurf,ndates,nfields)
    array_cor(:,:,:,:,:)  ,&! all bias cor fields(hsris_chan_num,narea,nsurf,ndates,nfields)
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
  INTEGER, ALLOCATABLE  :: hsris_channels(:)              ! channel numbers
  INTEGER  :: hsris_chan_num 
  REAL, ALLOCATABLE     :: hsris_wavelengths(:)           !    "    wavelengths (microns) 
  REAL     :: wave_sel                       ! chosen wavelength (microns) 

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

! 5. Variables for plotting subroutines 
!-------------------------------------------------------------------------------
  REAL, PARAMETER :: symsize = 0.11 
  REAL, PARAMETER :: yoffx = 0.3
  REAL, PARAMETER :: xoffy = 2.0 ! was 1.4          ! Offset of each plot

!-------------------------------------------------------------------------------
! Begin program sat_overview_hist_plot
!-------------------------------------------------------------------------------
  PRINT*,'BEGIN of sat_324_hist_plot.f90'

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
  END DO


!--------------------------------------------------------------------------
! Start Magics
!--------------------------------------------------------------------------
  CALL POPEN

!-------------------------------------------------------------------------- 
! Section 2: Start cycling through the files to extract info from netcdf files           
!--------------------------------------------------------------------------


! counters for loop through ncfiles
  startchan=0
  newchan=0
  firstfile=1
  endofnc=0

  for_each_ncfile:  DO ncf=1,no_files

    hsris_chan_num=0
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
    
    if ( TRIM(mode) == 'airs' ) then
      hsris_chan_num=airs_chan_num
      ALLOCATE(hsris_wavelengths(hsris_chan_num))
      ALLOCATE(hsris_channels(hsris_chan_num))
      call set_hsris_channels( 7, hsris_channels, hsris_wavelengths, hsris_chan_num, 122 )
    else if ( TRIM(mode) == 'iasi' ) then 
      hsris_chan_num=iasi_chan_num
      ALLOCATE(hsris_wavelengths(hsris_chan_num))
      ALLOCATE(hsris_channels(hsris_chan_num))
      call set_hsris_channels( 16, hsris_channels, hsris_wavelengths, hsris_chan_num, 122 )
    end if

    DO flagcount=2, hsris_chan_num  ! fix constant flag & surface selection
      sel_flags(flagcount) = sel_flags(1)
      sel_surfs(flagcount) = sel_surfs(1)
    END DO 
  ! Make the channel/flags/surface selection array for each ncfile and tidy up
  !---------------------------------------------------------------------------
    isel_chan(1:hsris_chan_num)  = sel_channs(startchan+1:startchan+hsris_chan_num)  
    wanted_flag(1:hsris_chan_num)= sel_flags(startchan+1:startchan+hsris_chan_num)
    isel_surf(1:hsris_chan_num)  = sel_surfs(startchan+1:startchan+hsris_chan_num)

    isel_chan(hsris_chan_num+1:0)  = 0 
    wanted_flag(hsris_chan_num+1:0)= 0 
    isel_surf(hsris_chan_num+1:0)  = 0 


  !        cycle through loop index for next ncf file
  !----------------------------------------------------------------
    startchan = startchan+hsris_chan_num+1   ! add 1 to jump over -99

  ! But can't have more channs selected than available
  !---------------------------------------------------
    IF (hsris_chan_num > tot_chans(ncf)) THEN
       hsris_chan_num = tot_chans(ncf)
       PRINT*,'You have chosen more channels than are available, truncating...'
    ENDIF

  ! And can't have channel selection greater than no. of channs
  !------------------------------------------------------------

     
    imp(:)=imps(newchan+1:newchan+tot_chans(ncf)) 

 
  !        cycle through loop index for next set of scaling parameters
  !-------------------------------------------------------------------
    newchan =newchan+tot_chans(ncf)

   ! Scaling factor  !! not really neeeded anymore
   !---------------
    fac=facs(ncf)
    fac_data=facs_data(ncf)


!-------------------------------------------------------------------------- 
! Section 2.2: Can only select one flag for each netcdf file read, so set
!                   here and cycle through data input/plotting for each flag
!--------------------------------------------------------------------------

    flagcount=1  ! just one flag selection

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
    ALLOCATE(array(hsris_chan_num,narea,nsurf,ndates,nfields))
    ALLOCATE(array_stdv(hsris_chan_num,narea,nsurf,ndates,nfields))
    ALLOCATE(array_cor(hsris_chan_num,narea,nsurf,ndates,nfields))
    ALLOCATE(array_num(hsris_chan_num,narea,nsurf,maxflag,ndates))      
    array=0.
    array_stdv=0.
    array_cor=0.
    array_num=0.

    PRINT*,'Allocating pres_t etc'
    ALLOCATE(ind_chan(hsris_chan_num))
    ALLOCATE(pres_t(hsris_chan_num))
    ALLOCATE(pres_b(hsris_chan_num))
    ALLOCATE(mask(ndates))
    ALLOCATE(ctitle_area(narea))
    ctitle=" " ; ctitle_area=""
    pres_t(:)=0.;pres_b(:)=0.

  ! Flag types to be read in ( = all flags)
  !-------------------------------------------
    DO iflag=1,maxflag
       isel_flag(iflag)=iflag
    END DO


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
                  hsris_chan_num,isel_chan,nfields,cfieldname,narea,isel_area       ,&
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
      IF((TRIM(mode)=='noaa') .OR. (TRIM(mode)=='dmsp') .OR. (TRIM(mode)=='ears')) &
        ctitle1=(TRIM(ctitle(:ist+4)))//' Polar-orbiting Satellites'
    END IF
   IF(TRIM(mode)=='airs') THEN 
        ctitle1= TRIM(ctitle1)//'.  All '//char(hsris_chan_num)//' channels.' 
   END IF
! Check if any used/active
!-------------------------------------------------------------------------------
    ncurves(2) = 2
    IF (ANY(isel_flag == 2)) THEN
      ncurves(2) = ncurves(2) + 1
    END IF
    IF (ANY(isel_flag == 3)) THEN
      ncurves(2) = ncurves(2) + 1
    END IF
    IF(TRIM(mode) == 'o3' .OR. TRIM(mode) == 'o3knmi' ) THEN
      IF (ANY(isel_flag == 7)) THEN
        ncurves(2) = ncurves(2) + 1
      END IF
    END IF

!-------------------------------------------------------------------------------
! Section 3.2: Cycling through flags and set up more parameters
!-------------------------------------------------------------------------------
    do_chan: DO ichan=1,hsris_chan_num    

 
         isurf=1
          iarea=1
     
! Set data usage text
!-----------------------------------------------

        IF (plot_flag == 1) cdata='All data'
        IF (plot_flag == 2) THEN 
          IF(TRIM(mode) == 'airs') THEN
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
!        PRINT *,'Numflag=', numflag
!        PRINT *,'isel_flags = ', isel_flag(1:numflag)
          DO i=1,numflag
             IF ( isel_flag(i) == plot_flag ) indflag=i
          ENDDO


! Select scaling per channel for radiances               
! See if channel needs plotting in red using imp
!-------------------------------------------------------------------------------
     isel=isel_chan(ichan)
     if (TRIM(mode) == 'airs' .or. TRIM(mode) == 'iasi') then  !for AIRS/IASI use array index to get scaling
       chan_index = ind_chan(ichan) 
     else 
       chan_index = isel 
     end if 
 
     cmin(1)=cmin_1(chan_index)    ; cmax(1)=cmax_1(chan_index)  ; cint(1)=cint_1(chan_index)
     cmin(2)=cmin_2(chan_index)    ; cmax(2)=cmax_2(chan_index)  ; cint(2)=cint_2(chan_index)
     red_chan=imp(chan_index) 

 

!   Set y-axis title for each sub plot = chan_title
!-------------------------------------------------------------------------------

     ! basic title is channel no.   
     WRITE(chan_title,'(i5)') isel  
     chan_title = TRIM(ADJUSTL(chan_title))

     chold=" "
     chold2=" "
!      forall (jj=1:maxchan,  hsris_channels(jj) == isel ) 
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
!      print *, chan_title, mode, chold, isel
       !stop

     
     IF (TRIM(ctext) == 'EXP = 0001') ctext='Operational Suite (0001)'
     ctitle2=TRIM(ctext)
     ctitle3 = 'FG departures normalised by their std deviation.  '//TRIM(ctitle_area(iarea))

     IF (isel_s(isurf) == 1) cdata=TRIM(cdata)//' (all surfaces)'
     IF (isel_s(isurf) == 2) cdata=TRIM(cdata)//' (over land)'
     IF (isel_s(isurf) == 3) cdata=TRIM(cdata)//' (over sea)'
     IF (isel_s(isurf) == 4) cdata=TRIM(cdata)//' (over sea-ice)'

!-------------------------------------------------------------------------------
! Section 3.3: Fill in the plotting fields
!-------------------------------------------------------------------------------
    PRINT *,'Plot the fields for selection chan/surf/area/flag :',&
             isel,isel_s(isurf),isel_area(iarea),plot_flag

      dodates : DO jj=1,ndates

        plotarray(jj,1,1)=array(ichan,iarea,isurf,jj,1)        ! fg_dep
!        plotarray(jj,2,1)=array_cor(ichan,iarea,isurf,jj,1)    ! bcor fg_dep


!-------------------------------------------------------------------------------
       ! bias corrected FG dep +- STDV FG dep
       ! take note of missing data
!-------------------------------------------------------------------------------

       IF ((array_cor(ichan,iarea,isurf,jj,1) /= miss_nc) .AND. &
           (array_stdv(ichan,iarea,isurf,jj,1) /= miss_nc)) THEN 

            plotarray(jj,2,1) = array_cor(ichan,iarea,isurf,jj,1)  &   ! normalise the bcor fg_dep
                                 / array_stdv(ichan,iarea,isurf,jj,1)  
    
            plotarray(jj,3,1)=array_stdv(ichan,iarea,isurf,jj,1)       ! store std deviation

            plotarray(jj,4,1)=array_cor(ichan,iarea,isurf,jj,1)     ! store bcor fg_dep

       ELSE
            plotarray(jj,2,1) = miss_nc
            plotarray(jj,3,1) = miss_nc
            plotarray(jj,4,1) = miss_nc
       ENDIF
 
 

        plotarray(jj,1,2)=array_num(ichan,iarea,isurf,indflag,jj)    ! number in sel. stats

        plotarray(jj,2,2)=array_num(ichan,iarea,isurf,1,jj)          ! all

        IF (ANY(isel_flag == 2)) plotarray(jj,3,2)=array_num(ichan,iarea,isurf,2,jj)  ! active
        IF (ANY(isel_flag == 3)) plotarray(jj,4,2)=array_num(ichan,iarea,isurf,3,jj)  ! used
!       IF (ANY(isel_flag == 7)) plotarray(jj,5,2)=array_num(ichan,iarea,isurf,7,jj)  ! not active

       END DO dodates

       !  PRINT*,'Plotting departures'
     
!-------------------------------------------------------------------------------
! Section 3.4: Call the plotting program at last!
!-------------------------------------------------------------------------------

       CALL mag_hist_plot(MODE,hsris_chan_num,ndates,maxlines,npanel,plotarray,clegend,&
                       cint,cmin,cmax,ncurves,ccolor,cstyle      ,&
                       cstart,cend,times,cdata                   ,&
                       ctitle1,ctitle2,ctitle3,chan_title        ,&
                       y_tit,red_chan,noverview,firstnumpanel, ichan)
       
       noverview=noverview+1  !move on to next plot
  
    END DO do_chan
 
!Set time axis
    CALL PSETC ('AXIS_LINE_COLOUR','KELLY_GREEN')
    CALL PSETI ('AXIS_LINE_THICKNESS',1)
    CALL PSETC ('AXIS_TYPE','DATE')  
    CALL PSETC ('AXIS_DATE_TYPE','DAYS')     
    CALL PSETR('AXIS_YEARS_LABEL_HEIGHT',0.0) ! since not required 
    CALL PSETC('AXIS_DAYS_LABEL','NUMBER')
    CALL PSETC ('AXIS_DATE_MIN_VALUE',cstart)     
    CALL PSETC ('AXIS_DATE_MAX_VALUE',cend)     
    CALL PSETR ('AXIS_TICK_INTERVAL',1.0)        
    CALL PSETC ('AXIS_TITLE','OFF')
!new page
    CALL PNEW('SUBPAGE')
    CALL PSETC('SUBPAGE_FRAME','OFF')
    CALL PSETC ('AXIS_POSITION', 'BOTTOM')
    CALL PSETR ('SUBPAGE_X_POSITION',xoffy+0.085)
    CALL PSETR ('SUBPAGE_Y_POSITION', yoffx + 1.2 )          ! yoffx = 0.1
    CALL PSETR ('SUBPAGE_X_LENGTH', (0.11 * 1.2 * (ndates -1)) )
    CALL PSETR ('SUBPAGE_Y_LENGTH',0.01)
!draw axis
    CALL PAXIS 
!new page
    CALL PNEW('SUBPAGE')
    CALL PSETC('SUBPAGE_FRAME','OFF')
    CALL PSETC ('AXIS_POSITION', 'TOP')
    CALL PSETR ('SUBPAGE_X_POSITION',xoffy+0.085)
    CALL PSETR ('SUBPAGE_Y_POSITION',25.95+yoffx+1.2)
    CALL PSETR ('SUBPAGE_X_LENGTH', (0.11 * 1.2 * (ndates -1)) )  !THINK ITS NDATES - 1 and REMOVE THE 0.055 TO LINEUP WITH SYMBOL CENTRES
    CALL PSETR ('SUBPAGE_Y_LENGTH',0.01)
!draw axis
    CALL PAXIS 
!new page
    CALL PNEW('SUBPAGE')
    CALL PSETC('SUBPAGE_FRAME','OFF')
    CALL PSETC ('AXIS_POSITION', 'BOTTOM')
    CALL PSETR ('SUBPAGE_X_POSITION',xoffy+10.5+0.085)
    CALL PSETR ('SUBPAGE_Y_POSITION', yoffx + 1.2 )
    CALL PSETR ('SUBPAGE_X_LENGTH', (0.11 * 1.2 * (ndates -1)) )
    CALL PSETR ('SUBPAGE_Y_LENGTH',0.01)
!draw axis
    CALL PAXIS 
!new page
    CALL PNEW('SUBPAGE')
    CALL PSETC('SUBPAGE_FRAME','OFF')
    CALL PSETC ('AXIS_POSITION', 'TOP')
    CALL PSETR ('SUBPAGE_X_POSITION',xoffy+10.5+0.085)
    CALL PSETR ('SUBPAGE_Y_POSITION',25.95+yoffx+1.2)
    CALL PSETR ('SUBPAGE_X_LENGTH', (0.11 * 1.2 * (ndates -1)) )
    CALL PSETR ('SUBPAGE_Y_LENGTH',0.01)
!draw axis
    CALL PAXIS 
!draw key 
    CALL symb_scale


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
   


!leave empty space between ncfiles unless at beginning of column
! based on 14 page ps file
!-------------------------------------------------------------------------------
  PRINT*, 'finished one ncfile'
  PRINT*, 'noverview=',noverview
  

  IF ((noverview /= 1) .AND. (noverview /= 8) .AND. (noverview /= 15))  noverview=noverview+1 
  PRINT*, 'finished increment, noverview=',noverview

 

  END DO  for_each_ncfile


!  Close Magics
!-------------------------
CALL PCLOSE


!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
CONTAINS
!------------------------------------------------------------------------------

SUBROUTINE in_hist_nc(file_nc                                            ,&
                     maxchan,maxarea,maxsurf,maxflag,max_alldata_flag    ,&
                     hsris_chan_num,isel,nfields,cfieldname,narea,isel_a        ,&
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
    hsris_chan_num,isel(hsris_chan_num),nfields,narea,isel_a(narea) ,&!
!   numflag,isel_f(numflag),nsurf,isel_s(nsurf)       ,&!
    nsurf,isel_s(nsurf)                               ,&!
    plot_flag                                         ,&!
    date_start,date_end,ndates,delt

  INTEGER, INTENT(INOUT)  :: &
    isel_f(maxflag)

  INTEGER, INTENT(OUT)  :: &
    ind_chan(hsris_chan_num)            ,&! indices of channels requested 
    numflag

  CHARACTER (LEN=80), INTENT(OUT)  ::  ctitle
  CHARACTER (LEN=80), INTENT(OUT)  ::  ctitle_area(narea)
  CHARACTER (LEN=*), INTENT(OUT) :: &
            csat_qc_all  ! text of satQC for all channels

  REAL, INTENT(OUT)     ::  &
     array(hsris_chan_num,narea,nsurf,ndates,nfields)  ,&
     array_num(hsris_chan_num,narea,nsurf,maxflag,ndates)  ,&
     array_stdv(hsris_chan_num,narea,nsurf,ndates,nfields)  ,&
     array_cor(hsris_chan_num,narea,nsurf,ndates,nfields)  ,&
     pres_t(hsris_chan_num),pres_b(hsris_chan_num) ,&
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

  PRINT *,'Read channels :',hsris_chan_num,isel(1:hsris_chan_num)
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
      DO i=1,hsris_chan_num
        ind_chan(i)=-99
        DO k=1,attlen
           IF (isel(i) == ival1(k)) ind_chan(i) = k
        ENDDO
      ENDDO
      IF (MINVAL(ind_chan) < 0) THEN
         PRINT *, '!!Wrong channel(s) requested  : ',isel(1:hsris_chan_num)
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
  PRINT *,'Read: Number of chan   :',hsris_chan_num
  PRINT *,'      Requested chans  :',isel(1:hsris_chan_num)
  PRINT *,'      Indices of chans :',ind_chan(1:hsris_chan_num)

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
          DO ii=1,hsris_chan_num
            DO k=1,attlen
               IF (isel(ii) == k) pres_t(ii) = rval2(k)
            ENDDO
          ENDDO
        ELSEIF (attnam == 'level_bot') THEN
          ierr=0
          DO ii=1,hsris_chan_num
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
     PRINT *, 'fields required  : ',isel(1:hsris_chan_num),cfieldname(1:nfields)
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
!  ALLOCATE(array_num_in(hsris_chan_num,narea,nsurf,varsize_flag,count_t))
  ALLOCATE(array_num_in(hsris_chan_num,narea,nsurf,maxflag,count_t))
  ALLOCATE(array_in(hsris_chan_num,narea,nsurf,count_t,nfields))
  ALLOCATE(array_stdv_in(hsris_chan_num,narea,nsurf,count_t,nfields))
  ALLOCATE(array_cor_in(hsris_chan_num,narea,nsurf,count_t,nfields))

!-------------------------------------------------------------------------------
! Section 5.1: Read the numbers
!-------------------------------------------------------------------------------

  ALLOCATE (data_num(varsize_flag,count_t) )
  ALLOCATE(maskt_num(varsize_flag,count_t) ) 
  maskt_num=.true.
  ALLOCATE(maskt(count_t) ) 
  maskt=.true.


  DO ichan=1,hsris_chan_num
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

!       print*,'array_num_in ',array_num_in(ichan,iarea,isurf,iflag,1)
!       maskt = .true.
!       WHERE(array_num(ichan,iarea,isurf,iflag,:) == miss_nc) maskt=.false.
!       zmin=MINVAL(array_num(ichan,iarea,isurf,iflag,:),MASK=maskt)
!       zmax=MAXVAL(array_num(ichan,iarea,isurf,iflag,:),MASK=maskt)
!       PRINT *, iflag, '   min/max of numbers: ',zmin,zmax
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

  DO ichan=1,hsris_chan_num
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



SUBROUTINE mag_hist_plot(MODE,hsris_chan_num,ndates,nlines,npanels,array,clegend  ,&
                       cint,cmin,cmax,ncurves,ccolor,cstyle   ,&
                       cstart,cend,times,cdata                ,&
                       ctitle1,ctitle2,ctitle3,chan_title     ,&
                       y_tit,red_chan,noverview,firstnumpanel, channel)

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
    hsris_chan_num     ,&!
    npanels            ,&!
    nlines             ,&!
    ndates             ,&!
    ncurves(npanels)   ,&!
    times(ndates)      ,&!
    firstnumpanel      ,&!
    channel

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
  INTEGER           :: nplotx            ! Number of plots in the x direction
  INTEGER           :: nploty            ! Number of plots in the y direction
  REAL              :: px, py, yleg, psubx, psuby, tick
  REAL, ALLOCATABLE :: xpos(:), ypos(:)
  REAL              :: xpostick, ypostick
  INTEGER           :: mi(12) = (/31,28,31,30,31,30,31,31,30,31,30,31/)       
  CHARACTER(LEN=10) :: ctem
  LOGICAL           :: tickcolred       
  CHARACTER(LEN=2)  :: chold3,cstartday,cendday 
  CHARACTER(LEN=3)  :: cstartmonth,cendmonth,   &
                       cmonth(12)=(/'Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'/)

  INTEGER :: & 
    nplot    ,&!
    i,j,jj, type_plot

  CHARACTER(LEN=30) :: ctimetitle       
  CHARACTER (LEN=11) :: band_text
  CHARACTER (LEN=16) :: band_colour

!-------------------------------------------------------------------------------
! Begin Subroutine mag_hist_plot
!-------------------------------------------------------------------------------
ALLOCATE(xpos(hsris_chan_num))
ALLOCATE(ypos(hsris_chan_num))

! Hardcoded to produce plot with two columns
nplotx=2
nploty=hsris_chan_num/2  

!-------------------------------------
! Check paper sizes
!-------------------------------------------------------------------------------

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

!PRINT*, 'arriving in mag_hist_plot'


!--------------------------------------------------------------------
! Calculate the subpage positions for each plot in arrays xpos,ypos
! Top -> Bottom, Top -> Bottom etc
!-------------------------------------------------------------------

  yleg = 1.5                              ! y - length of legend at top of page

  psubx = (px/REAL(nplotx)) - 2.0*xoffy         ! not used
  psuby = ((py-yleg)/REAL(nploty)) - 2.0*yoffx   ! not used
  nplot = 0
  DO i=1, nplotx
    DO j=1, nploty
      nplot = nplot + 1
      xpos(nplot) = xoffy + px*(REAL(i-1)/REAL(nplotx)) 
! too many redundant parameters   ypos(nplot) = (py-yleg) - REAL(j)*(psuby + 2.0*yoffx) + yoffx + 0.5
      ypos(nplot) = yoffx + ((py-yleg) * ( 1 - REAL(j)/(REAL(nploty)*1.09))) - 1.0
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
!       CALL PSETC('WORKSTATION_1',lpap)
       CALL PSETC('LAYOUT','POSITIONAL')   ! was AUTOMATIC

       CALL PSETC('PAGE_FRAME','OFF')
       CALL PSETC('PAGE_ID_LINE','ON')
       CALL PSETC('PAGE_ID_LINE_SYSTEM_PLOT','OFF')
       CALL PSETC('PAGE_ID_LINE_DATE_PLOT','ON')
       CALL PSETC('PAGE_ID_LINE_ERRORS_PLOT','OFF')
       CALL PSETC('PAGE_ID_LINE_LOGO_PLOT','ON')
       CALL PSETR('PAGE_ID_LINE_HEIGHT',0.25)
       CALL PSETC('SUBPAGE_MAP_PROJECTION','NONE')
 
       CALL PSETR('PAGE_Y_LENGTH',py)
       CALL PSETR('PAGE_X_LENGTH',px)

!-----------------------------
! Now set the subpage size
!-----------------------------
!       psubx = (px/REAL(nplotx)) - 2.0*xoffy
!       psuby = ((py-yleg)/REAL(nploty)) - 2.0*yoffx

       CALL PSETR('SUBPAGE_X_LENGTH',px)
       CALL PSETR('SUBPAGE_Y_LENGTH',py-yleg)

       CALL PSETR('SUBPAGE_X_POSITION',0.0)
       CALL PSETR('SUBPAGE_Y_POSITION',0.0)
       CALL PSETR('PAGE_X_POSITION',0.0)
       CALL PSETR('PAGE_Y_POSITION',0.0)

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
     CALL PSETR('TEXT_BOX_Y_POSITION',py-yleg)
     CALL PSETR('TEXT_BOX_X_LENGTH',px-2.0*xoffy)
     CALL PSETR('TEXT_BOX_Y_LENGTH',yleg)
     CALL PSETC('TEXT_BORDER','OFF')
!     CALL PSETR('TEXT_LINE_SPACE_RATIO',2.0)
     CALL PSETI('TEXT_LINE_COUNT',3)
     CALL PSETC('TEXT_QUALITY','HIGH')
     CALL PSETC('TEXT_COLOUR','BLACK')
!     CALL PSETR('TEXT_LINE_HEIGHT_RATIO_1',0.7)
     CALL PSETC('TEXT_LINE_1', TRIM(ctitle1))
!     CALL PSETR('TEXT_LINE_HEIGHT_RATIO_2',0.6)
     CALL PSETC('TEXT_LINE_2', TRIM(ctitle3)//',  '//TRIM(ctimetitle))
!     CALL PSETR('TEXT_LINE_HEIGHT_RATIO_3',0.6)
     CALL PSETC('TEXT_LINE_3', TRIM(ctitle2))
!     CALL PSETR('TEXT_LINE_HEIGHT_RATIO_4',0.6)
     CALL PTEXT
     CALL PRESET('TEXT_MODE')
   ENDIF


!------------------------------------------------------------------------------
! Set up time axes
!------------------------------------------------------------------------------

! Set time axis
  DO jj=1, ndates
     write (ctem,'(i10)') times(jj)
     cdate(jj)=ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'
  END DO
  IF (TRIM(red_chan) == 'Y' .OR. TRIM(red_chan) == 'y') THEN
      tickcolred = .true.
  ELSE
      tickcolred = .false.
  END IF      
  xpostick = xpos(noverview)
  ypostick = ypos(noverview)

  if ( ( MOD(channel,10) == 0) .or. ( channel == 1) .or. ( channel == (hsris_chan_num/2)+1 ) ) THEN 
     call sym_tick( xpostick, ypostick, channel, tickcolred)
  else 
     call sym_subtick( xpostick, ypostick, tickcolred )
  end if 
  if ( channel < (hsris_chan_num/2)+1 ) xpostick = xpos(noverview)+(symsize*2.5)   ! "*2.5" is fix for Magics using #*** (octal) for 1 symbol
  if ( ( channel == 1) .or. ( channel == (hsris_chan_num/2)+1 ) ) call chan_tick( xpostick, ypostick )  
  ! set up band guide 
  band_text =     '|          '
  band_colour='BLACK'
  if ( TRIM(mode) == 'airs' ) then
    SELECT CASE(channel)
    CASE(  1) 
      band_text = '           '
    CASE(  2)               
      band_text = '           '
    CASE( 29)                 
      band_text = '(15.0#265m)'
    CASE( 75)               
      band_text = 'Longwave   '
    CASE( 76)               
      band_text = 'band       '
    CASE( 99)                 
      band_text = '(14.0#265m)'
    CASE(133)                 
      band_text = '(12.2#265m)'
    CASE(141)               
      band_text = '  #043141--'
    CASE(142)               
      band_text = '^          '
    CASE(155)                 
      band_text = 'Ozone      '
    CASE(156)                 
      band_text = 'band       '
    CASE(162)                 
      band_text = ' (9.4#265m)'
    CASE(163)                 
      band_text = '           '
    CASE(164)                 
      band_text = '           '
    CASE(168)                 
      band_text = 'Ozone      '
    CASE(169)                 
      band_text = 'band       '
    CASE(177)                 
      band_text = '  #043177--'
    CASE(178)                 
      band_text = '^          '
    CASE(181)                 
      band_text = ' (8.0#265m)'
    CASE(205)                 
      band_text = 'W.V.       '
    CASE(206)                 
      band_text = 'band       '
    CASE(222)                 
      band_text = ' (6.5#265m)'
    CASE(234)                 
      band_text = '  #043234--'
    CASE(235)                 
      band_text = '^          '
    CASE(245)                 
      band_text = '4.5 #265m  '
    CASE(246)                 
      band_text = 'band       '
    CASE(259)                 
      band_text = '  #043259--'
    CASE(260)                 
      band_text = '^          '
    CASE(263)                 
      band_text = '(4.43#265m)'
    CASE(295)                 
      band_text = 'Shortwave  '
    CASE(296)                 
      band_text = 'band       '
    CASE(306)                 
      band_text = '(4.00#265m)'
    CASE(324)                 
      band_text = '  #043324--'
    END SELECT
    band_colour='MUSTARD'  ! f  irst colour, change for later channel numbers below
    if ( channel > 141) band_colour = 'TURQUOISE'
    if ( channel > 177) band_colour = 'SKY'
    if ( channel > 234) band_colour = 'ROSE'
    if ( channel > 259) band_colour = 'LAVENDER' 
  else if ( TRIM(mode) == 'iasi' ) then
    SELECT CASE(channel)
    CASE(  1) 
      band_text = '           '
    CASE(  2)               
      band_text = '           '
    CASE( 18)                 
      band_text = '(15.0#265m)'
    CASE( 83)               
      band_text = 'CO2        '
    CASE( 84)               
      band_text = 'absorption '
    CASE( 85)               
      band_text = 'band       '
    CASE( 102)                 
      band_text = '(14.0#265m)'
    CASE( 163)                 
      band_text = '(13.3#265m)'      
    CASE( 168)                 
      band_text = '  #043168--'     
    CASE(169)               
      band_text = '^          '      
    CASE(179)               
      band_text = 'Atmospheric'
    CASE(180)               
      band_text = 'window     '
    CASE( 184)                 
      band_text = '(11.0#265m)'           
    CASE(190)                 
      band_text = '  #043190--'
    CASE(191)               
      band_text = '^          '      
    CASE(198)               
      band_text = 'Ozone      '
    CASE(199)               
      band_text = 'absorption '      
    CASE(200)               
      band_text = 'band       '
    CASE(206)                 
      band_text = '  #043206--'
    CASE(207)               
      band_text = '^          '      
    CASE(209)               
      band_text = 'Atmospheric'
    CASE(210)               
      band_text = 'window'
    CASE(212)                 
      band_text = '  #043212--'
    CASE(218)               
      band_text = '^          '      
    CASE( 258)                 
      band_text = '(7.0#265m) '    
    CASE(266)               
      band_text = 'WV         '
    CASE(267)               
      band_text = 'absorption '
    CASE(268)               
      band_text = 'band       '     
    CASE(316)                 
      band_text = '  #043316--' 
    CASE(339)               
      band_text = '^          '         
    CASE(340)               
      band_text = 'CO band    '
    CASE(342)                 
      band_text = '  #043342--'
    CASE(343)               
      band_text = '^          '         
    CASE(350)               
      band_text = 'N2O / CO2  '
    CASE(351)               
      band_text = 'band       '      
    CASE(358)                 
      band_text = '  #043358--'
    CASE(359)               
      band_text = '^          '         
    CASE(362)               
      band_text = 'Atmospheric'
    CASE(363)               
      band_text = 'window     '      
    CASE(366)                 
      band_text = '  #043366--'      
    END SELECT    
    if ( channel >=1    .and. channel <= 168)  band_colour = 'MUSTARD'
    if ( channel > 168  .and. channel <= 190 ) band_colour = 'TURQUOISE'
    if ( channel > 190  .and. channel <= 206 ) band_colour = 'SKY'
    if ( channel > 206  .and. channel <= 212 ) band_colour = 'ROSE'
    if ( channel >= 218 .and. channel <= 316 ) band_colour = 'LAVENDER'
    if ( channel >= 339 .and. channel <= 342 ) band_colour = 'GREEN'
    if ( channel > 342  .and. channel <= 358 ) band_colour = 'MUSTARD'
    if ( channel >= 359 .and. channel <= 366 ) band_colour = 'TURQUOISE'

  end if
    
  call band_tick( xpostick, ypostick, band_text, band_colour )
!------------------------------------------------------------------------------
! Plot fields    
!------------------------------------------------------------------------------

    CALL panel_plot(MODE, xpos(noverview), ypostick, ndates,cstart,cend       ,&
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
                      ncurves,zvalue,cdata,cdate,ccolor,cstyle              ,&
                      cylab,cy2lab,clegend,chan_title,red_chan)
!-------------------------------------------------------------------------------
! This subroutine plots one panel on a subpage using magics suibroutine
!-------------------------------------------------------------------------------

  IMPLICIT NONE

  INTEGER, INTENT(IN) :: ndates,ncurves
  REAL,    INTENT(INOUT) :: zvalue(ndates,ncurves)
  REAL,    INTENT(IN) :: xpos,ypos
  REAL,    INTENT(INOUT) :: ymin,ymax,tick

  CHARACTER(LEN=*),INTENT(IN):: MODE,clegend(ncurves)
  CHARACTER(LEN=*),INTENT(IN):: ccolor(ncurves),cstyle(ncurves)
  CHARACTER(LEN=*),INTENT(IN):: cylab,cy2lab
  CHARACTER(LEN=*),INTENT(IN):: cstart,cend,cdate(ndates),cdata
  CHARACTER(LEN=*),INTENT(IN):: chan_title,red_chan
!for symbol plotting 
  LOGICAL :: high(ndates), low(ndates), sd_out(ndates), missing(ndates), & 
               mask(ndates)
  
  REAL :: zmax, zmin, z_normdep(ndates), z_stdev(ndates), & 
            mean_sd, sd_limit, last_sd      

  CHARACTER(LEN=19)    :: czz2(2)
  INTEGER              :: i,space, ii

!  REAL :: zz1(2)
  REAL, PARAMETER :: invert = -1.0

!---------------------------
! Beginning of Routine
!---------------------------

!PRINT*,'In subroutine panel_plot'

!   PRINT *,clegend(1:ncurves)
!   PRINT *,ccolor(1:ncurves)
!   PRINT *,cstyle(1:ncurves)
!   PRINT*, 'xpos=',xpos, '    ypos=',ypos
   !less print *, '         fg dep Z1=', zvalue(:,1)
   !less print *, 'norm cor fg dep Z2=', zvalue(:,2)
   !less print *, '  SD cor fg dep Z3=', zvalue(:,3)
   !less print *, '     cor fg dep Z4=', zvalue(:,4)

    ! set up 
    high  = .false.
    low   = .false.
    sd_out = .false.
    missing = .false.
    z_normdep = zvalue(:,2) 
    z_stdev = zvalue(:,3) 
    WHERE ( z_normdep == default ) missing = .true.  
    mask=.true.
    WHERE (z_normdep == default) mask=.false.
    zmax = maxval(z_normdep,MASK=mask)
    zmin = minval(z_normdep,MASK=mask)
    WHERE (z_stdev == default) mask=.false.
    mean_sd = sum(z_stdev,MASK=mask) / count(mask)
    sd_limit = mean_sd * 2.0
    last_sd = mean_sd   ! starting value 
    DO ii=1,ndates
      !check if hot or cold 
      if ( z_normdep(ii) > 0.85) then 
        high(ii) = .true. 
      else 
        if ( z_normdep(ii) < -0.85) then 
          low(ii) = .true. 
        end if 
      end if
      ! check if std high
      if ( z_stdev(ii) > sd_limit) then 
        sd_out(ii) = .true. 
      else 
        if (( z_stdev(ii) > (1.2 * mean_sd) ) .and. ( ii > 1 ) ) then 
          sd_out(ii) = .true.
        else 
          mean_sd = (0.8 * mean_sd) + (0.2 * z_stdev(ii))  
        end if
      end if             
    END DO       
    !less print *, 'hi=', high
    !less print *, 'lo=', low
    !less print *, 'sd=', sd_out
    CALL sym_line( xpos, ypos, ndates, z_normdep, high, low, missing, sd_out, red_chan )

!    PRINT *,'panel_plot : time range : ',cstart,cend
    PRINT '(A,2F8.4)','Min/max of data : ',zmin,zmax
                               
! x-axis details
!---------------


!  CALL PSETR('AXIS_TICK_INTERVAL',1.0)
!  CALL PSETC('TEXT_QUALITY','HIGH')
!  CALL PSETC('TEXT_COLOUR','BLACK')
!  CALL PSETC('LEGEND','ON')


! print text on data selection
!------------------------------

! Zero line
!-----------
  czz2(1) = cstart
  czz2(2) = cend

! Curves
!-------

  DO i=1,1 ! WAS  ncurves


  IF (      (TRIM(MODE) == 'geos')  & 
         .OR. (TRIM(MODE) == 'noaa')  &
         .OR. (TRIM(MODE) == 'dmsp')  &
	 .OR. (TRIM(MODE) == 'ears')  &
         .OR. (TRIM(MODE) == 'airs')    )   THEN
      CALL PSETC('GRAPH_MISSING_DATA_MODE','IGNORE')  ! set missing data to white 
                                                      !   space in radiance departures
                                                      !    geos only
    ELSE
      CALL PSETC('GRAPH_MISSING_DATA_MODE','DROP')
      CALL PSETI('GRAPH_MISSING_DATA_THICKNESS',1)
      CALL PSETC('GRAPH_MISSING_DATA_STYLE',cstyle(i))
      CALL PSETC('GRAPH_MISSING_DATA_COLOUR',ccolor(i))
    ENDIF

  ENDDO


  RETURN
  END SUBROUTINE panel_plot

SUBROUTINE sym_tick( xpos, ypos, value, redcolour )
!     plot marker for a line 
!     -----------------------
  IMPLICIT NONE
      REAL, INTENT(IN) :: xpos, ypos
      INTEGER, INTENT(IN) :: value
      LOGICAL, INTENT(IN) :: redcolour
!      REAL, PARAMETER :: symsize = 0.11 
      REAL :: xpos_tick
      INTEGER, PARAMETER :: IMAR = 0 
     
      !plot marker first
      xpos_tick = xpos - (symsize * 0.2)  !leave larger gap to edge of line of boxes than subtick 
      CALL PSETC('SYMBOL_TABLE_MODE','OFF')
      CALL PSETC('SYMBOL_TYPE','MARKER')
      CALL PSETR('SYMBOL_HEIGHT',symsize*0.6)
      CALL PSET1R('SYMBOL_INPUT_Y_POSITION',ypos, 1)
      CALL PSET1I('SYMBOL_INPUT_MARKER_LIST',IMAR, 1)
      if ( redcolour ) then 
        CALL PSETC('SYMBOL_COLOUR','RED')
      else
        CALL PSETC('SYMBOL_COLOUR','BLACK')
      endif
      CALL PSET1R('SYMBOL_INPUT_X_POSITION',xpos_tick , 1)
      CALL PSYMB
      ! now plot number
      xpos_tick = xpos - ( 3.3 * symsize )
      CALL PSETC('SYMBOL_TYPE','NUMBER')
      CALL PSETR('SYMBOL_HEIGHT',symsize*2.)
      CALL PSET1R('SYMBOL_INPUT_NUMBER_LIST',REAL(value),1)
      CALL PSET1R('SYMBOL_INPUT_X_POSITION',xpos_tick,1)
      CALL PSET1R('SYMBOL_INPUT_Y_POSITION',ypos,1)
      CALL PSETC('SYMBOL_COLOUR','KELLY_GREEN')
      CALL PSYMB
      !less print *, 'tick value=', value     
    RETURN
  END SUBROUTINE sym_tick

SUBROUTINE chan_tick( xpos, ypos )
!     plot marker for a line 
!     -----------------------
  IMPLICIT NONE
      REAL, INTENT(IN) :: xpos, ypos
!      REAL, PARAMETER :: symsize = 0.11 
      REAL :: xpos_tick
      INTEGER, PARAMETER :: IMAR = 0 
      CHARACTER (LEN=12) :: Label(1)
      DATA Label /'Subset #043'/ ! was /'Channel '/

      !plot text
      xpos_tick = xpos - ( (8.0 + 3.3) * symsize )
      CALL PSETC('SYMBOL_TYPE','TEXT')
      CALL PSETR('SYMBOL_HEIGHT',symsize*2.)
      CALL PSET1C ('SYMBOL_INPUT_TEXT_LIST', label(1), 1)
      CALL PSET1R('SYMBOL_INPUT_X_POSITION',xpos_tick,1)
      CALL PSET1R('SYMBOL_INPUT_Y_POSITION',ypos,1)
      CALL PSETC('SYMBOL_COLOUR','KELLY_GREEN')
      CALL PSYMB
    RETURN
  END SUBROUTINE chan_tick

SUBROUTINE band_tick( xpos, ypos, band_text, band_colour )
!     plot coloured text for wavelength band 
!     ------------------------------------- 
  IMPLICIT NONE
      REAL, INTENT(IN) :: xpos, ypos
      CHARACTER (LEN=11), INTENT(IN) :: band_text
      CHARACTER (LEN=16), INTENT(IN) :: band_colour
      CHARACTER (LEN=12) :: Label(1)
      REAL :: xpos_tick

      !plot text
      label(1) = band_text
      xpos_tick = xpos - ( (8.0 + 3.3) * symsize )
      CALL PSETC('SYMBOL_TYPE','TEXT')
      CALL PSETR('SYMBOL_HEIGHT',symsize*1.5)
      CALL PSET1C ('SYMBOL_INPUT_TEXT_LIST', label(1), 1)
      CALL PSET1R('SYMBOL_INPUT_X_POSITION',xpos_tick,1)
      CALL PSET1R('SYMBOL_INPUT_Y_POSITION',ypos,1)
      CALL PSETC('SYMBOL_COLOUR',band_colour)
      CALL PSYMB
    RETURN
  END SUBROUTINE band_tick

  SUBROUTINE sym_subtick( xpos, ypos, redcolour )
!     plot sub-marker for a line 
!     --------------------------
  IMPLICIT NONE
      REAL, INTENT(IN) :: xpos, ypos
      LOGICAL, INTENT(IN) :: redcolour
!      REAL, PARAMETER :: symsize = 0.11,  &
      REAL, PARAMETER :: minimumsize = 0.05
      REAL :: xpos_tick
      INTEGER, PARAMETER :: IMAR = 1 
     
      !plot small marker 
      xpos_tick = xpos   ! leave gap to edge of line of boxes, was + (symsize * 0.3)
      CALL PSETC('SYMBOL_TABLE_MODE','OFF')
      CALL PSETC('SYMBOL_TYPE','MARKER')
      CALL PSETR('SYMBOL_HEIGHT',minimumsize)
      CALL PSET1R('SYMBOL_INPUT_Y_POSITION',ypos, 1)
      CALL PSET1I('SYMBOL_INPUT_MARKER_LIST',IMAR, 1)
      if ( redcolour ) then 
        CALL PSETC('SYMBOL_COLOUR','RED')
      else
        CALL PSETC('SYMBOL_COLOUR','BLACK')
      endif
      CALL PSET1R('SYMBOL_INPUT_X_POSITION',xpos_tick , 1)
      CALL PSYMB
  
    RETURN
  END SUBROUTINE sym_subtick

  SUBROUTINE sym_line( xpos, ypos, sym_line_num, value, high, low, missing, other, redplot )
!
!     PLOT THE MARKER SYMBOLS
!     -----------------------

  IMPLICIT NONE

      INTEGER, INTENT(IN) :: sym_line_num 
      REAL, INTENT(IN) :: xpos, ypos, value(sym_line_num)
      LOGICAL, INTENT(IN) :: high(sym_line_num),    low(sym_line_num), & 
                             missing(sym_line_num), other(sym_line_num)
      CHARACTER(LEN=*), INTENT(IN) ::  redplot 

!      REAL, PARAMETER :: symsize = 0.11       
      REAL :: XX(sym_line_num),YY(sym_line_num), & 
              valueR, & 
              valueG, & 
              valueB
      INTEGER :: IMAR(1), missMAR(1)
      CHARACTER (LEN=19) :: symcolours(sym_line_num)
      CHARACTER (LEN=4) :: red, green, blue
      LOGICAL :: active
 
      INTEGER :: jj, kk 
      DATA IMAR/18/, missMAR/4/
                                             
      CALL PSETC('SYMBOL_POSITION_MODE','PAPER')
      CALL PSETC('SYMBOL_QUALITY','MEDIUM')
      CALL PSETC('SYMBOL_TABLE_MODE','OFF')
      CALL PSETC('SYMBOL_TYPE','MARKER')
      !less print *, 'sym_line:', xpos, ypos, sym_line_num
      !only colour if active 
      IF (TRIM(redplot) == 'Y' .OR. TRIM(redplot) == 'y') THEN
        active = .true.
      ELSE
        active = .false.
      END IF      
      DO jj=1,sym_line_num
         yy(jj) = ypos
         xx(jj) = xpos + (jj * symsize * 1.2)
         CALL PSET1R('SYMBOL_INPUT_X_POSITION',xx(jj), 1)
         CALL PSET1R('SYMBOL_INPUT_Y_POSITION',YY(jj), 1)
         missdata: if ( missing(jj) ) then 
           CALL PSETR('SYMBOL_HEIGHT',symsize*0.85)
           CALL PSET1I('SYMBOL_INPUT_MARKER_LIST',missMAR(1), 1)
           CALL PSETC('SYMBOL_COLOUR','GREY')
           CALL PSYMB
         else 
           CALL PSETR('SYMBOL_HEIGHT',symsize)
           valueR = value(jj)                       
           valueR = abs(value(jj))         ! just want absolute value to set colour
           if (valueR > 1.0) valueR = 1.0  ! limit to required RGB setting range 
           valueG = valueR
           valueB = valueR
           if ( high(jj) .and. active ) then            ! red tint - reduce green & blue, rescale red 
             valueR = (2.0 * valueR) - 1   ! =0.70 @ 0.85, =1.0 @ 1.0 
             valueG = 3.0 * (1.0 - valueG) ! =0.45 @ 0.85, =0.0 @ 1.0
             valueB = 3.0 * (1.0 - valueB)
           else  
             if ( low(jj) .and. active ) then           ! blue tint - as for red but use blue  
               valueR = 3.0 * (1.0 - valueR) ! =0.45 @ 0.85, =0.0 @ 1.0
               valueG = 3.0 * (1.0 - valueG)
               valueB = (2.0 * valueB) - 1   ! =0.70 @ 0.85, =1.0 @ 1.0 
             else                       !invert to give grey="good" black = "bad"
               valueR = (1.0 - valueR)
               valueG = (1.0 - valueG)
               valueB = (1.0 - valueB)
             end if 
           end if 
           write(  red,'(F4.2)') valueR
           write(green,'(F4.2)') valueG
           write( blue,'(F4.2)') valueB
           if ( other(jj) .and. active ) then 
             symcolours(jj) = 'GOLD'
           else    
             symcolours(jj) = 'RGB('//red//','//green//','//blue//')'
           end if
           ! print *, value(jj), symcolours(jj)
           CALL PSET1I('SYMBOL_INPUT_MARKER_LIST',IMAR(1), 1)
           CALL PSETC('SYMBOL_COLOUR',symcolours(jj))
           CALL PSYMB
         end if missdata 
      END DO

    RETURN
  END SUBROUTINE sym_line 

SUBROUTINE symb_scale    

!     Plot a key line 
!
 IMPLICIT NONE
  INTEGER, PARAMETER :: sym_line_num = 30,  & ! keep this even   
                        half_sl_num = 15      
  REAL :: lineX, lineY, magnitude(sym_line_num), key_x(10), key_y(10), xmargin
  INTEGER :: ii, jj, kk
  LOGICAL :: hot(sym_line_num), cold(sym_line_num), jumpSD(sym_line_num), & 
             missing(sym_line_num) 
  REAL, PARAMETER :: ymargin = 0.0, & 
                     xmargin0 = 1.75, &  ! added to later, was 4.75 + xoffy
                     widthX = 10.0, & 
                     widthY = 1.5
  LOGICAL, PARAMETER :: red = .true., & 
                        black = .false.                        
  CHARACTER (LEN=35) ::  key_text(10)
  CHARACTER (LEN= 4) ::  red_chan
!  DATA key_text / '-1.0', '+1.0', '\CLGOLD\bad\CLBLACK\ std d.',  '\CLGREY\x\CLBLACK\=missing', &
 !                'if active ', 'if blacklist',  '0', 'Normalised Departure', ' ', '\UL1\Key\ULR\' /
  DATA key_text / '-1.0', '+1.0', 'bad std d.',  'x=missing', &
                 'if active ', 'if blacklist',  '0', 'Normalised Departure', ' ', 'Key' /
  DATA key_x    /  2.55,    6.45,         5.3,           7.5, &      !3.7 for "missing lines it with grey "x" 
                          1.6,            1.5,4.475,                   4.45, 6.5,            4.45 /                
  DATA key_y    /  0.7,      0.7,         0.2,          0.45, & 
                        0.325,          0.575,  0.7,                  0.925, 0.7,            1.25 /                
    key_text(10) = "\\UL1\\Key\\ULR\\"
    xmargin = xmargin0 + xoffy + (ndates * 0.0508)  ! x offset moves to centre between columns of plots  
    CALL PNEW('SUBPAGE')
    CALL PSETC('SUBPAGE_FRAME','OFF')
    CALL PSETR('SUBPAGE_X_LENGTH',widthX)
    CALL PSETR('SUBPAGE_Y_LENGTH',widthY)
    CALL PSETR('SUBPAGE_X_POSITION',xmargin)
    CALL PSETR('SUBPAGE_Y_POSITION',ymargin)

    hot = .false.
    cold = .false.
    jumpSD = .false. 
    missing = .false.
    !make up some -ve data - increasing along array
    DO ii = 1, 3              ! cold - to be blue 
      magnitude(ii) = REAL(half_sl_num-ii+1) / REAL(half_sl_num)
      !less print *, magnitude(ii)
      cold(ii) = .true.      ! these 3 will be over 0.85 
    END DO     
    DO ii = 4, half_sl_num    ! grey scale down to zero now 
      magnitude(ii) = REAL(half_sl_num-ii) / REAL(half_sl_num)
      !less print *, magnitude(ii)
    END DO     
    !now some +ve data - decreasing 
    DO ii = half_sl_num, sym_line_num
      magnitude(ii) = REAL(ii-half_sl_num) / REAL(half_sl_num)
!      print *, magnitude(ii)
      if ( magnitude(ii) > 0.85) then 
        hot(ii) = .true. 
      end if 
    END DO     
    !make up some flagged data
    jumpSD(20) = .true.
    jumpSD(21) = .true.
    missing(10) = .true.
    
    lineX = 2.5
    do jj=0,1
      do ii=1,2 
        lineY = ( REAL(ii) * (0.13 + 0.02) ) + 0.2 
        if ( ii == 1) then
          red_chan = 'Y'
          CALL sym_subtick(lineX, lineY, red)
          CALL sym_line(lineX, lineY, sym_line_num, magnitude, hot, cold, missing, jumpSD, red_chan )
        else
          red_chan = 'N'
          CALL sym_subtick(lineX, lineY, black)
          CALL sym_line(lineX, lineY, sym_line_num, magnitude, hot, cold, missing, jumpSD, red_chan )
        end if
      end do
    end do 
!
!     PLOT THE TEXT
!     -------------
    CALL PSETR('SYMBOL_HEIGHT', (symsize * 1.75) )
    CALL PSET1R ('SYMBOL_INPUT_X_POSITION',key_x,10) 
    CALL PSET1R ('SYMBOL_INPUT_Y_POSITION',key_y,10) 
    CALL PSETC ('SYMBOL_TYPE','TEXT') 
    CALL PSET1C ('SYMBOL_INPUT_TEXT_LIST', key_text, 10) 
    CALL PSETC('SYMBOL_COLOUR','BLACK')
    CALL PSYMB
  END SUBROUTINE symb_scale 


END PROGRAM sat_summary_plot



