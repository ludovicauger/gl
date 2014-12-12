  PROGRAM PLOT_METOPS

!--------------------------------------------------------------------------
! plot mean deviations and number of obs for one channel over land and sea

! WARNING : for IR currently oberlay of bias corrected curve switched off
!--------------------------------------------------------------------------

  IMPLICIT NONE

  INTEGER, EXTERNAL :: IYMD2CD

  INTEGER, PARAMETER :: max_chan = 15
  INTEGER, PARAMETER :: max_data = 5000 
  INTEGER, PARAMETER :: max_band = 6

! steering input
  INTEGER  :: ibsel, ichan, istart, iend, ihourly
  CHARACTER(LEN=4)  :: yid
  CHARACTER(LEN=11) :: lpap
! input from history file
  INTEGER  :: iyear,imonth,iday,itime,idate    ,&
              irtype,isat,ib,nband(max_band),ntotbad,nchan
  INTEGER, DIMENSION(max_data,max_chan) :: nobs,   & ! total number of obs
                                           nused  ,& ! # used obs
                                           nact   ,& ! # active obs
                                           nvarrej,& ! # VarQC rejected obs
                                           nthin  ,& ! # thinned obs
                                           nfgrej ,& ! # FG rejected obs
                                           nrdb   ,& ! # RDB rejected obs
                                           nblack ,& ! # blacklisted obs
                                           nmiss     ! # missing/bad data
! means for all data points
  REAL,    DIMENSION(max_data,max_chan) :: rad, csdv, crad, obs
  INTEGER   :: ils
! means for data points over land/sea
  INTEGER, DIMENSION(max_data,max_chan,2) :: nobs_ls ! # obs over land/sea
  REAL,    DIMENSION(max_data,max_chan,2) :: rad_ls, csdv_ls, crad_ls, obs_ls

! variables, arrays for plotting
  CHARACTER(LEN=20):: cylab(2)
  CHARACTER(LEN=25):: ychan(max_chan)
  CHARACTER(LEN=10):: csat
! REAL             :: INDCH(max_chan) = (/1,0/)    ! which channels shall be plotted ?!
  INTEGER, PARAMETER :: nplotx = 1        ! Number of plots in the x direction
  INTEGER, PARAMETER :: nploty = 4        ! Number of plots in the y direction
  REAL             :: yrange(2,nploty,2)    ! range of data on y-axis

  REAL, PARAMETER :: xoffy = 2.8          ! Offset of each plot
  REAL, PARAMETER :: yoffx = 0.7
  REAL            :: base, px, py, yleg, psubx, psuby, ymax, ymin, tick
  REAL    :: xpos(100), ypos(100)
  INTEGER :: mi(12) = (/31,28,31,30,31,30,31,31,30,31,30,31/)
  CHARACTER(LEN=19) :: cstart,cend,cdate(max_data)

  INTEGER, DIMENSION(max_data) :: indx
  REAL,    DIMENSION(max_data) :: z1, z2, z3, z4, temp

  CHARACTER(LEN=80) :: main_title,ctext,cexpl1,cexpl2,cexpl3
  CHARACTER(LEN=8)  :: ypageid
  CHARACTER(LEN=10) :: ctem
  CHARACTER(LEN=15) :: clegend(4)
  INTEGER           :: ncurves(4),icol
  LOGICAL           :: lmean, landsea

! other variables
  INTEGER :: i, j, k, ky
  INTEGER :: jj, ndays
  INTEGER :: nplot, ierr
  INTEGER :: KCHAN, irange

  DATA yrange /8.  , 8.       ,&                  ! range rad-bias     -- all data
              20000,20000     ,&                  ! number of obs
               1000, 5000     ,&                  ! n rejected etc
                 10,   40     ,&                  ! percent rejected etc
               8.  , 8.       ,&                  ! range rad-bias     -- lat band
              10000,10000     ,&                  ! number of obs
                500, 2500     ,&                  ! n rejected etc
                 10,   40     /                   ! percent rejected etc
  DATA cylab /'LAND :  RAD_DEP  [K]','SEA  :  RAD_DEP  [K]'/

! Beginning of program
!------------------------------------------------------------------------------
! read history file
!------------------------------------------------------------------------------
  call get_environment_variable ('EXPVER',yid)

  DO i=1, max_data
    indx(i) = i
  ENDDO

!------------------------------------------------------------------------------
! read input / steering parameters
!------------------------------------------------------------------------------
  READ(5,*) yid
  READ(5,*) istart
  READ(5,*) iend
! READ(5,'(L1)') lmean
! READ(5,'(A11)') lpap
  READ(5,*) ibsel
  READ(5,*) ichan
! READ(5,*) kchan
! READ(5,*) ihourly
! READ(5,'(a)') ctext

  lmean=.false.
  LPAP='A4'
  kchan=2
  ihourly=1
  landsea=.true.

  ypageid='Exp='//yid

  write (ctem,'(i10)') istart
  cstart=ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'
  write (ctem,'(i10)') iend
  cend  =ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'

  WRITE(6,*) 'Plot deviations and number of obs for : LAND & SEA'
  WRITE(6,*) 'Experiment: ',yid,' plot parameters: ',lmean,lpap
  WRITE(6,*) 'Data range = ',istart,iend,'  latitude band = ',ibsel 
  WRITE(6,*) 'MAGICS format : ',cstart,'  ',cend
  WRITE(6,*) 'channel, number of channels :',ichan,kchan

!------------------------------------------------------------------------------
! read history file
!------------------------------------------------------------------------------

  i = 1
read_hist_loop:&
  DO
    DO jj=1, 6
      READ(10,*,END=9999) iyear,imonth,iday,itime, &
                          irtype,isat,ib,nband(ib),ntotbad,nchan
! take care of breaking date between total only and total+land/sea stats
      idate=iyear*1000000+imonth*10000+iday*100+itime
      landsea=.true.
      IF ( idate <= 2000121115 ) landsea=.false.

! read data lines for this latitude band
      IF (ib == ibsel ) THEN
        idate=iyear*1000000+imonth*10000+iday*100+itime
!       PRINT *, 'Band : ', ib, ' Selected : ', idate
        IF (nband(ib) /= -9999 ) THEN    ! read the data lines
           DO k=1,nchan
              READ(10,*) nobs(i,k),nused(i,k),nact(i,k),nvarrej(i,k),  &
                         nthin(i,k),nfgrej(i,k),nrdb(i,k),nblack(i,k),nmiss(i,k)
!             PRINT *, nobs(i,k),nused(i,k),nact(i,k),nvarrej(i,k),  &
!                      nthin(i,k),nfgrej(i,k),nrdb(i,k),nblack(i,k),nmiss(i,k)
           ENDDO
           READ(10,*) obs(i,1:kchan)      ! mean TB
           READ(10,*) rad(i,1:kchan)      ! uncorrected dep
           READ(10,*) crad(i,1:kchan)     ! corrected   dep
           READ(10,*) csdv(i,1:kchan)     ! stdv of corrected dep
           IF (landsea) THEN
             DO ils=1,2
               READ(10,*) nobs_ls(i,1:kchan,ils)     ! number of obs
               READ(10,*) obs_ls(i,1:kchan,ils)      ! mean TB  / land or sea
               READ(10,*) rad_ls(i,1:kchan,ils)      ! uncorrected dep
               READ(10,*) crad_ls(i,1:kchan,ils)     ! corrected   dep
               READ(10,*) csdv_ls(i,1:kchan,ils)     ! stdv of corrected dep
             ENDDO
           ENDIF
        ENDIF
        IF(nband(ib) == 0 .or. nband(ib) == -9999 ) THEN    ! no data 
           nobs(i,1:kchan) = 0 
           nused(i,1:kchan) = 0 
           nact(i,1:kchan) = 0 
           nvarrej(i,1:kchan) = 0 
           nthin(i,1:kchan) = 0
           nfgrej(i,1:kchan) = 0
           nrdb(i,1:kchan) = 0
           nblack(i,1:kchan) = 0
           nmiss(i,1:kchan) = 0
           obs(i,1:kchan) = 0.
           rad(i,1:kchan) = 0.
           crad(i,1:kchan)= 0.
           csdv(i,1:kchan)= 0.
           nobs_ls(i,1:kchan,:)=0.
           obs_ls(i,1:kchan,:)=0.
           rad_ls(i,1:kchan,:)=0.
           crad_ls(i,1:kchan,:)=0.
           csdv_ls(i,1:kchan,:)=0.
        ENDIF
        write (ctem,'(i10)') idate
        cdate(i)=ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'

!       WRITE(6,1000)i,cdate(i),idate,isat,ib,nobs(i,ichan), &
!                      obs(i,ichan),rad(i,ichan),crad(i,ichan),csdv(i,ichan)
1000    FORMAT('select :',i5,1x,a20,3x,i10,2x,2i4,i8,4x,4f7.2)
! skip data lines for other latitude bands
      ELSE
        IF (nband(ib) /= -9999 ) THEN    ! read the data lines
           DO k=1,nchan
              READ(10,*) 
           ENDDO
           READ(10,*)
           READ(10,*)
           READ(10,*)
           READ(10,*)
           IF (landsea) THEN
              DO ils=1,2
                READ(10,*)
                READ(10,*)
                READ(10,*)
                READ(10,*)
                READ(10,*)
              ENDDO
           ENDIF
        ENDIF
      ENDIF
    ENDDO

    IF (idate < 5000000) idate = idate + 19000000   ! CATER FOR OLD DATES
    IF (idate < istart) CYCLE read_hist_loop
    IF (idate > iend) EXIT read_hist_loop

    i = i + 1
    IF (i > max_data) STOP 'too many items in timeseries, increase max_data !'

  ENDDO read_hist_loop
  9999 CONTINUE

  ndays = i - 1
  PRINT *,'Number of data to plot :',ndays

!------------------------------------------------------------------------------
! INITIALIZE PLOTTING
!------------------------------------------------------------------------------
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
  CALL POPEN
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
  CALL PSETC('PAGE_ID_LINE_USER_TEXT',ypageid)
  CALL PSETR('PAGE_ID_LINE_HEIGHT',0.25)
  CALL PSETC('SUBPAGE_MAP_PROJECTION','NONE')


! Now set the subpage size

  yleg = 6.0                              ! y - length of legend at top of page
  psubx = (px/REAL(nplotx)) 
  psuby = ((py-yleg)/REAL(nploty))

! Now calculate the page positions for each plot in arrays xpos,ypos
! Top -> Bottom, Top -> Bottom etc

  nplot = 0
  DO i=1, nplotx
    DO j=1, nploty
      nplot = nplot + 1
!     xpos(nplot) =  px*(REAL(i-1)/REAL(nplotx))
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
  CALL PSETC('TEXT_QUALITY','HIGH')

! select channel to plot
  k =ichan        ! plot WV or IR radiances

  IF (isat < 200) THEN
    ky=ichan
    IF (isat == 52) csat='METEOSAT-5'
    IF (isat == 54) csat='METEOSAT-7'
    ychan(1)=csat//' : WV channel'
    ychan(2)=csat//' : IR channel'
    crad_ls (:,2,:) = rad_ls(:,2,:)
  ENDIF

  PRINT *,'channel ',ichan,k,ky,ychan(ichan)

    SELECT CASE(ibsel)
    CASE(1)
      main_title = '(90S-60S)  OBS - FG  RAD_DEP : '//ychan(ichan)
    CASE(2)
      main_title = '(60S-30S)  OBS - FG  RAD_DEP : '//ychan(ichan)
    CASE(3)
      main_title = '(30N-30S)  OBS - FG  RAD_DEP : '//ychan(ichan)
    CASE(4)
      main_title = '(30N-60N)  OBS - FG  RAD_DEP : '//ychan(ichan)
    CASE(5)
      main_title = '(60N-90N)  OBS - FG  RAD_DEP : '//ychan(ichan)
    CASE(6)
      main_title = 'OBS - FG  Radiance Departure  '//ychan(ichan)
    END SELECT

    cexpl1='Passive monitoring of hourly data  for  '//ypageid
    cexpl2='Deviations and number of data over land (top 2 panels) ' &
           //'and sea (bottom 2 panels)'

!------------------------------------------------------------------------------
! Do the plotting 
!------------------------------------------------------------------------------

  nplot = 0

! plot_rad:&
!   DO k=1, max_chan
!     IF(INDCH(k).eq.1)then

! Plot radiances 
!------------------------------------------------------------------------------

       PRINT *,'Plot radiance departures : land'
       nplot = nplot + 1
       ils=1
       irange=1
       IF (ibsel /= 6) irange=2
       ymax = yrange(ky,1,irange)
       ymin = -ymax
       print *,'ymax=',ymax
       icol=1

       CALL PSETR('PAGE_X_LENGTH',psubx)
       CALL PSETR('PAGE_Y_LENGTH',psuby+yleg)
       CALL PSETR('PAGE_X_POSITION',xpos(nplot))
       CALL PSETR('PAGE_Y_POSITION',ypos(nplot))

       CALL PSETC('TEXT_COLOUR','BLACK')
       CALL PSETR('TEXT_REFERENCE_CHARACTER_HEIGHT',1.0)
       CALL PSETR('TEXT_LINE_SPACE_RATIO',2.0)
       CALL PSETI('TEXT_LINE_COUNT',3)

       CALL PSETR('TEXT_LINE_HEIGHT_RATIO_1',0.7)
       CALL PSETC('TEXT_LINE_1',main_title)
       CALL PSETR('TEXT_LINE_HEIGHT_RATIO_2',0.5)
       CALL PSETC('TEXT_LINE_2',cexpl1)
       CALL PSETR('TEXT_LINE_HEIGHT_RATIO_3',0.45)
       CALL PSETC('TEXT_LINE_3',cexpl2)
       CALL PTEXT

       DO jj=1, ndays
         j = indx(jj)
         z1(jj) = RAD_ls(j,k,ils)
         z2(jj) = CRAD_ls(j,k,ils)
         z3(jj) = CRAD_ls(j,k,ils) + CSDV_ls(j,k,ils)
         z4(jj) = CRAD_ls(j,k,ils) - CSDV_ls(j,k,ils)
         IF ((z1(jj) < ymin) .OR. (z1(jj) > ymax)) PRINT *, 'OUT'
         IF ((z2(jj) < ymin) .OR. (z2(jj) > ymax)) PRINT *, 'OUT'
         IF ((z3(jj) < ymin) .OR. (z3(jj) > ymax)) PRINT *, 'OUT'
         IF ((z4(jj) < ymin) .OR. (z4(jj) > ymax)) PRINT *, 'OUT'
       ENDDO

       ncurves(:)=1
       IF (ichan == 1) THEN
          base=-999.
          clegend(1)="uncorrected  "
          clegend(2)="corrected    "
          clegend(3)="corr+stdv    "
          clegend(4)="corr-stdv    "
       ELSE 
          base=-2.5
          clegend(1)="estimated zero"
          clegend(2)="mean bias"
          clegend(3)="bias+stdv    "
          clegend(4)="bias-stdv    "
       ENDIF
       CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,cstart,cend,ymin,ymax, &
                     icol,ncurves,z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),  &
                     cdate,cylab(ils),clegend)

   
  
! Plot number of observations numbers 
!------------------------------------
       CALL PSETR('PAGE_Y_LENGTH',psuby)
       nplot = nplot + 1
       CALL PSETR('PAGE_X_POSITION',xpos(nplot))
       CALL PSETR('PAGE_Y_POSITION',ypos(nplot))

       PRINT *,'Plot number of obs land'
       DO jj=1, ndays
         j = indx(jj)
         z1(jj) = REAL(nobs_ls(j,k,ils))
         z2(jj) = 0.
         z3(jj) = 0.
         z4(jj) = 0.
       ENDDO
       ymin = 0.0
       ymax = yrange(ky,2,irange)
       print *,'ymax=',ymax
       icol=2
       ncurves(:)=1
       ncurves(2:4)=0
       clegend(1)="n_obs  "
       clegend(2)=""
       clegend(3)=""
       clegend(4)=""
       base=-999.
       CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,cstart,cend,ymin,ymax, &
                     icol,ncurves,z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),  &
                     cdate,'LAND : NUMBER ',clegend)


! deviations over sea
!---------------------
       CALL PSETR('PAGE_Y_LENGTH',psuby)
       nplot = nplot + 1
       CALL PSETR('PAGE_X_POSITION',xpos(nplot))
       CALL PSETR('PAGE_Y_POSITION',ypos(nplot))

       irange=1
       IF (ibsel /= 6) irange=2
       ymax = yrange(ky,1,irange)
       ymin = -ymax
       print *,'ymax=',ymax

       ils=2
       DO jj=1, ndays
         j = indx(jj)
         z1(jj) = RAD_ls(j,k,ils)
         z2(jj) = CRAD_ls(j,k,ils)
         z3(jj) = CRAD_ls(j,k,ils) + CSDV_ls(j,k,ils)
         z4(jj) = CRAD_ls(j,k,ils) - CSDV_ls(j,k,ils)
         IF ((z1(jj) < ymin) .OR. (z1(jj) > ymax)) PRINT *, 'OUT'
         IF ((z2(jj) < ymin) .OR. (z2(jj) > ymax)) PRINT *, 'OUT'
         IF ((z3(jj) < ymin) .OR. (z3(jj) > ymax)) PRINT *, 'OUT'
         IF ((z4(jj) < ymin) .OR. (z4(jj) > ymax)) PRINT *, 'OUT'
       ENDDO

       icol=1

       ncurves(:)=1
       clegend(1)="uncorrected  "
       clegend(2)="corrected    "
       clegend(3)="corr+stdv    "
       clegend(4)="corr-stdv    "
       IF (ichan == 1) base=-999.
       IF (ichan == 2) base=-2.5
       CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,cstart,cend,ymin,ymax, &
                     icol,ncurves,z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),  &
                     cdate,cylab(ils),clegend)


! Plot number of observations numbers 
!------------------------------------
       CALL PSETR('PAGE_Y_LENGTH',psuby)
       nplot = nplot + 1
       CALL PSETR('PAGE_X_POSITION',xpos(nplot))
       CALL PSETR('PAGE_Y_POSITION',ypos(nplot))

       PRINT *,'Plot number of obs sea'
       DO jj=1, ndays
         j = indx(jj)
         z1(jj) = REAL(nobs_ls(j,k,ils))
         z2(jj) = 0.
         z3(jj) = 0.
         z4(jj) = 0.
       ENDDO
       ymin = 0.0
       ymax = yrange(ky,2,irange)
       print *,'ymax=',ymax
       icol=2
       ncurves(:)=1
       ncurves(2:4)=0
       clegend(1)="n_obs  "
       clegend(2)=""
       clegend(3)=""
       clegend(4)=""
       base=-999.
       CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,cstart,cend,ymin,ymax, &
                     icol,ncurves,z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),&
                     cdate,'SEA: NUMBER ',clegend)



!     ENDIF
!   ENDDO plot_rad

  CALL PCLOSE

  END PROGRAM PLOT_METOPS

!--------------------------------------------------------------------

  SUBROUTINE SUB_PLOT(xpos,ypos,base,ndays,cstart,cend,ymin,ymax, &
                      icol,ncurves,z1,z2,z3,z4,cdate,cylab,clegend)

  IMPLICIT NONE

  INTEGER, INTENT(IN) :: ndays,ncurves(4),icol
  REAL,    INTENT(IN) :: xpos,ypos,ymin,ymax,base
  CHARACTER,INTENT(IN):: clegend(4)*15

  CHARACTER(LEN=20),      INTENT(IN) :: cylab
  REAL, DIMENSION(ndays), INTENT(IN) :: z1, z2, z3, z4
  CHARACTER(LEN=19),      INTENT(IN) :: cstart,cend,cdate(ndays)
  CHARACTER(LEN=19)                  :: czz2(2)
  CHARACTER(LEN=7)     :: ccolor(4),cstyle(4)
  INTEGER, SAVE        :: ncall=0
  INTEGER              :: i

  REAL :: tick, zz1(2)

!---------------------------
! Beginning of Routine
!---------------------------

  ncall=ncall+1
  IF (icol == 1) THEN
     ccolor(1)='BLUE'
     ccolor(2)='RED'
     ccolor(3)='RED'
     ccolor(4)='RED'
     cstyle(1)='SOLID'
     cstyle(2)='SOLID'
     cstyle(3)='DOT'
     cstyle(4)='DOT'
  ELSE
     ccolor(1)='GREEN'
     ccolor(2)='BLUE'
     ccolor(3)='RED'
     ccolor(4)='MAGENTA'
     cstyle='SOLID'
  ENDIF

! setting and plotting of X axis
!-------------------------------

  CALL PSETC('AXIS_TYPE','DATE')                
  CALL PSETC('AXIS_ORIENTATION','HORIZONTAL')
  CALL PSETC('AXIS_POSITION','BOTTOM')
  CALL PSETC('AXIS_DATE_MIN_VALUE',cstart)
  CALL PSETC('AXIS_DATE_MAX_VALUE',cend)
  CALL PSETC('AXIS_DATE_TYPE','HOURS')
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
  CALL PSETC('AXIS_GRID_COLOUR','YELLOW')

  CALL PSETC('AXIS_LINE','ON')
  CALL PSETI('AXIS_LINE_THICKNESS',4)
  CALL PSETI('AXIS_TICK_THICKNESS',4)
  CALL PSETC('AXIS_TITLE','OFF')
  CALL PSETR('AXIS_DAYS_LABEL_HEIGHT',0.15)

  CALL PAXIS

! setting and plotting of Y axis
!-------------------------------
  tick = 1.0              
  IF (ymax <= 1.0) tick = 0.2
  IF (ymax > 1.0) tick = 0.5
  IF (ymax > 2.0) tick = 2.0
  IF (ymax > 10.0) tick = 2
  IF (ymax > 100) tick = 10
  IF (ymax > 200) tick = 25
  IF (ymax > 500) tick = 50
  IF (ymax > 1000.0) tick = 200
  IF (ymax > 2000.0) tick = 250
  IF (ymax > 3000.0) tick = 500
  IF (ymax > 5000.0) tick = 1000
  IF (ymax > 10000.0) THEN
!   tick = REAL(NINT(EXP(INT(LOG(ymax)/LOG(10.0))*LOG(10.0))))
    tick = 5000.0
    CALL PSETC('AXIS_TICK_LABEL_FORMAT','(I6)')
  ENDIF

  CALL PSETR('AXIS_TICK_LABEL_HEIGHT',0.15)

  CALL PSETC('AXIS_ORIENTATION','VERTICAL')
  CALL PSETC('AXIS_TYPE','REGULAR')
  CALL PSETC('AXIS_POSITION','LEFT')
  CALL PSETR('AXIS_MIN_VALUE',ymin)
  CALL PSETR('AXIS_MAX_VALUE',ymax)
  CALL PSETC('AXIS_TICK_POSITIONING','REGULAR')
  CALL PSETC('AXIS_TICK','OFF')
  CALL PSETR('AXIS_TICK_INTERVAL',tick)
  CALL PSETC('AXIS_TICK_LABEL_TYPE','NUMBER')
  CALL PSETC('AXIS_TICK_LABEL_POSITION','ON_TICK')
  CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',1)
  CALL PSETC('AXIS_TICK_LABEL_QUALITY','MEDIUM')
  CALL PSETC('AXIS_MINOR_TICK','ON')
  CALL PSETI('AXIS_MINOR_TICK_COUNT',1)

  CALL PSETC('AXIS_GRID','ON')                    ! Gridding Lines
  CALL PSETC('AXIS_GRID_COLOUR','BLACK')
  CALL PSETI('AXIS_GRID_THICKNESS',1)
  CALL PSETC('AXIS_GRID_LINE_STYLE','DASH')

  CALL PSETC('AXIS_LINE','ON')
  CALL PSETI('AXIS_LINE_THICKNESS',4)
  CALL PSETI('AXIS_TICK_THICKNESS',4)
  CALL PSETC('AXIS_TITLE','ON')
  CALL PSETC('AXIS_TITLE_ORIENTATION','VERTICAL')
  CALL PSETR('AXIS_TITLE_HEIGHT',0.15)
  CALL PSETC('AXIS_TITLE_QUALITY','MEDIUM')
  CALL PSETC('AXIS_TITLE_TEXT',cylab)
  CALL PAXIS

! CALL PSETC('AXIS_POSITION','RIGHT')
! CALL PSETC('AXIS_TICK','OFF')
! CALL PSETC('AXIS_TICK_LABEL','OFF')
! CALL PSETC('AXIS_TITLE','ON')
! CALL PSETC('AXIS_TITLE_ORIENTATION','HORIZONTAL')
! CALL PSETR('AXIS_TITLE_HEIGHT',0.15)
! CALL PSETC('AXIS_TITLE_QUALITY','MEDIUM')
! CALL PSETC('AXIS_TITLE_TEXT',cylab)
! CALL PAXIS

!  CALL PSETC('TEXT_QUALITY','HIGH')      ! caused less quality gif-picture for web
!  CALL PSETC('TEXT_COLOUR','BLACK')

! Graph
!--------

  CALL PSETC('GRAPH_LINE','ON')
  CALL PSETC('GRAPH_TYPE','CURVE')
  CALL PSETC('GRAPH_SYMBOL','OFF')
  CALL PSETC('GRAPH_CURVE_METHOD','STRAIGHT')
  CALL PSETR('GRAPH_Y_SUPPRESS_BELOW',ymin)
  CALL PSETR('GRAPH_Y_SUPPRESS_ABOVE',ymax)
  CALL PSETC('GRAPH_MISSING_DATA_MODE','DROP')
! CALL PSETC('GRAPH_MISSING_DATA_MODE','IGNORE')

! Curves
!-------
  DO i=1,4
    IF(ncurves(i) == 1) THEN
     CALL PSET1C('GRAPH_CURVE_DATE_X_VALUES',cdate,ndays)
     CALL PSETI('GRAPH_LINE_THICKNESS',4)
     CALL PSETI('GRAPH_MISSING_DATA_THICKNESS',4)
     CALL PSETC('GRAPH_LINE_STYLE',cstyle(i))
     CALL PSETC('GRAPH_MISSING_DATA_STYLE',cstyle(i))
     CALL PSETC('GRAPH_LINE_COLOUR',ccolor(i))
     CALL PSETC('GRAPH_MISSING_DATA_COLOUR',ccolor(i))
     CALL PSETC('LEGEND_ENTRY','ON')
     CALL PSETC('LEGEND_USER_TEXT',clegend(i))
     IF (i == 1) CALL PSET1R('GRAPH_CURVE_Y_VALUES',z1,ndays)
     IF (i == 2) CALL PSET1R('GRAPH_CURVE_Y_VALUES',z2,ndays)
     IF (i == 3) CALL PSET1R('GRAPH_CURVE_Y_VALUES',z3,ndays)
     IF (i == 4) CALL PSET1R('GRAPH_CURVE_Y_VALUES',z4,ndays)
     CALL PGRAPH
    ENDIF
  ENDDO

! Zero line
  zz1(1) = base
  zz1(2) = base
  czz2(1) = cstart
  czz2(2) = cend
  CALL PSETC('LEGEND_ENTRY','OFF')
  CALL PSET1C('GRAPH_CURVE_DATE_X_VALUES',czz2,2)
  CALL PSET1R('GRAPH_CURVE_Y_VALUES',zz1,2)
  CALL PSETC('GRAPH_LINE_STYLE','SOLID')
  CALL PSETI('GRAPH_LINE_THICKNESS',3)
  CALL PSETC('GRAPH_LINE_COLOUR','BLUE')
  CALL PGRAPH
  CALL PSETC('SUBPAGE_FRAME','ON')
  CALL PNEW('PAGE')

  RETURN
  END SUBROUTINE SUB_PLOT
