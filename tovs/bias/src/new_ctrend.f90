  PROGRAM CTREND

  IMPLICIT NONE

  INTEGER, EXTERNAL :: IYMD2C

  INTEGER, PARAMETER :: max_chan = 19
  INTEGER, PARAMETER :: start_hirs = 1
  INTEGER, PARAMETER :: end_hirs = 13
  INTEGER, PARAMETER :: start_msu = 14
  INTEGER, PARAMETER :: end_ssu = 19
  INTEGER, PARAMETER :: max_data = 5000

  INTEGER, PARAMETER :: nplotx = 2        ! Number of plots in the x direction
  INTEGER, PARAMETER :: nploty = 7        ! Number of plots in the y direction

  REAL, PARAMETER :: xoffy = 2.5          ! Offset of each plot
  REAL, PARAMETER :: yoffx = 0.6


  REAL,    DIMENSION(max_data) :: z1, z2, z3, z4, date, temp
  INTEGER, DIMENSION(max_data) :: jdate, id, indx

  REAL,    DIMENSION(max_data,max_chan) :: rad, csdv, dum, crad, obs

  INTEGER :: inum(max_data,2), isnum(max_data,2)

  REAL    :: xpos(100), ypos(100)
  INTEGER :: mi(12) = (/31,28,31,30,31,30,31,31,30,31,30,31/)

  REAL :: ysize(max_chan) = (/3.0,3.0,3.0,2.0,3.0,1.0,3.0,4.0,5.0,5.0,3.5,3.5,5.5, &
                              1.0,1.0,2.0,2.0,2.0,1.0/)

  CHARACTER(LEN=3) :: cstat(max_chan) = (/'H1 ','H2 ','H3 ','H4 ','H5 ','H6 ','H7 ','H10','H11', &
                                    'H12','H13','H14','H15','M2 ','M3 ','M4 ','S1 ','S2 ','S3 '/)

  INTEGER :: i, j, k, iyy1, imm1, idd1, ibase, iyy2, imm2, idd2
  INTEGER :: jj, idate, ihh, iband, ndays
  INTEGER :: nplot, na, ne, ierr, iyob, imob, idob, itob
  INTEGER :: idifd, idifm, jim
  INTEGER :: icstart, icend, icdob

  REAL :: base, px, py, yleg, psubx, psuby, xmax, xmin, ymax, ymin, tick

  INTEGER :: istart, iend, ibsel
  LOGICAL :: lmean
  CHARACTER(LEN=11) :: lpap
  CHARACTER(LEN=80) :: main_title

! Beginning of program

  DO i=1, max_data
    indx(i) = i
  ENDDO

  READ(5,*) istart
  READ(5,*) iend
  READ(5,'(L1)') lmean
  READ(5,'(A11)') lpap
  READ(5,*) ibsel

  istart = istart/100
  iend = iend/100

  iyy1 = istart/10000                  ! Start=base date
  imm1 = (istart - iyy1*10000)/100
  idd1 = istart - iyy1*10000 - imm1*100
  base = REAL(istart*100)
  ibase = idd1
  iyy2 = iend/10000
  imm2 = (iend - iyy2*10000)/100
  idd2 = iend - iyy2*10000 - imm2*100

  i = 1
  WRITE(6,*) istart, iend, ' band = ', ibsel

band_loop:&
  DO

    DO jj=1, 6
      READ(10,*,END=9999)
      READ(10,*,END=9999) idate
      READ(10,*) ihh
      READ(10,*) inum(i,1), inum(i,2)
      READ(10,*) id(I), iband
      IF (iband == ibsel) THEN
!       PRINT *, 'Band : ', iband, ' Selected : '
        isnum(i,1:2) = inum(i,1:2)
        READ(10,*) obs(i,1:max_chan)
        READ(10,*) rad(i,1:max_chan)
        READ(10,*) crad(i,1:max_chan)
        READ(10,*) csdv(i,1:max_chan)
      ELSE
        READ(10,*) dum(i,1:max_chan)
        READ(10,*) dum(i,1:max_chan)
        READ(10,*) dum(i,1:max_chan)
        READ(10,*) dum(i,1:max_chan)
      ENDIF
    ENDDO

    IF (idate < istart) CYCLE band_loop
    IF (idate > iend) EXIT band_loop

    jdate(i) = idate*100 + ihh
    PRINT *, i, idate, ihh, jdate(i)
    i = i + 1

  ENDDO band_loop

  9999 CONTINUE

  ndays = i - 1


! INITIALIZE PLOTTING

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
  CALL PSETI('WORKSTATION_COUNT',1)
  CALL PSETC('WORKSTATION_1',lpap)
! CALL PSETC('LAYOUT','POSITIONAL')
  CALL PSETC('LAYOUT','AUTOMATIC')
  CALL PSETR('SUPER_PAGE_Y_LENGTH',py)
  CALL PSETR('SUPER_PAGE_X_LENGTH',px)
  CALL PSETC('PAGE_FRAME_COLOUR','BLACK')
  CALL PSETC('PAGE_ID_LINE','OFF')
  CALL PSETC('SUBPAGE_MAP_PROJECTION','NONE')

  CALL PSETR('PAGE_Y_LENGTH',py)
  CALL PSETR('PAGE_X_LENGTH',px)

  YLEG = 5.0                              ! y - length of legend at top of page

! Now set the subpage size

  psubx = (px/REAL(nplotx)) - 2.0*xoffy
  psuby = ((py-yleg)/REAL(nploty)) - 2.0*yoffx
  CALL PSETR('SUBPAGE_X_LENGTH',psubx)
  CALL PSETR('SUBPAGE_Y_LENGTH',psuby)

! Now calculate the subpage positions for each plot in arrays xpos,ypos
! Top -> Bottom, Top -> Bottom etc

  nplot = 0
  DO i=1, nplotx
    DO j=1, nploty
      nplot = nplot + 1
      xpos(nplot) = xoffy + px*(REAL(i-1)/REAL(nplotx))
      ypos(nplot) = (py-yleg) - REAL(j)*(psuby + 2.0*yoffx) + yoffx + 0.5
    ENDDO
  ENDDO

!----------------------------------------------------------------------
! Sort by time first.
  na = 1
  ne = ndays
  ierr = 0
! IF (NE > 1) CALL FSORTP(date,indx,na,ne,ierr)
  IF (ierr > 0) STOP 'SORT ERR'
!----------------------------------------------------------------------

! Offsets for date axis

  icstart = IYMD2C(istart)
  icend = IYMD2C(iend)

  DO i=1, ndays
    idate = jdate(i)
    idob = idate/100
    itob = idate - idob*100
    icdob = IYMD2C(idob)
    idifd = icdob - icstart
    date(i) = REAL(idifd*100 + itob)
  ENDDO

  idifd = icend - icstart
  xmax = REAL(idifd*100 + 18)

! Axes X (dates are now offsets)

  xmin = 0.0
  DO jim=1, ndays
    IF ((date(jim) < xmin) .OR. (date(jim) > xmax)) THEN
      PRINT 20, date(jim), xmax, xmin
      20 FORMAT(1X,'Out Of Range : ',3F10.1)
    ENDIF
  ENDDO

!--------------------------------------------------------------------
! Plot 2xmax_chan radiance curves for each satid.
! Legend for whole page.

  CALL PSETC('SUBPAGE_FRAME','OFF')
  CALL PSETC('TEXT_MODE','POSITIONAL')
  CALL PSETR('TEXT_BOX_X_POSITION',xoffy)
  CALL PSETR('TEXT_BOX_Y_POSITION',py-2.0)
  CALL PSETR('TEXT_BOX_X_LENGTH',px-2.0*xoffy)
  CALL PSETR('TEXT_BOX_Y_LENGTH',0.7)
  CALL PSETC('TEXT_BORDER','OFF')
  CALL PSETI('TEXT_LINE_COUNT',1)

  IF (id(1) == 206) THEN
    SELECT CASE(ibsel)
    CASE(1)
      main_title = '(>70N) MEASURED-FG RADIANCE (K) FOR NOAA-14 (clear/sea/qc)'
    CASE(2)
      main_title = '(20N-70N) MEASURED-FG RADIANCE (K) FOR NOAA-14 (clear/sea/qc)'
    CASE(3)
      main_title = '(20N-20S) MEASURED-FG RADIANCE (K) FOR NOAA-14 (clear/sea/qc)'
    CASE(4)
      main_title = '(20S-70S) MEASURED-FG RADIANCE (K) FOR NOAA-14 (clear/sea/qc)'
    CASE(5)
      main_title = '(70S-90S) MEASURED-FG RADIANCE (K) FOR NOAA-14 (clear/sea/qc)'
    CASE(6)
      main_title = 'GLOBAL MEASURED-FG RADIANCE (K) FOR NOAA-14 (clear/sea/qc)'
    END SELECT
  ELSEIF (ID(1) == 202) THEN
    SELECT CASE(ibsel)
    CASE(1)
      main_title = '(>70N) MEASURED-FG RADIANCE (K) FOR NOAA-12 (clear/sea/qc)'
    CASE(2)
      main_title = '(20N-70N) MEASURED-FG RADIANCE (K) FOR NOAA-12 (clear/sea/qc)'
    CASE(3)
      main_title = '(20N-20S) MEASURED-FG RADIANCE (K) FOR NOAA-12 (clear/sea/qc)'
    CASE(4)
      main_title = '(20S-70S) MEASURED-FG RADIANCE (K) FOR NOAA-12 (clear/sea/qc)'
    CASE(5)
      main_title = '(70S-90S) MEASURED-FG RADIANCE (K) FOR NOAA-12 (clear/sea/qc)'
    CASE(6)
      main_title = 'GLOBAL MEASURED-FG RADIANCE (K) FOR NOAA-12 (clear/sea/qc)'
    END SELECT
  ELSEIF (ID(1) == 201) THEN
    SELECT CASE(ibsel)
    CASE(1)
      main_title = '(>70N) MEASURED-FG RADIANCE (K) FOR NOAA-11 (clear/sea/qc)'
    CASE(2)
      main_title = '(20N-70N) MEASURED-FG RADIANCE (K) FOR NOAA-11 (clear/sea/qc)'
    CASE(3)
      main_title = '(20N-20S) MEASURED-FG RADIANCE (K) FOR NOAA-11 (clear/sea/qc)'
    CASE(4)
      main_title = '(20S-70S) MEASURED-FG RADIANCE (K) FOR NOAA-11 (clear/sea/qc)'
    CASE(5)
      main_title = '(70S-90S) MEASURED-FG RADIANCE (K) FOR NOAA-11 (clear/sea/qc)'
    CASE(6)
      main_title = 'GLOBAL MEASURED-FG RADIANCE (K) FOR NOAA-11 (clear/sea/qc)'
    END SELECT
  ENDIF

  CALL PSETC('TEXT_LINE_1',main_title)
  CALL PSETC('TEXT_COLOUR','BLACK')
  CALL PTEXT
  CALL PSETR('TEXT_BOX_Y_LENGTH',0.50)
  CALL PSETR('TEXT_BOX_Y_POSITION',py-3.0)
  CALL PSETC('TEXT_LINE_1','---- UNCORRECTED')
  CALL PSETC('TEXT_COLOUR','BLUE')
  CALL PTEXT
  CALL PSETR('TEXT_BOX_Y_LENGTH',0.50)
  CALL PSETR('TEXT_BOX_Y_POSITION',py-4.0)
  CALL PSETC('TEXT_LINE_1','---- CORRECTED          .... CORRECTED MEAN +/- ONE STD. DEV.')
  CALL PSETC('TEXT_COLOUR','RED')
  CALL PTEXT

! CALL PSETC('SUBPAGE_FRAME','ON')
  CALL PRESET('TEXT_MODE')
  CALL PNEW('SUBPAGE')

  nplot = 0

plot_hirs:&
  DO k=start_hirs, end_hirs

    nplot = nplot + 1
    ymax = ysize(k)
    ymin = -ymax

    DO jj=1, ndays
      j = indx(jj)
      z1(jj) = RAD(j,k)
      z2(jj) = CRAD(j,k)
      z3(jj) = CRAD(j,k) + CSDV(j,k)
      z4(jj) = CRAD(j,k) - CSDV(j,k)
      IF ((z1(jj) < ymin) .OR. (z1(jj) > ymax)) PRINT *, 'OUT'
      IF ((z2(jj) < ymin) .OR. (z2(jj) > ymax)) PRINT *, 'OUT'
      IF ((z3(jj) < ymin) .OR. (z3(jj) > ymax)) PRINT *, 'OUT'
      IF ((z4(jj) < ymin) .OR. (z4(jj) > ymax)) PRINT *, 'OUT'
    ENDDO

    PRINT 55, 'Channel ', k, ' : ', z2(1:ndays)
 55 FORMAT(1X,A,I4,A,30F6.2)

    CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,xmin,xmax,ymin,ymax, &
                  z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),date,cstat(k))

  ENDDO plot_hirs

  nplot = nplot + 1
  DO jj=1, ndays
    j = indx(jj)
    z1(j) = REAL(isnum(j,2))
  ENDDO
  z2 = 0.0
  z3 = 0.0
  z4 = 0.0
  ymin = 0.0
  ymax = 1.5*MAXVAL(z1(1:ndays)) 

  CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,xmin,xmax,ymin,ymax, &
                z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),date,'OBS')


  CALL PNEW('PAGE')

  CALL PSETC('SUBPAGE_FRAME','OFF')
  CALL PSETC('TEXT_MODE','POSITIONAL')
  CALL PSETR('TEXT_BOX_X_POSITION',xoffy)
  CALL PSETR('TEXT_BOX_Y_POSITION',py-2.0)
  CALL PSETR('TEXT_BOX_X_LENGTH',px-2.0*xoffy)
  CALL PSETR('TEXT_BOX_Y_LENGTH',0.7)
  CALL PSETC('TEXT_BORDER','OFF')
  CALL PSETI('TEXT_LINE_COUNT',1)
  CALL PSETC('TEXT_LINE_1',main_title)
  CALL PSETC('TEXT_COLOUR','BLACK')
  CALL PTEXT
  CALL PSETR('TEXT_BOX_Y_LENGTH',0.50)
  CALL PSETR('TEXT_BOX_Y_POSITION',py-3.0)
  CALL PSETC('TEXT_LINE_1','---- UNCORRECTED')
  CALL PSETC('TEXT_COLOUR','BLUE')
  CALL PTEXT
  CALL PSETR('TEXT_BOX_Y_LENGTH',0.50)
  CALL PSETR('TEXT_BOX_Y_POSITION',py-4.0)
  CALL PSETC('TEXT_LINE_1','---- CORRECTED          .... CORRECTED MEAN +/- ONE STD. DEV.')
  CALL PSETC('TEXT_COLOUR','RED')
  CALL PTEXT

! CALL PSETC('SUBPAGE_FRAME','ON')
  CALL PRESET('TEXT_MODE')
  CALL PNEW('SUBPAGE')

  nplot = 0

plot_msussu:&
  DO k=start_msu, end_ssu

    nplot = nplot + 1
    IF (nplot == 4) nplot = 8      ! Jump to next column for SSU

    ymax = ysize(k)
    ymin = -ymax

    DO jj=1, ndays
      j = indx(jj)
      z1(jj) = RAD(j,k)
      z2(jj) = CRAD(j,k)
      z3(jj) = CRAD(j,k) + CSDV(j,k)
      z4(jj) = CRAD(j,k) - CSDV(j,k)
      IF ((z1(jj) < ymin) .OR. (z1(jj) > ymax)) PRINT *, 'OUT'
      IF ((z2(jj) < ymin) .OR. (z2(jj) > ymax)) PRINT *, 'OUT'
      IF ((z3(jj) < ymin) .OR. (z3(jj) > ymax)) PRINT *, 'OUT'
      IF ((z4(jj) < ymin) .OR. (z4(jj) > ymax)) PRINT *, 'OUT'
    ENDDO

    PRINT 55, 'Channel ', k, ' : ', z2(1:ndays)

    CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,xmin,xmax,ymin,ymax, &
                  z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),date,cstat(k))

  ENDDO plot_msussu

  CALL PNEW('PAGE')

  CALL PCLOSE

  END PROGRAM CTREND


  SUBROUTINE SUB_PLOT(xpos,ypos,base,ndays,xmin,xmax,ymin,ymax,z1,z2,z3,z4,date,title)

  IMPLICIT NONE

  INTEGER, INTENT(IN) :: ndays
  REAL,    INTENT(IN) :: xpos,ypos,ymin,ymax,base,xmin,xmax

  CHARACTER(LEN=3),       INTENT(IN) :: title
  REAL, DIMENSION(ndays), INTENT(IN) :: z1, z2, z3, z4, date

  REAL :: tick, zz1(ndays), zz2(ndays)

  LOGICAL :: obs_plot

! Beginning of Routine

  CALL PSETR('SUBPAGE_X_POSITION',xpos)
  CALL PSETR('SUBPAGE_Y_POSITION',ypos)
  CALL PSETC('AXIS_TICK_POSITIONING','DAYS')
! CALL PSETC('AXIS_TITLE','OFF')
  CALL PSETR('AXIS_BASE_DATE',base)
  CALL PSETC('AXIS_HOURS_LABEL','OFF')
  CALL PSETC('AXIS_YEARS_LABEL','OFF')
! CALL PSETC('AXIS_DAYS_LABEL','ON')
  CALL PSETC('AXIS_DAYS_LABEL','NUMBER')
  CALL PSETC('AXIS_GRID','OFF')
  CALL PSETC('AXIS_ORIENTATION','HORIZONTAL')
  CALL PSETC('AXIS_POSITION','BOTTOM')
  CALL PSETR('AXIS_MIN_VALUE',xmin)
  CALL PSETR('AXIS_MAX_VALUE',xmax)
  CALL PSETC('AXIS_TICK','ON')
  CALL PSETR('AXIS_TICK_INTERVAL',1.0)

  CALL PSETC('AXIS_LINE','ON')
  CALL PSETI('AXIS_LINE_THICKNESS',4)
  CALL PSETI('AXIS_TICK_THICKNESS',4)
  CALL PSETC('AXIS_TITLE','OFF')

  CALL PAXIS

  tick = 1.0                                       ! Axes Y
  obs_plot = .FALSE.
  IF (ymax == 1.0) tick = 0.5
  IF (ymax > 10.0) THEN
    tick = REAL(NINT(EXP(INT(LOG(ymax)/LOG(10.0))*LOG(10.0))))
    obs_plot = .TRUE.
  ENDIF

  CALL PRESET('AXIS_TICK_LABEL_HEIGHT')

  CALL PSETC('AXIS_ORIENTATION','VERTICAL')
  CALL PSETC('AXIS_POSITION','LEFT')
  CALL PSETR('AXIS_MIN_VALUE',ymin)
  CALL PSETR('AXIS_MAX_VALUE',ymax)
  CALL PSETC('AXIS_TICK_POSITIONING','REGULAR')
  CALL PSETC('AXIS_TICK','ON')
  CALL PSETR('AXIS_TICK_INTERVAL',tick)
  CALL PSETC('AXIS_TICK_LABEL_TYPE','NUMBER')
  CALL PSETC('AXIS_TICK_LABEL_POSITION','ON_TICK')
  CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',1)
  CALL PSETC('AXIS_TICK_LABEL_QUALITY','HIGH')
  CALL PSETC('AXIS_MINOR_TICK','OFF')
  CALL PSETI('AXIS_MINOR_TICK_COUNT',1)

  CALL PSETC('AXIS_GRID','ON')                    ! Gridding Lines
  CALL PSETC('AXIS_GRID_COLOUR','BLACK')
  CALL PSETI('AXIS_GRID_THICKNESS',1)
  CALL PSETC('AXIS_GRID_LINE_STYLE','DASH')

  CALL PSETC('AXIS_LINE','ON')
  CALL PSETI('AXIS_LINE_THICKNESS',4)
  CALL PSETI('AXIS_TICK_THICKNESS',4)
  CALL PSETC('AXIS_TITLE','ON')
  CALL PSETC('AXIS_TITLE_ORIENTATION','HORIZONTAL')
! CALL PSETR('AXIS_TITLE_HEIGHT',0.4)
  CALL PSETC('AXIS_TITLE_QUALITY','HIGH')
  CALL PSETC('AXIS_TITLE_TEXT',title)

  CALL PAXIS

  CALL PSETR('AXIS_TICK_INTERVAL',1.0)

  CALL PSETC('TEXT_QUALITY','HIGH')
  CALL PSETC('TEXT_COLOUR','BLACK')
  CALL PSETC('LEGEND','OFF')

! Graph

  CALL PSETC('GRAPH_TYPE','CURVE')
  CALL PSETC('GRAPH_LINE','ON')
  CALL PSETC('GRAPH_LINE_COLOUR','RED')
  CALL PSETC('GRAPH_TYPE','CURVE')

! Curve

  CALL PSETC('GRAPH_CURVE_METHOD','STRAIGHT')
  CALL PSETC('GRAPH_LINE_STYLE','SOLID')
  CALL PSET1R('GRAPH_CURVE_X_VALUES',date,ndays)
  CALL PSET1R('GRAPH_CURVE_Y_VALUES',Z2,ndays)
  CALL PSETI('GRAPH_LINE_THICKNESS',4)
  CALL PSETC('GRAPH_SYMBOL','OFF')
  IF (.NOT. obs_plot) CALL PGRAPH

  CALL PSET1R('GRAPH_CURVE_X_VALUES',date,ndays)
  CALL PSET1R('GRAPH_CURVE_Y_VALUES',z1,ndays)
  CALL PSETI('GRAPH_LINE_THICKNESS',4)
  CALL PSETC('GRAPH_LINE_COLOUR','BLUE')
  CALL PGRAPH

  CALL PSETC('GRAPH_CURVE_METHOD','STRAIGHT')
  CALL PSETC('GRAPH_LINE_STYLE','DOT')
  CALL PSET1R('GRAPH_CURVE_X_VALUES',date,ndays)
  CALL PSET1R('GRAPH_CURVE_Y_VALUES',z3,ndays)
  CALL PSETI('GRAPH_LINE_THICKNESS',4)
  CALL PSETC('GRAPH_LINE_COLOUR','RED')
  CALL PSETC('GRAPH_SYMBOL','OFF')
  IF (.NOT. obs_plot) CALL PGRAPH

  CALL PSETC('GRAPH_CURVE_METHOD','STRAIGHT')
  CALL PSETC('GRAPH_LINE_STYLE','DOT')
  CALL PSET1R('GRAPH_CURVE_X_VALUES',date,ndays)
  CALL PSET1R('GRAPH_CURVE_Y_VALUES',z4,ndays)
  CALL PSETI('GRAPH_LINE_THICKNESS',4)
  CALL PSETC('GRAPH_LINE_COLOUR','RED')
  CALL PSETC('GRAPH_SYMBOL','OFF')
  IF (.NOT. obs_plot) CALL PGRAPH

! Zero line
  zz1(1) = 0.0
  zz1(2) = 0.0
  zz2(1) = xmin
  zz2(2) = xmax
  CALL PSET1R('GRAPH_CURVE_X_VALUES',z2,2)
  CALL PSET1R('GRAPH_CURVE_Y_VALUES',z1,2)
  CALL PSETI('GRAPH_LINE_THICKNESS',4)
  CALL PSETC('GRAPH_LINE_COLOUR','BLACK')
  CALL PGRAPH
  CALL PSETC('SUBPAGE_FRAME','ON')
  CALL PNEW('SUBPAGE')

  RETURN
  END SUBROUTINE SUB_PLOT
