PROGRAM CTREND

  IMPLICIT NONE

  INTEGER, EXTERNAL :: IYMD2CD

  INTEGER, PARAMETER :: sensor   = 7 
  INTEGER, PARAMETER :: max_chan = 20
  INTEGER, PARAMETER :: max_data = 20000
  
  INTEGER, PARAMETER :: nplotx = 2        ! Number of plots in the x direction
  INTEGER, PARAMETER :: nploty = 7        ! Number of plots in the y direction

  REAL, PARAMETER :: xoffy = 2.5          ! Offset of each plot
  REAL, PARAMETER :: yoffx = 0.6


  REAL,    DIMENSION(max_data) :: z1, z2, z3, z4, date, temp
  INTEGER, DIMENSION(max_data) :: jdate, id, indx
  REAL     :: iyear,imon,iday,ihhh          
  INTEGER  :: osensor,i,j

  REAL,    DIMENSION(max_data,max_chan) :: rad, mrad, csdv, dum, crad, obs

  INTEGER :: inum(max_data,6),iobplot,sensor,isensor
  INTEGER :: nsensor(7)  =(/0,1,2,3,4,5,6/)        

  REAL    :: xpos(max_data), ypos(max_data), fail
  INTEGER :: mi(12) = (/31,28,31,30,31,30,31,31,30,31,30,31/)
  INTEGER :: chans(7) = (/20,4,3,15,5,2,7/)                   
  REAL    :: INDCH(max_chan,sensor) 

  LOGICAL :: obs_plot 

  CHARACTER(LEN=3) :: cstat(max_chan,sensor),noaa 
  DATA   ((cstat(i,j),i=1,max_chan),j=1,sensor)&
                         /'H1 ','H2 ','H3 ','H4 ','H5 ','H6 ','H7 ','H8 ','H9 ','H10','H11', &
                                      'H12','H13','H14','H15','H16','H17','H18','H19','H20', &
                          'M1 ','M2 ','M3 ','M4 ',16*'   ', &
                          'S1 ','S2 ','S3 ', 17*'   ', &
                          'A1 ','A2 ','A3 ','A4 ','A5 ','A6 ','A7 ','A8 ','A9 ','A10','A11','A12','A13','A14','A15',5*'  ',  &
                          'B1 ','B2 ','B3 ','B4 ','B5 ',15*'   ',  &
                          'G1 ','G2 ',18*'   ', & 
                          'D1 ','D2 ','D3 ','D4 ','D5 ','D6 ','D7 ', 13*'   '/   
  REAL :: ysize(max_chan,sensor)
  DATA    ((ysize(i,j),i=1,max_chan),j=1,sensor) /3.0,1.5,1.0,3.0,3.0,1.0,1.0,2.0,2.0,2.0,2.0,4.0,3.0,3.0,3.0,0.,0.,0.,0.,0.,&
                                                  5.0,.7,.7,.7,16*0.,  &
                                                  4.0,4.0,6.0,17*0.,       &
                                                  5.0, 3.0, 3.0, 1.5, 0.7, 0.7, 0.7, 0.7, 0.7, 0.7,0.7, 1.5, 1.5, 5.0, 9.0,5*0.,&
                                                  10.0,10.0, 4.0,4.0,4.0,15*0., &
                                                  4.0, 4.0,18*0.,  &
                                                  3.0, 3.0,3.0,3.0,3.0,3.0,3.0,13*0./




  DATA ((INDCH(i,j),i=1,max_chan),j=1,sensor) /1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,0,&
                                               1,1,1,1,16*0, &
                                               1,1,1,17*0, &
                                               1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,5*0,&
                                               1,1,1,1,1,15*0,&
                                               1,19*0,&
                                               1,1,1,1,1,1,1,13*0/


  INTEGER :: k, iyy1, imm1, idd1, ibase, iyy2, imm2, idd2
  INTEGER :: jj, idate, ihh, iband, ndays
  INTEGER :: nplot, na, ne, ierr, iyob, imob, idob, itob
  INTEGER :: idifd, idifm, jim

  INTEGER :: icstart, icend, icdob
  INTEGER :: KCHAN, KK
  INTEGER :: nhirs(max_data),nmsu(max_data),namsua(max_data), &
        namsub(max_data),ntotal(max_data)

  REAL :: base, px, py, yleg, psubx, psuby, xmax, xmin, ymax, ymin, tick

  INTEGER :: istart, iend, ibsel,isat,knum,ichan,ksensor,noaaid
  LOGICAL :: lmean, old=.false.
  CHARACTER(LEN=11) :: lpap
  CHARACTER(LEN=80) :: main_title
  CHARACTER(LEN=4 ) :: expv        
  NAMELIST / HISTNL/istart,iend,lmean,lpap,ibsel,isat,isensor,noaaid,expv
! Beginning of program
  obs_plot = .true.
  print * ,' start history plotting'
  DO i=1, max_data
    indx(i) = i
  ENDDO

  READ(5,HISTNL) 
  WRITE(6,HISTNL)

  print * ,'  '
  print * ,' end of namelist input '
  print * ,'  '
  istart = istart/100
  iend = iend/100

  iyy1 = istart/10000                  ! Start=base date
  imm1 = (istart - iyy1*10000)/100
  idd1 = istart - iyy1*10000 - imm1*100
  base = REAL(mod(istart,1000000)*100)
  ibase = idd1
  iyy2 = iend/10000
  imm2 = (iend - iyy2*10000)/100
  idd2 = iend - iyy2*10000 - imm2*100

  i = 1
  WRITE(6,*) istart, iend, ' band = ', ibsel

band_loop:&
  DO
!   print*,'about to read unit 10'
    DO jj=1, sensor
      READ(10,*,END=9999) iyear,imon,iday,ihhh,ksensor,id(i),iband,knum
     if(id(i) < 200 )ksensor=5
      idate=int(iyear)*10000+int(imon)*100+int(iday)
      print*,'data read ',   isat, id(I), iband,ibsel,osensor,isensor,idate
      IF (iband == ibsel .and. ksensor == isensor .and.  id(i) == isat ) THEN
      osensor=ksensor
      inum(i,1)=knum
      kchan=chans(osensor+1)
        PRINT *, 'Band : ', iband, ' Selected : '
! print*,'data=',idate,ihhh,inum(i,1),kchan
        READ(10,*) mrad(i,1:kchan)
! print*,    rad(i,1:kchan)
        READ(10,*) rad(i,1:kchan)
! print*,    rad(i,1:kchan)
        READ(10,*) crad(i,1:kchan)
! print*,    crad(i,1:kchan)
        READ(10,*) csdv(i,1:kchan)
! print*,    csdv(i,1:kchan)
        ntotal(i) = inum(i,1)
      ELSE

       ichan=chans(ksensor+1)
        READ(10,*) dum(i,1:ichan)
        READ(10,*) dum(i,1:ichan)
        READ(10,*) dum(i,1:ichan)
        READ(10,*) dum(i,1:ichan)

      ENDIF
    ENDDO

! print * ,'idate,istart,iend',idate,istart,iend
    IF (idate < istart) CYCLE band_loop
! print * ,' after 1 . idate,istart,iend',idate,istart,iend,i
    IF (idate > iend) EXIT band_loop
      print*,   isat, id(I), iband,ibsel,osensor,isensor,I

    IF ( ksensor  ==  isensor .and.  id(I)  ==  isat )then 
!     print*,   isat, id(I), iband,ibsel,osensor,isensor
!      print * ,'xxx idate,istart,iend',idate,istart,iend
       jdate(i) = idate*100 + int(ihhh)
       ihh   =  ihhh
!      PRINT *, i, idate, ihh, jdate(i)
    i = i + 1
   else  
    CYCLE band_loop
   endif

  ENDDO band_loop

  9999 CONTINUE

  ndays = i - 1
 !print * ,' no of days ',ndays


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
! CALL PSETI('WORKSTATION_COUNT',1)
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
!----------------------------------------------------------------------

! Offsets for date axis

  icstart = IYMD2CD(istart,ierr)
  if (ierr /= 0 )stop ' date problem'
  icend = IYMD2CD(iend,ierr)
  if (ierr /= 0 )stop ' date problem'

  DO i=1, ndays
    idate = jdate(i)
    idob = idate/100
    itob = idate - idob*100
    icdob = IYMD2CD(idob,ierr)
    if (ierr /= 0 )stop ' date problem'
    idifd = icdob - icstart
    date(i) = REAL(idifd*100 + itob)
  ENDDO

  idifd = icend - icstart
  xmax = REAL(idifd*100 + 18)

! Axes X (dates are now offsets)

  xmin = 0.0
  DO jim=1, ndays
    IF ((date(jim) < xmin) .OR. (date(jim) > xmax)) THEN
!     PRINT 20, date(jim), xmax, xmin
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
  WRITE(NOAA,'(I3)')NOAAID
  IF (id(1) > 200 .and. id(1) < 240) THEN
    SELECT CASE(ibsel)
    CASE(1)
      main_title = '(>60S) LEVEL-1C (OBS-FG) RAD DEP(K) FOR NOAA'//NOAA//' (sea/qc)'
    CASE(2)
      main_title = '(30S-60S) LEVEL-1C (OBS-FG) RAD DEP(K) FOR NOAA'//NOAA//' (sea/qc)'
    CASE(3)
      main_title = '(30N-30S) LEVEL-1C (OBS-FG) RAD DEP(K) FOR NOAA'//NOAA//' (sea/qc)'
    CASE(4)
      main_title = '(30N-60N) LEVEL-1C (OBS-FG) RAD DEP(K) FOR NOAA'//NOAA//' (sea/qc)'
    CASE(5)
      main_title = '(60N-90N) LEVEL-1C (OBS-FG) RAD DEP(K) FOR NOAA'//NOAA//' (sea/qc)'
    CASE(6)
      main_title = 'GLOBAL LEVEL-1C (OBS-FG) RAD DEP(K) FOR NOAA'//NOAA//' (sea/qc)'
    END SELECT
  ELSEIF (ID(1) == 52) THEN
    SELECT CASE(ibsel)
    CASE(1)
      main_title = '(>60S) LEVEL-1C (OBS-FG) RAD DEP(K) FOR MET-5   (clear/sea/qc)'
    CASE(2)
      main_title = '(30S-60S) LEVEL-1C (OBS-FG) RAD DEP(K) FOR MET-5   (clear/sea/qc)'
    CASE(3)
      main_title = '(30N-30S) LEVEL-1C (OBS-FG) RAD DEP(K) FOR MET-5   (clear/sea/qc)'
    CASE(4)
      main_title = '(30N-60N) LEVEL-1C (OBS-FG) RAD DEP(K) FOR MET-5   (clear/sea/qc)'
    CASE(5)
      main_title = '(60N-90N) LEVEL-1C (OBS-FG) RAD DEP(K) FOR MET-5   (clear/sea/qc)'
    CASE(6)
      main_title = 'GLOBAL LEVEL-1C (OBS-FG) RAD DEP(K) FOR MET-5   (clear/sea/qc)'
    END SELECT
  ELSEIF (ID(1) ==  54) THEN
    SELECT CASE(ibsel)
    CASE(1)
      main_title = '(>60S) LEVEL-1C (OBS-FG) RAD DEP(K) FOR MET-7   (clear/sea/qc)'
    CASE(2)
      main_title = '(30S-60S) LEVEL-1C (OBS-FG) RAD DEP(K) FOR MET-7   (clear/sea/qc)'
    CASE(3)
      main_title = '(30N-30S) LEVEL-1C (OBS-FG) RAD DEP(K) FOR MET-7   (clear/sea/qc)'
    CASE(4)
      main_title = '(30N-60N) LEVEL-1C (OBS-FG) RAD DEP(K) FOR MET-7   (clear/sea/qc)'
    CASE(5)
      main_title = '(60N-90N) LEVEL-1C (OBS-FG) RAD DEP(K) FOR MET-7   (clear/sea/qc)'
    CASE(6)
      main_title = 'GLOBAL LEVEL-1C (OBS-FG) RAD DEP(K) FOR MET-7   (clear/sea/qc)'
    END SELECT

  ELSEIF (ID(1) ==  246) THEN
    SELECT CASE(ibsel)
    CASE(1)
      main_title = '(>60S) LEVEL-1C (OBS-FG) RAD DEP(K) FOR SSMI 13 (clear/sea/qc)'
    CASE(2)
      main_title = '(30S-60S) LEVEL-1C (OBS-FG) RAD DEP(K) FOR SSMI 13 (clear/sea/qc)'
    CASE(3)
      main_title = '(30N-30S) LEVEL-1C (OBS-FG) RAD DEP(K) FOR SSMI 13 (clear/sea/qc)'
    CASE(4)
      main_title = '(30N-60N) LEVEL-1C (OBS-FG) RAD DEP(K) FOR SSMI 13 (clear/sea/qc)'
    CASE(5)
      main_title = '(60N-90N) LEVEL-1C (OBS-FG) RAD DEP(K) FOR SSMI 13 (clear/sea/qc)'
    CASE(6)
      main_title = 'GLOBAL LEVEL-1C (OBS-FG) RAD DEP(K) FOR SSMI 13 (clear/sea/qc)'
    END SELECT
  ELSEIF (ID(1) ==  247) THEN
    SELECT CASE(ibsel)
    CASE(1)
      main_title = '(>60S) LEVEL-1C (OBS-FG) RAD DEP(K) FOR SSMI 14 (clear/sea/qc)'
    CASE(2)
      main_title = '(30S-60S) LEVEL-1C (OBS-FG) RAD DEP(K) FOR SSMI 14 (clear/sea/qc)'
    CASE(3)
      main_title = '(30N-30S) LEVEL-1C (OBS-FG) RAD DEP(K) FOR SSMI 14 (clear/sea/qc)'
    CASE(4)
      main_title = '(30N-60N) LEVEL-1C (OBS-FG) RAD DEP(K) FOR SSMI 14 (clear/sea/qc)'
    CASE(5)
      main_title = '(60N-90N) LEVEL-1C (OBS-FG) RAD DEP(K) FOR SSMI 14 (clear/sea/qc)'
    CASE(6)
      main_title = 'GLOBAL LEVEL-1C (OBS-FG) RAD DEP(K) FOR SSMI 14 (clear/sea/qc)'
    END SELECT
  ENDIF
   main_title = expv//' '//main_title 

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
if( isensor == 0 ) then
plot_hirs:&
  DO k=1,10                      
    IF(INDCH(k,osensor+1).eq.1)then
    nplot = nplot + 1
    ymax = ysize(k,osensor+1)
    ymin = -ymax
!print * ,' ndays ',ndays
    DO jj=1, ndays
      j = indx(jj)
      z1(jj) = RAD(j,k)
      z2(jj) = CRAD(j,k)
      z3(jj) = CRAD(j,k) + CSDV(j,k)
      z4(jj) = CRAD(j,k) - CSDV(j,k)
      IF ((z1(jj) < ymin) .OR. (z1(jj) > ymax)) PRINT *, 'OUT hirs'
      IF ((z2(jj) < ymin) .OR. (z2(jj) > ymax)) PRINT *, 'OUT hirs'
      IF ((z3(jj) < ymin) .OR. (z3(jj) > ymax)) PRINT *, 'OUT hirs'
      IF ((z4(jj) < ymin) .OR. (z4(jj) > ymax)) PRINT *, 'OUT hirs'
    ENDDO

    CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,xmin,xmax,ymin,ymax, &
                  z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),date,cstat(k,osensor+1),obs_plot)
  ENDIF
  ENDDO plot_hirs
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
plot_hirs2:&
  DO k=11,20                      
    IF(INDCH(k,osensor+1).eq.1)then
    nplot = nplot + 1
    ymax = ysize(k,osensor+1)
    ymin = -ymax
!print * ,' ndays ',ndays
    DO jj=1, ndays
      j = indx(jj)
      z1(jj) = RAD(j,k)
      z2(jj) = CRAD(j,k)
      z3(jj) = CRAD(j,k) + CSDV(j,k)
      z4(jj) = CRAD(j,k) - CSDV(j,k)
      IF ((z1(jj) < ymin) .OR. (z1(jj) > ymax)) PRINT *, 'OUT hirs'
      IF ((z2(jj) < ymin) .OR. (z2(jj) > ymax)) PRINT *, 'OUT hirs'
      IF ((z3(jj) < ymin) .OR. (z3(jj) > ymax)) PRINT *, 'OUT hirs'
      IF ((z4(jj) < ymin) .OR. (z4(jj) > ymax)) PRINT *, 'OUT hirs'
    ENDDO

    CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,xmin,xmax,ymin,ymax, &
                  z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),date,cstat(k,osensor+1),obs_plot)
  ENDIF
  ENDDO plot_hirs2
! CALL PNEW('PAGE')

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
endif



if( isensor == 1      ) then
plot_msu:&
  DO k=1,4                   
   print * ,' plot msu   '
    IF(INDCH(k,osensor+1).eq.1)then
    nplot = nplot + 1
!   IF (nplot == 5) nplot = 8      ! Jump to next column for msu

    ymax = ysize(k,osensor+1)
    ymin = -ymax

    DO jj=1, ndays
      j = indx(jj)
      z1(jj) = RAD(j,k)
      z2(jj) = CRAD(j,k)
      z3(jj) = CRAD(j,k) + CSDV(j,k)
      z4(jj) = CRAD(j,k) - CSDV(j,k)
      IF ((z1(jj) < ymin) .OR. (z1(jj) > ymax)) PRINT *, 'out of msu range'
      IF ((z2(jj) < ymin) .OR. (z2(jj) > ymax)) PRINT *, 'out of msu range'
      IF ((z3(jj) < ymin) .OR. (z3(jj) > ymax)) PRINT *, 'out of msu range '
      IF ((z4(jj) < ymin) .OR. (z4(jj) > ymax)) PRINT *, 'out of msu range'

    ENDDO

    CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,xmin,xmax,ymin,ymax, &
                  z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),date,cstat(k,osensor+1),obs_plot)
  ENDIF
  ENDDO plot_msu

! CALL PNEW('PAGE')

  CALL PSETC('SUBPAGE_FRAME','OFF')
  CALL PSETC('TEXT_MODE','POSITIONAL')
  CALL PSETR('TEXT_BOX_X_POSITION',xoffy)
  CALL PSETR('TEXT_BOX_Y_POSITION',py-2.0)
  CALL PSETR('TEXT_BOX_X_LENGTH',px-2.0*xoffy)
  CALL PSETR('TEXT_BOX_Y_LENGTH',0.7)
  CALL PSETC('TEXT_BORDER','OFF')
  CALL PSETI('TEXT_LINE_COUNT',1)
! CALL PSETC('TEXT_LINE_1',main_title)
! CALL PSETC('TEXT_COLOUR','BLACK')
! CALL PTEXT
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
! CALL PNEW('SUBPAGE')


  nplot = 0
endif

if( isensor == 2      ) then
plot_ssu:&
  DO k=1,3                   
   print * ,' plot ssu   '
    IF(INDCH(k,osensor+1).eq.1)then
    nplot = nplot + 1
!   IF (nplot == 5) nplot = 8      ! Jump to next column for msu

    ymax = ysize(k,osensor+1)
    ymin = -ymax

    DO jj=1, ndays
      j = indx(jj)
      z1(jj) = RAD(j,k)
      z2(jj) = CRAD(j,k)
      z3(jj) = CRAD(j,k) + CSDV(j,k)
      z4(jj) = CRAD(j,k) - CSDV(j,k)
      IF ((z1(jj) < ymin) .OR. (z1(jj) > ymax)) PRINT *, 'out of ssu range'
      IF ((z2(jj) < ymin) .OR. (z2(jj) > ymax)) PRINT *, 'out of ssu range'
      IF ((z3(jj) < ymin) .OR. (z3(jj) > ymax)) PRINT *, 'out of ssu range '
      IF ((z4(jj) < ymin) .OR. (z4(jj) > ymax)) PRINT *, 'out of ssu range'

    ENDDO

    CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,xmin,xmax,ymin,ymax, &
                  z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),date,cstat(k,osensor+1),obs_plot)
  ENDIF
  ENDDO plot_ssu

! CALL PNEW('PAGE')

  CALL PSETC('SUBPAGE_FRAME','OFF')
  CALL PSETC('TEXT_MODE','POSITIONAL')
  CALL PSETR('TEXT_BOX_X_POSITION',xoffy)
  CALL PSETR('TEXT_BOX_Y_POSITION',py-2.0)
  CALL PSETR('TEXT_BOX_X_LENGTH',px-2.0*xoffy)
  CALL PSETR('TEXT_BOX_Y_LENGTH',0.7)
  CALL PSETC('TEXT_BORDER','OFF')
  CALL PSETI('TEXT_LINE_COUNT',1)
! CALL PSETC('TEXT_LINE_1',main_title)
! CALL PSETC('TEXT_COLOUR','BLACK')
! CALL PTEXT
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
! CALL PNEW('SUBPAGE')


  nplot = 0
endif


if( isensor == 5 ) then
plot_meteo :&
  DO k=1,4
   print * ,' plot meteo '
    IF(INDCH(k,osensor+1).eq.1)then
    nplot = nplot + 1

    ymax = ysize(k,osensor+1)
    ymin = -ymax

    DO jj=1, ndays
      j = indx(jj)
      z1(jj) = RAD(j,k)
      z2(jj) = CRAD(j,k)
      z3(jj) = CRAD(j,k) + CSDV(j,k)
      z4(jj) = CRAD(j,k) - CSDV(j,k)
      IF ((z1(jj) < ymin) .OR. (z1(jj) > ymax)) PRINT *, 'out of metorange'
      IF ((z2(jj) < ymin) .OR. (z2(jj) > ymax)) PRINT *, 'out of metorange'
      IF ((z3(jj) < ymin) .OR. (z3(jj) > ymax)) PRINT *, 'out of metorange '
      IF ((z4(jj) < ymin) .OR. (z4(jj) > ymax)) PRINT *, 'out of metorange'

    ENDDO

    CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,xmin,xmax,ymin,ymax, &
                  z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),date,cstat(k,osensor+1),obs_plot)
  ENDIF
  ENDDO plot_meteo 

! CALL PNEW('PAGE')

  CALL PSETC('SUBPAGE_FRAME','OFF')
  CALL PSETC('TEXT_MODE','POSITIONAL')
  CALL PSETR('TEXT_BOX_X_POSITION',xoffy)
  CALL PSETR('TEXT_BOX_Y_POSITION',py-2.0)
  CALL PSETR('TEXT_BOX_X_LENGTH',px-2.0*xoffy)
  CALL PSETR('TEXT_BOX_Y_LENGTH',0.7)
  CALL PSETC('TEXT_BORDER','OFF')
  CALL PSETI('TEXT_LINE_COUNT',1)
! CALL PSETC('TEXT_LINE_1',main_title)
! CALL PSETC('TEXT_COLOUR','BLACK')
! CALL PTEXT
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
! CALL PNEW('SUBPAGE')


  nplot = 0
endif

if( isensor == 3      ) then
 print * , ' plotting started amsu ************ ',osensor
plot_amsua:&
  DO k=1,9                          
    IF(INDCH(k,osensor+1).eq.1)then
    nplot = nplot + 1

    ymax = ysize(k,osensor+1)
    ymin = -ymax

    DO jj=1, ndays
      j = indx(jj)
      z1(jj) = RAD(j,k)
!  if( k == 1 ) print * ,' time series chan 1 ',jj,z1(jj),j 
!     print * ,' rad i ,k ',i,k,jj,RAD(j,k)
      z2(jj) = CRAD(j,k)
      z3(jj) = CRAD(j,k) + CSDV(j,k)
      z4(jj) = CRAD(j,k) - CSDV(j,k)

      IF ((z1(jj) < ymin) .OR. (z1(jj) > ymax)) PRINT *, 'out of amsu range'
      IF ((z2(jj) < ymin) .OR. (z2(jj) > ymax)) PRINT *, 'out of amsu range'
      IF ((z3(jj) < ymin) .OR. (z3(jj) > ymax)) PRINT *, 'out of amsu range '
      IF ((z4(jj) < ymin) .OR. (z4(jj) > ymax)) PRINT *, 'out of amsu range'
    ENDDO
!print * ,'cstat(k,osensor+1) ',k,osensor+1
!print * ,' call sub_plot chan ',k 
    CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,xmin,xmax,ymin,ymax, &
                  z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),date,cstat(k,osensor+1),obs_plot)
  ENDIF

  ENDDO plot_amsua  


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

plot_amsua_2:&
  DO k=10,15                        
    print * ,' plot 10-15 amsu '
    IF(INDCH(k,osensor+1).eq.1)then
    nplot = nplot + 1

    ymax = ysize(k,osensor+1)
    ymin = -ymax

    DO jj=1, ndays
      j = indx(jj)
      z1(jj) = RAD(j,k)
  !   print * ,' rad i ,k ',i,k,jj,RAD(j,k)
      z2(jj) = CRAD(j,k)
      z3(jj) = CRAD(j,k) + CSDV(j,k)
      z4(jj) = CRAD(j,k) - CSDV(j,k)

      IF ((z1(jj) < ymin) .OR. (z1(jj) > ymax)) PRINT *, 'OUT amsu' 
      IF ((z2(jj) < ymin) .OR. (z2(jj) > ymax)) PRINT *, 'OUT amsu'
      IF ((z3(jj) < ymin) .OR. (z3(jj) > ymax)) PRINT *, 'OUT amsu'
      IF ((z4(jj) < ymin) .OR. (z4(jj) > ymax)) PRINT *, 'OUT amsu'
    ENDDO
!print * ,'cstat(k,osensor+1) ',k,osensor+1
!print * ,cstat(k,osensor+1)
    CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,xmin,xmax,ymin,ymax, &
                  z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),date,cstat(k,osensor+1),obs_plot)
  ENDIF
  ENDDO plot_amsua_2  


! CALL PNEW('PAGE')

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
! CALL PNEW('SUBPAGE')

  nplot = 0
 endif


if( isensor == 6     ) then
plot_ssmi:&
  DO k=1,7                   
   print * ,' plot ssmi  '
    IF(INDCH(k,osensor+1).eq.1)then
    nplot = nplot + 1

    ymax = ysize(k,osensor+1)
    ymin = -ymax

    DO jj=1, ndays
      j = indx(jj)
      z1(jj) = RAD(j,k)
      z2(jj) = CRAD(j,k)
      z3(jj) = CRAD(j,k) + CSDV(j,k)
      z4(jj) = CRAD(j,k) - CSDV(j,k)
      IF ((z1(jj) < ymin) .OR. (z1(jj) > ymax)) PRINT *, 'out of ssmi range'
      IF ((z2(jj) < ymin) .OR. (z2(jj) > ymax)) PRINT *, 'out of ssmi range'
      IF ((z3(jj) < ymin) .OR. (z3(jj) > ymax)) PRINT *, 'out of ssmi range '
      IF ((z4(jj) < ymin) .OR. (z4(jj) > ymax)) PRINT *, 'out of ssmi range'

    ENDDO

    CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,xmin,xmax,ymin,ymax, &
                  z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),date,cstat(k,osensor+1),obs_plot)
  ENDIF
  ENDDO plot_ssmi  

! CALL PNEW('PAGE')

  CALL PSETC('SUBPAGE_FRAME','OFF')
  CALL PSETC('TEXT_MODE','POSITIONAL')
  CALL PSETR('TEXT_BOX_X_POSITION',xoffy)
  CALL PSETR('TEXT_BOX_Y_POSITION',py-2.0)
  CALL PSETR('TEXT_BOX_X_LENGTH',px-2.0*xoffy)
  CALL PSETR('TEXT_BOX_Y_LENGTH',0.7)
  CALL PSETC('TEXT_BORDER','OFF')
  CALL PSETI('TEXT_LINE_COUNT',1)
! CALL PSETC('TEXT_LINE_1',main_title)
! CALL PSETC('TEXT_COLOUR','BLACK')
! CALL PTEXT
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
! CALL PNEW('SUBPAGE')


  nplot = 0
endif

if( isensor == 4      ) then
plot_amsub:&
  DO k=1,5                           
    IF(INDCH(k,osensor+1).eq.1)then
    nplot = nplot + 1
!   IF (nplot == 5) nplot = 8      ! Jump to next column for SSU

    ymax = ysize(k,osensor+1)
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

    CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,xmin,xmax,ymin,ymax, &
                  z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),date,cstat(k,osensor+1) , obs_plot)
  ENDIF
  ENDDO plot_amsub  

  nplot = nplot + 1
endif

!  Plot number of observations
! nplot = nplot + 1
  nplot  = 14 


! CALL PSETC('SUBPAGE_FRAME','ON')
  CALL PRESET('TEXT_MODE')
  CALL PNEW('SUBPAGE')
  DO jj=1, ndays
    j = indx(jj)
    z1(jj) = REAL(ntotal(j))
  ENDDO
  ymin = 0.0
  ymax = 6000.
  if(isat < 200 )ymax=30000
  obs_plot=.false.
  CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,xmin,xmax,ymin,ymax, &
                z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),date,'TOT',obs_plot)

!  Plot number of observations
! nplot = nplot + 1
! DO jj=1, ndays
!   j = indx(jj)
!   z1(jj) = REAL(nhirs(j))
! ENDDO
! ymin = 0.0
! ymax = 5000. 
! if(ibsel.lt.6)ymax=5000.
! CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,xmin,xmax,ymin,ymax, &
!               z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),date,'HIR',obs_plot)

!  Plot number of observations
! nplot = nplot + 1
! DO jj=1, ndays
!   j = indx(jj)
    z1(jj) = REAL(nmsu (j))
! ENDDO
! ymin = 0.0
  ymax = 5000.
! if(ibsel.lt.6)ymax=5000.
! CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,xmin,xmax,ymin,ymax, &
!               z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),date,'MSU',obs_plot)

!  Plot number of observations
! nplot = nplot + 1
! DO jj=1, ndays
!   j = indx(jj)
!  z1(jj) = REAL(namsua(j))
! ENDDO
! ymin = 0.0
! ymax = 15000.
! if(ibsel.lt.6)ymax=5000.
! CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,xmin,xmax,ymin,ymax, &
!               z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),date,'AUA',obs_plot)
! nplot = nplot + 1
! DO jj=1, ndays
!   j = indx(jj)
!   z1(jj) = REAL(namsub(j))
! ENDDO
! ymin = 0.0
! ymax = 5000.
! if(ibsel.lt.6)ymax=5000.
! CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,xmin,xmax,ymin,ymax, &
!               z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),date,'AUB',obs_plot)

!  Plot fraction rejected by 1DVAR
! nplot = nplot + 1
! DO jj=1, ndays
!   j = indx(jj)
!   z1(jj) = 0. !pfail(j)
! ENDDO
! z2 = 0.0
! z3 = 0.0
! z4 = 0.0
! ymin = 0.0
! ymax = 15.0
! if(ibsel.lt.6 ) ymax=20.0
! CALL SUB_PLOT(xpos(nplot),ypos(nplot),base,ndays,xmin,xmax,ymin,ymax, &
!               z1(1:ndays),z2(1:ndays),z3(1:ndays),z4(1:ndays),date,'REJ',obs_plot)

  CALL PNEW('PAGE')

  CALL PCLOSE

  END PROGRAM CTREND


  SUBROUTINE SUB_PLOT(xpos,ypos,base,ndays,xmin,xmax,ymin,ymax,z1,z2,z3,z4,date,title,obs_plot)

  IMPLICIT NONE

  INTEGER, INTENT(IN) :: ndays
  REAL,    INTENT(IN) :: xpos,ypos,ymin,ymax,base,xmin,xmax
  CHARACTER(LEN=3),       INTENT(IN) :: title
  INTEGER i
  REAL, DIMENSION(ndays), INTENT(IN) :: z1, z2, z3, z4, date

  REAL :: tick, zz1(ndays), zz2(ndays)

  LOGICAL, INTENT(IN) :: obs_plot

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
  CALL PSETR('AXIS_TICK_INTERVAL', .5)

  CALL PSETC('AXIS_LINE','ON')
  CALL PSETI('AXIS_LINE_THICKNESS',4)
  CALL PSETI('AXIS_TICK_THICKNESS',4)
  CALL PSETC('AXIS_TITLE','OFF')

  CALL PAXIS

  tick = 1.0                                       ! Axes Y
  IF (ymax <  1.0) tick = .5 
  IF (ymax == 1.0) tick = 1.0
  IF (ymax > 6.0) tick = 2
  IF (ymax > 20.0) THEN
    tick = 20.0
    CALL PSETC('AXIS_TICK_LABEL_FORMAT','(I6)')
  ENDIF
  IF (ymax > 500.0) THEN
!    tick = REAL(NINT(EXP(INT(LOG(ymax)/LOG(10.0))*LOG(10.0))))
!   tick = 1000.  
!   CALL PSETC('AXIS_TICK_LABEL_FORMAT','(I7)')
! ENDIF
! IF (ymax > 500.0) THEN
!    tick = REAL(NINT(EXP(INT(LOG(ymax)/LOG(10.0))*LOG(10.0))))
    tick = ymax/4
    CALL PSETC('AXIS_TICK_LABEL_FORMAT','(I7)')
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
  CALL PSETR('AXIS_TITLE_HEIGHT',0.3)
  CALL PSETC('AXIS_TITLE_QUALITY','LOW')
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
  CALL PGRAPH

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
  CALL PGRAPH

  CALL PSETC('GRAPH_CURVE_METHOD','STRAIGHT')
  CALL PSETC('GRAPH_LINE_STYLE','DOT')
  CALL PSET1R('GRAPH_CURVE_X_VALUES',date,ndays)
  CALL PSET1R('GRAPH_CURVE_Y_VALUES',z4,ndays)
  CALL PSETI('GRAPH_LINE_THICKNESS',4)
  CALL PSETC('GRAPH_LINE_COLOUR','RED')
  CALL PSETC('GRAPH_SYMBOL','OFF')
  CALL PGRAPH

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
