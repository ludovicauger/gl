  PROGRAM RADSTAT_1DVAR

  USE RAD_BIAS

! PROGRAM TO COMPUTE 1DVAR RADIANCE DEPARTURE STATISTICS  

  IMPLICIT NONE

  TYPE(BIAS) :: tovs

  REAL :: MON, MINS

  REAL(KIND=LONG) :: RBIAS(max_channels,2) = 0.0, SDEV(max_channels,2) = 0.0

  INTEGER :: NREC(max_channels) = 0

  INTEGER :: IRETYP(max_channels) = (/8,8,8,16,16,16,16,16,16,16,16,16,16,16, &
                            16,16,16,16,16,16,8,8,8,8,8,8,8/)

  INTEGER :: IND1(30) = (/1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6/)
  INTEGER :: IND2(6) = (/1,2,3,1,2,3/)

  INTEGER :: iret, id, iscan, isel, ichan, isurf, ierr
  INTEGER :: kscpos

  REAL(KIND=LONG) :: ucb,ccb

  REAL :: sec, hr, day, yr, rlat, rlon, stemp

  REAL :: slat, slon, elat, elon 

  INTEGER :: IRETSEL, ISATSEL, ISURFSEL, ISCANSEL

  NAMELIST /INPUTS/ slat, slon, elat, elon, IRETSEL, ISATSEL, ISURFSEL, ISCANSEL

! PRINT *,' '
! PRINT *,'             Selection criteria '
! PRINT *,'             ================== '
! PRINT *,' '

! PRINT *,' slat,slon,elat,elon? '

  READ(5,INPUTS,END=20)

! WRITE(6,10)
! 10 FORMAT(' Default ret type (HIRS clear/partly cloudy, MSU All)',&
!           /,'(0) or only Clear (32), Partly Cloudy (16) or Cloudy (8)?' )
! PRINT *,' sat id? (e.g. 202) or if both (0)'
! PRINT *,' Surface type? (0=land,1=sea+ice,2=sea only,3=ice only)'
! PRINT *,' Scan position? (1-18; 0 for all) '

  20 CONTINUE

  IF (IRETSEL > 0) IRETYP(1:24) = IRETSEL
       
  CALL OPEN_BIAS(UNIT=20)

loop1:&
  DO
    CALL READ_BIAS(UNIT=20,RADS=tovs,IERR=ierr)
    IF (ierr /= 0) EXIT loop1

    iret = tovs%proc_flag                    ! clear/cloudy
    id   = tovs%sat_no                       ! sat id
    rlat = tovs%lat                          ! lat
    rlon = tovs%long                         ! long
    yr   = tovs%year                         ! year
    mon  = tovs%month                        ! month
    day  = tovs%day                          ! day
    hr   = tovs%hour                         ! hr
    mins = tovs%min                          ! min
    sec  = tovs%sec                          ! sec
    KSCPOS = tovs%scan_pos                   ! sat location (nadir angle)
    isurf = tovs%land                        ! land/sea
    stemp = tovs%T_skin                      ! skin temp

    IF (((ISATSEL == 0) .OR. (ISATSEL == ID)) .AND. &
        ((RLAT > SLAT) .AND. (RLAT < ELAT) .AND. (RLON > SLON) .AND. (RLON < ELON)) .AND. &
        ((ISCANSEL == 0) .OR. (ISCANSEL == KSCPOS))) THEN
      IF (ISURFSEL > 1) THEN
        IF ((isurf == 1) .AND. (stemp < 271.45)) isurf = 3
        IF ((isurf == 1) .AND. (stemp >= 271.45)) isurf = 2
      ENDIF
      IF (isurf == ISURFSEL) THEN
        DO ichan=1, max_channels                     !.. compute mean rad departures
          IF (IRETSEL == 0) THEN
            IF ((IRETYP(ichan) <= iret) .AND. (ABS(tovs%deviation(ichan)) < 90.0)) THEN
              NREC(ichan) = NREC(ichan) + 1
              ucb = REAL(tovs%deviation(ichan),LONG)
              ccb = REAL(tovs%deviation(ichan)-tovs%bias_corr(ichan),LONG)
              RBIAS(ichan,1) = RBIAS(ichan,1) + ucb
              RBIAS(ichan,2) = RBIAS(ichan,2) + ccb
              SDEV(ichan,1) = SDEV(ichan,1) + ucb*ucb
              SDEV(ichan,2) = SDEV(ichan,2) + ccb*ccb
            ENDIF
          ELSE
            IF ((IRETYP(ichan) == iret) .AND. (ABS(tovs%deviation(ichan)) < 90.0)) THEN
              NREC(ichan) = NREC(ichan) + 1
              ucb = REAL(tovs%deviation(ichan),LONG)
              ccb = REAL(tovs%deviation(ichan)-tovs%bias_corr(ichan),LONG)
              RBIAS(ichan,1) = RBIAS(ichan,1) + ucb
              RBIAS(ichan,2) = RBIAS(ichan,2) + ccb
              SDEV(ichan,1) = SDEV(ichan,1) + ucb*ucb
              SDEV(ichan,2) = SDEV(ichan,2) + ccb*ccb
            ENDIF
          ENDIF
        ENDDO
      ENDIF
    ENDIF
  ENDDO loop1

! WRITE OUT RESULTS FOR PLOTTING     

  99 CONTINUE

  CALL CLOSE_BIAS(UNIT=20)

  DO isel=1, 2
    DO ichan=1, max_channels
!     IF (isel == 1) THEN
!       WRITE(6,*) 'CHANNEL ', ichan,' NUMBER OF OBS = ', NREC(ichan)
!     ENDIF
      IF (NREC(ichan) > 0) THEN
        RBIAS(ichan,isel) = RBIAS(ichan,isel)/REAL(NREC(ichan),LONG)
        SDEV(ichan,isel) = SDEV(ichan,isel)/REAL(NREC(ichan),LONG) - &
                           RBIAS(ichan,isel)*RBIAS(ichan,isel)
        SDEV(ichan,isel) = SQRT(MAX(SDEV(ichan,isel),0.0_LONG))
        IF (RBIAS(ichan,isel) < -98.0) RBIAS(ichan,isel) = 0.0
      ELSE
        RBIAS(ichan,isel) = 0.0
        SDEV(ichan,isel) = 0.0
      ENDIF
    ENDDO
  ENDDO

  OPEN(10,FORM='FORMATTED')
  OPEN(11,FORM='FORMATTED')

  DO ichan=1, max_channels
    WRITE(10,200) ichan, RBIAS(ichan,1:2)
    WRITE(11,200) ichan, SDEV(ichan,1:2)
  ENDDO  
  200 FORMAT(1X,i2,5(1X,F6.2))

  WRITE(10,210) isatsel, iretsel, isurfsel, iscansel, slat, elat, slon, elon            
  WRITE(11,210) isatsel, iretsel, isurfsel, iscansel, slat, elat, slon, elon    
  210 FORMAT(1X,' Sat id=',I3,' Ret type=',I2,' Surf Type=',I1,' Scan pos=',I2,/,&
             ' Slat=',F6.2,' Elat=',F6.2,' Slon=',F7.2,' Elon=',F7.2)   

  DO ichan=1, max_channels
    WRITE(10,220) ichan, NREC(ichan)   
    WRITE(11,220) ichan, NREC(ichan) 
  ENDDO
  220 FORMAT(1X,' Chan=',I2,' Number of 3DVAR obs=',I6)      

  CLOSE(10)
  CLOSE(11)

  STOP 
  END PROGRAM RADSTAT_1DVAR
