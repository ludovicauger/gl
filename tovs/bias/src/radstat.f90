  PROGRAM RADSTAT

! PROGRAM TO COMPUTE RADIANCE DEPARTURE STATISTICS  

  IMPLICIT NONE

  REAL :: IBUF(176), MON, MINS

  REAL(KIND=8) :: BIAS(27,5) = 0.0, SDEV(27,5) = 0.0

  INTEGER :: NREC(27,5) = 0

  INTEGER :: IRETYP(27) = (/8,8,8,16,16,16,16,16,16,16,16,16,16,16, &
                            16,16,16,16,16,16,8,8,8,8,8,8,8/)

  INTEGER :: IND1(30) = (/1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6/)
  INTEGER :: IND2(6) = (/1,2,3,1,2,3/)

  INTEGER :: iret, id, iscan, i1, i2, isel, isel1, ioffs, ichan, isurf
  INTEGER :: num, kscpos

  REAL :: sec, hr, day, yr, rlat, rlon, stemp

  REAL :: slat, slon, elat, elon 

  INTEGER :: IRETSEL, ISATSEL, ISURFSEL, ISCANSEL
  
!  INTEGER :: ISURFDEF(27) = (/0,0,0,1,1,1,1,1,1,1,1,0,1,1,1,1,1,1,1,1,1,1,1,0,0,0,0/)

  NAMELIST /INPUTS/ slat, slon, elat, elon, IRETSEL, ISATSEL, ISURFSEL, ISCANSEL

  OPEN(20,FORM='UNFORMATTED')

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
! PRINT *,' Surface type? (-1=DEFAULT,0=land,1=sea+ice,2=sea only,3=ice only)'
! PRINT *,' Scan position? (1-18; 0 for all) '

  20 CONTINUE

  IF (IRETSEL > 0) IRETYP(1:27) = IRETSEL
       
loop1:&
  DO
    READ(20,END=99,ERR=99) IBUF                     ! Read array           

    iret = INT(IBUF(12))                     ! clear/cloudy
    num = INT(IBUF(1))                       ! construct array
    id = INT(IBUF(2))                        ! sat id
    rlat = IBUF(3)                           ! lat
    rlon = IBUF(4)                           ! long
    yr = IBUF(5)                             ! year
    mon = IBUF(6)                            ! month
    day = IBUF(7)                            ! day
    hr = IBUF(8)                             ! hr
    mins = IBUF(9)                           ! min
    sec = IBUF(10)                           ! sec
    iscan = INT(IBUF(11))                    ! sat location (nadir angle)
    I1 = IND1(MOD(ISCAN,1000)/10)
    I2 = IND2(MOD(ISCAN,10))
    KSCPOS = (I1-1)*3 + I2
    iret = INT(IBUF(12))                     ! clear/cloudy
    isurf = INT(IBUF(13))                    ! land/sea
    stemp = IBUF(14)                         ! skin temp

    IF ((ISATSEL == 0) .OR. (ISATSEL == ID)) THEN
      IF ((RLAT > SLAT) .AND. (RLAT < ELAT) .AND. (RLON > SLON) .AND. (RLON < ELON)) THEN
        IF ((ISCANSEL == 0) .OR. (ISCANSEL == KSCPOS)) THEN
          IF (ISURFSEL > 1) THEN
            IF ((isurf == 1) .AND. (stemp < 271.45)) isurf = 3
            IF ((isurf == 1) .AND. (stemp >= 271.45)) isurf = 2
          ENDIF
            DO isel=1, 5
              ioffs = 14 + isel*27
              DO ichan=1, 27                     !.. compute mean rad departures
               IF ((isurfsel == -1).OR.(isurf == isurfsel)) THEN
                IF (IRETSEL == 0) THEN
                  IF ((IRETYP(ichan) <= iret) .AND. (IBUF(ichan+ioffs) > -90.0)) THEN
                    NREC(ichan,isel) = NREC(ichan,isel) + 1
                    BIAS(ichan,isel) = BIAS(ichan,isel) + DBLE(IBUF(ichan+ioffs))
                    SDEV(ichan,isel) = SDEV(ichan,isel) + &
                                       DBLE(iBUF(ichan+ioffs)*IBUF(ichan+ioffs))
                  ENDIF
                ELSE
                  IF ((IRETYP(ichan) == iret) .AND. (IBUF(ichan+ioffs) > -90.)) THEN
                    NREC(ichan,isel) = NREC(ichan,isel) + 1
                    BIAS(ichan,isel) = BIAS(ichan,isel) + DBLE(IBUF(ichan+ioffs))
                    SDEV(ichan,isel) = SDEV(ichan,isel) + &
                                       DBLE(IBUF(ichan+ioffs)*IBUF(ichan+ioffs))
                  ENDIF
                ENDIF
               ENDIF
              ENDDO
            ENDDO
        ENDIF
      ENDIF
    ENDIF
  ENDDO loop1

! WRITE OUT RESULTS FOR PLOTTING     

  99 CONTINUE

  CLOSE(20)

  DO isel=1, 5
    DO ichan=1, 27
!     IF (isel == 1) THEN
!       WRITE(6,*) 'CHANNEL ', ichan,' NUMBER OF OBS = ', NREC(ichan,isel)
!     ENDIF
      isel1 = MIN(isel,2)
      IF (NREC(ichan,isel1) > 0 .AND. NREC(ichan,isel) > 0) THEN
        BIAS(ichan,isel) = BIAS(ichan,isel)/DBLE(NREC(ichan,isel))
        SDEV(ichan,isel) = SDEV(ichan,isel)/DBLE(NREC(ichan,isel)) - &
                           BIAS(ichan,isel)*BIAS(ichan,isel)
        SDEV(ichan,isel) = DSQRT(DMAX1(SDEV(ichan,isel),0.0D0))
        IF (BIAS(ichan,isel) < -98.0) BIAS(ichan,isel) = 0.0
      ELSE
        BIAS(ichan,isel) = 0.0
        SDEV(ichan,isel) = 0.0
      ENDIF
    ENDDO
  ENDDO

  OPEN(10,FORM='FORMATTED')
  OPEN(11,FORM='FORMATTED')

  DO ichan=1, 27
    WRITE(10,200) ichan, BIAS(ichan,1:5)
    WRITE(11,200) ichan, SDEV(ichan,1:5)
  ENDDO  
  200 FORMAT(1X,i2,5(1X,F6.2))

  WRITE(10,210) isatsel, iretsel, isurfsel, iscansel, slat, elat, slon, elon            
  WRITE(11,210) isatsel, iretsel, isurfsel, iscansel, slat, elat, slon, elon    
  210 FORMAT(1X,' Sat id=',I3,' Ret type=',I2,' Surf Type=',I2,' Scan pos=',I2,/,&
             ' Slat=',F6.2,' Elat=',F6.2,' Slon=',F7.2,' Elon=',F7.2)   

  DO ichan=1, 27
    WRITE(10,220) ichan, NREC(ichan,2)   
    WRITE(11,220) ichan, NREC(ichan,2) 
  ENDDO
  220 FORMAT(1X,' Chan=',I2,' Number of 3DVAR obs=',I6)      

  CLOSE(10)
  CLOSE(11)

  STOP 
  END PROGRAM RADSTAT
