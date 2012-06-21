  PROGRAM BIASSELE
 
  USE MOD_RAD_BIAS_1C

! BIASSELE - TO SELECT DATA FOR BIAS CORRECTION PROGRAMS.

! PURPOSE.
! --------

! INTERFACE.
! ----------
! MAIN PROGRAM

! METHOD.
! -------

! EXTERNALS.
! ----------

! REFERENCE.
! ----------

! AUTHOR.
! -------

! MODIFICATIONS.
! --------------
! CONVERSION TO F90 B.A.HARRIS 13/12/96.

  IMPLICIT NONE

  INTEGER, PARAMETER :: JPNY=17
  INTEGER, PARAMETER :: JPNX=3
  INTEGER, PARAMETER :: JPYEIG=17
  INTEGER, PARAMETER :: JPXEIG=3
  INTEGER, PARAMETER :: JPBUF=75
  INTEGER, PARAMETER :: JPCHAN=24
  INTEGER, PARAMETER :: JPSCAN=18
  INTEGER, PARAMETER :: JPVEC=2*JPCHAN

  TYPE(BIAS)   :: tovs

  INTEGER :: NSEL(5,2) = 0, MSEL(5,2) = 0, KSEL(5,2) = 0

  INTEGER :: NSUM = 0, MSUM = 0, KSUM = 0
  INTEGER :: ierr, J, NBUF, JBAND, JLAND, count

  INTEGER :: ISAT, ISURF=1                 ! Namelist
  INTEGER :: ISEL(5) = (/1,3,4,1,1/)
! INTEGER :: ISEL(5) = (/1,4,10,2,2/)
  REAL ::   KEYIN,KEY(1000000)
  INTEGER :: ISKIP,IKEY,I
  NAMELIST /INPUTS/ ISAT, ISURF, ISEL            ! ISURF=1 : sea only
                                                   ! ISURF=2 : land + sea
                                                   ! ISURF=3 : land only
  print * ,' start cycle_biassele_1c thin aqua '
  READ(5,INPUTS,END=100)

  100  CONTINUE

  IF ((ISURF < 1) .OR. (ISURF > 3)) THEN
    PRINT *, 'BAD ISURFACE FLAG'
    STOP 777
  ENDIF

  CALL OPEN_BIAS(UNIT=10)                             ! Open input file

  CALL OPEN_BIAS(UNIT=11,MODE='NEW')                  ! Open output file

  NBUF = JPBUF
  count=0
  IKEY =1
  KEY(1)=9999
readloop:&
  DO
    CALL READ_BIAS(UNIT=10,RADS=tovs,IERR=ierr)                       ! Read in data
    IF (ierr /= 0) EXIT readloop
    IF (tovs%sat_no /= ISAT) THEN
      PRINT *, 'SATELLITE MISMATCH IN BIASPREP FILE'
      PRINT *, 'NAMELIST ID = ', ISAT
      PRINT *, 'BIASPREP ID = ', tovs%sat_no
      STOP 777
    ENDIF
    ISKIP=0
    NSUM = NSUM + 1
    JBAND = INT(tovs%lat/30.000001) + 3
    JLAND = tovs%land + 1
    NSEL(JBAND,JLAND) = NSEL(JBAND,JLAND) + 1

    IF(tovs%sat_no == 222 )THEN

      KEYIN=tovs%lat+tovs%long
       ISKIP=0
       DO I=1,IKEY
         IF(abs(KEYIN-KEY(I)) == 0.0   ) ISKIP=1
         IF(abs(KEYIN-KEY(I)) == 0.0 )  cycle
         if(tovs%lat < 0. .and. tovs%lat > .01 )print *, ISKIP,tovs%lat,tovs%long,KEYIN,IKEY
       ENDDO

       IF( ISKIP == 0 )THEN
         IKEY=IKEY+1
         KEY(IKEY)=KEYIN
       ENDIF    
    ENDIF    

    IF (count < 2  ) THEN
      CALL PRINT_BIAS(tovs)
    IF(ISKIP == 1 )EXIT readloop
      count = count + 1
    ENDIF

    IF ( ((JLAND == 2) .AND. (ISURF == 1)) .OR. &        ! sea only
                             (ISURF == 2)  .OR. &        ! land + sea
         ((JLAND == 1) .AND. (ISURF == 3)) ) THEN        ! land only

      IF (tovs%proc_flag /= n_star .and.  ISKIP == 0) THEN
        KSEL(JBAND,JLAND) = KSEL(JBAND,JLAND) + 1
        KSUM = KSUM + 1
        IF (MOD(NSEL(JBAND,JLAND),ISEL(JBAND)) == 0) THEN
!            (  ((tovs%hour >= 21) .OR. (tovs%hour <= 2)) .OR. &
!               ((tovs%hour >= 9) .AND. (tovs%hour <= 14)) ) ) THEN
!            (  ((tovs%hour >= 3) .AND. (tovs%hour <= 8)) .OR. &
!               ((tovs%hour >= 15) .AND. (tovs%hour <= 20)) ) ) THEN
          MSEL(JBAND,JLAND) = MSEL(JBAND,JLAND) + 1
          IF(ISKIP == 0 )MSUM = MSUM + 1
          IF(ISKIP == 0 )CALL WRITE_BIAS(UNIT=11,RADS=tovs)
        ENDIF
      ENDIF
    ENDIF
  ENDDO readloop

  CALL CLOSE_BIAS(UNIT=10)
  CALL CLOSE_BIAS(UNIT=11)

  WRITE (6,271) NSUM
  WRITE (6,270) NSEL
  270 FORMAT (/1X,5I10/1X,5I10//1X,5I10/1X,5I10)
  271 FORMAT (/1X,'INPUT RECORDS   ',I10)

  print * ,' non dup rec ',ikey
  WRITE (6,273) KSUM
  WRITE (6,270) KSEL
  273 FORMAT (/1X,'SELECTED RECORDS   ',I10)

  WRITE (6,272) MSUM
  WRITE (6,270) MSEL
  272 FORMAT (/1X,'OUTPUT RECORDS   ',I10)

  print * ,' end   cycle_biassele_1c '
  STOP
  END PROGRAM BIASSELE
