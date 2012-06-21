  PROGRAM BIASSELE

  USE RAD_BIAS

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
! J.R.EYRE       *ECMWF*      22/05/91.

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

  INTEGER :: NSEL(5,2,2) = 0, MSEL(5,2,2) = 0, KSEL(5,2,2) = 0

  INTEGER :: NSUM = 0, MSUM = 0, KSUM = 0
  INTEGER :: ierr, J, JSAT, NBUF, JBAND, JLAND, count

  INTEGER :: ISAT1, ISAT2              ! Namelist
  INTEGER :: ISEL(5) = (/1,3,4,1,1/)

  NAMELIST /INPUTS/ ISAT1, ISAT2, ISEL

  READ(5,INPUTS,END=100)

  100  CONTINUE

  CALL OPEN_BIAS(UNIT=10)                             ! Open input file

  CALL OPEN_BIAS(UNIT=11,MODE='NEW')                  ! Open output file

  NBUF = JPBUF

readloop:&
  DO
    CALL READ_BIAS(UNIT=10,RADS=tovs,IERR=ierr)                       ! Read in data
    IF (ierr /= 0) EXIT readloop
    IF (tovs%sat_no == ISAT2) THEN
      JSAT = 1
    ELSE
      IF (tovs%sat_no == ISAT1) THEN
        JSAT=2
      ELSE
        STOP 777
      ENDIF
    ENDIF
    NSUM = NSUM + 1
    JBAND = INT(tovs%lat/30.000001) + 3
    JLAND = tovs%land + 1
    NSEL(JBAND,JLAND,JSAT) = NSEL(JBAND,JLAND,JSAT) + 1
    IF (JLAND == 2) THEN
      IF (tovs%proc_flag /= n_star) THEN
        KSEL(JBAND,JLAND,JSAT) = KSEL(JBAND,JLAND,JSAT) + 1
        KSUM = KSUM + 1
        IF (MOD(NSEL(JBAND,JLAND,JSAT),ISEL(JBAND)) == 0) THEN
          MSEL(JBAND,JLAND,JSAT) = MSEL(JBAND,JLAND,JSAT) + 1
          MSUM = MSUM + 1
!         IF (count < 100) THEN
!          CALL PRINT_BIAS(tovs)
!           count = count + 1
!         ENDIF
          CALL WRITE_BIAS(UNIT=11,RADS=tovs)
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

  WRITE (6,273) KSUM
  WRITE (6,270) KSEL
  273 FORMAT (/1X,'SELECTED RECORDS   ',I10)

  WRITE (6,272) MSUM
  WRITE (6,270) MSEL
  272 FORMAT (/1X,'OUTPUT RECORDS   ',I10)

  STOP
  END PROGRAM BIASSELE
