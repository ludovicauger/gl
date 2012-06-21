  PROGRAM BIASSCAN

  USE RAD_BIAS

! BIASSCAN - TO CALCULATE TOVS SCAN BIAS CORRECTIONS.

! PURPOSE.
! --------
! TO CALCULATE SCAN BIAS CORRECTIONS
! FOR TOVS USING MEASURED MSU BRIGHTNESS TEMPS

! INTERFACE.
! ----------
! MAIN PROGRAM

! METHOD.
! -------
! SEE REFERENCES.

! EXTERNALS.
! ----------
! NONE

! REFERENCE.
! ----------
! NOT YET AVAILABLE.

! AUTHOR.
! -------
! J.R.EYRE       *ECMWF*        13/05/93.

! MODIFICATIONS.
! --------------
! CONVERSION TO F90 B.A.HARRIS 13/12/96.
! Added ICH8 to input R. Saunders 8/1/98
  IMPLICIT NONE

  INTEGER, PARAMETER :: JPNY=20
  INTEGER, PARAMETER :: JPNX=10
  INTEGER, PARAMETER :: JPBUF=75
  INTEGER, PARAMETER :: JPCHAN=27
  INTEGER, PARAMETER :: JPVEC=2*JPCHAN
  INTEGER, PARAMETER :: JPSCAN=18

  TYPE(BIAS) :: tovs

  INTEGER :: NSEL(10) = 0, IREJ8(21) = 0
  INTEGER :: NSCAN(JPSCAN), NSCANCLD(JPSCAN)

  REAL(KIND=LONG) :: VMEAN(JPVEC) = 0.0
  REAL(KIND=LONG) :: VSTD(JPVEC) = 0.0 
  REAL(KIND=LONG) :: VEC(JPVEC), VMN(JPVEC), VSTD0(JPVEC)
  REAL(KIND=LONG) :: XX(JPSCAN), AA(JPCHAN), BB(JPCHAN)
  REAL(KIND=LONG) :: VM(JPVEC), VMXX(JPVEC), SXX(JPVEC), SXX2(JPVEC)
  REAL(KIND=LONG) :: VMNSC(JPVEC,JPSCAN), VSTDSC(JPVEC,JPSCAN), VMNRL(JPVEC,JPSCAN)

  CHARACTER(LEN=10) :: LABSEL(10) = (/' WRONG SAT','  PATH 2+3','      LAND', &
                                      '  ROGUE TB',' ROGUE DTB','  BAD CH10', &
                                      '  OUTLIERS','          ','          ', &
                                      '      GOOD'/)

  INTEGER :: IOFF1 = 48, IOFF2 = 21
  INTEGER :: JMASK = 0                           ! 0=NOMASK, 1=MASK

  REAL(KIND=LONG) :: VMAX = 350.0, VMIN = 150.0, VDMAX = 20.0, FAC = 3.0
  REAL(KIND=LONG) :: RE = 6370.0, HSAT = 850.0, PI = 3.141592654_LONG

  INTEGER :: IR, IOFF, IBIN, ierr
  INTEGER :: J, JV, JCOUNT, JBOX, JMINI, JSCAN, JS
  INTEGER :: NTOT, path

  INTEGER :: JVEC = JPVEC
  INTEGER :: NBUF = JPBUF
  INTEGER :: NCHAN = JPCHAN
  INTEGER :: KSCAN = JPSCAN

  REAL(KIND=8) :: A, DEN, VMN0

  LOGICAL :: LICE, rej_path

  INTEGER :: ISAT                                   ! Namelist
  LOGICAL :: RTOVS = .FALSE.
  INTEGER :: IP = 1                                 ! Numbers of paths
  INTEGER :: NP(3) = (/32,16,8/)                    ! 32=CLEAR, 16=N*, 8=CLOUDY
  INTEGER :: IXREG(JPNX) = (/49,50,51,0,0,0,0,0,0,0/) ! Predictors
  INTEGER :: IYREG(JPNY) = (/1,2,3,4,5,6,7,8,10,11,12,13,14,15,22,23,24,25,26,27/)
  INTEGER :: NX = JPNX
  INTEGER :: NY = JPNY
  INTEGER :: ICH8      ! Tovs window channel for cloud check
  INTEGER :: QC = 2                                 ! 2=full QC, 1=cloudy QC, 0=no QC
  CHARACTER(LEN=12) :: CLD_TYPE = 'CLEAR       '
  REAL(KIND=LONG)   :: VDLL8 = -8.0, VDHL8 = 8.0              ! Limits on window chan diffs
  NAMELIST /INPUTS/ ISAT,RTOVS,IP,NP,NX,IXREG,NY,IYREG,QC,CLD_TYPE,VDHL8,VDLL8,ICH8

!------------------------------------------------------------------------------
!       1.   SETUP.
!            -----

  READ(5,INPUTS,END=100)

  100 CONTINUE

! OPEN INPUT FILE:INPUT DATA FROM SELECT
  CALL OPEN_BIAS(UNIT=10)

! OPEN OUTPUT FILE:SCAN BIASES
  OPEN(12,FORM='UNFORMATTED')

  WRITE (6,110) CLD_TYPE, ISAT
  110 FORMAT(1X,A12,' SOUNDINGS,  SATELLITE ID : ', I5)

  DO J=1, KSCAN
    A = 5.4*ABS(J-9.5)*PI/180.
    XX(J) = 1.0/COS(ASIN(SIN(A)*(RE+HSAT)/RE)) - 1.0
  ENDDO

!------------------------------------------------------------------------------
!       2.   READ IN DATA, Q.C., CALC MEANS AND VARIANCES.
!            ---- -- ----- ----- ---- ----- --- ---------

  200 CONTINUE

loop1:&
  DO
    CALL READ_BIAS(RADS=tovs,IERR=ierr)              ! Read in data
    IF (ierr /= 0) EXIT loop1

    IF (RTOVS) tovs%scan_pos = GET_SCAN_RTOVS(NINT(tovs%header(13)))

    VEC(1:NCHAN) = tovs%deviation(1:NCHAN)
    VEC(1+NCHAN:2*NCHAN) = tovs%brig_temp(1:NCHAN)

    IF (QC /= 0) THEN
      LICE = .FALSE.
      IF (((VEC(NCHAN+8)-VEC(8)) <= (-1.7+273.16)) .AND. (tovs%land == 1)) LICE = .TRUE.
    ENDIF

!   Q.C.

    IF (tovs%sat_no /= ISAT) THEN                           ! Reject wrong satellite
      NSEL(1) = NSEL(1) + 1
      CYCLE loop1
    ENDIF

    rej_path = .TRUE.
    DO path=1, IP
      IF (tovs%proc_flag == NP(path)) THEN                            ! Reject path
        rej_path = .FALSE.
        EXIT
      ENDIF
    ENDDO
    IF (rej_path) THEN
      NSEL(2) = NSEL(2) + 1
      CYCLE loop1
    ENDIF

    IF (QC /= 0) THEN

      IF (tovs%land /= 1) THEN                             ! Reject land
        NSEL(3) = NSEL(3) + 1
        CYCLE loop1
      ENDIF

      DO J=1, NX                                               ! Reject silly values
        JV = IXREG(J)
        IF ((VEC(JV) > VMAX) .OR. (VEC(JV) < VMIN)) THEN
          NSEL(4) = NSEL(4) + 1
          CYCLE loop1
        ENDIF
      ENDDO
      DO J=1, NY
        JV = IYREG(J)
        IF (ABS(VEC(JV)) > VDMAX) THEN
          NSEL(5) = NSEL(5) + 1
          CYCLE loop1
        ENDIF
      ENDDO

      IBIN = MAX(1,MIN(21,(NINT(VEC(ICH8))+11)))               ! Reject bad channel 8
      IREJ8(IBIN) = IREJ8(IBIN) + 1
      IF ((QC == 2) .AND. ((VEC(ICH8) > VDHL8) .OR. (VEC(ICH8) < VDLL8))) THEN
        NSEL(6) = NSEL(6) + 1
        CYCLE loop1
      ENDIF

    ENDIF

    NSEL(10) = NSEL(10) + 1                                  ! Good data
    VMEAN(1:JVEC) = VMEAN(1:JVEC) + VEC(1:JVEC)
    VSTD(1:JVEC) = VSTD(1:JVEC) + VEC(1:JVEC)*VEC(1:JVEC)

  ENDDO loop1


  265 CONTINUE            ! MEANS AND STANDARD DEVIATIONS

  CALL REWIND_BIAS(UNIT=10)

  WRITE (6,270) LABSEL,NSEL
  270 FORMAT (/1X,'NUMBER OF DATA REJECTED/ACCEPTED'/1X,10A10/1X,10I10)

  VMEAN(1:JVEC) = VMEAN(1:JVEC)/NSEL(10)
  VSTD(1:JVEC) = VSTD(1:JVEC)/NSEL(10) - VMEAN(1:JVEC)**2
  VSTD(1:JVEC) = SQRT(MAX(0.0_LONG,VSTD(1:JVEC)))

  VMN(1:NCHAN) = VMEAN(1:NCHAN)
  VSTD0(1:NCHAN) = VSTD(1:NCHAN)

  WRITE (6,288)
  288 FORMAT (/1X,'FIRST PASS: MEANS AND STANDARD DEVIATIONS')

  DO J=1, NCHAN
    WRITE (6,289) J,VMEAN(J+NCHAN),VSTD(J+NCHAN), VMEAN(J),VSTD(J)
  ENDDO
  289 FORMAT (1X,I5,4F15.2)

!-------------------------------------------------------------------------------
!     3.   SECOND PASS THROUGH DATA, EXTRA Q.C.
!          ------ ---- ------- ----- ----- ----

  300 CONTINUE

  VMEAN = 0.0                                          ! Clear matrices
  VSTD = 0.0
  VM = 0.0
  VMXX = 0.0
  SXX = 0.0
  SXX2 = 0.0
  VMNSC = 0.0
  VSTDSC = 0.0
  NSEL = 0
  NSCAN = 0
  NTOT = 0

loop2:&
  DO
    CALL READ_BIAS(RADS=tovs,IERR=ierr)              ! Read in data
    IF (ierr /= 0) EXIT loop2

    IF (RTOVS) tovs%scan_pos = GET_SCAN_RTOVS(NINT(tovs%header(13)))

    VEC(1:NCHAN) = tovs%deviation(1:NCHAN) 
    VEC(1+NCHAN:2*NCHAN) = tovs%brig_temp(1:NCHAN)

    IF (QC /= 0) THEN
      LICE = .FALSE.
      IF (((VEC(NCHAN+8)-VEC(8)) <= (-1.7+273.16)) .AND. (tovs%land == 1)) LICE = .TRUE.
    ENDIF

!   Q.C.

    IF (tovs%sat_no /= ISAT) THEN                           ! Reject wrong satellite
      NSEL(1) = NSEL(1) + 1
      CYCLE loop2
    ENDIF

    rej_path = .TRUE.
    DO path=1, IP
      IF (tovs%proc_flag == NP(path)) THEN                   ! Reject path 
        rej_path = .FALSE.
        EXIT
      ENDIF
    ENDDO
    IF (rej_path) THEN
      NSEL(2) = NSEL(2) + 1
      CYCLE loop2
    ENDIF

    IF (QC /= 0) THEN

      IF (tovs%land /= 1) THEN                             ! Reject land
        NSEL(3) = NSEL(3) + 1
        CYCLE loop2
      ENDIF

      DO J=1, NX                                               ! Reject silly values
        JV = IXREG(J)
        IF ((VEC(JV) > VMAX) .OR. (VEC(JV) < VMIN)) THEN
          NSEL(4) = NSEL(4) + 1
          CYCLE loop2
        ENDIF
      ENDDO
      DO J=1, NY
        JV = IYREG(J)
        IF (ABS(VEC(JV)) > VDMAX) THEN
          NSEL(5) = NSEL(5) + 1
          CYCLE loop2
        ENDIF
      ENDDO

      IF ((QC == 2) .AND. ((VEC(ICH8) > VDHL8) .OR. (VEC(ICH8) < VDLL8))) THEN
        NSEL(6) = NSEL(6) + 1
        CYCLE loop2
      ENDIF

    ENDIF

    DO J=1, NY                                                 ! Reject outliers
      JV = IYREG(J)
      IF (ABS(VEC(JV)-VMN(JV)) > (VSTD0(JV)*FAC)) THEN
        NSEL(7) = NSEL(7) + 1
        CYCLE loop2
      ENDIF
    ENDDO

    NSEL(10) = NSEL(10) + 1                                  ! Good data
    VMEAN(1:JVEC) = VMEAN(1:JVEC) + VEC(1:JVEC)
    VSTD(1:JVEC) = VSTD(1:JVEC) + VEC(1:JVEC)*VEC(1:JVEC)

    JSCAN = tovs%scan_pos
    NSCAN(JSCAN) = NSCAN(JSCAN) + 1
    NTOT = NTOT + 1
    DO JV=1, NY
      J = IYREG(JV)
      VMNSC(J,JSCAN) = VMNSC(J,JSCAN) + VEC(J)
      VSTDSC(J,JSCAN) = VSTDSC(J,JSCAN) + VEC(J)*VEC(J)
      VM(J) = VM(J) + VEC(J)
      VMXX(J) = VMXX(J) + VEC(J)*XX(JSCAN)
      SXX(J) = SXX(J) + XX(JSCAN)
      SXX2(J) = SXX2(J) + XX(JSCAN)*XX(JSCAN)
    ENDDO

  ENDDO loop2

  365 CONTINUE                     ! MEANS AND STANDARD DEVIATIONS AND COVARIANCES

  CALL REWIND_BIAS(UNIT=10)

  WRITE (6,270) LABSEL,NSEL

  VMEAN(1:JVEC) = VMEAN(1:JVEC)/NSEL(10)
  VSTD(1:JVEC) = VSTD(1:JVEC)/NSEL(10) - VMEAN(1:JVEC)**2
  VSTD(1:JVEC) = SQRT(MAX(0.0_LONG,VSTD(1:JVEC)))

  DO J=1, JVEC
    VMNSC(J,1:KSCAN) = VMNSC(J,1:KSCAN)/NSCAN(1:KSCAN)
    VSTDSC(J,1:KSCAN) = VSTDSC(J,1:KSCAN)/NSCAN(1:KSCAN) - VMNSC(J,1:KSCAN)**2
    VSTDSC(J,1:KSCAN) = SQRT(MAX(0.0_LONG,VSTDSC(J,1:KSCAN)))
    VMN0=0.5*(VMNSC(J,9)+VMNSC(J,10))
    DO JS=1, KSCAN
      VMNRL(J,JS)=VMNSC(J,JS) - VMN0
    ENDDO
  ENDDO

  WRITE (6,388)
  388 FORMAT (/1X,'SECOND PASS: MEANS AND STANDARD DEVIATIONS')
  DO J=1, NCHAN
    WRITE (6,289) J, VMEAN(J+NCHAN), VSTD(J+NCHAN), VMEAN(J), VSTD(J)
  ENDDO

  WRITE (6,370) (JS,JS=1,KSCAN),(NSCAN(JS),JS=1,KSCAN)
  370 FORMAT (/1X,'NUMBER AT EACH SCAN POSITION'/1X,18I7/1X,18I7)

  WRITE (6,391) (JS,JS=1,KSCAN)
  391 FORMAT (/1X,'BIASES FOR EACH SCAN ANGLE'/4X,18I7)
  DO J=1, NCHAN
    WRITE (6,393) J, (VMNSC(J,JS),JS=1,KSCAN)
  ENDDO
  393 FORMAT (1X,I3,18F7.2)

  WRITE (6,394) (JS,JS=1,KSCAN)
  394 FORMAT (/1X,'STD DEV FOR EACH SCAN ANGLE'/4X,18I7)
  DO J=1, NCHAN
    WRITE (6,396) J, (VSTDSC(J,JS),JS=1,KSCAN)
  ENDDO
  396  FORMAT (1X,I3,18F7.2)

  WRITE (6,397) (JS,JS=1,KSCAN)
  397 FORMAT (/1X,'RELATIVE BIASES FOR EACH SCAN ANGLE'/4X,18I7)
  DO J=1, NCHAN
    WRITE (6,399) J, (VMNRL(J,JS),JS=1,KSCAN)
    WRITE (12) J, (VMNRL(J,JS),JS=1,KSCAN)
  ENDDO
  399 FORMAT (1X,I3,18F7.2)

! CALCULATE FIT FOR REL. BIAS = AA + BB*(|SEC(THETA)|-1.)
! XX = SURFACE ZENITH ANGLE

  WRITE (6,551)
  551 FORMAT (/1X,'BEST FIT PARAMETERS')

  VM(1:NCHAN) = VM(1:NCHAN)/NTOT
  VMXX(1:NCHAN) = VMXX(1:NCHAN)/NTOT
  SXX(1:NCHAN) = SXX(1:NCHAN)/NTOT
  SXX2(1:NCHAN) = SXX2(1:NCHAN)/NTOT
  DO J=1, NCHAN
    DEN=SXX2(J)-SXX(J)*SXX(J)
    IF (ABS(DEN) > 1.0e-8) THEN
      AA(J) = (VM(J)*SXX2(J)-VMXX(J)*SXX(J))/DEN
      BB(J) = (-VM(J)*SXX(J)+VMXX(J))/DEN
    ELSE
      AA(J) = 0.0
      BB(J) = 0.0
    ENDIF
    WRITE (6,550) J,AA(J),BB(J)
    550 FORMAT (1X,I10,2F15.5)
    VMNRL(J,1:KSCAN) = BB(J)*XX(1:KSCAN)
  ENDDO

  WRITE (6,397) (JS,JS=1,KSCAN)
  DO J=1, NCHAN
    WRITE (6,399) J,(VMNRL(J,JS),JS=1,KSCAN)
    WRITE (12) J,(VMNRL(J,JS),JS=1,KSCAN)
  ENDDO

  OPEN(8,STATUS='UNKNOWN')

  IF (CLD_TYPE == 'CLEAR+CLOUDY') THEN

    DO JS=1, KSCAN                               ! Write out cloudy data to plotting file
      WRITE(8,535)JS,NSCAN(JS)
      535 FORMAT(1X,I2,1X,I5)
    ENDDO

  ELSEIF (CLD_TYPE == 'CLEAR       ') THEN

    DO JS=1, KSCAN                               ! Read in cloudy scan biases.
      READ(8,535) J, NSCANCLD(JS)
    ENDDO
    REWIND(8)
    DO JS=1, KSCAN                               ! Write out clear data to plotting file
      WRITE(8,536) JS, NSCANCLD(JS), NSCAN(JS)
    ENDDO
    536 FORMAT(1X,I2,1X,I5,1X,I5)

  ENDIF

  CLOSE(8)

  STOP
  END
