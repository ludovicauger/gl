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

  IMPLICIT NONE

  INTEGER, PARAMETER :: JPNY=20
  INTEGER, PARAMETER :: JPBUF=75
  INTEGER, PARAMETER :: JPCHAN=27
  INTEGER, PARAMETER :: JPVEC=2*JPCHAN
  INTEGER, PARAMETER :: JPSCAN=18
  
  INTEGER, PARAMETER :: JBAND=18
  INTEGER, PARAMETER :: BOFF = JBAND/2 + 1
  REAL,    PARAMETER :: BDIV = 180.0/JBAND + 0.0001

  INTEGER, PARAMETER :: AVBAND=2

  TYPE(BIAS) :: tovs

  INTEGER :: NSEL(10) = 0, IREJ8(21) = 0
  INTEGER :: NOBS(JPVEC) = 0
  INTEGER :: NSCAN(JPSCAN), NSCANCLD(JPSCAN), NSCANCH(JPVEC,JPSCAN)
  INTEGER :: NSCANCHB(JPVEC,JPSCAN,JBAND), NSCANCHBT(JPVEC,JPSCAN,JBAND)

  REAL(KIND=LONG) :: VMEAN(JPVEC) = 0.0
  REAL(KIND=LONG) :: VSTD(JPVEC) = 0.0 
  REAL(KIND=LONG) :: VEC(JPVEC), VMN(JPVEC), VSTD0(JPVEC)
  REAL(KIND=LONG) :: VMNSC(JPVEC,JPSCAN), VSTDSC(JPVEC,JPSCAN), VMNRL(JPVEC,JPSCAN)
 
  REAL(KIND=LONG) :: VMNSCB(JPVEC,JPSCAN,JBAND), VSTDSCB(JPVEC,JPSCAN,JBAND), VMNRLB(JPVEC,JPSCAN,JBAND)
  REAL(KIND=LONG) :: VMNSCBT(JPVEC,JPSCAN,JBAND), VSTDSCBT(JPVEC,JPSCAN,JBAND), VMNRLBT(JPVEC,JPSCAN,JBAND)

  CHARACTER(LEN=10) :: LABSEL(10) = (/' WRONG SAT','  PATH 2+3','      LAND', &
                                      '  ROGUE TB',' ROGUE DTB','  BAD CH10', &
                                      '  OUTLIERS','          ','          ', &
                                      '      GOOD'/)

  INTEGER :: IOFF1 = 48, IOFF2 = 21, ICH8 = 10
  INTEGER :: JMASK = 0                           ! 0=NOMASK, 1=MASK

  REAL(KIND=LONG) :: VMAX = 350.0, VMIN = 150.0, VDMAX = 20.0, FAC = 3.0
  REAL(KIND=LONG) :: RE = 6370.0, HSAT = 850.0, PI = 3.141592654_LONG

  INTEGER :: IR, IOFF, IBIN, ierr
  INTEGER :: J, JV, JCOUNT, JBOX, JMINI, JSCAN, JS, K, JJ
  INTEGER :: path

  INTEGER :: IBAND, SBAND, IA, IAB, AOFF
  INTEGER :: AVB 

  CHARACTER(LEN=2) :: CCHAN

  INTEGER :: JVEC = JPVEC
  INTEGER :: NBUF = JPBUF
  INTEGER :: NCHAN = JPCHAN
  INTEGER :: KSCAN = JPSCAN

  REAL(KIND=LONG) :: A, DEN, VMN0, VMN0B(JBAND), VDHL8, VDLL8

  LOGICAL :: LICE

  LOGICAL :: clear_fail, Int_Read
  INTEGER :: Int_Date

  INTEGER :: ISAT 
  LOGICAL :: reuse_clear = .FALSE.                        ! Reuse dodgy clears as cloudy
  INTEGER :: IYREG(JPNY) = (/1,2,3,4,5,6,7,8,10,11,12,13,14,15,22,23,24,25,26,27/)
  INTEGER :: ICLR(JPNY)  = (/1,1,1,1,1,1,1,1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1/)
  INTEGER :: INST(JPNY)  = (/0,0,0,0,0,0,0,0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0/)
  INTEGER :: ICLD(JPNY)  = (/1,1,1,0,0,0,0,0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1/)
  INTEGER :: LNDCH(JPNY) = (/1,1,1,0,0,0,0,0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 1/)
  INTEGER :: NY = JPNY
  INTEGER :: QC = 1                                 ! 1=full QC, 0=no QC
  INTEGER :: ISURF = 1                              ! 1=sea only, 2=land+sea, 3=land only
  LOGICAL :: QC_stat = .FALSE.
  REAL(KIND=LONG)   :: VDLL8_sea  =  -4.0, VDHL8_sea  =  4.0        ! Limits on window chan diffs
  REAL(KIND=LONG)   :: VDLL8_land =  -6.0, VDHL8_land =  4.0        ! Limits on window chan diffs
  REAL(KIND=LONG)   :: VDLL8_ice  = -10.0, VDHL8_ice  =  4.0        ! Limits on window chan diffs
  INTEGER :: MODE = 1
  INTEGER :: Last_Date, New_Date

  NAMELIST /INPUTS/ ISAT, reuse_clear, NY, IYREG, ICLR, INST, ICLD, LNDCH, &
                    QC, ISURF, QC_stat, &
                    VDHL8_sea, VDLL8_sea, VDHL8_land, VDLL8_land, VDHL8_ice, VDLL8_ice, &
                    MODE, Last_Date, New_Date

!------------------------------------------------------------------------------
!       1.   SETUP.
!            -----

  READ(5,INPUTS,END=100)

  100 CONTINUE

  SELECT CASE(MODE)
  CASE(-1)
    PRINT *, 'BIASSCAN RUNNING IN SUBTRACT MODE'
  CASE(+1)
    PRINT *, 'BIASSCAN RUNNING IN ADDITIVE MODE'
  CASE DEFAULT
    PRINT *, 'DATA MODE NOT +/- 1'
    CALL ABORT
  END SELECT

! OPEN INPUT FILE:INPUT DATA FROM SELECT
  CALL OPEN_BIAS(UNIT=10)

! OPEN OUTPUT FILE:SCAN BIASES
  OPEN(12,FORM='UNFORMATTED')

  OPEN(112,FORM='UNFORMATTED')

  WRITE (6,110) ISAT
  110 FORMAT(1X,'SATELLITE ID : ', I5)

!------------------------------------------------------------------------------
!       2.   READ IN DATA, Q.C., CALC MEANS AND VARIANCES.
!            ---- -- ----- ----- ---- ----- --- ---------

  200 CONTINUE

  clear_fail = .FALSE.

loop1:&
  DO

    IF (.NOT. clear_fail) THEN

      CALL READ_BIAS(RADS=tovs,IERR=ierr)              ! Read in data
      IF (ierr /= 0) EXIT loop1
!     tovs%scan_pos = GET_SCAN_RTOVS(NINT(tovs%header(13)))

      VEC(1:NCHAN) = tovs%deviation(1:NCHAN)
      VEC(1+NCHAN:2*NCHAN) = tovs%brig_temp(1:NCHAN)

    ELSE
      tovs%proc_flag = cloudy
      clear_fail = .FALSE.
      NSEL(2) = NSEL(2) + 1
    ENDIF

    IF (QC /= 0) THEN
      LICE = .FALSE.
      IF ((tovs%T_skin <= (-1.7+273.16)) .AND. (tovs%land == 1)) LICE = .TRUE.
    ENDIF

!   Q.C.

    IF (tovs%sat_no /= ISAT) THEN                           ! Reject wrong satellite
      NSEL(1) = NSEL(1) + 1
      CYCLE loop1
    ENDIF

    IF (QC /= 0) THEN

      IF ( ((tovs%land == 0) .AND. &
            ((ISURF == 1) .OR. (tovs%header(21) > 2000.0))) .OR. & ! reject land (ISURF=1) or above 2km
           ((tovs%land == 1) .AND. (ISURF == 3)) ) THEN            ! reject sea  (ISURF=3)
        NSEL(3) = NSEL(3) + 1
        CYCLE loop1
      ENDIF

      DO J=1, NY                                               ! Reject silly values
        IF ( USE_CHAN(J,tovs%land,tovs%proc_flag) ) THEN
          JV = IYREG(J)
          IF ((VEC(JV+NCHAN) > VMAX) .OR. (VEC(JV+NCHAN) < VMIN)) THEN
            NSEL(4) = NSEL(4) + 1
            IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
            CYCLE loop1
          ENDIF
        ENDIF
      ENDDO

      DO J=1, NY
        IF ( USE_CHAN(J,tovs%land,tovs%proc_flag) ) THEN
          JV = IYREG(J)
          IF (ABS(VEC(JV)) > VDMAX) THEN
            NSEL(5) = NSEL(5) + 1
            IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
            CYCLE loop1
          ENDIF
        ENDIF
      ENDDO

      IF ( tovs%proc_flag == clear ) THEN
        IBIN = MAX(1,MIN(21,(NINT(VEC(ICH8))+11)))               ! Reject bad channel 8
        IREJ8(IBIN) = IREJ8(IBIN) + 1
        IF (LICE) THEN                                           ! Set window channel check
          VDHL8 = VDHL8_ice
          VDLL8 = VDll8_ice
        ELSEIF (tovs%land == 1) THEN
          VDHL8 = VDHL8_sea
          VDLL8 = VDll8_sea
        ELSEIF (tovs%land == 0) THEN
          VDHL8 = VDHL8_land
          VDLL8 = VDll8_land
        ENDIF
        IF ((VEC(ICH8) > VDHL8) .OR. (VEC(ICH8) < VDLL8)) THEN
          NSEL(6) = NSEL(6) + 1
          IF (reuse_clear) clear_fail = .TRUE.
          CYCLE loop1
        ENDIF
      ENDIF

    ENDIF

    NSEL(10) = NSEL(10) + 1                                  ! Good data

    DO J=1, NY
      IF ( USE_CHAN(J,tovs%land,tovs%proc_flag) ) THEN
        JV = IYREG(J)
        NOBS(JV) = NOBS(JV) + 1
        VMEAN(JV) = VMEAN(JV) + VEC(JV)
        VSTD(JV) = VSTD(JV) + VEC(JV)*VEC(JV)
        NOBS(JV+NCHAN) = NOBS(JV+NCHAN) + 1
        VMEAN(JV+NCHAN) = VMEAN(JV+NCHAN) + VEC(JV+NCHAN)
        VSTD(JV+NCHAN) = VSTD(JV+NCHAN) + VEC(JV+NCHAN)*VEC(JV+NCHAN)
      ENDIF
    ENDDO

  ENDDO loop1

  265 CONTINUE            ! MEANS AND STANDARD DEVIATIONS

  CALL REWIND_BIAS(UNIT=10)

  WRITE (6,270) LABSEL,NSEL
  270 FORMAT (/1X,'NUMBER OF DATA REJECTED/ACCEPTED'/1X,10A10/1X,10I10)

  WHERE (NOBS(1:JVEC) /= 0)
    VMEAN(1:JVEC) = VMEAN(1:JVEC)/NOBS(1:JVEC)
    VSTD(1:JVEC) = VSTD(1:JVEC)/NOBS(1:JVEC) - VMEAN(1:JVEC)**2
    VSTD(1:JVEC) = SQRT(MAX(0.0_LONG,VSTD(1:JVEC)))
  END WHERE

  VMN(1:NCHAN) = VMEAN(1:NCHAN)
  VSTD0(1:NCHAN) = VSTD(1:NCHAN)

  WRITE (6,288)
  288 FORMAT (/1X,'FIRST PASS: MEANS AND STANDARD DEVIATIONS')

  DO J=1, NY
    JV = IYREG(J)
    WRITE (6,289) JV, NOBS(JV), VMEAN(JV+NCHAN),VSTD(JV+NCHAN), VMEAN(JV),VSTD(JV)
  ENDDO
  289 FORMAT (1X,I5,I10,4F15.2)

!-------------------------------------------------------------------------------
!     3.   SECOND PASS THROUGH DATA, EXTRA Q.C.
!          ------ ---- ------- ----- ----- ----

  300 CONTINUE

  Int_Read = .FALSE.
  OPEN(40,FORM='UNFORMATTED')                      ! Previous Internal State

  READ(40,ERR=310,END=310) Int_Date

  READ(40,ERR=310,END=310) VMEAN
  READ(40,ERR=310,END=310) VSTD
  READ(40,ERR=310,END=310) NOBS
  READ(40,ERR=310,END=310) NSEL
  READ(40,ERR=310,END=310) NSCAN

  READ(40,ERR=310,END=310) VMNSC
  READ(40,ERR=310,END=310) VSTDSC
  READ(40,ERR=310,END=310) NSCANCH

  READ(40,ERR=310,END=310) VMNSCB
  READ(40,ERR=310,END=310) VSTDSCB
  READ(40,ERR=310,END=310) NSCANCHB

  CLOSE(40)
  Int_Read = .TRUE.

  310 CONTINUE

  IF (.NOT. Int_Read) THEN
    PRINT *, 'INTERNAL STATE FILE PROBLEM - CREATING NEW STATE FILE'
    VMEAN = 0.0
    VSTD = 0.0
    NOBS = 0
    NSEL = 0
    NSCAN = 0
    VMNSC = 0.0
    VSTDSC = 0.0
    NSCANCH = 0
    VMNSCB = 0.0
    VSTDSCB = 0.0
    NSCANCHB = 0
  ELSEIF (Int_Date /= Last_Date) THEN
    PRINT *, 'INCORRECT DATE IN INTERNAL FILE : DATE = ', Int_Date
    CALL ABORT
  ELSE
    PRINT *, 'INTERNAL STATE FILE READ - OK'
  ENDIF

  IF (QC_stat) THEN
    OPEN(UNIT=81,FILE='bad_sat.dat')
    OPEN(UNIT=82,FILE='bad_path.dat')
    OPEN(UNIT=83,FILE='bad_surf.dat')
    OPEN(UNIT=84,FILE='bad_pred.dat')
    OPEN(UNIT=85,FILE='bad_rad.dat')
    OPEN(UNIT=86,FILE='bad_ch10.dat')
    OPEN(UNIT=87,FILE='bad_outl.dat')
    OPEN(UNIT=88,FILE='sea_ice.dat')
    OPEN(UNIT=90,FILE='cover.dat')
  ENDIF

  clear_fail = .FALSE.

loop2:&
  DO

    IF (.NOT. clear_fail) THEN
      CALL READ_BIAS(RADS=tovs,IERR=ierr)              ! Read in data
      IF (ierr /= 0) EXIT loop2
!     tovs%scan_pos = GET_SCAN_RTOVS(NINT(tovs%header(13)))

      VEC(1:NCHAN) = tovs%deviation(1:NCHAN) 
      VEC(1+NCHAN:2*NCHAN) = tovs%brig_temp(1:NCHAN)

    ELSE
      tovs%proc_flag = cloudy
      clear_fail = .FALSE.
      NSEL(2) = NSEL(2) + MODE
    ENDIF

    IF (QC /= 0) THEN
      LICE = .FALSE.
      IF ((tovs%T_skin <= (-1.7+273.16)) .AND. (tovs%land == 1)) THEN
        LICE = .TRUE.
        IF (QC_stat) WRITE(88,222) tovs%long, tovs%lat, tovs%T_skin
      ENDIF
    ENDIF

!   Q.C.

    IF (tovs%sat_no /= ISAT) THEN                           ! Reject wrong satellite
      NSEL(1) = NSEL(1) + MODE
      IF (QC_stat) WRITE(81,222) tovs%long, tovs%lat, REAL(tovs%sat_no)
      CYCLE loop2
    ENDIF

    IF (QC /= 0) THEN

      IF ( ((tovs%land == 0) .AND. &
            ((ISURF == 1) .OR. (tovs%header(21) > 2000.0))) .OR. & ! reject land (ISURF=1) or above 2km
           ((tovs%land == 1) .AND. (ISURF == 3)) ) THEN            ! reject sea  (ISURF=3)
        NSEL(3) = NSEL(3) + MODE
        IF (QC_stat) WRITE(83,223) tovs%long, tovs%lat, tovs%land, tovs%header(21)
        CYCLE loop2
      ENDIF
 223  FORMAT(1X,2F8.2,I4,F8.2)

      DO J=1, NY                                               ! Reject silly values
        IF ( USE_CHAN(J,tovs%land,tovs%proc_flag) ) THEN
          JV = IYREG(J)
          IF ((VEC(JV+NCHAN) > VMAX) .OR. (VEC(JV+NCHAN) < VMIN)) THEN
            NSEL(4) = NSEL(4) + MODE
            IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
            CYCLE loop2
          ENDIF
        ENDIF
      ENDDO

      DO J=1, NY
        IF ( USE_CHAN(J,tovs%land,tovs%proc_flag) ) THEN
          JV = IYREG(J)
          IF (ABS(VEC(JV)) > VDMAX) THEN
            NSEL(5) = NSEL(5) + MODE
            IF (QC_stat) WRITE(85,223) tovs%long, tovs%lat, JV, VEC(JV)
            IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
            CYCLE loop2
          ENDIF
        ENDIF
      ENDDO

      IF (LICE) THEN                                           ! Set window channel check
        VDHL8 = VDHL8_ice
        VDLL8 = VDll8_ice
      ELSEIF (tovs%land == 1) THEN
        VDHL8 = VDHL8_sea
        VDLL8 = VDll8_sea
      ELSEIF (tovs%land == 0) THEN
        VDHL8 = VDHL8_land
        VDLL8 = VDll8_land
      ENDIF
      IF ((tovs%proc_flag == clear) .AND. ((VEC(ICH8) > VDHL8) .OR. (VEC(ICH8) < VDLL8))) THEN
        NSEL(6) = NSEL(6) + MODE
        IF (reuse_clear) clear_fail = .TRUE.
        IF (QC_stat) WRITE(86,222) tovs%long, tovs%lat, VEC(ICH8), VDHL8, VDLL8
        CYCLE loop2
      ENDIF

    ENDIF

    DO J=1, NY                                                 ! Reject outliers
      JV = IYREG(J)
      IF ( USE_CHAN(J,tovs%land,tovs%proc_flag) .AND. &
           (ABS(VEC(JV)-VMN(JV)) > (VSTD0(JV)*FAC)) ) THEN
          NSEL(7) = NSEL(7) + MODE
          IF (QC_stat) WRITE(87,224) tovs%long, tovs%lat, JV, VEC(JV), VMN(JV), VSTD0(JV), &
                                     tovs%proc_flag
 224      FORMAT(1X,2F8.2,I4,3F8.2,I4)
          IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
          CYCLE loop2
      ENDIF
    ENDDO

    NSEL(10) = NSEL(10) + MODE                                 ! Good data
    JSCAN = tovs%scan_pos
    NSCAN(JSCAN) = NSCAN(JSCAN) + MODE

    IBAND = FLOOR(tovs%lat/BDIV) + BOFF

    DO J=1, NY
      IF ( USE_CHAN(J,tovs%land,tovs%proc_flag) ) THEN

        JV = IYREG(J)

        NOBS(JV) = NOBS(JV) + MODE
        VMEAN(JV) = VMEAN(JV) + VEC(JV)*MODE
        VSTD(JV) = VSTD(JV) + VEC(JV)*VEC(JV)*MODE
        NOBS(JV+NCHAN) = NOBS(JV+NCHAN) + MODE
        VMEAN(JV+NCHAN) = VMEAN(JV+NCHAN) + VEC(JV+NCHAN)*MODE
        VSTD(JV+NCHAN) = VSTD(JV+NCHAN) + VEC(JV+NCHAN)*VEC(JV+NCHAN)*MODE

        NSCANCH(JV,JSCAN) = NSCANCH(JV,JSCAN) + MODE
        VMNSC(JV,JSCAN) = VMNSC(JV,JSCAN) + VEC(JV)*MODE
        VSTDSC(JV,JSCAN) = VSTDSC(JV,JSCAN) + VEC(JV)*VEC(JV)*MODE

        NSCANCHB(JV,JSCAN,IBAND) =  NSCANCHB(JV,JSCAN,IBAND) + MODE
        VMNSCB(JV,JSCAN,IBAND) = VMNSCB(JV,JSCAN,IBAND) + VEC(JV)*MODE
        VSTDSCB(JV,JSCAN,IBAND) = VSTDSCB(JV,JSCAN,IBAND) + VEC(JV)*VEC(JV)*MODE

      ENDIF
    ENDDO

    IF (QC_stat) WRITE(90,222) tovs%long, tovs%lat
    222 FORMAT(1X,6F8.2)

  ENDDO loop2

  OPEN(41,FORM='UNFORMATTED')                      ! Dump Current Internal State

  WRITE(41) New_Date

  WRITE(41) VMEAN
  WRITE(41) VSTD
  WRITE(41) NOBS
  WRITE(41) NSEL
  WRITE(41) NSCAN

  WRITE(41) VMNSC
  WRITE(41) VSTDSC
  WRITE(41) NSCANCH

  WRITE(41) VMNSCB
  WRITE(41) VSTDSCB
  WRITE(41) NSCANCHB

  CLOSE(41)

  CALL REWIND_BIAS(UNIT=10)

  WRITE (6,270) LABSEL,NSEL

  WHERE (NOBS(1:JVEC) /= 0)
    VMEAN(1:JVEC) = VMEAN(1:JVEC)/NOBS(1:JVEC)
    VSTD(1:JVEC) = VSTD(1:JVEC)/NOBS(1:JVEC) - VMEAN(1:JVEC)**2
    VSTD(1:JVEC) = SQRT(MAX(0.0_LONG,VSTD(1:JVEC)))
  END WHERE

! Perform smoothing on banded corrections.

  VMNSCBT = 0
  NSCANCHBT = 0

  DO J=1, JVEC
    DO IBAND=1, JBAND

      IF (IBAND <= AVBAND) THEN
        AOFF = AVBAND - IBAND + 1
        AVB = AVBAND
      ELSEIF ((IBAND < 2*AVBAND+1) .AND. (IBAND > AVBAND))  THEN
        AOFF = 0
        AVB = 2*AVBAND+1 - IBAND
      ELSEIF ((IBAND >= 2*AVBAND+1) .AND. (JBAND-IBAND+1 >= 2*AVBAND+1)) THEN
        AOFF = 0
        AVB = 0
      ELSEIF ((JBAND-IBAND+1 < 2*AVBAND+1) .AND. (JBAND-IBAND+1 > AVBAND)) THEN
        AOFF = 0
        AVB = 2*AVBAND+1 - (JBAND-IBAND+1) 
      ELSEIF (JBAND-IBAND+1 <= AVBAND) THEN
        AOFF = -(AVBAND - (JBAND-IBAND+1) + 1)
        AVB = AVBAND
      ENDIF

      DO IA=-AVB, AVB 
        IAB = IBAND + IA + AOFF
        VMNSCBT(J,1:KSCAN,IBAND) = VMNSCBT(J,1:KSCAN,IBAND) + VMNSCB(J,1:KSCAN,IAB) 
        VSTDSCBT(J,1:KSCAN,IBAND) = VSTDSCBT(J,1:KSCAN,IBAND) + VSTDSCB(J,1:KSCAN,IAB) 
        NSCANCHBT(J,1:KSCAN,IBAND) = NSCANCHBT(J,1:KSCAN,IBAND) + NSCANCHB(J,1:KSCAN,IAB)
      ENDDO
    ENDDO
  ENDDO

  DO J=1, JVEC
    WHERE (NSCANCH(J,1:KSCAN) /= 0)
      VMNSC(J,1:KSCAN) = VMNSC(J,1:KSCAN)/NSCANCH(J,1:KSCAN)
      VSTDSC(J,1:KSCAN) = VSTDSC(J,1:KSCAN)/NSCANCH(J,1:KSCAN) - VMNSC(J,1:KSCAN)**2
      VSTDSC(J,1:KSCAN) = SQRT(MAX(0.0_LONG,VSTDSC(J,1:KSCAN)))
    END WHERE
    WHERE (NSCANCHBT(J,1:KSCAN,:) /= 0)
      VMNSCBT(J,1:KSCAN,:) = VMNSCBT(J,1:KSCAN,:)/NSCANCHBT(J,1:KSCAN,:)
      VSTDSCBT(J,1:KSCAN,:) = VSTDSCBT(J,1:KSCAN,:)/NSCANCHBT(J,1:KSCAN,:) - VMNSCBT(J,1:KSCAN,:)**2
      VSTDSCBT(J,1:KSCAN,:) = SQRT(MAX(0.0_LONG,VSTDSCBT(J,1:KSCAN,:)))
    END WHERE
    VMN0=0.5*(VMNSC(J,9)+VMNSC(J,10))
    VMN0B(:) = 0.5*(VMNSCBT(J,9,:)+VMNSCBT(J,10,:))
    VMNRL(J,1:KSCAN)=VMNSC(J,1:KSCAN) - VMN0
    DO K=1, KSCAN
      VMNRLB(J,K,:) = VMNSCBT(J,K,:) - VMN0B(:)
    ENDDO
  ENDDO

! Perform smoothing on banded corrections.

  DO J=1, JVEC
    VMNRLBT(J,1:KSCAN,1) = 0.50*VMNRLB(J,1:KSCAN,1) &
                         + 0.50*VMNRLB(J,1:KSCAN,2)
    DO IBAND=2, JBAND-1
      VMNRLBT(J,1:KSCAN,IBAND) = 0.25*VMNRLB(J,1:KSCAN,IBAND-1) &
                               + 0.50*VMNRLB(J,1:KSCAN,IBAND) &
                               + 0.25*VMNRLB(J,1:KSCAN,IBAND+1)
    ENDDO
    VMNRLBT(J,1:KSCAN,JBAND) = 0.50*VMNRLB(J,1:KSCAN,JBAND-1) &
                             + 0.50*VMNRLB(J,1:KSCAN,JBAND)
  ENDDO
  VMNRLB = VMNRLBT

  WRITE (6,388)
  388 FORMAT (/1X,'SECOND PASS: MEANS AND STANDARD DEVIATIONS')
  DO J=1, NY
    JV = IYREG(J)
    WRITE (6,289) JV, NOBS(JV), VMEAN(JV+NCHAN), VSTD(JV+NCHAN), VMEAN(JV), VSTD(JV)
  ENDDO

  IF (QC_stat) THEN
    DO J=1, NY
      JV = IYREG(J)
      IF (JV>9) THEN
        WRITE(CCHAN,361) JV
        361 FORMAT(I2)
      ELSE
        WRITE(CCHAN,362) JV
        362 FORMAT('0',I1)
      ENDIF
      OPEN(UNIT=100+JV,FILE='scan_band_'//CCHAN//'.dat')
      OPEN(UNIT=200+JV,FILE='num_band_'//CCHAN//'.dat')
      OPEN(UNIT=300+JV,FILE='sdev_band_'//CCHAN//'.dat')
!     DO IBAND=1, JBAND
!       WRITE(100+JV,365) (IBAND-BOFF)*BDIV, VMNRLB(JV,1:KSCAN,IBAND)
!       WRITE(200+JV,366) (IBAND-BOFF)*BDIV, NSCANCHBT(JV,1:KSCAN,IBAND)
!       WRITE(300+JV,365) (IBAND-BOFF)*BDIV, VSTDSCBT(JV,1:KSCAN,IBAND)
!       365 FORMAT(1X,36F6.2)
!       366 FORMAT(1X,F6.2,36I6)
!     ENDDO
      DO K=1, KSCAN
        WRITE(100+JV,365) K, VMNRLB(JV,K,1:JBAND)
        WRITE(200+JV,366) K, NSCANCHBT(JV,K,1:JBAND)
        WRITE(300+JV,365) K, VSTDSCBT(JV,K,1:JBAND)
        365 FORMAT(1X,I4,36F6.2)
        366 FORMAT(1X,I4,36I6)
      ENDDO
      CLOSE(100+JV)
      CLOSE(200+JV)
      CLOSE(300+JV)
    ENDDO
  ENDIF

  WRITE (6,370) (JS,JS=1,KSCAN)
  370 FORMAT (/5X,'NUMBER AT EACH SCAN POSITION'/5X,18I7)

  DO J=1, NY
    JV = IYREG(J)
    WRITE(6,371) JV, NSCANCH(JV,1:KSCAN)
  ENDDO
  371 FORMAT(1X,I4,18I7)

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
    WRITE (6,399) J, VMNRL(J,1:KSCAN)
    WRITE (12) J, VMNRL(J,1:KSCAN)
    DO IBAND=1,JBAND
      WRITE(112) J, VMNRLB(J,1:KSCAN,IBAND)
    ENDDO
  ENDDO
  399 FORMAT (1X,I3,18F7.2)

  OPEN(21,FORM='FORMATTED')
  OPEN(22,FORM='FORMATTED')
  OPEN(23,FORM='FORMATTED')
  OPEN(24,FORM='FORMATTED')

  DO JS=1, KSCAN                               ! Write out data to plotting file
    WRITE(21,534) JS, VMNRL(1:9,JS)
    WRITE(22,534) JS, VMNRL(10:18,JS)
    WRITE(23,534) JS, VMNRL(21:27,JS)
    WRITE(24,535) JS, NSCAN(JS)
    535 FORMAT(1X,I2,1X,I5)
    534 FORMAT(1X,I2,15(1X,F5.2))
  ENDDO

  CLOSE(8)

  CONTAINS


    LOGICAL FUNCTION USE_CHAN(J,land,path)

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: J, land, path

    INTEGER :: Lmask, Cmask

    SELECT CASE(land)
    CASE(0)
      Lmask = LNDCH(J)
    CASE(1)
      Lmask = 1
    CASE DEFAULT
      Lmask = 0
    END SELECT

    SELECT CASE(path)
    CASE(clear)
      Cmask = ICLR(J)
    CASE(n_star)
      Cmask = INST(J)
    CASE(cloudy)
      Cmask = ICLD(J)
    CASE DEFAULT
      Cmask = 0
    END SELECT

    IF (Lmask*Cmask == 0) THEN
      USE_CHAN = .FALSE.
    ELSE
      USE_CHAN = .TRUE.
    ENDIF

    RETURN
    END FUNCTION USE_CHAN


  END PROGRAM BIASSCAN
