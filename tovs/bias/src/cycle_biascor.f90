  PROGRAM BIASCOR

  USE RAD_BIAS

! BIASCOR - TO CALCULATE TOVS BIAS CORRECTION COEFFICIENTS.

! PURPOSE.
! --------
! TO CALCULATE SPATIALLY VARYING BIAS CORRECTION COEFFICIENTS
! FOR TOVS USING MEASURED MSU BRIGHTNESS TEMPS

! INTERFACE.
! ----------
! MAIN PROGRAM

! METHOD.
! -------
! SEE REFERENCES.

! EXTERNALS.
! ----------
! CALCF2

! REFERENCE.
! ----------
! NOT YET AVAILABLE.

! AUTHOR.
! -------
! J.R.EYRE       *ECMWF*        13/05/93.
!
! MODIFICATIONS.
! --------------
! CONVERSION TO F90 B.A.HARRIS 16/12/96.
! ADDITION OF LAND CHANNELS MAY 97.

  IMPLICIT NONE

  INTEGER, PARAMETER :: JPNY=20
  INTEGER, PARAMETER :: JPNX=8
  INTEGER, PARAMETER :: JPXEIG=10
  INTEGER, PARAMETER :: JPBUF=75
  INTEGER, PARAMETER :: JPCHAN=27
  INTEGER, PARAMETER :: JPSCAN=18
  INTEGER, PARAMETER :: JPVEC=2*JPCHAN

  INTEGER, PARAMETER :: JBAND=18
  INTEGER, PARAMETER :: BOFF = JBAND/2 + 1
  REAL,    PARAMETER :: BDIV = 180.0/JBAND + 0.0001

  TYPE(BIAS) :: tovs


  REAL :: PRED(JPNX)

  REAL(KIND=LONG) :: XBAR(JPNY,JPNX) = 0.0, YBAR(JPNY) = 0.0
  REAL(KIND=LONG) :: XCOV(JPNY,JPNX,JPNX) = 0.0, YCOV(JPNY) = 0.0, XYCOV(JPNY,JPNX) = 0.0
  REAL(KIND=LONG) :: COEF(JPNY,JPNX), COEF0(JPNY)
  REAL(KIND=LONG) :: RESERR(JPNY), RESCOV(JPNY,JPNY)
  REAL(KIND=LONG) :: XVEC(JPNY,JPNX,JPNX), EVEC(JPNY,JPNX)

  REAL(KIND=LONG) :: XRESER(JPCHAN), XCOEF0(JPCHAN), XCOEF(JPCHAN,JPNX)
  REAL(KIND=LONG) :: VEC(JPVEC), VMN(JPVEC), VSTD0(JPVEC)
  REAL(KIND=LONG) :: VMEAN(JPVEC) = 0.0, VSTD(JPVEC) = 0.0

  REAL(KIND=LONG) :: VMNBD(JPNY,6), VSTDBD(JPNY,6)
  REAL(KIND=LONG) :: VMNBDL(JPNY,6,0:1), VSTDBDL(JPNY,6,0:1)
  REAL(KIND=LONG) :: VMNB0(JPNY,6), VSTDB0(JPNY,6)
  REAL(KIND=LONG) :: VMNBL0(JPNY,6,0:1), VSTDBL0(JPNY,6,0:1)
  REAL(KIND=LONG) :: DVMNBD(JPNY,6), DVSTDB(JPNY,6)

  REAL(KIND=LONG) :: VMNRL(JPCHAN,JPSCAN) = 0.0
  REAL(KIND=LONG) :: VMNRLB(JPCHAN,JPSCAN,JBAND) = 0.0

  REAL(KIND=LONG) :: SCORR(JPCHAN)

  INTEGER :: NSEL(10) = 0, IREJ8(21) = 0
  INTEGER :: NOBS(JPVEC) = 0
  INTEGER :: NOBSY(JPNY) = 0

  INTEGER :: NBAND(6), NBANDL(6,0:1)
  INTEGER :: NBAND0(JPNY,6), NBANDD(JPNY,6)
  INTEGER :: NBANDL0(JPNY,6,0:1), NBANDDL(JPNY,6,0:1)

  CHARACTER(LEN=10) :: LABSEL(10) = (/' WRONG SAT','  PATH 2+3','      LAND', &
                                      '  ROGUE TB',' ROGUE DTB','  BAD CH10', &
                                      '  OUTLIERS','    MASKED','          ', &
                                      '      GOOD'/)

  LOGICAL :: LMASK, LICE

  INTEGER :: IOFF1 = 48, IOFF2 = 21
  INTEGER :: ICH8 = 10 ! N.B.  Q.C. on channel "8" can be set to any channel

  REAL :: VMAX = 350.0, VMIN = 150.0, VDMAX = 20.0, FAC = 3.0
  REAL :: RE = 6370.0, HSAT = 850.0 
  REAL :: TCYC = 12.0, TDIFLM = 3.0
  REAL :: VDLL8, VDHL8 

  REAL(KIND=LONG) :: PI = 3.141592654_LONG

  INTEGER :: JVEC = JPVEC
  INTEGER :: NBUF = JPBUF
  INTEGER :: NCHAN = JPCHAN
  INTEGER :: KSCAN = JPSCAN

  LOGICAL :: LSCAN = .FALSE.
  LOGICAL :: clear_fail, Int_Read
  INTEGER :: Int_Date

  INTEGER :: IR, IOFF, IBIN, I, IBAND, II, IV, IB, ierr
  INTEGER :: JS, J, JJ, JCOUNT, JBOX, JMINI, JSCAN, JV, IIV, JJV, SBAND
  INTEGER :: NREC, NCORR, path
  INTEGER :: ISEL = 0
  INTEGER :: LSEL1 = 0, LSEL2 = 0
  LOGICAL :: LCCL = .FALSE.                     ! Flag to detect use of cloudy soundings.
  LOGICAL :: LCL1 = .FALSE., LCL2 = .FALSE.

  CHARACTER(LEN=1) :: CBAND, CXEIG
  REAL             :: noise

  REAL(KIND=LONG) :: FACX, XCORR(JPVEC)
  REAL(KIND=LONG) :: coef_sat, coef_year, coef_month, coef_day

  INTEGER :: ISAT, ICOEF, ISCAN                     ! Namelist
  INTEGER :: ITHIN = 0                              ! N Hem Clear+Cloudy Thinning (0=off)
  INTEGER :: LTHIN1 = 0                             ! N Hem Land Thinning 30N to 60N
  INTEGER :: LTHIN2 = 0                             ! N Hem Land Thinning north of 60N
  LOGICAL :: reuse_clear = .FALSE.                  ! Reuse dodgy clears as cloudy
  INTEGER :: IYREG(JPNY) = (/1,2,3,4,5,6,7,8,10,11,12,13,14,15,22,23,24,25,26,27/)
  INTEGER :: ICLR(JPNY)  = (/1,1,1,1,1,1,1,1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1/)
  INTEGER :: INST(JPNY)  = (/0,0,0,0,0,0,0,0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0/)
  INTEGER :: ICLD(JPNY)  = (/1,1,1,0,0,0,0,0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1/)
  INTEGER :: LNDCH(JPNY) = (/1,1,1,1,1,1,0,0, 0, 1, 1, 0, 0, 1, 0, 1, 1, 1, 1, 1/)
  INTEGER :: NX = JPNX
  INTEGER :: NY = JPNY
  INTEGER :: NXEIG = JPXEIG
  INTEGER :: QC = 1                              ! 1=full QC, 0=no QC
  LOGICAL :: QC_stat = .FALSE.
  INTEGER :: ISURF = 1                           ! 1=sea only, 2=land+sea, 3=land only
  INTEGER :: JMASK = 0                           ! 0=nomask, 1=mask
  REAL    :: VDLL8_sea  =  -4.0, VDHL8_sea  =  4.0        ! Limits on window chan diffs
  REAL    :: VDLL8_land =  -6.0, VDHL8_land =  4.0        ! Limits on window chan diffs
  REAL    :: VDLL8_ice  = -10.0, VDHL8_ice  =  4.0        ! Limits on window chan diffs
  INTEGER :: MODE = 1
  INTEGER :: Last_Date, New_Date

  NAMELIST /INPUTS/ ISAT, ICOEF, ISCAN, ITHIN, LTHIN1, LTHIN2, reuse_clear, &
                    NX, NY, IYREG, ICLR, INST, ICLD, LNDCH, NXEIG, &
                    QC, ISURF, JMASK, QC_stat, &
                    VDHL8_sea, VDLL8_sea, VDHL8_land, VDLL8_land, VDHL8_ice, VDLL8_ice, &
                    MODE, Last_Date, New_Date

!------------------------------------------------------------------------------
!        1.   SETUP.
!             -----
  READ(5,INPUTS,END=100)

  100 CONTINUE

  SELECT CASE(MODE)
  CASE(-1)
    PRINT *, 'BIASCOR RUNNING IN SUBTRACT MODE'
  CASE(+1)
    PRINT *, 'BIASCOR RUNNING IN ADDITIVE MODE'
  CASE DEFAULT
    PRINT *, 'DATA MODE NOT +/- 1'
    CALL ABORT
  END SELECT

  IF (ISCAN /= 0) LSCAN = .TRUE.

! OPEN INPUT FILE:SCAN BIASES
  IF (LSCAN) THEN
    OPEN(15,FORM='UNFORMATTED')
    OPEN(115,FORM='UNFORMATTED')
  ENDIF

! OPEN OUTPUT FILE:INPUT DATA FROM SELECT
  CALL OPEN_BIAS(UNIT=10)

! OPEN OUTPUT FILE:INTERNAL COEFFICIENTS
  OPEN(11,FORM='UNFORMATTED')

! OPEN OUTPUT FILE:EXTERNAL COEFFICIENTS CORRECTED OUTPUT
  CALL OPEN_BIAS(UNIT=12,MODE='NEW')

! OPEN OUTPUT FILE:UNCORRECTED OUTPUT
! CALL OPEN_BIAS(UNIT=13)

  WRITE (6,105) ISAT,ICOEF,ISCAN,JMASK ! SATELLITE ID: NOAA-10 = 208., NOAA-14 = 206.
  105 FORMAT (//,1X,'SATELLITE ID:   ',I5/ &
                 1X,'WHICH COEFFS? (0 = CALCD HERE, 1 = EXTERNAL):   ',I5/ &
                 1X,'SCAN BIASES APPLIED (NO/YES = 0/1):   ',I5/ &
                 1X,'RADIOSONDE MASK APPLIED ? (NO/YES =0/1):   ',I5)

  IF (ITHIN /= 0) THEN                  ! Set flag for data thinning in N Hemisphere.
    LCCL = .TRUE.  
    PRINT *, 'N HEM SEA THINNING ON : 30N TO 90N'
  ENDIF

  IF (LTHIN1 /= 0) THEN
    LCL1 = .TRUE.
    PRINT *, 'N HEM LAND THINNING ON : 30N TO 60N'
  ENDIF

  IF (LTHIN2 /= 0) THEN
    LCL2 = .TRUE.
    PRINT *, 'N HEM LAND THINNING ON : 60N TO 90N'
  ENDIF

! WRITE (6,*) NX,NY,JVEC,NBUF,NCHAN,KSCAN,ISAT

! READ SCAN BIASES
  WRITE (6,112) (JS,JS=1,KSCAN)
  112 FORMAT(/1X,'SCAN DEPENDENT BIASES APPLIED'/1X,3X,18I7)

  IF (LSCAN .AND. (ISCAN == 2)) THEN       ! skip over mean biases
    DO J=1, NCHAN
      READ(15) 
    ENDDO
  ENDIF

  DO J=1, NCHAN                     ! get scan biases required      
    IF (LSCAN) THEN
      DO SBAND=1,JBAND
        READ(115) JJ, VMNRLB(J,1:KSCAN,SBAND)
        IF (QC_stat) WRITE (6,114) J, VMNRLB(J,1:KSCAN,SBAND)
      ENDDO
    ENDIF
    IF (QC_stat) PRINT *, ' '
  ENDDO
  114 FORMAT (1X,I3,18F7.3)

!----------------------------------------------------------------------
!        2.   READ IN DATA, Q.C., CALC MEANS AND VARIANCES.
!             ---- -- ----- ----- ---- ----- --- ---------

  200  CONTINUE

  clear_fail = .FALSE.

loop1:&
  DO

    IF (.NOT. clear_fail) THEN
      CALL READ_BIAS(UNIT=10,RADS=tovs,IERR=ierr)                  ! Read in data
      IF (ierr /= 0) EXIT loop1
!     tovs%scan_pos = GET_SCAN_RTOVS(NINT(tovs%header(13)))

      IF (LSCAN) THEN
        JSCAN = tovs%scan_pos
        CALL GET_SCORR(NCHAN,SCORR(1:NCHAN),tovs%lat,VMNRLB,JSCAN)
      ELSE
        JSCAN = 10
        SCORR(1:NCHAN) = 0.0
      ENDIF

      VEC(1:NCHAN) = tovs%deviation(1:NCHAN) - SCORR(1:NCHAN)
      VEC(1+NCHAN:2*NCHAN) = tovs%brig_temp(1:NCHAN) - SCORR(1:NCHAN)

    ELSE
      tovs%proc_flag = cloudy
      clear_fail = .FALSE.
    ENDIF

    IF (QC /= 0) THEN
      LICE=.FALSE.
      IF ((tovs%T_skin <= (-1.7+273.16)) .AND. (tovs%land == 1)) LICE = .TRUE.
    ENDIF

!   Q.C.

    IF (tovs%sat_no /= ISAT) THEN                           ! Reject wrong satellite
      NSEL(1) = NSEL(1) + 1
      CYCLE loop1
    ENDIF

    IF ((JSCAN <= 2) .OR. (JSCAN >= 17)) THEN               ! Reject edge of scan
      NSEL(2) = NSEL(2) + 1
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

    IF (JMASK == 1) THEN                                          ! Reject data outside
      CALL MASK(tovs%lat,tovs%long,LMASK)                         ! radiosonde mask
      IF (.NOT. LMASK) THEN
        NSEL(8) = NSEL(8) + 1
        CYCLE loop1
      ENDIF
    ENDIF

    IF ((tovs%land == 1) .AND. (tovs%lat > 30.0) .AND. (LCCL)) THEN
      IF (ISEL == ITHIN) THEN                            ! Thin sea north of 30N
        ISEL = 0
      ELSE
        ISEL = ISEL + 1
        NSEL(9) = NSEL(9) + 1
        CYCLE loop1
      ENDIF
    ENDIF

    IF ( (tovs%land == 0) .AND. (LCL1) .AND. (tovs%lat < 60.0) .AND. (tovs%lat >= 30.0) ) THEN
      IF (LSEL1 == LTHIN1) THEN                          ! Thin land bw 30N and 60N
        LSEL1 = 0
      ELSE
        LSEL1 = LSEL1 + 1
        NSEL(9) = NSEL(9) + 1
        CYCLE loop1
      ENDIF
    ENDIF

    IF ( (tovs%land == 0) .AND. (LCL2) .AND. (tovs%lat >= 60.0) ) THEN
      IF (LSEL2 == LTHIN2) THEN                          ! Thin land north of 60N
        LSEL2 = 0
      ELSE
        LSEL2 = LSEL2 + 1
        NSEL(9) = NSEL(9) + 1
        CYCLE loop1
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

!   IF (NSEL(10) <= 10) CALL PRINT_BIAS(tovs) 
!   215 FORMAT (/1X,7F6.0,2F8.2,12F6.0/1X,14F6.1/1X,13F6.1/1X,14F6.2/1X,13F6.2)

  ENDDO loop1

  265 CONTINUE

  CALL REWIND_BIAS(UNIT=10)

  WRITE (6,270) LABSEL,NSEL
  270 FORMAT (/1X,'NUMBER OF DATA REJECTED/ACCEPTED'/1X,10A10/1X,10I10)

  WRITE (6,262) (I,I=-10,10), IREJ8
  262 FORMAT (/1X,'DISTRIBUTION OF QC CHANNEL DEPARTURES'/1X,21I5/1X,21I5)

  WHERE (NOBS(1:JVEC) /= 0)
    VMEAN(1:JVEC) = VMEAN(1:JVEC)/NOBS(1:JVEC)
    VSTD(1:JVEC) = VSTD(1:JVEC)/NOBS(1:JVEC) - VMEAN(1:JVEC)**2
    VSTD(1:JVEC) = SQRT(MAX(0.0_LONG,VSTD(1:JVEC)))
  END WHERE

  WRITE (6,288)
  288 FORMAT (/1X,'FIRST PASS: MEANS AND STANDARD DEVIATIONS')

  VMN(1:NCHAN)=VMEAN(1:NCHAN)
  VSTD0(1:NCHAN)=VSTD(1:NCHAN)

  DO J=1, NY
    JV = IYREG(J)
    WRITE (6,289) JV, NOBS(JV), VMEAN(JV+NCHAN), VSTD(JV+NCHAN), VMEAN(JV), VSTD(JV)
    289 FORMAT (1X,I5,I10,4F15.2)
  ENDDO 

!-----------------------------------------------------------------------------
!     3.   SECOND PASS THROUGH DATA, EXTRA Q.C.
!          ------ ---- ------- ----- ----- ----

  300 CONTINUE

  ISEL = 0
  LSEL1 = 0
  LSEL2 = 0

  Int_Read = .FALSE.
  OPEN(40,FORM='UNFORMATTED')                      ! Previous Internal State

  READ(40,ERR=310,END=310) Int_Date

  READ(40,ERR=310,END=310) NBAND
  READ(40,ERR=310,END=310) NBANDL

  READ(40,ERR=310,END=310) VMEAN
  READ(40,ERR=310,END=310) VSTD
  READ(40,ERR=310,END=310) NOBS
  READ(40,ERR=310,END=310) NSEL

  READ(40,ERR=310,END=310) YBAR
  READ(40,ERR=310,END=310) YCOV
  READ(40,ERR=310,END=310) XBAR
  READ(40,ERR=310,END=310) XYCOV
  READ(40,ERR=310,END=310) XCOV
  READ(40,ERR=310,END=310) NOBSY

  CLOSE(40)
  Int_Read = .TRUE.

  310 CONTINUE

  IF (.NOT. Int_Read) THEN
    PRINT *, 'INTERNAL STATE FILE PROBLEM - CREATING NEW STATE FILE'
    NBAND = 0
    NBANDL = 0
    VMEAN = 0.0
    VSTD = 0.0
    NOBS = 0
    NSEL = 0
    YBAR = 0.0
    YCOV = 0.0
    XBAR = 0.0
    XYCOV = 0.0
    XCOV = 0.0
    NOBSY = 0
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
    OPEN(UNIT=89,FILE='sonde_mask.dat')
    OPEN(UNIT=90,FILE='nh_thin.dat')
    OPEN(UNIT=91,FILE='cover.dat')
  ENDIF

  clear_fail = .FALSE.

loop2:&
  DO

    IF (.NOT. clear_fail) THEN
      CALL READ_BIAS(UNIT=10,RADS=tovs,IERR=ierr)                   ! Read in data
      IF (ierr /= 0) EXIT loop2
!     tovs%scan_pos = GET_SCAN_RTOVS(NINT(tovs%header(13)))

      IF (LSCAN) THEN
        JSCAN = tovs%scan_pos
        CALL GET_SCORR(NCHAN,SCORR(1:NCHAN),tovs%lat,VMNRLB,JSCAN)
      ELSE
        JSCAN = 10
        SCORR(1:NCHAN) = 0.0
      ENDIF

      VEC(1:NCHAN) = tovs%deviation(1:NCHAN) - SCORR(1:NCHAN)
      VEC(1+NCHAN:2*NCHAN) = tovs%brig_temp(1:NCHAN) - SCORR(1:NCHAN)

    ELSE
      tovs%proc_flag = cloudy
      clear_fail = .FALSE.
    ENDIF

    IF (QC /= 0) THEN
      LICE=.FALSE.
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

    IF ((JSCAN <= 2) .OR. (JSCAN >= 17)) THEN
      NSEL(2) = NSEL(2) + MODE
      IF (QC_stat) WRITE(82,222) tovs%long, tovs%lat, tovs%proc_flag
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

      DO J=1, NY                                               ! Reject silly values
        IF ( USE_CHAN(J,tovs%land,tovs%proc_flag) ) THEN
          JV = IYREG(J)
          IF ((VEC(JV+NCHAN) > VMAX) .OR. (VEC(JV+NCHAN) < VMIN)) THEN
            NSEL(4) = NSEL(4) + MODE
            IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
            IF (QC_stat) WRITE(84,223) tovs%long, tovs%lat, JV, VEC(JV+NCHAN)
 223        FORMAT(1X,2F8.2,I4,F8.2)
            CYCLE loop2
          ENDIF
        ENDIF
      ENDDO

      DO J=1, NY
        IF ( USE_CHAN(J,tovs%land,tovs%proc_flag) ) THEN
          JV = IYREG(J)
          IF (ABS(VEC(JV)) > VDMAX) THEN
            NSEL(5) = NSEL(5) + MODE
            IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
            IF (QC_stat) WRITE(85,223) tovs%long, tovs%lat, JV, VEC(JV)
            CYCLE loop2
          ENDIF
        ENDIF
      ENDDO

      IF ( tovs%proc_flag == clear ) THEN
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
        IF ((VEC(ICH8) > VDHL8) .OR. (VEC(ICH8) < VDLL8)) THEN ! Reject bad channel 8
          NSEL(6) = NSEL(6) + MODE
          IF (reuse_clear) clear_fail = .TRUE.
          IF (QC_stat) WRITE(86,222) tovs%long, tovs%lat, VEC(ICH8), VDHL8, VDLL8
          CYCLE loop2
        ENDIF
      ENDIF

    ENDIF

    IBAND = INT(tovs%lat/30.000001) + 3                      ! Increase sd near poles 
    IF (QC /= 0) THEN
      IF (IBAND == 1) FACX = FAC + 2  
      IF (IBAND == 5) FACX = FAC + 2  
      IF (IBAND == 2) FACX = FAC + 1  
      IF (IBAND == 4) FACX = FAC + 1  
      IF (IBAND == 3) FACX = FAC    
    ELSE
      FACX = FAC
    ENDIF

    DO J=1, NY                                               ! Reject outliers
      JV = IYREG(J)
      IF ( USE_CHAN(J,tovs%land,tovs%proc_flag) .AND. &
           (ABS(VEC(JV)-VMN(JV)) > (VSTD0(JV)*FACX)) ) THEN
        NSEL(7) = NSEL(7) + MODE
        IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
        IF (QC_stat) WRITE(87,224) tovs%long, tovs%lat, JV, VEC(JV), VMN(JV), VSTD0(JV)
 224    FORMAT(1X,2F8.2,I4,3F8.2)
        CYCLE loop2
      ENDIF
    ENDDO

    IF (JMASK == 1) THEN                                     ! Reject data outside
      CALL MASK(tovs%lat,tovs%long,LMASK)                         ! radiosonde mask
      IF (.NOT. LMASK) THEN
        NSEL(8) = NSEL(8) + MODE
        IF (QC_stat) WRITE(89,224) tovs%long, tovs%lat
        CYCLE loop2
      ENDIF
    ENDIF

    IF ((tovs%land == 1) .AND. (tovs%lat > 30.0) .AND. (LCCL)) THEN
      IF (ISEL == ITHIN) THEN                        ! Thin sea north of 30N
        ISEL = 0
      ELSE
        ISEL = ISEL + 1
        NSEL(9) = NSEL(9) + MODE
        IF (QC_stat) WRITE(90,222) tovs%long, tovs%lat
        CYCLE loop2
      ENDIF
    ENDIF

    IF ( (tovs%land == 0) .AND. (LCL1) .AND. (tovs%lat < 60.0) .AND. (tovs%lat >= 30.0) ) THEN
      IF (LSEL1 == LTHIN1) THEN                          ! Thin land bw 30N and 60N
        LSEL1 = 0
      ELSE
        LSEL1 = LSEL1 + 1
        NSEL(9) = NSEL(9) + MODE
        IF (QC_stat) WRITE(90,222) tovs%long, tovs%lat
        CYCLE loop2
      ENDIF
    ENDIF

    IF ( (tovs%land == 0) .AND. (LCL2) .AND. (tovs%lat >= 60.0) ) THEN
      IF (LSEL2 == LTHIN2) THEN                          ! Thin land north of 60N
        LSEL2 = 0
      ELSE
        LSEL2 = LSEL2 + 1
        NSEL(9) = NSEL(9) + MODE
        IF (QC_stat) WRITE(90,222) tovs%long, tovs%lat
        CYCLE loop2
      ENDIF
    ENDIF

    NSEL(10) = NSEL(10) + MODE                                  ! Good data

    NBANDL(IBAND,tovs%land) = NBANDL(IBAND,tovs%land) + MODE
    NBANDL(    6,tovs%land) = NBANDL(    6,tovs%land) + MODE

    NBAND(IBAND) = NBAND(IBAND) + MODE
    NBAND(    6) = NBAND(    6) + MODE

    IF (QC_stat) WRITE(91,222) tovs%long, tovs%lat
    222 FORMAT(1X,6F8.2)

    DO J=1, NY                                                                   ! Means
      IF ( USE_CHAN(J,tovs%land,tovs%proc_flag) ) THEN
        JV = IYREG(J)
        VMEAN(JV) = VMEAN(JV) + VEC(JV)*MODE
        VSTD(JV) = VSTD(JV) + VEC(JV)*VEC(JV)*MODE
        NOBS(JV) = NOBS(JV) + MODE
        NOBS(JV+NCHAN) = NOBS(JV+NCHAN) + MODE
        VMEAN(JV+NCHAN) = VMEAN(JV+NCHAN) + VEC(JV+NCHAN)*MODE
        VSTD(JV+NCHAN) = VSTD(JV+NCHAN) + VEC(JV+NCHAN)*VEC(JV+NCHAN)*MODE
      ENDIF
    ENDDO

    CALL PRED_CONV(PRED(1:NX),tovs%mod_dry(1:40),tovs%mod_hum(1:40),tovs%T_skin)

    DO J=1, NY
      IF ( USE_CHAN(J,tovs%land,tovs%proc_flag) ) THEN
        JV = IYREG(J)

        YBAR(J) = YBAR(J) + VEC(JV)*MODE
        YCOV(J) = YCOV(J) + VEC(JV)*VEC(JV)*MODE

        DO I=1, NX                                               ! Covariances for regression
          XBAR(J,I) = XBAR(J,I) + PRED(I)*MODE
          XYCOV(J,I) = XYCOV(J,I) + VEC(JV)*PRED(I)*MODE
          DO II=1, NX
            XCOV(J,I,II) = XCOV(J,I,II) + PRED(I)*PRED(II)*MODE
          ENDDO
        ENDDO

        NOBSY(J) = NOBSY(J) + MODE

      ENDIF
    ENDDO

  ENDDO loop2

  OPEN(41,FORM='UNFORMATTED')                      ! Dump Current Internal State

  WRITE(41) New_Date

  WRITE(41) NBAND
  WRITE(41) NBANDL

  WRITE(41) VMEAN
  WRITE(41) VSTD
  WRITE(41) NOBS
  WRITE(41) NSEL

  WRITE(41) YBAR
  WRITE(41) YCOV
  WRITE(41) XBAR
  WRITE(41) XYCOV
  WRITE(41) XCOV
  WRITE(41) NOBSY

  CLOSE(41)

  365 CONTINUE

! MEANS AND STANDARD DEVIATIONS AND COVARIANCES

  CALL REWIND_BIAS(UNIT=10)

  WRITE (6,270) LABSEL, NSEL

  WHERE (NOBS(1:JVEC) /= 0)
    VMEAN(1:JVEC) = VMEAN(1:JVEC)/NOBS(1:JVEC)
    VSTD(1:JVEC) = VSTD(1:JVEC)/NOBS(1:JVEC) - VMEAN(1:JVEC)**2
    VSTD(1:JVEC) = SQRT(MAX(0.0_LONG,VSTD(1:JVEC)))
  ENDWHERE

  DO J=1, NY
    IF (NOBSY(J) /= 0) THEN
      YBAR(J) = YBAR(J)/NOBSY(J)
      YCOV(J) = YCOV(J)/NOBSY(J) - YBAR(J)*YBAR(J)
      DO I=1, NX
        XBAR(J,I) = XBAR(J,I)/NOBSY(J)
        XYCOV(J,I) = XYCOV(J,I)/NOBSY(J) - XBAR(J,I)*YBAR(J)
      ENDDO
      DO I=1, NX
        XCOV(J,I,1:NX) = XCOV(J,I,1:NX)/NOBSY(J) - XBAR(J,I)*XBAR(J,1:NX)
      ENDDO
    ENDIF
  ENDDO

  WRITE (6,388)
  388 FORMAT (/1X,'SECOND PASS: MEANS AND STANDARD DEVIATIONS')

  DO J=1, NY
    JV = IYREG(J)
    WRITE (6,289) JV, NOBS(JV), VMEAN(JV+NCHAN), VSTD(JV+NCHAN), VMEAN(JV), VSTD(JV)
  ENDDO

  PRINT *, ' '
  PRINT *, 'PREDICTOR MEANS AND STANDARD DEVIATIONS'
  DO J=1, NY
    PRINT *, ' '
    PRINT *, 'CHANNEL ', IYREG(J), ' NOBSY = ', NOBSY(J)
    DO I=1, NX
      WRITE (6,390) I, XBAR(J,I), SQRT(XCOV(J,I,I))
    ENDDO
  ENDDO
  390 FORMAT (1X,I5,4F15.2)

  WRITE(6,389) (IB,IB=1,6), NBANDL(1:6,0), NBANDL(1:6,1), NBAND(1:6)
  389 FORMAT(//1X,'DATA DISTRIBUTION BY LATITUDE BAND'//5X,6I10/&
             1X,'LAND',3X,6I10/1X,'SEA',4X,6I10/1X,'TOTAL',2X,6I10/)


!----------------------------------------------------------------------------
!       4.   CALCULATE REGRESSION COEFFICIENTS.
!            --------- ---------- ------------

  400 CONTINUE

! Calculate regression coefficients

  DO J=1, NY
    PRINT *, 'REGRESSION : CHANNEL ', IYREG(J)
    CALL REGRESS_ONE(NX,XBAR(J,1:NX),YBAR(J),XCOV(J,1:NX,1:NX),YCOV(J),XYCOV(J,1:NX), &
                     NXEIG,COEF(J,1:NX),COEF0(J),RESERR(J),RESCOV(J,J),XVEC(J,1:NX,1:NX))
  ENDDO

  PRINT *, 'PREDICTOR EIGENVECTORS'
  DO J=1, NY
    PRINT *, ' '
    PRINT *,  'CHANNEL ', IYREG(J)
    DO I=1, NX
      PRINT 888, XVEC(J,1:NX,I)
    ENDDO
  ENDDO
  888 FORMAT(1X,10F12.4)

  XCOEF0 = 0.0
  XRESER = 0.0
  XCOEF = 0.0

  DO JJ=1, NY
    J = IYREG(JJ)
    XCOEF0(J) = COEF0(JJ)
    XRESER(J) = RESERR(JJ)
    DO I=1, NX
      XCOEF(J,I) = COEF(JJ,I)
    ENDDO
  ENDDO
 
!---------------------------------------------------------------------------
!        5.   OUTPUT RESULTS.
!             ------ -------

  500 CONTINUE

! DO IBAND=1, 9
!   WRITE(CBAND,777) IBAND
!   777 FORMAT(I1)
!   DO I=1, NX
!     WRITE(CXEIG,778) I
!     778 FORMAT(I1)
!     OPEN(100*I+IBAND   ,FILE='MSU_2_EV_'//CXEIG//'_'//CBAND//'.scat')
!   ENDDO
! ENDDO

! OUTPUT (OR INPUT) COEFFICIENTS

  coef_sat = tovs%sat_no
  coef_year = tovs%year
  coef_month = tovs%month
  coef_day = 1.0                                    ! Set date to 1st of month

  WRITE (6,*)
  WRITE (6,502) coef_sat, coef_year, coef_month, coef_day
  502  FORMAT (/1X, 'SAT',F7.0,'   YEAR',F5.0,'   MONTH',F5.0,'   DAY',F5.0//&
                1X,3X,' CH    MEAN  STDDEV  RES.SD  COEFFICIENTS')

  DO I=1, NCHAN
    WRITE (6,505) I,VMEAN(I),VSTD(I),XRESER(I),(XCOEF(I,J),J=1,NX),XCOEF0(I)
    505 FORMAT (1X,I3,3F8.2,8F12.5)
  ENDDO

  WRITE (6,508) (IYREG(I),I=1,NY)
  508 FORMAT (/1X,'RESIDUAL ERROR COVARIANCE'/1X,21I6)

  DO J=1, NY
    WRITE (6,510) (RESCOV(I,J),I=1,NY)
  ENDDO
  510 FORMAT (1X,21F6.2)

  WRITE (6,511) (IYREG(I),I=1,NY)
  511 FORMAT (/1X,'RESIDUAL ERROR CORRELATION'/1X,21I6)

  DO J=1, NY
    DO I=1, NY
      RESCOV(I,J) = RESCOV(I,J)/(RESERR(I)*RESERR(J))
    ENDDO
    WRITE (6,510) (RESCOV(I,J),I=1,NY)
  ENDDO

  IF (ICOEF == 0) THEN

    WRITE(11) coef_sat, coef_year, coef_month, coef_day, NX        ! Output coefficients
    DO I=1, NCHAN
      WRITE (11) I, VMEAN(I), VSTD(I), XRESER(I), (XCOEF(I,J),J=1,NX), XCOEF0(I)
    ENDDO

  ELSE

    READ(16) coef_sat, coef_year, coef_month, coef_day, NX      ! Input external coefficients

    WRITE (6,5140)
    5140 FORMAT (/1X,'EXTERNAL COEFFICIENTS USED:')
    WRITE (6,502) coef_sat, coef_year, coef_month, coef_day

    DO I=1, NCHAN
      READ(16) II, VMEAN(I), VSTD(I), XRESER(I), (XCOEF(I,J),J=1,NX), XCOEF0(I)
      WRITE(6,505) II, VMEAN(I), VSTD(I), XRESER(I), (XCOEF(I,J),J=1,NX), XCOEF0(I)
    ENDDO

    DO JJ=1, NY
      J = IYREG(JJ)
      COEF0(JJ) = XCOEF0(J)
      COEF(JJ,1:NX)=XCOEF(J,1:NX)
    ENDDO

  ENDIF

! CORRECT DEVIATIONS AND OUTPUT CORRECTED DATA

  NSEL = 0

  ISEL = 0
  LSEL1 = 0
  LSEL2 = 0

  NREC = 0
  NCORR = 0

  NBAND = 0
  NBANDL = 0

  VMNBD = 0.0
  VMNB0 = 0.0
  VSTDBD = 0.0
  VSTDB0 = 0.0

  clear_fail = .FALSE.

loop3:&
  DO
    IF (.NOT. clear_fail) THEN
      CALL READ_BIAS(UNIT=10,RADS=tovs,IERR=ierr)                   ! Read in data
      IF (ierr /= 0) EXIT loop3
!     tovs%scan_pos = GET_SCAN_RTOVS(NINT(tovs%header(13)))

      IF (LSCAN) THEN
        JSCAN = tovs%scan_pos
        CALL GET_SCORR(NCHAN,SCORR(1:NCHAN),tovs%lat,VMNRLB,JSCAN)
      ELSE
        JSCAN = 10
        SCORR(1:NCHAN) = 0.0
      ENDIF

      VEC(1:NCHAN) = tovs%deviation(1:NCHAN) - SCORR(1:NCHAN)
      VEC(1+NCHAN:2*NCHAN) = tovs%brig_temp(1:NCHAN) - SCORR(1:NCHAN)

    ELSE
      tovs%proc_flag = cloudy
      clear_fail = .FALSE.
    ENDIF

    IF (QC /= 0) THEN
      LICE=.FALSE.
      IF ((tovs%T_skin <= (-1.7+273.16)) .AND. (tovs%land == 1)) THEN
        LICE = .TRUE.
      ENDIF
    ENDIF

!   CORRECT DATA

    IF (tovs%sat_no /= ISAT) THEN                           ! Reject wrong satellite
      NSEL(1) = NSEL(1) + 1
      CYCLE loop3
    ENDIF

    IF ((JSCAN <= 2) .OR. (JSCAN >= 17)) THEN               ! Reject edge scan
      NSEL(2) = NSEL(2) + 1
      CYCLE loop3
    ENDIF

    IF (QC /= 0) THEN

      IF ( ((tovs%land == 0) .AND. &
            ((ISURF == 1) .OR. (tovs%header(21) > 2000.0))) .OR. & ! reject land (ISURF=1) or above 2km
           ((tovs%land == 1) .AND. (ISURF == 3)) ) THEN            ! reject sea  (ISURF=3)
        NSEL(3) = NSEL(3) + 1
        CYCLE loop3
      ENDIF

      DO J=1, NY                                               ! Reject silly values
        IF ( USE_CHAN(J,tovs%land,tovs%proc_flag) ) THEN
          JV = IYREG(J)
          IF ((VEC(JV+NCHAN) > VMAX) .OR. (VEC(JV+NCHAN) < VMIN)) THEN
            NSEL(4) = NSEL(4) + 1
            IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
            CYCLE loop3
          ENDIF
        ENDIF
      ENDDO

      DO J=1, NY
        IF ( USE_CHAN(J,tovs%land,tovs%proc_flag) ) THEN
          JV = IYREG(J)
          IF (ABS(VEC(JV)) > VDMAX) THEN
            NSEL(5) = NSEL(5) + 1
            IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
            CYCLE loop3
          ENDIF
        ENDIF
      ENDDO

      IF ( tovs%proc_flag == clear ) THEN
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
        IF ((VEC(ICH8) > VDHL8) .OR. (VEC(ICH8) < VDLL8)) THEN ! Reject bad channel 8
          NSEL(6) = NSEL(6) + 1
          IF (reuse_clear) clear_fail = .TRUE.
          CYCLE loop3
        ENDIF
      ENDIF

    ENDIF

    IBAND = INT(tovs%lat/30.000001) + 3                      ! Increase sd near poles
    IF (QC /= 0) THEN
      IF (IBAND == 1) FACX = FAC + 2
      IF (IBAND == 5) FACX = FAC + 2
      IF (IBAND == 2) FACX = FAC + 1
      IF (IBAND == 4) FACX = FAC + 1
      IF (IBAND == 3) FACX = FAC
    ELSE
      FACX = FAC
    ENDIF

    DO J=1, NY                                               ! Reject outliers
      JV = IYREG(J)
      IF ( USE_CHAN(J,tovs%land,tovs%proc_flag) .AND. &
           (ABS(VEC(JV)-VMN(JV)) > (VSTD0(JV)*FACX)) ) THEN
        NSEL(7) = NSEL(7) + 1
        IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
        CYCLE loop3
      ENDIF
    ENDDO

!  IF (JMASK == 1) THEN                                     ! Reject data outside
!     CALL MASK(tovs%lat,tovs%long,LMASK)                         ! radiosonde mask
!     IF (.NOT. LMASK) THEN
!       NSEL(8) = NSEL(8) + 1
!       CYCLE loop3
!     ENDIF
!   ENDIF

!   IF ((tovs%land == 1) .AND. (tovs%lat > 30.0) .AND. (LCCL)) THEN
!     IF (ISEL == ITHIN) THEN                            ! Thin sea north of 30N
!       ISEL = 0
!     ELSE
!       ISEL = ISEL + 1
!       NSEL(9) = NSEL(9) + 1
!       CYCLE loop3
!     ENDIF
!   ENDIF

!   IF ( (tovs%land == 0) .AND. (LCL1) .AND. (tovs%lat < 60.0) .AND. (tovs%lat >= 30.0) ) THEN
!     IF (LSEL1 == LTHIN1) THEN                          ! Thin land bw 30N and 60N
!       LSEL1 = 0
!     ELSE
!       LSEL1 = LSEL1 + 1
!       NSEL(9) = NSEL(9) + 1
!       CYCLE loop3
!     ENDIF
!   ENDIF

!   IF ( (tovs%land == 0) .AND. (LCL2) .AND. (tovs%lat >= 60.0) ) THEN
!     IF (LSEL2 == LTHIN2) THEN                          ! Thin land north of 60N
!       LSEL2 = 0
!     ELSE
!       LSEL2 = LSEL2 + 1
!       NSEL(9) = NSEL(9) + 1
!       CYCLE loop3
!     ENDIF
!   ENDIF

    NSEL(10)=NSEL(10)+1                                      ! All data from here is QC'D


!   IF (ICOEF == 0) CALL WRITE_BIAS(UNIT=13,RADS=tovs)     ! Output uncorrected buffer
!   Not necessary as data written as uncorrected anyway.
                                                           ! for QC'D records.
    IBAND = INT(tovs%lat/30.000001) + 3                    ! Accumulate banded stats for

    NBANDL(IBAND,tovs%land) = NBANDL(IBAND,tovs%land) + 1
    NBANDL(    6,tovs%land) = NBANDL(    6,tovs%land) + 1

    NBAND(IBAND) = NBAND(IBAND) + 1
    NBAND(    6) = NBAND(    6) + 1

    DO J=1, NY
      IF ( USE_CHAN(J,tovs%land,tovs%proc_flag) ) THEN
        JV = IYREG(J)

        NBAND0(J,IBAND) = NBAND0(J,IBAND) + 1
        NBAND0(J,    6) = NBAND0(J,    6) + 1

        VMNB0(J,IBAND) = VMNB0(J,IBAND) + VEC(JV)
        VMNB0(J,    6) = VMNB0(J,    6) + VEC(JV)

        VSTDB0(J,IBAND) = VSTDB0(J,IBAND) + VEC(JV)*VEC(JV)
        VSTDB0(J,    6) = VSTDB0(J,    6) + VEC(JV)*VEC(JV)

        NBANDL0(J,IBAND,tovs%land) = NBANDL0(J,IBAND,tovs%land) + 1
        NBANDL0(J,    6,tovs%land) = NBANDL0(J,    6,tovs%land) + 1

        VMNBL0(J,IBAND,tovs%land) = VMNBL0(J,IBAND,tovs%land) + VEC(JV)
        VMNBL0(J,    6,tovs%land) = VMNBL0(J,    6,tovs%land) + VEC(JV)

        VSTDBL0(J,IBAND,tovs%land) = VSTDBL0(J,IBAND,tovs%land) + VEC(JV)*VEC(JV)
        VSTDBL0(J,    6,tovs%land) = VSTDBL0(J,    6,tovs%land) + VEC(JV)*VEC(JV)
      ENDIF
    ENDDO

    CALL PRED_CONV(PRED(1:NX),tovs%mod_dry(1:40),tovs%mod_hum(1:40),tovs%T_skin)

    DO J=1, NY
      JV = IYREG(J)
      XCORR(JV) = COEF0(J)
      DO I=1, NX
        XCORR(JV) = XCORR(JV) + COEF(J,I)*PRED(I)
      ENDDO
    ENDDO

    DO J=1, NY
      EVEC(J,1:NX) = 0.0
      DO I=1, NX
        EVEC(J,1:NX) = EVEC(J,1:NX) + XVEC(J,I,1:NX) * PRED(I)
      ENDDO
    ENDDO

!   CALL RANDOM_NUMBER(noise)
!   noise = 0.1*(noise - 0.5)
!   DO I=1, NX
!     WRITE(I*100+IBAND   ,350) EVEC(15,I), VEC(22) + noise
!     WRITE(I*100+6       ,350) EVEC(15,I), VEC(22) + noise
!     WRITE(I*100+7       ,350) EVEC(15,I), XCORR(22)
!     IF (tovs%land == 0) THEN
!       WRITE(I*100+8       ,350) EVEC(15,I), VEC(22) + noise
!     ELSE
!       WRITE(I*100+9       ,350) EVEC(15,I), VEC(22) + noise
!     ENDIF
!     350 FORMAT(1X,2F15.5)
!   ENDDO

    DO J=1, NY                            ! Correct deviations when they are reasonable
      JV = IYREG(J)
      VEC(JV) = VEC(JV) - XCORR(JV)
    ENDDO

!   Write out only scan corrected values.

    tovs%bias_corr(1:NCHAN) = tovs%deviation(1:NCHAN) - VEC(1:NCHAN)   ! Update buffer

    CALL WRITE_BIAS(UNIT=12,RADS=tovs)        ! Output updated buffer for QC'D records
    NREC = NREC + 1

    DO J=1, NY
      IF ( USE_CHAN(J,tovs%land,tovs%proc_flag) ) THEN
        JV = IYREG(J)

        NBANDD(J,IBAND) = NBANDD(J,IBAND) + 1
        NBANDD(J,    6) = NBANDD(J,    6) + 1

        VMNBD(J,IBAND) = VMNBD(J,IBAND) + VEC(JV)
        VMNBD(J,    6) = VMNBD(J,    6) + VEC(JV)

        VSTDBD(J,IBAND) = VSTDBD(J,IBAND) + VEC(JV)*VEC(JV)
        VSTDBD(J,    6) = VSTDBD(J,    6) + VEC(JV)*VEC(JV)

        NBANDDL(J,IBAND,tovs%land) = NBANDDL(J,IBAND,tovs%land) + 1
        NBANDDL(J,    6,tovs%land) = NBANDDL(J,    6,tovs%land) + 1

        VMNBDL(J,IBAND,tovs%land) = VMNBDL(J,IBAND,tovs%land) + VEC(JV)
        VMNBDL(J,    6,tovs%land) = VMNBDL(J,    6,tovs%land) + VEC(JV)

        VSTDBDL(J,IBAND,tovs%land) = VSTDBDL(J,IBAND,tovs%land) + VEC(JV)*VEC(JV)
        VSTDBDL(J,    6,tovs%land) = VSTDBDL(J,    6,tovs%land) + VEC(JV)*VEC(JV)
      ENDIF
    ENDDO

  ENDDO loop3

  565 CONTINUE

  WRITE(6,270) LABSEL, NSEL

  WRITE(6,566) NREC
  566 FORMAT(/1X,I8,' RECORDS WRITTEN')

  WRITE(6,567) NSEL(10)
  567 FORMAT(/1X,I8,' RECORDS CORRECTED')

  WHERE (NBAND0(1:NY,:) /= 0)
    VMNB0(1:NY,:) = VMNB0(1:NY,:)/NBAND0(1:NY,:)
    VSTDB0(1:NY,:) = VSTDB0(1:NY,:)/NBAND0(1:NY,:) - VMNB0(1:NY,:)*VMNB0(1:NY,:)
    VSTDB0(1:NY,:) = SQRT(MAX(0.0_LONG,VSTDB0(1:NY,:)))
  ENDWHERE    

  WHERE (NBANDL0(1:NY,:,:) /= 0)
    VMNBL0(1:NY,:,:) = VMNBL0(1:NY,:,:)/NBANDL0(1:NY,:,:)
    VSTDBL0(1:NY,:,:) = VSTDBL0(1:NY,:,:)/NBANDL0(1:NY,:,:) - VMNBL0(1:NY,:,:)*VMNBL0(1:NY,:,:)
    VSTDBL0(1:NY,:,:) = SQRT(MAX(0.0_LONG,VSTDBL0(1:NY,:,:)))
  ENDWHERE    

  WHERE (NBANDD(1:NY,:) /= 0)
    VMNBD(1:NY,:) = VMNBD(1:NY,:)/NBANDD(1:NY,:)
    VSTDBD(1:NY,:) = VSTDBD(1:NY,:)/NBANDD(1:NY,:) - VMNBD(1:NY,:)*VMNBD(1:NY,:)
    VSTDBD(1:NY,:) = SQRT(MAX(0.0_LONG,VSTDBD(1:NY,:)))
    DVMNBD(1:NY,:) = ABS(VMNBD(1:NY,:)) - ABS(VMNB0(1:NY,:))
    DVSTDB(1:NY,:) = VSTDBD(1:NY,:) - VSTDB0(1:NY,:)
  ENDWHERE    

  WHERE (NBANDDL(1:NY,:,:) /= 0)
    VMNBDL(1:NY,:,:) = VMNBDL(1:NY,:,:)/NBANDDL(1:NY,:,:)
    VSTDBDL(1:NY,:,:) = VSTDBDL(1:NY,:,:)/NBANDDL(1:NY,:,:) - VMNBDL(1:NY,:,:)*VMNBDL(1:NY,:,:)
    VSTDBDL(1:NY,:,:) = SQRT(MAX(0.0_LONG,VSTDBDL(1:NY,:,:)))
  ENDWHERE

! Output to plotting files.
  DO IB=1, 6
    OPEN(UNIT=20+IB,FORM='FORMATTED') ! Means
    OPEN(UNIT=30+IB,FORM='FORMATTED') ! Std Devs.
    JV = 1
    DO J=1, NCHAN
      IF (IYREG(JV) == J) THEN
        WRITE(20+IB,590) J, VMNBD(JV,IB)
        WRITE(30+IB,590) J, VSTDBD(JV,IB)
        JV = JV + 1
      ELSE
        WRITE(20+IB,590) J, 0.0
        WRITE(30+IB,590) J, 0.0
      ENDIF
    ENDDO
    CLOSE(20+IB)
    CLOSE(30+IB)
  ENDDO
  590 FORMAT(1X,I4,2F7.2)

  WRITE(6,577) (IB,IB=1,6), (NBAND(IB),IB=1,6)
  577 FORMAT(//1X,'RESIDUAL MEAN AND STD DEV FOR EACH LAT BAND'/&
               1X,'CORRECTED DATA'/1X,5X,6(I13,5X)/1X,5X,6(I13,5X))
  DO J=1, NY
    WRITE(6,581) IYREG(J), (VMNBD(J,IB),VSTDBD(J,IB),IB=1,6)
  ENDDO
  581 FORMAT (1X,I5,6(4X,2F7.2))

  WRITE(6,578) 'LAND', (IB,IB=1,6), (NBANDL(IB,0),IB=1,6)
  578 FORMAT(//1X,'CORRECTED DATA :',A4/1X,5X,6(I13,5X)/1X,5X,6(I13,5X))
  DO J=1, NY
    WRITE(6,581) IYREG(J), (VMNBDL(J,IB,0),VSTDBDL(J,IB,0),IB=1,6)
  ENDDO

  WRITE(6,578) 'SEA ', (IB,IB=1,6), (NBANDL(IB,1),IB=1,6)
  DO J=1, NY
    WRITE(6,581) IYREG(J), (VMNBDL(J,IB,1),VSTDBDL(J,IB,1),IB=1,6)
  ENDDO

  WRITE(6,582) (IB,IB=1,6),(NBAND(IB),IB=1,6)
  582 FORMAT(//1X,'RESIDUAL MEAN AND STD DEV FOR EACH LAT BAND'/&
               1X,'UNCORRECTED DATA'/1X,5X,6(I13,5X)/1X,5X,6(I13,5X))
  DO J=1, NY
    WRITE(6,581) IYREG(J), (VMNB0(J,IB),VSTDB0(J,IB),IB=1,6)
  ENDDO

  WRITE(6,584) (IB,IB=1,6), (NBAND(IB),IB=1,6)
  584 FORMAT(//1X,'RESIDUAL MEAN AND STD DEV FOR EACH LAT BAND'/&
               1X,'DIFF FOR ABS(MEAN) AND SD'/1X,5X,6(I13,5X)/1X,5X,6(I13,5X))
  DO J=1, NY
    WRITE(6,581) IYREG(J), (DVMNBD(J,IB),DVSTDB(J,IB),IB=1,6)
  ENDDO

!----------------------------------------------------------------------------

  CALL CLOSE_BIAS(UNIT=10)
  CALL CLOSE_BIAS(UNIT=12)


  CONTAINS

    SUBROUTINE GET_SCORR(NCHAN,SCORR,LAT,VMNRLB,JSCAN)

    IMPLICIT NONE

!   Assume JBAND, JPCHAN, JPSCAN, BDIV and BOFF are inherited from main program.
!   Will need to be explicitly defined for 1DVAR, presumably #include in future.

    INTEGER,         INTENT(IN)  :: NCHAN
    REAL(KIND=LONG), INTENT(OUT) :: SCORR(NCHAN)
    REAL,            INTENT(IN)  :: LAT
    REAL(KIND=LONG), INTENT(IN)  :: VMNRLB(JPCHAN,JPSCAN,JBAND)
    INTEGER,         INTENT(IN)  :: JSCAN

    INTEGER :: SBAND
    REAL    :: BLAT

    SBAND = FLOOR(LAT/BDIV) + BOFF
    BLAT = FLOOR(LAT/BDIV)*BDIV

    IF (LAT >= BLAT+BDIV/2) THEN

      IF (SBAND < JBAND) THEN
        SCORR(1:NCHAN) = (LAT -   (BLAT+BDIV/2)) * VMNRLB(1:NCHAN,JSCAN,SBAND+1) / BDIV &
                       + ((BLAT+3*BDIV/2) - LAT) * VMNRLB(1:NCHAN,JSCAN,SBAND  ) / BDIV
      ELSE
        SCORR(1:NCHAN) = VMNRLB(1:NCHAN,JSCAN,SBAND)
      ENDIF

    ELSEIF (LAT < BLAT+BDIV/2) THEN

      IF (SBAND > 1) THEN
        SCORR(1:NCHAN) = (LAT - (BLAT-BDIV/2)) * VMNRLB(1:NCHAN,JSCAN,SBAND  ) / BDIV &
                       + ((BLAT+BDIV/2) - LAT) * VMNRLB(1:NCHAN,JSCAN,SBAND-1) / BDIV
      ELSE
        SCORR(1:NCHAN) = VMNRLB(1:NCHAN,JSCAN,SBAND)
      ENDIF

    ENDIF

    END SUBROUTINE GET_SCORR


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

  END PROGRAM BIASCOR


  SUBROUTINE MASK(PLAT,PLONG,LMASK)

! ROUTINE TO ACCESS RADIOSONDE MASK:
! RETURNS LMASK=.TRUE. IF PLAT,PLONG CLOSE TO RADIOSONDE
! LOCATION.  DISTANCE DEFINED IN CREATION OF MASK.

  REAL,    INTENT(INOUT)  :: PLAT, PLONG
  LOGICAL, INTENT(OUT) :: LMASK

  INTEGER :: IMASK(360,181) = 0
  INTEGER :: IERR, ICL, ILEN
  INTEGER :: CRAYOPEN, CRAYREAD, CRAYCLOSE
  INTEGER :: IUMASK = 39, LOOP = 0 

  INTEGER, SAVE :: INIT = 0 

  CHARACTER(LEN=1) :: C(600000)

  IF (INIT == 0) THEN

    INIT = 1
    ICL = CRAYOPEN('rsmask',0,O'660')
    ILEN = CRAYREAD(ICL,C,600000,0)
    CALL CTOSPI(C,IXL,1,0)
    CALL CTOSPI(C(9),IYL,1,0)

    IF ((IXL /= 360) .OR. (IYL /= 181)) THEN
      WRITE(6,10) IXL, IYL
      10 FORMAT (/1X,'STOP IN MASK: INCOMPATIBLE MASK SIZE:',2I8)
      CALL ABORT
    ENDIF

    ILEN = CRAYREAD(ICL,C,600000,0)
    CALL CTOSPI(C,IMASK(1,1),65160,0)
!   WRITE (6,99) ((IMASK(J,I),J=1,360,4),I=1,181,4)
!   99 FORMAT (1X,90I1)

  ENDIF

  LOOP = LOOP + 1
  IF (PLONG < 0.0) PLONG = PLONG + 360.0
  IX = MOD(NINT(PLONG),360) + 1
  IY = NINT(90.0-PLAT) + 1
  IF (IMASK(IX,IY) == 1) THEN
    LMASK = .TRUE.
  ELSE
    LMASK = .FALSE.
  ENDIF

! IF (LOOP.LE.100) WRITE(6,*) LOOP,PLAT,PLONG,IX,IY,IMASK(IX,IY),LMASK

  RETURN
  END SUBROUTINE MASK

