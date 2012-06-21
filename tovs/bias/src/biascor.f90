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

  IMPLICIT NONE

  INTEGER, PARAMETER :: JPNY=20
  INTEGER, PARAMETER :: JPYEIG=20
  INTEGER, PARAMETER :: JPNX=10
  INTEGER, PARAMETER :: JPXEIG=10
  INTEGER, PARAMETER :: JPBUF=75
  INTEGER, PARAMETER :: JPCHAN=27
  INTEGER, PARAMETER :: JPSCAN=18
  INTEGER, PARAMETER :: JPVEC=2*JPCHAN

  TYPE(BIAS) :: tovs

  REAL(KIND=LONG) :: VMEAN(JPVEC) = 0.0
  REAL(KIND=LONG) :: VCOV(JPVEC,JPVEC) = 0.0
  REAL(KIND=LONG) :: COEF(JPNY,JPNX), COEF0(JPNY)
  REAL(KIND=LONG) :: RESERR(JPNY), RESCOV(JPNY,JPNY)
  REAL(KIND=LONG) :: XRESER(JPCHAN), XCOEF0(JPCHAN), XCOEF(JPCHAN,JPNX)
  REAL(KIND=LONG) :: VEC(JPVEC), VSTD(JPVEC), VMN(JPVEC), VSTD0(JPVEC)

  REAL(KIND=LONG) :: VMNBD(JPVEC,6), VSTDBD(JPVEC,6)
  REAL(KIND=LONG) :: VMNB0(JPVEC,6), VSTDB0(JPVEC,6)
  REAL(KIND=LONG) :: VMNRL(JPCHAN,JPSCAN) = 0.0
  REAL(KIND=LONG) :: DVMNBD(JPVEC,6), DVSTDB(JPVEC,6)

  INTEGER :: NSEL(10) = 0, NBAND(6), NBAN0(6), IREJ8(21) = 0

  CHARACTER(LEN=10) :: LABSEL(10) = (/' WRONG SAT','  PATH 2+3','      LAND', &
                                      '  ROGUE TB',' ROGUE DTB','  BAD CH08', &
                                      '  OUTLIERS','    MASKED','          ', &
                                      '      GOOD'/)

  LOGICAL :: LMASK, LICE, rej_path

  LOGICAL :: LCCL = .FALSE.
  INTEGER :: ISEL = 0

  INTEGER :: IOFF1 = 48, IOFF2 = 21

  REAL :: VMAX = 350.0, VMIN = 150.0, VDMAX = 20.0, FAC = 3.0
  REAL :: RE = 6370.0, HSAT = 850.0 
  REAL :: TCYC = 12.0, TDIFLM = 3.0

  REAL(KIND=LONG) :: PI = 3.141592654_LONG

  INTEGER :: JVEC = JPVEC
  INTEGER :: NBUF = JPBUF
  INTEGER :: NCHAN = JPCHAN
  INTEGER :: KSCAN = JPSCAN

  LOGICAL :: LSCAN = .FALSE.

  INTEGER :: IR, IOFF, IBIN, I, IBAND, II, IV, IB, ierr
  INTEGER :: JS, J, JJ, JCOUNT, JBOX, JMINI, JSCAN, JV
  INTEGER :: NREC, NCORR, path

  REAL(KIND=LONG) :: FACX, XCORR
  REAL(KIND=LONG) :: coef_sat, coef_year, coef_month, coef_day

  INTEGER :: ISAT, ICOEF, ISCAN                     ! Namelist
  LOGICAL :: RTOVS = .FALSE.
  INTEGER :: ITHIN = 0                              ! N Hem Clear+Cloudy thinning(0=off)
  INTEGER :: IP = 1                                 ! Numbers of paths
  INTEGER :: NP(3) = (/32,16,8/)                    ! 32=CLEAR, 16=N*, 8=CLOUDY
  INTEGER :: IXREG(JPNX) = (/49,50,51,0,0,0,0,0,0,0/) ! Predictors
  INTEGER :: IYREG(JPNY) = (/1,2,3,4,5,6,7,8,10,11,12,13,14,15,22,23,24,25,26,27/)
  INTEGER :: NX = JPNX
  INTEGER :: NY = JPNY
  INTEGER :: NXEIG = JPXEIG
  INTEGER :: NYEIG = JPYEIG
  INTEGER :: ICH8  ! N.B.  Q.C. on channel "8" can be set to any channel
  INTEGER :: QC = 2                              ! 2=full QC, 1=cloudy QC, 0=no QC
  LOGICAL :: Calc_Bias = .TRUE.                  ! Set to false if want QC only

  CHARACTER(LEN=12) :: CLD_TYPE = 'CLEAR       '
  INTEGER :: JMASK = 0                           ! 0=nomask, 1=mask
  REAL    :: VDLL8 = -8.0, VDHL8 = 8.0           ! Limits on window chan diffs

  NAMELIST /INPUTS/ ISAT, ICOEF, ISCAN, RTOVS, ITHIN, &
                    IP, NP, NX, IXREG, NY, IYREG, NXEIG, NYEIG, &
                    QC, Calc_Bias, CLD_TYPE, JMASK, VDHL8, VDLL8,ICH8

  PRINT *, 'LONG = ', LONG

!------------------------------------------------------------------------------
!        1.   SETUP.
!             -----
  READ(5,INPUTS,END=100)

  100 CONTINUE

! OPEN INPUT FILE:SCAN BIASES
  OPEN(15,FORM='UNFORMATTED')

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

  IF (ISCAN /= 0) LSCAN = .TRUE.

  IF (ITHIN /= 0) THEN
    DO path=1, IP                       ! Set flag if cloudy soundings used.
      IF (NP(path) == cloudy) THEN      ! For data thinning in N Hemisphere.
        LCCL = .TRUE.
        PRINT *, 'CLOUDY SOUNDINGS USED, N HEM THINNING ON'
        EXIT
      ENDIF
    ENDDO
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
    IF (LSCAN) READ(15) JJ,(VMNRL(J,JS),JS=1,KSCAN)
    WRITE (6,114) J,(VMNRL(J,JS),JS=1,KSCAN)
  ENDDO
  114 FORMAT (1X,I3,18F7.2)

!----------------------------------------------------------------------
!        2.   READ IN DATA, Q.C., CALC MEANS AND VARIANCES.
!             ---- -- ----- ----- ---- ----- --- ---------

  200  CONTINUE

loop1:&
  DO
    CALL READ_BIAS(UNIT=10,RADS=tovs,IERR=ierr)                  ! Read in data
    IF (ierr /= 0) EXIT loop1

    IF (RTOVS) tovs%scan_pos = GET_SCAN_RTOVS(NINT(tovs%header(13)))

    IF (LSCAN) THEN
      JSCAN = tovs%scan_pos
    ELSE
      JSCAN = 10
    ENDIF

    VEC(1:NCHAN) = tovs%deviation(1:NCHAN) - VMNRL(1:NCHAN,JSCAN)
    VEC(1+NCHAN:2*NCHAN) = tovs%brig_temp(1:NCHAN) - VMNRL(1:NCHAN,JSCAN)

    IF (QC /= 0) THEN
      LICE=.FALSE.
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

!     REJECT LAND (=0; SEA=1) AND (PERHAPS) SEA-ICE
!     IF ((NINT(BUF(19)) /= 1) .OR. LICE) THEN    ! FOR SEA WITHOUT ICE
!     IF (NINT(BUF(19)) /= 0) THEN            ! FOR ALL LAND

      IF (tovs%land /= 1) THEN            ! FOR ALL SEA

!       TDIF = BUF(5) + BUF(6)/60.
!       IF (TDIF > 21.0) TDIF = TDIF-24.
!       TDIF = ABS(TDIF-TCYC)
!       IF ((TDIF > TDIFLM) .OR. (NINT(BUF(4)) /= 1)) THEN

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

    IF (JMASK == 1) THEN                                     ! Reject data outside
      CALL MASK(tovs%lat,tovs%long,LMASK)                         ! radiosonde mask
      IF (.NOT. LMASK) THEN
        NSEL(8) = NSEL(8) + 1
        CYCLE loop1
      ENDIF
    ENDIF

    IF ((tovs%lat > 30.0) .AND. (LCCL)) THEN    ! Thin clear+cloudy north of 30N
      IF (ISEL == ITHIN) THEN
        ISEL = 0
      ELSE
        ISEL = ISEL + 1
        NSEL(9) = NSEL(9) + 1
        CYCLE loop1
      ENDIF
    ENDIF

    NSEL(10) = NSEL(10) + 1                                  ! Good data
    VSTD(1:JVEC) = VSTD(1:JVEC) + VEC(1:JVEC)*VEC(1:JVEC)

!   IF (NSEL(10) <= 10) CALL PRINT_BIAS(tovs) 
!   215 FORMAT (/1X,7F6.0,2F8.2,12F6.0/1X,14F6.1/1X,13F6.1/1X,14F6.2/1X,13F6.2)

    DO J=1, JVEC
      VMEAN(J) = VMEAN(J) + VEC(J)
      VCOV(1:J,J)=VCOV(1:J,J)+VEC(J)*VEC(1:J)
    ENDDO
  ENDDO loop1

  265 CONTINUE

  CALL REWIND_BIAS(UNIT=10)

  WRITE (6,270) LABSEL,NSEL
  270 FORMAT (/1X,'NUMBER OF DATA REJECTED/ACCEPTED'/1X,10A10/1X,10I10)

  WRITE (6,262) (I,I=-10,10), IREJ8
  262 FORMAT (/1X,'DISTRIBUTION OF QC CHANNEL DEPARTURES'/1X,21I5/1X,21I5)


  VMEAN(1:JVEC)=VMEAN(1:JVEC)/NSEL(10)   ! Means and standard deviations

  DO J=1, JVEC
    VSTD(J)=VCOV(J,J)/NSEL(10)-VMEAN(J)**2
  ENDDO

  VSTD(1:JVEC)=SQRT(MAX(0.0_LONG,VSTD(1:JVEC)))

  WRITE (6,288)
  288 FORMAT (/1X,'FIRST PASS: MEANS AND STANDARD DEVIATIONS')

  VMN(1:NCHAN)=VMEAN(1:NCHAN)
  VSTD0(1:NCHAN)=VSTD(1:NCHAN)

  DO J=1, NCHAN
    WRITE (6,289) J, VMEAN(J+NCHAN), VSTD(J+NCHAN), VMEAN(J), VSTD(J)
    289 FORMAT (1X,I5,4F15.2)
  ENDDO 

!-----------------------------------------------------------------------------
!     3.   SECOND PASS THROUGH DATA, EXTRA Q.C.
!          ------ ---- ------- ----- ----- ----

  300 CONTINUE

  VMEAN = 0.0                                    ! Clear matrices
  VCOV = 0.0
  NSEL = 0
  ISEL = 0
  NBAND = 0

loop2:&
  DO
    CALL READ_BIAS(UNIT=10,RADS=tovs,IERR=ierr)                   ! Read in data
    IF (ierr /= 0) EXIT loop2

    IF (RTOVS) tovs%scan_pos = GET_SCAN_RTOVS(NINT(tovs%header(13)))

    IF (LSCAN) THEN
      JSCAN = tovs%scan_pos
    ELSE
      JSCAN=10
    ENDIF

    VEC(1:NCHAN) = tovs%deviation(1:NCHAN) - VMNRL(1:NCHAN,JSCAN)
    VEC(1+NCHAN:2*NCHAN) = tovs%brig_temp(1:NCHAN) - VMNRL(1:NCHAN,JSCAN)

    IF (QC /= 0) THEN
      LICE=.FALSE.
      IF (((VEC(NCHAN+8)-VEC(8)) <= (-1.7+273.16)) .AND. (tovs%land == 1)) LICE = .TRUE.
    ENDIF

!   Q.C.

    IF (tovs%sat_no /= ISAT) THEN                           ! Reject wrong satellite
      NSEL(1) = NSEL(1) + 1
      CYCLE loop2
    ENDIF

    rej_path = .TRUE.
    DO path=1, IP
      IF (tovs%proc_flag == NP(path)) THEN                  ! Reject path 
        rej_path = .FALSE.
        EXIT
      ENDIF
    ENDDO
    IF (rej_path) THEN
      NSEL(2) = NSEL(2) + 1
      CYCLE loop2
    ENDIF

    IF (QC /= 0) THEN

!     REJECT LAND (=0; SEA=1) AND (PERHAPS) SEA-ICE
!     IF ((NINT(BUF(19)) /= 1) .OR. LICE) THEN    ! FOR SEA WITHOUT ICE
!     IF (NINT(BUF(19)) /= 0) THEN            ! FOR ALL LAND

      IF (tovs%land /= 1) THEN            ! FOR ALL SEA

!       TDIF = BUF(5) + BUF(6)/60.
!       IF (TDIF > 21.0) TDIF = TDIF-24.
!       TDIF = ABS(TDIF-TCYC)
!       IF ((TDIF > TDIFLM) .OR. (NINT(BUF(4)) /= 1)) THEN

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

      IF ((QC == 2) .AND. ((VEC(ICH8) > VDHL8) .OR. (VEC(ICH8) < VDLL8))) THEN ! Reject bad channel 8
        NSEL(6) = NSEL(6) + 1
        CYCLE loop2
      ENDIF

    ENDIF

    IBAND = INT(tovs%lat/30.000001) + 3                      ! Increase sd near poles 
    DO J=1, NY                                               ! Reject outliers
      IF (QC /= 0) THEN
        IF (IBAND == 1) FACX = FAC + 2  
        IF (IBAND == 5) FACX = FAC + 2  
        IF (IBAND == 2) FACX = FAC + 1  
        IF (IBAND == 4) FACX = FAC + 1  
        IF (IBAND == 3) FACX = FAC    
      ELSE
        FACX = FAC
      ENDIF
      JV = IYREG(J)
      IF (ABS(VEC(JV)-VMN(JV)) > (VSTD0(JV)*FACX)) THEN
        NSEL(7) = NSEL(7) + 1
        CYCLE loop2
      ENDIF
    ENDDO

    IF (JMASK == 1) THEN                                     ! Reject data outside
      CALL MASK(tovs%lat,tovs%long,LMASK)                         ! radiosonde mask
      IF (.NOT. LMASK) THEN
        NSEL(8) = NSEL(8) + 1
        CYCLE loop2
      ENDIF
    ENDIF

    IF ((tovs%lat > 30.0) .AND. (LCCL)) THEN    ! Thin clear+cloudy north of 30N
      IF (ISEL == ITHIN) THEN
        ISEL = 0
      ELSE
        ISEL = ISEL + 1
        NSEL(9) = NSEL(9) + 1
        CYCLE loop2
      ENDIF
    ENDIF

    NSEL(10) = NSEL(10) + 1                                  ! Good data
    NBAND(IBAND) = NBAND(IBAND) + 1
    NBAND(6) = NBAND(6) + 1

    DO J=1, JVEC
      VMEAN(J) = VMEAN(J) + VEC(J)
      VCOV(1:J,J)=VCOV(1:J,J)+VEC(J)*VEC(1:J)
    ENDDO
  ENDDO loop2

  365 CONTINUE

! MEANS AND STANDARD DEVIATIONS AND COVARIANCES

  CALL REWIND_BIAS(UNIT=10)

  WRITE (6,270) LABSEL, NSEL

  VMEAN(1:JVEC)=VMEAN(1:JVEC)/NSEL(10)   ! Means and standard deviations

  DO J=1, JVEC
    DO I=1, J
      VCOV(I,J) = VCOV(I,J)/NSEL(10) - VMEAN(J)*VMEAN(I)
      VCOV(J,I) = VCOV(I,J)
    ENDDO
  ENDDO

  DO J=1, JVEC
    VSTD(J)=SQRT(MAX(0.0_LONG,VCOV(J,J)))
  ENDDO

  WRITE (6,388)
  388 FORMAT (/1X,'SECOND PASS: MEANS AND STANDARD DEVIATIONS')

  DO J=1, NCHAN
    WRITE (6,289) J, VMEAN(J+NCHAN), VSTD(J+NCHAN), VMEAN(J), VSTD(J)
  ENDDO

  WRITE(6,389) (IB,IB=1,6), (NBAND(IB),IB=1,6)
  389 FORMAT(//1X,'DATA DISTRIBUTION BY LATITUDE BAND'/1X,6I10)

!----------------------------------------------------------------------------
!       4.   CALCULATE REGRESSION COEFFICIENTS.
!            --------- ---------- ------------

  400 CONTINUE

  IF (Calc_Bias) THEN                        ! Calculate regression coefficients

    CALL CALCF2(JVEC,VMEAN,VCOV,IXREG,IYREG,NX,NY,NXEIG,NYEIG,COEF(1:NY,1:NX),&
               COEF0(1:NY),RESERR(1:NY),RESCOV(1:NY,1:NY))
  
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
      505 FORMAT (1X,I3,3F8.2,6F12.5)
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
  
      WRITE(11) coef_sat, coef_year, coef_month, coef_day          ! Output coefficients
      DO I=1, NCHAN
        WRITE (11) I, VMEAN(I), VSTD(I), XRESER(I), (XCOEF(I,J),J=1,NX), XCOEF0(I)
      ENDDO
  
    ELSE
  
      READ(16) coef_sat, coef_year, coef_month, coef_day      ! Input external coefficients
  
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
  
  ENDIF  ! End Calc_Bias branch

! CORRECT DEVIATIONS AND OUTPUT CORRECTED DATA

  NSEL = 0
  ISEL = 0

  NREC = 0
  NCORR = 0

  NBAND = 0
  NBAN0 = 0

  VMNBD = 0.0
  VMNB0 = 0.0
  VSTDBD = 0.0
  VSTDB0 = 0.0

loop3:&
  DO
    CALL READ_BIAS(UNIT=10,RADS=tovs,IERR=ierr)                   ! Read in data
    IF (ierr /= 0) EXIT loop3

    IF (RTOVS) tovs%scan_pos = GET_SCAN_RTOVS(NINT(tovs%header(13)))

    IF (LSCAN) THEN
      JSCAN = tovs%scan_pos
    ELSE
      JSCAN=10
    ENDIF

    VEC(1:NCHAN) = tovs%deviation(1:NCHAN) - VMNRL(1:NCHAN,JSCAN)
    VEC(1+NCHAN:2*NCHAN) = tovs%brig_temp(1:NCHAN) - VMNRL(1:NCHAN,JSCAN)

    IF (QC /= 0) THEN
      LICE=.FALSE.
      IF (((VEC(NCHAN+8)-VEC(8)) <= (-1.7+273.16)) .AND. (tovs%land == 1)) LICE = .TRUE.
    ENDIF

!   CORRECT DATA

    IF (tovs%sat_no /= ISAT) THEN                           ! Reject wrong satellite
      NSEL(1) = NSEL(1) + 1
      CYCLE loop3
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
      CYCLE loop3
    ENDIF

    IF (QC /= 0) THEN

!     REJECT LAND (=0; SEA=1) AND (PERHAPS) SEA-ICE
!     IF ((NINT(BUF(19)) /= 1) .OR. LICE) THEN    ! FOR SEA WITHOUT ICE
!     IF (NINT(BUF(19)) /= 0) THEN                ! FOR ALL LAND

      IF (tovs%land /= 1) THEN                ! FOR ALL SEA

!       TDIF = BUF(5) + BUF(6)/60.
!       IF (TDIF > 21.0) TDIF = TDIF-24.
!       TDIF = ABS(TDIF-TCYC)
!       IF ((TDIF > TDIFLM) .OR. (NINT(BUF(4)) /= 1)) THEN

        NSEL(3) = NSEL(3) + 1
        CYCLE loop3
      ENDIF

      DO J=1, NX                                               ! Reject silly values
        JV = IXREG(J)
        IF ((VEC(JV) > VMAX) .OR. (VEC(JV) < VMIN)) THEN
          NSEL(4) = NSEL(4) + 1
          CYCLE loop3
        ENDIF
      ENDDO
      DO J=1, NY
        JV = IYREG(J)
        IF (ABS(VEC(JV)) > VDMAX) THEN
          NSEL(5) = NSEL(5) + 1
          CYCLE loop3
        ENDIF
      ENDDO

      IF ((QC == 2) .AND. ((VEC(ICH8) > VDHL8) .OR. (VEC(ICH8) < VDLL8))) THEN ! Reject bad channel 8
        NSEL(6) = NSEL(6) + 1
        CYCLE loop3
      ENDIF

    ENDIF

    DO J=1, NY                                               ! Reject outliers
      IF (QC /= 0) THEN
        IBAND = INT(tovs%lat/30.000001) + 3                      ! Increase sd near poles
        IF (IBAND == 1) FACX = FAC + 2
        IF (IBAND == 5) FACX = FAC + 2
        IF (IBAND == 2) FACX = FAC + 1
        IF (IBAND == 4) FACX = FAC + 1
        IF (IBAND == 3) FACX = FAC
      ELSE
        FACX = FAC
      ENDIF
      JV = IYREG(J)
      IF (ABS(VEC(JV)-VMN(JV)) > (VSTD0(JV)*FACX)) THEN
        NSEL(7) = NSEL(7) + 1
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

!   IF ((tovs%lat > 30.0) .AND. (LCCL)) THEN    ! Thin clear+cloudy north of 30N
!     IF (ISEL == ITHIN) THEN
!       ISEL = 0
!     ELSE
!       ISEL = ISEL + 1
!       NSEL(9) = NSEL(9) + 1
!       CYCLE loop3
!     ENDIF
!   ENDIF

    NSEL(10)=NSEL(10)+1                                      ! All data from here is QC'D


!   IF (ICOEF == 0) CALL WRITE_BIAS(UNIT=13,RADS=tovs)     ! Output uncorrected buffer
!   Not necessary as data written as uncorrected anyway.
                                                           ! for QC'D records.
    IBAND = INT(tovs%lat/30.000001) + 3                    ! Accumulate banded stats for
    NBAN0(IBAND) = NBAN0(IBAND) + 1                        ! original data
    NBAN0(6) = NBAN0(6) + 1                                ! (after scan bias correction)

    DO J=1, NY
      JV = IYREG(J)
      VMNB0(JV,IBAND) = VMNB0(JV,IBAND) + VEC(JV)
      VSTDB0(JV,IBAND) = VSTDB0(JV,IBAND) + VEC(JV)*VEC(JV)
      VMNB0(JV,6) = VMNB0(JV,6) + VEC(JV)
      VSTDB0(JV,6) = VSTDB0(JV,6) + VEC(JV)*VEC(JV)
    ENDDO

    IF (Calc_Bias) THEN                  ! Correct deviations when they are reasonable
      DO J=1, NY
        JV = IYREG(J)
        XCORR = COEF0(J)
        DO I=1, NX
          IV = IXREG(I)
          XCORR = XCORR + COEF(J,I)*VEC(IV)
        ENDDO
        VEC(JV) = VEC(JV) - XCORR
      ENDDO
      tovs%bias_corr(1:NCHAN) = tovs%deviation(1:NCHAN) - VEC(1:NCHAN)   ! Update buffer
    ELSE
      VEC(1:NCHAN) = tovs%deviation(1:NCHAN) - tovs%bias_corr(1:NCHAN)   ! Use old correction
    ENDIF

    CALL WRITE_BIAS(UNIT=12,RADS=tovs)        ! Output updated buffer for QC'D records
    NREC = NREC + 1

    IBAND = INT(tovs%lat/30.000001) + 3
    NBAND(IBAND) = NBAND(IBAND) + 1
    NBAND(6) = NBAND(6) + 1
    DO J=1, NY
      JV = IYREG(J)
      VMNBD(JV,IBAND) = VMNBD(JV,IBAND) + VEC(JV)
      VSTDBD(JV,IBAND) = VSTDBD(JV,IBAND) + VEC(JV)*VEC(JV)
      VMNBD(JV,6) = VMNBD(JV,6) + VEC(JV)
      VSTDBD(JV,6) = VSTDBD(JV,6) + VEC(JV)*VEC(JV)
    ENDDO

  ENDDO loop3

  565 CONTINUE

  WRITE(6,270) LABSEL, NSEL

  WRITE(6,566) NREC
  566 FORMAT(/1X,I8,' RECORDS WRITTEN')

  WRITE(6,567) NSEL(10)
  567 FORMAT(/1X,I8,' RECORDS CORRECTED')

  DO JV=1, NY
    J = IYREG(JV)
    WHERE (NBAND /= 0)
      VMNBD(J,:) = VMNBD(J,:)/NBAND(:)
      VSTDBD(J,:) = VSTDBD(J,:)/NBAND(:) - VMNBD(J,:)**2
      VSTDBD(J,:) = SQRT(MAX(0.0_LONG,VSTDBD(J,:)))
      VMNB0(J,:) = VMNB0(J,:)/NBAN0(:)
      VSTDB0(J,:) = VSTDB0(J,:)/NBAN0(:) - VMNB0(J,:)**2
      VSTDB0(J,:) = SQRT(MAX(0.0_LONG,VSTDB0(J,:)))
      DVMNBD(J,:) = ABS(VMNBD(J,:)) - ABS(VMNB0(J,:))
      DVSTDB(J,:) = VSTDBD(J,:) - VSTDB0(J,:)
    END WHERE
  ENDDO

! Output to plotting files.
  DO IB=1, 6
    OPEN(UNIT=20+IB,FORM='FORMATTED') ! Means
    OPEN(UNIT=30+IB,FORM='FORMATTED') ! Std Devs.
    DO J=1, NCHAN
      WRITE(20+IB,590) J, VMNBD(J,IB)
      WRITE(30+IB,590) J, VSTDBD(J,IB)
    ENDDO
    CLOSE(20+IB)
    CLOSE(30+IB)
  ENDDO
  590 FORMAT(1X,I4,2F7.2)

  WRITE(6,577) (IB,IB=1,6), (NBAND(IB),IB=1,6)
  577 FORMAT(//1X,'RESIDUAL MEAN AND STD DEV FOR EACH LAT BAND'/&
               1X,'CORRECTED DATA'/1X,5X,6(I13,5X)/1X,5X,6(I13,5X))
  DO JV=1, NY
    J = IYREG(JV)
    WRITE(6,581) J, (VMNBD(J,IB),VSTDBD(J,IB),IB=1,6)
  ENDDO
  581 FORMAT (1X,I5,6(4X,2F7.2))

  WRITE(6,582) (IB,IB=1,6),(NBAN0(IB),IB=1,6)
  582 FORMAT(//1X,'RESIDUAL MEAN AND STD DEV FOR EACH LAT BAND'/&
               1X,'UNCORRECTED DATA'/1X,5X,6(I13,5X)/1X,5X,6(I13,5X))
  DO JV=1, NY
    J = IYREG(JV)
    WRITE(6,581) J, (VMNB0(J,IB),VSTDB0(J,IB),IB=1,6)
  ENDDO

  WRITE(6,584) (IB,IB=1,6), (NBAN0(IB),IB=1,6)
  584 FORMAT(//1X,'RESIDUAL MEAN AND STD DEV FOR EACH LAT BAND'/&
               1X,'DIFF FOR ABS(MEAN) AND SD'/1X,5X,6(I13,5X)/1X,5X,6(I13,5X))
  DO JV=1, NY
    J = IYREG(JV)
    WRITE(6,581) J, (DVMNBD(J,IB),DVSTDB(J,IB),IB=1,6)
  ENDDO

!----------------------------------------------------------------------------

  CALL CLOSE_BIAS(UNIT=10)
  CALL CLOSE_BIAS(UNIT=12)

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
      STOP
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

