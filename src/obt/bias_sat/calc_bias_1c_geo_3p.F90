  PROGRAM BIASCOR

  USE MOD_RAD_BIAS_1C

  USE mod_bias_qc, ONLY : meteo_qc, meteo_qc_stray, goes_qc

! PURPOSE.
! --------
! To calculate spatially varying bias correction COEFFICIENTS
! for TOVS using model bias predictors.

! EXTERNALS.
! ----------
! REGRESS_ONE

! REFERENCE.
! ----------
! Harris and Kelly 1998.

! AUTHOR.
! -------
! J.R.Eyre       *ECMWF*        13/05/93.
!
! MODIFICATIONS.
! --------------
! Conversion TO F90 B.Harris 16/12/96.
! New model bias correction B.Harris Feb 97.
! Addition of land channels May 97.
! Adaption to 1C data B.Harris Jan 99.
!
! Additional counters for number of obs used/rejected etc. C.Koepken May 2000

  IMPLICIT NONE

  INTEGER, PARAMETER :: JPNY=27
  INTEGER, PARAMETER :: JPNX=8
  INTEGER, PARAMETER :: JPXEIG=10
  INTEGER, PARAMETER :: JPCHAN=27
  INTEGER, PARAMETER :: JPSCAN=30

  INTEGER, PARAMETER :: JBAND=18
  INTEGER, PARAMETER :: BOFF = JBAND/2 + 1
  REAL,    PARAMETER :: BDIV = 180.0/JBAND + 0.0001

  TYPE(BIAS) :: tovs

  REAL(KIND=JPIL) :: vmean_dep(JPCHAN), vmean_abs(JPCHAN)
  REAL(KIND=JPIL) :: vec_dep(JPCHAN), vec_abs(JPCHAN)
  REAL(KIND=JPIL) :: vstd_dep(JPCHAN), vstd_abs(JPCHAN)

  REAL :: pred(JPNX)

  REAL(KIND=JPIL) :: xbar(JPNY,JPNX), ybar(JPNY)
  REAL(KIND=JPIL) :: xcov(JPNY,JPNX,JPNX), ycov(JPNY), xycov(JPNY,JPNX)
  REAL(KIND=JPIL) :: coef(JPNY,JPNX), coef0(JPNY)
  REAL(KIND=JPIL) :: reserr(JPNY), rescov(JPNY,JPNY)
  REAL(KIND=JPIL) :: xvec(JPNY,JPNX,JPNX)

  REAL(KIND=JPIL) :: xreser(JPCHAN), xcoef0(JPCHAN), xcoef(JPCHAN,JPNX)

  REAL(KIND=JPIL) :: vmnbd(JPNY,6), vstdbd(JPNY,6)
  REAL(KIND=JPIL) :: vmnbdl(JPNY,6,0:1), vstdbdl(JPNY,6,0:1)
  REAL(KIND=JPIL) :: vmnb0(JPNY,6), vstdb0(JPNY,6), vmna0(JPNY,6)
  REAL(KIND=JPIL) :: vmnbl0(JPNY,6,0:1), vstdbl0(JPNY,6,0:1), vmnal0(JPNY,6,0:1)
  REAL(KIND=JPIL) :: dvmnbd(JPNY,6), dvstdb(JPNY,6)
  REAL(KIND=JPIL) :: vmnRL(JPCHAN,JPSCAN) = 0.0
  REAL(KIND=JPIL) :: vmnrlb(JPCHAN,JPSCAN,JBAND) = 0.0

  REAL(KIND=JPIL) :: smnb0(JPNY,6), sstdbd(JPNY,6), smna0(JPNY,6)
  REAL(KIND=JPIL) :: smnbd(JPNY,6)
  REAL(KIND=JPIL) :: SCORR(JPCHAN)

  INTEGER :: nsel(10),  irej8(21)
  INTEGER :: nobs(JPCHAN)
  INTEGER :: nobsy(JPNY)

  INTEGER :: nband(6), nbandl(6,0:1), n_band_ch(3,6,JPNY,0:1) = 0
  INTEGER :: ifsflag,iflag,idummy   ! flagged from FB-file (recoded in biasprep_...)
  INTEGER :: nbandfl(9,JPCHAN,6)=0  ! flagged nobs counters per (flag,channel,band)
  INTEGER :: nband0(JPNY,6), nbandd(JPNY,6)
  INTEGER :: nbandl0(JPNY,6,0:1), nbanddl(JPNY,6,0:1)

  CHARACTER(LEN=10) :: labsel(10) = (/' WRONG SAT','  PATH 2+3','      LAND', &
                                      '  ROGUE TB',' ROGUE DTB','  BAD CH10', &
                                      '  OUTLIERS','    MASKED','  OTHER QC', &
                                      '      GOOD'/)

  LOGICAL :: LMASK, LICE, l_qc, l_geos_qc=.false., l_sea

  INTEGER :: IOFF1 = 48, IOFF2 = 21

  REAL :: VMAX = 350.0, VMIN = 50.0, VDMAX = 50.0
  REAL :: RE = 6370.0, HSAT = 850.0 
  REAL :: TCYC = 12.0, TDIFLM = 3.0
  REAL :: VDLL8, VDHL8 

  LOGICAL :: lscan = .FALSE.
  LOGICAL :: clear_fail

  INTEGER :: IR, ibin, I, iband, iproc, II, IV, ib, ierr
  INTEGER :: JS, J, JJ, JCOUNT, JBOX, JMINI, JSCAN, jv, IIV, JJV, sband
  INTEGER :: nrec, path
  INTEGER :: ssel(5,3)
  INTEGER :: lsel(5,3)

  CHARACTER(LEN=1) :: CBAND, CXEIG
  REAL             :: noise

  REAL(KIND=JPIL) :: facx, xcorr(JPCHAN)
  REAL(KIND=JPIL) :: coef_sat, coef_year, coef_month, coef_day, coef_time

  INTEGER :: ISAT, ICOEF, ISCAN                     ! Namelist
  LOGICAL :: RTOVS = .FALSE.
  INTEGER :: STHIN(5,3) = 1                         ! Band Sea Thinning (1=none)
  INTEGER :: LTHIN(5,3) = 1                         ! Band Land Thinning (1=none)
  LOGICAL :: reuse_clear = .FALSE.                  ! Reuse dodgy clears as cloudy
  INTEGER :: IYREG(JPNY) = (/1,2,3,4,5,6,7,8,10,11,12,13,14,15,22,23,24,25,26,27,0,0,0,0,0,0,0/)
  INTEGER :: ICLR(JPNY)  = (/1,1,1,1,1,1,1,1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,0,0,0,0,0,0,0/)
  INTEGER :: INST(JPNY)  = (/0,0,0,0,0,0,0,0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,0,0,0,0,0,0,0/)
  INTEGER :: ICLD(JPNY)  = (/1,1,1,0,0,0,0,0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1,0,0,0,0,0,0,0/)
  INTEGER :: LNDCH(JPNY) = (/1,1,1,1,1,1,0,0, 0, 1, 1, 0, 0, 1, 0, 1, 1, 1, 1, 1,0,0,0,0,0,0,0/)
  INTEGER :: NX = JPNX
  INTEGER :: NY = JPNY
  INTEGER :: KSCAN = JPSCAN
  INTEGER :: NXEIG = JPXEIG
  INTEGER :: QC = 1                              ! 1=full QC, 0=no QC
  LOGICAL :: QC_stat = .FALSE.
  INTEGER :: ICH8 = 8                            ! N.B.  Q.C. on channel "8" can be set to any channel
  LOGICAL :: Calc_Bias = .TRUE.                  ! Set to false if want QC only
  INTEGER :: ISURF = 1                           ! 1=sea only, 2=land+sea, 3=land only
  INTEGER :: JMASK = 0                           ! 0=nomask, 1=mask
  REAL    :: VDLL8_sea  =  -4.0, VDHL8_sea  =  4.0        ! Limits on window chan diffs
  REAL    :: VDLL8_land =  -6.0, VDHL8_land =  4.0        ! Limits on window chan diffs
  REAL    :: VDLL8_ice  = -10.0, VDHL8_ice  =  4.0        ! Limits on window chan diffs
  REAL    :: FAC = 3.0                                    ! Number of SD' for QC
  INTEGER :: CDATE = 1998010105                           ! Current Date
  INTEGER :: IRTYPE = 0                                   ! Sensor type
  INTEGER :: IPRED = 0,NUMCH                              ! Switch to use predictors from feedback
  INTEGER :: IRADDP= 0                                    ! Switch to use FG AN DEP 
  INTEGER :: NUM_FLAGS = 0                       ! Switch for output of numbers of flagged data
                                                 ! in history files
  REAL    :: rlat=0., rlon=0., radmax=999.  ,&   ! geo coordinates for area selection of stats
             distkm,distdeg
  LOGICAL :: lgeo_sel=.false., land_sea=.false.

  NAMELIST /INPUTS/ ISAT, ICOEF, ISCAN, KSCAN, RTOVS, STHIN, LTHIN, reuse_clear, &
                    NX, NY, IYREG, ICLR, INST, ICLD, LNDCH, NXEIG, &
                    QC, ISURF, JMASK, QC_stat, Calc_Bias, ICH8, IRTYPE, &
                    VDHL8_sea, VDLL8_sea, VDHL8_land, VDLL8_land, VDHL8_ice, VDLL8_ice, &
                    FAC, IPRED, CDATE, IRADDP, NUM_FLAGS, rlat, rlon, radmax, land_sea, &
                    l_geos_qc
 print * ,'  '
 print * ,' start program calc_bias_1c_geosel '
 print * ,'  '
!------------------------------------------------------------------------------
!        1.   SETUP.
!             -----
  READ(5,INPUTS,END=100)
  print * ,' namelist '
  write(6,INPUTS)

!
  print *,rlat, rlon, radmax, land_sea

  100 CONTINUE
  
! VTPR radiances : isat 200 - 204 (no IRTYPE)
! IF (ISAT >= 200 .AND. ISAT <= 204 ) THEN
!    NUMCH = 8
! METEOSAT radiances
  IF(IRTYPE == 0 .AND. ISAT >= 50 .AND. ISAT <= 59 ) THEN
     NUMCH = 2
! GOES Imager radiances
  ELSEIF(IRTYPE == 0 .AND. ISAT >= 250 .AND. ISAT < 260 ) THEN
     NUMCH = 4
! NOAA radiances
  ELSEIF(IRTYPE == 0 .AND. ISAT > 204 .AND. ISAT < 250 ) THEN
     NUMCH = 20
! MSG radiances : SEVIRI
  ELSEIF(IRTYPE == 0 .AND. ISAT >= 70 .AND. ISAT <= 79 ) THEN
     NUMCH = 8
  ENDIF
  IF(IRTYPE == 1 ) NUMCH = 4 
  IF(IRTYPE == 2 ) NUMCH = 3 
  IF(IRTYPE == 3 ) NUMCH = 15
  IF(IRTYPE == 4 ) NUMCH = 5
  IF(IRTYPE == 6 ) NUMCH = 7

  IF (ISCAN /= 0) lscan = .TRUE.

! check geographical selection
  IF (radmax < 999.) THEN
     PRINT *,'do geographical selection :'
     PRINT *,'choose data around ',rlat,rlon,' within radius ',radmax
     lgeo_sel=.true.
  ENDIF

! Adjust thinning parameters (n -> n-1)
  STHIN = STHIN - 1
  LTHIN = LTHIN - 1

  IF (lscan) THEN                         ! Scan Biases
!   OPEN(15,FORM='UNFORMATTED')
    OPEN(115,FORM='UNFORMATTED')
  ENDIF

  CALL OPEN_BIAS(UNIT=10)     ! Input data from SELECT

    coef_sat   = ISAT
    coef_year  = REAL(CDATE/1000000)
    coef_month = REAL(MOD(CDATE,1000000)/10000)
    coef_day   = REAL(MOD(CDATE,10000)/100)                  ! Set date
    coef_time  = REAL(MOD(CDATE,100))

  IF (Calc_Bias) THEN                            ! Calculate regression coefficients

  OPEN(11,FORM='UNFORMATTED') ! Generated COEFFICIENTS for output

  CALL OPEN_BIAS(UNIT=12,MODE='NEW') ! Corrected output 'cor' bias file

  WRITE (6,105) ISAT,ICOEF,ISCAN,JMASK ! SATELLITE ID: NOAA-10 = 208., NOAA-14 = 206.
  105 FORMAT (//,1X,'SATELLITE ID:   ',I5/ &
                 1X,'WHICH COEFFS? (0 = CALCD HERE, 1 = EXTERNAL):   ',I5/ &
                 1X,'SCAN BIASES APPLIED (NO/YES = 0/1):   ',I5/ &
                 1X,'RADIOSONDE MASK APPLIED ? (NO/YES =0/1):   ',I5)

! Read scan biases

  WRITE (6,112) (JS,JS=1,KSCAN)
  112 FORMAT(/1X,'SCAN DEPENDENT BIASES APPLIED'/1X,3X,18I7/(4X,18I7))

! IF (lscan .AND. (ISCAN == 2)) THEN       ! skip over mean biases
!   DO J=1, JPCHAN
!     READ(15) 
!   ENDDO
! ENDIF

  DO J=1, JPCHAN                     ! get scan biases required      
    IF (lscan) THEN
      DO sband=1,JBAND
        READ(115) JJ, vmnrlb(J,1:KSCAN,sband)
      ENDDO
    ENDIF
  ENDDO

  IF (QC_stat) THEN
    DO J=1, NUMCH                      ! printout
      IF (lscan) THEN
        DO sband=1,JBAND
           WRITE (6,114) J, vmnrlb(J,1:KSCAN,sband)
        ENDDO
      ENDIF
    ENDDO
    PRINT *, ' '
  ENDIF
  114 FORMAT (1X,I3,18F7.3/(4X,18F7.3))

!-----------------------------------------------------------------------------

! Read in total core arrays.

  OPEN(13,FORM='UNFORMATTED')

  READ(13) nobs(:)
  READ(13) vmean_dep(:)
  READ(13) vstd_dep(:)
  READ(13) vmean_abs(:)
  READ(13) vstd_abs(:)

  READ(13) nbandl(:,:)
  READ(13) nband(:)
  READ(13) n_band_ch(:,:,:,:)

  READ(13) ybar(:)
  READ(13) ycov(:)
  READ(13) xbar(:,:)
  READ(13) xycov(:,:)
  READ(13) xcov(:,:,:)
  READ(13) nobsy(:)

  CLOSE(13)

!-----------------------------------------------------------------------------

! Calculate means, standard deviations and covariances

  WHERE (nobs(:) /= 0)
    vmean_dep(:) = vmean_dep(:)/nobs(:)
    vstd_dep(:)  = vstd_dep(:)/nobs(:) - vmean_dep(:)**2
    vstd_dep(:)  = SQRT(MAX(0.0_JPIL,vstd_dep(:)))
    vmean_abs(:) = vmean_abs(:)/nobs(:)
    vstd_abs(:)  = vstd_abs(:)/nobs(:) - vmean_abs(:)**2
    vstd_abs(:)  = SQRT(MAX(0.0_JPIL,vstd_abs(:)))
  ENDWHERE

  DO j=1, NY
    IF (nobsy(j) /= 0) THEN
      ybar(j) = ybar(j)/nobsy(j)
      ycov(j) = ycov(j)/nobsy(j) - ybar(j)*ybar(j)
      DO i=1, NX
        xbar(j,i) = xbar(j,i)/nobsy(j)
        xycov(j,i) = xycov(j,i)/nobsy(j) - xbar(j,i)*ybar(j)
      ENDDO
      DO i=1, NX
        xcov(j,i,1:NX) = xcov(j,i,1:NX)/nobsy(j) - xbar(j,i)*xbar(j,1:NX)
      ENDDO
    ENDIF
  ENDDO

  WRITE (6,388)
  388 FORMAT (/1X,'SECOND PASS: MEANS AND STANDARD DEVIATIONS')

  DO J=1, NY
    jv = IYREG(J)
    WRITE (6,289) jv, nobs(jv), vmean_abs(jv), vstd_abs(jv), vmean_dep(jv), vstd_dep(jv)
    289 FORMAT (1X,I5,I10,4F15.2)
  ENDDO

  PRINT *, ' '
  PRINT *, 'PREDICTOR MEANS AND STANDARD DEVIATIONS'
  DO J=1, NY
    PRINT *, ' '
    PRINT *, 'CHANNEL ', IYREG(J), ' NOBSY = ', nobsy(J)
    DO I=1, NX
      WRITE (6,390) I, xbar(J,I), SQRT(xcov(J,I,I))
    ENDDO
  ENDDO
  390 FORMAT (1X,I5,4F15.2)

  WRITE(6,389) '(land)', (ib,ib=1,6), (8,16,32,i=1,6)
  DO J=1, NY
    jv = IYREG(J)
    IF (MAXVAL(n_band_ch(1:3,1:6,J,0)) > 0) WRITE(6,392) jv, n_band_ch(1:3,1:6,J,0)
  ENDDO

  WRITE(6,389) '(sea)', (ib,ib=1,6), (8,16,32,i=1,6)
  DO J=1, NY
    jv = IYREG(J)
    IF (MAXVAL(n_band_ch(1:3,1:6,J,1)) > 0) WRITE(6,392) jv, n_band_ch(1:3,1:6,J,1)
  ENDDO

  WRITE(6,391)  nband(1:6)

  389 FORMAT(//1X,'Data distribution by latitude band ',A//,2X,6I18,/10X,6(3I5,3X))
  392 FORMAT(1X,I4,5X,6(3I5,3X))
  391 FORMAT(/1X,'Total',I15,5I18)


!----------------------------------------------------------------------------
!       4.   CALCULATE REGRESSION COEFFICIENTS.
!            --------- ---------- ------------

! METEOSAT : eliminate Tskin=position 3 from predictors, use IWV at 3rd place
!!! IF(IRTYPE == 0 .AND. ISAT < 200 ) THEN
     PRINT *,'WARNING/INFO : METEOSAT uses a fixed set of 3 predictors,'
     PRINT *,'               predictors used are index=1,2,4, (3=Tskin eliminated)'
     PRINT *,'               i.e. regression is done with NX=3, but coeffs are then'
     PRINT *,'                    stored as co,c1,c2,c3=0,c4 and reset NX=4'
     xbar(:,3)=xbar(:,4)
     xcov(:,1:4,3)=xcov(:,1:4,4)
     xcov(:,3,1:3) =xcov(:,4,1:3)
     xycov(:,3)=xycov(:,4)
     NX=3
!!!  ENDIF
! end modif


    DO J=1, NY
      PRINT *, 'REGRESSION : CHANNEL ', IYREG(J)
      CALL REGRESS_ONE(NX,xbar(J,1:NX),ybar(J),xcov(J,1:NX,1:NX),ycov(J),xycov(J,1:NX), &
                       NXEIG,coef(J,1:NX),coef0(J),reserr(J),rescov(J,J),xvec(J,1:NX,1:NX))
    ENDDO

    PRINT *, 'PREDICTOR EIGENVECTORS'
    DO J=1, NY
      PRINT *, ' '
      PRINT *,  'CHANNEL ', IYREG(J)
      DO I=1, NX
        PRINT 888, xvec(J,1:NX,I)
      ENDDO
    ENDDO
    888 FORMAT(1X,10F12.4)

! METEOSAT : fill original 4 predictors, but put coef=0 for predictor 3=Tskin
! (reason: in IFS for nx=3, the used predictors would be T300-1000, T50-100, Tskin
!  thus, set influence of Tskin to 0 and use 4 predictors (T300-1000,T50-100,Tskin,IWV)
!!!    IF(IRTYPE == 0 .AND. ISAT < 200 ) THEN
       coef(1:NY,4) = coef(1:NY,3)
       coef(1:NY,3) = 0.
       NX=4
!!!    ENDIF


    xcoef0 = 0.0
    xreser = 0.0
    xcoef = 0.0

    DO JJ=1,NY
      J = IYREG(JJ)
      xcoef0(J) = coef0(JJ)
      xreser(J) = reserr(JJ)
      DO I=1, NX
        xcoef(J,I) = coef(JJ,I)
      ENDDO
    ENDDO

!        5.   OUTPUT RESULTS.
!             ------ -------

!   OUTPUT (OR INPUT) COEFFICIENTS
  print * , 'date time ',CDATE

!   coef_sat   = ISAT
!   coef_year  = REAL(CDATE/1000000)
!   coef_month = REAL(MOD(CDATE,1000000)/10000)
!   coef_day   = REAL(MOD(CDATE,10000)/100)                  ! Set date 
!   coef_time  = REAL(MOD(CDATE,100))                 

    WRITE (6,*)
    WRITE (6,502) coef_sat, coef_year, coef_month, coef_day,coef_time
    502  FORMAT (/1X, 'SAT',F7.0,'   YEAR',F5.0,'   MONTH',F5.0,'   DAY',F5.0,' TIME',F6.0,//&
                  1X,3X,' CH    MEAN  STDDEV  RES.SD  COEFFICIENTS')

    DO I=1, NUMCH
      WRITE (6,505) I,vmean_dep(I),vstd_dep(I),xreser(I),(xcoef(I,J),J=1,NX),xcoef0(I)
      505 FORMAT (1X,I3,3F8.2,8F12.5)
    ENDDO

    WRITE (6,508) (IYREG(I),I=1,NY)
    508 FORMAT (/1X,'RESIDUAL ERROR COVARIANCE'/1X,21I6)
  
    DO J=1, NY
      WRITE (6,510) (rescov(I,J),I=1,NY)
    ENDDO
    510 FORMAT (1X,21F6.2)

    WRITE (6,511) (IYREG(I),I=1,NY)
    511 FORMAT (/1X,'RESIDUAL ERROR CORRELATION'/1X,21I6)

    DO J=1, NY
      DO I=1, NY
        rescov(I,J) = rescov(I,J)/(reserr(I)*reserr(J))
      ENDDO
      WRITE (6,510) (rescov(I,J),I=1,NY)
    ENDDO

! output of coefficients of calculated regression
!     WRITE(11) coef_sat, coef_year, coef_month, coef_day, NX, IRTYPE, KSCAN, JBAND
      WRITE(11) coef_sat, coef_year, coef_month, coef_day, &
                NX, IRTYPE, KSCAN, JBAND                 , &
                coef_time
      DO I=1, JPCHAN
        WRITE(11) I, vmean_dep(I), vstd_dep(I), xreser(I), (xcoef(I,J),J=1,NX), xcoef0(I)
      ENDDO

  DO J=1, JPCHAN                     ! add scan biases
      DO SBAND=1,JBAND
        WRITE(11) J, VMNRLB(J,1:KSCAN,SBAND)
      ENDDO
  ENDDO


  ENDIF    ! Calc_Bias IF Branch


    IF (ICOEF == 1) THEN

      READ(16) coef_sat, coef_year, coef_month, coef_day, NX      ! Input external COEFFICIENTS

      WRITE (6,5140)
      5140 FORMAT (/1X,'EXTERNAL COEFFICIENTS USED:')
      WRITE (6,502) coef_sat, coef_year, coef_month, coef_day

      coef_sat   = ISAT
      coef_year  = REAL(CDATE/1000000)
      coef_month = REAL(MOD(CDATE,1000000)/10000)
      coef_day   = REAL(MOD(CDATE,10000)/100)                  ! Set date
      coef_time  = REAL(MOD(CDATE,100))

  
      DO I=1, JPCHAN
        READ(16) II, vmean_dep(I), vstd_dep(I), xreser(I), (xcoef(I,J),J=1,NX), xcoef0(I)
      ENDDO
      DO I=1, NUMCH
        WRITE(6,505) I, vmean_dep(I), vstd_dep(I), xreser(I), (xcoef(I,J),J=1,NX), xcoef0(I)
      ENDDO

      DO JJ=1, NY
        J = IYREG(JJ)
        coef0(JJ) = xcoef0(J)
        coef(JJ,1:NX)=xcoef(J,1:NX)
      ENDDO

    ENDIF

! CORRECT DEVIATIONS AND OUTPUT CORRECTED DATA

  nsel(:) = 0
  irej8(:) = 0
  ssel(:,:) = 0
  lsel(:,:) = 0

  nrec = 0

  nband = 0
  nbandl = 0

  vmnbd = 0.0
  vmnb0 = 0.0
  vmna0 = 0.0
  vstdbd = 0.0
  vstdb0 = 0.0

  clear_fail = .FALSE.

! read in the data and do monitoring 
loop3:&
  DO
    IF (.NOT. clear_fail) THEN
      CALL READ_BIAS(UNIT=10,RADS=tovs,IERR=ierr)                   ! Read in data
!     CALL PRINT_BIAS(RADS=tovs)                   ! Read in data
      IF (ierr /= 0) EXIT loop3

! determine latitude band
      iband = INT(tovs%lat/30.000001) + 3

! check clear/cloudy flag
      iproc = IPATH(tovs%proc_flag)
      IF (iproc == -1) THEN
        PRINT *, 'Bad Processing Flag', tovs%proc_flag
        CYCLE loop3
      ENDIF

! reject wrong satellites
      IF (tovs%sat_no /= ISAT) THEN                           ! Reject wrong satellite
        nsel(1) = nsel(1) + 1
        CYCLE loop3
      ENDIF

! check for geographical area if necessary
      IF (lgeo_sel) THEN
          CALL GEODIST(tovs%lat,tovs%long,rlat,rlon,distkm,distdeg)
          IF (distdeg > radmax) THEN
!            PRINT *,'skip obs at :',tovs%lat,tovs%long,distdeg,distkm
             CYCLE loop3
!         ELSE
!            PRINT *,'take obs :',tovs%lat,tovs%long,distdeg,distkm
          ENDIF
      ENDIF

! evaluate analysis flags: count number of obs with different flags of IFS-QC
! (see cycle_biasprep... for setting of the flags)
!----------
       DO j=1,ny
          ifsflag=INT(tovs%header(21+j))
          IF (ifsflag == 1111090) THEN                 ! missing obs
             nbandfl(9,j,iband)=nbandfl(9,j,iband)+1      ! all valid obs in a latitude band
             nbandfl(9,j,6)    =nbandfl(9,j,6)+1          ! all valid obs in all latitude bands
             CYCLE            
          ENDIF
          nbandfl(1,j,iband)=nbandfl(1,j,iband)+1      ! all valid obs in a latitude band
          nbandfl(1,j,6)    =nbandfl(1,j,6)+1          ! all valid obs in all latitude bands
          IF (ifsflag == 1 .or. ifsflag == 11 .or. ifsflag == 21) THEN
              nbandfl(2,j,iband)=nbandfl(2,j,iband)+1  ! used obs
              nbandfl(2,j,6)    =nbandfl(2,j,6)+1  
          ENDIF
          IF (ifsflag < 100) THEN
              nbandfl(3,j,iband)=nbandfl(3,j,iband)+1  ! active obs
              nbandfl(3,j,6)    =nbandfl(3,j,6)+1 
          ENDIF
          IF (ifsflag == 32) THEN
              nbandfl(4,j,iband)=nbandfl(4,j,iband)+1  ! VarQC-rejected obs 
              nbandfl(4,j,6)    =nbandfl(4,j,6)+1    
          ENDIF
          idummy=INT(ifsflag/100.)          ! cut off VarQC, used/active flag
          iflag=idummy-INT(idummy/10.)*10   
          IF (iflag == 1) THEN              ! redundant obs (thinned)
              nbandfl(5,j,iband)=nbandfl(5,j,iband)+1  ! VarQC-rejected obs 
              nbandfl(5,j,6)    =nbandfl(5,j,6)+1    
          ENDIF
          idummy=INT(idummy/10.)          ! 
          iflag=idummy-INT(idummy/10.)*10   
          IF (iflag == 1) THEN              ! FG-rejected obs
              nbandfl(6,j,iband)=nbandfl(6,j,iband)+1  
              nbandfl(6,j,6)    =nbandfl(6,j,6)+1    
          ENDIF
          idummy=INT(idummy/10.)          ! 
          iflag=idummy-INT(idummy/10.)*10   
          IF (iflag == 1) THEN              ! RDB-rejected obs
              nbandfl(7,j,iband)=nbandfl(7,j,iband)+1  
              nbandfl(7,j,6)    =nbandfl(7,j,6)+1    
          ENDIF
          idummy=INT(idummy/10.)          ! 
          iflag=idummy-INT(idummy/10.)*10   
          IF (iflag == 1) THEN              ! blacklisted obs
              nbandfl(8,j,iband)=nbandfl(8,j,iband)+1  
              nbandfl(8,j,6)    =nbandfl(8,j,6)+1    
          ENDIF
       ENDDO
!---------

      tovs%scan_pos = NINT(tovs%header(13))
      IF (tovs%sensor     == 0 ) tovs%scan_pos = GET_SCAN_RTOVS(tovs%scan_pos,nint(tovs%sensor )  )
      IF (tovs%sensor     == 4 ) tovs%scan_pos = GET_SCAN_RTOVS(tovs%scan_pos,nint(tovs%sensor )  )

! do scan correction if required
      IF (Calc_Bias) THEN
        IF (lscan) THEN
          JSCAN = tovs%scan_pos
          CALL GET_SCORR(JPCHAN,SCORR(1:JPCHAN),tovs%lat,vmnrlb,JSCAN)
        ELSE
          JSCAN = KSCAN/2
          SCORR(1:JPCHAN) = 0.0
        ENDIF
      ENDIF

      IF(IRADDP == 0 ) vec_dep(1:JPCHAN) = tovs%deviation(1:JPCHAN) - SCORR(1:JPCHAN)
      IF(IRADDP == 1 ) vec_dep(1:JPCHAN) = tovs%an_deviation(1:JPCHAN) - SCORR(1:JPCHAN)
      vec_abs(1:JPCHAN) = tovs%brig_temp(1:JPCHAN) - SCORR(1:JPCHAN)

    ELSE
      tovs%proc_flag = cloudy
      clear_fail = .FALSE.
    ENDIF

! reject bad / missing data (flagged/set to 1.7E38 in biasprep)
! reject edge of scan positions
    DO J=1, NY                                               ! Reject silly values
!     IF ( USE_CHAN(J,tovs%land,tovs%proc_flag,iband,ssel,lsel) ) THEN
        jv = IYREG(J)
        IF ((vec_abs(jv) > VMAX) .OR. (vec_abs(jv) < VMIN) .OR. (tovs%scan_pos > KSCAN) ) THEN
          nsel(4) = nsel(4) + 1
          IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
          CYCLE loop3
        ENDIF
!     ENDIF
    ENDDO

    DO J=1, NY
!     IF ( USE_CHAN(J,tovs%land,tovs%proc_flag,iband,ssel,lsel) ) THEN
        jv = IYREG(J)
        IF (ABS(vec_dep(jv)) > VDMAX) THEN
          nsel(5) = nsel(5) + 1
          IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
          CYCLE loop3
        ENDIF
!     ENDIF
    ENDDO

! do the QC
    IF (QC /= 0) THEN
      LICE=.FALSE.
      IF ((tovs%T_skin <= (-1.7+273.16)) .AND. (tovs%land == 1)) THEN
        LICE = .TRUE.
      ENDIF
    ENDIF

!   IF ((JSCAN <= 2) .OR. (JSCAN >= (KSCAN-1))) THEN               ! Reject edge scan
!     nsel(2) = nsel(2) + 1
!     CYCLE loop3
!   ENDIF

!   IF (tovs%land == 1) THEN
!     IF (ssel(iband,iproc) == STHIN(iband,iproc)) THEN    ! Thin sea
!       ssel(iband,iproc) = 0
!     ELSE
!       ssel(iband,iproc) = ssel(iband,iproc) + 1
!     ENDIF
!   ELSEIF (tovs%land == 0) THEN
!     IF (lsel(iband,iproc) == LTHIN(iband,iproc)) THEN    ! Thin sea
!       lsel(iband,iproc) = 0
!     ELSE
!       lsel(iband,iproc) = LSEL(iband,iproc) + 1
!     ENDIF
!   ENDIF

    IF (QC /= 0) THEN

      IF ( ((tovs%land == 0) .AND. &
!bug ?!     ((ISURF == 1) .OR. (tovs%header(21) > 2000.0))) .OR. & ! reject land (ISURF=1) or above 2km
            ((ISURF == 1) .OR. (tovs%bias_section(2) > 2000.0))) .OR. & ! reject land (ISURF=1) or above 2km
           ((tovs%land == 1) .AND. (ISURF == 3)) ) THEN            ! reject sea  (ISURF=3)
        nsel(3) = nsel(3) + 1
        CYCLE loop3
      ENDIF

      IF ( tovs%proc_flag == clear ) THEN
        ibin = MAX(1,MIN(21,(NINT(vec_dep(ICH8))+11)))   ! Channel 8 departure histogram
        irej8(ibin) = irej8(ibin) + 1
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
        IF ((vec_dep(ICH8) > VDHL8) .OR. (vec_dep(ICH8) < VDLL8)) THEN ! Reject bad channel 8
          nsel(6) = nsel(6) + 1
          IF (reuse_clear) clear_fail = .TRUE.
          CYCLE loop3
        ENDIF
      ENDIF
! QC for geostat. radiance data: apply blacklisting criteria here, too.
! note: QC is tuned for WV channel only, for IR channel stricter thresholds
!       probably needed !
! for METEOSAT based on %clear info, for GOES on %clear and channel-4 OBS-FG dep
      IF (l_geos_qc) THEN
         l_qc=.true.
         IF (ISAT >= 50 .and. ISAT <= 59) THEN
           CALL METEO_QC_STRAY(tovs%sat_no,tovs%month,tovs%day,tovs%hour,l_qc)
                         !METEO_QC(zangle,zoro,n_info,csr_info_wv,csr_info_ir,l_qc)
           IF (l_qc) CALL METEO_QC(tovs%P_surf,tovs%bias_section(2),tovs%n_temp_levels, &
                                   tovs%mod_hum,tovs%mod_dry,l_qc)
         ELSEIF (ISAT >= 250 .and. ISAT <= 256 ) THEN
           l_sea= (tovs%header(20) == 1)
               !GOES_QC(zangle,zoro,n_info,csr_info_wv,l_sea,nchan,fgdep_win,l_qc)
           CALL GOES_QC(isat,tovs%hour,tovs%min, &
                        tovs%P_surf,tovs%bias_section(2),tovs%n_temp_levels, &
                        tovs%mod_hum,l_sea,NY,tovs%deviation-tovs%bias_corr,l_qc)
         ENDIF
         IF (.not.l_qc) THEN
            nsel(9) = nsel(9) + 1
            CYCLE loop3
         ENDIF
      ENDIF

    ENDIF

!   iband = INT(tovs%lat/30.000001) + 3                      ! Increase sd near poles
    IF (QC /= 0) THEN
      IF (iband == 1) facx = FAC
      IF (iband == 5) facx = FAC
      IF (iband == 2) facx = FAC
      IF (iband == 4) facx = FAC
      IF (iband == 3) facx = FAC

!     IF (iband == 1) facx = FAC + 2
!     IF (iband == 5) facx = FAC + 2
!     IF (iband == 2) facx = FAC + 1
!     IF (iband == 4) facx = FAC + 1
!     IF (iband == 3) facx = FAC
    ELSE
      facx = FAC
    ENDIF

    DO J=1, NY                                               ! Reject outliers
      jv = IYREG(J)
      IF ( USE_CHAN(J,tovs%land,tovs%proc_flag,iband,ssel,lsel) .AND. &
           ( ABS(vec_dep(jv)-vmean_dep(jv)) > vstd_dep(jv)*facx ) ) THEN
!       print * ,vec_dep(jv),vmean_dep(jv),vstd_dep(jv),facx,'rej 7'
        nsel(7) = nsel(7) + 1
        IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
        CYCLE loop3
      ENDIF
    ENDDO

    IF (JMASK == 1) THEN                                     ! Reject data outside
      CALL MASK(tovs%lat,tovs%long,LMASK)                         ! radiosonde mask
      IF (.NOT. LMASK) THEN
        nsel(8) = nsel(8) + 1
        CYCLE loop3
      ENDIF
    ENDIF

    nsel(10)=nsel(10)+1                                      ! All data from here is QC'D
! QC finished 

!   IF (ICOEF == 0) CALL WRITE_BIAS(UNIT=13,RADS=tovs)     ! Output uncorrected buffer
!   Not necessary as data written as uncorrected anyway.
                                                           ! for QC'D records.
!   iband = INT(tovs%lat/30.000001) + 3                    ! Accumulate banded stats for

    nbandl(iband,tovs%land) = nbandl(iband,tovs%land) + 1
    nbandl(    6,tovs%land) = nbandl(    6,tovs%land) + 1

    nband(iband) = nband(iband) + 1
    nband(    6) = nband(    6) + 1

    DO J=1, NY
      IF ( USE_CHAN(J,tovs%land,tovs%proc_flag,iband,ssel,lsel) ) THEN
        jv = IYREG(J)

        nband0(J,iband) = nband0(J,iband) + 1
        nband0(J,    6) = nband0(J,    6) + 1

        vmnb0(J,iband) = vmnb0(J,iband) + vec_dep(jv)
        vmnb0(J,    6) = vmnb0(J,    6) + vec_dep(jv)

        vmna0(J,iband) = vmna0(J,iband) + vec_abs(jv)
        vmna0(J,    6) = vmna0(J,    6) + vec_abs(jv)

        vstdb0(J,iband) = vstdb0(J,iband) + vec_dep(jv)*vec_dep(jv)
        vstdb0(J,    6) = vstdb0(J,    6) + vec_dep(jv)*vec_dep(jv)

        nbandl0(J,iband,tovs%land) = nbandl0(J,iband,tovs%land) + 1
        nbandl0(J,    6,tovs%land) = nbandl0(J,    6,tovs%land) + 1

        vmnal0(J,iband,tovs%land) = vmnal0(J,iband,tovs%land) + vec_abs(jv)
        vmnal0(J,    6,tovs%land) = vmnal0(J,    6,tovs%land) + vec_abs(jv)

        vmnbl0(J,iband,tovs%land) = vmnbl0(J,iband,tovs%land) + vec_dep(jv)
        vmnbl0(J,    6,tovs%land) = vmnbl0(J,    6,tovs%land) + vec_dep(jv)

        vstdbl0(J,iband,tovs%land) = vstdbl0(J,iband,tovs%land) + vec_dep(jv)*vec_dep(jv)
        vstdbl0(J,    6,tovs%land) = vstdbl0(J,    6,tovs%land) + vec_dep(jv)*vec_dep(jv)
      ENDIF
    ENDDO

    IF (Calc_Bias) THEN
      IF (IPRED == 1) THEN
!       print * ,' CALL PRED_CONV '
        CALL PRED_CONV(pred(1:NX),NX,tovs%mod_dry(1:3),tovs%mod_hum(1:3),tovs%T_skin)
      ELSE
        PRED(1:4) = tovs%bias_section(9:12)
        PRED(5:6) = tovs%bias_section(15:16)
      ENDIF
!     print * ,'regrss ch1 ',coef0(1),coef(1:6,1)
!     print * ,'regrss pred ',PRED
      DO J=1, NY
        jv = IYREG(J)
        xcorr(jv) = coef0(J)
        DO I=1, NX
          xcorr(jv) = xcorr(jv) + coef(J,I)*pred(I)
        ENDDO
      ENDDO
      DO J=1, NY
        jv = IYREG(J)
        vec_dep(jv) = vec_dep(jv) - xcorr(jv)
 !      print *,' dep ch',jv,vec_dep(jv),  xcorr(jv)
      ENDDO
 !    if(ny .ne. 100 )stop '  one profile '
     IF(IRADDP == 0 ) tovs%bias_corr(1:JPCHAN) = tovs%deviation(1:JPCHAN) - vec_dep(1:JPCHAN)   ! Update buffer
     IF(IRADDP == 1 ) tovs%bias_corr(1:JPCHAN) = tovs%an_deviation(1:JPCHAN) - vec_dep(1:JPCHAN)   ! Update buffer
    ELSE
      IF(IRADDP == 0 )vec_dep(1:JPCHAN) = tovs%deviation(1:JPCHAN) - tovs%bias_corr(1:JPCHAN)   ! Use old correction
      IF(IRADDP == 1 )vec_dep(1:JPCHAN) = tovs%an_deviation(1:JPCHAN) - tovs%bias_corr(1:JPCHAN)   ! Use old correction
    ENDIF

    IF(Calc_Bias )  CALL WRITE_BIAS(UNIT=12,RADS=tovs)        ! Output updated buffer for QC'D records
    nrec = nrec + 1

    DO J=1, NY
      IF ( USE_CHAN(J,tovs%land,tovs%proc_flag,iband,ssel,lsel) ) THEN
        jv = IYREG(J)

        nbandd(J,iband) = nbandd(J,iband) + 1
        nbandd(J,    6) = nbandd(J,    6) + 1

        vmnbd(J,iband) = vmnbd(J,iband) + vec_dep(jv)
        vmnbd(J,    6) = vmnbd(J,    6) + vec_dep(jv)

        vstdbd(J,iband) = vstdbd(J,iband) + vec_dep(jv)*vec_dep(jv)
        vstdbd(J,    6) = vstdbd(J,    6) + vec_dep(jv)*vec_dep(jv)

        nbanddl(J,iband,tovs%land) = nbanddl(J,iband,tovs%land) + 1
        nbanddl(J,    6,tovs%land) = nbanddl(J,    6,tovs%land) + 1

        vmnbdl(J,iband,tovs%land) = vmnbdl(J,iband,tovs%land) + vec_dep(jv)
        vmnbdl(J,    6,tovs%land) = vmnbdl(J,    6,tovs%land) + vec_dep(jv)

        vstdbdl(J,iband,tovs%land) = vstdbdl(J,iband,tovs%land) + vec_dep(jv)*vec_dep(jv)
        vstdbdl(J,    6,tovs%land) = vstdbdl(J,    6,tovs%land) + vec_dep(jv)*vec_dep(jv)
      ENDIF
    ENDDO

  ENDDO loop3

  565 CONTINUE

  WRITE(6,270) labsel, nsel
  270 FORMAT (/1X,'NUMBER OF DATA REJECTED/ACCEPTED'/1X,10A10/1X,10I10)

  WRITE (6,262) (i,i=-10,10), irej8
  262 FORMAT (/1X,'DISTRIBUTION OF QC CHANNEL DEPARTURES'/1X,21I5/1X,21I5)

  WRITE(6,566) nrec
  566 FORMAT(/1X,I8,' RECORDS WRITTEN')

  WRITE(6,567) nsel(10)
  567 FORMAT(/1X,I8,' RECORDS CORRECTED')

  WHERE (nband0(1:NY,:) /= 0)
    vmnb0(1:NY,:) = vmnb0(1:NY,:)/nband0(1:NY,:)
    vmna0(1:NY,:) = vmna0(1:NY,:)/nband0(1:NY,:)
    vstdb0(1:NY,:) = vstdb0(1:NY,:)/nband0(1:NY,:) - vmnb0(1:NY,:)*vmnb0(1:NY,:)
    vstdb0(1:NY,:) = SQRT(MAX(0.0_JPIL,vstdb0(1:NY,:)))
  ENDWHERE    

  WHERE (nbandl0(1:NY,:,:) /= 0)
    vmnal0(1:NY,:,:) = vmnal0(1:NY,:,:)/nbandl0(1:NY,:,:)
    vmnbl0(1:NY,:,:) = vmnbl0(1:NY,:,:)/nbandl0(1:NY,:,:)
    vstdbl0(1:NY,:,:) = vstdbl0(1:NY,:,:)/nbandl0(1:NY,:,:) - vmnbl0(1:NY,:,:)*vmnbl0(1:NY,:,:)
    vstdbl0(1:NY,:,:) = SQRT(MAX(0.0_JPIL,vstdbl0(1:NY,:,:)))
  ENDWHERE    

  WHERE (nbandd(1:NY,:) /= 0)
    vmnbd(1:NY,:) = vmnbd(1:NY,:)/nbandd(1:NY,:)
    vstdbd(1:NY,:) = vstdbd(1:NY,:)/nbandd(1:NY,:) - vmnbd(1:NY,:)*vmnbd(1:NY,:)
    vstdbd(1:NY,:) = SQRT(MAX(0.0_JPIL,vstdbd(1:NY,:)))
    dvmnbd(1:NY,:) = ABS(vmnbd(1:NY,:)) - ABS(vmnb0(1:NY,:))
    dvstdb(1:NY,:) = vstdbd(1:NY,:) - vstdb0(1:NY,:)
  ENDWHERE    

  WHERE (nbanddl(1:NY,:,:) /= 0)
    vmnbdl(1:NY,:,:) = vmnbdl(1:NY,:,:)/nbanddl(1:NY,:,:)
    vstdbdl(1:NY,:,:) = vstdbdl(1:NY,:,:)/nbanddl(1:NY,:,:) - vmnbdl(1:NY,:,:)*vmnbdl(1:NY,:,:)
    vstdbdl(1:NY,:,:) = SQRT(MAX(0.0_JPIL,vstdbdl(1:NY,:,:)))
  ENDWHERE

! Output to plotting files.
  DO ib=1, 6
    OPEN(UNIT=20+ib,FORM='FORMATTED') ! Means
    OPEN(UNIT=30+ib,FORM='FORMATTED') ! Std Devs.
    jv = 1
    DO J=1, JPCHAN
      IF (IYREG(jv) == J) THEN
        WRITE(20+ib,590) J, vmnbd(jv,ib)
        WRITE(30+ib,590) J, vstdbd(jv,ib)
        jv = jv + 1
      ELSE
        WRITE(20+ib,590) J, 0.0
        WRITE(30+ib,590) J, 0.0
      ENDIF
    ENDDO
    CLOSE(20+ib)
    CLOSE(30+ib)

  ENDDO
  590 FORMAT(1X,I4,2F7.2)

! update the history file
!------------------------
! numch*num_flags = 0 / number of channels 
!                 = number of lines with flagged data numbers following
! flags : introduced for meteosat only in biasprep
! nbandfl(1,channel,band) = total number of obs
! nbandfl(2,channel,band) = used observations
! nbandfl(3,channel,band) = active observations
! nbandfl(4,channel,band) = rejected in varQC
! nbandfl(5,channel,band) = flagged redundant
! nbandfl(6,channel,band) = FG rejected
! nbandfl(7,channel,band) = RDB flagged/rejected
! nbandfl(8,channel,band) = blacklisted
! nbandfl(9,channel,band) = missing data

     smnb0 = 0.
     smnbd = 0.
     sstdbd= 0.

     OPEN(UNIT=197,FORM='FORMATTED',STATUS='UNKNOWN',POSITION='APPEND') ! stats history file
     DO ib=1, 6 

      DO J=1,NY
        smnb0(IYREG(J),ib)=vmnb0(J,ib)
        smna0(IYREG(J),ib)=vmna0(J,ib)
        smnbd(IYREG(J),ib)=vmnbd(J,ib)
        sstdbd(IYREG(J),ib)=vstdbd(J,ib)
      ENDDO

      WRITE(197,'(4i6,i3,i5,i3,i9,i9,i4)')     &
                 int(coef_year),int(coef_month),int(coef_day),int(coef_time), &
                 irtype,isat,ib,nband(ib),nsel(4)+nsel(5),ny*num_flags
      IF (num_flags == 1) THEN
         DO j=1,NY
            WRITE(197,'(9i6)')(nbandfl(jj,j,ib),jj=1,9) ! number of obs with flags counter
         ENDDO
      ENDIF
      WRITE(197,'(20f7.2)') (smna0(J,ib),J=1,NUMCH)              ! mean TB
      WRITE(197,'(20f7.2)') (smnb0(J,ib),J=1,NUMCH)              ! uncorrected dep 
      WRITE(197,'(20f7.2)') (smnbd(J,ib),J=1,NUMCH)              ! corrected   dep 
      WRITE(197,'(20f7.2)') (sstdbd(J,ib),J=1,NUMCH)             ! sd of corrected dep 

      IF (land_sea) THEN
! write additionally separate statistics over land (0) and sea (1)
        DO i=0,1
         DO J=1,NY
           smnb0(IYREG(J),ib)=vmnbl0(J,ib,i)
           smna0(IYREG(J),ib)=vmnal0(J,ib,i)
           smnbd(IYREG(J),ib)=vmnbdl(J,ib,i)
           sstdbd(IYREG(J),ib)=vstdbdl(J,ib,i)
         ENDDO
         WRITE(197,'(20i7)')   (nbanddl(J,ib,i),J=1,NUMCH)! number of data land/sea
         WRITE(197,'(20f7.2)') (smna0(J,ib),J=1,NUMCH)    ! mean TB
         WRITE(197,'(20f7.2)') (smnb0(J,ib),J=1,NUMCH)    ! uncorrected dep 
         WRITE(197,'(20f7.2)') (smnbd(J,ib),J=1,NUMCH)    ! corrected   dep 
         WRITE(197,'(20f7.2)') (sstdbd(J,ib),J=1,NUMCH)   ! sd of corrected dep 
        ENDDO
      ENDIF

    ENDDO

! control output  
!----------------
  WRITE(6,577) (ib,ib=1,6), (nband(ib),ib=1,6)
  577 FORMAT(//1X,'RESIDUAL MEAN AND STD DEV FOR EACH LAT BAND'/&
               1X,'CORRECTED DATA'/1X,5X,6(I13,5X)/1X,5X,6(I13,5X))
  DO J=1, NY
    WRITE(6,581) IYREG(J), (vmnbd(J,ib),vstdbd(J,ib),ib=1,6)
  ENDDO
  581 FORMAT (1X,I5,6(4X,2F7.2))

  WRITE(6,578) 'LAND', (ib,ib=1,6), (nbandl(ib,0),ib=1,6)
  578 FORMAT(//1X,'CORRECTED DATA :',A4/1X,5X,6(I13,5X)/1X,5X,6(I13,5X))
  DO J=1, NY
    WRITE(6,581) IYREG(J), (vmnbdl(J,ib,0),vstdbdl(J,ib,0),ib=1,6)
  ENDDO

  WRITE(6,578) 'SEA ', (ib,ib=1,6), (nbandl(ib,1),ib=1,6)
  DO J=1, NY
    WRITE(6,581) IYREG(J), (vmnbdl(J,ib,1),vstdbdl(J,ib,1),ib=1,6)
  ENDDO

  WRITE(6,582) (ib,ib=1,6),(nband(ib),ib=1,6)
  582 FORMAT(//1X,'RESIDUAL MEAN AND STD DEV FOR EACH LAT BAND'/&
               1X,'UNCORRECTED DATA'/1X,5X,6(I13,5X)/1X,5X,6(I13,5X))
  DO J=1, NY
    WRITE(6,581) IYREG(J), (vmnb0(J,ib),vstdb0(J,ib),ib=1,6)
  ENDDO

  WRITE(6,584) (ib,ib=1,6), (nband(ib),ib=1,6)
  584 FORMAT(//1X,'RESIDUAL MEAN AND STD DEV FOR EACH LAT BAND'/&
               1X,'DIFF FOR ABS(MEAN) AND SD'/1X,5X,6(I13,5X)/1X,5X,6(I13,5X))
  DO J=1, NY
    WRITE(6,581) IYREG(J), (dvmnbd(J,ib),dvstdb(J,ib),ib=1,6)
  ENDDO

!----------------------------------------------------------------------------

  CALL CLOSE_BIAS(UNIT=10)
    IF (Calc_Bias) CALL CLOSE_BIAS(UNIT=12)

 print * ,'  '
 print * ,' end program calc_bias_1c '
 print * ,'  '

!----------------------------------------------------------------------------
  CONTAINS

    SUBROUTINE GET_SCORR(JPCHAN,SCORR,LAT,vmnrlb,JSCAN)

    IMPLICIT NONE

!   Assume JBAND, JPCHAN, JPSCAN, BDIV and BOFF are inherited from main program.
!   Will need to be explicitly defined for 1DVAR, presumably #include in future.

    INTEGER,         INTENT(IN)  :: JPCHAN
    REAL(KIND=JPIL), INTENT(OUT) :: SCORR(JPCHAN)
    REAL, INTENT(INOUT )         :: LAT
    REAL(KIND=JPIL), INTENT(INOUT)  :: vmnrlb(JPCHAN,JPSCAN,JBAND)
    INTEGER,         INTENT(INOUT)  :: JSCAN

    INTEGER :: sband,i
    REAL    :: BLAT
    if(lat > 90 )lat=90.    
    if(lat < -90 )lat=-90.    
    if(JSCAN < 1 )JSCAN=1
    if(JSCAN > JPSCAN )JSCAN=JPSCAN    

    sband = FLOOR(LAT/BDIV) + BOFF
    BLAT = FLOOR(LAT/BDIV)*BDIV

!   do i=1,JPCHAN
!    if(vmnrlb(i,JSCAN,sband) > 10. )vmnrlb(i,JSCAN,sband)=0
!    if(vmnrlb(i,JSCAN,sband+1) > 10. )vmnrlb(i,JSCAN,sband)=0
!    if(vmnrlb(i,JSCAN,sband-1) > 10. )vmnrlb(i,JSCAN,sband)=0
!    if(vmnrlb(i,JSCAN,sband) < -10. )vmnrlb(i,JSCAN,sband)=0
!    if(vmnrlb(i,JSCAN,sband+1) < -10. )vmnrlb(i,JSCAN,sband)=0
!    if(vmnrlb(i,JSCAN,sband-1) < -10. )vmnrlb(i,JSCAN,sband)=0
!  enddo
!      print * ,' LAT BLAT sband JPCHAN,JSCAN ',LAT,BLAT,sband,JPCHAN,JSCAN, &
!              vmnrlb(1:JPCHAN,JSCAN,sband),vmnrlb(1:JPCHAN,JSCAN,sband+1),vmnrlb(1:JPCHAN,JSCAN,sband-1)

    IF (LAT >= BLAT+BDIV/2) THEN

      IF (sband < JBAND) THEN
        SCORR(1:JPCHAN) = (LAT -   (BLAT+BDIV/2)) * vmnrlb(1:JPCHAN,JSCAN,sband+1) / BDIV &
                       + ((BLAT+3*BDIV/2) - LAT) * vmnrlb(1:JPCHAN,JSCAN,sband  ) / BDIV
      ELSE
        SCORR(1:JPCHAN) = vmnrlb(1:JPCHAN,JSCAN,sband)
      ENDIF

    ELSEIF (LAT < BLAT+BDIV/2) THEN

      IF (sband > 1) THEN
        SCORR(1:JPCHAN) = (LAT - (BLAT-BDIV/2)) * vmnrlb(1:JPCHAN,JSCAN,sband  ) / BDIV &
                       + ((BLAT+BDIV/2) - LAT) * vmnrlb(1:JPCHAN,JSCAN,sband-1) / BDIV
      ELSE
        SCORR(1:JPCHAN) = vmnrlb(1:JPCHAN,JSCAN,sband)
      ENDIF

    ENDIF

    END SUBROUTINE GET_SCORR


    LOGICAL FUNCTION USE_CHAN(J,land,path,iband,ssel,lsel)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: J, land, path, iband, ssel(5,3), lsel(5,3)

    INTEGER :: Lmask, Cmask, iproc

    iproc = IPATH(path)
    IF (iproc == -1) THEN
      PRINT *, 'Bad Processing Flag', tovs%proc_flag
      USE_CHAN = .FALSE.
      RETURN
    ENDIF

    SELECT CASE(land)
    CASE(0)
      IF (lsel(iband,iproc) /= 0) THEN
        Lmask = 0
      ELSE
        Lmask = LNDCH(J)
      ENDIF
    CASE(1)
      IF (ssel(iband,iproc) /= 0) THEN
        Lmask = 0
      ELSE
        Lmask = 1
      ENDIF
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

    IF ((Lmask*Cmask == 0)) THEN
      USE_CHAN = .FALSE.
    ELSE
      USE_CHAN = .TRUE.
    ENDIF

    RETURN
    END FUNCTION USE_CHAN

    INTEGER FUNCTION IPATH(path)
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: path
      SELECT CASE(path)
      CASE(cloudy)
        IPATH = 1
      CASE(n_star)
        IPATH = 2
      CASE(clear)
        IPATH = 3
      CASE DEFAULT
        IPATH = -1
      END SELECT
    END FUNCTION IPATH


   SUBROUTINE geodist(lat1,lon1,lat2,lon2,distkm, distdeg)
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
! computes the distance (in km/degrees) between 2 points given in
! geographical latlon coordinates
!
! - a list of points is treated
!
! author : Ch. Koepken
! version : 300998
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
   IMPLICIT NONE

   REAL,  INTENT(IN)     ::   &
     lat1,lon1,lat2,lon2 
   REAL,  INTENT(OUT)     ::   &
     distkm, distdeg

   REAL*8                  ::   &
     bog_to_grad,grad_to_bog,radius       ,&
     phi1, phi2, lam1, lam2               ,&
     d_arc


    bog_to_grad=180./(4.*atan(1.))
    grad_to_bog=1./bog_to_grad
    radius=6371.040

    phi1=lat1 * grad_to_bog
    lam1=lon1 * grad_to_bog
    phi2=lat2 * grad_to_bog
    lam2=lon2 * grad_to_bog
     
    d_arc = sin(phi1)*sin(phi2) + cos(phi1)*cos(phi2) * cos(lam1-lam2)
    d_arc = acos(d_arc)
    distkm = d_arc * radius
    distdeg = d_arc * bog_to_grad
     
!     print 1000,lat1,lon1,lat2,lon2,dist
!1000 format(4f10.4,f10.2)

   END SUBROUTINE geodist

  END PROGRAM BIASCOR

