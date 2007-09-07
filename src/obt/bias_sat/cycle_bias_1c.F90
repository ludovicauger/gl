  PROGRAM CYCLE_BIAS

  USE MOD_RAD_BIAS_1C 

  USE mod_bias_qc, ONLY : meteo_qc, meteo_qc_stray, goes_qc

! PURPOSE.
! --------
! To calculate spatially varying bias correction COEFFICIENTS
! for TOVS using model bias predictors.

! REFERENCE.
! ----------
! Harris and Kelly 1998.

! AUTHOR.
! -------
!
! MODIFICATIONS.
! --------------
! Conversion TO F90 B.Harris 16/12/96.
! New model bias correction B.Harris Feb 97.
! Addition of land channels May 97.
! Adaption to 1C data B.Harris Jan 99.
! Sep 2000 : some tidying up
! Aug 2001 : make %clear info available from BUFR, do QC for METEOSAT
!            (%clear,%cloud,stdv info stored in unused 3 temperature/humidity 
!             levels for IR/WV: structure needs tidying up !!)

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
  REAL(KIND=JPIL) :: vmn(JPCHAN), vstd0(JPCHAN)

  REAL :: pred(JPNX)

  REAL(KIND=JPIL) :: xbar(JPNY,JPNX), ybar(JPNY)
  REAL(KIND=JPIL) :: xcov(JPNY,JPNX,JPNX), ycov(JPNY), xycov(JPNY,JPNX)
  REAL(KIND=JPIL) :: coef(JPNY,JPNX), coef0(JPNY)
  REAL(KIND=JPIL) :: reserr(JPNY), rescov(JPNY,JPNY)
  REAL(KIND=JPIL) :: xvec(JPNY,JPNX,JPNX)

  REAL(KIND=JPIL) :: xreser(JPCHAN), xcoef0(JPCHAN), xcoef(JPCHAN,JPNX)

  REAL(KIND=JPIL) :: vmnbd(JPNY,6), vstdbd(JPNY,6)
  REAL(KIND=JPIL) :: vmnbdl(JPNY,6,0:1), vstdbdl(JPNY,6,0:1)
  REAL(KIND=JPIL) :: vmnb0(JPNY,6), vstdb0(JPNY,6)
  REAL(KIND=JPIL) :: vmnbl0(JPNY,6,0:1), vstdbl0(JPNY,6,0:1)
  REAL(KIND=JPIL) :: dvmnbd(JPNY,6), dvstdb(JPNY,6)

  REAL(KIND=JPIL) :: vmnRL(JPCHAN,JPSCAN) = 0.0
  REAL(KIND=JPIL) :: vmnrlb(JPCHAN,JPSCAN,JBAND) = 0.0

  REAL(KIND=JPIL) :: SCORR(JPCHAN)
  REAL(KIND=JPIL), PARAMETER :: zero_long = 0.0

  INTEGER :: nsel(10),  irej8(21)
  INTEGER :: nobs(JPCHAN)
  INTEGER :: nobsy(JPNY),dayh,timeh,lchan

  INTEGER :: nband(6), nbandl(6,0:1), n_band_ch(3,6,JPNY,0:1) = 0
  INTEGER :: nband0(JPNY,6), nbandd(JPNY,6)
  INTEGER :: nbandl0(JPNY,6,0:1), nbanddl(JPNY,6,0:1)

  CHARACTER(LEN=10) :: labsel(10) = (/' WRONG SAT','  PATH 2+3','  LAND/ORO', &
                                      '  ROGUE TB',' ROGUE DTB','  BAD CH10', &
                                      '  OUTLIERS','    MASKED','  OTHER QC', &
                                      '      GOOD'/)

  LOGICAL :: LMASK, LICE

  INTEGER :: IOFF1 = 48, IOFF2 = 21

  REAL :: VMAX = 350.0, VMIN =  50.0, VDMAX = 50.0
  REAL :: RE = 6370.0, HSAT = 850.0 
  REAL :: TCYC = 12.0, TDIFLM = 3.0
  REAL :: VDLL8, VDHL8 ,mclat,mclong

  LOGICAL :: lscan = .FALSE.,l_qc=.true.,l_geos_qc=.false.,l_sea
  LOGICAL :: clear_fail

  INTEGER :: IR, ibin, I, iband, iproc, II, IV, ib, ierr
  INTEGER :: JS, J, JJ, JCOUNT, JBOX, JMINI, JSCAN, jv, IIV, JJV, sband
  INTEGER :: NREC, NCORR, path
  INTEGER :: ssel(5,3)
  INTEGER :: lsel(5,3)

  CHARACTER(LEN=1) :: CBAND, CXEIG
  REAL             :: noise

  REAL(KIND=JPIL) :: facx, xcorr(JPCHAN)
  REAL(KIND=JPIL) :: coef_sat, coef_year, coef_month, coef_day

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
  INTEGER :: IRTYPE = 0                                   ! Sensor type
  INTEGER :: IPRED = 0                                    ! Switch to use predictors from feedback
  INTEGER :: IRADDP= 0                                    ! Switch to use FG AN DEP


  NAMELIST /INPUTS/ ISAT, ICOEF, ISCAN, KSCAN, RTOVS, STHIN, LTHIN, reuse_clear, &
                    NX, NY, IYREG, ICLR, INST, ICLD, LNDCH, NXEIG, &
                    QC, ISURF, JMASK, QC_stat, Calc_Bias, ICH8, IRTYPE, &
                    VDHL8_sea, VDLL8_sea, VDHL8_land, VDLL8_land, VDHL8_ice, &
                    VDLL8_ice, FAC, IPRED,IRADDP,l_geos_qc

!------------------------------------------------------------------------------
!        1.   SETUP.
!             -----
print * ,' '
print * ,' start program cycle_bias_1c '
print * ,' '

  READ(5,INPUTS,END=100)

  100 CONTINUE

print * ,' '
print * ,' namelist '
  WRITE(6,INPUTS)
print * ,' '

  IF (ISCAN /= 0) lscan = .TRUE.

  IF (lscan) THEN                         ! Scan Biases
!   OPEN(15,FORM='UNFORMATTED')
    OPEN(115,FORM='UNFORMATTED')
  ENDIF

  CALL OPEN_BIAS(UNIT=10)     ! Input data from SELECT

  OPEN(11,FORM='UNFORMATTED') ! Output 'core' array file

  WRITE (6,105) ISAT,ICOEF,ISCAN,JMASK ! SATELLITE ID: NOAA-10 = 208., NOAA-14 = 206.
  105 FORMAT (//,1X,'SATELLITE ID:   ',I5/ &
                 1X,'WHICH COEFFS? (0 = CALCD HERE, 1 = EXTERNAL):   ',I5/ &
                 1X,'SCAN BIASES APPLIED (NO/YES = 0/1):   ',I5/ &
                 1X,'RADIOSONDE MASK APPLIED ? (NO/YES =0/1):   ',I5)

! Read scan biases

  IF (lscan) THEN 
     WRITE (6,112) (JS,JS=1,KSCAN)
     112 FORMAT(/1X,'SCAN DEPENDENT BIASES APPLIED'/1X,3X,18I7/(4X,18I7))
  ELSE
     WRITE (6,*) 'NO SCAN CORRECTION APPLIED'
  ENDIF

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
  IF (QC_stat) THEN                  ! printout
    DO J=1, NY
      IF (lscan) THEN
        DO sband=1,JBAND
           WRITE (6,114) J, vmnrlb(J,1:KSCAN,sband)
        ENDDO
      ENDIF
    ENDDO
    PRINT *, ' '
  ENDIF
  114 FORMAT (1X,I3,18F7.3/(4X,18F7.3))

! Adjust thinning parameters (n -> n-1)

  STHIN = STHIN - 1
  LTHIN = LTHIN - 1

!----------------------------------------------------------------------
!        2.   READ IN DATA, Q.C., CALC MEANS AND VARIANCES.
!             ---- -- ----- ----- ---- ----- --- ---------

  nobs(:)  = 0
  nsel(:)  = 0
  irej8(:) = 0
  ssel(:,:) = 0
  lsel(:,:) = 0
  vmean_dep(:) = 0.0
  vmean_abs(:) = 0.0
  vstd_dep(:)  = 0.0
  vstd_abs(:)  = 0.0

  200  CONTINUE

  clear_fail = .FALSE.

loop1:&
  DO

    IF (.NOT. clear_fail) THEN
      CALL READ_BIAS(UNIT=10,RADS=tovs,IERR=ierr)                  ! Read in data
      IF (ierr /= 0) EXIT loop1

! skip wrong satellite
      IF (tovs%sat_no /= ISAT) THEN                           ! Reject wrong satellite
        nsel(1) = nsel(1) + 1
        CYCLE loop1
      ENDIF
! select lat band
      iband = INT(tovs%lat/30.000001) + 3

! get scan position and do scan correction if required
!     tovs%scan_pos = NINT(tovs%header(13))            ! For 1C
!     IF (tovs%sensor     == 0 ) tovs%scan_pos = GET_SCAN_RTOVS(tovs%scan_pos,nint(tovs%sensor)   )
!     IF (tovs%sensor     == 6 ) tovs%scan_pos = GET_SCAN_RTOVS(tovs%scan_pos,nint(tovs%sensor)   )
!     IF (tovs%sensor    == 4 ) tovs%scan_pos = GET_SCAN_RTOVS(tovs%scan_pos,nint(tovs%sensor )  )

      if(tovs%scan_pos <= 0)tovs%scan_pos=1
      if(tovs%scan_pos >= KSCAN)tovs%scan_pos=KSCAN
      IF (lscan) THEN
        JSCAN = tovs%scan_pos
        CALL GET_SCORR(JPCHAN,SCORR(1:JPCHAN),tovs%lat,vmnrlb,JSCAN)
      ELSE
        JSCAN = KSCAN/2
        SCORR(1:JPCHAN) = 0.0
      ENDIF

! select and scan correct the departure (from FG or analysis) and the TB
      IF(IRADDP == 0 ) vec_dep(1:JPCHAN) = tovs%deviation(1:JPCHAN) - SCORR(1:JPCHAN)
      IF(IRADDP == 1 ) vec_dep(1:JPCHAN) = tovs%an_deviation(1:JPCHAN) - SCORR(1:JPCHAN)

      vec_abs(1:JPCHAN) = tovs%brig_temp(1:JPCHAN) - SCORR(1:JPCHAN)

    ELSE
      tovs%proc_flag = cloudy
      clear_fail = .FALSE.
    ENDIF

! get and check clear/cloudy flag
      iproc = IPATH(tovs%proc_flag)
      IF (iproc == -1) THEN
        PRINT *, 'Bad Processing Flag', tovs%proc_flag
        CYCLE loop1
      ENDIF
! thin land/sea
    IF (tovs%land == 1) THEN
      IF (ssel(iband,iproc) == STHIN(iband,iproc)) THEN  ! Thin sea : if ssel/=0 data excluded
        ssel(iband,iproc) = 0
      ELSE
        ssel(iband,iproc) = ssel(iband,iproc) + 1
      ENDIF
    ELSEIF (tovs%land == 0) THEN
      IF (lsel(iband,iproc) == LTHIN(iband,iproc)) THEN  ! Thin land : if lsel/=0 data excluded
        lsel(iband,iproc) = 0
      ELSE
        lsel(iband,iproc) = LSEL(iband,iproc) + 1
      ENDIF
    ENDIF

! reject bad / missing data (flagged in biasprep)
    DO J=1, NY                                               ! Reject silly values
!     IF ( USE_CHAN(J,tovs%land,tovs%proc_flag,iband,ssel,lsel) ) THEN
        jv = IYREG(J)
        IF ((vec_abs(jv) > VMAX) .OR. (vec_abs(jv) < VMIN) .OR. (tovs%scan_pos > KSCAN) ) THEN
          nsel(4) = nsel(4) + 1
          IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
          CYCLE loop1
        ENDIF
!     ENDIF
    ENDDO

    DO J=1, NY
!     IF ( USE_CHAN(J,tovs%land,tovs%proc_flag,iband,ssel,lsel) ) THEN
        jv = IYREG(J)
        IF (ABS(vec_dep(jv)) > VDMAX) THEN
          nsel(5) = nsel(5) + 1
          IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
          CYCLE loop1
        ENDIF
!     ENDIF
    ENDDO

! do QC
    IF (QC /= 0) THEN
      LICE=.FALSE.
      IF ((tovs%T_skin <= (-1.7+273.16)) .AND. (tovs%land == 1)) LICE = .TRUE.
    ENDIF

    IF ((JSCAN <= 2) .OR. (JSCAN >= (KSCAN-1))) THEN               ! Reject edge of scan
      nsel(2) = nsel(2) + 1
      CYCLE loop1
    ENDIF

    IF (QC /= 0) THEN

      IF ( ((tovs%land == 0) .AND. &
            ((ISURF == 1) .OR. (tovs%bias_section(2) > 2000.0))) .OR. & ! reject land (ISURF=1) or above 2km
           ((tovs%land == 1) .AND. (ISURF == 3)) ) THEN            ! reject sea  (ISURF=3)
        nsel(3) = nsel(3) + 1
        CYCLE loop1
      ENDIF

      IF (tovs%proc_flag == clear ) THEN
        ibin = MAX(1,MIN(21,(NINT(vec_dep(ICH8))+11)))   ! Reject bad channel 8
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
        IF ((vec_dep(ICH8) > VDHL8) .OR. (vec_dep(ICH8) < VDLL8)) THEN
          nsel(6) = nsel(6) + 1
          IF (reuse_clear) clear_fail = .TRUE.
          CYCLE loop1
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
            CYCLE loop1
         ENDIF
      ENDIF

    ENDIF

! Reject data outside radiosonde mask
    IF (JMASK == 1) THEN     
      CALL MASK(tovs%lat,tovs%long,LMASK) 
      IF (.NOT. LMASK) THEN
        nsel(8) = nsel(8) + 1
        CYCLE loop1
      ENDIF
    ENDIF

! Good data : count and use in the statistics
    nsel(10) = nsel(10) + 1              
    DO J=1, NY
      IF ( USE_CHAN(J,tovs%land,tovs%proc_flag,iband,ssel,lsel) ) THEN
        jv = IYREG(J)
        nobs(jv) = nobs(jv) + 1
        vmean_dep(jv) = vmean_dep(jv) + vec_dep(jv)
        vstd_dep(jv) = vstd_dep(jv) + vec_dep(jv)*vec_dep(jv)
        vmean_abs(jv) = vmean_abs(jv) + vec_abs(jv)
        vstd_abs(jv) = vstd_abs(jv) + vec_abs(jv)*vec_abs(jv)
      ENDIF
    ENDDO

  ENDDO loop1

  265 CONTINUE

  CALL REWIND_BIAS(UNIT=10)

  WRITE (6,270) labsel,nsel
  270 FORMAT (/1X,'NUMBER OF DATA REJECTED/ACCEPTED'/1X,10A10/1X,10I10)

  WRITE (6,262) (i,i=-10,10), irej8
  262 FORMAT (/1X,'DISTRIBUTION OF QC CHANNEL DEPARTURES'/1X,21I5/1X,21I5)

  WHERE (nobs(:) /= 0)
    vmean_dep(:) = vmean_dep(:)/nobs(:)
    vstd_dep(:)  = vstd_dep(:)/nobs(:) - vmean_dep(:)**2
    vstd_dep(:)  = SQRT(MAX(0.0_JPIL,vstd_dep(:)))
    vmean_abs(:) = vmean_abs(:)/nobs(:)
    vstd_abs(:)  = vstd_abs(:)/nobs(:) - vmean_abs(:)**2
    vstd_abs(:)  = SQRT(MAX(0.0_JPIL,vstd_abs(:)))
  END WHERE

  WRITE (6,288)
  288 FORMAT (/1X,'FIRST PASS: MEANS AND STANDARD DEVIATIONS')

  vmn(:) = vmean_dep(:)
  vstd0(:)=vstd_dep(:)

  DO J=1, NY
    jv = IYREG(J)
    WRITE (6,289) jv, nobs(jv), vmean_abs(jv), vstd_abs(jv), vmean_dep(jv), vstd_dep(jv)
    289 FORMAT (1X,I5,I10,4F15.2)
  ENDDO 

!-----------------------------------------------------------------------------
!     3.   SECOND PASS THROUGH DATA, EXTRA Q.C. (sigma-elimination)
!          ------ ---- ------- ----- ----- ----

  300 CONTINUE

  vmean_dep(:) = 0.0                                    ! Clear matrices
  vmean_abs(:) = 0.0                                    ! Clear matrices
  nobs(:) = 0
  nsel(:) = 0
  ssel(:,:) = 0
  lsel(:,:) = 0
  nband(:) = 0
  nbandl(:,:) = 0
  nobsy(:) = 0

  xbar(:,:)   = 0.0
  ybar(:)     = 0.0
  xcov(:,:,:) = 0.0
  ycov(:)     = 0.0
  xycov(:,:)  = 0.0

  IF (QC_stat) THEN
    OPEN(UNIT=81,FILE='bad_sat.dat')
    OPEN(UNIT=181,FILE='bad_sat.asc')
    OPEN(UNIT=82,FILE='bad_path.dat')
    OPEN(UNIT=182,FILE='bad_path.asc')
    OPEN(UNIT=83,FILE='bad_surf.dat')
    OPEN(UNIT=183,FILE='bad_surf.asc')
    OPEN(UNIT=84,FILE='bad_pred.dat')
    OPEN(UNIT=184,FILE='bad_pred.asc')
    OPEN(UNIT=85,FILE='bad_rad.dat')
    OPEN(UNIT=185,FILE='bad_rad.asc')
    OPEN(UNIT=86,FILE='bad_ch10.dat')
    OPEN(UNIT=186,FILE='bad_ch10.asc')
    OPEN(UNIT=87,FILE='bad_outl.dat')
    OPEN(UNIT=187,FILE='bad_outl.asc')
    OPEN(UNIT=88,FILE='sea_ice.dat')
    OPEN(UNIT=188,FILE='sea_ice.asc')
    OPEN(UNIT=89,FILE='sonde_mask.dat')
    OPEN(UNIT=189,FILE='sonde_mask.asc')
    OPEN(UNIT=90,FILE='nh_thin.dat')
    OPEN(UNIT=190,FILE='nh_thin.asc')
    OPEN(UNIT=91,FILE='cover.dat')
    OPEN(UNIT=191,FILE='cover.asc')
    OPEN(UNIT=92,FILE='ls_conf.dat')
    OPEN(UNIT=192,FILE='ls_conf.asc')
             WRITE(181,'(6a6)')'DAY','TIME','LAT','LON','CHAN','DEP'
             WRITE(182,'(6a6)')'DAY','TIME','LAT','LON','CHAN','DEP'
             WRITE(183,'(6a6)')'DAY','TIME','LAT','LON','CHAN','DEP'
             WRITE(184,'(6a6)')'DAY','TIME','LAT','LON','CHAN','DEP'
             WRITE(185,'(6a6)')'DAY','TIME','LAT','LON','CHAN','DEP'
             WRITE(186,'(6a6)')'DAY','TIME','LAT','LON','CHAN','DEP'
             WRITE(187,'(6a6)')'DAY','TIME','LAT','LON','CHAN','DEP'
             WRITE(188,'(6a6)')'DAY','TIME','LAT','LON','CHAN','DEP'
             WRITE(189,'(6a6)')'DAY','TIME','LAT','LON','CHAN','DEP'
             WRITE(190,'(6a6)')'DAY','TIME','LAT','LON','CHAN','DEP'
             WRITE(191,'(6a6)')'DAY','TIME','LAT','LON','CHAN','DEP'
  ENDIF

  clear_fail = .FALSE.

loop2:&
  DO

    IF (.NOT. clear_fail) THEN
      CALL READ_BIAS(UNIT=10,RADS=tovs,IERR=ierr)                   ! Read in data
!     CALL PRINT_BIAS(tovs)                  ! Read in data
      IF (ierr /= 0) EXIT loop2
      dayh=tovs%day*100*tovs%month+10000*tovs%year
      timeh=tovs%hour
      mclat=tovs%lat
      mclong=-tovs%long
      if(mclong.lt.-180.)mclong=mclong+360.
      if(mclong.gt.180.)mclong=mclong-360.


!     tovs%scan_pos = NINT(tovs%header(13))            ! For 1C
!     IF (tovs%sensor     == 0 ) tovs%scan_pos = GET_SCAN_RTOVS(tovs%scan_pos,nint(tovs%sensor  ) )
!     IF (tovs%sensor     == 6 ) tovs%scan_pos = GET_SCAN_RTOVS(tovs%scan_pos,nint(tovs%sensor  ) )
!     IF (tovs%sensor     == 4 ) tovs%scan_pos = GET_SCAN_RTOVS(tovs%scan_pos,nint(tovs%sensor  ) )

      if(tovs%scan_pos <= 0)tovs%scan_pos=1
      if(tovs%scan_pos >= KSCAN)tovs%scan_pos=KSCAN


      IF (lscan) THEN
        JSCAN = tovs%scan_pos
        CALL GET_SCORR(JPCHAN,SCORR(1:JPCHAN),tovs%lat,vmnrlb,JSCAN)
      ELSE
        JSCAN = KSCAN/2
        SCORR(1:JPCHAN) = 0.0
      ENDIF

     IF(IRADDP == 0 ) vec_dep(1:JPCHAN) = tovs%deviation(1:JPCHAN) - SCORR(1:JPCHAN)
     IF(IRADDP == 1 ) vec_dep(1:JPCHAN) = tovs%an_deviation(1:JPCHAN) - SCORR(1:JPCHAN)

      vec_abs(1:JPCHAN) = tovs%brig_temp(1:JPCHAN) - SCORR(1:JPCHAN)

    ELSE
      tovs%proc_flag = cloudy
      clear_fail = .FALSE.
    ENDIF

! Reject wrong satellite
    IF (tovs%sat_no /= ISAT) THEN 
      nsel(1) = nsel(1) + 1
      IF (QC_stat) WRITE(81,222) tovs%long, tovs%lat, REAL(tovs%sat_no)
      IF (QC_stat) WRITE(181,'(2I9,2f8.2,i7,f7.2)')dayh,timeh,mclat,mclong        , 0 ,0. 
      CYCLE loop2
    ENDIF

! latitude band
    iband = INT(tovs%lat/30.000001) + 3
! get and check clear/cloudy flag
    iproc = IPATH(tovs%proc_flag)
    IF (iproc == -1) THEN
      PRINT *, 'Bad Processing Flag', tovs%proc_flag
      CYCLE loop2
    ENDIF

! thin land/sea
    IF (tovs%land == 1) THEN
      IF (ssel(iband,iproc) == STHIN(iband,iproc)) THEN    ! Thin sea
        ssel(iband,iproc) = 0
      ELSE
        ssel(iband,iproc) = ssel(iband,iproc) + 1
      ENDIF
       ELSEIF (tovs%land == 0) THEN
       IF (lsel(iband,iproc) == LTHIN(iband,iproc)) THEN    ! Thin sea
        lsel(iband,iproc) = 0
      ELSE
        lsel(iband,iproc) = LSEL(iband,iproc) + 1
     ENDIF
    ENDIF

! Reject silly values
    DO J=1, NY 
!     IF ( USE_CHAN(J,tovs%land,tovs%proc_flag,iband,ssel,lsel) ) THEN
        jv = IYREG(J)
        IF ((vec_abs(jv) > VMAX) .OR. (vec_abs(jv) < VMIN) .OR. (tovs%scan_pos > KSCAN) ) THEN
          nsel(4) = nsel(4) + 1
          IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
          IF (QC_stat) WRITE(84,223) tovs%long, tovs%lat, jv, vec_abs(jv)
          IF (QC_stat) WRITE(184,'(2I9,2f8.2,i7,f7.2)')dayh,timeh,mclat,mclong,jv,vec_abs(jv)
 223        FORMAT(1X,2F8.2,I4,F8.2)
          CYCLE loop2
        ENDIF
!     ENDIF
    ENDDO

    DO J=1, NY
!     IF ( USE_CHAN(J,tovs%land,tovs%proc_flag,iband,ssel,lsel) ) THEN
        jv = IYREG(J)
        IF (ABS(vec_dep(jv)) > VDMAX) THEN
          nsel(5) = nsel(5) + 1
          IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
          IF (QC_stat) WRITE(85,223) tovs%long, tovs%lat, jv, vec_dep(jv)
          IF (QC_stat) WRITE(185,'(2I9,2f8.2,i7,f7.2)')dayh,timeh,mclat,mclong,jv,vec_dep(jv)
          CYCLE loop2
        ENDIF
!     ENDIF
    ENDDO

! do the QC
    IF (QC /= 0) THEN
      LICE=.FALSE.
      IF ((tovs%T_skin <= (-1.7+273.16)) .AND. (tovs%land == 1)) THEN
        LICE = .TRUE.
        IF (QC_stat) WRITE(88,222) tovs%long, tovs%lat, tovs%T_skin
            IF (QC_stat) WRITE(188,'(2I9,2f8.2,i7,f7.2)')dayh,timeh,mclat,mclong        , 0 , tovs%T_skin
      ENDIF
    ENDIF

    IF ((JSCAN <= 2) .OR. (JSCAN >= (KSCAN-1))) THEN
      nsel(2) = nsel(2) + 1
      IF (QC_stat) WRITE(82,222) tovs%long, tovs%lat, REAL(tovs%proc_flag)
      IF (QC_stat) WRITE(182,'(2I9,2f8.2,i7,f7.2)')dayh,timeh,mclat,mclong        , 0 ,REAL(tovs%proc_flag) 
      CYCLE loop2
    ENDIF

    IF (QC /= 0) THEN

      IF ( ((tovs%land == 0) .AND. &
            ((ISURF == 1) .OR. (tovs%bias_section(2) > 2000.0))) .OR. & ! reject land (ISURF=1) or above 2km
           ((tovs%land == 1) .AND. (ISURF == 3)) ) THEN            ! reject sea  (ISURF=3)
        nsel(3) = nsel(3) + 1
        IF (QC_stat) WRITE(83,223) tovs%long, tovs%lat, tovs%land, tovs%bias_section(2)
        IF (QC_stat) WRITE(182,'(2I9,2f8.2,i7,f7.2)')dayh,timeh,mclat,mclong        , 0 ,tovs%bias_section(2)
        CYCLE loop2
      ENDIF

      IF (tovs%proc_flag == clear ) THEN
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
          IF (QC_stat) WRITE(86,222) tovs%long, tovs%lat, vec_dep(ICH8), VDHL8, VDLL8
          IF (QC_stat) WRITE(186,'(2i9,2f8.2,i7,f7.2)')dayh,timeh,mclat,mclong        , 8,vec_dep(ICH8)
          CYCLE loop2
        ENDIF
      ENDIF

! QC for METEOSAT (based on %clear info)
! remark: QC is tuned for WV channel only, for IR channel stricter threshold
!         probably needed !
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
            CYCLE loop2
         ENDIF
      ENDIF

    ENDIF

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

! Reject outliers : facx*sigma, sigma calculated in first pass : loop1
    DO J=1, NY                                            
      jv = IYREG(J)
      IF ( USE_CHAN(J,tovs%land,tovs%proc_flag,iband,ssel,lsel) .AND. &
           (ABS(vec_dep(jv)-vmn(jv)) > (vstd0(jv)*facx)) ) THEN
        nsel(7) = nsel(7) + 1
        IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
        IF (QC_stat) WRITE(87,224) tovs%long, tovs%lat, jv, vec_dep(jv), vmn(jv), vstd0(jv)
        IF (QC_stat) WRITE(187,'(2I9,2f8.2,i7,f7.2)')dayh,timeh,mclat,mclong,jv,vec_dep(jv)

 224    FORMAT(1X,2F8.2,I4,3F8.2)
        CYCLE loop2
      ENDIF
    ENDDO

! Reject data outside radiosonde mask
    IF (JMASK == 1) THEN                          
      CALL MASK(tovs%lat,tovs%long,LMASK)        
      IF (.NOT. LMASK) THEN
        nsel(8) = nsel(8) + 1
        IF (QC_stat) WRITE(89,224) tovs%long, tovs%lat
        lchan=0
     
        IF (QC_stat) WRITE(189,'(2I9,2f8.2,i7,f7.2)')dayh,timeh,mclat,mclong,tovs%land  ,0.
        CYCLE loop2
      ENDIF
    ENDIF


! Good data : count and use in the statistics
    nsel(10) = nsel(10) + 1    

    nbandl(iband,tovs%land) = nbandl(iband,tovs%land) + 1
    nbandl(    6,tovs%land) = nbandl(    6,tovs%land) + 1

    nband(iband) = nband(iband) + 1
    nband(    6) = nband(    6) + 1

    IF (QC_stat) WRITE(91,222) tovs%long, tovs%lat
        IF ( USE_CHAN(9,tovs%land,tovs%proc_flag,iband,ssel,lsel) ) lchan=1
        IF (QC_stat) WRITE(191,'(2I9,2f8.2,i7,f7.2)')dayh,timeh,mclat,mclong ,tovs%land,0.
    222 FORMAT(1X,6F8.2)

    DO J=1, NY                                                                   ! Means
     IF ( USE_CHAN(J,tovs%land,tovs%proc_flag,iband,ssel,lsel) ) THEN
        jv = IYREG(J)
        n_band_ch(iproc,iband,J,tovs%land) = n_band_ch(iproc,iband,J,tovs%land) + 1
        n_band_ch(iproc,    6,J,tovs%land) = n_band_ch(iproc,    6,J,tovs%land) + 1
        nobs(jv) = nobs(jv) + 1
        vmean_dep(jv) = vmean_dep(jv) + vec_dep(jv)
        vstd_dep(jv) = vstd_dep(jv) + vec_dep(jv)*vec_dep(jv)
        vmean_abs(jv) = vmean_abs(jv) + vec_abs(jv)
        vstd_abs(jv) = vstd_abs(jv) + vec_abs(jv)*vec_abs(jv)
     ENDIF
    ENDDO

    IF (IPRED == 1) THEN
      CALL PRED_CONV(pred(1:NX),NX,tovs%mod_dry(1:3),tovs%mod_hum(1:3),tovs%T_skin)
    ELSE
      PRED(1:4) = tovs%bias_section(9:12)
      PRED(5:6) = tovs%bias_section(15:16)
!     print * ,' tovs%bias_section ',tovs%bias_section
!     if(IPRED .ne. 100)stop 99
    ENDIF

    DO j=1, NY
     IF ( USE_CHAN(j,tovs%land,tovs%proc_flag,iband,ssel,lsel) ) THEN
        jv = IYREG(j)

        ybar(j) = ybar(j) + vec_dep(jv)
        ycov(j) = ycov(j) + vec_dep(jv)*vec_dep(jv)

        DO i=1, NX                            ! Covariances for regression
          xbar(j,i) = xbar(j,i) + pred(i)
          xycov(j,i) = xycov(j,i) + vec_dep(jv)*pred(i)
          DO ii=1, NX
            xcov(j,i,ii) = xcov(j,i,ii) + pred(i)*pred(ii)
          ENDDO
        ENDDO

        nobsy(j) = nobsy(j) + 1

     ENDIF
    ENDDO

  ENDDO loop2

  365 CONTINUE

! Output arrays to bias 'core' file.

  WRITE(11) nobs(:)
  WRITE(11) vmean_dep(:)
  WRITE(11) vstd_dep(:)
  WRITE(11) vmean_abs(:)
  WRITE(11) vstd_abs(:)

  WRITE(11) nbandl(:,:)
  WRITE(11) nband(:)
  WRITE(11) n_band_ch(:,:,:,:)

  WRITE(11) ybar(:)
  WRITE(11) ycov(:)
  WRITE(11) xbar(:,:)
  WRITE(11) xycov(:,:)
  WRITE(11) xcov(:,:,:)
  WRITE(11) nobsy(:)

! Calculate means, standard deviations and covariances

  WRITE (6,270) labsel, nsel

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

  CALL CLOSE_BIAS(UNIT=10)
  CLOSE(11)
print * ,' end of program cycbias_1c'
  CONTAINS

    SUBROUTINE GET_SCORR(JPCHAN,SCORR,LAT,vmnrlb,JSCAN)

    IMPLICIT NONE

!   Assume JBAND, JPCHAN, JPSCAN, BDIV and BOFF are inherited from main program.
!   Will need to be explicitly defined for 1DVAR, presumably #include in future.

    INTEGER,         INTENT(IN)  :: JPCHAN
    REAL(KIND=JPIL), INTENT(OUT) :: SCORR(JPCHAN)
    REAL,            INTENT(INOUT)  :: LAT
    REAL(KIND=JPIL), INTENT(INOUT)  :: vmnrlb(JPCHAN,JPSCAN,JBAND)
    INTEGER,         INTENT(IN)  :: JSCAN

    INTEGER :: sband,i
    REAL    :: BLAT
!   if(lat > 90 )lat=90.
!   if(lat < -90 )lat=-90.

    sband = FLOOR(LAT/BDIV) + BOFF
    BLAT = FLOOR(LAT/BDIV)*BDIV
!     print * ,' LAT BLAT sband JPCHAN,JSCAN JBAND BDIV ',LAT,BLAT,sband,JPCHAN,JSCAN,JBAND,BDIV
!   do i=1,JPCHAN
!    if(vmnrlb(i,JSCAN,sband) > 10. )vmnrlb(i,JSCAN,sband)=0
!    if(vmnrlb(i,JSCAN,sband) < -10. )vmnrlb(i,JSCAN,sband)=0
!  enddo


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
!  print * ,' SELECT LAND ',LNDCH(J),Lmask,' SELECT PATH',ICLR(J),Cmask,' USE_CHAN ',USE_CHAN
!     USE_CHAN = .TRUE.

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

  END PROGRAM CYCLE_BIAS
