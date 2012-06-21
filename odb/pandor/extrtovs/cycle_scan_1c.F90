  PROGRAM CYCLE_SCAN

  USE RAD_BIAS_1C_UTI

! PURPOSE.
! --------
! TO CALCULATE SCAN BIAS CORRECTIONS.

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
! The New ECMWF Tovs BIAs Correction, Harris and Kelly..

! AUTHOR.
! -------
! J.R.EYRE       *ECMWF*        13/05/93.

! MODIFICATIONS.
! --------------
! Conversion to F90 B.Harris 13/12/96.
! BoM cycle bias scan B.Harris Apr 98.
! Adapted to 1C data B.Harris Jan 99.

  IMPLICIT NONE

  INTEGER, PARAMETER :: JPNY=27
  INTEGER, PARAMETER :: JPCHAN=27
  INTEGER, PARAMETER :: JPSCAN=90
  
  INTEGER, PARAMETER :: JBAND=18
  INTEGER, PARAMETER :: BOFF = JBAND/2 + 1
  REAL,    PARAMETER :: BDIV = 180.0/JBAND + 0.0001

  INTEGER, PARAMETER :: AVBAND=2

! Local Variables

  TYPE(BIAS) :: tovs

  INTEGER :: nsel(10), irej8(21)
  INTEGER :: nobs(JPCHAN)
  INTEGER :: nscan(JPSCAN), nscanch(JPCHAN,JPSCAN)
  INTEGER :: nscanchb(JPCHAN,JPSCAN,JBAND), nscanchbt(JPCHAN,JPSCAN,JBAND)

  REAL(KIND=LONG) :: vmean_dep(JPCHAN), vmean_abs(JPCHAN)
  REAL(KIND=LONG) :: vstd_dep(JPCHAN), vstd_abs(JPCHAN)
  REAL(KIND=LONG) :: vec_dep(JPCHAN), vec_abs(JPCHAN)

  REAL(KIND=LONG) :: vmn(JPCHAN), vstd0(JPCHAN)
  REAL(KIND=LONG) :: vmnsc(JPCHAN,JPSCAN), vstdsc(JPCHAN,JPSCAN), vmnrl(JPCHAN,JPSCAN)
 
  REAL(KIND=LONG) :: vmnscb(JPCHAN,JPSCAN,JBAND), vstdscb(JPCHAN,JPSCAN,JBAND)
  REAL(KIND=LONG) :: vmnrlb(JPCHAN,JPSCAN,JBAND)
  REAL(KIND=LONG) :: vmnscbt(JPCHAN,JPSCAN,JBAND), vstdscbt(JPCHAN,JPSCAN,JBAND)
  REAL(KIND=LONG) :: vmnrlbt(JPCHAN,JPSCAN,JBAND)

  CHARACTER(LEN=10) :: labsel(10) = (/' WRONG SAT','  PATH 2+3','      LAND', &
                                      '  ROGUE TB',' ROGUE DTB','   BAD CH8', &
                                      '  OUTLIERS','          ','          ', &
                                      '      GOOD'/)

  REAL(KIND=LONG) :: VMAX = 350.0, VMIN =  50.0, VDMAX = 50.0
  REAL(KIND=LONG) :: PI = 3.141592654

  INTEGER :: ibin, ierr, iscanm
  INTEGER :: j, jv, jscan, js, k , l
  INTEGER :: path

  INTEGER :: iband, ia, iab, aoff
  INTEGER :: avb 

  CHARACTER(LEN=2) :: cchan

  REAL(KIND=LONG) :: vmn0, vmn0b(JBAND), VDHL8, VDLL8

  LOGICAL :: LICE

  LOGICAL :: clear_fail

  INTEGER :: ISAT 
  LOGICAL :: RTOVS = .FALSE.
  LOGICAL :: reuse_clear = .FALSE.                        ! Reuse dodgy clears as cloudy
  INTEGER :: IYREG(JPNY) = (/1,2,3,4,5,6,7,8,10,11,12,13,14,15,22,23,24,25,26,27,0,0,0,0,0,0,0/)
  INTEGER :: ICLR(JPNY)  = (/1,1,1,1,1,1,1,1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,0,0,0,0,0,0,0/)
  INTEGER :: INST(JPNY)  = (/0,0,0,0,0,0,0,0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,0,0,0,0,0,0,0/)
  INTEGER :: ICLD(JPNY)  = (/1,1,1,0,0,0,0,0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1,0,0,0,0,0,0,0/)
  INTEGER :: LNDCH(JPNY) = (/1,1,1,0,0,0,0,0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 1,0,0,0,0,0,0,0/)
  INTEGER :: NY = JPNY
  INTEGER :: KSCAN = JPSCAN
  INTEGER :: ICH8 = 8                               ! Window channel check
  INTEGER :: QC = 1                                 ! 1=full QC, 0=no QC
  INTEGER :: ISURF = 1                              ! 1=sea only, 2=land+sea, 3=land only
  INTEGER :: ICOUNT= 0                              ! connter                                
  INTEGER :: IRADDP= 0                              ! fg / an dep                            
  LOGICAL :: QC_stat = .FALSE.
  REAL(KIND=LONG)   :: VDLL8_sea  =  -4.0, VDHL8_sea  =  4.0        ! Limits on window chan diffs
  REAL(KIND=LONG)   :: VDLL8_land =  -6.0, VDHL8_land =  4.0        ! Limits on window chan diffs
  REAL(KIND=LONG)   :: VDLL8_ice  = -10.0, VDHL8_ice  =  4.0        ! Limits on window chan diffs
  REAL(KIND=LONG)   :: FAC = 3.0                                    ! Sdev factor
  NAMELIST /INPUTS/ ISAT, RTOVS, reuse_clear, NY, IYREG, ICLR, INST, ICLD, LNDCH, &
                    QC, ISURF, QC_stat, ICH8, KSCAN, &
                    VDHL8_sea, VDLL8_sea, VDHL8_land, VDLL8_land, VDHL8_ice, VDLL8_ice, FAC,&
                    IRADDP, LAMSUB_FULL

!------------------------------------------------------------------------------
!       1.   SETUP.
!            -----
print * ,' '
print * ,' start program cycle_scan_1c '
print * ,' '

  LAMSUB_FULL=.FALSE.

  READ(5,INPUTS,END=100)

  100 CONTINUE
print * ,' namelist '
  WRITE(6,INPUTS)
print * ,' '

  CALL OPEN_BIAS(UNIT=10)           ! Open input file  : Input data from select

  OPEN(11,FORM='UNFORMATTED')       ! Open output file : Scan mean core arrays

  WRITE (6,110) ISAT
  110 FORMAT(1X,'SATELLITE ID : ', I5)

!------------------------------------------------------------------------------
!       2.   READ IN DATA, Q.C., CALC MEANS AND VARIANCES.
!            ---- -- ----- ----- ---- ----- --- ---------

  200 CONTINUE

  clear_fail = .FALSE.

  vmean_dep = 0.0                                          ! Clear matrices
  vstd_dep = 0.0
  vmean_abs = 0.0                                          ! Clear matrices
  vstd_abs = 0.0
  nsel = 0
  nobs = 0
  irej8 = 0

loop1:&
  DO
   icount=icount+1
    IF (.NOT. clear_fail) THEN

      CALL READ_BIAS(RADS=tovs,IERR=ierr)              ! Read in data
      IF (ierr /= 0) EXIT loop1
      if (icount <   2 )call print_bias(RADS=tovs)

      tovs%scan_pos = NINT(tovs%header(13))            ! For 1C 
      IF (tovs%sensor     == 0 ) tovs%scan_pos = GET_SCAN_RTOVS(tovs%scan_pos,nint(tovs%sensor))
      IF (tovs%sensor     == 4 ) tovs%scan_pos = GET_SCAN_RTOVS(tovs%scan_pos,nint(tovs%sensor))
      IF (tovs%sensor     == 6 ) tovs%scan_pos = GET_SCAN_RTOVS(tovs%scan_pos,nint(tovs%sensor))

      if(IRADDP == 0 ) vec_dep(1:JPCHAN) = tovs%deviation(1:JPCHAN)
      if(IRADDP == 1 ) vec_dep(1:JPCHAN) = tovs%an_deviation(1:JPCHAN)
      vec_abs(1:JPCHAN) = tovs%brig_temp(1:JPCHAN)

    ELSE
      tovs%proc_flag = cloudy
      clear_fail = .FALSE.
      nsel(2) = nsel(2) + 1
    ENDIF

    IF (QC /= 0) THEN
      LICE = .FALSE.
      IF ((tovs%T_skin <= (-1.7+273.16)) .AND. (tovs%land == 1)) LICE = .TRUE.
    ENDIF

    IF (tovs%sat_no /= ISAT) THEN                           ! Reject wrong satellite
      nsel(1) = nsel(1) + 1
      CYCLE loop1
    ENDIF

! eliminate bad and missing data (flagged in biasprep)
    DO j=1, NY                                               ! Reject silly values
!     IF ( USE_CHAN(j,tovs%land,tovs%proc_flag) ) THEN
        JV = IYREG(J)
        IF ((vec_abs(jv) > VMAX) .OR. (vec_abs(jv) < VMIN) .OR. (tovs%scan_pos > KSCAN) ) THEN
          nsel(4) = nsel(4) + 1
          IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
          CYCLE loop1
        ENDIF
!     ENDIF
    ENDDO

    DO j=1, NY
!     IF ( USE_CHAN(j,tovs%land,tovs%proc_flag) ) THEN
        JV = IYREG(J)
        IF (ABS(vec_dep(jv)) > VDMAX) THEN
          nsel(5) = nsel(5) + 1
          IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
          CYCLE loop1
        ENDIF
!     ENDIF
    ENDDO


! do the QC
    IF (QC /= 0) THEN

      IF ( ((tovs%land == 0) .AND. &
            ((ISURF == 1) .OR. (tovs%bias_section(2) > 2000.0))) .OR. & ! reject land (ISURF=1) or above 2km
           ((tovs%land == 1) .AND. (ISURF == 3)) ) THEN            ! reject sea  (ISURF=3)
        nsel(3) = nsel(3) + 1
        CYCLE loop1
      ENDIF

      IF ( tovs%proc_flag == clear ) THEN
        ibin = MAX(1,MIN(21,(NINT(vec_dep(ICH8))+11)))               ! Reject bad channel 8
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

    ENDIF

    nsel(10) = nsel(10) + 1                                  ! Good data

    DO j=1, NY
      IF ( USE_CHAN(j,tovs%land,tovs%proc_flag) ) THEN
        JV = IYREG(J)
        nobs(jv) = nobs(jv) + 1
        vmean_dep(jv) = vmean_dep(jv) + vec_dep(jv)
        vstd_dep(jv) = vstd_dep(jv) + vec_dep(jv)*vec_dep(jv)
        vmean_abs(jv) = vmean_abs(jv) + vec_abs(jv)
        vstd_abs(jv) = vstd_abs(jv) + vec_abs(jv)*vec_abs(jv)
      ENDIF
    ENDDO

  ENDDO loop1

  265 CONTINUE            ! MEANS AND STANDARD DEVIATIONS

  CALL REWIND_BIAS(UNIT=10)

  WRITE (6,270) labsel,nsel
  270 FORMAT (/1X,'NUMBER OF DATA REJECTED/ACCEPTED'/1X,10A10/1X,10I10)

  WHERE (nobs(:) /= 0)
    vmean_dep(:) = vmean_dep(:)/nobs(:)
    vstd_dep(:) = vstd_dep(:)/nobs(:) - vmean_dep(:)**2
    vstd_dep(:) = SQRT(MAX(REAL(0.,KIND=LONG),vstd_dep(:)))
    vmean_abs(:) = vmean_abs(:)/nobs(:)
    vstd_abs(:) = vstd_abs(:)/nobs(:) - vmean_abs(:)**2
    vstd_abs(:) = SQRT(MAX(REAL(0.,KIND=LONG),vstd_abs(:)))
  END WHERE

  vmn(:) = vmean_dep(:)
  vstd0(:) = vstd_dep(:)

  WRITE (6,288)
  288 FORMAT (/1X,'FIRST PASS: MEANS AND STANDARD DEVIATIONS')

  DO j=1, NY
    JV = IYREG(J)
    WRITE (6,289) jv, nobs(jv), vmean_abs(jv),vstd_abs(jv), vmean_dep(jv),vstd_dep(jv)
  ENDDO
  289 FORMAT (1X,I5,I10,4F15.2)

!-------------------------------------------------------------------------------
!     3.   SECOND PASS THROUGH DATA, EXTRA Q.C.
!          ------ ---- ------- ----- ----- ----

  300 CONTINUE

  vmean_dep = 0.0                                          ! Clear matrices
  vstd_dep = 0.0
  vmean_abs = 0.0                                          ! Clear matrices
  vstd_abs = 0.0
  vmnsc = 0.0
  vstdsc = 0.0
  vmnscb = 0.0
  vstdscb = 0.0
  nsel = 0
  nobs = 0
  nscan = 0
  nscanch = 0
  nscanchb = 0

  IF (QC_stat) THEN
    OPEN(UNIT=81,FILE='bad_sat.dat')
    OPEN(UNIT=82,FILE='bad_path.dat')
    OPEN(UNIT=83,FILE='bad_surf.dat')
    OPEN(UNIT=84,FILE='bad_pred.dat')
    OPEN(UNIT=85,FILE='bad_rad.dat')
    OPEN(UNIT=86,FILE='bad_ch10.dat')
    OPEN(UNIT=87,FILE='bad_outl.dat')
    OPEN(UNIT=88,FILE='sea_ice.dat')
    OPEN(UNIT=89,FILE='ls_conf.dat')
    OPEN(UNIT=90,FILE='cover.dat')
  ENDIF

  clear_fail = .FALSE.

loop2:&
  DO

    IF (.NOT. clear_fail) THEN
      CALL READ_BIAS(RADS=tovs,IERR=ierr)              ! Read in data
      IF (ierr /= 0) EXIT loop2

      tovs%scan_pos = NINT(tovs%header(13))            ! For 1C 
      IF (tovs%sensor     == 0 ) tovs%scan_pos = GET_SCAN_RTOVS(tovs%scan_pos,nint(tovs%sensor)    )
      IF (tovs%sensor     == 4 ) tovs%scan_pos = GET_SCAN_RTOVS(tovs%scan_pos,nint(tovs%sensor)    )
      IF (tovs%sensor     == 6 ) tovs%scan_pos = GET_SCAN_RTOVS(tovs%scan_pos,nint(tovs%sensor)    )

      if(IRADDP == 0 ) vec_dep(1:JPCHAN) = tovs%deviation(1:JPCHAN)
      if(IRADDP == 1 ) vec_dep(1:JPCHAN) = tovs%an_deviation(1:JPCHAN)
      vec_abs(1:JPCHAN) = tovs%brig_temp(1:JPCHAN)

    ELSE
      tovs%proc_flag = cloudy
      clear_fail = .FALSE.
      nsel(2) = nsel(2) + 1
    ENDIF

    IF (QC /= 0) THEN
      LICE = .FALSE.
      IF ((tovs%T_skin <= (-1.7+273.16)) .AND. (tovs%land == 1)) THEN
        LICE = .TRUE.
        IF (QC_stat) WRITE(88,222) tovs%long, tovs%lat, tovs%T_skin
      ENDIF
    ENDIF

! Reject wrong satellite
    IF (tovs%sat_no /= ISAT) THEN 
      nsel(1) = nsel(1) + 1
      IF (QC_stat) WRITE(81,222) tovs%long, tovs%lat, REAL(tovs%sat_no)
      CYCLE loop2
    ENDIF

! eliminate bad and missing data (flagged in biasprep)
    DO j=1, NY                                               ! Reject silly values
!     IF ( USE_CHAN(j,tovs%land,tovs%proc_flag) ) THEN
        JV = IYREG(J)
        IF ((vec_abs(jv) > VMAX) .OR. (vec_abs(jv) < VMIN) .OR. (tovs%scan_pos > KSCAN) ) THEN
          nsel(4) = nsel(4) + 1
          IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
          CYCLE loop2
        ENDIF
!     ENDIF
    ENDDO

    DO j=1, NY
!     IF ( USE_CHAN(j,tovs%land,tovs%proc_flag) ) THEN
        JV = IYREG(J)
        IF (ABS(vec_dep(jv)) > VDMAX) THEN
          nsel(5) = nsel(5) + 1
          IF (QC_stat) WRITE(85,223) tovs%long, tovs%lat, jv, vec_dep(jv)
          IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
          CYCLE loop2
        ENDIF
!     ENDIF
    ENDDO


! Do the QC
    IF (QC /= 0) THEN

      IF ( ((tovs%land == 0) .AND. &
            ((ISURF == 1) .OR. (tovs%bias_section(2) > 2000.0))) .OR. & ! reject land (ISURF=1) or above 2km
           ((tovs%land == 1) .AND. (ISURF == 3)) ) THEN            ! reject sea  (ISURF=3)
        nsel(3) = nsel(3) + 1
        IF (QC_stat) WRITE(83,223) tovs%long, tovs%lat, tovs%land, tovs%bias_section(2)
        CYCLE loop2
      ENDIF
 223  FORMAT(1X,2F8.2,I4,F8.2)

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
      IF ((tovs%proc_flag == clear) .AND. ((vec_dep(ICH8) > VDHL8) .OR. (vec_dep(ICH8) < VDLL8))) THEN
        nsel(6) = nsel(6) + 1
        IF (reuse_clear) clear_fail = .TRUE.
        IF (QC_stat) WRITE(86,222) tovs%long, tovs%lat, vec_dep(ICH8), VDHL8, VDLL8
        CYCLE loop2
      ENDIF

    ENDIF

! Reject outliers : using fac and stdv calculated in the first pass : loop 1
    DO j=1, NY 
      JV = IYREG(J)
      IF ( USE_CHAN(j,tovs%land,tovs%proc_flag) .AND. &
           (ABS(vec_dep(jv)-vmn(jv)) > (vstd0(jv)*FAC)) ) THEN
          nsel(7) = nsel(7) + 1
          IF (QC_stat) WRITE(87,224) tovs%long, tovs%lat, jv, vec_dep(jv), vmn(jv), vstd0(jv), &
                                     tovs%proc_flag
 224      FORMAT(1X,2F8.2,I4,3F8.2,I4)
          IF ((tovs%proc_flag == clear) .AND. (reuse_clear)) clear_fail = .TRUE.
          CYCLE loop2
      ENDIF
    ENDDO

! Good data : count and use in the ststistics
    nsel(10) = nsel(10) + 1   

    jscan = tovs%scan_pos
    IF (tovs%sensor     == 0 ) tovs%scan_pos = GET_SCAN_RTOVS(tovs%scan_pos,nint(tovs%sensor)    )
    IF (tovs%sensor     == 4 ) tovs%scan_pos = GET_SCAN_RTOVS(tovs%scan_pos,nint(tovs%sensor)    )
    IF (tovs%sensor     == 6 ) tovs%scan_pos = GET_SCAN_RTOVS(tovs%scan_pos,nint(tovs%sensor)    )
    nscan(jscan) = nscan(jscan) + 1

!   IF ((jscan == 1) .AND. (tovs%land == 1) .AND. (tovs%proc_flag == 32)) THEN
!     PRINT 444, vec_dep(1:8)
!     444 FORMAT(1X,8F10.3)
!   ENDIF

    iband = FLOOR(tovs%lat/BDIV) + BOFF

    DO j=1, NY
      IF ( USE_CHAN(j,tovs%land,tovs%proc_flag) ) THEN

        jv = IYREG(j)

        nobs(jv) = nobs(jv) + 1
        vmean_dep(jv) = vmean_dep(jv) + vec_dep(jv)
        vstd_dep(jv) = vstd_dep(jv) + vec_dep(jv)*vec_dep(jv)
        vmean_abs(jv) = vmean_abs(jv) + vec_abs(jv)
        vstd_abs(jv) = vstd_abs(jv) + vec_abs(jv)*vec_abs(jv)

        nscanch(JV,jscan) = nscanch(JV,jscan) + 1
        vmnsc(JV,jscan) = vmnsc(JV,jscan) + vec_dep(jv)
        vstdsc(JV,jscan) = vstdsc(JV,jscan) + vec_dep(jv)*vec_dep(jv)

        nscanchb(JV,jscan,iband) =  nscanchb(JV,jscan,iband) + 1
        vmnscb(JV,jscan,iband) = vmnscb(JV,jscan,iband) + vec_dep(jv)
        vstdscb(JV,jscan,iband) = vstdscb(JV,jscan,iband) + vec_dep(jv)*vec_dep(jv)

      ENDIF
    ENDDO

    IF (QC_stat) WRITE(90,222) tovs%long, tovs%lat
    222 FORMAT(1X,8F8.2)
    221 FORMAT(1X,8I8)

  ENDDO loop2

! Write scan 'core' arrays

  WRITE(11) nobs(:)
  WRITE(11) vmean_dep(:)
  WRITE(11) vstd_dep(:)
  WRITE(11) vmean_abs(:)
  WRITE(11) vstd_abs(:)

  WRITE(11) nscanch(:,:)
  WRITE(11) vmnsc(:,:)
  WRITE(11) vstdsc(:,:)

  WRITE(11) nscanchb(:,:,:)
  WRITE(11) vmnscb(:,:,:)
  WRITE(11) vstdscb(:,:,:)

! Write out copious amounts of output

  WRITE (6,270) labsel,nsel

  WHERE (nobs(:) /= 0)
    vmean_dep(:) = vmean_dep(:)/nobs(:)
    vstd_dep(:) = vstd_dep(:)/nobs(:) - vmean_dep(:)**2
    vstd_dep(:) = SQRT(MAX(REAL(0.,KIND=LONG),vstd_dep(:)))
    vmean_abs(:) = vmean_abs(:)/nobs(:)
    vstd_abs(:) = vstd_abs(:)/nobs(:) - vmean_abs(:)**2
    vstd_abs(:) = SQRT(MAX(REAL(0.,KIND=LONG),vstd_abs(:)))
  END WHERE

  DO j=1, JPCHAN
    WHERE (nscanch(j,:) /= 0)
      vmnsc(j,:) = vmnsc(j,:)/nscanch(j,:)
      vstdsc(j,:) = vstdsc(j,:)/nscanch(j,:) - vmnsc(j,:)**2
      vstdsc(j,:) = SQRT(MAX(REAL(0.,KIND=LONG),vstdsc(j,:)))
    END WHERE
    WHERE (nscanchbt(j,:,:) /= 0)
      vmnscbt(j,:,:) = vmnscbt(j,:,:)/nscanchbt(j,:,:)
      vstdscbt(j,:,:) = vstdscbt(j,:,:)/nscanchbt(j,:,:) - vmnscbt(j,:,:)**2
      vstdscbt(j,:,:) = SQRT(MAX(REAL(0.,KIND=LONG),vstdscbt(j,:,:)))
    END WHERE

    IF (MOD(KSCAN,2) == 0 ) THEN
      iscanm = KSCAN/2

      IF( nscanch(j,iscanm) .ne. 0 .and. nscanch(j,iscanm+1) .ne.0 )then  
         vmn0 = 0.5*(vmnsc(j,iscanm)+vmnsc(j,iscanm+1))
         vmn0b(:) = 0.5*(vmnscbt(j,iscanm,:)+vmnscbt(j,iscanm+1,:))
      ENDIF

      IF( nscanch(j,iscanm) .eq. 0 .and. nscanch(j,iscanm+1) .ne.0 )then  
         vmn0 = vmnsc(j,iscanm+1)
         vmn0b(:) = vmnscbt(j,iscanm+1,:)
      ENDIF

      IF( nscanch(j,iscanm) .ne. 0 .and. nscanch(j,iscanm+1) .eq.0 )then  
         vmn0 = vmnsc(j,iscanm)
         vmn0b(:) = vmnscbt(j,iscanm,:)
      ENDIF

    ELSE
      iscanm = kscan/2 + 1
      vmn0 = vmnsc(j,iscanm)
      vmn0b(:) = vmnscbt(j,iscanm,:)
    ENDIF

   DO k=1,KSCAN
   IF( nscanch(j,k) .ne. 0 )then
    vmnrl(j,k)=vmnsc(j,k) - vmn0

    DO l=1, JBAND
      vmnrlb(j,K,l) = vmnscbt(j,K,l) - vmn0b(l)
    ENDDO
   ENDIF
  ENDDO
  ENDDO

  WRITE (6,388)
  388 FORMAT (/1X,'SECOND PASS: MEANS AND STANDARD DEVIATIONS')
  DO j=1, NY
    JV = IYREG(J)
    WRITE (6,289) jv, nobs(jv), vmean_abs(jv), vstd_abs(jv), vmean_dep(jv), vstd_dep(jv)
  ENDDO

  WRITE (6,370) (js,js=1,KSCAN)
  370 FORMAT (/5X,'NUMBER AT EACH SCAN POSITION'/5X,18I7/(5X,18I7))

  DO j=1, NY
    JV = IYREG(J)
    WRITE(6,371) jv, nscanch(JV,1:KSCAN)
  ENDDO
  371 FORMAT(1X,I4,18I7/(5X,18I7))

  WRITE (6,391) (js,js=1,KSCAN)
  391 FORMAT (/1X,'BIASES FOR EACH SCAN ANGLE'/4X,18I7/(4X,18I7))
  DO j=1, NY
    WRITE (6,393) j, (vmnsc(j,js),js=1,KSCAN)
  ENDDO
  393 FORMAT (1X,I3,18F7.2,/(4X,18F7.2))

  WRITE (6,394) (js,js=1,KSCAN)
  394 FORMAT (/1X,'STD DEV FOR EACH SCAN ANGLE'/4X,18I7/(4X,18I7))
  DO j=1, NY
    WRITE (6,396) j, (vstdsc(j,js),js=1,KSCAN)
  ENDDO
  396  FORMAT (1X,I3,18F7.2/(4X,18F7.2))

  WRITE (6,397) (js,js=1,KSCAN)
  397 FORMAT (/1X,'RELATIVE BIASES FOR EACH SCAN ANGLE'/4X,18I7/(4X,18I7))
  DO j=1, NY
    WRITE (6,399) j, vmnrl(j,1:KSCAN)
  ENDDO
  399 FORMAT (1X,I3,18F7.2/(4X,18F8.2))
! DO j=1, JPCHAN
!   WRITE (12) j, vmnrl(j,1:KSCAN)
!   DO iband=1,JBAND
!     WRITE(112) j, vmnrlb(j,1:KSCAN,iband)
!   ENDDO
! ENDDO

  CLOSE(8)

print * ,' '
print * ,' end   program cycle_scan_1c '
print * ,' '
  CONTAINS


    LOGICAL FUNCTION USE_CHAN(j,land,path)

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: j, land, path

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
!     IF (((IYREG(J) == 22) .OR. (IYREG(J) == 23)) .AND. (ABS(tovs%lat) < 30.0)) Cmask = 0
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


  END PROGRAM CYCLE_SCAN
