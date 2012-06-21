  PROGRAM CALC_SCAN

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

  INTEGER :: ibin, ierr, iscanm
  INTEGER :: j, jv, jscan, js, k , l
  INTEGER :: path

  INTEGER :: iband, ia, iab, aoff
  INTEGER :: avb 

  CHARACTER(LEN=2) :: cchan

  REAL(KIND=LONG) :: vmn0, vmn0b(JBAND)

  INTEGER :: ISAT 
  INTEGER :: IYREG(JPNY) = (/1,2,3,4,5,6,7,8,10,11,12,13,14,15,22,23,24,25,26,27,0,0,0,0,0,0,0/)
  INTEGER :: NY = JPNY
  INTEGER :: KSCAN = JPSCAN
  INTEGER :: ISURF = 1                              ! 1=sea only, 2=land+sea, 3=land only
  LOGICAL :: QC_stat = .FALSE.

  NAMELIST /INPUTS/ ISAT, NY, KSCAN, IYREG, ISURF, QC_stat, LAMSUB_FULL

!------------------------------------------------------------------------------

  print * ,' start calc_scan_1c'

  LAMSUB_FULL=.FALSE.

  READ(5,INPUTS,END=100)

  100 CONTINUE

  OPEN(11,FORM='UNFORMATTED')       ! Open input file : Total scan mean core arrays

  WRITE (6,110) ISAT
  110 FORMAT(1X,'SATELLITE ID : ', I5)

! Read in data.
! -------------

  READ(11) nobs(:)
  READ(11) vmean_dep(:)
  READ(11) vstd_dep(:)
  READ(11) vmean_abs(:)
  READ(11) vstd_abs(:)

  READ(11) nscanch(:,:)
  READ(11) vmnsc(:,:)
  READ(11) vstdsc(:,:)

  READ(11) nscanchb(:,:,:)
  READ(11) vmnscb(:,:,:)
  READ(11) vstdscb(:,:,:)

  CLOSE(11)

! Calculate means and variances.

  WHERE (nobs(:) /= 0)
    vmean_dep(:) = vmean_dep(:)/nobs(:)
    vstd_dep(:) = vstd_dep(:)/nobs(:) - vmean_dep(:)**2
    vstd_dep(:) = SQRT(MAX(REAL(0.,KIND=LONG),vstd_dep(:)))
    vmean_abs(:) = vmean_abs(:)/nobs(:)
    vstd_abs(:) = vstd_abs(:)/nobs(:) - vmean_abs(:)**2
    vstd_abs(:) = SQRT(MAX(REAL(0.,KIND=LONG),vstd_abs(:)))
  END WHERE

! Perform smoothing on banded corrections.

  vmnscbt = 0
  nscanchbt = 0

  DO j=1, JPCHAN
    DO iband=1, JBAND

      IF (iband <= AVBAND) THEN
        aoff = AVBAND - iband + 1
        avb = AVBAND
      ELSEIF ((iband < 2*AVBAND+1) .AND. (iband > AVBAND))  THEN
        aoff = 0
        avb = 2*AVBAND+1 - iband
      ELSEIF ((iband >= 2*AVBAND+1) .AND. (JBAND-iband+1 >= 2*AVBAND+1)) THEN
        aoff = 0
        avb = 0
      ELSEIF ((JBAND-iband+1 < 2*AVBAND+1) .AND. (JBAND-iband+1 > AVBAND)) THEN
        aoff = 0
        avb = 2*AVBAND+1 - (JBAND-iband+1) 
      ELSEIF (JBAND-iband+1 <= AVBAND) THEN
        aoff = -(AVBAND - (JBAND-iband+1) + 1)
        avb = AVBAND
      ENDIF

      DO ia=-avb, avb 
        iab = iband + ia + aoff
        vmnscbt(j,1:KSCAN,iband) = vmnscbt(j,1:KSCAN,iband) + vmnscb(j,1:KSCAN,IAb) 
        vstdscbt(j,1:KSCAN,iband) = vstdscbt(j,1:KSCAN,iband) + vstdscb(j,1:KSCAN,IAb) 
        nscanchbt(j,1:KSCAN,iband) = nscanchbt(j,1:KSCAN,iband) + nscanchb(j,1:KSCAN,IAb)
      ENDDO
    ENDDO
  ENDDO

  DO j=1, JPCHAN
    WHERE (nscanch(j,1:KSCAN) /= 0)
      vmnsc(j,1:KSCAN) = vmnsc(j,1:KSCAN)/nscanch(j,1:KSCAN)
      vstdsc(j,1:KSCAN) = vstdsc(j,1:KSCAN)/nscanch(j,1:KSCAN) - vmnsc(j,1:KSCAN)**2
!     vstdsc(j,1:KSCAN) = SQRT(MAX(REAL(0.,KIND=LONG),vstdsc(j,1:KSCAN)))
    END WHERE
    WHERE (nscanchbt(j,1:KSCAN,:) /= 0)
      vmnscbt(j,1:KSCAN,:) = vmnscbt(j,1:KSCAN,:)/nscanchbt(j,1:KSCAN,:)
      vstdscbt(j,1:KSCAN,:) = vstdscbt(j,1:KSCAN,:)/nscanchbt(j,1:KSCAN,:) - vmnscbt(j,1:KSCAN,:)**2
      vstdscbt(j,1:KSCAN,:) = SQRT(MAX(REAL(0.,KIND=LONG),vstdscbt(j,1:KSCAN,:)))
    END WHERE

    IF (MOD(KSCAN,2) == 0 ) THEN
      iscanm = KSCAN/2

      IF( vmnsc(j,iscanm) .ne. 0 .and. vmnsc(j,iscanm+1) .ne.0 )then
         vmn0 = 0.5*(vmnsc(j,iscanm)+vmnsc(j,iscanm+1))
         vmn0b(:) = 0.5*(vmnscbt(j,iscanm,:)+vmnscbt(j,iscanm+1,:))
      ENDIF

      IF( vmnsc(j,iscanm) .eq. 0 .and. vmnsc(j,iscanm+1) .ne.0 )then
         vmn0 = vmnsc(j,iscanm+1)
         vmn0b(:) = vmnscbt(j,iscanm+1,:)
      ENDIF

      IF( vmnsc(j,iscanm) .ne. 0 .and. vmnsc(j,iscanm+1) .eq.0 )then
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

! Perform smoothing on banded corrections.

  DO j=1, JPCHAN
    vmnrlbt(j,1:KSCAN,1) = 0.50*vmnrlb(j,1:KSCAN,1) &
                         + 0.50*vmnrlb(j,1:KSCAN,2)
    DO iband=2, JBAND-1
      vmnrlbt(j,1:KSCAN,iband) = 0.25*vmnrlb(j,1:KSCAN,iband-1) &
                               + 0.50*vmnrlb(j,1:KSCAN,iband) &
                               + 0.25*vmnrlb(j,1:KSCAN,iband+1)
    ENDDO
    vmnrlbt(j,1:KSCAN,JBAND) = 0.50*vmnrlb(j,1:KSCAN,JBAND-1) &
                             + 0.50*vmnrlb(j,1:KSCAN,JBAND)
  ENDDO
  vmnrlb = vmnrlbt

  WRITE (6,388)
  388 FORMAT (/1X,'MEANS AND STANDARD DEVIATIONS')
  DO j=1, NY
    JV = IYREG(J)
    WRITE (6,289) jv, nobs(jv), vmean_abs(jv), vstd_abs(jv), vmean_dep(jv), vstd_dep(jv)
  ENDDO
  289 FORMAT (1X,I5,I10,4F15.2)

  IF (QC_stat) THEN
    DO j=1, NY
      JV = IYREG(J)
      IF (JV>9) THEN
        WRITE(cchan,361) JV
        361 FORMAT(I2)
      ELSE
        WRITE(cchan,362) JV
        362 FORMAT('0',I1)
      ENDIF
      OPEN(UNIT=100+JV,FILE='scan_band_'//cchan//'.dat')
      OPEN(UNIT=200+JV,FILE='num_band_'//cchan//'.dat')
      OPEN(UNIT=300+JV,FILE='sdev_band_'//cchan//'.dat')

      DO iband=1, JBAND
        WRITE(100+JV,365) (iband-BOFF)*BDIV, vmnrlb(JV,1:KSCAN,iband)
        WRITE(200+JV,366) (iband-BOFF)*BDIV, nscanchbt(JV,1:KSCAN,iband)
        WRITE(300+JV,365) (iband-BOFF)*BDIV, vstdscbt(JV,1:KSCAN,iband)
        365 FORMAT(1X,36F6.2)
        366 FORMAT(1X,F6.2,36I6)
      ENDDO
!     DO k=1, KSCAN
!       WRITE(100+JV,365) k, vmnrlb(JV,K,1:JBAND)
!       WRITE(200+JV,366) k, nscanchbt(JV,K,1:JBAND)
!       WRITE(300+JV,365) k, vstdscbt(JV,K,1:JBAND)
!       365 FORMAT(1X,I4,36F6.2)
!       366 FORMAT(1X,I4,36I6)
!     ENDDO
      CLOSE(100+JV)
      CLOSE(200+JV)
      CLOSE(300+JV)
    ENDDO
  ENDIF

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
  393 FORMAT (1X,I3,18F7.2/(4X,18F7.2))

  WRITE (6,394) (js,js=1,KSCAN)
  394 FORMAT (/1X,'STD DEV FOR EACH SCAN ANGLE'/4X,18I7/(4X,18I7))
  DO j=1, NY
    WRITE (6,396) j, (SQRT(vstdsc(j,js)),js=1,KSCAN)
  ENDDO
  396  FORMAT (1X,I3,18F7.2/(4X,18F7.2))

  WRITE (6,397) (js,js=1,KSCAN)
  397 FORMAT (/1X,'RELATIVE BIASES FOR EACH SCAN ANGLE'/4X,18I7/(4X,18I7))
  DO j=1, NY
    WRITE (6,399) j, vmnrl(j,1:KSCAN)
  ENDDO
  399 FORMAT (1X,I3,18F7.2/(4X,18F7.2))
  DO j=1, JPCHAN
    WRITE (12) j, vmnrl(j,1:KSCAN)
    DO iband=1,JBAND
      WRITE(112) j, vmnrlb(j,1:KSCAN,iband)
    ENDDO
  ENDDO

  OPEN(21,FORM='FORMATTED')
  OPEN(22,FORM='FORMATTED')
  OPEN(23,FORM='FORMATTED')
  OPEN(24,FORM='FORMATTED')

  DO js=1, KSCAN                               ! Write out data to plotting file
    WRITE(21,534) js, vmnrl(1:9,js)
    WRITE(22,534) js, vmnrl(10:18,js)
    WRITE(23,534) js, vmnrl(21:27,js)
    WRITE(24,535) js, MAXVAL(nscanch(:,js))
    535 FORMAT(1X,I2,1X,I5)
    534 FORMAT(1X,I2,15(1X,F5.2))
  ENDDO
  print * ,' end  program calc_scan_1c'

  END PROGRAM CALC_SCAN
