SUBROUTINE HATBIASC(CDPAR,LDBC,KST,PSPP,PST,PSTNBC,PBIASC,&
                    &CDIDENT,KIM,KID,KIH,PLAT,PLONG,KRSTYP,&
                    &PTEMP,PRH,&
                    &KMISS,PMISS)

!**** *HATBIASC*

!       PURPOSE.
!      ----------

!          BIAS CORRECTION FOR TEMPERATURE AND HUMIDITY

!       INTERFACE.
!      ------------

!          CALL HATBIASC(CDPAR,LDBC,KST,PSPP,PST,PSTNBC,PBIASC,
!                        CDIDENT,KIM,KID,KIH,PLAT,PLONG,KRSTYP,
!                        PTEMP,PRH,
!                        KMISS,PMISS)

!        INPUT
!         CDPAR     PARAMETER TO CORRECT (TEMPR/HUMID)
!         KST       NUMBER OF LEVELS
!         PSPP      ARRAY WITH PRESSURE VALUES
!         PST       ARRAY WITH T VALUES
!         CDIDENT   STATION IDENTIFIER
!         KIM       MONTH
!         KID       DAY
!         KIH       HOUR
!         PLAT      LATITUDE
!         PLONG     LONGITUDE
!         KRSTYP    RADIOSONDE TYPE (BUFR CODE TABLE 002011)
!         PTEMP     TEMPERATURE
!         PRH       REL. HUMIDITY
!         KMISS     MISSING IND. (INTEGER)
!         PMISS     MISSING IND. (REAL)


!        OUTPUT
!         LDBC      LOGICAL TO STATE IF BIAS COR. WAS SUCCESSFUL
!         PSTNBC    ARRAY WITH BIAS CORRECTED T VALUES
!         PBISASC   ARRAY WITH T BIASES

!       METHOD.
!      ---------


!       EXTERNALS.
!      ------------


!       REFERENCE.
!      ------------

!       AUTHOR.
!      ---------

!        D. VASILJEVIC

!       MODIFICATIONS.
!      ----------------


!-------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMIOD   , ONLY : NOUT

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KID
INTEGER(KIND=JPIM) :: KIH
INTEGER(KIND=JPIM) :: KIM
INTEGER(KIND=JPIM) :: KRSTYP
INTEGER(KIND=JPIM) :: KST
INTEGER(KIND=JPIM) :: KMISS

!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PRH
REAL(KIND=JPRB) :: PTEMP
REAL(KIND=JPRB) :: PLAT
REAL(KIND=JPRB) :: PLONG
REAL(KIND=JPRB) :: PSPP
REAL(KIND=JPRB) :: PST
REAL(KIND=JPRB) :: PSTNBC
REAL(KIND=JPRB) :: PBIASC
REAL(KIND=JPRB) :: PMISS

DIMENSION PSPP(KST),PST(KST),PSTNBC(KST),PBIASC(KST)
CHARACTER*(*) CDPAR
CHARACTER*(*) CDIDENT
LOGICAL LDBC

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: JREPL

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: ZGT

character(len=5), save :: CLera40 = 'UNDEF'

!  -------------------------------------------------------------------

!        1.             BRANCH OFF BIAS CORRECTION
!                       --------------------------


!*          1.1         TEMPERATURE

IF(CDPAR == 'TEMPR')   THEN
  if (CLera40 == 'UNDEF') call getenv('OBPATH',CLera40)
  if (CLera40 == 'era40') then
    CALL BIASCOR_era40(LDBC,KST,PSPP,PST,PSTNBC,PBIASC,&
     &CDIDENT,KIM,KID,KIH,PLAT,PLONG,KRSTYP,&
     &KMISS,PMISS)
  else
    CALL BIASCOR(LDBC,KST,PSPP,PST,PSTNBC,PBIASC,&
     &CDIDENT,KIM,KID,KIH,PLAT,PLONG,KRSTYP,&
     &KMISS,PMISS)
  endif
  IF(LDBC) THEN
    WRITE(NOUT,'(''0HATBIASC; RS TEMPERATURE BIAS CORRECTION DONE FOR:'')')
    WRITE(NOUT,'(''    LAT, LON, STID, RS TYPE: '',&
     &                 2(F10.2,1X),A,1X,I10)') PLAT,PLONG,CDIDENT,KRSTYP
  ENDIF

!*          1.2         HUMIDITY

ELSEIF(CDPAR == 'HUMID')   THEN
  IF(KRSTYP == 60)       THEN
    IF(PTEMP <= 273.16_JPRB    .AND.PTEMP >= 273.16_JPRB-70._JPRB     ) THEN
      ZGT = 0.9357_JPRB +&
       &0.007286_JPRB * PTEMP    +&
       &0.001075_JPRB * PTEMP**2 +&
       &2.272E-5_JPRB * PTEMP**3 +&
       &1.979E-7_JPRB * PTEMP**4
      PRH = PRH * ZGT
      LDBC = .TRUE.
    ENDIF
  ENDIF

!*          1.3         UNKNOWN PARAMETER

ELSE
  WRITE(NOUT,'(''0HATBIASC; NOT KNOWN PARAMETER: '',A)') CDPAR
  CALL ABOR1('SUBROUTINE HATBIASC')
ENDIF

RETURN
END SUBROUTINE HATBIASC
