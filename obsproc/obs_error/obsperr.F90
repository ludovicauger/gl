SUBROUTINE OBSPERR(KPAR,PLEV1,PLEV2,&
                   &KOBTYP,KCDTYP,PLAT,PLON,POBTIM,&
                   &PWEIGHT,PERERR)

!**** SUBROUTINE OBSPERR - PERSISTENCE ERROR (TERM 2 AND FINAL)

!        D. VASILJEVIC    ECMWF    17/10/1994

!     PURPOSE
!     -------

!        FINAL PERSISTENCE ERROR

!**   INTERFACE
!     ---------

!        CALL OBSPERR(KPAR,PLEV1,PLEV2,
!                     KOBTYP,KCDTYP,PLAT,PLON,POBTIM,
!                     PWEIGHT,PERERR)

!     WHERE:
!            KPAR   = VARIABLE FOR WHICH PERSIST. ERROR IS LOOKED FOR
!            PLEV1  = PRESSURE LEVEL 1 (VERTICAL REF. 1)
!            PLEV2  = PRESSURE LEVEL 2 (VERTICAL REF. 2)
!            KOBTYP = OBS. TYPE
!            KCDTYP = CODE TYPE  
!            PLAT   = LAT.
!            PLON   = LON.
!            POBTIM = TIME DIFFERENCE
!            PWEIGHT= WEIGHT
!            PERERR = FINAL PER. ERR.

!        OBSPERR IS CALLED BY SUBROUTINES

!     METHOD
!     ------

!        THE PERSISTENCE ERROR ITSELF IS FORMULATED AS:
!           ERRPER  =  (ERPRM1/6)*(1+2*SIN(ABS(2*LAT)))* B * DT
!     WHERE,
!           ERRPER = PERSISTENCE ERROR
!           ERPRM1 = MAX. PERSISTENCE ERROR FOR 1 HOUR
!           LAT    = LATITUDE OF OBSERVATION IN QUESTION
!           B      = 1.5 + (0.5*MIN(MAX(LAT,-20),20)/20) * A (TERM 2)
!           A      = SIN(2*PI*(DAY/365.25)+PI/2)             (TERM 1)
!           DAY    = DAY OF YEAR
!           DT     = FRACTION OF DAY
!     PARAMETER B (TERM 2) AND ERRPER (FINAL PERSIST. ERROR) ARE CALC-
!     ULATED IN THIS ROUTINE.  IN ADDITION TO THAT, IF OBSERVATION IS
!     SYNOP LAND OR SYNOP SHIP AND PRESSURE TENDENCY CORRECTION HAS
!     BEEN APPLIED FINAL PERSISTENCE ERROR IS REDUCED. REDUCTION FACTOR
!     4 IS USED IF CORRECTION IS FOR LAND STATION OR FOR A SHIP WHICH
!     TENDENCY HAS ALSO BEEN CORRECTED FOR A SHIP MOVEMENT. REDUCTION
!     FACTOR IS 2 IF NO ACCOUNT OF SHIP MOVEMENT HAS BEEN POSSIBLE.

!**   EXTERNALS
!     ---------

!        PEREREV - PERSISTENCE ERROR EVALUATION (COMMON ROUTINE WITH
!                  IFS)

!**   HISTORY
!     -------


!-----------------------------------------------------------------------



USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARCMA   , ONLY : JPMXVAR
USE YOMNUMC  , ONLY : RADIANS  ,RMDI     ,RMINPHOU ,RREDPERR
USE YOMLIM   , ONLY : RLAT20   ,RP700    ,RP250
USE YOMVNMB  , ONLY : NVNUMB
USE YOMPERR  , ONLY : UP110070 ,UP169925 ,UP124900 ,VP110070 ,&
            &VP169925 ,VP124900 ,GP110070 ,GP169925 ,GP124900 ,&
            &TP110070 ,TP169925 ,TP124900 ,RPERER1
USE YOMERR   , ONLY : LPERERCO
USE YOMIOD   , ONLY : NOUT

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KCDTYP
INTEGER(KIND=JPIM) :: KOBTYP
INTEGER(KIND=JPIM) :: KPAR

!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PERERR
REAL(KIND=JPRB) :: PLAT
REAL(KIND=JPRB) :: PLEV1
REAL(KIND=JPRB) :: PLEV2
REAL(KIND=JPRB) :: PLON
REAL(KIND=JPRB) :: POBTIM
REAL(KIND=JPRB) :: PWEIGHT


!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: Z1OMIPHO, ZMX01ERR, ZPERER2


!*
!-----------------------------------------------------------------------

!        0.       EVALUATE THEM HERE OR CALL COMMON ROUTINE WITH IFS
!                 --------------------------------------------------

IF(LPERERCO)      THEN
  CALL PEREREV(KPAR,PLEV1,PLEV2,&
   &KOBTYP,KCDTYP,PLAT,PLON,POBTIM,&
   &PWEIGHT,&
   &NOUT,NVNUMB,JPMXVAR,RLAT20,RP700,RP250,&
   &RREDPERR,RMINPHOU,RADIANS,RMDI,&
   &PERERR)
  GO TO 5
ENDIF
!*
!-----------------------------------------------------------------------

!        1.       PERSISTENCE ERROR (TERM 2)
!                 --------------------------

ZPERER2 = 1.5_JPRB + (0.5_JPRB*MIN(MAX(PLAT,-RLAT20),RLAT20)/RLAT20)*RPERER1


!-----------------------------------------------------------------------

!*       2.       DEFINE WEIGHT. FACTOR DUE TO TENDENCY CORR. (IT IS AN
!                 -----------------------------------------------------
!                 INPUT ARGUMENT NOW)
!                 -------------------


!*
!-----------------------------------------------------------------------

!        3.       FIND OUT PARAMETER/LAYER
!                 ------------------------

ZMX01ERR = RMDI

!*          3.1   U COMPONENT

IF(KPAR == NVNUMB( 1).OR.KPAR == NVNUMB(56)    )             THEN

!*          3.1.1 BELOW 700hPa

  IF(PLEV1 >=  RP700)                    THEN
    ZMX01ERR = UP110070

!*          3.1.2 BELOW 250hPa

  ELSEIF(PLEV1 >=  RP250)               THEN
    ZMX01ERR = UP169925

!*          3.1.3 ABOVE 250hPa

  ELSE
    ZMX01ERR = UP124900
  ENDIF

!*          3.2   V COMPONENT

ELSEIF(KPAR == NVNUMB( 2).OR.KPAR == NVNUMB(57)    )        THEN

!*          3.2.1 BELOW 700hPa

  IF(PLEV1 >=  RP700)                    THEN
    ZMX01ERR = VP110070

!*          3.2.2 BELOW 250hPa

  ELSEIF(PLEV1 >=  RP250)               THEN
    ZMX01ERR = VP169925

!*          3.2.3 ABOVE 250hPa

  ELSE
    ZMX01ERR = VP124900
  ENDIF

!*          3.3   TEMPERATURE

ELSEIF(KPAR == NVNUMB( 8).OR.KPAR == NVNUMB(10)    )        THEN

!*          3.3.1 BELOW 700hPa

  IF(PLEV1 >=  RP700)                    THEN
    ZMX01ERR = TP110070

!*          3.3.2 BELOW 250hPa

  ELSEIF(PLEV1 >=  RP250)               THEN
    ZMX01ERR = TP169925

!*          3.3.3 ABOVE 250hPa

  ELSE
    ZMX01ERR = TP124900
  ENDIF

!*          3.4   GEOPOTENTIAL

ELSEIF(KPAR == NVNUMB( 3))        THEN

!*          3.4.1 BELOW 700hPa

  IF(PLEV1 >=  RP700)                THEN
    ZMX01ERR = GP110070

!*          3.4.2 BELOW 250hPa

  ELSEIF(PLEV1 >=  RP250)           THEN
    ZMX01ERR = GP169925

!*          3.4.3 ABOVE 250hPa

  ELSE
    ZMX01ERR = GP124900
  ENDIF

!*          3.5   NOT KNOWN PARAMETER

ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE OBSPERR'')')
  WRITE(NOUT,'('' NOT KNOWN OBS. VARIABLE'',I10)') KPAR
  CALL ABOR1('SUBROUTINE OBSPERR')
ENDIF

!*          3.6   REDUCE MAX. HOURLY PER. ERROR BY 6
!                 (IT IS LIKE THAT IN THE OI)

ZMX01ERR = ZMX01ERR / RREDPERR
!*
!-----------------------------------------------------------------------

!        4.       FINAL PERSISTENCE ERROR
!                 -----------------------

Z1OMIPHO=  1.0_JPRB/RMINPHOU
PERERR  =  ZMX01ERR *&
           &(1.0_JPRB+2.0_JPRB*SIN(2.0_JPRB*ABS(PLAT)*RADIANS)) *&
           &ZPERER2 *&
           &ABS(POBTIM) *&
           &PWEIGHT *&
           &Z1OMIPHO
!*
!-----------------------------------------------------------------------

!        5.       RETURN
!                 ------

5 CONTINUE
RETURN
END SUBROUTINE OBSPERR
