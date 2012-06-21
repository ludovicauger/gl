SUBROUTINE AVAL(KPROMA,KSTART,KPROF,KLEV,KOPLEV,&
           &PEPRSH,PEPRSF,PEPXP,PEPXPD,PTS1,PTS2,PORO1,&
           &PEPESH,PEPESF,PEXES,PEXESO,PVAH1,PVBH1,PEORG,&
           &PEPR2H,PEPR2F,PORO2,PALFA,PALFAH,PLNPR,PALPH,PDELP,&
           &PRDELP,PRTGR,PRPRES,PRPP,PVDELB,PVC,&
           &PU1,PV1,PU2,PV2,PFI2,PT1,PT2,PQ1,PQ2,PRH2,PR,&
           &PQL1,PQI1,PQA1,PO31,PSPD1,PWW1,&
           &PQL2,PQI2,PQA2,PO32,PSPD2,PWH2,PWF2,&
           &PCP,PKAPA,PV00,PDTDZSG,LDSPCH,LDNEIG1,LDNEIG2,LDOBS,&
           &LDHUM,LDWAT,LDICE,LDCFR,LDO3,LDPDEP,LDWHALF,LDWFULL,PEPS2)

!**** *AVAL* - Arpege - Vertical - Arpege - Liasion.

!     PURPOSE.
!     --------
!           VERTICAL INTERPOLATION WITH PBL DISPLACEMENT TAKEN IN.

!**   INTERFACE.
!     ----------

!        *CALL* *AVAL(KPROMA,KSTART,KPROF,KLEV,KOPLEV,
!     *           PEPRSH,PEPRSF,PEPXP,PEPXPD,PTS1,PTS2,PORO1,
!     *           PEPESH,PEPESF,PEXES,PEXESO,PVAH1,PVBH1,PEORG,
!     *           PEPR2H,PEPR2F,PORO2,PALFA,PALFAH,PLNPR,PALPH,PDELP,
!     *           PRDELP,PRTGR,PRPRES,PRPP,PVDELB,PVC,
!     *           PU1,PV1,PU2,PV2,PFI2,PT1,PT2,PQ1,PQ2,PRH2,PR,
!     *           PQL1,PQI1,PQA1,PO31,PSPD1,PWW1,
!     *           PQL2,PQI2,PQA2,PO32,PSPD2,PWH2,PWF2,
!     *           PCP,PKAPA,PV00,PDTDZSG,LDSPCH,LDNEIG1,LDNEIG2,LDOBS,
!     *           LDHUM,LDWAT,LDICE,LDCFR,LDO3,LDPDEP,LDWHALF,LDWFULL,PEPS2)


!        EXPLICIT ARGUMENTS :   KPROMA    : HORIZONTAL DIMENSIONING.
!        --------------------   KSTART    : STARTING VALUE FOR WORK
!                               KPROF     : DEPTH OF WORK.
!                               KLEV     : NUMBER OF LEVELS S - 1.
!                               KOPLEV    : NUMBER OF LEVELS S - 2.
!                               KLEVB     : FLAGS OF LEVELS
!                               PEPRSH    : HALF PRESSURES SYSTEM 1.
!                               PEPRSF    : FULL PRESSURES SYSTEM 1.
!                               PEPXP      : HALF, FULL AND LN PRES.
!       Input :                 PEPXPD     : 1./DP AND 1./D(LN P).
!                               PTS1       : SURF. TEMP. SYSTEM 1.
!                               PTS2       : SURF. TEMP. SYSTEM 2.
!                               PEPS2      : SURF. PRES. SYSTEM 2.
!                               PORO1     : OROGRAPHIE SYSTEM 1.
!                               PORO2     : OROGRAPHIE SYSTEM 2.
!                               PEPESH    : HALF PRES. SYSTEM ESC.
!                               PEPESF    : FULL PRES. SYSTEM ESC.
!                               PEXES     : HALF, FULL AND LN P ESC.
!                               PEXESO    : 1./DP AND 1./D(LN P)ESC.
!                               PVAH1     : A-COEFFICIENTS SYSTEM 1.
!                               PVBH1     : B-COEFFICIENTS SYSTEM 1.
!                               PEPR2H     : PRESSURES HALF LEV. S-2.
!                               PEPR2F     : PRESSURES FULL LEV. S-2.
!                               PALFA     : WEIGHTS FOR PROFILES.
!                               PALFAH    : WEIGHTS FOR PROFILES. (half levels)
!                               PLNPR     : LOGARITHM OF RATIO PRESS.
!                               PALPH     : COEFF. OF THE HYDROSTATIC
!                               PT1       : TEMPERATURE SYSTEM 1.
!                               PQ1       : SPECIFIC. HUM. SYSTEM 1.
!                               PU1       : U - WIND       SYSTEM 1.
!                               PV1       : V - WIND       SYSTEM 1.
!                               PQL1      : Liquid water 1
!                               PQI1      : Ice 1
!                               PQA1      : Cloud Cover 1           
!                               PO31      : Ozone mixing ratio 1           
!                               PSPD1     : Pressure Departure 1
!                               PWW1      : Vert. velocity w at half levels 1
!                               PR        : GAS CONSTANT.( ACC. TO Q).
!                               PCP       : SPEC. HEAT.  ( ACC. TO Q).
!                               PKAPA     : R/CP         ( ACC. TO Q).
!                               PV00      : Standard Ref. Pressure
!                               PDTDZSG   : - RDTDZ1/RG
!                               LDSPCH    : .TRUE. : Specific Hum. kept
!                                           .FALSE.: Relative Hum. kept
!                               LDNEIG1   : key for input thermodynamics
!                               LDNEIG2   : key for output thermodynamics
!                               LDOBS     : key for obs-operator outputs:
!                                         : .TRUE. : PFI2, PEORG outputs,
!                                           .FALSE.: Standard output,
!                                           PFI2, PEORG filled by 0.
!                               LDHUM     : pp of specific moisture requested
!                               LDWAT     : pp of liquid water requested
!                               LDICE     : pp of ice requested
!                               LDCFR     : pp of cloud fraction requested
!                               LDO3      : pp of ozone mixing ratio requested
!                               LDPDEP    : pp of NH pressure departure requested
!                               LDWHALF   : pp of NH vertic. velocity at half levels requested
!                               LDWFULL   : pp of NH vertic. velocity at full levels requested
! -----------------------------------------------------------------------
!                               PT2       : TEMPERATURE SYSTEM 2.
!                               PQ2       : SPECIFIC. HUM. SYSTEM 2.
!       Output :                PU2       : U - WIND       SYSTEM 2.
!                               PV2       : V - WIND       SYSTEM 2.
!                               PQL2      : Liquid water 2
!                               PQI2      : Ice 2
!                               PQA2      : Cloud Cover 2
!                               PO32      : Ozone mixing ratio 2
!                               PSPD2     : Pressure Departure 2
!                               PWH2,PWF2 : Vert. velocity half/full lev. 2
!                               PRH2      : RELATIVE HUMID.SYSTEM 2.
!         (if LDOBS)            PFI2      : GEOPOTENCIAL   SYSTEM 2.
!         (if LDOBS)            PEORG     : PRESSURES OF DATA ORIGIN.




!        IMPLICIT ARGUMENTS
!        --------------------
!                 YOMCST
!                 YOMPHY
!                 YOMLUN

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!          GPRH
!          GPXYB
!          GPPRE
!          GPRCP
!          PPFLEV
!          PPUV
!          PPT
!          PPQ
!          PPRH
!          PPGEOP
!          BOB

!     REFERENCE.
!     ----------
!        ARPEGE/ALADIN DOCUMENTATION.

!     AUTHOR.
!     -------
!        RADMILA BUBNOVA *GMAP/COMPAS - STAGE MICECO*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 91-10-24

!        Modified : 92-09-17 by R. Bubnova: Obs-operator option
!        Modified : 94-05-13 by Eric Bazile ( Liquid Water and Ice )
!        Modified : 95-02-13 by Radmila Bubnova (NH variables)
!    R. El Khatib : 97-06-02  3 NH fields
!    R. El Khatib : 98-09-01 Remove unused arg. PTS00
!    R. El Khatib : 98-12-11 Cleanup pp of liquid water
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
            &RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
            &RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
            &RALPD    ,RBETD    ,RGAMD
USE YOMCT0B  , ONLY : LECMWF
USE YOMPHY   , ONLY : LNEIGE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEV
INTEGER_M :: KOPLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART

!     DUMMY LOGICAL SCALARS
LOGICAL LDNEIG1
LOGICAL LDNEIG2
LOGICAL LDOBS
LOGICAL LDSPCH

!     DUMMY REAL SCALARS
REAL_B :: PDTDZSG
REAL_B :: PV00



LOGICAL, INTENT(IN) :: LDHUM, LDWAT, LDICE, LDCFR, LDO3, LDPDEP
LOGICAL, INTENT(IN) :: LDWHALF, LDWFULL

! INPUT - SYSTEM 1 :  DECLARATION.

REAL_B ::    PEPRSH(KPROMA,0:KLEV)  ,   PEPRSF(KPROMA,KLEV)
REAL_B ::    PEPXP (KPROMA,0:KLEV,4),   PEPXPD(KPROMA,0:KLEV,4)
REAL_B ::    PEPESH(KPROMA,0:KLEV)  ,   PEPESF(KPROMA,KLEV)
REAL_B ::    PEXES (KPROMA,0:KLEV,4),   PEXESO(KPROMA,0:KLEV,4)
REAL_B ::    PVBH1 (0:KLEV)         ,   PVDELB(KLEV)
REAL_B ::    PVAH1 (0:KLEV)         ,   PVC   (KLEV)
REAL_B ::    PTS1  (KPROMA)
REAL_B ::    PORO1 (KPROMA)
REAL_B ::    PLNPR (KPROMA,KLEV)    ,   PALPH (KPROMA,KLEV)
REAL_B ::    PDELP (KPROMA,KLEV)    ,   PRDELP(KPROMA,KLEV)
REAL_B ::    PRTGR (KPROMA,KLEV)    ,   PRPRES(KPROMA,KLEV)
REAL_B ::    PRPP  (KPROMA,KLEV)
REAL_B ::    PT1   (KPROMA,0:KLEV)  ,   PQ1   (KPROMA,0:KLEV)
REAL_B ::    PU1   (KPROMA,0:KLEV)  ,   PV1   (KPROMA,0:KLEV)
REAL_B ::    PQL1  (KPROMA,0:KLEV)  ,   PQI1 (KPROMA,0:KLEV)
REAL_B ::    PQA1  (KPROMA,0:KLEV)  ,   PO31 (KPROMA,0:KLEV)
REAL_B ::    PSPD1 (KPROMA,0:KLEV)  ,   PWW1 (KPROMA,0:KLEV)
REAL_B ::    PR    (KPROMA,KLEV)    ,   PCP   (KPROMA,KLEV)
REAL_B ::    PKAPA (KPROMA,KLEV)

!    SYSTEM 2 : DECLARATION

REAL_B ::    PEPR2H(KPROMA,KOPLEV,0:1), PEPR2F(KPROMA,KOPLEV)
REAL_B ::    PALFA (KPROMA,KOPLEV)  ,   PEORG (KPROMA,KOPLEV)
REAL_B ::    PT2   (KPROMA,KOPLEV)  ,   PQ2   (KPROMA,KOPLEV)
REAL_B ::    PU2   (KPROMA,KOPLEV)  ,   PV2   (KPROMA,KOPLEV)
REAL_B ::    PRH2  (KPROMA,KOPLEV)  ,   PFI2  (KPROMA,KOPLEV)
REAL_B ::    PTS2  (KPROMA)         ,   PORO2 (KPROMA)
REAL_B ::    PQL2  (KPROMA,KOPLEV)  ,   PQI2  (KPROMA,KOPLEV)
REAL_B ::    PQA2  (KPROMA,KOPLEV)  ,   PO32  (KPROMA,KOPLEV)   
REAL_B ::    PEPS2 (KPROMA)
REAL_B ::    PSPD2 (KPROMA,KOPLEV)  ,   PWF2  (KPROMA,KOPLEV)
REAL_B ::    PWH2  (KPROMA,KOPLEV,0:1), PALFAH(KPROMA,KOPLEV,0:1)


! * Local arrays.

LOGICAL LLBELO(KPROMA,KOPLEV), LLBELOH(KPROMA,KOPLEV,0:1)
LOGICAL LLBELS(KPROMA,KOPLEV), LLBELSH(KPROMA,KOPLEV,0:1)
LOGICAL LLBLO (KOPLEV)       , LLBLOH(KOPLEV,0:1)
LOGICAL LLBLS (KOPLEV)       , LLBLSH(KOPLEV,0:1)

INTEGER_M :: ILEVB (KPROMA,KOPLEV,4), ILEVBH(KPROMA,KOPLEV,4,0:1)

REAL_B ::    ZLNP2F(KPROMA,KOPLEV)
REAL_B ::    ZVBH1 (KPROMA,0:KLEV),   ZBORG (KPROMA,KOPLEV)
REAL_B ::    ZRH1  (KPROMA,0:KLEV)
REAL_B ::    ZTHETA(KPROMA,  KLEV)
REAL_B ::    ZTHETS(KPROMA)       ,   ZTHES2(KPROMA)
REAL_B ::    ZTSEA (KPROMA)       ,   ZCINT (KPROMA)
REAL_B ::    ZTSTAR (KPROMA)
REAL_B ::    ZSUM  (KPROMA)
REAL_B ::    ZTE   (KPROMA,0:KLEV),   ZQE   (KPROMA,0:KLEV)
REAL_B ::    ZUE   (KPROMA,0:KLEV),   ZVE   (KPROMA,0:KLEV)
REAL_B ::    ZQLE  (KPROMA,0:KLEV),   ZQIE  (KPROMA,0:KLEV)
REAL_B ::    ZSPDE (KPROMA,0:KLEV),   ZWWDE (KPROMA,0:KLEV)
REAL_B ::    ZQAE  (KPROMA,0:KLEV),   ZO3E  (KPROMA,0:KLEV)
REAL_B ::    ZWORK (KPROMA,KOPLEV),   ZWORK1(KPROMA,KOPLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ISLCT, JH, JLEV, JROF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLEXTR

!     LOCAL REAL SCALARS
REAL_B :: ZDELTA, ZES, ZRELH, ZRHMAX, ZRHMIN


!                         LLBELO  :  .TRUE. IF GO UNDER LOWEST
!                                    FULL LEVEL OF SYSTEM 1.
!                         LLBELS  :  .TRUE. IF GO UNDER PORO1.
!                         LLBLO   :  TABLE OF OCCURENCE OF LLBELO.
!                         LLBLS   :  TABLE OF OCCURENCE OF LLBELS.
!                         ZLNP2F  :  LOG(PRESSURES 2 AT FULL LEVELS)
!                         ZVBH1   :  B-COEFFICIENTS 1 FILLED TO STRING.
!                         ZBORG   :  B-COEFFICIENTS 1 INT. TO OUTPUT L.
!                         ZRH1    :  RELATIVE HUMIDITY 1
!                         ZTHETA  :  POTENTIAL TEMPERATURE    1
!                         ZTHETS  :  SURFACE POTENT. TEMPER.  1
!                         ZTHES2  :  SURFACE POTENT. TEMPER.  2
!                         ZTSEA   :  STAND. SURF. TEMPER. AT SEA LEV.
!                         ZCINT   :  GEOPOTENTIAL INTEGRATION CONST.
!                         ZTE     :  TEMP. - ESCALE
!                         ZQE     :  SPEC. HUM. - ESCALE
!                         ZUE     :  U - WIND   - ESCALE
!                         ZVE     :  V - WIND   - ESCALE
!                         ZQLE    :  LIQ. WATER - ESCALE
!                         ZQIE    :  ICE        - ESCALE
!                         ZSPDE   :  PRESS. DEP.- ESCALE
!                         ZWWDE   :  VERT. velocity. - ESCALE
!                         ZWORK   :  WORKING ARRAY.
!                         ZWORK1  :  WORKING ARRAY.


#include "fcttrm.h"


!*       1.    TRANSFER SYSTEM 1 TO ESCALE SYSTEM.
!              -----------------------------------


DO JLEV = 0, KLEV
  DO JROF = KSTART,KPROF
    ZVBH1(JROF,JLEV) = PVBH1(JLEV)
  ENDDO
ENDDO

IF (LDOBS) THEN
  DO JLEV = 1, KOPLEV
    DO JROF = KSTART,KPROF
      ZBORG(JROF,JLEV) = _ZERO_
      PFI2 (JROF,JLEV) = _ZERO_
      PEORG(JROF,JLEV) = _ZERO_
    ENDDO
  ENDDO
ENDIF

!*       1.1   PREPARATION FOR TEMPERATURE -  COMPUTE THETA,
!              STANDARD SEA LEVEL TEMPERATURE, SCALE VD (NHDYN)

! NO USE OF ESCALE SYSTEM IN ECMWF MODE
IF( LECMWF ) THEN
  CALL CTSTAR(KPROMA,KSTART,KPROF,PT1(1,KLEV-1),PEPRSH(1,KLEV),&
   &PEPRSF(1,KLEV-1),PORO1,ZTSTAR,ZTSEA)

ELSE
! USE OF ESCALE SYSTEM IN LARPEGE MODE
  DO JLEV = 1,KLEV
    DO JROF = KSTART,KPROF
      ZTHETA(JROF,JLEV) = PT1(JROF,JLEV)*(PV00/PEPRSF(JROF,JLEV))&
       &**PKAPA(JROF,JLEV)
    ENDDO
  ENDDO

  DO JROF = KSTART,KPROF
    ZTHETS(JROF) = PTS1(JROF)*(PV00/PEPRSH(JROF,KLEV))**PKAPA(JROF,KLEV)
    ZTHES2(JROF) = PTS2(JROF)*(PV00/PEPESH(JROF,KLEV))**PKAPA(JROF,KLEV)
    ZTSEA (JROF) = PTS1(JROF)+PDTDZSG*PORO1(JROF)
    ZTSTAR(JROF) = PTS1(JROF)
  ENDDO

!*       1.2   TRANSFER TEMPERATURE.

  DO JLEV = 1,KLEV
    DO JROF = KSTART,KPROF
      ZTE(JROF,JLEV) = (ZTHETA(JROF,JLEV)-ZTHETS(JROF)+&
       &ZTHES2(JROF))&
       &*(PEPESF(JROF,JLEV)/PV00)**PKAPA(JROF,JLEV)
    ENDDO
  ENDDO

  IF(LDSPCH) THEN

!*       1.3   TRANSFER SPECIFIC HUMIDITY (KEPT) .

    DO JLEV = 1,KLEV
      DO JROF = KSTART,KPROF
        ZQE(JROF,JLEV) = PQ1(JROF,JLEV)
      ENDDO
    ENDDO

  ELSE

!*       1.4   TRANSFER RELATIVE HUMIDITY (KEPT) .

    DO JLEV = 1,KLEV
      DO JROF = KSTART,KPROF
        IF(LDNEIG1) THEN
          ZDELTA=MAX(_ZERO_,SIGN(_ONE_,RTT-PT1(JROF,JLEV)))
        ELSE
          ZDELTA=_ZERO_
        ENDIF
        ZES=FOEW(PT1(JROF,JLEV),ZDELTA)
        ZRELH=(PEPRSF(JROF,JLEV)*PQ1(JROF,JLEV)*(RETV+_ONE_))&
         &/((_ONE_+RETV*PQ1(JROF,JLEV))*ZES)
        ZRH1(JROF,JLEV)=MAX(_ZERO_,MIN(ZRELH,_ONE_))
      ENDDO
    ENDDO

    DO JLEV = 1,KLEV
      DO JROF = KSTART,KPROF
        IF(LDNEIG1) THEN
          ZDELTA=MAX(_ZERO_,SIGN(_ONE_,RTT-ZTE(JROF,JLEV)))
        ELSE
          ZDELTA=_ZERO_
        ENDIF
        ZES=FOEW(ZTE(JROF,JLEV),ZDELTA)
        ZQE(JROF,JLEV)=-ZRH1(JROF,JLEV)*ZES/(RETV*&
         &ZRH1(JROF,JLEV)*ZES-PEPESF(JROF,JLEV)*(RETV+_ONE_))
      ENDDO
    ENDDO

  ENDIF

!*       1.5   TRANSFER WIND COMPONENTS, LIQUID WATER AND ICE (KEPT).

  DO JLEV = 1,KLEV
    DO JROF = KSTART,KPROF
      ZUE(JROF,JLEV) = PU1(JROF,JLEV)
      ZVE(JROF,JLEV) = PV1(JROF,JLEV)
      IF(LDWAT) THEN
        ZQLE(JROF,JLEV) = PQL1(JROF,JLEV)
      ENDIF
      IF(LDICE) THEN
        ZQIE(JROF,JLEV) = PQI1(JROF,JLEV)
      ENDIF
      IF (LDCFR) THEN
        ZQAE(JROF,JLEV) = PQA1(JROF,JLEV)
      ENDIF
      IF (LDO3) THEN
        ZO3E(JROF,JLEV) = PO31(JROF,JLEV)
      ENDIF
      IF(LDPDEP) THEN
        ZSPDE(JROF,JLEV) = PSPD1(JROF,JLEV)
      ENDIF
    ENDDO
  ENDDO
  IF(LDWHALF.OR.LDWFULL) THEN
    DO JLEV =0,KLEV
      DO JROF = KSTART,KPROF
        ZWWDE(JROF,JLEV) = PWW1(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

ENDIF

!*       2.    LANCE A L'AVEUGLETTE.
!              ---------------------


!*       2.1   INITIALIZE FLAGS FOR SYSTEM 1 AND LOG(PEPR2F).

CALL PPFLEV(KPROMA,KSTART,KPROF,KLEV,KOPLEV,&
            &PEPR2F,PEPRSH,PEPRSF,&
            &ILEVB,&
            &LLBELO,LLBELS,LLBLO,LLBLS)
IF (LDWHALF) THEN
  DO JH=0,1
    CALL PPFLEV(KPROMA,KSTART,KPROF,KLEV,KOPLEV,&
     &PEPR2H(1,1,JH),PEPRSH,PEPRSF,&
     &ILEVBH(1,1,1,JH),LLBELOH(1,1,JH),&
     &LLBELSH(1,1,JH),LLBLOH(1,JH),LLBLSH(1,JH))
  ENDDO
ENDIF

DO JLEV = 1,KOPLEV
  DO JROF = KSTART,KPROF
    ZLNP2F(JROF,JLEV) = LOG(PEPR2F(JROF,JLEV))
  ENDDO
ENDDO

!*       2.2   TEMPERATURE 1 ---> POST PROC. ---> 2

LLEXTR = .TRUE.
CALL PPT(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
     &PEPR2F,ZLNP2F,LLBELO,LLBELS,LLBLO,LLBLS,LLEXTR,PORO1,&
     &PEPXP,PEPXPD,ZTSTAR,ZTSEA,PR,&
     &PT1,PT2)

!*       2.3   SPECIFIC HUMIDITY 1 ---> POST PROC. ---> 2

CALL PPQ(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
         &PEPR2F,LLBELO,LLBLO,PEPXP,PEPXPD,&
         &PQ1,PQ2)

!*       2.4   RELAT. HUM. 1 ---> POST PROC. ---> 2

LNEIGE=LDNEIG1
ZRHMAX=_ONE_
ZRHMIN=_ZERO_
CALL PPRH(.FALSE.,KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
         &PEPR2F,LLBELO,LLBLO,ZRHMAX,ZRHMIN,PEPXP,PEPXPD,&
         &PQ1,PT1,PRH2)

!*       2.5   WINDS       1 ---> POST PROC. ---> 2

CALL PPUV(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
         &LLBELO,LLBLO,ZLNP2F,PEPXP,PEPXPD,&
         &PU1,PV1,PU2,PV2)

IF(LDOBS) THEN

!*          2.6   GEOPOTENTIAL 1 ---> POST PROC. ---> 2

  LLEXTR = .TRUE.
  CALL PPGEOP(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
   &PEPR2F,ZLNP2F,LLBELO,LLBELS,LLBLO,LLBLS,LLEXTR,PORO1,&
   &PEPXP,PEPXPD,ZTSTAR,ZTSEA,PR,PLNPR,PALPH,&
   &PT1,PFI2)

ENDIF

IF (LDWAT) THEN

!*          2.7   LIQUID WATER 1 ---> POST PROC. ---> 2

  CALL PPQ(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
   &PEPR2F,LLBELO,LLBLO,PEPXP,PEPXPD,&
   &PQL1,PQL2)

ENDIF

IF (LDICE) THEN

!*          2.8   ICE 1 ---> POST PROC. ---> 2

  CALL PPQ(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
   &PEPR2F,LLBELO,LLBLO,PEPXP,PEPXPD,&
   &PQI1,PQI2)

ENDIF

IF (LDCFR) THEN

!*          2.9   CLOUD COVER 1 ---> POST PROC. ---> 2    
  CALL PPQ(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
   &PEPR2F,LLBELO,LLBLO,PEPXP,PEPXPD,&
   &PQA1,PQA2)

ENDIF

IF (LDO3) THEN

!*          2.10   OZONE 1 ---> POST PROC. ---> 2    
  CALL PPQ(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
   &PEPR2F,LLBELO,LLBLO,PEPXP,PEPXPD,&
   &PO31,PO32)

ENDIF


IF(LDPDEP) THEN

!*          2.11   PRESSURE DEPARTURE 1 ---> POST PROC. ---> 2
  CALL PPQ(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
   &PEPR2F,LLBELO,LLBLO,PEPXP,PEPXPD,&
   &PSPD1,PSPD2)

ENDIF

IF(LDWFULL) THEN
  ISLCT=1
  CALL PP2DINT(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,KOPLEV,ILEVB,&
   &ISLCT,LLBELS,LLBLS,PEPR2F,PEPXP,PEPXPD,PWW1,PWF2)

ENDIF

IF(LDWHALF) THEN
  ISLCT=1
  DO JH=0,1
    CALL PP2DINT(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,KOPLEV,&
     &ILEVBH(1,1,1,JH),ISLCT,LLBELSH(1,1,JH),&
     &LLBLSH(1,JH),PEPR2H(1,1,JH),PEPXP,PEPXPD,&
     &PWW1,PWH2(1,1,JH))
  ENDDO

ENDIF

IF( .NOT. LECMWF ) THEN


!*       3.    INTERPOLATE THE SYSTEM ESCALE AND MAKE FINAL PROFILE.
!              -----------------------------------------------------


!*       3.1   INITIALIZE FLAGS FOR SYSTEM ESCALE.


  CALL PPFLEV(KPROMA,KSTART,KPROF,KLEV,KOPLEV,&
   &PEPR2F,PEPESH,PEPESF,&
   &ILEVB,&
   &LLBELO,LLBELS,LLBLO,LLBLS)

  IF(LDOBS) THEN

!*          3.1.1   INTERPOLATE B - COEFFICIENTS  ----> 2

    CALL BOB(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
     &PEPR2F,LLBELO,LLBLO,PEXES,PEXESO,&
     &ZVBH1,ZBORG)

    DO JLEV = 1, KOPLEV
      DO JROF = KSTART, KPROF
        PEORG(JROF,JLEV) = PEPR2F(JROF,JLEV)+(_ONE_-PALFA(JROF,&
         &JLEV))*&
         &ZBORG(JROF,JLEV)*(PEPRSH(JROF,KLEV) -&
         &PEPS2(JROF))
      ENDDO
    ENDDO

  ENDIF

!*       3.2   TEMPERATURE E ---> POST PROC. ---> ZWORK

  LLEXTR = .TRUE.
  CALL GPRCP(KPROMA,KSTART,KPROF,KLEV,ZQE(1,1),ZQIE(1,1),&
   &ZQLE(1,1),PCP,PR,PKAPA)
  CALL PPT(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
   &PEPR2F,ZLNP2F,LLBELO,LLBELS,LLBLO,LLBLS,LLEXTR,PORO2,&
   &PEXES,PEXESO,PTS2,ZTSEA,PR,ZTE,ZWORK)

!*       3.3   COMBINE TWO TEMPERATURE PROFILES.

  DO JLEV = 1,KOPLEV
    DO JROF = KSTART,KPROF
      PT2(JROF,JLEV) = PALFA(JROF,JLEV)*PT2(JROF,JLEV)&
       &+(_ONE_-PALFA(JROF,JLEV))*ZWORK(JROF,JLEV)
    ENDDO
  ENDDO

  IF(LDSPCH) THEN

!*       3.4   SPECIFIC HUMIDITY E ---> POST PROC. ---> ZWORK

    CALL PPQ(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
     &PEPR2F,LLBELO,LLBLO,PEXES,PEXESO,&
     &ZQE,ZWORK)

!*       3.5   COMBINE TWO MIXING RATIO PROFILES.

    DO JLEV = 1,KOPLEV
      DO JROF = KSTART,KPROF
        PQ2(JROF,JLEV) = PALFA(JROF,JLEV)*PQ2(JROF,JLEV)&
         &+(_ONE_-PALFA(JROF,JLEV))*ZWORK(JROF,JLEV)
      ENDDO
    ENDDO

    DO JLEV = 1,KOPLEV
      DO JROF = KSTART,KPROF
        IF(LDNEIG2) THEN
          ZDELTA=MAX(_ZERO_,SIGN(_ONE_,RTT-PT2(JROF,JLEV)))
        ELSE
          ZDELTA=_ZERO_
        ENDIF
        ZES=FOEW(PT2(JROF,JLEV),ZDELTA)
        ZRELH=(PEPR2F(JROF,JLEV)*PQ2(JROF,JLEV)*(RETV+_ONE_))&
         &/((_ONE_+RETV*PQ2(JROF,JLEV))*ZES)
        PRH2(JROF,JLEV)=MAX(_ZERO_,MIN(ZRELH,_ONE_))
      ENDDO
    ENDDO

  ELSE

!*       3.6   RELAT. HUM. E ---> POST PROC. ---> ZWORK

    ZRHMAX=_ONE_
    ZRHMIN=_ZERO_
    CALL PPRH(.FALSE.,KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
     &PEPR2F,LLBELO,LLBLO,ZRHMAX,ZRHMIN,PEXES,PEXESO,&
     &ZQE,ZTE,ZWORK)

!*       3.7   COMBINE TWO RELATIVE HUMIDITY PROFILES.

    DO JLEV = 1,KOPLEV
      DO JROF = KSTART,KPROF
        PRH2(JROF,JLEV) = PALFA(JROF,JLEV)*PRH2(JROF,JLEV)&
         &+(_ONE_-PALFA(JROF,JLEV))*ZWORK(JROF,JLEV)
      ENDDO
    ENDDO

    DO JLEV = 1,KOPLEV
      DO JROF = KSTART,KPROF
        IF(LDNEIG2) THEN
          ZDELTA=MAX(_ZERO_,SIGN(_ONE_,RTT-PT2(JROF,JLEV)))
        ELSE
          ZDELTA=_ZERO_
        ENDIF
        ZES=FOEW(PT2(JROF,JLEV),ZDELTA)
        PQ2(JROF,JLEV)=-PRH2(JROF,JLEV)*ZES/(RETV*&
         &PRH2(JROF,JLEV)*ZES-PEPR2F(JROF,JLEV)*(RETV+_ONE_))
      ENDDO
    ENDDO

  ENDIF

!*       3.8   WINDS       E ---> POST PROC. ---> ZWORK,ZWORK1

  CALL PPUV(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
   &LLBELO,LLBLO,ZLNP2F,PEXES,PEXESO,&
   &ZUE,ZVE,ZWORK,ZWORK1)

!*       3.9   COMBINE TWO WINDS PROFILES.

  DO JLEV = 1,KOPLEV
    DO JROF = KSTART,KPROF
      PU2(JROF,JLEV) = PALFA(JROF,JLEV)*PU2(JROF,JLEV)&
       &+(_ONE_-PALFA(JROF,JLEV))*ZWORK(JROF,JLEV)
      PV2(JROF,JLEV) = PALFA(JROF,JLEV)*PV2(JROF,JLEV)&
       &+ (_ONE_-PALFA(JROF,JLEV))*ZWORK1(JROF,JLEV)
    ENDDO
  ENDDO

  IF(LDOBS) THEN

    CALL GPPREH(KPROMA,KSTART,KPROF,KLEV,PVAH1,PVBH1,PEPESH)
    CALL GPXYB(KPROMA,KSTART,KPROF,KLEV,PVDELB,PVC,PEPESH,PDELP,&
     &PRDELP,PLNPR,PALPH,PRTGR,PRPRES,PRPP)
    CALL GPPREF(KPROMA,KSTART,KPROF,KLEV,PVAH1,PVBH1,PALPH,PEPESH,PEPESF)
!  PR is calculated yet (via GPRCP, called before previous call to PPT).

!*          3.9.1   GEOPOTENTIAL E ---> POST PROC. ---> ZWORK

    LLEXTR = .TRUE.
    CALL PPGEOP(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
     &PEPR2F,ZLNP2F,LLBELO,LLBELS,LLBLO,LLBLS,LLEXTR,PORO2,&
     &PEXES,PEXESO,PTS2,ZTSEA,PR,PLNPR,PALPH,&
     &ZTE,ZWORK)

!*          3.9.2   COMBINE TWO GEOPOTENTIAL PROFILES.

    DO JROF = KSTART,KPROF
      ZCINT(JROF)  = _ZERO_
      ZSUM (JROF)  = _ZERO_
      DO JLEV = 1,KOPLEV
        ZCINT(JROF)  = ZCINT(JROF) + (PFI2(JROF,JLEV)-&
         &ZWORK(JROF,JLEV))*(_ONE_-PALFA(JROF,JLEV))*&
         &(_ONE_ -PALFA(JROF,JLEV))
        ZSUM (JROF)  = ZSUM (JROF) + (_ONE_-PALFA(JROF,JLEV))*&
         &(_ONE_ -PALFA(JROF,JLEV))
      ENDDO
    ENDDO

    DO JROF = KSTART,KPROF
      ZCINT(JROF)  = ZCINT(JROF)/MAX(ZSUM(JROF),1.E-12_JPRB)
    ENDDO

    DO JLEV = 1,KOPLEV
      DO JROF = KSTART,KPROF
        PFI2(JROF,JLEV) = PALFA(JROF,JLEV)*PFI2(JROF,JLEV)&
         &+(_ONE_-PALFA(JROF,JLEV))*(ZWORK(JROF,JLEV)+&
         &ZCINT(JROF))
      ENDDO
    ENDDO

  ENDIF

  IF (LDWAT) THEN

!*          3.9.3   LIQUID WATER E ---> POST PROC. ---> ZWORK

    CALL PPQ(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
     &PEPR2F,LLBELO,LLBLO,PEXES,PEXESO,&
     &ZQLE,ZWORK)

!*          3.9.4   COMBINE TWO LIQUID WATER PROFILES.

    DO JLEV = 1,KOPLEV
      DO JROF = KSTART,KPROF
        PQL2(JROF,JLEV) = PALFA(JROF,JLEV)*PQL2(JROF,JLEV)&
         &+(_ONE_-PALFA(JROF,JLEV))*ZWORK(JROF,JLEV)
      ENDDO
    ENDDO

  ENDIF

  IF (LDICE) THEN

!*          3.9.5   ICE  E ---> POST PROC. ---> ZWORK

    CALL PPQ(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
     &PEPR2F,LLBELO,LLBLO,PEXES,PEXESO,&
     &ZQIE,ZWORK)

!*          3.9.6   COMBINE TWO LIQUID WATER PROFILES.

    DO JLEV = 1,KOPLEV
      DO JROF = KSTART,KPROF
        PQI2(JROF,JLEV) = PALFA(JROF,JLEV)*PQI2(JROF,JLEV)&
         &+(_ONE_-PALFA(JROF,JLEV))*ZWORK(JROF,JLEV)
      ENDDO
    ENDDO

  ENDIF

  IF (LDCFR) THEN

!*          3.9.7   CLOUD COVER E ---> POST PROC. ---> ZWORK
    CALL PPQ(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
     &PEPR2F,LLBELO,LLBLO,PEXES,PEXESO,&
     &ZQAE,ZWORK)

    DO JLEV = 1,KOPLEV
      DO JROF = KSTART,KPROF
        PQA2(JROF,JLEV) = PALFA(JROF,JLEV)*PQA2(JROF,JLEV)&
         &+(_ONE_-PALFA(JROF,JLEV))*ZWORK(JROF,JLEV)
      ENDDO
    ENDDO

  ENDIF

  IF (LDO3) THEN

!*          3.9.8   OZONE E ---> POST PROC. ---> ZWORK
    CALL PPQ(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
     &PEPR2F,LLBELO,LLBLO,PEXES,PEXESO,&
     &ZO3E,ZWORK)

    DO JLEV = 1,KOPLEV
      DO JROF = KSTART,KPROF
        PO32(JROF,JLEV) = PALFA(JROF,JLEV)*PO32(JROF,JLEV)&
         &+(_ONE_-PALFA(JROF,JLEV))*ZWORK(JROF,JLEV)
      ENDDO
    ENDDO

  ENDIF

  IF(LDPDEP) THEN

!*          4.1     PRESS. DEP. E ---> POST PROC. ---> ZWORK

    CALL PPQ(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,ILEVB,&
     &PEPR2F,LLBELO,LLBLO,PEXES,PEXESO,&
     &ZSPDE,ZWORK)

!*          4.2     COMBINE TWO PRESS. DEP. PROFILES.

    DO JLEV = 1,KOPLEV
      DO JROF = KSTART,KPROF
        PSPD2(JROF,JLEV) = PALFA(JROF,JLEV)*PSPD2(JROF,JLEV)&
         &+(_ONE_-PALFA(JROF,JLEV))*ZWORK(JROF,JLEV)
      ENDDO
    ENDDO

  ENDIF

  IF(LDWFULL) THEN

!*          4.3     VERT. VEL. E ---> POST PROC. ---> ZWORK

    ISLCT=1
    CALL PP2DINT(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,&
     &KOPLEV,ILEVB,&
     &ISLCT,LLBELS,LLBLS,PEPR2F,PEXES,PEXESO,&
     &ZWWDE,ZWORK)

!*          4.4     COMBINE TWO VERT. VEL. PROFILES

    DO JLEV = 1,KOPLEV
      DO JROF = KSTART,KPROF
        PWF2(JROF,JLEV) =PALFA(JROF,JLEV)*PWF2(JROF,JLEV)&
         &+(_ONE_-PALFA(JROF,JLEV))*ZWORK(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

  IF(LDWHALF) THEN
    DO JH=0,1

!*          4.3     VERT. VEL. E ---> POST PROC. ---> ZWORK

      ISLCT=1
      CALL PP2DINT(KPROMA,KSTART,KPROF,KLEV,KOPLEV,1,KOPLEV,&
       &ILEVBH(1,1,1,JH),ISLCT,LLBELSH(1,1,JH),&
       &LLBLSH(1,JH),PEPR2H(1,1,JH),PEXES,PEXESO,&
       &ZWWDE,ZWORK)

!*          4.4     COMBINE TWO VERT. VEL. PROFILES

      DO JLEV = 1,KOPLEV
        DO JROF = KSTART,KPROF
          PWH2(JROF,JLEV,JH)=&
           &PALFAH(JROF,JLEV,JH)*PWH2(JROF,JLEV,JH)&
           &+(_ONE_-PALFAH(JROF,JLEV,JH))*ZWORK(JROF,JLEV)
        ENDDO
      ENDDO

    ENDDO
  ENDIF

ENDIF

RETURN
END SUBROUTINE AVAL
