SUBROUTINE PHYMFPOS(KPROMA,KST,KND,POROG,PGM,PUT0,PVT0,PTT0,PQT0,PLT0,PIT0,&
 &PSPT0,PTS0,PSD0,PSW0,PSF0,PHV0,PSR0,PCLSM,PCZ0H,PCVEG,PCIVE,PCARG,PCD2,&
 &PCSAB,PXTCLS,PXRHCLS,PXUCLS,PXVCLS,&
 &PAUX,KFLDAUX,PGPP,KFLDSPP)

!**** *PHYMFPOS* - post-processing

!     PURPOSE.
!     -------
!           Physico-dynamic post-processing interface for Meteo-France.

!**   INTERFACE.
!     ---------
!        *CALL* *PHYMFPOS(...)

!        EXPLICIT ARGUMENTS :
!        ------------------
!            INPUT :
!        KPROMA    : horizontal dimension 
!        KST       : first point to post-process 
!        KND       : last point to post-process 
!        POROG     : Surface geopotential
!        PGM       : Map factor
!        PUT0      : zonal wind time t
!        PVT0      : meridional wind time t
!        PTT0      : temperature time t
!        PQT0      : humidity time t
!        PLT0      : upper air liquid water time t
!        PIT0      : upper air snow time t
!        PSPT0     : surface pressure variable time t
!        PTS0      : surface temperature
!        PSD0      : snow depth
!        PSW0      : surface water content
!        PSF0      : surface frost
!        PHV0      : resistance to evapotranspiration
!        PSR0      : model roughness length times g
!        PCLSM     : land-sea mask
!        PCZ0H     : roughness length for heat times g
!        PCVEG     : percentage of vegetation
!        PCIVE     : index of vegetation
!        PCARG     : percentage of silt
!        PCD2      : soild depth
!        PCSAB     : percentage of sand
!        PXTCLS    : Tcls from model
!        PXRHCLS   : RHcls from model
!        PXUCLS    : Ucls from model
!        PXVCLS    : Vcls from model
!        KFLDAUX   : number of fields in output array (not fitted)
!        KFLDSPP   : number of fields in output array (fitted)
!            OUTPUT (post-processed fields) :
!        PAUX     : fields to remain gridpoint
!        PGPP     : fields to be spectrally fitted

!     EXTERNALS.
!     ---------

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     -------------
!        ORIGINAL : 2000-10-06
!    R. El Khatib : 01-01-05 plug-in FPCICA instead of FPCAPE
!    R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,LGPQ     ,LGPL     ,LGPI     ,LSPQ     ,&
          & LSPL     ,LSPI
USE YOMGEM   , ONLY : VAH      ,VBH
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,RCS      , &
          & RLVTT    ,RLSTT    ,RTT      ,RALPW    ,RBETW    ,RGAMW    , &
          & RALPS    ,RBETS    ,RGAMS    ,RALPD    ,RBETD    ,RGAMD    , &
          & RG
USE YOMPHY   , ONLY : LNEIGE
USE YOMPHY2  , ONLY : HTCLS
USE YOMFPC   , ONLY : NFPCAPE  ,CFPFMT
USE YOMVPOS  , ONLY : QFPTYPE
USE YOMAFN   , ONLY : TFP_UCLS ,TFP_VCLS ,TFP_TCLS ,TFP_QCLS ,TFP_RCLS ,&
          & TFP_FCLS ,TFP_CAPE ,TFP_CIEN ,TFP_UGST ,TFP_VGST ,TFP_FGST ,&
          & TFP_SMC  ,TFP_ASMC ,TFP_DYNDS

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KPROMA, KST, KND, KFLDAUX, KFLDSPP
REAL_B, INTENT(IN) :: PUT0(KPROMA,NFLEVG), PVT0(KPROMA,NFLEVG)
REAL_B, INTENT(IN) :: PTT0(KPROMA,NFLEVG), PQT0(KPROMA,NFLEVG)
REAL_B, INTENT(IN) :: PLT0(KPROMA,NFLEVG), PIT0(KPROMA,NFLEVG)
REAL_B, INTENT(IN) :: PSPT0(KPROMA), POROG(KPROMA), PGM(KPROMA)
REAL_B, INTENT(IN) :: PTS0 (KPROMA), PSD0 (KPROMA), PSW0 (KPROMA)
REAL_B, INTENT(IN) :: PSF0 (KPROMA), PHV0 (KPROMA), PSR0 (KPROMA)
REAL_B, INTENT(IN) :: PCLSM(KPROMA), PCZ0H(KPROMA), PCIVE(KPROMA)
REAL_B, INTENT(IN) :: PCARG(KPROMA), PCD2 (KPROMA), PCSAB(KPROMA)
REAL_B, INTENT(IN) :: PCVEG(KPROMA), PXTCLS(KPROMA),PXRHCLS(KPROMA)
REAL_B, INTENT(IN) :: PXUCLS(KPROMA), PXVCLS(KPROMA)
REAL_B, INTENT(OUT) :: PAUX(KPROMA,KFLDAUX)
REAL_B, INTENT(OUT) :: PGPP(KPROMA,KFLDSPP)


!     ==== WORKING ARRAYS ===

!     ZPRESH, ZPRESF : HALF LEVEL, FULL LEVEL PRESSURES

REAL_B :: ZPRESH(KPROMA,0:NFLEVG),  ZPRESF(KPROMA,NFLEVG)
REAL_B :: ZUT0(KPROMA,NFLEVG), ZVT0(KPROMA,NFLEVG)
REAL_B :: ZTT0(KPROMA,NFLEVG), ZQT0(KPROMA,NFLEVG)
REAL_B :: ZLT0(KPROMA,NFLEVG), ZIT0(KPROMA,NFLEVG)
REAL_B :: ZXQCLS(KPROMA) ! (analysed) specific moisture at PBL height
REAL_B :: Z1SGM(KPROMA)  ! Reverse map factor

!     ==== LOCAL POST-PROCESSED FIELDS  ===

REAL_B :: ZUCLS(KPROMA) ,ZVCLS(KPROMA) ,ZFCLS(KPROMA) ,ZTCLS(KPROMA)
REAL_B :: ZUGST(KPROMA) ,ZVGST(KPROMA) ,ZFGST(KPROMA) ,ZUSMC(KPROMA)
REAL_B :: ZQCLS(KPROMA) ,ZRHCLS(KPROMA),ZPCLS(KPROMA) ,ZVSMC(KPROMA)
REAL_B :: ZCAPE(KPROMA) ,ZCIN(KPROMA)  ,ZUASM(KPROMA) ,ZVASM(KPROMA)

!     ==== OTHER VARIABLES  ===

REAL_B :: ZDELTA, ZES

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, ICAPE, JI

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLPBL  ! Computation of PBL fields
LOGICAL :: LLICV  ! to activate the computation of CAPE & CIEN
LOGICAL :: LLSMC  ! to activate the computation of Surface MOCON
LOGICAL :: LLASMC ! to activate the computation of analysed surface MOCON

#include "fcttrm.h"

!     ------------------------------------------------------------------

!*       1.    INITIALIZATIONS.
!              ---------------

LLSMC =QFPTYPE%LL(TFP_SMC%ICOD)
LLASMC=QFPTYPE%LL(TFP_ASMC%ICOD)
LLICV = (CFPFMT == 'MODEL') .AND. &
      & (QFPTYPE%LL(TFP_CAPE%ICOD) .OR. QFPTYPE%LL(TFP_CIEN%ICOD))
LLPBL = LLSMC .OR. LLASMC .OR. (LLICV .AND. NFPCAPE >= 3) .OR.         &
      & ((CFPFMT == 'MODEL') .AND.                                     &
      &  QFPTYPE%LL(TFP_UCLS%ICOD) .OR. QFPTYPE%LL(TFP_VCLS%ICOD) .OR. &
      &  QFPTYPE%LL(TFP_TCLS%ICOD) .OR. QFPTYPE%LL(TFP_QCLS%ICOD) .OR. &
      &  QFPTYPE%LL(TFP_RCLS%ICOD) .OR. QFPTYPE%LL(TFP_FCLS%ICOD) .OR. &
      &  QFPTYPE%LL(TFP_UGST%ICOD) .OR. QFPTYPE%LL(TFP_VGST%ICOD) .OR. &
      &  QFPTYPE%LL(TFP_FGST%ICOD))


IF (LLPBL) THEN
  DO JLEV = 1, NFLEVG
    DO JI=KST,KND
      ZUT0(JI,JLEV) = PUT0(JI,JLEV)*PGM(JI)
      ZVT0(JI,JLEV) = PVT0(JI,JLEV)*PGM(JI)
    ENDDO
  ENDDO
ENDIF
IF (LLPBL.OR.LLICV) THEN
  DO JLEV = 1, NFLEVG
    DO JI=KST,KND
      ZTT0(JI,JLEV) = PTT0(JI,JLEV)
    ENDDO
    IF (LGPQ.OR.LSPQ) THEN
      DO JI=KST,KND
        ZQT0(JI,JLEV) = PQT0(JI,JLEV)
      ENDDO
    ELSE
      ZQT0(KST:KND,JLEV) = _ZERO_
    ENDIF
    IF (LGPL.OR.LSPL) THEN
      DO JI=KST,KND
        ZLT0(JI,JLEV) = PLT0(JI,JLEV)
      ENDDO
    ELSE
      ZLT0(KST:KND,JLEV) = _ZERO_
    ENDIF
    IF (LGPI.OR.LSPI) THEN
      DO JI=KST,KND
        ZIT0(JI,JLEV) = PIT0(JI,JLEV)
      ENDDO
    ELSE
      ZIT0(KST:KND,JLEV) = _ZERO_
    ENDIF
  ENDDO
ENDIF

IF (LLPBL.OR.LLICV) THEN
  DO JI=KST,KND
    ZPRESH(JI,NFLEVG) = EXP(PSPT0(JI))
  ENDDO
ENDIF

IF (LLPBL.OR.LLICV) THEN
  CALL GPPRE(KPROMA,KST,KND,NFLEVG,VAH,VBH,ZPRESH,ZPRESF)
ENDIF

DO JI=KST,KND
  Z1SGM(JI)=_ONE_/PGM(JI)
ENDDO

!     ------------------------------------------------------------------

!*       2.    POST-PROCESSING.
!              ---------------


!*      2.1   PBL fields

IF (LLPBL) THEN
  CALL FPACHMT(KPROMA,KST,KND,NFLEVG,POROG,ZTT0,ZQT0,ZIT0,ZLT0,ZUT0,&
   &ZVT0,ZPRESH(1,NFLEVG),PCLSM,PTS0,PSR0,PCZ0H,PCVEG,PCARG,PCD2,PCIVE,&
   &PCSAB,PSD0,PSW0,PSF0,PHV0,ZQCLS,ZRHCLS,ZTCLS,ZUCLS,ZVCLS,ZFCLS,ZUGST,&
   &ZVGST,ZFGST,ZPCLS,'FPACHMT')
  IF (CFPFMT == 'MODEL') THEN
    CALL STORE_DATA(TFP_UCLS%ICOD,1,ZUCLS)
    CALL STORE_DATA(TFP_VCLS%ICOD,1,ZVCLS)
    CALL STORE_DATA(TFP_UGST%ICOD,1,ZUGST)
    CALL STORE_DATA(TFP_VGST%ICOD,1,ZVGST)
    CALL STORE_DATA(TFP_FCLS%ICOD,1,ZFCLS)
    CALL STORE_DATA(TFP_FGST%ICOD,1,ZFGST)
    CALL STORE_DATA(TFP_TCLS%ICOD,1,ZTCLS)
    CALL STORE_DATA(TFP_QCLS%ICOD,1,ZQCLS)
    CALL STORE_DATA(TFP_RCLS%ICOD,1,ZRHCLS)
  ENDIF
ENDIF

!*      2.2   Convection indexes

IF (LLICV) THEN
  IF (NFPCAPE == 4) THEN
    ICAPE=3
    CALL FPCICA(KST,KND,KPROMA,NFLEVG,ICAPE,PXTCLS,ZPCLS,PXRHCLS,ZTT0,ZPRESF,&
     &ZQT0,ZCAPE,ZCIN)
  ELSE
    ICAPE=NFPCAPE
    CALL FPCICA(KST,KND,KPROMA,NFLEVG,ICAPE,ZTCLS,ZPCLS,ZRHCLS,ZTT0,ZPRESF,&
     &ZQT0,ZCAPE,ZCIN)
  ENDIF
  CALL STORE_DATA(TFP_CAPE%ICOD,1,ZCAPE)
  CALL STORE_DATA(TFP_CIEN%ICOD,1,ZCIN)
ENDIF

!*      2.3   Surface moisture convergence

IF (LLSMC) THEN
  DO JI=KST,KND
    ZUSMC(JI)=-ZQCLS(JI)*ZUCLS(JI)
    ZVSMC(JI)=-ZQCLS(JI)*ZVCLS(JI)
  ENDDO
  CALL STORE_DATA(TFP_SMC%ICOD,1,ZUSMC)
  CALL STORE_DATA(TFP_SMC%ICOD,2,ZVSMC)
ENDIF

IF (LLASMC) THEN
  DO JI=KST,KND
!   Compute specific moisture at PBL height 
    IF(LNEIGE) THEN
      ZDELTA=MAX(_ZERO_,SIGN(_ONE_,RTT-PXTCLS(JI)))
    ELSE
      ZDELTA=_ZERO_
    ENDIF
    ZES=FOEW(PXTCLS(JI),ZDELTA)
    ZXQCLS(JI)=-PXRHCLS(JI)*ZES &
     & /(RETV*PXRHCLS(JI)*ZES-ZPCLS(JI)*(RETV+_ONE_))
!   Compute moisture convergence not reduced :
    ZUASM(JI)=-ZXQCLS(JI)*PXUCLS(JI)*PGM(JI)
    ZVASM(JI)=-ZXQCLS(JI)*PXVCLS(JI)*PGM(JI)
  ENDDO
  CALL STORE_DATA(TFP_ASMC%ICOD,1,ZUASM)
  CALL STORE_DATA(TFP_ASMC%ICOD,2,ZVASM)
ENDIF


RETURN

!------------------------------------------------------------------
CONTAINS

  SUBROUTINE STORE_DATA(K,KPOS,PDATA)

    INTEGER_M, INTENT(IN) :: K             ! Field code/index
    INTEGER_M, INTENT(IN) :: KPOS          ! Relative adress of input data
    REAL_B,    INTENT(IN) :: PDATA(KPROMA) ! input data

    INTEGER_M :: ILOC ! Absolute adress of data in output array

    IF (QFPTYPE%LL(K)) THEN
      SELECT CASE (QFPTYPE%ISF(K))
        CASE (0)
!         Not fitted data 
          ILOC=QFPTYPE%IGPX(K)
          SELECT CASE (ABS(TFP_DYNDS(K)%IORDR))
            CASE (0)
              DO JI=KST,KND
                PAUX(JI,ILOC) = PDATA(JI)
              ENDDO
            CASE (1)
              DO JI=KST,KND
                PAUX(JI,ILOC) = PDATA(JI)*Z1SGM(JI)
              ENDDO
            CASE (2)
              DO JI=KST,KND
                PAUX(JI,ILOC) = PDATA(JI)*(Z1SGM(JI)**2)
              ENDDO
          END SELECT
        CASE (1:)
!         Fitted data 
          IF (KPOS > 0 .AND. KPOS <= QFPTYPE%ISKP(K)) THEN
            ILOC=QFPTYPE%IGT1(K,KPOS)
          ELSE
            CALL ABOR1('PHYMFPOS.STORE_DATA : INTERNAL ERROR KPOS')
          ENDIF
          SELECT CASE (ABS(TFP_DYNDS(K)%IORDR))
            CASE (0)
              DO JI=KST,KND
                PGPP(JI,ILOC) = PDATA(JI)
              ENDDO
            CASE (1)
              DO JI=KST,KND
                PGPP(JI,ILOC) = PDATA(JI)*Z1SGM(JI)
              ENDDO
            CASE (2)
              DO JI=KST,KND
                PGPP(JI,ILOC) = PDATA(JI)*(Z1SGM(JI)**2)
              ENDDO
          END SELECT
      END SELECT 
    ENDIF 

  END SUBROUTINE STORE_DATA

END SUBROUTINE PHYMFPOS
