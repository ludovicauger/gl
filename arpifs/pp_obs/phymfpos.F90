SUBROUTINE PHYMFPOS(KPROMA,KST,KND,POROG,PGM,PUT0,PVT0,PTT0,PQT0,PLT0,PIT0,&
 &PSPT0,PTS0,PSD0,PSW0,PSF0,PHV0,PSR0,PCLSM,PCZ0H,PCVEG,PCIVE,PCARG,PCD2,&
 &PCSAB,PXTCLS,PXQCLS,&
 &PAUX,KFLDAUX)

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
!        POROG     : Orography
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
!        PXQCLS    : Qcls from model
!        KFLDAUX   : number of fields in output array
!            OUTPUT (post-processed fields) :
!        PAUX     : fields to remain gridpoint

!     EXTERNALS.
!     ---------

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     -------------
!        ORIGINAL : 2000-10-06
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,LGPQ     ,LGPL     ,LGPI     ,LSPQ     ,&
           &LSPL     ,LSPI
USE YOMGEM   , ONLY : VAH      ,VBH
USE YOMDYN   , ONLY : NLOSP
USE YOMFPC   , ONLY : NFPCAPE
USE YOMVPOS  , ONLY : QFPTYPE
USE YOMAFN   , ONLY : TFP_UCLS ,TFP_VCLS ,TFP_TCLS ,TFP_QCLS ,TFP_RCLS ,&
           &TFP_FCLS ,TFP_CAPE ,TFP_CIEN

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KPROMA, KST, KND, KFLDAUX
REAL_B, INTENT(IN) :: PUT0(KPROMA,NFLEVG), PVT0(KPROMA,NFLEVG)
REAL_B, INTENT(IN) :: PTT0(KPROMA,NFLEVG), PQT0(KPROMA,NFLEVG)
REAL_B, INTENT(IN) :: PLT0(KPROMA,NFLEVG), PIT0(KPROMA,NFLEVG)
REAL_B, INTENT(IN) :: PSPT0(KPROMA), POROG(KPROMA), PGM(KPROMA)
REAL_B, INTENT(IN) :: PTS0 (KPROMA), PSD0 (KPROMA), PSW0 (KPROMA)
REAL_B, INTENT(IN) :: PSF0 (KPROMA), PHV0 (KPROMA), PSR0 (KPROMA)
REAL_B, INTENT(IN) :: PCLSM(KPROMA), PCZ0H(KPROMA), PCIVE(KPROMA)
REAL_B, INTENT(IN) :: PCARG(KPROMA), PCD2 (KPROMA), PCSAB(KPROMA)
REAL_B, INTENT(IN) :: PCVEG(KPROMA), PXTCLS(KPROMA),PXQCLS(KPROMA)
REAL_B :: PAUX(KPROMA,KFLDAUX)


!     ==== WORKING ARRAYS ===

!     ZPRESH, ZPRESF : HALF LEVEL, FULL LEVEL PRESSURES

REAL_B :: ZPRESH(KPROMA,0:NFLEVG),  ZPRESF(KPROMA,NFLEVG)
REAL_B :: ZUT0(KPROMA,NFLEVG), ZVT0(KPROMA,NFLEVG)
REAL_B :: ZTT0(KPROMA,NFLEVG), ZQT0(KPROMA,NFLEVG)
REAL_B :: ZLT0(KPROMA,NFLEVG), ZIT0(KPROMA,NFLEVG)

!     ==== LOCAL POST-PROCESSED FIELDS  ===

REAL_B :: ZUCLS(KPROMA) ,ZVCLS(KPROMA) ,ZFCLS(KPROMA) ,ZTCLS(KPROMA)
REAL_B :: ZQCLS(KPROMA) ,ZRHCLS(KPROMA)
REAL_B :: ZCAPE(KPROMA) ,ZCIN(KPROMA)

!     ==== OTHER VARIABLES  ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, ILOC, JLEV

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLPBL    ! Computation of PBL fields
LOGICAL :: LLICV ! to activate the computation of CAPE & CIEN

!     LOCAL REAL SCALARS

!     ------------------------------------------------------------------

!*       1.    INITIALIZATIONS.
!              ---------------

LLICV = QFPTYPE%LL(TFP_CAPE%ICOD) .OR. QFPTYPE%LL(TFP_CIEN%ICOD)

LLPBL = QFPTYPE%LL(TFP_UCLS%ICOD) .OR. QFPTYPE%LL(TFP_VCLS%ICOD) .OR. &
 & QFPTYPE%LL(TFP_TCLS%ICOD) .OR. QFPTYPE%LL(TFP_QCLS%ICOD) .OR. &
 & QFPTYPE%LL(TFP_RCLS%ICOD) .OR. QFPTYPE%LL(TFP_FCLS%ICOD)&
 & .OR. (LLICV .AND. NFPCAPE==3)

DO JLEV = 1 , NFLEVG
  ZUT0(KST:KND,JLEV) = PUT0(KST:KND,JLEV) * PGM(KST:KND)
  ZVT0(KST:KND,JLEV) = PVT0(KST:KND,JLEV) * PGM(KST:KND)
  ZTT0(KST:KND,JLEV) = PTT0(KST:KND,JLEV)
  IF (LGPQ.OR.LSPQ) THEN
    ZQT0(KST:KND,JLEV) = PQT0(KST:KND,JLEV)
  ELSE
    ZQT0(KST:KND,JLEV) = _ZERO_
  ENDIF
  IF (LGPL.OR.LSPL) THEN
    ZLT0(KST:KND,JLEV) = PLT0(KST:KND,JLEV)
  ELSE
    ZLT0(KST:KND,JLEV) = _ZERO_
  ENDIF
  IF (LGPI.OR.LSPI) THEN
    ZIT0(KST:KND,JLEV) = PIT0(KST:KND,JLEV)
  ELSE
    ZIT0(KST:KND,JLEV) = _ZERO_
  ENDIF
ENDDO

IF (NLOSP == 0) THEN
  ZPRESH(KST:KND,NFLEVG) = EXP(PSPT0(KST:KND))
ELSE
  ZPRESH(KST:KND,NFLEVG) = PSPT0(KST:KND)
ENDIF
CALL GPPRE(KPROMA,KST,KND,NFLEVG,VAH,VBH,ZPRESH,ZPRESF)

ZUCLS(:)  =_ZERO_
ZVCLS(:)  =_ZERO_
ZFCLS(:)  =_ZERO_
ZTCLS(:)  =_ZERO_
ZQCLS(:)  =_ZERO_
ZRHCLS(:) =_ZERO_
ZCAPE(:)  =_ZERO_
ZCIN(:)   =_ZERO_

!     ------------------------------------------------------------------

!*       2.    POST-PROCESSING.
!              ---------------


!*      2.2.6   PBL FIELDS

IF (LLPBL) THEN
  CALL FPACHMT(KPROMA,KST,KND,NFLEVG,POROG,ZTT0,ZQT0,ZIT0,ZLT0,ZUT0,&
   &ZVT0,ZPRESH(1,NFLEVG),PCLSM,PTS0,PSR0,PCZ0H,PCVEG,PCARG,PCD2,PCIVE,PCSAB,&
   &PSD0,PSW0,PSF0,PHV0,ZQCLS,ZRHCLS,ZTCLS,ZUCLS,ZVCLS,ZFCLS,'FPACHMT')
ENDIF

IF (LLICV) THEN
  CALL FPCAPE(KST,KND,KPROMA,NFLEVG,ZTT0,ZPRESF,ZQT0,ZCAPE,ZCIN,NFPCAPE)
ENDIF

!     ------------------------------------------------------------------

!*       3.     STORE POST-PROCESSED FIELDS.
!               ----------------------------

I=TFP_UCLS%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 0) THEN
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZUCLS(KST:KND)/PGM(KST:KND)
  ELSE
    CALL ABOR1('PHYMFPOS : INTERNAL ERROR ON QFPTYPE%IFIT')
  ENDIF
ENDIF

I=TFP_VCLS%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 0) THEN
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZVCLS(KST:KND)/PGM(KST:KND)
  ELSE
    CALL ABOR1('PHYMFPOS : INTERNAL ERROR ON QFPTYPE%IFIT')
  ENDIF
ENDIF

I=TFP_FCLS%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 0) THEN
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZFCLS(KST:KND)
  ELSE
    CALL ABOR1('PHYMFPOS : INTERNAL ERROR ON QFPTYPE%IFIT')
  ENDIF
ENDIF

I=TFP_TCLS%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 0) THEN
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZTCLS(KST:KND)
  ELSE
    CALL ABOR1('PHYMFPOS : INTERNAL ERROR ON QFPTYPE%IFIT')
  ENDIF
ENDIF

I=TFP_QCLS%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 0) THEN
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZQCLS(KST:KND)
  ELSE
    CALL ABOR1('PHYMFPOS : INTERNAL ERROR ON QFPTYPE%IFIT')
  ENDIF
ENDIF

I=TFP_RCLS%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 0) THEN
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZRHCLS(KST:KND)
  ELSE
    CALL ABOR1('PHYMFPOS : INTERNAL ERROR ON QFPTYPE%IFIT')
  ENDIF
ENDIF

I=TFP_CAPE%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 0) THEN
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZCAPE(KST:KND)
  ELSE
    CALL ABOR1('PHYMFPOS : INTERNAL ERROR ON QFPTYPE%IFIT')
  ENDIF
ENDIF

I=TFP_CIEN%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 0) THEN
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZCIN(KST:KND)
  ELSE
    CALL ABOR1('PHYMFPOS : INTERNAL ERROR ON QFPTYPE%IFIT')
  ENDIF
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE PHYMFPOS
