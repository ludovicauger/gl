SUBROUTINE PHYMFPOS(KPROMA,KST,KND,POROG,PGM,PUT0,PVT0,PTT0,LDQ,PQT0,LDL,PLT0, &
 & LDI,PIT0,LDR,PRRT0,LDS,PSNT0,LDG,PGRT0,&
 & PSPT0,PTS0,PSD0,PSW0,PSF0,PHV0,PSR0,PCLSM,PCZ0H,PCVEG,PCIVE,PCARG,PCD2,&
 & PCSAB,PXTCLS,PXRHCLS,PXUCLS,PXVCLS,&
 & PAUX,KFLDAUX,PGPP,KFLDSPP)  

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
!        PIT0      : upper air ice time t
!        PRRT0     : upper air rain time t
!        PSNT0     : upper air snow time t
!        PGRT0     : upper air graupel time t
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
!    R. El Khatib : 03-08-12 gfl
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG
USE YOMGEM   , ONLY : VAH      ,VBH
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,RCS      , &
 & RLVTT    ,RLSTT    ,RTT      ,RALPW    ,RBETW    ,RGAMW    , &
 & RALPS    ,RBETS    ,RGAMS    ,RALPD    ,RBETD    ,RGAMD      
USE YOMPHY   , ONLY : LNEIGE
USE YOMFPC   , ONLY : NFPCAPE  ,CFPFMT, LMOCONVAR
USE YOMVPOS  , ONLY : QFPTYPE
USE YOMAFN   , ONLY : TFP_UCLS ,TFP_VCLS ,TFP_TCLS ,TFP_QCLS ,TFP_RCLS ,&
 & TFP_FCLS ,TFP_CAPE ,TFP_CIEN ,TFP_UGST ,TFP_VGST ,TFP_FGST ,&
 & TFP_SMC  ,TFP_ASMC ,TFP_DYNDS  

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDAUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDSPP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KND 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(KPROMA,NFLEVG) 
LOGICAL           ,INTENT(IN)    :: LDQ 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQT0(KPROMA,NFLEVG) 
LOGICAL           ,INTENT(IN)    :: LDL 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLT0(KPROMA,NFLEVG) 
LOGICAL           ,INTENT(IN)    :: LDI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIT0(KPROMA,NFLEVG) 
LOGICAL           ,INTENT(IN)    :: LDR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRRT0(KPROMA,NFLEVG) 
LOGICAL           ,INTENT(IN)    :: LDS 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSNT0(KPROMA,NFLEVG) 
LOGICAL           ,INTENT(IN)    :: LDG 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGRT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTS0(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD0(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSW0(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSF0(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHV0(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSR0(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLSM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCZ0H(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCVEG(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCIVE(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCARG(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCD2(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSAB(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXTCLS(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXRHCLS(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXUCLS(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXVCLS(KPROMA) 
REAL(KIND=JPRB)                  :: PAUX(KPROMA,KFLDAUX) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGPP(KPROMA,KFLDSPP) ! Argument NOT used
!     ==== WORKING ARRAYS ===

!     ZPRESH, ZPRESF : HALF LEVEL, FULL LEVEL PRESSURES

REAL(KIND=JPRB) :: ZPRESH(KPROMA,0:NFLEVG),  ZPRESF(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZUT0(KPROMA,NFLEVG), ZVT0(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTT0(KPROMA,NFLEVG), ZQT0(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLT0(KPROMA,NFLEVG), ZIT0(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZRRT0(KPROMA,NFLEVG), ZSNT0(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZGRT0(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZXQCLS(KPROMA) ! (analysed) specific moisture at PBL height
REAL(KIND=JPRB) :: Z1SGM(KPROMA)  ! Reverse map factor

!     ==== LOCAL POST-PROCESSED FIELDS  ===

REAL(KIND=JPRB) :: ZUCLS(KPROMA) ,ZVCLS(KPROMA) ,ZFCLS(KPROMA) ,ZTCLS(KPROMA)
REAL(KIND=JPRB) :: ZUGST(KPROMA) ,ZVGST(KPROMA) ,ZFGST(KPROMA) ,ZUSMC(KPROMA)
REAL(KIND=JPRB) :: ZQCLS(KPROMA) ,ZRHCLS(KPROMA),ZPCLS(KPROMA) ,ZVSMC(KPROMA)
REAL(KIND=JPRB) :: ZCAPE(KPROMA) ,ZCIN(KPROMA)  ,ZUASM(KPROMA) ,ZVASM(KPROMA)

!     ==== OTHER VARIABLES  ===

REAL(KIND=JPRB) :: ZDELTA, ZES

INTEGER(KIND=JPIM) :: JLEV, ICAPE, JI

LOGICAL :: LLPBL  ! Computation of PBL fields
LOGICAL :: LLICV  ! to activate the computation of CAPE & CIEN
LOGICAL :: LLSMC  ! to activate the computation of Surface MOCON
LOGICAL :: LLASMC ! to activate the computation of analysed surface MOCON
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "fpachmt.intfb.h"
#include "fpcica.intfb.h"
#include "gppre.intfb.h"

#include "fcttrm.h"

!     ------------------------------------------------------------------

!*       1.    INITIALIZATIONS.
!              ---------------

IF (LHOOK) CALL DR_HOOK('PHYMFPOS',0,ZHOOK_HANDLE)
LLSMC =QFPTYPE%LL(TFP_SMC%ICOD)
LLASMC=QFPTYPE%LL(TFP_ASMC%ICOD)
LLICV = (CFPFMT == 'MODEL') .AND. &
 & (QFPTYPE%LL(TFP_CAPE%ICOD) .OR. QFPTYPE%LL(TFP_CIEN%ICOD))  
LLPBL = LLSMC .OR. LLASMC .OR. (LLICV .AND. NFPCAPE >= 3) .OR.         &
 & ((CFPFMT == 'MODEL') .AND.                                     &
 & QFPTYPE%LL(TFP_UCLS%ICOD) .OR. QFPTYPE%LL(TFP_VCLS%ICOD) .OR. &
 & QFPTYPE%LL(TFP_TCLS%ICOD) .OR. QFPTYPE%LL(TFP_QCLS%ICOD) .OR. &
 & QFPTYPE%LL(TFP_RCLS%ICOD) .OR. QFPTYPE%LL(TFP_FCLS%ICOD) .OR. &
 & QFPTYPE%LL(TFP_UGST%ICOD) .OR. QFPTYPE%LL(TFP_VGST%ICOD) .OR. &
 & QFPTYPE%LL(TFP_FGST%ICOD))  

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
    IF (LDQ) THEN
      DO JI=KST,KND
        ZQT0(JI,JLEV) = PQT0(JI,JLEV)
      ENDDO
    ELSE
      ZQT0(KST:KND,JLEV) = 0.0_JPRB
    ENDIF
    IF (LDL) THEN
      DO JI=KST,KND
        ZLT0(JI,JLEV) = PLT0(JI,JLEV)
      ENDDO
    ELSE
      ZLT0(KST:KND,JLEV) = 0.0_JPRB
    ENDIF
    IF (LDI) THEN
      DO JI=KST,KND
        ZIT0(JI,JLEV) = PIT0(JI,JLEV)
      ENDDO
    ELSE
      ZIT0(KST:KND,JLEV) = 0.0_JPRB
    ENDIF
    IF (LDR) THEN
      DO JI=KST,KND
        ZRRT0(JI,JLEV) = PRRT0(JI,JLEV)
      ENDDO
    ELSE
      ZRRT0(KST:KND,JLEV) = 0.0_JPRB
    ENDIF
    IF (LDS) THEN
      DO JI=KST,KND
        ZSNT0(JI,JLEV) = PSNT0(JI,JLEV)
      ENDDO
    ELSE
      ZSNT0(KST:KND,JLEV) = 0.0_JPRB
    ENDIF
    IF (LDG) THEN
      DO JI=KST,KND
        ZGRT0(JI,JLEV) = PGRT0(JI,JLEV)
      ENDDO
    ELSE
      ZGRT0(KST:KND,JLEV) = 0.0_JPRB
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
  Z1SGM(JI)=1.0_JPRB/PGM(JI)
ENDDO

!     ------------------------------------------------------------------

!*       2.    POST-PROCESSING.
!              ---------------

!*      2.1   PBL fields

IF (LLPBL) THEN
  CALL FPACHMT(KPROMA,KST,KND,NFLEVG,POROG,ZTT0,ZQT0,ZIT0,ZLT0,ZRRT0,     &
   & ZSNT0,ZGRT0,ZUT0,ZVT0,ZPRESH(1,NFLEVG),PCLSM,PTS0,PSR0,PCZ0H,PCVEG,  &
   & PCARG,PCD2,PCIVE,PCSAB,PSD0,PSW0,PSF0,PHV0,ZQCLS,ZRHCLS,ZTCLS,ZUCLS, &
   & ZVCLS,ZFCLS,ZUGST,ZVGST,ZFGST,ZPCLS,'FPACHMT')  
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
     & ZQT0,ZCAPE,ZCIN)  
  ELSE
    ICAPE=NFPCAPE
    CALL FPCICA(KST,KND,KPROMA,NFLEVG,ICAPE,ZTCLS,ZPCLS,ZRHCLS,ZTT0,ZPRESF,&
     & ZQT0,ZCAPE,ZCIN)  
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
 IF (LMOCONVAR) THEN
!specific mocon computation for variational diagnostic purposes
    DO JI=KST,KND
      ZUASM(JI)=-PQT0(JI,NFLEVG-1)*PUT0(JI,NFLEVG)*PGM(JI)
      ZVASM(JI)=-PQT0(JI,NFLEVG-1)*PVT0(JI,NFLEVG)*PGM(JI)
    ENDDO
  ELSE
  DO JI=KST,KND
!   Compute specific moisture at PBL height 
    IF(LNEIGE) THEN
      ZDELTA=MAX(0.0_JPRB,SIGN(1.0_JPRB,RTT-PXTCLS(JI)))
    ELSE
      ZDELTA=0.0_JPRB
    ENDIF
    ZES=FOEW(MAX(PXTCLS(JI),1.0_JPRB),ZDELTA)
    ZXQCLS(JI)=-PXRHCLS(JI)*ZES &
     & /(RETV*PXRHCLS(JI)*ZES-ZPCLS(JI)*(RETV+1.0_JPRB))  
!   Compute moisture convergence not reduced :
    ZUASM(JI)=-ZXQCLS(JI)*PXUCLS(JI)*PGM(JI)
    ZVASM(JI)=-ZXQCLS(JI)*PXVCLS(JI)*PGM(JI)
  ENDDO
  ENDIF
  CALL STORE_DATA(TFP_ASMC%ICOD,1,ZUASM)
  CALL STORE_DATA(TFP_ASMC%ICOD,2,ZVASM)
ENDIF

IF (LHOOK) CALL DR_HOOK('PHYMFPOS',1,ZHOOK_HANDLE)

!------------------------------------------------------------------
CONTAINS

SUBROUTINE STORE_DATA(K,KPOS,PDATA)

INTEGER(KIND=JPIM), INTENT(IN) :: K             ! Field code/index
INTEGER(KIND=JPIM), INTENT(IN) :: KPOS          ! Relative adress of input data
REAL(KIND=JPRB),    INTENT(IN) :: PDATA(KPROMA) ! input data

INTEGER(KIND=JPIM) :: ILOC ! Absolute adress of data in output array
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('PHYMFPOS:STORE_DATA',0,ZHOOK_HANDLE)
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
IF (LHOOK) CALL DR_HOOK('PHYMFPOS:STORE_DATA',1,ZHOOK_HANDLE)

END SUBROUTINE STORE_DATA

END SUBROUTINE PHYMFPOS
