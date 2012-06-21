SUBROUTINE GPGEOTOP(KST,KEND,POROG,PT,PQ,PL,PI,PSP,PGEOTOP)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NPROMA   ,NFLEVG
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB

#ifdef DOC

!**** *GPGEOTOP* - Compute model geopotential on top of the atmosphere

!     Purpose.
!     --------
!        To compute the model geopotential on top of the atmosphere

!**   Interface.
!     ----------
!        *CALL* *GPGEOTOP(KINDPP)

!        Explicit arguments :
!        --------------------
!          KST     : start index of computation in row
!          KEND    : end index of computation in row
!          POROG   : surface geopotential
!          PT      : temperature
!          PQ      : humidity
!          PL      : liquid water
!          PI      : ice
!          PSP     : surface pressure
!          PGEOTOP : geopotential on top of the atmosphere

!        Implicit arguments :  See modules above
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      None.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------
!        Original : 99-04-07
!        R. El Khatib : 01-08-07 Pruning options
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGEOTOP(NPROMA) 
!     ZR     : R
!     ZLNPR  : Ln of ratio of pressure
!     ZALPH  : hydrostatics
!     ZPRESH : pressure, half levels
!     ZGEOPH : geopotential, half levels

REAL(KIND=JPRB) :: ZR(NPROMA,NFLEVG), ZLNPR(NPROMA,NFLEVG), ZALPH(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZGEOPH(NPROMA,0:NFLEVG), ZPRESH(NPROMA,0:NFLEVG)

!     Working arrays :

REAL(KIND=JPRB) :: ZDELP (NPROMA,NFLEVG), ZRDELP(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZRPRE (NPROMA,NFLEVG), ZRPP  (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZRTGR (NPROMA,NFLEVG), ZKAP  (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZCP   (NPROMA,NFLEVG), ZGEOPF(NPROMA,NFLEVG)

INTEGER(KIND=JPIM) :: JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gpgeo.intfb.h"
#include "gppreh.intfb.h"
#include "gprcp.intfb.h"
#include "gpxyb.intfb.h"

!     ------------------------------------------------------------------

!*       1.    COMPUTE R
!              ---------

IF (LHOOK) CALL DR_HOOK('GPGEOTOP',0,ZHOOK_HANDLE)
CALL GPRCP(NPROMA,KST,KEND,NFLEVG,PQ,PI,PL,ZCP,ZR,ZKAP)

!*       2.    PRESSURES AND ARRAYS RELATED TO HYBRID COORDINATE
!              -------------------------------------------------

DO JROF = KST, KEND
  ZPRESH(JROF,NFLEVG) = EXP(PSP(JROF))
ENDDO
CALL GPPREH(NPROMA,KST,KEND,NFLEVG,VAH,VBH,ZPRESH)
CALL GPXYB(NPROMA,KST,KEND,NFLEVG,VDELB,VC,ZPRESH,ZDELP,ZRDELP,&
 & ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP)  

!*       3.    GEOPOTENTIALS
!              -------------

DO JROF = KST, KEND
  ZGEOPH(JROF,NFLEVG)=POROG(JROF)
ENDDO
CALL GPGEO(NPROMA,KST,KEND,NFLEVG,ZGEOPH,ZGEOPF,PT,ZR,ZLNPR,ZALPH)
DO JROF = KST, KEND
  PGEOTOP(JROF)=ZGEOPH(JROF,0)
ENDDO

IF (LHOOK) CALL DR_HOOK('GPGEOTOP',1,ZHOOK_HANDLE)
END SUBROUTINE GPGEOTOP
