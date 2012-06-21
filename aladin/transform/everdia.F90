SUBROUTINE EVERDIA(KPROMA,KSTART,KPROF,&
 & PUT0,PVT0,PDIVT0,PVVEL,PGPHL,PGPHM,&
 & PLNPR,PALPH,PRT0,PKAP,&
 & PVERD)  

!**** *EVERDIA* - vertical divergence diagnostics in hydrostatic dynamics

!     Purpose.
!     --------
!           To diagnose vertical divergency in a hydrostatic version of
!           dynamics.

!**   Interface.
!     ----------
!        *CALL* *EVERDIA(

!        Explicit arguments :
!        --------------------

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Radmila Bubnova *GMAP/COMPAS - stage MRE*

!     Modifications.
!     --------------
!        Original : 94-01-28
!        Modified:  97-06-24 J.Boutahar (FULL-POS NH)
!        Modified:  98-12-04 L. Gerard: unused args for GPHLUV
!             requires to check LVSLWBC
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R.Zaaboul     12-Dec-2003 CY28 phasing to call GPHLUV
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG
USE YOMCT0   , ONLY : LVSLWBC

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KPROMA! UNDETERMINED INTENT 
INTEGER(KIND=JPIM)               :: KSTART ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KPROF ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PUT0(KPROMA,NFLEVG) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PVT0(KPROMA,NFLEVG) ! UNDETERMINED INTENT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPHL(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPHM(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)                  :: PLNPR(KPROMA,NFLEVG) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PALPH(KPROMA,NFLEVG) ! UNDETERMINED INTENT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVERD(KPROMA,NFLEVG) 
CHARACTER(LEN=6) :: CLLOCK

!     ------------------------------------------------------------------

!*       0.    ARGUMENTS.
!              ----------
REAL(KIND=JPRB) :: ZD3X0 (KPROMA,NFLEVG)

REAL(KIND=JPRB) :: ZOMG  (KPROMA,NFLEVG)

REAL(KIND=JPRB) :: ZLHU  (KPROMA,0:NFLEVG), ZLHV(KPROMA,0:NFLEVG)
REAL(KIND=JPRB) :: ZWWW  (KPROMA,NFLEVG)

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZDUM1(KPROMA)
REAL(KIND=JPRB) :: ZDUM2(KPROMA,NFLEVG)

REAL(KIND=JPRB) :: ZCVCP, ZDELF0
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "gphluv.intfb.h"
#include "gphlwi.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EVERDIA',0,ZHOOK_HANDLE)
CLLOCK='GPHLWI'
CALL GPHLWI(KPROMA,KSTART,KPROF,PLNPR,PALPH,ZWWW,CLLOCK)

! Use of GPHLUV with limited to 8 first args:
IF (LVSLWBC) CALL ABOR1('EVERDIA - LVSLWBC=.TRUE. NOT SUPPORTED')
ZDUM1=0.0_JPRB
ZDUM2=0.0_JPRB
CLLOCK='GPHLUV'
CALL GPHLUV(KPROMA,KSTART,KPROF,PUT0,PVT0,&
 & ZLHU,ZLHV,ZWWW,&
 & ZDUM1,ZDUM1,ZDUM1,ZDUM1,ZDUM1,ZDUM2,&
 & ZDUM2,ZDUM2,ZDUM2,ZDUM2,ZDUM2,ZDUM2,CLLOCK)  

!*       1.    X - Term
!              -----------------------------

!*       1.2 Prepare 3 Dimensional Divergence

DO JLEV = 1, NFLEVG
  DO JROF = KSTART, KPROF

    ZDELF0 = PLNPR(JROF,JLEV)*PRT0(JROF,JLEV)

!* term X

    ZD3X0(JROF,JLEV)=((ZLHU(JROF,JLEV)-PUT0(JROF,JLEV))&
     & *PGPHL(JROF,JLEV)&
     & +(ZLHV(JROF,JLEV)-PVT0(JROF,JLEV))*PGPHM(JROF,JLEV)&
     & +(PUT0(JROF,JLEV)-ZLHU(JROF,JLEV-1))*PGPHL(JROF,JLEV-1)&
     & +(PVT0(JROF,JLEV)-ZLHV(JROF,JLEV-1))*PGPHM(JROF,JLEV-1))&
     & /ZDELF0  

  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       2.    OMEGA TERM
!              ----------

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZCVCP = 1.0_JPRB-PKAP(JROF,JLEV)
    ZOMG(JROF,JLEV)=(1.0_JPRB-PKAP(JROF,JLEV))*PVVEL(JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       3.    FINAL CALCULATION.
!              ------------------

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PVERD(JROF,JLEV)=-PDIVT0(JROF,JLEV)-ZD3X0(JROF,JLEV)-ZOMG  (JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EVERDIA',1,ZHOOK_HANDLE)
END SUBROUTINE EVERDIA
