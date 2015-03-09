#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPDYDDHLAG( &
 ! --- INPUT ----------------------------------------------------------
 & KST,KEND,KSTGLO,&
 ! --- INOUT ----------------------------------------------------------
 & PGMVTNDSL,PGFLTNDSL)

!**** *CPDYDDHLAG    -  DDH calculations for some adiabatic terms: lagged part.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *CPDYDDHLAG(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KST         - first element where computations are performed.
!          KEND        - depth of work.
!          KSTGLO      - 

!        INOUT:
!          PGMVTNDSL   - cf. GMVTNDSL_DDH in YOMGPDDH
!          PGFLTNDSL   - cf. GFLTNDSL_DDH in YOMGPDDH

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!      F. VOITUS,
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LNHDYN
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOM_YGFL , ONLY : YGFL
USE YOMLDDH  , ONLY : YRLDDH
USE YOMMDDH  , ONLY : YRMDDH
USE DDH_MIX  , ONLY : ADD_FIELD_3D, NTOTFIELD, RDDH_FIELD, &
 & RDDHSURF_FIELD, NTOTFSL, RDDH_DESCR

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVTNDSL(YRDIM%NPROMA,YRDIMV%NFLEVG,2+YRDIMF%NFTHER)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLTNDSL(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NUMFLDS)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IPLEND, IFLD, JROF
INTEGER(KIND=JPIM) :: IDDHI(YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZDHSF(YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZTMPAF(YRDIM%NPROMA,YRDIMV%NFLEVG),ZTMPFF(YRDIM%NPROMA,YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "cpcuddh.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CPDYDDHLAG',0,ZHOOK_HANDLE)
ASSOCIATE(NUMFLDS=>YGFL%NUMFLDS, &
 & NPROMA=>YRDIM%NPROMA, &
 & NFTHER=>YRDIMF%NFTHER, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & LFLEXDIA=>YRLDDH%LFLEXDIA, &
 & HDSF=>YRMDDH%HDSF, MSLDDH_PD=>YRMDDH%MSLDDH_PD, MSLDDH_T=>YRMDDH%MSLDDH_T, &
 & MSLDDH_U=>YRMDDH%MSLDDH_U, MSLDDH_V=>YRMDDH%MSLDDH_V, &
 & MSLDDH_VD=>YRMDDH%MSLDDH_VD, NDDHI=>YRMDDH%NDDHI)
!     ------------------------------------------------------------------

DO JROF=KST,KEND
  IDDHI(JROF)=NDDHI(JROF+KSTGLO-1)
  ZDHSF(JROF)=HDSF(JROF+KSTGLO-1)
ENDDO

ZTMPAF(:,:)=0.0
ZTMPFF(:,:)=0.0

!     ------------------------------------------------------------------


IF (LFLEXDIA) THEN
  IPLEND=NTOTFIELD-NTOTFSL
  DO IFLD=1,IPLEND
    CALL ADD_FIELD_3D(ZTMPFF,RDDH_DESCR(IFLD)%CNAME,RDDH_DESCR(IFLD)%CFLUX,&
     & RDDH_DESCR(IFLD)%CMOD,.TRUE.,RDDH_DESCR(IFLD)%LKDDH)
  ENDDO
ENDIF

IF (LFLEXDIA) THEN
  ZTMPAF(KST:KEND,1:NFLEVG)=PGMVTNDSL(KST:KEND,1:NFLEVG,MSLDDH_U)
  CALL ADD_FIELD_3D(ZTMPAF,'TSLUADV','T','ARP',.TRUE.,.TRUE.)
  ZTMPAF(KST:KEND,1:NFLEVG)=PGMVTNDSL(KST:KEND,1:NFLEVG,MSLDDH_V)
  CALL ADD_FIELD_3D(ZTMPAF,'TSLVADV','T','ARP',.TRUE.,.TRUE.)
  IF (NFTHER > 0) THEN
    ZTMPAF(KST:KEND,1:NFLEVG)=PGMVTNDSL(KST:KEND,1:NFLEVG,MSLDDH_T)
    CALL ADD_FIELD_3D(ZTMPAF,'TSLTADV','T','ARP',.TRUE.,.TRUE.)
  ENDIF
  IF (LNHDYN) THEN
    ZTMPAF(KST:KEND,1:NFLEVG)=PGMVTNDSL(KST:KEND,1:NFLEVG,MSLDDH_PD)
    CALL ADD_FIELD_3D(ZTMPAF,'TSLPDADV','T','ARP',.TRUE.,.TRUE.)
    ZTMPAF(KST:KEND,1:NFLEVG)=PGMVTNDSL(KST:KEND,1:NFLEVG,MSLDDH_VD)
    CALL ADD_FIELD_3D(ZTMPAF,'TSLVDADV','T','ARP',.TRUE.,.TRUE.)
  ENDIF
ENDIF

IF (LFLEXDIA) THEN
  CALL CPCUDDH(NPROMA,KST,KEND,IDDHI,ZDHSF,RDDH_FIELD,RDDHSURF_FIELD,.TRUE.,.FALSE.,NTOTFIELD)
ENDIF


!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPDYDDHLAG',1,ZHOOK_HANDLE)
END SUBROUTINE CPDYDDHLAG

