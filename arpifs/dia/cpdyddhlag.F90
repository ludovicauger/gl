#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPDYDDHLAG( &
 ! --- INPUT ----------------------------------------------------------
 & KST,KEND,KSTGLO,&
 ! --- INOUT ----------------------------------------------------------
 & PGMVTNDSL,PGFLTNDSL)

!**** *LARCINB    -  semi-LAgrangian scheme:(Interpolation)

!     Purpose.
!     --------
!       Does the interpolations necessary in the semi-Lagrangian scheme.

!**   Interface.
!     ----------
!        *CALL* *LARCINB(......)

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

!        Called by CALL_SL.

!     Reference.
!     ----------

!     Author.
!     -------
!      F. VOITUS,

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT
USE YOMCT0   , ONLY : LNHDYN
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NFTHER
USE YOM_YGFL , ONLY : YGFL     ,YGFLC
USE YOMLDDH  , ONLY : LFLEXDIA
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMMDDH  , ONLY : MSLDDH_U,MSLDDH_V,MSLDDH_T,MSLDDH_VD,MSLDDH_PD,MSLDDH_NHX,&
 & NDDHI   ,HDSF
USE DDH_MIX , ONLY : ADD_FIELD_3D ,NTOTFIELD ,RDDH_FIELD ,&
 & RDDHSURF_FIELD ,NTOTSURF ,NTOTFSL, RDDH_DESCR

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVTNDSL(NPROMA,NFLEVG,2+NFTHER)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLTNDSL(NPROMA,NFLEVG,YGFL%NUMFLDS)

!     ------------------------------------------------------------------
LOGICAL :: LLDYN, LLPHY

INTEGER(KIND=JPIM) :: IPLST, IPLEND, IFLD, JROF
INTEGER(KIND=JPIM) :: IDDHI(NPROMA)
REAL(KIND=JPRB) :: ZDHSF(NPROMA)
REAL(KIND=JPRB) :: ZTMPAF(NPROMA,NFLEVG),ZTMPFF(NPROMA,NFLEVG+1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "cpcuddh.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPDYDDHLAG',0,ZHOOK_HANDLE)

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
IF (LHOOK) CALL DR_HOOK('CPDYDDHLAG',1,ZHOOK_HANDLE)
END SUBROUTINE CPDYDDHLAG

