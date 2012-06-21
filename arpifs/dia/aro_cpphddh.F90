SUBROUTINE ARO_CPPHDDH( &
 & KPROMA,KSTART,KPROF,KFLEV,LDDYN,&
 & PNORDL,PNORDM,&
 & PLON,&
 & PFRTH, PFRSO, & 
 & PDHCV,PDHCS,&
 & CDLOCK)
!----------------------------------------------------------------------------
!     Purpose.
!     --------
!        Saving physical fluxes from AROME physics in DDH arrays
!

!     ARGUMENTS D ENTREE (INPUT)
!     --------------------------

! - DIMENSIONS
!     KPROMA : horizontal dimension
!     KSTART : first index in horizontal direction
!     KPROF  : last index in horizontal direction
!     KFLEV  : vertical dimension
!     LDDYN  : activation des DDH pour la dynamique.
!     PNORDL : rotation of koordinates in S-N and W-E directions
!     PNORDM : rotation of koordinates in S-N and W-E directions
!     PLON   : longitude
!     PDHCV  : fluxes or tendencies for DDH
!     PDHCS  : surface variables and fluxes (NOT IN USE, YET)
!     CDLOCK : input test: contains the name of the current subroutine
 
!     ORIGINAL
!     --------
!     2006-03-01, Tomislav Kovacic
!     2007-03-16  Tomislav Kovacic APFT given fourth dimension

!     MODIFICATIONS
!     -------------

!-------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLDDH  , ONLY : LSDDH, LONLYVAR, LHDHKS
USE YOMMDDH  , ONLY : NDHCVSU  ,NDHVV    ,NDHFVD,NDHCSSU
USE YOMPHFT,  ONLY  : APFT, NDDHFT, NUUTURFT, NVVTURFT,  MJJ1 
USE YOMOML   , ONLY : OML_MY_THREAD

IMPLICIT NONE

! * INPUT
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
LOGICAL           ,INTENT(IN)    :: LDDYN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNORDL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNORDM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFRSO(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFRTH(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDHCV(KPROMA,0:KFLEV,NDHCVSU) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDHCS(KPROMA,NDHCSSU) 
CHARACTER(LEN=11) ,INTENT(IN)    :: CDLOCK 

REAL(KIND=JPRB) :: ZSTTUG(KPROMA,0:KFLEV), ZSTTVG(KPROMA,0:KFLEV)

INTEGER(KIND=JPIM) :: IDHCV, JLEV, JROF
INTEGER(KIND=JPIM) :: JPHFT
INTEGER(KIND=JPIM) :: ITHREAD

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
 INTEGER (KIND=JPIM) :: IPOS
!#include "posinsub.intfb.h"


!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('ARO_CPPHDDH',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'ARO_CPPHDDH') CALL ABOR1('ARO_CPPHDDH: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------
IPOS=1
!CALL POSINSUB('ARO_CPPHDDH',IPOS)

IDHCV=0
ITHREAD=OML_MY_THREAD()

IF (LSDDH.AND..NOT.LONLYVAR) THEN

!    Rotation of coordinat axes: turbulent fluxes in S-N and W-E directions
IF(MJJ1(1)>0.AND.MJJ1(2)>0) THEN
  DO JLEV = 0, KFLEV
    DO JROF=KSTART,KPROF
      ZSTTUG(JROF,JLEV) = PNORDM(JROF)*APFT(JROF,JLEV,NUUTURFT,ITHREAD)+&
       & PNORDL(JROF)*APFT(JROF,JLEV,NVVTURFT,ITHREAD)
      APFT(JROF,JLEV,MJJ1(1),ITHREAD)= ZSTTUG(JROF,JLEV)
      ZSTTVG(JROF,JLEV) = PNORDL(JROF)*APFT(JROF,JLEV,NVVTURFT,ITHREAD)+&
       & PNORDM(JROF)*APFT(JROF,JLEV,NUUTURFT,ITHREAD)
      APFT(JROF,JLEV,MJJ1(2),ITHREAD)= ZSTTVG(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! Puting fluxes and tendencies in PDHCV for DDH compotaions
IF ( LHDHKS) THEN
  IF(LDDYN) THEN  
    IDHCV=NDHVV+NDHFVD
  ELSE
    IDHCV=0
  ENDIF
  DO JPHFT= 1, NDDHFT
    DO JLEV = 0, KFLEV
      DO JROF=KSTART,KPROF
        PDHCV(JROF,JLEV,JPHFT+IDHCV) = APFT(JROF,JLEV,JPHFT,ITHREAD)
      ENDDO
    ENDDO 
  ENDDO
ENDIF

!CALL POSINSUB('ARO_CPPHDDH',IPOS)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ARO_CPPHDDH',1,ZHOOK_HANDLE)
END SUBROUTINE ARO_CPPHDDH
