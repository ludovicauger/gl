SUBROUTINE GPRT(LDSPRT,KPROMA,KSTART,KEND,KLEV,PRD,PRV,PR,&
 & PT,PTL,PTM,PQL,PQM,PRT,PRTL,PRTM,CDLOCK)  

!*    *GPRT* 

!     Purpose
!     -------  To calculate RT and its derivates 
!     Interface
!     ---------

!     Explicit arguments
!     ------------------
!     Input:
!    -------
!              LDSPRT   : .TRUE. if PTL and PTM already contain
!                         the derivatives of 'TV')
!              KPROMA   : Horizontal dimension
!              KSTART   : Start index
!              KEND     : End index
!              KLEV     : number of levels
!              PRD      : Rd
!              PRV      : Rv
!              PR       : R
!              PT       : T
!              PTL ,PTM : Horizontal derivatives of T
!              PQL, PQM : Horizontal derivatives of q
!     Output:
!    --------
!              PRT       : RT
!              PRTL,PRTM : Horizontal derivatives of RT

!     Author
!     ------
!           J.Boutahar *MAROC-METEO*
!     Modifications
!     -------------
!           Original: 97/06/06
!        C. Fischer 02-06-27 : cdlock
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!----------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!----------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
LOGICAL           ,INTENT(IN)    :: LDSPRT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRD 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRV 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PR(KPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL(KPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTM(KPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQL(KPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQM(KPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRT(KPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRTL(KPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRTM(KPROMA,KLEV) 
CHARACTER(LEN=4)  ,INTENT(IN)    :: CDLOCK 

!----------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JLH
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------

#include "abor1.intfb.h"

!----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GPRT',0,ZHOOK_HANDLE)
!----------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GPRT') CALL ABOR1('GPRT: BAD NUMBER OF ARGUMENTS!')

!---------------------------------------------------------------
!*       1. Compute RT and its derivatives

DO JLEV=1,KLEV
  DO JLH=KSTART,KEND
    PRT(JLH,JLEV)=PR(JLH,JLEV)*PT(JLH,JLEV)
    IF (LDSPRT) THEN
      PRTL(JLH,JLEV)=PRD*PTL(JLH,JLEV)
      PRTM(JLH,JLEV)=PRD*PTM(JLH,JLEV)
    ELSE
      PRTL(JLH,JLEV)=(PRV-PRD)*PT(JLH,JLEV)*PQL(JLH,JLEV)&
       & +PR(JLH,JLEV)*PTL(JLH,JLEV)  
      PRTM(JLH,JLEV)=(PRV-PRD)*PT(JLH,JLEV)*PQM(JLH,JLEV)&
       & +PR(JLH,JLEV)*PTM(JLH,JLEV)  
    ENDIF
  ENDDO
ENDDO

!----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GPRT',1,ZHOOK_HANDLE)
END SUBROUTINE GPRT
