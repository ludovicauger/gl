SUBROUTINE GEREVE2(PREPORT,KREPL,KREPEV2)

!**** SUBROUTINE GEREVE2 - GET ALL DATUM EVENTS FROM EVENT WORD NUMBER 2

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        GET ALL DATUM EVENTS

!**   INTERFACE
!     ---------

!     ***CALL GEREVE2(PREPORT,KREPL,KREPEV2)
!     WHERE PREPORT = CMA REPORT
!           KREPL   = CMA REPORT LENGTH
!           KREPEV2 = LIST OF REPORT EVENTS IN EVENT WORD 2

!        GEREVE2 IS CALLED BY SUBROUTINES

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARCMA   , ONLY : JPMXRE2
USE YOMCMHDR , ONLY : NCMFHL   ,NCMOTP   ,NCMOCH   ,NCDTBP   ,&
 & NCDTOC   ,NCMREV2  
USE YOMLUN   , ONLY : NULOUT
USE YOMNMEV  , ONLY : NMXREV2  ,NR2EVENT

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KREPL 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREPORT(KREPL) 
INTEGER(KIND=JPIM)               :: KREPEV2(JPMXRE2) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM) :: ICDSQNO, ICDTYP, ICMOCH, IOBTYP, IOFSET,&
 & IOTSQNO, IREVEN2, J, JRE2  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cmoctmap.intfb.h"

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

IF (LHOOK) CALL DR_HOOK('GEREVE2',0,ZHOOK_HANDLE)
DO J = 1, JPMXRE2
  KREPEV2(J) = 0
ENDDO
!*
!     ------------------------------------------------------------------

!        2.       GET REPORT EVENTS FROM EVENT WORD 2
!                 -----------------------------------

IOBTYP = INTREA(PREPORT(NCMOTP))
ICMOCH = INTREA(PREPORT(NCMOCH))
ICDTYP = IBITS(ICMOCH,NCDTBP,NCDTOC)
CALL CMOCTMAP('CODETOSQ',NULOUT,IOBTYP,ICDTYP,IOTSQNO,ICDSQNO)
IOFSET = NCMFHL+NCMREV2(ICDSQNO,IOTSQNO)
IREVEN2 = INTREA(PREPORT(IOFSET))
DO JRE2 = 1, NMXREV2
  CALL SRGEVENT('GET E',IREVEN2,NR2EVENT(JRE2,IOTSQNO),KREPEV2(JRE2))
ENDDO
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
IF (LHOOK) CALL DR_HOOK('GEREVE2',1,ZHOOK_HANDLE)
END SUBROUTINE GEREVE2
