SUBROUTINE NGEREVE2(KOBS,KREPEV2)

!**** SUBROUTINE NGEREVE2 - GET ALL DATUM EVENTS FROM EVENT WORD NUMBER 2

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995
!          DRASKO VASILJEVIC ECMWF          21/10/1999

!*    PURPOSE
!     -------

!        GET ALL DATUM EVENTS

!**   INTERFACE
!     ---------

!     ***CALL NGEREVE2(KOBS,KREPEV2)
!     WHERE KOBS    = CURRENT OBSERVATION
!           KREPEV2 = LIST OF REPORT EVENTS IN EVENT WORD 2

!        NGEREVE2 IS CALLED BY SUBROUTINES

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
USE YOMCMHDR , ONLY : NCDTBP   ,NCDTOC
USE YOMLUN   , ONLY : NULOUT
USE YOMNMEV  , ONLY : NMXREV2  ,NR2EVENT
USE YOMDB

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KOBS 
INTEGER(KIND=JPIM)               :: KREPEV2(JPMXRE2) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM) :: ICDSQNO, ICDTYP, ICMOCH, IOBTYP,&
 & IOTSQNO, IREVEN2, JRE2  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cmoctmap.intfb.h"

#include "fcobs.h"

#include "openmp_obs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

IF (LHOOK) CALL DR_HOOK('NGEREVE2',0,ZHOOK_HANDLE)
KREPEV2(:) = 0
!*
!     ------------------------------------------------------------------

!        2.       GET REPORT EVENTS FROM EVENT WORD 2
!                 -----------------------------------

IOBTYP = MOBHDR(KOBS,MDBOTP)
ICMOCH = MOBHDR(KOBS,MDBOCH)
ICDTYP = IBITS(ICMOCH,NCDTBP,NCDTOC)
CALL CMOCTMAP('CODETOSQ',NULOUT,IOBTYP,ICDTYP,IOTSQNO,ICDSQNO)
!IOFSET = (ICDSQNO,IOTSQNO)
IREVEN2 = MOBHDR(KOBS,MDBREV2)
DO JRE2 = 1, NMXREV2
  CALL SRGEVENT('GET E',IREVEN2,NR2EVENT(JRE2,IOTSQNO),KREPEV2(JRE2))
ENDDO
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
IF (LHOOK) CALL DR_HOOK('NGEREVE2',1,ZHOOK_HANDLE)
END SUBROUTINE NGEREVE2
