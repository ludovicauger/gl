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


#include "tsmbkind.h"

USE PARCMA   , ONLY : JPMXRE2
USE YOMCMHDR , ONLY : NCDTBP   ,NCDTOC
USE YOMLUN   , ONLY : NULOUT
USE YOMNMEV  , ONLY : NMXREV2  ,NR2EVENT
USE YOMDB    , ONLY : MOBHDR   ,MDBREV2   ,MDBOTP   ,MDBOCH

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KOBS

INTEGER_M :: KREPEV2(JPMXRE2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICDSQNO, ICDTYP, ICMOCH, IOBTYP, IOFSET,&
             &IOTSQNO, IREVEN2, J, JRE2

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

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
RETURN
END SUBROUTINE NGEREVE2
