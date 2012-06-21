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


#include "tsmbkind.h"

USE PARCMA   , ONLY : JPMXRE2
USE YOMCMHDR , ONLY : NCMFHL   ,NCMOTP   ,NCMOCH   ,NCDTBP   ,&
            &NCDTOC   ,NCMREV2
USE YOMLUN   , ONLY : NULOUT
USE YOMNMEV  , ONLY : NMXREV2  ,NR2EVENT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KREPL




INTEGER_M :: KREPEV2(JPMXRE2)
REAL_B :: PREPORT(KREPL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICDSQNO, ICDTYP, ICMOCH, IOBTYP, IOFSET,&
             &IOTSQNO, IREVEN2, J, JRE2


#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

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
RETURN
END SUBROUTINE GEREVE2
