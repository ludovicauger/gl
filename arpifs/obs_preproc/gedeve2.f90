      SUBROUTINE GEDEVE2(PREPORT,KREPL,KSQN,KDATEV2)

!**** SUBROUTINE GEDEVE2 - GET ALL DATUM EVENTS FROM EVENT WORD NUMBER 2

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        GET ALL DATUM EVENTS

!**   INTERFACE
!     ---------

!     ***CALL GEDEVE2(PREPORT,KREPL,KSQN,KDATEV2)
!     WHERE PREPORT = CMA REPORT
!           KREPL   = CMA REPORT LENGTH
!           KSQN    = SEQUENCE NUMBER OF THE DATUM
!           KDATEV2 = LIST OF DATUM EVENTS IN EVENT WORD 2

!        GEDEVE2 IS CALLED BY SUBROUTINES

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


      USE PARCMA   , ONLY : JPMXDE2
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMESQN  ,NCMRBLN  ,NCMDEV2
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMOTP   ,NCMOCH   ,
     &            NCMNLV   ,NCDTBP   ,NCDTOC
      USE YOMNMEV  , ONLY : NMXDEV2  ,ND2EVENT

      IMPLICIT LOGICAL(L)


      INTEGER KDATEV2(JPMXDE2)
      REAL PREPORT(KREPL)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.1   POINTERS

      IHLN = INTREA(PREPORT(NCMHLN))
      IBLN = INTREA(PREPORT(NCMBLN))
      INLV = INTREA(PREPORT(NCMNLV))

!*          1.2   FOR EXTENDED CMA

      IF(KSQN.LE.INLV) THEN
        IPOS = IHLN + (KSQN-1)*IBLN
        ISQN = INTREA(PREPORT(IPOS+NCMESQN))
        IF(ISQN.EQ.KSQN) GOTO 2
      ENDIF

!*          1.3   FOR COMPRESSED CMA

      DO J = 1, INLV
        IPOS = IHLN + (J-1)*IBLN
        ISQN = INTREA(PREPORT(IPOS+NCMESQN))
        IF(ISQN.EQ.KSQN) GOTO 2
      ENDDO

!*          1.4   SOMETHING IS WRONG

      CALL ABOR1(' CHDEVE : SEQUENCE NUMBER NOT FOUND ')
!*
!     ------------------------------------------------------------------

!        2.       GET DATUM EVENTS FROM EVENT WORD 2
!                 ----------------------------------

!*          2.1   OBERVATION AND CODE TYPES AND THEIR SEQUENCE NUMBERS

 2    CONTINUE
      IOBTYP = INTREA(PREPORT(NCMOTP))
      ICMOCH = INTREA(PREPORT(NCMOCH))
      ICDTYP = IBITS(ICMOCH,NCDTBP,NCDTOC)
      CALL CMOCTMAP('CODETOSQ',NULOUT,IOBTYP,ICDTYP,
     &               IOTSQNO,ICDSQNO)

!*          2.2   GET DATUM EVENT WORD NO. 2

      IOFSET  = IPOS + NCMFBL + NCMRBLN + NCMDEV2(ICDSQNO,IOTSQNO)
      IDEVEN2 = INTREA(PREPORT(IOFSET))
      DO JDE2 = 1, NMXDEV2
        CALL SRGEVENT('GET E',IDEVEN2,ND2EVENT(JDE2,IOTSQNO),
     &                 KDATEV2(JDE2))
      ENDDO
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
      RETURN
      END SUBROUTINE GEDEVE2

