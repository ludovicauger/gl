      SUBROUTINE CHDEVE2(PREPORT,KREPL,KSQN,KDATEV2)

!**** SUBROUTINE CHDEVE2 - SET A DATUM EVENT TO EVENT WORD NUMBER 2

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        SET A DATUM EVENT TO EVENT WORD NUMBER 2

!**   INTERFACE
!     ---------

!     ***CALL CHDEVE2(PREPORT,KREPL,KSQN,KDATEV2)
!     WHERE PREPORT = CMA REPORT
!           KREPL   = CMA REPORT LENGTH
!           KSQN    = SEQUENCE NUMBER OF THE DATUM
!           KDATEV2 = DATUM EVENT NUMBER FOR EVENT WORD 2

!        CHDEVE2 IS CALLED BY SUBROUTINES

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMESQN  ,NCMRBLN  ,NCMDEV2
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMOTP   ,NCMOCH   ,
     &            NCMNLV   ,NCDTBP   ,NCDTOC
      USE YOMNMEV  , ONLY : ND2EVENT

      IMPLICIT LOGICAL(L)


      INTEGER KDATEV2
      REAL PREPORT(KREPL)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.0   INTIALIZE

      IHLN = INTREA(PREPORT(NCMHLN))
      IBLN = INTREA(PREPORT(NCMBLN))
      INLV = INTREA(PREPORT(NCMNLV))
      DO J = 1, INLV
        IPOS = IHLN + (J-1)*IBLN
        ISQN = INTREA(PREPORT(IPOS+NCMESQN))
        IF(ISQN.EQ.KSQN) GOTO 100
      ENDDO
      CALL ABOR1(' CHDEVE : SEQUENCE NUMBER NOT FOUND ')
 100  CONTINUE
!*
!     ------------------------------------------------------------------

!        2.       SET A DATUM EVENT TO EVENT WORD NUMBER 2
!                 ----------------------------------------

!*          2.1   OBERVATION AND CODE TYPES AND THEIR SEQUENCE NUMBERS

      IOBTYP = INTREA(PREPORT(NCMOTP))
      ICMOCH = INTREA(PREPORT(NCMOCH))
      ICDTYP = IBITS(ICMOCH,NCDTBP,NCDTOC)
      CALL CMOCTMAP('CODETOSQ',NULOUT,IOBTYP,ICDTYP,IOBSQNO,ICDSQNO)

!*          2.2   GET DATUM EVENT WORD NO. 2

      IOFSET = IPOS + NCMFBL + NCMRBLN + NCMDEV2(ICDSQNO,IOBSQNO)
      IDEVEN2 = INTREA(PREPORT(IOFSET))

!*          2.3   CHANGE DATUM EVENT

      IDEVNO2 = ND2EVENT(KDATEV2,IOBSQNO)
      IDEVLN2 = 1
      IDEVEN2 = INSERT(IDEVEN2, IDEVLN2, IDEVNO2-1)
      PREPORT(IOFSET) = REAINT(IDEVEN2)
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
      RETURN
      END SUBROUTINE CHDEVE2

