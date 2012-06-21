      SUBROUTINE GEDEVE(PREPORT,KRLN,KSQN,KEVENT,KLIST)

!**** SUBROUTINE GEDEVE - GET ALL DATUM EVENTS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        GET ALL DATUM EVENTS

!**   INTERFACE
!     ---------

!     ***CALL GEDEVE(PREPORT,KRLN,KSQN,KEVENT,KLIST)
!     WHERE PREPORT = THE WHOLE REPORT IN AN REAL ARRAY
!           KRLN    = THE REPORT LENGTH
!           KSQN    = SEQUENCE NUMBER OF THE DATUM
!           KEVENT  = NUMBER OF DATUM EVENTS FOUND
!           KLIST   = BINARY LIST OF DATUM EVENTS

!        GEDEVE IS CALLED BY SUBROUTINES

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!        H. Jarvinen 12 Dec 1996 : A modified subroutine call
!     ------------------------------------------------------------------


      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMNLV
      USE YOMCMBDY , ONLY : NCMDEV1  ,NCMESQN

      IMPLICIT LOGICAL(L)


      REAL PREPORT(KRLN)
      INTEGER KLIST(32)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.0   POINTERS

      IHLN = INTREA(PREPORT(NCMHLN))
      IBLN = INTREA(PREPORT(NCMBLN))
      INLV = INTREA(PREPORT(NCMNLV))
      DO J = 1, INLV
        IPOS = IHLN + (J-1)*IBLN
        ISQN = INTREA(PREPORT(IPOS+NCMESQN))
        IF(ISQN.EQ.KSQN) GOTO 100
      ENDDO
      CALL ABOR1(' GEDEVE : SEQUENCE NUMBER NOT FOUND ')
 100  CONTINUE

!*          1.1   EVENT LIST

      KEVENT = 0
      KLIST(:) = 0
!*
!     ------------------------------------------------------------------

!        2.       GET DATUM EVENTS
!                 -----------------

      ICMDEV1 = INTREA(PREPORT(IPOS+NCMDEV1))
      IF(ICMDEV1.EQ.0) GOTO 3
      DO J = 1, 32
        IEVE = IBITS(ICMDEV1, J-1, 1)
        IF(IEVE.EQ.1) THEN
          KEVENT   = KEVENT +1
          KLIST(J) = 1
        ENDIF
      ENDDO
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
 3    CONTINUE
      RETURN
      END SUBROUTINE GEDEVE

