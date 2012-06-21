      SUBROUTINE CHDEVE(PREPORT,KRLN,KSQN,KEVENT)

!**** SUBROUTINE CHDEVE - CHANGE (ADD) DATUM EVENT

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        CHANGE DATUM EVENT

!**   INTERFACE
!     ---------

!     ***CALL CHDEVE(PREPORT,KRLN,KSQN,KEVENT)
!     WHERE PREPORT = THE WHOLE REPORT IN AN REAL ARRAY
!           KRLN    = THE REPORT LENGTH
!           KSQN    = SEQUENCE NUMBER OF THE DATUM
!           KEVENT  = NUMBER OF DATUM EVENT TO BE ADDED

!        CHDEVE IS CALLED BY SUBROUTINES PRECH, SELEC, ...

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

#include "fcobs.h"

      REAL PREPORT(KRLN)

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
 100  ICMDEV1 = INTREA(PREPORT(IPOS+NCMDEV1))
!*
!     ------------------------------------------------------------------

!        2.       CHANGE DATUM EVENT
!                 ------------------

      INVAL   = 1
      ICMDEV1 = INSERT(ICMDEV1, INVAL, KEVENT-1)
      PREPORT(IPOS+NCMDEV1) = REAINT(ICMDEV1)
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
      RETURN
      END SUBROUTINE CHDEVE

