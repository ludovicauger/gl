      SUBROUTINE GEDSTA(PREPORT,KRLN,KSQN,KCOUNT,KDSTA)

!**** SUBROUTINE GEDSTA - GET DATUM STATUS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        GET DATUM STATUS: ACTIVE/PASSIVE/REJECTED/BLACKLISTED

!**   INTERFACE
!     ---------

!     ***CALL GEDSTA(PREPORT,KRLN,KSQN,KCOUNT,KDSTA)
!     WHERE PREPORT = THE WHOLE REPORT IN AN REAL ARRAY
!           KRLN    = THE REPORT LENGTH
!           KSQN    = SEQUENCE NUMBER OF THE DATUM
!           KCOUNT  = NUMBER OF DIFFERENT STATUSES
!           KDSTA   = DATUM STATUS ARRAY

!        GEDSTA IS CALLED BY VARIOUS SUBROUTINES

!*    METHOD
!     ------

!        CRACK THE PACKED DATUM STATUS WORD

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!        H. Jarvinen 12 Dec 1996 : A modified subroutine call
!     ------------------------------------------------------------------


      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMNLV
      USE YOMCMBDY , ONLY : NCMDSTA  ,NCMESQN  ,NCMDACBP ,NCMDACOC ,
     &            NCMDPABP ,NCMDPAOC ,NCMDREBP ,NCMDREOC ,NCMDBLBP ,
     &            NCMDBLOC

      IMPLICIT LOGICAL(L)


      INTEGER KDSTA(4)
      REAL PREPORT(KRLN)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!*       1.       INITIALIZE
!                 ----------

!*          1.1   VALUES

      KCOUNT = 0
      KDSTA(:) = 0

!*          1.2   POINTERS

      IHLN = INTREA(PREPORT(NCMHLN))
      IBLN = INTREA(PREPORT(NCMBLN))
      INLV = INTREA(PREPORT(NCMNLV))

!*          1.3   FOR EXTENDED CMA

      IF(KSQN.LE.INLV) THEN
        IPOS = IHLN + (KSQN-1)*IBLN
        ISQN = INTREA(PREPORT(IPOS+NCMESQN))
        IF(ISQN.EQ.KSQN) GOTO 2
      ENDIF

!*          1.4   FOR COMPRESSED CMA

      DO J = 1, INLV
        IPOS = IHLN + (J-1)*IBLN
        ISQN = INTREA(PREPORT(IPOS+NCMESQN))
        IF(ISQN.EQ.KSQN) GOTO 2
      ENDDO

!*          1.5   SOMETHING IS WRONG

      CALL ABOR1(' GEDSTA : SEQUENCE NUMBER NOT FOUND ')
!*
!     ------------------------------------------------------------------

!*       2.       GET DATUM STATUS
!                 ----------------

!*          2.0   INTIALIZE

 2    CONTINUE
      ICMDSTA = INTREA(PREPORT(IPOS+NCMDSTA))
      IF(ICMDSTA.EQ.0) GOTO 3

!*          2.1   ACTIVE

      KDSTA(1) = IBITS(ICMDSTA, NCMDACBP, NCMDACOC)

!*          2.2   PASSIVE

      KDSTA(2) = IBITS(ICMDSTA, NCMDPABP, NCMDPAOC)

!*          2.3   REJECTED

      KDSTA(3) = IBITS(ICMDSTA, NCMDREBP, NCMDREOC)

!*          2.4   BLACKLISTED

      KDSTA(4) = IBITS(ICMDSTA, NCMDBLBP, NCMDBLOC)

!*          2.5   NUMBER OF STATUSES

      KCOUNT = SUM(KDSTA)
!*
!     ------------------------------------------------------------------

!*       3.       RETURN
!                  ------
 3    CONTINUE
      RETURN
      END SUBROUTINE GEDSTA

