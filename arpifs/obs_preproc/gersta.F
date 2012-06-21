      SUBROUTINE GERSTA(PREPORT,KRLN,KCOUNT,KRSTA)

!**** SUBROUTINE GERSTA - GET REPORT STATUS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        GET REPORT STATUS: ACTIVE/PASSIVE/REJECTED/BLACKLISTED

!**   INTERFACE
!     ---------

!     ***CALL GERSTA(PREPORT,KRLN,KCOUNT,KRSTA)
!     WHERE PREPORT = THE WHOLE REPORT IN AN REAL ARRAY
!           KRLN    = THE REPORT LENGTH
!           KCOUNT  = NUMBER OF DIFFERENT STATUSES
!           KRSTA   = REPORT STATUS ARRAY

!        GERSTA IS CALLED BY VARIOUS SUBROUTINES

!*    METHOD
!     ------

!        CRACK THE PACKED REPORT STATUS WORD

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!        H. Jarvinen 12 Dec 1996 : A modified subroutine call
!     ------------------------------------------------------------------


      USE YOMCMHDR , ONLY : NCMRST   ,NCMRACBP ,NCMRACOC ,NCMRPABP ,
     &            NCMRPAOC ,NCMRREBP ,NCMRREOC ,NCMRBLBP ,NCMRBLOC

      IMPLICIT LOGICAL(L)


      INTEGER KRSTA(4)
      REAL PREPORT(KRLN)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

      KCOUNT = 0
      DO J = 1, 4
        KRSTA(J) = 0
      ENDDO
!*
!     ------------------------------------------------------------------

!        2.       GET REPORT STATUS
!                 -----------------

      ICMRST = INTREA(PREPORT(NCMRST))
      IF(ICMRST.EQ.0) GOTO 3

      IACT = IBITS(ICMRST, NCMRACBP, NCMRACOC)
      IPAS = IBITS(ICMRST, NCMRPABP, NCMRPAOC)
      IREJ = IBITS(ICMRST, NCMRREBP, NCMRREOC)
      IBLA = IBITS(ICMRST, NCMRBLBP, NCMRBLOC)

!           2.1   ACTIVE

      IF(IACT.EQ.1) KRSTA(1) = 1

!           2.2   PASSIVE

      IF(IPAS.EQ.1) KRSTA(2) = 1

!           2.3   REJECTED

      IF(IREJ.EQ.1) KRSTA(3) = 1

!           2.4   BLACKLISTED

      IF(IBLA.EQ.1) KRSTA(4) = 1

!           2.5   NUMBER OF STATUSES

      KCOUNT = IACT + IPAS + IREJ + IBLA
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
 3    CONTINUE
      RETURN
      END SUBROUTINE GERSTA

