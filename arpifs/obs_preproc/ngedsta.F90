SUBROUTINE NGEDSTA(KOBODY,KCOUNT,KDSTA)

!**** SUBROUTINE NGEDSTA - GET DATUM STATUS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        GET DATUM STATUS: ACTIVE/PASSIVE/REJECTED/BLACKLISTED

!**   INTERFACE
!     ---------

!     ***CALL NGEDSTA(PREPORT,KRLN,KSQN,KCOUNT,KDSTA)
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


#include "tsmbkind.h"

USE YOMCMBDY , ONLY : NCMDACBP ,NCMDACOC ,NCMDPABP ,NCMDPAOC ,&
            &         NCMDREBP ,NCMDREOC ,NCMDBLBP ,NCMDBLOC


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCOUNT
INTEGER_M :: KOBODY




INTEGER_M :: KDSTA(4)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLN, ICMDSTA, IHLN, INLV, IPOS, ISQN, J


#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!*       1.       INITIALIZE
!                 ----------

!*          1.1   VALUES

KCOUNT = 0
KDSTA(:) = 0

!*
!     ------------------------------------------------------------------

!*       2.       GET DATUM STATUS
!                 ----------------

!*          2.0   INTIALIZE

2 CONTINUE
ICMDSTA = KOBODY
IF(ICMDSTA == 0) GOTO 3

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
3 CONTINUE
RETURN
END SUBROUTINE NGEDSTA


