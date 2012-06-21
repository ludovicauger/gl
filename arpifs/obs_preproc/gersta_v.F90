SUBROUTINE GERSTA_V(KOBS,KOBHDR,KCOUNT,KRSTA)

!**** SUBROUTINE GERSTA - GET REPORT STATUS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        GET REPORT STATUS: ACTIVE/PASSIVE/REJECTED/BLACKLISTED

!**   INTERFACE
!     ---------

!     ***CALL GERSTA(KOBHDR,KCOUNT,KRSTA)
!     WHERE KOBHDR  = OBS HEADER REP. STATUS WORD
!           KCOUNT  = NUMBER OF DIFFERENT STATUSES
!           KRSTA   = REPORT STATUS ARRAY

!        NGERSTA IS CALLED BY VARIOUS SUBROUTINES

!*    METHOD
!     ------

!        CRACK THE PACKED REPORT STATUS WORD

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!        H. Jarvinen 12 Dec 1996 : A modified subroutine call
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCMHDR , ONLY : NCMRACBP ,NCMRACOC ,NCMRPABP ,NCMRPAOC ,&
            &         NCMRREBP ,NCMRREOC ,NCMRBLBP ,NCMRBLOC

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KOBS
INTEGER_M :: KCOUNT(KOBS)
INTEGER_M :: KOBHDR(KOBS)
INTEGER_M :: KRSTA(KOBS,4)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IACT, IBLA, ICMRST, IPAS, IREJ, JOBS


#include "fcobs.h"
!*
!     ------------------------------------------------------------------


!        2.       GET REPORT STATUS
!                 -----------------

DO JOBS=1,KOBS
  KCOUNT(JOBS) = 0
  KRSTA (JOBS,1) = 0
  KRSTA (JOBS,2) = 0
  KRSTA (JOBS,3) = 0
  KRSTA (JOBS,4) = 0

  ICMRST = KOBHDR(JOBS)
  IF(ICMRST == 0) CYCLE

  IACT = IBITS(ICMRST, NCMRACBP, NCMRACOC)
  IPAS = IBITS(ICMRST, NCMRPABP, NCMRPAOC)
  IREJ = IBITS(ICMRST, NCMRREBP, NCMRREOC)
  IBLA = IBITS(ICMRST, NCMRBLBP, NCMRBLOC)

!           2.1   ACTIVE

  IF(IACT == 1) KRSTA(JOBS,1) = 1

!           2.2   PASSIVE

  IF(IPAS == 1) KRSTA(JOBS,2) = 1

!           2.3   REJECTED

  IF(IREJ == 1) KRSTA(JOBS,3) = 1

!           2.4   BLACKLISTED

  IF(IBLA == 1) KRSTA(JOBS,4) = 1

!           2.5   NUMBER OF STATUSES

  KCOUNT(JOBS) = IACT + IPAS + IREJ + IBLA
ENDDO
!*
!     ------------------------------------------------------------------


END SUBROUTINE GERSTA_V


