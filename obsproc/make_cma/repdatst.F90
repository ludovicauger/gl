SUBROUTINE REPDATST

!**** SUBROUTINE REPDATST - SET/CHANGE/GET REPORT/DATUM STATUS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        SET/CHANGE/GET REPORT/DATUM STATUS

!**   INTERFACE
!     ---------

!        CALL REPDATST

!        REPDATST IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        REPORT/DATUM STATUS IS SET/CHANGED/RETRIEVED.

!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC

IMPLICIT NONE

!     LOCAL INTEGER SCALARS
INTEGER_M :: KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG

!     LOCAL INTEGER FUNCTIONS
INTEGER_M :: ICN2FL
INTEGER_M :: INSERT


!     LOCAL REAL FUNCTIONS
REAL_B :: FOEALFA
REAL_B :: FOEEWM
REAL_B :: UCOM
REAL_B :: VCOM



#include "stmfun.h"
!*

!        1.             SET/CHANGE/GET REPORT/DATUM STATUS
!                       ----------------------------------

!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE REPDATST
