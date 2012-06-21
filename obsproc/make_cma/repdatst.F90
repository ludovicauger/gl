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


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC

IMPLICIT NONE

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PCONF, PDD, PFF, PTARG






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
