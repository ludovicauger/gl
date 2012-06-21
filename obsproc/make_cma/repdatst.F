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


      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC

#include "implic.h"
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
