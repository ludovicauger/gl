SUBROUTINE ENDRUN

!*       1.       TERMINATE EXECUTION
!                 -------------------


#include "tsmbkind.h"

IMPLICIT NONE

!**** SUBROUTINE ENDRUN - ERROR EXIT ROUTINE

!        JAN HASELER     ECMWF     10/7/84

!     PURPOSE
!     -------

!        ERROR EXIT ROUTINE

!     METHOD
!     ------

!        EXECUTION IS TERMINATED BY A CALL TO ABORT.

!     ------------------------------------------------------------------

! === END OF INTERFACE BLOCK ===
CALL ABOR1('ENDRUN')
STOP
END SUBROUTINE ENDRUN



