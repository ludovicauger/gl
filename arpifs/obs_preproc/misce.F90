SUBROUTINE MISCE

!**** SUBROUTINE MISCE - PERFORM A MISCELLANEOUS COLLECTION OF CHECKS

!          HEIKKI JARVINEN   ECMWF          15/AUG/1995

!*    PURPOSE
!     -------

!        PERFORM A MISCELLANEOUS COLLECTION OF INDEPENDENT OBSERVATION
!     CHECKS.

!*    INTERFACE
!     ---------

!     ***CALL MISCE

!        MISCE IS CALLED BY SUBROUTINE DECIS

!*    METHOD
!     ------

!        PERFORM THE FOLLOWING CHECKS:

!**   EXTERNALS
!     ---------

!        REDSL - REMOVE REDUNDANT SURFACE LEVELS FROM TEMP/PILOT

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE


!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.0   INFORM

WRITE(NULOUT,'('' *** MISCELLANEOUS CHECKS '')')
!*
!     ------------------------------------------------------------------

!        2.       PERFORM CHECKS
!                 --------------

!*          2.1   REMOVE REDUNDANT SURFACE LEVELS FROM TEMP/PILOT

CALL REDSL
!*
!     ------------------------------------------------------------------

!        3.      RETURN
!                ------
RETURN
END SUBROUTINE MISCE
