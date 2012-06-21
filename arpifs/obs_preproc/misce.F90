SUBROUTINE MISCE(KSET)

!**** SUBROUTINE MISCE - PERFORM A MISCELLANEOUS COLLECTION OF CHECKS

!          HEIKKI JARVINEN   ECMWF          15/AUG/1995
!          DRASKO VASILJEVIC ECMWF          21/10/1999

!*    PURPOSE
!     -------

!        PERFORM A MISCELLANEOUS COLLECTION OF INDEPENDENT OBSERVATION
!     CHECKS.

!*    INTERFACE
!     ---------

!     ***CALL MISCE(KSET)
!     WHERE KSET  = ECSET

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
USE YOMSCC   , ONLY : LSCDPR

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KSET

!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.0   INFORM

IF(LSCDPR) WRITE(NULOUT,'(''     MISCELLANEOUS CHECKS '')')
!*
!     ------------------------------------------------------------------

!        2.       PERFORM CHECKS
!                 --------------

!*          2.1   REMOVE REDUNDANT SURFACE LEVELS FROM TEMP/PILOT

CALL REDSL(KSET)
!*
!     ------------------------------------------------------------------

!        3.      RETURN
!                ------
RETURN
END SUBROUTINE MISCE
