SUBROUTINE FINOERR(PERERR,POBSERR,PFINOERR)

!****  SUBROUTINE FINOERR - FORM FINAL PRE-PROCESSING OBS. ERROR

!         D. VASILJEVIC     ECMWF    21/10/94

!      PURPOSE
!      -------

!        FINAL PRE-PROCESSING OBS. ERROR

!**   INTERFACE
!     ---------

!        CALL FINOERR(PERERR,POBSERR,PFINOERR)
!     WHERE:
!           PERERR   = PERSISTENCE ERROR
!           POBSERR  = OBS. ERROR
!           PFINOERR = FINAL OBS. ERROR

!         FINOERR IS CALLED BY SUBROUTINES

!     METHOD
!     ------

!        THE FINAL PRE-PROCESSING OBS. ERROR IS CREATED AS SQRT OF
!     PERSISTENCE AND OBSERVATION ERROR.

!     EXTERNALS
!     ---------

!        FINOEREV - FINAL OBS. ERROR EVALUATION (IFS COMMON ROUTINE)

!**   HISTORY
!     -------

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMANCS  , ONLY : RMDI
USE YOMERR   , ONLY : LFINERCO

IMPLICIT NONE


!     DUMMY REAL SCALARS
REAL_B :: PERERR
REAL_B :: PFINOERR
REAL_B :: POBSERR

!*

!        0.       PRESET
!                 ------


!*          0.1   PRESET TO MIISING IND.

CALL FINOEREV(PERERR,POBSERR,RMDI,PFINOERR)
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

2 CONTINUE
RETURN
END SUBROUTINE FINOERR
