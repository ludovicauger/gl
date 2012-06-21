SUBROUTINE ECRADFR


!**** *ECRADFR*   - MODIFY FREQUENCY OF FULL-RADIATION COMPUTATIONS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        CALL *ECRADFR* FROM *CNT4*
!              -------        ----

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMONS YOMDIM, YOMCT3, YOERAD

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 92-11-25
!        010129 JJMorcrette clean-up LERAD1H, NLNGR1H
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSMAX
USE YOMCT3   , ONLY : NSTEP
USE YOERAD   , ONLY : NRADFR   ,NRADNFR  ,NRADSFR  ,LERAD1H, NLNGR1H
USE YOMDYN   , ONLY : TSTEP


IMPLICIT NONE

!      ----------------------------------------------------------------

IF (NSMAX >= 63 .AND. LERAD1H) THEN
  IF (NSTEP*TSTEP < NLNGR1H *3600._JPRB) THEN
    NRADFR=NRADSFR
  ELSE
    NRADFR=NRADNFR
  ENDIF
ENDIF

CALL UPDTIER ( NSTEP,NRADFR,TSTEP )

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ECRADFR
