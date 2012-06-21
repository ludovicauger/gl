      SUBROUTINE FINOEREV(PERERR,POBSERR,PMDI,PFINOERR)

!****  SUBROUTINE FINOEREV - EVALUATE FINAL PRE-PROCESSING OBS. ERROR

!         D. VASILJEVIC     ECMWF    21/10/94

!      PURPOSE
!      -------

!        FINAL PRE-PROCESSING OBS. ERROR

!**   INTERFACE
!     ---------

!        CALL FINOEREV(PERERR,POBSERR,PMDI,PFINOERR)
!     WHERE:
!           PERERR   = PERSISTENCE ERROR
!           PMDI     = MISSING IND.
!           POBSERR  = OBS. ERROR
!           PMDI     = MISSING IND.
!           PFINOERR = FINAL OBS. ERROR

!         FINOEREV IS CALLED BY SUBROUTINES

!     METHOD
!     ------

!        THE FINAL PRE-PROCESSING OBS. ERROR IS CREATED AS SQRT OF
!     PERSISTENCE AND OBSERVATION ERROR.

!     EXTERNALS
!     ---------

!        NONE

!**   HISTORY
!     -------

!-----------------------------------------------------------------------

#include "implic.h"
!*

!        0.       PRESET
!                 ------

      PFINOERR = PMDI
      ZPERRSQ  = PMDI
      ZOERRSQ  = PMDI
!*
!-----------------------------------------------------------------------


!        1.       FINAL PRE-PROCESSING OBS. ERROR
!                 -------------------------------


!*          1.0   BOTH ERRORS MISSING

      IF(PERERR .EQ.PMDI.AND.
     &   POBSERR.EQ.PMDI     )                     GO TO 2

!*          1.1   SQUARE PERSISTENCE ERROR

      IF(PERERR .EQ.PMDI)                          GO TO 120
      ZPERRSQ  = PERERR**2

!*          1.2   SQUARE OBSERVATION ERROR

 120  CONTINUE
      IF(POBSERR.EQ.PMDI)                          GO TO 130
      ZOERRSQ  = POBSERR**2

!*          1.3   FINAL OBSERVATION ERROR

 130  CONTINUE
      IF(ZPERRSQ.EQ.PMDI)       THEN
        PFINOERR = POBSERR
      ELSEIF(ZOERRSQ.EQ.PMDI)  THEN
        PFINOERR = PERERR
      ELSE
        PFINOERR = SQRT(ZPERRSQ+ZOERRSQ)
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

 2    CONTINUE
      RETURN
      END SUBROUTINE FINOEREV


