      SUBROUTINE SUOCMA(CDRUN)

!**** SUBROUTINE SUOCMA - SETUP OLD CMA FORMAT

!        D.VASILJEVIC     ECMWF     1/7/94

!     PURPOSE
!     -------

!        OLD CMA FORMAT SETUP

!**   INTERFACE
!     ---------

!        CALL SUOCMA(CDRUN)

!     WHERE:
!           CDRUN = RUN NAME

!        SUOCMA IS CALLED BY

!**   METHOD
!     ------

!        OLD CMA RELEVANT PARAMETERS/FORMATS/ARRAYS ARE DEFINED.

!**   EXTERNALS
!     ---------

!        SUOCMAF  - OLD CMA FORMAT

!**   MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------

#include "implic.h"
      CHARACTER*(*)
     & CDRUN
!*
!-----------------------------------------------------------------------


!        1.             OLD CMA DEFINITION
!                       ------------------


!*          1.1         OLD CMA FORMAT

      CALL SUOCMAF(CDRUN)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE SUOCMA


