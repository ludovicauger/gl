      SUBROUTINE SUSIM

!**** SUBROUTINE SUSIM - SETUP SIMULATED DATA

!        D.VASILJEVIC     ECMWF     1/7/94

!**   PURPOSE
!     -------

!        SIMULATED DATA SETUP

!**   INTERFACE
!     ---------

!        SUSIM IS CALLED BY

!**   METHOD
!     ------

!        SIMULATED DATA RELEVANT PARAMETERS/FORMATS/ARRAYS ARE DEFINED.

!**   EXTERNALS
!     ---------

!        SUSIMF   - SIMULATED DATA FORMAT

!**   MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
!*

!        1.             SIMULATED DATA DEFINITION
!                       -------------------------


!*          1.1         SIMULATED DATA FORMAT

      CALL SUSIMF

!*          1.2         SIMULATED DATA DEFINITION DONE

      WRITE(NOUT,'(''0SIMULATED DATA SETUP'')')
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE SUSIM
