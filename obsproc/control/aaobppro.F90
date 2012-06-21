PROGRAM AAOBPPRO

!**** PROGRAM AAOBPPRO - OBSERVATION PROCESSING

!        D. VASILJEVIC   ECMWF     30/9/94

!     PURPOSE
!     -------

!        RUN OBSERVATION PROCESSING

!**   METHOD
!     ------

!     EXTERNALS
!     ---------

!        CHNTOBPR - OBSERVATION PROCESSING CONTROL

!*
!-----------------------------------------------------------------------

!        1.             START
!                       -----


#include "tsmbkind.h"

IMPLICIT NONE
CALL CNTOBSPR

STOP
END



