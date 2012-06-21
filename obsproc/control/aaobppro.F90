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


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMERRTRAP

IMPLICIT NONE

CALL SET_ERR_TRAP
CALL CNTOBSPR

STOP
END



