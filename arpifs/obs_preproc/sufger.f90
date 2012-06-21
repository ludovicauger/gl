      SUBROUTINE SUFGER

!**** SUBROUTINE SUFGER - SETUP THE FIRST GUESS ERRORS INTO OBSERVATIONS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1996

!*    METHOD
!     ------

!        THE FIRST GUESS ERRORS, AS PRODUCED BY OI OR BY THE CONJUGATE
!     GRADIENT METHOD INBEDDED INTO IFS, ARE READ IN AND INTERPOLATED
!     INTO OBSERVATION LOCATIONS.

!*    INTERFACE
!     ---------

!     ***CALL*SUFGER

!*    EXTERNALS
!     ---------

!        INDEP - 

!        SUFGER IS CALLED BY SUBROUTINE SCREEN

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)


!     ------------------------------------------------------------------

!*       1.       GET THE FIRST GUESS ERRORS
!                 --------------------------

!*          1.1   INFORM

      WRITE(NULOUT,'('' *** SETUP FIRST GUESS ERRORS '')')
      WRITE(NULOUT,'('' '')')

!*          1.2   READ AND INTERPOLATE THE FIRST GUESS ERRORS

      CALL GEFGER
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE SUFGER
