      SUBROUTINE CTL1

!**** *CTL1*  - Controls the job to test tangent linear at linear 1.

!     PURPOSE.
!     --------
!           CONTROLS THE JOB AT LEVEL 1.
!           TEST OF THE TANGENT LINEAR

!**   INTERFACE.
!     ----------
!        *CALL* *CTL1

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        NONE

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.     TESTLI - LEVEL 2 CONTROL ROUTINE FOR TEST OF TAN. LIN.
!     ----------     SU1YOM - INITIALIZE LEVEL 1 COMMONS

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        Patrck Moll  *DMN*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-04-15

      USE YOMCT1   , ONLY : N1POS    ,N1GDI    ,N1SDI

      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------

!     ------------------------------------------------------------------

!*       1.    INITIALIZE YOMCT1.
!              ------------------

      CALL SU1YOM
      N1POS=0
      N1GDI=0
      N1SDI=1
!      ------------------------------------------------------------------

!*       2.    CALL LEVEL 2 CONTROL ROUTINE.
!              -----------------------------

      CALL TESTLI

!      ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CTL1
