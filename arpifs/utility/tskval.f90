      SUBROUTINE TSKVAL(KTASK,KGPTSK)

!**** *TSKVAL* - gets the task value of the current task

!     Purpose.
!     --------
!     To get back the task value

!**   Interface.
!     ----------
!        *CALL* *TSKVAL(..)

!        Explicit arguments :     KTASK  - task value  (output)
!        --------------------     KGPTSK - KTASK+1     (output)


!        Implicit arguments :     None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   TSKVALUE - Cray Library Routine
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-06-22
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LMLTSK

      IMPLICIT LOGICAL(L)
      INTEGER TSKVALUE

!     ------------------------------------------------------------------

!*       1.    OBTAIN TASK NUMBER.
!              -------------------

      IF (LMLTSK) THEN
        KTASK=TSKVALUE()
      ELSE
        KTASK=0
      ENDIF
      KGPTSK=1+KTASK

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE TSKVAL
