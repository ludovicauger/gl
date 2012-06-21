      SUBROUTINE SUOBSC1

!**** *SUOBSC1*  - Sets up observations in configuration NCONF=1.

!     Purpose.
!     --------
!           Sets up observations in configuration NCONF=1

!**   Interface.
!     ----------
!        *CALL* *SUOBSC1 (from CNT1)

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.   SUOBS  - initialize obs processing
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-11-26
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LOBS

      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------

!*          1.   INITIALISE THE PROCESSING FOR THE OBSERVATIONS

      IF(LOBS)    THEN
        CALL SUOBS
        CALL SUJO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUOBSC1
