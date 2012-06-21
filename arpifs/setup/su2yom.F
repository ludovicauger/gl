      SUBROUTINE SU2YOM

!**** *SU2YOM*  - Initialize level 2 commons and some higher

!     Purpose.
!     --------
!           Initialize level 2 commons

!**   Interface.
!     ----------
!        *CALL* *SU2YOM

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :  Common YOMCT2
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        CLIVE TEMPERTON: 90-01-16 : CALL ADDED TO SUMODE3
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NSTART   ,NSTOP
      USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2   ,NSTP

      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------

!*       1.    Initialize YOMCT2, set default values.
!              --------------------------------------

      NSTAR2=NSTART
      NSTOP2=NSTOP
      NSTP=1

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SU2YOM
