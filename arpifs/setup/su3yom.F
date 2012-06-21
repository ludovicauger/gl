      SUBROUTINE SU3YOM

!**** *SU3YOM*  - INITIALIZE LEVEL 3 COMMON

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *SU3YOM

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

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
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LFPART2
      USE YOMCT3   , ONLY : NSTEP    ,NSPLI    ,LGPQINSP

      IMPLICIT LOGICAL(L)
!      -----------------------------------------------------------

!*       1.    Initialize LEVEL 3 COMMONS.
!              ---------------------------


      IF (.NOT.LFPART2) THEN
        NSTEP=-999
      ENDIF
      NSPLI=-999
      LGPQINSP=.FALSE.

!      -----------------------------------------------------------

      RETURN
      END SUBROUTINE SU3YOM
