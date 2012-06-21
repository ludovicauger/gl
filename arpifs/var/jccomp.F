      SUBROUTINE JCCOMP

!**** *JCCOMP*  - JC CONTRIBUTION OF THE COST FUNCTION IN SPECTRAL SPACE

!     Purpose.
!     --------
!     EVALUATE THE TERM JC AND ITS GRADIENT.

!**   Interface.
!     ----------
!        *CALL* *JCCOMP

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
!        Jean-Noel Thepaut  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-02-15
!      J.N. Thepaut (Meteo-France):97-09-19 - remove call to NMDIAG
!     ------------------------------------------------------------------

      USE YOMVAR   , ONLY : LJCNMI   ,LJCNMTL

      IMPLICIT LOGICAL(L)


!    -------------------------------------------------------------

!*       1.    CONSTRAINT |dG/dt|2 IN JC.
!              --------------------------


      IF(LJCNMI) THEN
        CALL NMIJC
      ELSEIF(LJCNMTL) THEN
        CALL NMIJCTL
      ENDIF

!*       2.    ADDITIONAL CONSTRAINT (FOR INSTANCE CAPTAIN'S AGE).
!              ---------------------------------------------------


!   ---  NOT YET IMPLEMENTED  ----

      RETURN
      END SUBROUTINE JCCOMP

