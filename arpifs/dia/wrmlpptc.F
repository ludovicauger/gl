      SUBROUTINE WRMLPPTC

!**** *WRMLPPTC*  - writes out the model level fields of the model

!     Purpose.
!     --------
!     Write out the model level fields of the model for simplified
!     radiation scheme

!**   Interface.
!     ----------
!        *CALL* *WRMLPPTC(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!         WRMLPPTCA  - write out to ARPEGE file

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!        Note de travail ARPEGE NR 17


!     Author.
!     -------
!     96-11  : M. Janiskova

!     Modifications.
!     --------------

!     ------------------------------------------------------------------


      IMPLICIT LOGICAL(L)


!     ------------------------------------------------------------------

!*       1.    CALL APPROPRIATE OUTPUT ROUTINE
!              -------------------------------

!     ARPEGE FILE OUTPUT


      CALL WRMLPPTCA

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRMLPPTC
