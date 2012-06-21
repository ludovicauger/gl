      SUBROUTINE SUUNLPT


      USE YOMLUN   , ONLY : NULOUT
      USE YOMGTNB  , ONLY : GTNBUF

#ifdef DOC

!**** *SUUNLPT * - Release additional space for accumulated physical
!****              tendencies.

!     Purpose.
!     --------
!           Release space for the grid-point accumulated physical tendencies.

!**   Interface.
!     ----------
!        *CALL* *SUUNLPT*

!     Explicit arguments :  None
!     --------------------


!     Implicit arguments :
!     --------------------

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
!        Bill Heckley  *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-05-21
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!*       1.    RELEASE SPACE FOR ARRAYS.
!              -------------------------


      WRITE(UNIT=NULOUT,FMT='(
     &      ''  RELEASE SPACE FOR THE GRID-POINT FIELDS '',
     &      ''CONTAINING THE DIABATIC PHYSICAL TENDENCIES '')')

      DEALLOCATE(GTNBUF)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUUNLPT
