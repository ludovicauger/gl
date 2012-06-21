      SUBROUTINE SUALLPT


      USE YOMGTNB  , ONLY : NLENGTNB ,GTNBUF
      USE YOMLUN   , ONLY : NULOUT

#ifdef DOC

!**** *SUALLPT * - Allocate additional space for physical tendencies.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUALLPT*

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
!        Original : 90-05-22
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------


      WRITE(UNIT=NULOUT,FMT='(
     &      ''  ALLOCATE SPACE FOR THE GRID-POINT FIELDS '',
     &      '' CONTAINING THE DIABATIC PHYSICAL TENDENCIES '')')

      ALLOCATE(GTNBUF(NLENGTNB))
      WRITE(NULOUT,9990) 'GTNBUF   ',SIZE(GTNBUF   ),SHAPE(GTNBUF   )

!     ------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

      RETURN
      END SUBROUTINE SUALLPT
