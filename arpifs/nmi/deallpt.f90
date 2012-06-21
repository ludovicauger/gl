      SUBROUTINE DEALLPT

#ifdef DOC

!**** *DEALLPT * - Release additional space for accumulated physical
!****              tendencies.

!     Purpose.
!     --------
!           Release space for the grid-point accumulated physical tendencies.

!**   Interface.
!     ----------
!        *CALL* *DEALLPT*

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
!        L. Isaksen : 97-12-12 Deallocate message passing arrays
!     ------------------------------------------------------------------
#endif


      USE YOMCT0   , ONLY : LMESSP   ,LALLOPR
      USE YOMGTNB  , ONLY : GTNBUF
      USE YOMLUN   , ONLY : NULOUT
      USE YOMTEND  , ONLY : GTENDU   ,GTENDV   ,GTENDT   ,GTNDPS


      IMPLICIT LOGICAL (L)

!*       1.    RELEASE SPACE FOR ARRAYS.
!              -------------------------

      IU=NULOUT

      WRITE(UNIT=IU,FMT='(
     &      ''  RELEASE SPACE FOR THE GRID-POINT FIELDS '',
     &      ''CONTAINING THE DIABATIC PHYSICAL TENDENCIES '')')

      IF (LMESSP) THEN
        IF (LALLOPR.AND.ALLOCATED(GTENDU)) WRITE(IU,9991) 'GTENDU    '
        IF (ALLOCATED(GTENDU)) DEALLOCATE(GTENDU)
        IF (LALLOPR.AND.ALLOCATED(GTENDV)) WRITE(IU,9991) 'GTENDV    '
        IF (ALLOCATED(GTENDV)) DEALLOCATE(GTENDV)
        IF (LALLOPR.AND.ALLOCATED(GTENDT)) WRITE(IU,9991) 'GTENDT    '
        IF (ALLOCATED(GTENDT)) DEALLOCATE(GTENDT)
        IF (LALLOPR.AND.ALLOCATED(GTNDPS)) WRITE(IU,9991) 'GTNDPS    '
        IF (ALLOCATED(GTNDPS)) DEALLOCATE(GTNDPS)
      ELSE
        IF (LALLOPR.AND.ALLOCATED(GTNBUF)) WRITE(IU,9991) 'GTNBUF    '
        IF (ALLOCATED(GTNBUF)) DEALLOCATE(GTNBUF)
      ENDIF

 9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE DEALLPT
