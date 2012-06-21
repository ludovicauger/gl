      SUBROUTINE DEALDDH


      USE YOMMDDH  , ONLY : VDHV0    ,VDHV1    ,VDHF0    ,VDHF1    ,
     &            NDDHLA   ,NDDHPU   ,NDDHI    ,NLRDDH   ,NURDDH   ,
     &            NLXDDH   ,NUXDDH   ,HDSFLA   ,HDSFDU   ,HDSF
      USE YOMPADDH , ONLY : NGLALIST ,NGPUMASK
      USE YOMTDDH  , ONLY : HDCVB0   ,HDCVB1   ,HDCS0    ,HDCS1

#ifdef DOC

!**** *DEALDDH * - Routine to deallocate space used by DDH

!     Purpose.
!     --------
!           Deallocate space used by DDH.

!**   Interface.
!     ----------
!        *CALL* *DEALDDH*

!     Explicit arguments :  None
!     --------------------
!        Called by FREEMEM

!     Implicit arguments :
!     --------------------
!        Pointers of comdecks

!     Method.
!     -------
!        Extraction from SUALMDH/SUALTDH
!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 95-09-28
!        Modified JUN 1997 by K. YESSAD: add missing deallocations.
!     ------------------------------------------------------------------

#endif
      IMPLICIT LOGICAL (L)
!------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

      IF (ALLOCATED(NDDHLA)) DEALLOCATE(NDDHLA)
      IF (ALLOCATED(NLRDDH)) DEALLOCATE(NLRDDH)
      IF (ALLOCATED(NLXDDH)) DEALLOCATE(NLXDDH)
      IF (ALLOCATED(HDSFLA)) DEALLOCATE(HDSFLA)
      IF (ALLOCATED(NDDHPU)) DEALLOCATE(NDDHPU)
      IF (ALLOCATED(NURDDH)) DEALLOCATE(NURDDH)
      IF (ALLOCATED(NUXDDH)) DEALLOCATE(NUXDDH)
      IF (ALLOCATED(HDSFDU)) DEALLOCATE(HDSFDU)
      IF (ALLOCATED(NDDHI )) DEALLOCATE(NDDHI)
      IF (ALLOCATED(HDSF  )) DEALLOCATE(HDSF)
      IF (ALLOCATED(VDHV0 )) DEALLOCATE(VDHV0)
      IF (ALLOCATED(VDHV1 )) DEALLOCATE(VDHV1)
      IF (ALLOCATED(VDHF0 )) DEALLOCATE(VDHF0)
      IF (ALLOCATED(VDHF1 )) DEALLOCATE(VDHF1)

      IF (ALLOCATED(HDCVB0)) DEALLOCATE(HDCVB0)
      IF (ALLOCATED(HDCVB1)) DEALLOCATE(HDCVB1)
      IF (ALLOCATED(HDCS0 )) DEALLOCATE(HDCS0)
      IF (ALLOCATED(HDCS1 )) DEALLOCATE(HDCS1)

      IF (ALLOCATED(NGLALIST)) DEALLOCATE(NGLALIST)
      IF (ALLOCATED(NGPUMASK)) DEALLOCATE(NGPUMASK)

      RETURN
      END SUBROUTINE DEALDDH
