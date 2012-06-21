      SUBROUTINE DEALCAN


      USE YOMOBA   , ONLY : MUTILW
      USE YOMPM3B  , ONLY : QVALH    ,QVBH     ,NVERT
      USE QALORI   , ONLY : QCAGUE   ,QCAOBS
      USE QAGPSF   , ONLY : RT2M5    ,RH2M5    ,RU10M5   ,RV10M5   ,
     &            RSGHUM   ,RCAPER   ,RSGPHI   ,RSGSST   ,RH2HIS
      USE QAETZS   , ONLY : ETPZSOL  ,ETAZSOL
      USE QACTAN   , ONLY : LINANA
      USE QAPDGU   , ONLY : NBPOINT  ,RMOY1    ,RMOY2    ,RMIN     ,
     &            RMAX     ,RPLACE
      USE QACVEG   , ONLY : RINCW    ,RBIAT    ,RBIAH

#ifdef DOC

!**** *DEALCAN* - Deallocate space for analysis grid and diagnostic fields.

!     Purpose.
!     --------
!           Deallocate space for analysis grid and diagnostic fields.

!**   Interface.
!     ----------
!        *CALL* *DEALCAN*

!     Explicit arguments :  None
!     --------------------
!        Called by FREEMEM

!     Implicit arguments :
!     --------------------
!        Pointers of comdecks

!     Method.
!     -------
!        Extraction from SUALCAN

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


!     ------------------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

      IF (ALLOCATED(QCAOBS )) DEALLOCATE(QCAOBS )
      IF (ALLOCATED(QCAGUE )) DEALLOCATE(QCAGUE )
      IF (ALLOCATED(RT2M5  )) DEALLOCATE(RT2M5  )
      IF (ALLOCATED(RH2M5  )) DEALLOCATE(RH2M5  )
      IF (ALLOCATED(RU10M5 )) DEALLOCATE(RU10M5 )
      IF (ALLOCATED(RV10M5 )) DEALLOCATE(RV10M5 )
      IF (ALLOCATED(ETPZSOL)) DEALLOCATE(ETPZSOL)
      IF (ALLOCATED(ETAZSOL)) DEALLOCATE(ETAZSOL)
      IF (ALLOCATED(RSGSST )) DEALLOCATE(RSGSST )
      IF (ALLOCATED(RSGPHI )) DEALLOCATE(RSGPHI )
      IF (ALLOCATED(RSGHUM )) DEALLOCATE(RSGHUM )
      IF (ALLOCATED(RH2HIS )) DEALLOCATE(RH2HIS )
      IF (ALLOCATED(RCAPER )) DEALLOCATE(RCAPER )
      IF (ALLOCATED(LINANA )) DEALLOCATE(LINANA )
      IF (ALLOCATED(MUTILW )) DEALLOCATE(MUTILW )
      IF (ALLOCATED(NBPOINT)) DEALLOCATE(NBPOINT)
      IF (ALLOCATED(RMOY1  )) DEALLOCATE(RMOY1  )
      IF (ALLOCATED(RMOY2  )) DEALLOCATE(RMOY2  )
      IF (ALLOCATED(RMIN   )) DEALLOCATE(RMIN   )
      IF (ALLOCATED(RMAX   )) DEALLOCATE(RMAX   )
      IF (ALLOCATED(RPLACE )) DEALLOCATE(RPLACE )
      IF (ALLOCATED(NVERT  )) DEALLOCATE(NVERT  )
      IF (ALLOCATED(QVALH  )) DEALLOCATE(QVALH  )
      IF (ALLOCATED(QVBH   )) DEALLOCATE(QVBH   )
      IF (ALLOCATED(RBIAT  )) DEALLOCATE(RBIAT  )
      IF (ALLOCATED(RBIAH  )) DEALLOCATE(RBIAH  )
      IF (ALLOCATED(RINCW  )) DEALLOCATE(RINCW  )

      RETURN
      END SUBROUTINE DEALCAN
