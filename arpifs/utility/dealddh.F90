SUBROUTINE DEALDDH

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
!      R. El Khatib *METEO-FRANCE*
!      Original : 95-09-28

!     Modifications.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMMDDH  , ONLY : YRMDDH
USE YOMPADDH , ONLY : NGLALIST ,NGPUMASK
USE YOMTDDH  , ONLY : HDCVB0   ,HDCVB1   ,HDCS0    ,HDCS1

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DEALDDH',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

IF (ALLOCATED(YRMDDH%NDDHLA)) DEALLOCATE(YRMDDH%NDDHLA)
IF (ALLOCATED(YRMDDH%NLRDDH)) DEALLOCATE(YRMDDH%NLRDDH)
IF (ALLOCATED(YRMDDH%NLXDDH)) DEALLOCATE(YRMDDH%NLXDDH)
IF (ALLOCATED(YRMDDH%HDSFLA)) DEALLOCATE(YRMDDH%HDSFLA)
IF (ALLOCATED(YRMDDH%NDDHPU)) DEALLOCATE(YRMDDH%NDDHPU)
IF (ALLOCATED(YRMDDH%NURDDH)) DEALLOCATE(YRMDDH%NURDDH)
IF (ALLOCATED(YRMDDH%NUXDDH)) DEALLOCATE(YRMDDH%NUXDDH)
IF (ALLOCATED(YRMDDH%HDSFDU)) DEALLOCATE(YRMDDH%HDSFDU)
IF (ALLOCATED(YRMDDH%NDDHI )) DEALLOCATE(YRMDDH%NDDHI)
IF (ALLOCATED(YRMDDH%HDSF  )) DEALLOCATE(YRMDDH%HDSF)

IF (ALLOCATED(HDCVB0)) DEALLOCATE(HDCVB0)
IF (ALLOCATED(HDCVB1)) DEALLOCATE(HDCVB1)
IF (ALLOCATED(HDCS0 )) DEALLOCATE(HDCS0)
IF (ALLOCATED(HDCS1 )) DEALLOCATE(HDCS1)

IF (ALLOCATED(NGLALIST)) DEALLOCATE(NGLALIST)
IF (ALLOCATED(NGPUMASK)) DEALLOCATE(NGPUMASK)

IF (LHOOK) CALL DR_HOOK('DEALDDH',1,ZHOOK_HANDLE)
END SUBROUTINE DEALDDH
