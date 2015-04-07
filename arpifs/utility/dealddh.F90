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
USE YOMPADDH , ONLY : YRPADDH
USE YOMTDDH  , ONLY : YRTDDH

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

IF (ALLOCATED(YRTDDH%HDCVB0)) DEALLOCATE(YRTDDH%HDCVB0)
IF (ALLOCATED(YRTDDH%HDCVB1)) DEALLOCATE(YRTDDH%HDCVB1)
IF (ALLOCATED(YRTDDH%HDCS0 )) DEALLOCATE(YRTDDH%HDCS0)
IF (ALLOCATED(YRTDDH%HDCS1 )) DEALLOCATE(YRTDDH%HDCS1)

IF (ALLOCATED(YRPADDH%NGLALIST)) DEALLOCATE(YRPADDH%NGLALIST)
IF (ALLOCATED(YRPADDH%NGPUMASK)) DEALLOCATE(YRPADDH%NGPUMASK)

IF (LHOOK) CALL DR_HOOK('DEALDDH',1,ZHOOK_HANDLE)
END SUBROUTINE DEALDDH
