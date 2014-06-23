SUBROUTINE DEALLT

!**** *DEALLT * - Release additional space for trajectory.

!     Purpose.
!     --------
!           Release space for the grid-point and spectral trajectory.

!**   Interface.
!     ----------
!        *CALL* *DEALLT*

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
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 88-05-19

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!     M. Fisher   7-March-2012 Use DEALLOCATE_IF_ASSOCIATED
!     F. Vana  28-Nov-2013 : Redesigned trajectory handling
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMSP5   , ONLY : SPA5
USE YOMGMV5  , ONLY : YRGMV5
USE YOMGFL5  , ONLY : YRGFL5
USE TRAJECTORY_MOD, ONLY: DEALLOCATE_TRAJECTORY
USE DEALLOCATE_IF_ASSOCIATED_MOD, ONLY : DEALLOCATE_IF_ASSOCIATED
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, DEALLOCATE_SPEC

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------


IF (LHOOK) CALL DR_HOOK('DEALLT',0,ZHOOK_HANDLE)

CALL DEALLOCATE_TRAJECTORY
CALL DEALLOCATE_SPEC(SPA5)

IF(ALLOCATED(YRGMV5%GMV_DEPART))  DEALLOCATE(YRGMV5%GMV_DEPART)
IF(ALLOCATED(YRGMV5%GMVS_DEPART)) DEALLOCATE(YRGMV5%GMVS_DEPART)
IF(ALLOCATED(YRGFL5%GFL_DEPART))  DEALLOCATE(YRGFL5%GFL_DEPART)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DEALLT',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLT
