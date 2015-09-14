SUBROUTINE DEALLT(YDDIM,YDMTRAJ,YDGMV,YDSURF)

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
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIM     , ONLY : TDIM
USE MTRAJ_MOD  , ONLY : MTRAJ
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGMV     , ONLY : TGMV
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMSP5   , ONLY : SPA5
USE TRAJECTORY_MOD, ONLY: DEALLOCATE_TRAJECTORY
USE DEALLOCATE_IF_ASSOCIATED_MOD, ONLY : DEALLOCATE_IF_ASSOCIATED
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, DEALLOCATE_SPEC

IMPLICIT NONE

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
TYPE(TSURF), INTENT(INOUT) :: YDSURF
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------


IF (LHOOK) CALL DR_HOOK('DEALLT',0,ZHOOK_HANDLE)

CALL DEALLOCATE_TRAJECTORY(YDDIM,YDGMV,YDMTRAJ%YRGMV5,YDSURF)
CALL DEALLOCATE_SPEC(SPA5)

IF(ALLOCATED(YDMTRAJ%YRGMV5%GMV_DEPART))  DEALLOCATE(YDMTRAJ%YRGMV5%GMV_DEPART)
IF(ALLOCATED(YDMTRAJ%YRGMV5%GMVS_DEPART)) DEALLOCATE(YDMTRAJ%YRGMV5%GMVS_DEPART)
IF(ALLOCATED(YDMTRAJ%YRGFL5%GFL_DEPART))  DEALLOCATE(YDMTRAJ%YRGFL5%GFL_DEPART)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DEALLT',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLT
