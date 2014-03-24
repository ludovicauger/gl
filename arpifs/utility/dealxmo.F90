SUBROUTINE DEALXMO

!**** *DEALXMO* - Deallocate GMV,GMVS,GFL,GFLSLP,GFLPT,GFLPC

!     Purpose.
!     -------
!           Deallocate GMV,GMVS,GFL,GFLSLP,GFLPT,GFLPC

!**   Interface.
!**   ---------
!**         DEALXMO is called from routine CNT1

!     Author.
!     -------
!        J. HAGUE *ECMWF*

!     Modifications.
!     --------------
!        Original :  07-Dec-2004
!     M. Fisher      07-March-2012 Use DEALLOCATE_IF_ASSOCIATED
!     T. Wilhelmsson 27-Sept-2013 Use DEALLO_GMV and DEALLO_GFL
!     T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!------------------------------------------------------


USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMGMV   , ONLY : DEALLO_YOMGMV
USE YOMGFL   , ONLY : DEALLO_YOMGFL
IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('DEALXMO',0,ZHOOK_HANDLE)

CALL DEALLO_YOMGMV
CALL DEALLO_YOMGFL

IF (LHOOK) CALL DR_HOOK('DEALXMO',1,ZHOOK_HANDLE)
END SUBROUTINE DEALXMO

