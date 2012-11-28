SUBROUTINE RMGLOBSTAB(YDG)
!****-------------------------------------------------------------------
!**** *RMGLOBSTAB* - destroy global obs tables needed for message
!****                passing of obs. eq.
!****-------------------------------------------------------------------

!     Author.
!     -------
!        Alan Geer  *ECMWF* (copied out of DEALLO)
!      Original   : 14-Nov-2012

!     Modifications.
!     --------------

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMGLOBS  ,ONLY : TGLOBS
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TGLOBS), INTENT(INOUT) :: YDG

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RMGLOBSTAB',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

DEALLOCATE(YDG%NOBSSEND)
DEALLOCATE(YDG%NOBSRECV)
DEALLOCATE(YDG%NSTASEND)
DEALLOCATE(YDG%NSTARECV)
DEALLOCATE(YDG%NOBSSENDAD)
DEALLOCATE(YDG%NOBSRECVAD)
DEALLOCATE(YDG%NSTASENDAD)
DEALLOCATE(YDG%NSTARECVAD)
DEALLOCATE(YDG%MAPSENDOBS)
DEALLOCATE(YDG%MAPRECVOBSAD)
DEALLOCATE(YDG%RLATSEND)
DEALLOCATE(YDG%RLONSEND)
DEALLOCATE(YDG%NTYPSEND)
DEALLOCATE(YDG%NRETSEND)
DEALLOCATE(YDG%NCHSEND)
DEALLOCATE(YDG%RLATRECVAD)
DEALLOCATE(YDG%RLONRECVAD)
DEALLOCATE(YDG%NTYPRECVAD)
DEALLOCATE(YDG%NGLOBKEYAD)
DEALLOCATE(YDG%NLOCSENDAD)

IF (LHOOK) CALL DR_HOOK('RMGLOBSTAB',1,ZHOOK_HANDLE)
END SUBROUTINE RMGLOBSTAB
