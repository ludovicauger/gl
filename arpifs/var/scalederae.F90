subroutine SCALEDERAE (pscale)
!
!*** *SCALEDERAE*
!
!   Purpose.
!   --------
!      To multiply the LCT of background/analysis/forecast
!      error in yomaneb by 'pscale'.
!
!   Interface.
!   ----------
!
!      CALL SCALEDERAE (...)
!
!   Externals.
!   ----------
!      SC2RDG
!      SC2WRG
!
!   Reference.
!   ----------
!
!   Author.
!   -------
!    Yann Michel, 2014, from scaleae
!
!   Modifications.
!   --------------
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMGEM   , ONLY : YRGEM
USE YOMVAR   , ONLY : NOANEF
USE YOMANEB  , ONLY : DERZANEBUF,DERMANEBUF,DERZMANEBUF

!-----------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(IN)    :: PSCALE 
REAL(KIND=JPRB) :: zane(YRDIM%NPROMA,NOANEF)

INTEGER(KIND=JPIM) :: iendc, istc, jk, jkglo, jf
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCALEDERAE',0,ZHOOK_HANDLE)

ASSOCIATE(NGPTOT=>YRGEM%NGPTOT, &
 & NPROMA=>YRDIM%NPROMA)
do jkglo=1,NGPTOT,NPROMA
  istc=1
  iendc=min(NPROMA,NGPTOT-jkglo+1)
  ! Buffer 1
  call SC2RDG (DERZANEBUF,jkglo,istc,iendc,zane)
  do jf=1,NOANEF
    do jk=istc,iendc
      zane(jk,jf)=pscale*zane(jk,jf)
    enddo
  enddo
  call SC2WRG (DERZANEBUF,jkglo,istc,iendc,zane)
  ! Buffer 2
  call SC2RDG (DERMANEBUF,jkglo,istc,iendc,zane)
  do jf=1,NOANEF
    do jk=istc,iendc
      zane(jk,jf)=pscale*zane(jk,jf)
    enddo
  enddo
  call SC2WRG (DERMANEBUF,jkglo,istc,iendc,zane)
  ! Buffer 3
  call SC2RDG (DERZMANEBUF,jkglo,istc,iendc,zane)
  do jf=1,NOANEF
    do jk=istc,iendc
      zane(jk,jf)=pscale*zane(jk,jf)
    enddo
  enddo
  call SC2WRG (DERZMANEBUF,jkglo,istc,iendc,zane)

enddo

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SCALEDERAE',1,ZHOOK_HANDLE)

end subroutine SCALEDERAE
