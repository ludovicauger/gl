SUBROUTINE SCALEDERAE (PSCALE)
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
REAL(KIND=JPRB) :: ZANE(YRDIM%NPROMA,NOANEF)

INTEGER(KIND=JPIM) :: IENDC, ISTC, JK, JKGLO, JF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCALEDERAE',0,ZHOOK_HANDLE)

ASSOCIATE(NGPTOT=>YRGEM%NGPTOT, &
 & NPROMA=>YRDIM%NPROMA)
DO JKGLO=1,NGPTOT,NPROMA
  ISTC=1
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  ! Buffer 1
  CALL SC2RDG (DERZANEBUF,JKGLO,ISTC,IENDC,ZANE)
  DO JF=1,NOANEF
    DO JK=ISTC,IENDC
      ZANE(JK,JF)=PSCALE*ZANE(JK,JF)
    ENDDO
  ENDDO
  CALL SC2WRG (DERZANEBUF,JKGLO,ISTC,IENDC,ZANE)
  ! Buffer 2
  CALL SC2RDG (DERMANEBUF,JKGLO,ISTC,IENDC,ZANE)
  DO JF=1,NOANEF
    DO JK=ISTC,IENDC
      ZANE(JK,JF)=PSCALE*ZANE(JK,JF)
    ENDDO
  ENDDO
  CALL SC2WRG (DERMANEBUF,JKGLO,ISTC,IENDC,ZANE)
  ! Buffer 3
  CALL SC2RDG (DERZMANEBUF,JKGLO,ISTC,IENDC,ZANE)
  DO JF=1,NOANEF
    DO JK=ISTC,IENDC
      ZANE(JK,JF)=PSCALE*ZANE(JK,JF)
    ENDDO
  ENDDO
  CALL SC2WRG (DERZMANEBUF,JKGLO,ISTC,IENDC,ZANE)

ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SCALEDERAE',1,ZHOOK_HANDLE)

END SUBROUTINE SCALEDERAE
