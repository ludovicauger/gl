SUBROUTINE SCALEAE(YDGEOMETRY,PSCALE)

!*** *SCALEAE*

!   Purpose.
!   --------
!      To multiply the variances of background/analysis/forecast
!      error in yomaneb by 'pscale'.

!   Interface.
!   ----------

!      CALL SCALEAE (...)

!   Externals.
!   ----------
!      SC2RDG
!      SC2WRG

!   Reference.
!   ----------

!   Author.
!   -------
!    Mike Fisher *ECMWF*  96-03-28

!   Modifications.
!   --------------
!    M.Hamrud      01-Oct-2003 CY28 Cleaning
!    M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!    O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMVAR   , ONLY : NOANEF
USE YOMANEB  , ONLY : ANEBUF

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSCALE 
REAL(KIND=JPRB) :: ZANE(YDGEOMETRY%YRDIM%NPROMA,NOANEF)

INTEGER(KIND=JPIM) :: IENDC, ISTC, JK, JKGLO, JF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SCALEAE',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NGPTOT=>YDGEM%NGPTOT)
DO JKGLO=1,NGPTOT,NPROMA
  ISTC=1
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL SC2RDG(YDGEOMETRY%YRDIM,ANEBUF,JKGLO,ISTC,IENDC,ZANE)
  DO JF=1,NOANEF
    DO JK=ISTC,IENDC
      ZANE(JK,JF)=PSCALE*ZANE(JK,JF)
    ENDDO
  ENDDO
  CALL SC2WRG(YDGEOMETRY%YRDIM,ANEBUF,JKGLO,ISTC,IENDC,ZANE)
ENDDO

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SCALEAE',1,ZHOOK_HANDLE)
END SUBROUTINE SCALEAE
