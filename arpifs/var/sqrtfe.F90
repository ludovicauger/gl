SUBROUTINE SQRTFE(YDGEOMETRY,YD_JB_STRUCT)

!*** *SQRTFE*

!   Purpose.
!   --------
!      To SQRT the variances of background error in yomfceb.

!   Interface.
!   ----------

!      CALL SQRTFE

!   Externals.
!   ----------
!      SC2RDG
!      SC2WRG

!   Reference.
!   ----------

!   Author.
!   -------
!      Mike Fisher *ECMWF*

!   Modifications.
!   --------------
!      Original   98-06-23
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMJG    , ONLY : TYPE_JB_STRUCT

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
TYPE(TYPE_JB_STRUCT), INTENT(INOUT) :: YD_JB_STRUCT

REAL(KIND=JPRB) :: ZFCE(YDGEOMETRY%YRDIM%NPROMA,YD_JB_STRUCT%JB_DATA%NOFCEF)

INTEGER(KIND=JPIM) :: IENDC, ISTC, JK, JKGLO,JF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SQRTFE',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NGPTOT=>YDGEM%NGPTOT)
DO JKGLO=1,NGPTOT,NPROMA
  ISTC=1
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL SC2RDG(YDGEOMETRY%YRDIM,YD_JB_STRUCT%JB_DATA%FCEBUF,JKGLO,ISTC,IENDC,ZFCE)
  DO JF=1,YD_JB_STRUCT%JB_DATA%NOFCEF
    DO JK=ISTC,IENDC
      ZFCE(JK,JF)=SQRT(ZFCE(JK,JF))
    ENDDO
  ENDDO
  CALL SC2WRG(YDGEOMETRY%YRDIM,YD_JB_STRUCT%JB_DATA%FCEBUF,JKGLO,ISTC,IENDC,ZFCE)
ENDDO

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SQRTFE',1,ZHOOK_HANDLE)
END SUBROUTINE SQRTFE
