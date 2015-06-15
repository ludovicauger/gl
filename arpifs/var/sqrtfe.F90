SUBROUTINE SQRTFE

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

!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMGEM   , ONLY : YRGEM
USE YOMJG    , ONLY : JB_STRUCT

!-----------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZFCE(YRDIM%NPROMA,JB_STRUCT%JB_DATA%NOFCEF)

INTEGER(KIND=JPIM) :: IENDC, ISTC, JK, JKGLO,JF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SQRTFE',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YRDIM%NPROMA, &
 & NGPTOT=>YRGEM%NGPTOT)
DO JKGLO=1,NGPTOT,NPROMA
  ISTC=1
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL SC2RDG (JB_STRUCT%JB_DATA%FCEBUF,JKGLO,ISTC,IENDC,ZFCE)
  DO JF=1,JB_STRUCT%JB_DATA%NOFCEF
    DO JK=ISTC,IENDC
      ZFCE(JK,JF)=SQRT(ZFCE(JK,JF))
    ENDDO
  ENDDO
  CALL SC2WRG (JB_STRUCT%JB_DATA%FCEBUF,JKGLO,ISTC,IENDC,ZFCE)
ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SQRTFE',1,ZHOOK_HANDLE)
END SUBROUTINE SQRTFE
