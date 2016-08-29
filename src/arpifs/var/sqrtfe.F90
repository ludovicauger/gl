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


!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SQRTFE',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NGPTOT=>YDGEM%NGPTOT)
DO JKGLO=1,NGPTOT,NPROMA
  ISTC=1
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  ZFCE = YD_JB_STRUCT%JB_DATA%FCEBUF (:, :, 1+(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA)
  DO JF=1,YD_JB_STRUCT%JB_DATA%NOFCEF
    DO JK=ISTC,IENDC
      ZFCE(JK,JF)=SQRT(ZFCE(JK,JF))
    ENDDO
  ENDDO
  YD_JB_STRUCT%JB_DATA%FCEBUF (:, :, 1+(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA) = ZFCE

ENDDO

YD_JB_STRUCT%JB_DATA%LFILLED_FCEBUF = .TRUE.

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SQRTFE',1,ZHOOK_HANDLE)
END SUBROUTINE SQRTFE

