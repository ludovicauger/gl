SUBROUTINE SCALEDERAE(YDGEOMETRY,PSCALE)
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

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMVAR   , ONLY : NOANEF
USE YOMANEB  , ONLY : DERZANEBUF,DERMANEBUF,DERZMANEBUF

!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSCALE 
REAL(KIND=JPRB) :: ZANE(YDGEOMETRY%YRDIM%NPROMA,NOANEF)

INTEGER(KIND=JPIM) :: IENDC, ISTC, JK, JKGLO, JF
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SCALEDERAE',0,ZHOOK_HANDLE)

ASSOCIATE(NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT, &
 & NPROMA=>YDGEOMETRY%YRDIM%NPROMA)
DO JKGLO=1,NGPTOT,NPROMA
  ISTC=1
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  ! Buffer 1
  ZANE = DERZANEBUF (:, :, 1+(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA)

  DO JF=1,NOANEF
    DO JK=ISTC,IENDC
      ZANE(JK,JF)=PSCALE*ZANE(JK,JF)
    ENDDO
  ENDDO
  DERZANEBUF (:, :, 1+(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA) = ZANE

  ! Buffer 2
  ZANE = DERMANEBUF (:, :, 1+(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA)

  DO JF=1,NOANEF
    DO JK=ISTC,IENDC
      ZANE(JK,JF)=PSCALE*ZANE(JK,JF)
    ENDDO
  ENDDO
  DERMANEBUF (:, :, 1+(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA) = ZANE

  ! Buffer 3
  ZANE = DERZMANEBUF (:, :, 1+(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA)

  DO JF=1,NOANEF
    DO JK=ISTC,IENDC
      ZANE(JK,JF)=PSCALE*ZANE(JK,JF)
    ENDDO
  ENDDO
  DERZMANEBUF (:, :, 1+(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA) = ZANE


ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SCALEDERAE',1,ZHOOK_HANDLE)

END SUBROUTINE SCALEDERAE
