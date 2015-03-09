SUBROUTINE PREINTUVAD(KLEN,KHORIZ,YDGOM,YDGOM5)
!****  PREINTUVAD  - CONVERSION OF U,V FROM MODEL GRID AXES TO GEOGRAPHICAL AXES

!     A. MARY           2012/07/23       METEO-FRANCE
!      after section 2.2 of OBSHOR, moved here.

!     PURPOSE
!     -------

!        PREINT* PREPARES INTERPOLATION FOR ONE SET OF OBSERVATIONS.

!**   INTERFACE
!     ---------

!        CALL PREINTUVAD(KLEN,..)

!        WHERE KLEN   = Actual number of observations, this set
!              KHORIZ = Number of horizontal locations for 2D upper-air operators
!              KHORIZ = Number of horizontal locations for 2D upper-air operators 
            
!        PREINTUVAD IS CALLED ONLY IF NSTTYP>1 OR LELAM

!**   METHOD
!     ------

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     V. Guidard  24-Aug-2012  Adaptation to new GOM (after obshor)
!     A. Mary     02-Oct-2012  Phasing cy39
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDB
USE GOM_MOD  , ONLY : TYPE_GOM, GID, GOM_GET, GOM_SET

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KLEN
INTEGER(KIND=JPIM),INTENT(IN) :: KHORIZ
TYPE(TYPE_GOM) ,INTENT(INOUT) :: YDGOM
TYPE(TYPE_GOM) ,INTENT(INOUT) :: YDGOM5

INTEGER(KIND=JPIM)              :: JOBS, JLEV, JH
REAL(KIND=JPRB)                 :: ZEPS
INTEGER(KIND=JPIM)              :: IPOSM(KLEN)
REAL(KIND=JPRB)                 :: ZRAY(KHORIZ), ZDL2(KHORIZ), ZDM2(KHORIZ)
REAL(KIND=JPRB)                 :: ZGNORDL(KHORIZ), ZGNORDM(KHORIZ), ZUL(KHORIZ), ZVL(KHORIZ)
REAL(KIND=JPRB)                 :: ZU(YRDIMV%NFLEVG,KHORIZ), ZV(YRDIMV%NFLEVG,KHORIZ)
LOGICAL                         :: LLGOT_DL, LLGOT_DM, LLGOT_U, LLGOT_V

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "openmp_obs.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREINTUVAD',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG)
!     ------------------------------------------------------------------

ZEPS=1.E-8_JPRB

! Loop over obs
DO JOBS = 1 , KLEN
  IPOSM(JOBS) = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX)
  LLGOT_DL = GOM_GET(YDGOM5, IPOSM(JOBS), GID%GNORDL, ZGNORDL)
  LLGOT_DM = GOM_GET(YDGOM5, IPOSM(JOBS), GID%GNORDM, ZGNORDM)
  IF (LLGOT_DL .AND. LLGOT_DM) THEN

    ! ensure enough precision on the norm of compas(DL,DM)
    ! and that (DL**2+DM**2)=1
    DO JH = 1, KHORIZ
      ZRAY(JH)=SQRT(ZGNORDL(JH)**2 + ZGNORDM(JH)**2)
      IF (ZRAY(JH) < ZEPS*SQRT(2.0_JPRB)) THEN
        ZGNORDL(JH) = SIGN(ZEPS,ZGNORDL(JH))
        ZGNORDM(JH) = SIGN(ZEPS,ZGNORDM(JH))
      ENDIF
      ZRAY(JH)=MAX(ZRAY(JH),ZEPS*SQRT(2.0_JPRB))
      ZGNORDL(JH) = ZGNORDL(JH) / ZRAY(JH)
      ZGNORDM(JH) = ZGNORDM(JH) / ZRAY(JH)
    ENDDO
    LLGOT_DL = GOM_SET(YDGOM5, IPOSM(JOBS), GID%GNORDL, ZGNORDL)
    LLGOT_DM = GOM_SET(YDGOM5, IPOSM(JOBS), GID%GNORDM, ZGNORDM)

    ! convert (rotate) UL,VL
    LLGOT_U = GOM_GET(YDGOM, IPOSM(JOBS), GID%UL, ZUL)
    LLGOT_V = GOM_GET(YDGOM, IPOSM(JOBS), GID%VL, ZVL)
    IF (LLGOT_U .AND. LLGOT_V) THEN
      ZDL2(:) = ZUL(:) * ZGNORDM(:) + ZVL(:) * ZGNORDL(:)
      ZDM2(:) = - ZUL(:) * ZGNORDL(:) + ZVL(:) * ZGNORDM(:)
      ZUL(:) = ZDL2(:)
      ZVL(:) = ZDM2(:)
      LLGOT_U = GOM_SET(YDGOM, IPOSM(JOBS), GID%UL, ZUL)
      LLGOT_V = GOM_SET(YDGOM, IPOSM(JOBS), GID%VL, ZVL)
    ENDIF

    ! convert (rotate) U,V
    LLGOT_U = GOM_GET(YDGOM, IPOSM(JOBS), GID%U, ZU)
    LLGOT_V = GOM_GET(YDGOM, IPOSM(JOBS), GID%V, ZV)
    IF (LLGOT_U .AND. LLGOT_V) THEN
      DO JLEV = 1 , NFLEVG
        ZDL2(:) = ZU(JLEV,:) * ZGNORDM(:) + ZV(JLEV,:) * ZGNORDL(:)
        ZDM2(:) = - ZU(JLEV,:) * ZGNORDL(:) + ZV(JLEV,:) * ZGNORDM(:)
        ZU(JLEV,:)=ZDL2(:)
        ZV(JLEV,:)=ZDM2(:)
      ENDDO 
      LLGOT_U = GOM_SET(YDGOM, IPOSM(JOBS), GID%U, ZU)
      LLGOT_V = GOM_SET(YDGOM, IPOSM(JOBS), GID%V, ZV)
    ENDIF
  ELSE
    CALL ABOR1('PREINTUVAD : GOM COMPAS(GNORDL,GNORDM) IS NOT ACCESSIBLE !')
  ENDIF
ENDDO
    
!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('PREINTUVAD',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE PREINTUVAD
