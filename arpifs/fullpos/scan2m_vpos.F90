SUBROUTINE SCAN2M_VPOS(LDHPOS,YDVAB,YDGEOMETRY,YDGMV,YDGFL,YDSURF,YDXFU,KCUFNR,PMCUFGP,YDML_GCONF,YDDYN,YDML_PHY_MF,CDCONF,PAUX)

!****-------------------------------------------------------------------
!**** *SCAN2M_VPOS* - Fullpos grid-point space computations
!****-------------------------------------------------------------------
!     Purpose.   post-processing in grid-point space
!     --------   

!**   Interface.
!     ----------
!        *CALL* *SCAN2M_VPOS (..)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   See includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib *Meteo-France* 

! Modifications
! -------------
!   original 18-Jul-2012 from SCAN2M
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      R. El Khatib & D. Salmond Remove extra GSTATS calls.
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!-----------------------------------------------------------------------------

USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE MODEL_PHYSICS_MF_MOD , ONLY : MODEL_PHYSICS_MF_TYPE
USE YOMDYN       , ONLY : TDYN
USE YOMXFU       , ONLY : TXFU
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV   , ONLY : TGMV
USE YOMGFL   , ONLY : TGFL
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE TYPE_GFLFLDS, ONLY: TYPE_IGFLFLDD, TYPE_LGFLFLDD
USE TYPE_GMVS, ONLY : TYPE_T0
USE YOMFPDIM , ONLY : NFPAUXB
USE YOMVERT  , ONLY : TVAB

!     ------------------------------------------------------------------

IMPLICIT NONE

LOGICAL         ,INTENT(IN) :: LDHPOS
TYPE(TVAB)      , INTENT(IN)   :: YDVAB
TYPE(GEOMETRY)  ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV) ,INTENT(IN) :: YDGMV
TYPE(TGFL) ,INTENT(IN) :: YDGFL
TYPE(TSURF)  ,INTENT(IN) :: YDSURF
TYPE(TDYN)      ,INTENT(IN) :: YDDYN
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(IN):: YDML_GCONF
TYPE(MODEL_PHYSICS_MF_TYPE),INTENT(IN):: YDML_PHY_MF
TYPE(TXFU)      ,INTENT(IN)    :: YDXFU
INTEGER(KIND=JPIM), INTENT(IN) :: KCUFNR
REAL(KIND=JPRB), INTENT(IN)    :: PMCUFGP(YDGEOMETRY%YRDIM%NPROMA,KCUFNR,YDGEOMETRY%YRDIM%NGPBLKS)
CHARACTER(LEN=1),INTENT(IN)    :: CDCONF
REAL(KIND=JPRB), INTENT(OUT) :: PAUX(YDGEOMETRY%YRDIM%NPROMA,NFPAUXB,YDGEOMETRY%YRDIM%NGPBLKS)

!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: IBL, IEND1, IOFF, IST1, JKGLO

TYPE(TYPE_IGFLFLDD) :: YLIN_GFL
TYPE(TYPE_LGFLFLDD) :: YLGFL
TYPE(TYPE_T0)       :: YLIN_GMV

!     ------------------------------------------------------------------

#include "user_clock.h"

#include "ebipos.intfb.h"
#include "vpos.intfb.h"
#include "vpos_prep.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SCAN2M_VPOS',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YGFL=>YDML_GCONF%YGFL)
ASSOCIATE(NDIM=>YGFL%NDIM, &
 & NPROMA=>YDDIM%NPROMA, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & GFL=>YDGFL%GFL, &
 & GMV=>YDGMV%GMV, GMVS=>YDGMV%GMVS, NDIMGMV=>YDGMV%NDIMGMV, &
 & NDIMGMVS=>YDGMV%NDIMGMVS)

!*       2.    INITIAL GRIDPOINT COMPUTATIONS
!              ------------------------------

CALL VPOS_PREP(YDGMV,YGFL,YLIN_GFL,YLGFL,YLIN_GMV)

CALL GSTATS(1435,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,IBL,IOFF,IST1,IEND1)
DO JKGLO=1,NGPTOT,NPROMA
  IBL=(JKGLO-1)/NPROMA+1
  IOFF=JKGLO
  IST1=1
  IEND1=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL VPOS(LDHPOS,YDVAB,YDGEOMETRY,YDSURF,YDXFU,KCUFNR,PMCUFGP(:,:,IBL),YDML_GCONF,YDDYN,YDML_PHY_MF, &
   & IST1,IEND1,IOFF,NDIM,NDIMGMV,NDIMGMVS,CDCONF,YLIN_GFL,YLGFL, &
   & YLIN_GMV, GMV(:,:,:,IBL),GMVS(:,:,IBL),GFL(:,:,:,IBL),PAUX(:,:,IBL))
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1435,1)
IF (LELAM) THEN
  CALL EBIPOS(YDGEOMETRY)
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SCAN2M_VPOS',1,ZHOOK_HANDLE)
END SUBROUTINE SCAN2M_VPOS
