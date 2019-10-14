SUBROUTINE ETRANSINVHAD(YDGEOMETRY,YDGFL,YDGMV,YDML_GCONF,CDCONF,YDSP)

!**** *ETRANSINVHAD * - Inverse transforms - adjoint

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

!**   Interface.  CALL ETRANSINVHAD(CDCONF)
!     ---------- 

!     Explicit arguments :
!     --------------------
!        CDCONF     - configuration of work
!                     Current values in use for CDCONF(2:3): AA, GB

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25
!        C. Soci : 03-06-02 pruning
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O.Spaniel     Oct-2004 phasing for AL29
!        A.Bogatchev 15-04-2013 LADER => YOMDIMF
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL   , ONLY : TGFL
USE YOMGMV   , ONLY : TGMV
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE SPECTRAL_FIELDS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT):: YDML_GCONF
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP
!     ------------------------------------------------------------------
LOGICAL :: LLDERR,LLMODE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "etransinv_mdlad.intfb.h"
#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSINVHAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDDIMF=>YDML_GCONF%YRDIMF)
ASSOCIATE( &
 & GMV=>YDGMV%GMV, GMVS=>YDGMV%GMVS, &
 & LADER=>YDDIMF%LADER)
!     ------------------------------------------------------------------

LLDERR = LLE(CDCONF(2:2),'F') .AND. LADER 
LLMODE = (CDCONF(2:3)=='AA').OR.(CDCONF(2:3)=='GB')

IF(LLMODE) THEN
  CALL ETRANSINV_MDLAD(YDGEOMETRY,YDGMV,YDML_GCONF,PSPVOR=YDSP%VOR,PSPDIV=YDSP%DIV,PSPSP=YDSP%SP,PSPHV=YDSP%HV,&
   & PSPGFL=YDSP%GFL,PGMV=GMV,PGMVS=GMVS,PGFL=YDGFL%GFL,&
   & LDERR=LLDERR,PSPMEANU=YDSP%UB,PSPMEANV=YDSP%VB)
ELSE
  CALL ABOR1(' ETRANSINVHAD - CONFIGURATION NOT SUPPORTED ')
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ETRANSINVHAD',1,ZHOOK_HANDLE)
END SUBROUTINE ETRANSINVHAD
