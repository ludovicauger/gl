SUBROUTINE ETRANSDIRHAD(YDGEOMETRY,YDGFL,YDGMV,YDML_GCONF,CDCONF,YDSP)

!**** *ETRANSDIRHAD * - Direct transforms adjoint. LAM model

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!**   Interface.  CALL ETRANSDIRHAD(CDCONF)
!     ---------- 

!     Explicit arguments :
!     --------------------
!        CDCONF     - configuration of work
!                     possible values: A, G or U

!     Externals.
!     ----------
!     TRANSDIR_MDLAD - transforms for the model   

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O.Spaniel     Oct-2004 phasing for AL29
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

IMPLICIT NONE
TYPE(GEOMETRY), INTENT(IN) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT):: YDML_GCONF
CHARACTER(LEN=1),INTENT(IN)  :: CDCONF
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP
REAL(KIND=JPRB)              :: ZHOOK_HANDLE

#include "etransdir_mdlad.intfb.h"
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSDIRHAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CALL ETRANSDIR_MDLAD(YDGEOMETRY,YDGFL,YDGMV,YDML_GCONF,CDCONF,YDSP)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSDIRHAD',1,ZHOOK_HANDLE)
END SUBROUTINE ETRANSDIRHAD
