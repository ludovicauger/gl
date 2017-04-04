SUBROUTINE TRANSDIRH_FROM_T0_AD(YDGEOMETRY,YDGFL,YDGMV,YDML_GCONF,CDCONF,YDSP)

!**** *TRANSDIRH * - Direct transforms

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!     Explicit arguments :
!     --------------------
!        CDCONF     - configuration of work
!                     possible values: A, G or U

!     Externals.
!     ----------
!     TRANSDIR_MDL - transforms for thr model   

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25
!        Modified : 03-08-01 M.Hamrud - GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        R. El Khatib 18-Jul-2012 Fullpos move away
!     ------------------------------------------------------------------

USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL   , ONLY : TGFL
USE YOMGMV   , ONLY : TGMV
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
!USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE SPECTRAL_FIELDS_MOD

IMPLICIT NONE
TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGFL)          ,INTENT(INOUT) :: YDGFL
TYPE(TGMV)          ,INTENT(INOUT) :: YDGMV
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT):: YDML_GCONF
CHARACTER(LEN=1)    ,INTENT(IN)    :: CDCONF 
TYPE(SPECTRAL_FIELD),INTENT(INOUT) :: YDSP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

CHARACTER(LEN=1)   :: CLCONF='A' 

#include "transdir_mdl_from_t0_ad.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TRANSDIRH_FROM_T0_AD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CALL TRANSDIR_MDL_FROM_T0_AD(YDGEOMETRY,YDGFL,YDGMV,YDML_GCONF,CLCONF,YDSP)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TRANSDIRH_FROM_T0_AD',1,ZHOOK_HANDLE)
END SUBROUTINE TRANSDIRH_FROM_T0_AD

