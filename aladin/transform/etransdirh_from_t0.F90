SUBROUTINE ETRANSDIRH_FROM_T0(YDGEOMETRY,YDGFL,YDGMV,CDCONF,KNFTHER,YDSP)

!**** *ETRANSDIRH_FROM_T0 * - Direct transforms for LAM model

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!**   Interface.  CALL ETRANSDIRH_FROM_T0
!     ----------

!     Explicit arguments :
!     --------------------
!        CDCONF     - configuration of work
!                     possible values: A, G or U

!     Externals.
!     ----------
!     ETRANSDIR_MDL - transforms for thr model

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25
!        Modified : 02-09-30 P. Smolikova (GPPAUX for d4 in NH)
!                   03-09-30 Y. Seity (phasing for AL27)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O.Spaniel     Oct-2004 AL29 Cleaning
!        R. El Khatib 18-Jul-2012 Fullpos move away
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL   , ONLY : TGFL
USE YOMGMV   , ONLY : TGMV
USE PARKIND1  ,ONLY : JPRB, JPIM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE SPECTRAL_FIELDS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE
TYPE(GEOMETRY), INTENT(IN) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
CHARACTER(LEN=1),INTENT(IN) :: CDCONF
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KNFTHER
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "etransdir_mdl_from_t0.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSDIRH_FROM_T0',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CALL ETRANSDIR_MDL_FROM_T0(YDGEOMETRY,YDGFL,YDGMV,CDCONF,KNFTHER,YDSP)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSDIRH_FROM_T0',1,ZHOOK_HANDLE)
END SUBROUTINE ETRANSDIRH_FROM_T0

