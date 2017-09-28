SUBROUTINE SU_GRIB_API(YDGEOMETRY,YDVAB,LDMCC04,YDFPUSERGEO)

!**** *SU_GRIB_API* - Routine to intitialize GRIB API usage

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SU_GRIB_API*

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments :  
!        --------------------

!     Method.  
!     -------  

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
!        Original : 15 May 2007

!     ------------------------------------------------------------------

USE TYPE_FPUSERGEO, ONLY : TFPUSERGEO
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMVERT  , ONLY : TVAB
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN) :: YDGEOMETRY
TYPE(TVAB),     INTENT(IN) :: YDVAB
LOGICAL         ,INTENT(IN)    :: LDMCC04
TYPE (TFPUSERGEO),  INTENT(IN), OPTIONAL :: YDFPUSERGEO

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "preset_grib_template.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SU_GRIB_API',0,ZHOOK_HANDLE)

CALL GSTATS(1977,0)

CALL PRESET_GRIB_TEMPLATE(YDGEOMETRY,YDVAB,LDMCC04,'GG',YDFPUSERGEO=YDFPUSERGEO)
CALL PRESET_GRIB_TEMPLATE(YDGEOMETRY,YDVAB,LDMCC04,'GG2',YDFPUSERGEO=YDFPUSERGEO)
CALL PRESET_GRIB_TEMPLATE(YDGEOMETRY,YDVAB,LDMCC04,'GG_ML',YDFPUSERGEO=YDFPUSERGEO)
CALL PRESET_GRIB_TEMPLATE(YDGEOMETRY,YDVAB,LDMCC04,'SH',YDFPUSERGEO=YDFPUSERGEO)
CALL PRESET_GRIB_TEMPLATE(YDGEOMETRY,YDVAB,LDMCC04,'SH_ML',YDFPUSERGEO=YDFPUSERGEO)
CALL GSTATS(1977,1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU_GRIB_API',1,ZHOOK_HANDLE)
END SUBROUTINE SU_GRIB_API
