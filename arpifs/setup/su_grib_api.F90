SUBROUTINE SU_GRIB_API(YDGEOMETRY,YDMCC,YDFPUSERGEO)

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

USE YOMMCC        , ONLY : TMCC
USE TYPE_FPUSERGEO, ONLY : TFPUSERGEO
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN) :: YDGEOMETRY
TYPE(TMCC)     ,INTENT(INOUT):: YDMCC
TYPE (TFPUSERGEO),  INTENT(IN), OPTIONAL :: YDFPUSERGEO

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "preset_grib_template.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SU_GRIB_API',0,ZHOOK_HANDLE)

CALL GSTATS(1977,0)

CALL PRESET_GRIB_TEMPLATE(YDGEOMETRY,YDMCC,'GG',YDFPUSERGEO=YDFPUSERGEO)
CALL PRESET_GRIB_TEMPLATE(YDGEOMETRY,YDMCC,'GG2',YDFPUSERGEO=YDFPUSERGEO)
CALL PRESET_GRIB_TEMPLATE(YDGEOMETRY,YDMCC,'GG_ML',YDFPUSERGEO=YDFPUSERGEO)
CALL PRESET_GRIB_TEMPLATE(YDGEOMETRY,YDMCC,'SH',YDFPUSERGEO=YDFPUSERGEO)
CALL PRESET_GRIB_TEMPLATE(YDGEOMETRY,YDMCC,'SH_ML',YDFPUSERGEO=YDFPUSERGEO)
CALL GSTATS(1977,1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU_GRIB_API',1,ZHOOK_HANDLE)
END SUBROUTINE SU_GRIB_API
