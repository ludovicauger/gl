MODULE FULLPOS_OOPS_MOD

USE PARKIND1,      ONLY : JPIM, JPRB
USE YOMHOOK,       ONLY : LHOOK, DR_HOOK
USE FIELDS_MOD,    ONLY : FIELDS
USE GEOMETRY_MOD,  ONLY : GEOMETRY
USE YOMCT0,        ONLY : LARPEGEF
USE YOMLUN,        ONLY : NULOUT
USE YOMIO_SERV,    ONLY : IO_SERV_C001

IMPLICIT NONE

PRIVATE

PUBLIC :: FP_ATTR, FP_SETUP, FP_PROCESS, FP_DELETE

! ------------------------------------------------------------------------------

TYPE :: FP_ATTR
  INTEGER(KIND=JPIM)   :: FOO
  ! TODO: put here buffers for fullpos computation
END TYPE FP_ATTR

!-----------------------------------------------------------------------
CONTAINS
!-----------------------------------------------------------------------

SUBROUTINE FP_SETUP(YDMODEL,SELF,YDGEOMETRY)

USE TYPE_MODEL , ONLY : MODEL
TYPE(MODEL)        ,INTENT(INOUT) :: YDMODEL
TYPE(FP_ATTR),      INTENT(INOUT) :: SELF
TYPE(GEOMETRY),     INTENT(IN)    :: YDGEOMETRY

REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER (LEN = 35) ::  CLINE

! ------------------------------------------------------------------

#include "sufpc.intfb.h"
#include "subfpos.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FULLPOS_OOPS_MOD:FP_SETUP',0,ZHOOK_HANDLE)

CLINE=' '
!*    Initialize full post processing (scientif. and techn. options)
WRITE(NULOUT,*) '------ Set up F-post processing options ',CLINE
CALL SUFPC(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,YDMODEL%YRML_PHY_MF%YRPHY)

WRITE(NULOUT,*) '- Set up F-post processing, bundled part',CLINE
CALL SUBFPOS(YDGEOMETRY,YDMODEL)

IF (LHOOK) CALL DR_HOOK('FULLPOS_OOPS_MOD:FP_SETUP',1,ZHOOK_HANDLE)

END SUBROUTINE FP_SETUP

!-----------------------------------------------------------------------

SUBROUTINE FP_PROCESS(YDMODEL,SELF,YDFIELDS,YDGEOMETRY,PTIME,KSTEP,KSTOP)

USE TYPE_MODEL , ONLY : MODEL
TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL
TYPE(FP_ATTR)      , INTENT(INOUT) :: SELF
TYPE(FIELDS)       , INTENT(INOUT) :: YDFIELDS
TYPE(GEOMETRY)     , INTENT(INOUT) :: YDGEOMETRY
REAL(KIND=JPRB)    , INTENT(IN) :: PTIME
INTEGER(KIND=JPIM) , INTENT(IN) :: KSTEP
INTEGER(KIND=JPIM) , INTENT(IN) :: KSTOP

REAL(KIND=JPRB)      :: ZHOOK_HANDLE

! ------------------------------------------------------------------

#include "fullpos_drv.intfb.h"
#include "gribioflush.intfb.h"
#include "sigpost.intfb.h"
#include "fpwrncf.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FULLPOS_OOPS_MOD:FP_PROCESS',0,ZHOOK_HANDLE)

CALL FULLPOS_DRV(YDGEOMETRY,YDFIELDS,YDMODEL,PTIME,KSTEP,KSTOP,KFPLAG=0,LDSPECTRAL=.FALSE.)

! Signal events for completion of post_processing
IF(IO_SERV_C001%NPROC_IO == 0) THEN
  IF (.NOT.LARPEGEF) THEN
    CALL GRIBIOFLUSH
  ENDIF
  CALL SIGPOST(INT(PTIME))
ENDIF
IF (LARPEGEF) THEN
  CALL FPWRNCF(YDMODEL%YRML_GCONF%YRRIP,KSTEP=KSTEP)
ENDIF

IF (LHOOK) CALL DR_HOOK('FULLPOS_OOPS_MOD:FP_PROCESS',1,ZHOOK_HANDLE)

END SUBROUTINE FP_PROCESS

!-----------------------------------------------------------------------

SUBROUTINE FP_DELETE(SELF)

TYPE(FP_ATTR),      INTENT(INOUT) :: SELF

REAL(KIND=JPRB)      :: ZHOOK_HANDLE

! ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FULLPOS_OOPS_MOD:FP_DELETE',0,ZHOOK_HANDLE)

! TODO: Free memory in self

IF (LHOOK) CALL DR_HOOK('FULLPOS_OOPS_MOD:FP_DELETE',1,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

END SUBROUTINE FP_DELETE

! ------------------------------------------------------------------------------

END MODULE FULLPOS_OOPS_MOD
