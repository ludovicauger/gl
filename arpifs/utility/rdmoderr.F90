SUBROUTINE RDMODERR(CDFILE,YDGPERR)

!   Purpose.
!   --------
!     Read model error control variable in GRIB format.

!   Author.
!   -------
!     Y. Tremolet

!   Modifications.
!   --------------
!     Original   03-01-16
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Y.Tremolet    18-Mar-2004 Re-write
! ------------------------------------------------------------------

USE PARKIND1,ONLY: JPRB
USE YOMHOOK ,ONLY: LHOOK, DR_HOOK
USE YOMDYN , ONLY: TSTEP
USE MODEL_ERROR, ONLY: TSTEP_ERR, LSCALERR, SPMODERR
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE
CHARACTER(LEN=*), INTENT(IN) :: CDFILE
TYPE(gridpoint_field) , INTENT(INOUT) :: YDGPERR

REAL(KIND=JPRB) :: zh, ZHOOK_HANDLE

#include "read_spec_grib.intfb.h"
#include "spec2grid.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RDMODERR',0,ZHOOK_HANDLE)

CALL READ_SPEC_GRIB(CDFILE,SPMODERR)

! Model error is per hour in file. It might have to be converted
! to be per time-step.
IF (LSCALERR) THEN
  IF (TSTEP_ERR/=0.0_JPRB) THEN
    zh = TSTEP_ERR/3600.0_JPRB
  ELSE
    zh = TSTEP/3600.0_JPRB
  ENDIF
  CALL SELF_MUL(SPMODERR,zh)
ENDIF

CALL SPECTRAL_NORM_LEVS(SPMODERR,'RDMODERR')
CALL SPEC2GRID(SPMODERR,YDGPERR)

IF (LHOOK) CALL DR_HOOK('RDMODERR',1,ZHOOK_HANDLE)
END SUBROUTINE RDMODERR
