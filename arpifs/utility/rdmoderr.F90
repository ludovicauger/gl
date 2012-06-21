SUBROUTINE RDMODERR(CDFILE,YDSPERR,YDGPERR)

!   Purpose.
!   --------
!     Read model error control variable in GRIB format.
!     This subroutine is not very efficient, it should get better
!     when we get proper GRIB headers, FDB, etc... for model error.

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
USE MODEL_ERROR, ONLY: NTYPE_MODERR, NSERR, NVE3D, NVE2D, NGRBMERRCV
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE
CHARACTER(LEN=*), INTENT(IN) :: CDFILE
TYPE(spectral_field) , INTENT(INOUT) :: YDSPERR
TYPE(gridpoint_field), INTENT(INOUT) :: YDGPERR

TYPE(spectral_field) :: YLSPEC
REAL(KIND=JPRB) :: zh, ZHOOK_HANDLE

#include "read_spec_grib.intfb.h"
#include "spec2spgp.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RDMODERR',0,ZHOOK_HANDLE)

CALL ALLOCATE_SPEC(YLSPEC,NSERR,0,NVE3D,NVE2D,0,NGRBMERRCV)

CALL READ_SPEC_GRIB(CDFILE,YLSPEC)

! Model error is per hour in file. It has to be converted
! to be per time-step.
IF (NTYPE_MODERR>=2) THEN
  zh = TSTEP/3600.0
  CALL SELF_MUL(YLSPEC,zh)
ENDIF

CALL SPEC2SPGP(YLSPEC,YDSPERR,YDGPERR)

CALL DEALLOCATE_SPEC(YLSPEC)

IF (LHOOK) CALL DR_HOOK('RDMODERR',1,ZHOOK_HANDLE)
END SUBROUTINE RDMODERR
