SUBROUTINE WRMODERR

!   Purpose.
!   --------
!     Save model error control variable in GRIB format.

!   Author.
!   -------
!     Y. Tremolet

!   Modifications.
!   --------------
!     Original   03-01-16
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!        Y.Tremolet    18-Mar-2004 Re-write
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMLUN  , ONLY: NULOUT
USE YOMVAR  , ONLY: NUPTRA
USE YOMDYN  , ONLY: TSTEP
USE MODEL_ERROR, ONLY: NSERR, NVE3D, NVE2D, NGRBMERRCV, LMODFORC, &
                     & SPMODERR, GPMODERR, SPMODERRFG, GPMODERRFG
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE
CHARACTER(LEN=10) :: CLFILE
TYPE(spectral_field) :: YLSPEC, YLSPFG
REAL(KIND=JPRB) :: zh, ZHOOK_HANDLE

#include "spgp2spec.intfb.h"
#include "write_spec_grib.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRMODERR',0,ZHOOK_HANDLE)

CLFILE(1:10)='spmoderr00'
WRITE(CLFILE(9:10),'(I2.2)')NUPTRA

CALL ALLOCATE_SPEC(YLSPEC,NSERR,0,NVE3D,NVE2D,0,NGRBMERRCV)

CALL SPGP2SPEC(SPMODERR,GPMODERR,YLSPEC)

! Always write out the full model error.
IF (NUPTRA>0) THEN
  CALL ALLOCATE_SPEC(YLSPFG,NSERR,0,NVE3D,NVE2D,0,NGRBMERRCV)
  CALL SPGP2SPEC(SPMODERRFG,GPMODERRFG,YLSPFG)
  YLSPEC%sp2d=YLSPEC%sp2d+YLSPFG%sp2d
  YLSPEC%sp3d=YLSPEC%sp3d+YLSPFG%sp3d
  CALL DEALLOCATE_SPEC(YLSPFG)
ENDIF

! SQRTQIN is producing time-step dependant model error.
! It has to be re-normalised to 1 hour error.
IF (LMODFORC) THEN
  zh=3600.0/TSTEP
  YLSPEC%sp2d=zh*YLSPEC%sp2d
  YLSPEC%sp3d=zh*YLSPEC%sp3d
ENDIF

write(nulout,*)'WRMODERR: norm MODERR per hour'
CALL SPECTRAL_NORM(YLSPEC,'WRMODERR')

write(nulout,*)'WRMODERR: Writing model error to file ',CLFILE
CALL WRITE_SPEC_GRIB(CLFILE,YLSPEC)

CALL DEALLOCATE_SPEC(YLSPEC)

IF (LHOOK) CALL DR_HOOK('WRMODERR',1,ZHOOK_HANDLE)
END SUBROUTINE WRMODERR
