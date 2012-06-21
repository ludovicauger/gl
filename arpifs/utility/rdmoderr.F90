SUBROUTINE RDMODERR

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
USE YOMLUN , ONLY: NULOUT
USE YOMCT0 , ONLY: LIFSTRAJ, LIFSMIN
USE YOMVAR , ONLY: NUPTRA
USE YOMDYN , ONLY: TSTEP
USE MODEL_ERROR, ONLY: NSERR, NVE3D, NVE2D, NSERRIN, NGRBMERRCV, LMODFORC, &
                     & SPMODERR, GPMODERR, SPMODERRFG, GPMODERRFG
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE
CHARACTER(LEN=10) :: CLFILE
TYPE(spectral_field) :: YLSPIN, YLSPEC
REAL(KIND=JPRB) :: zh, ZHOOK_HANDLE

#include "read_spec_grib.intfb.h"
#include "spec2spgp.intfb.h"
#include "gridpoint_norm.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RDMODERR',0,ZHOOK_HANDLE)

IF (NSERRIN>0) THEN
  write(nulout,*)'RDMODERR: Model error input resolution=',NSERRIN
  CALL ALLOCATE_SPEC(YLSPIN,NSERRIN,0,NVE3D,NVE2D,0,NGRBMERRCV)
  CALL ALLOCATE_SPEC(YLSPEC,NSERR  ,0,NVE3D,NVE2D,0,NGRBMERRCV)

  IF ((LIFSMIN.OR.LIFSTRAJ).AND.(NUPTRA>0)) THEN
    CLFILE(1:10)='spmoderr00'
    WRITE(CLFILE(9:10),'(I2.2)')NUPTRA-1
  ELSE
    CLFILE(1:10)='spmoderror'
  ENDIF

  write(nulout,*)'RDMODERR: Reading model error from file ',CLFILE
  CALL READ_SPEC_GRIB(CLFILE,YLSPIN)

! Model error is per hour in file. It has to be converted
! to be per time-step.
  IF (LMODFORC) THEN
    zh = TSTEP/3600.0
    YLSPIN%sp2d=zh*YLSPIN%sp2d
    YLSPIN%sp3d=zh*YLSPIN%sp3d
  ENDIF

  YLSPEC=YLSPIN  ! This does the change of resolution if needed.

  CALL SPEC2SPGP(YLSPEC,SPMODERR,GPMODERR)

  CALL DEALLOCATE_SPEC(YLSPIN)
  CALL DEALLOCATE_SPEC(YLSPEC)
ELSE
  write(nulout,*)'RDMODERR: Model error is set to zero.'
  SPMODERR=0.0_JPRB
  GPMODERR=0.0_JPRB
ENDIF

write(nulout,*)'RDMODERR: Norms SPMODERR'
CALL SPECTRAL_NORM_LEVS(SPMODERR,'RDMODERR')
write(nulout,*)'RDMODERR: Norms GPMODERR'
CALL GRIDPOINT_NORM(GPMODERR)

IF (LIFSMIN) THEN
  SPMODERRFG=SPMODERR
  GPMODERRFG=GPMODERR
ENDIF

IF (LHOOK) CALL DR_HOOK('RDMODERR',1,ZHOOK_HANDLE)
END SUBROUTINE RDMODERR
