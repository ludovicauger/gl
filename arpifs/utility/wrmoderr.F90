SUBROUTINE WRMODERR(PVAZX)

!   Purpose.
!   --------
!     Save model error control variable in GRIB format.
!
!   Author.
!   -------
!     Y. Tremolet
!
!   Modifications.
!   --------------
!     Original   03-01-16
! ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN, ONLY: NULOUT, NULERR
USE YOMVAR, ONLY: NUPTRA
USE YOMDYN, ONLY: TSTEP
USE MODEL_ERROR, ONLY: LQEQB, SPMODERR
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS

IMPLICIT NONE
TYPE(CONTROL_VECTOR), INTENT(INOUT) :: PVAZX
CHARACTER(LEN=10) :: cfile
REAL_B :: zz, zh

cfile(1:10)='spmoderr00'
WRITE(cfile(9:10),'(I2.2)')NUPTRA

IF (PVAZX%lmoderr) THEN
  IF (LQEQB) THEN
    CALL CHAVARIN(PVAZX)
  ELSE
    SPMODERR=PVAZX%moderr(:)
  ENDIF
  CALL cvarmerrin(SPMODERR)

  zz=SPECTRAL_NORM(SPMODERR)
  write(nulout,*)'WRMODERR, norm SPMODERR=',zz

  zh=3600.0/TSTEP
  SPMODERR%sp2d(:,:)=zh*SPMODERR%sp2d(:,:)
  SPMODERR%sp3d(:,:,:)=zh*SPMODERR%sp3d(:,:,:)

  zz=SPECTRAL_NORM(SPMODERR)
  write(nulout,*)'WRMODERR, norm SPMODERR=',zz

  write(nulout,*)'Writing model error to file ',cfile
  CALL WRITE_SPEC_GRIB(cfile,SPMODERR)
ENDIF

RETURN
END SUBROUTINE WRMODERR
