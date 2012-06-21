SUBROUTINE WRMODERR(YDVAZX)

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
! ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN, ONLY: NULOUT
USE YOMVAR, ONLY: NUPTRA
USE YOMDYN, ONLY: TSTEP
USE MODEL_ERROR, ONLY: LQEQB, SPMODERR
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS

IMPLICIT NONE
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZX 
CHARACTER(LEN=10) :: CL_CFILE
REAL(KIND=JPRB) :: zz, zh
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "chavarin.intfb.h"
#include "cvarmerrin.intfb.h"
#include "write_spec_grib.intfb.h"

IF (LHOOK) CALL DR_HOOK('WRMODERR',0,ZHOOK_HANDLE)
CL_CFILE(1:10)='spmoderr00'
WRITE(CL_CFILE(9:10),'(I2.2)')NUPTRA

IF (YDVAZX%lmoderr) THEN
  IF (LQEQB) THEN
    CALL CHAVARIN(YDVAZX)
  ELSE
    SPMODERR=YDVAZX%moderr(:)
  ENDIF
  CALL cvarmerrin(SPMODERR)

  zz=SPECTRAL_NORM(SPMODERR)
  write(nulout,*)'WRMODERR, norm SPMODERR=',zz

  zh=3600.0/TSTEP
  SPMODERR%sp2d(:,:)=zh*SPMODERR%sp2d(:,:)
  SPMODERR%sp3d(:,:,:)=zh*SPMODERR%sp3d(:,:,:)

  zz=SPECTRAL_NORM(SPMODERR)
  write(nulout,*)'WRMODERR, norm SPMODERR=',zz

  write(nulout,*)'Writing model error to file ',CL_CFILE
  CALL WRITE_SPEC_GRIB(CL_CFILE,SPMODERR)
ENDIF

IF (LHOOK) CALL DR_HOOK('WRMODERR',1,ZHOOK_HANDLE)
END SUBROUTINE WRMODERR
