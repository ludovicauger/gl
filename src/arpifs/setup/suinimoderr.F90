SUBROUTINE SUINIMODERR

!   Purpose.
!   --------
!     Initialise model error variables from file.

!   Author.
!   -------
!     Y. Tremolet

!   Modifications.
!   --------------
!     Original   09-Jul-2004
! ------------------------------------------------------------------

USE PARKIND1,ONLY: JPRB, JPIM
USE YOMHOOK ,ONLY: LHOOK, DR_HOOK
USE YOMLUN , ONLY: NULOUT
USE YOMCT0 , ONLY: LIFSMIN, LIFSTRAJ
USE YOMVAR , ONLY: NUPTRA
USE MODEL_ERROR, ONLY: NTYPE_MODERR, NDIM_MODERR, GPMODERR, GPFGMODERR
USE GRIDPOINT_FIELDS

IMPLICIT NONE
INTEGER(KIND=JPIM) :: jj
CHARACTER(LEN=14) :: clfile
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "rdmoderr.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUINIMODERR',0,ZHOOK_HANDLE)

IF (LIFSTRAJ) THEN
  IF (NTYPE_MODERR/=1) THEN
    DO jj=1,NDIM_MODERR
      clfile(1:14)='spmoderrfgXXYY'
      WRITE(clfile(11:12),'(I2.2)')NUPTRA
      write(clfile(13:14),'(I2.2)')jj
      write(nulout,*)'SUINIMODERR: Reading model error from ',clfile
      CALL RDMODERR(clfile,GPMODERR(jj))
    ENDDO
  ENDIF

ELSEIF (LIFSMIN) THEN
  DO jj=1,NDIM_MODERR
    GPMODERR(jj)=GPFGMODERR(jj)
  ENDDO

ELSE  ! Forecast
  IF (NTYPE_MODERR/=1) THEN
    DO jj=1,NDIM_MODERR
      clfile(1:14)='spmoderror_YYY'
      write(clfile(12:14),'(I3.3)')jj
      write(nulout,*)'SUINIMODERR: Reading model error from ',clfile
      CALL RDMODERR(clfile,GPMODERR(jj))
    ENDDO
  ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK('SUINIMODERR',1,ZHOOK_HANDLE)
END SUBROUTINE SUINIMODERR
