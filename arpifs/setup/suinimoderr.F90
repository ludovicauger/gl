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
USE MODEL_ERROR, ONLY: NCOMP_MODERR, SPMODERR, GPMODERR, &
                     & LFGMODERR, SPFGMODERR, GPFGMODERR
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE
INTEGER(KIND=JPIM) :: jj
CHARACTER(LEN=12) :: CLFILE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "rdmoderr.intfb.h"
#include "gridpoint_norm.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUINIMODERR',0,ZHOOK_HANDLE)

IF (LIFSTRAJ) THEN
  IF (NUPTRA==0) THEN
    IF (LFGMODERR) THEN
      DO jj=1,NCOMP_MODERR
        CLFILE(1:12)='spmoderrbgYY'
        write(CLFILE(11:12),'(I2.2)')jj
        write(nulout,*)'SUINIMODERR: Reading model error from ',CLFILE
        CALL RDMODERR(CLFILE,SPMODERR(jj),GPMODERR(jj))
      ENDDO
    ELSE
      write(nulout,*)'SUINIMODERR: Model error set to zero.'
      DO jj=1,NCOMP_MODERR
        SPMODERR(jj)=0.0_JPRB
        GPMODERR(jj)=0.0_JPRB
      ENDDO
    ENDIF
  ELSE
    DO jj=1,NCOMP_MODERR
      CLFILE(1:12)='spmoderrXXYY'
      WRITE(CLFILE( 9:10),'(I2.2)')NUPTRA-1
      write(CLFILE(11:12),'(I2.2)')jj
      write(nulout,*)'SUINIMODERR: Reading model error from ',CLFILE
      CALL RDMODERR(CLFILE,SPMODERR(jj),GPMODERR(jj))
    ENDDO
  ENDIF

ELSEIF (LIFSMIN) THEN
  DO jj=1,NCOMP_MODERR
    SPMODERR(jj)=SPFGMODERR(jj)
    GPMODERR(jj)=GPFGMODERR(jj)
  ENDDO

ELSE  ! Forecast
  DO jj=1,NCOMP_MODERR
    CLFILE(1:12)='spmoderrorYY'
    write(CLFILE(11:12),'(I2.2)')jj
    write(nulout,*)'SUINIMODERR: Reading model error from ',CLFILE
    CALL RDMODERR(CLFILE,SPMODERR(jj),GPMODERR(jj))
  ENDDO
ENDIF

DO jj=1,NCOMP_MODERR
  write(nulout,*)'SUINIMODERR: Norms Model Error Component',jj
  CALL SPECTRAL_NORM_LEVS(SPMODERR(jj),'MODERR')
  CALL GRIDPOINT_NORM(GPMODERR(jj),'SUINIMODERR: GPMODERR')
ENDDO

IF (LHOOK) CALL DR_HOOK('SUINIMODERR',1,ZHOOK_HANDLE)
END SUBROUTINE SUINIMODERR
