SUBROUTINE WRVAPARAM(YDVAZX)

!   Purpose.
!   --------
!     Save estimated parameters.

!   Author.
!   -------
!     Y. Tremolet

!   Modifications.
!   --------------
!     Original   03-02-21
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN, ONLY: NULOUT, NULERR
USE YOMMSC, ONLY: NREALEN
USE YOMVAR, ONLY: NUPTRA
USE YOMMP , ONLY: MYPROC
USE ESTIM_PARAM, ONLY: EPARAMMN
USE CONTROL_VECTORS

IMPLICIT NONE
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YDVAZX 
CHARACTER(LEN=10) :: CL_CFILE
INTEGER(KIND=JPIM) :: iunit,ierr,ilen,ioproc,ii
REAL(KIND=JPRB), ALLOCATABLE :: ZZZ(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('WRVAPARAM',0,ZHOOK_HANDLE)
ioproc=1

IF (YDVAZX%NPARA>0) THEN
! Back to physical space
  ALLOCATE(ZZZ(YDVAZX%NPARA))
  DO ii=1,YDVAZX%NPARA
    ZZZ(ii) = YDVAZX%PARAMS(ii) * EPARAMMN(ii)
  ENDDO

  CL_CFILE(1:10)='vaparams00'
  WRITE(CL_CFILE(9:10),'(I2.2)')NUPTRA
  write(nulout,*)'Writing estimated parameters to file ',CL_CFILE
  
  IF (MYPROC==ioproc) THEN
    CALL PBOPEN(iunit,CL_CFILE,'w',ierr)
    IF (ierr /= 0) THEN
      write(nulerr,*) 'WRVAPARAM: PBOPEN returned error code ',ierr
      CALL ABOR1 ('WRVAPARAM: error in PBOPEN')
    ENDIF

    ilen=YDVAZX%NPARA * NREALEN
    CALL PBWRITE(iunit,ZZZ,ilen,ierr)
    IF (ierr < 0) THEN
      write(nulerr,*) 'WRVAPARAM: PBWRITE returned error code ',ierr
      CALL ABOR1 ('WRVAPARAM: error in PBWRITE')
    ENDIF

    CALL PBCLOSE(iunit,ierr)
    IF (ierr /= 0) THEN
      write(nulerr,*) 'WRVAPARAM: PBCLOSE returned error code ',ierr
      CALL ABOR1 ('WRVAPARAM: error in PBCLOSE')
    ENDIF
  ENDIF
  DEALLOCATE(ZZZ)
ENDIF

IF (LHOOK) CALL DR_HOOK('WRVAPARAM',1,ZHOOK_HANDLE)
END SUBROUTINE WRVAPARAM
