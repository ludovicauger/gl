SUBROUTINE WRVAPARAM(PVAZX)

!   Purpose.
!   --------
!     Save estimated parameters.
!
!   Author.
!   -------
!     Y. Tremolet
!
!   Modifications.
!   --------------
!     Original   03-02-21
! ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN, ONLY: NULOUT, NULERR
USE YOMMSC, ONLY: NREALEN
USE YOMVAR, ONLY: NUPTRA
USE YOMMP , ONLY: MYPROC
USE ESTIM_PARAM, ONLY: EPARAMMN
USE CONTROL_VECTORS

IMPLICIT NONE
TYPE(CONTROL_VECTOR), INTENT(IN) :: PVAZX
CHARACTER(LEN=10) :: cfile
INTEGER_M :: iunit,ierr,ilen,ioproc,ii
REAL_B, ALLOCATABLE :: ZZZ(:)

ioproc=1

IF (PVAZX%NPARA>0) THEN
! Back to physical space
  ALLOCATE(ZZZ(PVAZX%NPARA))
  DO ii=1,PVAZX%NPARA
    ZZZ(ii) = PVAZX%PARAMS(ii) * EPARAMMN(ii)
  ENDDO

  cfile(1:10)='vaparams00'
  WRITE(cfile(9:10),'(I2.2)')NUPTRA
  write(nulout,*)'Writing estimated parameters to file ',cfile
  
  IF (MYPROC==ioproc) THEN
    CALL PBOPEN(iunit,cfile,'w',ierr)
    IF (ierr /= 0) THEN
      write(nulerr,*) 'WRVAPARAM: PBOPEN returned error code ',ierr
      CALL ABOR1 ('WRVAPARAM: error in PBOPEN')
    ENDIF

    ilen=PVAZX%NPARA * NREALEN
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

RETURN
END SUBROUTINE WRVAPARAM
