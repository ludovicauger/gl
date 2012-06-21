SUBROUTINE RDVAPARAM

!   Purpose.
!   --------
!     Read estimated parameters.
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
USE YOMCVA, ONLY: NVAPARAM
USE YOMMP , ONLY: MYPROC
USE YOMTAG, ONLY: MTAGGETV
USE ESTIM_PARAM, ONLY: ESTPARAM
USE MPL_MODULE

IMPLICIT NONE
CHARACTER(LEN=10) :: cfile
INTEGER_M :: iunit,ierr,ibyte,ioproc,itag

ioproc=1
itag=MTAGGETV
cfile(1:10)='vaparamsXX'
WRITE(cfile(9:10),'(I2.2)')NUPTRA-1

IF (NVAPARAM>0) THEN
  write(nulout,*)'Reading estimated parameters from file ',cfile
  IF (MYPROC==ioproc) THEN
    ibyte=NVAPARAM * NREALEN

    CALL PBOPEN(iunit,cfile,'r',ierr)
    IF (ierr/=0) THEN
      write(nulerr,*) 'RDVAPARAM: PBOPEN returned error code ',ierr
      CALL ABOR1 ('RDVAPARAM: error in PBOPEN')
    ENDIF

    CALL PBREAD(iunit,ESTPARAM,ibyte,ierr)
    IF (ierr/=ibyte) THEN
      WRITE(nulerr,*)'RDVAPARAM: PBREAD returned error code',ierr
      CALL ABOR1('RDVAPARAM: error in PBREAD')
    ENDIF

    CALL PBCLOSE(iunit,ierr)
    IF (ierr/=0) THEN
      write(nulerr,*) 'RDVAPARAM: PBCLOSE returned error code ',ierr
      CALL ABOR1 ('RDVAPARAM: error in PBCLOSE')
    ENDIF
  ENDIF

  CALL MPL_BROADCAST(ESTPARAM,KROOT=ioproc,KTAG=itag,CDSTRING='RDVAPARAM')

  write(nulerr,*)'RDVAPARAM ESTPARAM=',ESTPARAM
ENDIF

RETURN
END SUBROUTINE RDVAPARAM
