SUBROUTINE RDVAPARAM

!   Purpose.
!   --------
!     Read estimated parameters.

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
USE YOMCVA, ONLY: NVAPARAM
USE YOMMP , ONLY: MYPROC
USE YOMTAG, ONLY: MTAGGETV
USE ESTIM_PARAM, ONLY: ESTPARAM
USE MPL_MODULE

IMPLICIT NONE
CHARACTER(LEN=10) :: CL_CFILE
INTEGER(KIND=JPIM) :: iunit,ierr,ibyte,ioproc,itag
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('RDVAPARAM',0,ZHOOK_HANDLE)
ioproc=1
itag=MTAGGETV
CL_CFILE(1:10)='vaparamsXX'
WRITE(CL_CFILE(9:10),'(I2.2)')NUPTRA-1

IF (NVAPARAM>0) THEN
  write(nulout,*)'Reading estimated parameters from file ',CL_CFILE
  IF (MYPROC==ioproc) THEN
    ibyte=NVAPARAM * NREALEN

    CALL PBOPEN(iunit,CL_CFILE,'r',ierr)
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

IF (LHOOK) CALL DR_HOOK('RDVAPARAM',1,ZHOOK_HANDLE)
END SUBROUTINE RDVAPARAM
