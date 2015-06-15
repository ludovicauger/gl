SUBROUTINE RDVAPARAM(PARAM,K_NPARAM,CD_CFILE)

!   Purpose.
!   --------
!     Read estimated parameters.

!   Author.
!   -------
!     Y. Tremolet

!   Modifications.
!   --------------
!     Original   03-02-21
!     D. Dee     03-11-05 : Wrapped by upvaparam
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN, ONLY :  NULERR
USE YOMMSC, ONLY : NREALEN

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: K_NPARAM 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PARAM(K_NPARAM) 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CD_CFILE 
INTEGER(KIND=JPIM)                    :: IUNIT,IERR,ILEN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('RDVAPARAM',0,ZHOOK_HANDLE)
CALL PBOPEN(IUNIT,CD_CFILE,'r',IERR)
IF (IERR/=0) THEN
  WRITE(NULERR,*) 'RDVAPARAM: PBOPEN returned error code ',IERR
  CALL ABOR1 ('RDVAPARAM: error in PBOPEN')
ENDIF

ILEN = K_NPARAM * NREALEN
CALL PBREAD(IUNIT,PARAM,ILEN,IERR)
IF (IERR/=ILEN) THEN
  WRITE(NULERR,*)'RDVAPARAM: PBREAD returned error code',IERR
  CALL ABOR1('RDVAPARAM: error in PBREAD')
ENDIF

CALL PBCLOSE(IUNIT,IERR)
IF (IERR/=0) THEN
  WRITE(NULERR,*) 'RDVAPARAM: PBCLOSE returned error code ',IERR
  CALL ABOR1 ('RDVAPARAM: error in PBCLOSE')
ENDIF

IF (LHOOK) CALL DR_HOOK('RDVAPARAM',1,ZHOOK_HANDLE)
END SUBROUTINE RDVAPARAM
