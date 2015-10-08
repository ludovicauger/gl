SUBROUTINE CNT3_WAIT (KCNT3)

!     Modifications.
!     --------------
!      R. El Khatib  04-Jul-2014 call sualspa1 before sualspa to facilitate the 
!      subsequent allocation of the spectral structure by alloc_spec
!      K. Yessad (July 2014): Move some variables.
!      R. El Khatib : 06-Mar-2015 script name for pp server in namelist
!      R. El Khatib  03-Jul-2015 Move setup to cprep3.F90
! ---------------------------------------------------------------

USE PARKIND1, ONLY : JPRB, JPIM
USE YOMHOOK, ONLY : LHOOK, DR_HOOK
USE YOMCT0, ONLY : CSCRIPT_PPSERVER
USE YOMMP0, ONLY : MYPROC
USE MPL_MODULE, ONLY : MPL_BROADCAST, MPL_BARRIER

! ---------------------------------------------------------------

IMPLICIT NONE

INTEGER (KIND=JPIM), INTENT (INOUT) :: KCNT3

! ---------------------------------------------------------------
#include "abor1.intfb.h"

LOGICAL :: LLEXIST
INTEGER (KIND=JPIM) :: IRET

REAL (KIND=JPRB) :: ZHOOK_HANDLE

! ---------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK ('CNT3_WAIT',0,ZHOOK_HANDLE)
! ---------------------------------------------------------------

CALL MPL_BARRIER (CDSTRING='CNT3_WAIT:')

IF (MYPROC == 1) THEN

! Check for sync script existence

  IF (CSCRIPT_PPSERVER /= ' ') THEN
    INQUIRE (FILE=TRIM(CSCRIPT_PPSERVER), EXIST=LLEXIST)
  ELSE
    LLEXIST=.FALSE.
  ENDIF

  IF (LLEXIST) THEN

    CALL SPAWN (TRIM(CSCRIPT_PPSERVER), IRET)

    IF (IRET /= 0) THEN
      CALL ABOR1 ('CNT3_WAIT: '//TRIM(CSCRIPT_PPSERVER)//' FAILED')
    ENDIF

    INQUIRE (FILE=TRIM(CSCRIPT_PPSERVER), EXIST=LLEXIST)

    IF (LLEXIST) THEN
      KCNT3 = KCNT3 + 1
    ELSE
      KCNT3 = -1
    ENDIF

  ELSE

    KCNT3 = 0

  ENDIF

ENDIF

CALL MPL_BROADCAST (KCNT3, KTAG=0, CDSTRING='CNT3_WAIT:')

! Redo bits of the setup

IF (KCNT3 > 0) THEN

  IDATEF_CFNISH = 0
  IDATEF_CFNPL  = 0
    
  CALL SUARG
    
  NINDAT = NUDATE
  NSSSSS = NUSSSS
    
  ISURF(:) = 1
  IGRIB(1:YRDIMF%NS3D)=NGRBSP3(:)
  IGRIB(YRDIMF%NS3D+1:YRDIMF%NS3D+YRDIMF%NS2D)=NGRBSP2(:)
  CALL ALLOCATE_SPEC(SPA3,YRDIM%NSMAX, YRDIM%NMSMAX, &
                   & YRDIMF%NS3D, YRDIMF%NS2D, IGRIB, ISURF)

  IF (NFPCLI == 3) THEN
    CALL SUFPRFPBUF_CLIM
  ENDIF

ENDIF

! ---------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK ('CNT3_WAIT',1,ZHOOK_HANDLE)
END SUBROUTINE CNT3_WAIT

