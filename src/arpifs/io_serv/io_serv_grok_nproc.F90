SUBROUTINE IO_SERV_GROK_NPROC (KULNAM, KPROC)

!**** *IO_SERV_GROK_NPROC*  - Guess the number of processors used by the forecast

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 15-04-2016


USE PARKIND1, ONLY : JPRB, JPIM
USE YOMHOOK, ONLY : LHOOK, DR_HOOK
IMPLICIT NONE

INTEGER (KIND=JPIM), INTENT (IN)    :: KULNAM
INTEGER (KIND=JPIM), INTENT (INOUT) :: KPROC

#include "posnam.intfb.h"

CHARACTER(LEN=256) :: CLSTR, CLSTRT
INTEGER(KIND=JPIM) :: I, IT

REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('IO_SERV_GROK_NPROC',0,ZHOOK_HANDLE)

! Goto nampar0 and skip namelist header '&NAMPAR0'; we are
! looking for NPROC
CALL POSNAM (KULNAM, 'NAMPAR0')
READ (KULNAM, '(A)') CLSTR

DO
  READ (KULNAM, '(A)') CLSTRT
  IF (INDEX(CLSTRT,'=') == 0) EXIT

! strip spaces from CLSTR before = sign
  I = 1
  DO IT = 1, LEN(CLSTRT)
    IF (CLSTRT(IT:IT) /= ' ') THEN
      CLSTR(I:I) = CLSTRT(IT:IT)
      I = I + 1
    ENDIF
    IF (CLSTRT(IT:IT) == '=') THEN
      CLSTR(I:) = TRIM(CLSTRT(IT+1:))
    ENDIF
  ENDDO

  IF (INDEX(CLSTR,'NPROC=') == 1) THEN
    CLSTR = CLSTR(7:)
    READ (CLSTR, *) KPROC
  ENDIF

ENDDO

IF (LHOOK) CALL DR_HOOK ('IO_SERV_GROK_NPROC',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_GROK_NPROC

