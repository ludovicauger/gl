SUBROUTINE OBSPREP(KSLOT)

!**** *OBSPREP* - PREPARATION OF OBSERVATIONS

!     Purpose.
!     --------

!        PREPARATION OF OBSERVATIONS

!**   Interface.
!     ----------
!        *CALL* *OBSPREP(...)

!     Externals.
!     ----------
!        OBATABS- OBS. PARAMETERS
!        READOBA- READ IN OBSERVATIONS

!     Author.
!     -------
!      Drasko Vasiljevic *ECMWF*
!      Original : 92-03-04

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMECTAB , ONLY : NTSLTOB ,NTSLTOBOFF, NTSLTOV  ,&
 & NTSLTOVOFF, NTSLNTV, NTSLNTVOFF,NTSLSCA, NTSLSCAOFF

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KSLOT

INTEGER(KIND=JPIM) :: IOBNTV, IOBSCA, IOBTOT, IOBTOV
INTEGER(KIND=JPIM) :: IOFFNTV, IOFFSCA, IOFFTOT, IOFFTOV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "obatabs.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('OBSPREP',0,ZHOOK_HANDLE)

IOBTOT  = NTSLTOB(KSLOT)
IOFFTOT = NTSLTOBOFF(KSLOT)
IOBTOV  = NTSLTOV(KSLOT)
IOFFTOV = NTSLTOVOFF(KSLOT)
IOBNTV  = NTSLNTV(KSLOT)
IOFFNTV = NTSLNTVOFF(KSLOT)
IOBSCA  = NTSLSCA(KSLOT)
IOFFSCA = NTSLSCAOFF(KSLOT)

IF (IOBTOT /= 0) THEN
  CALL OBATABS(KSLOT,&
   & IOBTOT ,IOBTOV ,IOBNTV ,IOBSCA ,&
   & IOFFTOT,IOFFTOV,IOFFNTV,IOFFSCA)  
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('OBSPREP',1,ZHOOK_HANDLE)
END SUBROUTINE OBSPREP
