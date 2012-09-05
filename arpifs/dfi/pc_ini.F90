SUBROUTINE PC_INI

!**** *PC_INI*  - Controls integration for digital filter initialization

!     Purpose.
!     --------
!     CONTROLS  DIGITAL FILTER INITIALIZATION ON LEVEL 2

!**   Interface.
!     ----------
!        *CALL* *PC_INI(...)*

!        Explicit arguments : none
!        --------------------

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!     ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!       ??? (2012)

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LPC_FULL,LPC_NESC
USE YOMDYN   , ONLY : NSITER,LSETTLS,NCURRENT_ITER,LRHDI_LASTITERPC,TSTEP,TDT 
USE GMV_SUBS_MOD
USE YOMGWDIAG, ONLY : PRINT_GWDIAG
USE YOMCT3   , ONLY : NSTEP

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZEPS,ZTSTEP
INTEGER(KIND=JPIM) :: JSITER
CHARACTER (LEN = 9) ::  CLCONF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "spnorm.intfb.h"
#include "stepo.intfb.h"
#include "updtim.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PC_INI',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       0.    Initialize local variables and arrays
!              -------------------------------------

ZEPS= 1.E-14_JPRB
WRITE(NULOUT,*) 'CALLING PC_INI'
LPC_NESC=.TRUE.

ZTSTEP   = TSTEP
TSTEP = 7200.
TDT=TSTEP
NSTEP=0
CALL UPDTIM(0,TDT,TSTEP,.FALSE.)
CLCONF(1:8)='0AAA00AA'
IF (LRHDI_LASTITERPC) THEN
  CLCONF(9:9)='I' ! no horizontal diffusion
ELSE
  CLCONF(9:9)='A'
ENDIF
CALL SETUP_PH9_PRED
IF (CLCONF/='000000000') CALL STEPO(CLCONF)
 

NCURRENT_ITER=0
CALL SETUP_PH9_CORR
DO JSITER=1,NSITER-1
  NCURRENT_ITER=JSITER
  NSTEP=-JSITER

  IF (LRHDI_LASTITERPC) THEN
    CLCONF(1:9)='0AAA00AAI' ! no horizontal diffusion
  ELSE
    CLCONF(1:9)='0AAA00AAA'
  ENDIF
  
  WRITE(UNIT=NULOUT,FMT='('' NORMS AT ITER  PC_INI '',I4)')NCURRENT_ITER
  CALL SPNORM(0)
  CALL STEPO(CLCONF)
  CALL PRINT_GWDIAG
ENDDO

NCURRENT_ITER=0
LPC_FULL=.FALSE.
LPC_NESC=.FALSE.
NSITER=0
LSETTLS=.TRUE.
TSTEP = ZTSTEP
TDT=TSTEP

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PC_INI',1,ZHOOK_HANDLE)
END SUBROUTINE PC_INI
