SUBROUTINE GAWL(PL,P_DDL,PW,PEPS,KN,KITER,PMOD)

!**** *GAWL * - Routine to perform the Newton loop

!     Purpose.
!     --------
!           Find 0 of Legendre polynomial with Newton loop
!**   Interface.
!     ----------
!        *CALL* *GAWL(PL,DDL,PW,PEPS,KN,KITER,PMOD)

!        Explicit arguments :
!        --------------------
! PL     Gaussian latitude
! DDL    Gaussian latitude in double precision
! PW     Gaussian weight
! PEPS   0 of the machine
! KN     Truncation
! KITER  Number of iterations
! PMOD   Last modification

!        Implicit arguments :
!        --------------------
!       None

!     Method.
!     -------
!        Newton Loop.

!     Externals.
!     ----------
!        CPLEDN

!     Reference.
!     ----------

!     ARPEGE Documentation vol.2, ch3.

!     Author.
!     -------
!        Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-12-18
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND2  ,ONLY : JPRH

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PL 
REAL(KIND=JPRH)   ,INTENT(OUT)   :: P_DDL 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PW 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEPS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KN 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KITER 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMOD 
REAL(KIND=JPRH) ::Z_DLX,Z_DLXN

INTEGER(KIND=JPIM), PARAMETER :: JPKD=KIND(Z_DLX)

INTEGER(KIND=JPIM) :: IDBLE, IFLAG, ITEMAX, JTER

REAL(KIND=JPRB) :: ZW, ZX, ZXN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cpledn.intfb.h"

!     ------------------------------------------------------------------

!*       1. Initialization.
!           ---------------

IF (LHOOK) CALL DR_HOOK('GAWL',0,ZHOOK_HANDLE)
ITEMAX=20
ZX=PL
Z_DLX=REAL(ZX,JPKD)
IDBLE=1
IFLAG=0

!     ------------------------------------------------------------------

!*       2. Newton iteration.
!           -----------------

DO JTER=1,ITEMAX+1
  KITER=JTER
  CALL CPLEDN(KN,IDBLE,ZX,Z_DLX,IFLAG,ZW,ZXN,Z_DLXN,PMOD)
  ZX=ZXN
  Z_DLX=Z_DLXN

  IF(IFLAG == 1) EXIT
  IF(IDBLE == 1.AND.ABS(PMOD) <= PEPS*1000._JPRB) IFLAG=1
  IF(ABS(PMOD) <= PEPS*1000._JPRB) IDBLE=1

ENDDO

PL=ZXN
P_DDL=Z_DLXN
PW=ZW

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GAWL',1,ZHOOK_HANDLE)
END SUBROUTINE GAWL

