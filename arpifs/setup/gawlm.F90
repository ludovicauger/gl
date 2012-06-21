SUBROUTINE GAWLM(PL,P_DDL,PW,PEPS,KN,KITER,PMOD)

!**** *GAWLM* - Multi tasking interface to GAWL

!     Purpose.
!     --------
!        Multi tasking interface to GAWL

!**   Interface.
!     ----------
!        *CALL* *GAWLM()

!        Explicit arguments :
!        --------------------

! PL(KN)    Gaussian latitude
! DDL(KN)   Gaussian latitude in double precision
! PW        Gaussian weight
! PEPS      0 of the machine
! KN        Truncation
! KITER(KN) Number of iterations
! PMOD(KN)  Last modification

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   GAWL  - Computes Gaussian latitudes and weights
!     ----------   

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-12-19
!        Ryad El Khatib    : 94-04-20 Remove unused comdecks pardim and yomdim
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND2  ,ONLY : JPRH

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KN 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PL(KN) 
REAL(KIND=JPRH)   ,INTENT(OUT)   :: P_DDL(KN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PW(KN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEPS 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KITER(KN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMOD(KN) 
INTEGER(KIND=JPIM) :: JGL, INS2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gawl.intfb.h"

!     ------------------------------------------------------------------

!*       1.    LOOP OVER rows of latitude.
!              ---------------------------

IF (LHOOK) CALL DR_HOOK('GAWLM',0,ZHOOK_HANDLE)
INS2=KN/2+MOD(KN,2)
CALL GSTATS(1401,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JGL)
DO JGL=1,INS2
  CALL GAWL(PL(JGL),P_DDL(JGL),PW(JGL),PEPS,KN,KITER(JGL),PMOD(JGL))
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1401,1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GAWLM',1,ZHOOK_HANDLE)
END SUBROUTINE GAWLM
