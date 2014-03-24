SUBROUTINE VERDDER(KPROMA,KSTART,KPROF,KFLEV,PIN,POUT)

!**** *VERDDER*   Second-order vertical derivative

!     Purpose.
!     --------
!          This subroutine computes the 2nd vertical derivative (with respect
!          to eta) of a function given at full model
!          levels using a general scheme developed by means of finite-elements

!**   Interface.
!     ----------
!        *CALL* *VERDDER(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of model layers.
!          PIN     - Input field

!        OUTPUT:
!          POUT :    d**2 (PIN)/d(eta**2)   at each model level

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.

!     Author.
!     -------
!        K. Yessad and J. Vivoda (after VERDER).
!        Original : AUG 2007

!     Modifications.
!     --------------
!        T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCVER  , ONLY : LVERTFE
USE YOMVERT  , ONLY : YRVFE

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIN(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT(KPROMA,KFLEV) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) ::  IDB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('VERDDER',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF(.NOT.LVERTFE) CALL ABOR1(' ! LVERTFE=.F. IN VERDDER !!!')

IDB=SIZE(YRVFE%RDDERI,DIM=1)
IF (KPROF >= KSTART) THEN 
  CALL DGEMM('N','T',KPROF-KSTART+1,KFLEV,KFLEV, &
   & 1.0_JPRB,PIN,KPROMA,YRVFE%RDDERI,IDB,0.0_JPRB,POUT,KPROMA)  
ENDIF
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VERDDER',1,ZHOOK_HANDLE)
END SUBROUTINE VERDDER
