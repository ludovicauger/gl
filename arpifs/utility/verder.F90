SUBROUTINE VERDER(KPROMA,KSTART,KPROF,KFLEV,PIN,POUT)

!**** *VERDER*   Vertical derivative

!     Purpose.
!     --------
!          This subroutine computes the vertical derivative (with respect
!          to eta) of a function given at full model
!          levels using a general scheme developed by means of finite-elements

!**   Interface.
!     ----------
!        *CALL* *VERDER(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of model layers.
!          PIN     - Input field

!        OUTPUT:
!          POUT :    d(PIN)/d(eta)   at each model level

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           none
!           Called by

!     Reference.

!     Author.
!     -------
!         M. Hortal (ECMWF) (after VERINT)

!     Modifications.
!     --------------
!        Original : OCT 2004
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCVER  , ONLY : LVERTFE  ,RDERI

!     ------------------------------------------------------------------

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIN(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT(KPROMA,KFLEV) 
! * OUTPUT:
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) ::  IDB
! INTEGER(KIND=JPIM) ::  JLEV, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VERDER',0,ZHOOK_HANDLE)
IF(.NOT.LVERTFE) CALL ABOR1(' ! LVERTFE=.F. IN VERDER !!!')

! MATRIX MULTIPLY REPLACED BY BLAS ROUTINE

!DO JLEV=1,KFLEV
!  DO JROF=KSTART,KPROF
!    POUT(JROF,JLEV)=_ZERO_
!  ENDDO
!ENDDO
!DO JLE=1,KFLEV
!  DO JLEV=1,KFLEV
!    DO JROF=KSTART,KPROF
!      POUT(JROF,JLEV)=POUT(JROF,JLEV)+RDERI(JLEV,JLE)*PIN(JROF,JLE)
!    ENDDO
!  ENDDO
!ENDDO

IDB=SIZE(RDERI,DIM=1)
CALL DGEMM('N','T',KPROF-KSTART+1,KFLEV,KFLEV, &
 & 1.0_JPRB,PIN,KPROMA,RDERI,IDB,0.0_JPRB,POUT,KPROMA)  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VERDER',1,ZHOOK_HANDLE)
END SUBROUTINE VERDER
