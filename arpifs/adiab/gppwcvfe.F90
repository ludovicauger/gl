SUBROUTINE GPPWCVFE(KPROMA,KSTART,KPROF,KFLEV,PWCH,PQ,PRXP)

!**** *GPPWCVFE* - Computes half level PWC.

!     Purpose.
!     --------
!           Computes half level PWC.

!**   Interface.
!     ----------
!        *CALL* *GPPWCVFE(KPROMA,KSTART,KPROF,KFLEV,PWCH,PQ,PRXP)

!        Explicit arguments :
!        --------------------
!        KPROMA                     - HORIZ. DIMENSIONING      (INPUT)
!        KSTART                     - START OF WORK            (INPUT)
!        KPROF                      - DEPTH OF WORK            (INPUT)
!        KFLEV                      - NUMBER OF LEVELS         (INPUT)
!        PWCH (KPROMA,0:KFLEV)      - HALF LEVEL PWC           (OUTPUT)
!        PQ  (KPROMA,KFLEV)         - HUMIDITY                 (INPUT)
!        PRXP(KPROMA,0:KFLEV,NPPM)  - HALF,FULL AND LN HALF LEVEL
!                                     PRESSURES (SEE PPINIT)   (INPUT)

!        Implicit arguments :    None.
!        --------------------

!     Method.
!     -------
!        See documentation.

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Michail Diamantakis, based on GPPWC(), extended to
!        handle Vertical Finite Element discretization

!     Modifications.
!     --------------
!        Original : May 2012
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMVERT  , ONLY : YRVETA, YRVAB, YRVFE
USE YOMCVER  , ONLY : LVERTFE, LVFE_INTB
USE YOMDIMF  , ONLY : YRDIMF
USE YOMCST   , ONLY : RG

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWCH(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRXP(KPROMA,0:KFLEV,YRDIMF%NPPM) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JL, JLEV

REAL(KIND=JPRB) :: ZDELP, ZRGI
REAL(KIND=JPRB) :: ZWCIN(KPROMA,KFLEV) 
REAL(KIND=JPRB) :: ZIN2(KPROMA,0:KFLEV+1)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "verint.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GPPWCVFE',0,ZHOOK_HANDLE)
ASSOCIATE(NPPM=>YRDIMF%NPPM)
!     ------------------------------------------------------------------

!*       1.    COMPUTES HALF LEVEL PWC
!              -----------------------

ZRGI=1.0_JPRB/RG

IF (LVERTFE) THEN
  DO JLEV=1,KFLEV
    DO JL=KSTART,KPROF
      ZDELP=YRVAB%VDELA(JLEV) + YRVAB%VDELB(JLEV)*PRXP(JL,KFLEV,1)
      ZWCIN(JL,JLEV)=PQ(JL,JLEV)*ZDELP*YRVETA%VFE_RDETAH(JLEV)*ZRGI
    ENDDO
  ENDDO
  IF( LVFE_INTB )THEN
    DO JL=KSTART,KPROF
      ZIN2(JL,0)=0.0_JPRB
      ZIN2(JL,1:KFLEV)=ZWCIN(JL,1:KFLEV)
      ZIN2(JL,KFLEV+1)=0.0_JPRB
    ENDDO
    CALL VERINT(KPROMA,KSTART,KPROF,KFLEV+2,KFLEV+1,YRVFE%RINTBF11,ZIN2,PWCH,0)
  ELSE
    CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,KFLEV+1,YRVFE%RINTE,ZWCIN,PWCH,0)
  ENDIF
ELSE
  DO JL=KSTART,KPROF
    PWCH(JL,0)=0.0_JPRB
  ENDDO
  DO JLEV=1,KFLEV
    DO JL=KSTART,KPROF
      ZDELP=PRXP(JL,JLEV,1)-PRXP(JL,JLEV-1,1)
      PWCH(JL,JLEV)=PWCH(JL,JLEV-1)+PQ(JL,JLEV)*ZDELP*ZRGI
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPPWCVFE',1,ZHOOK_HANDLE)
END SUBROUTINE GPPWCVFE
