SUBROUTINE PPQTL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KPPM,&
 & KLEVB,PRPRES,LDBELO,LDBLOW,&
 & PRXP,PRXPD,PQF,&
 & PQPP,&
 & PRXP5,PRXPD5,PQF5)  

!**** *PPQTL* - POST-PROCESS SPECIFIC HUMIDITY - TANGENT LINEAR

!     PURPOSE.
!     --------
!           PERFORMS THE VERTICAL INTERPOLATION OF SPECIFIC HUMIDITY GIVEN
!       MODEL CO-ORDINATE LEVEL.

!**   INTERFACE.
!     ----------
!        *CALL* *PPQTL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
!                    PRPRES,LDBELO,LDBLOW,PRXP,PRXPD,
!                    PQF,PQPP)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KSTART                    - START OF WORK.                    (INPUT-C)
!        KPROF                     - DEPTH OF WORK.                    (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS  (INPUT-C)
!        KPPM     - Number of interpolation methods in post-processing (INPUT-C)

!        KLEVB(KPROMA,KLEVP,KPPM)  - INPUT LEVEL BELOW PRPRES          (INPUT-C)
!                                    (SEE PPFLEV)
!        PRPRES(KPROMA,KLEVP)      - POST PROCESS LEVEL PRESSURES       (INPUT_C)
!        LDBELO(KPROMA,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     LOWEST (FULL) MODEL LEVEL        (INPUT-C)
!        LDBLOW(KLEVP)             - FIRST LEVEL OF LDBELO CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT-C)
!        PRXP(KPROMA,0:KFLEV,KPPM) - HALF,FULL AND LN HALF,FULL LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT)
!        PRXPD(KPROMA,0:KFLEV,KPPM)- 1./D(P) AND 1./D(LN(P))           (INPUT)
!        PQF(KPROMA,0:KFLEV)       - SPECIFIC HUMIDITY ON FULL INPUT
!                                    LEVELS.                           (INPUT)

!        PQPP(KPROMA,KLEVP)        - POST-PROCESSED SPECIFIC HUMIDITY  (OUTPUT)
!        PRXP5(KPROMA,0:KFLEV,KPPM)- HALF,FULL AND LN HALF,FULL LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT-C)
!        PRXPD5(KPROMA,0:KFLEV,KPPM)- 1./D(P) AND 1./D(LN(P))          (INPUT-C)
!        PQF5(KPROMA,0:KFLEV)      - SPECIFIC HUMIDITY ON FULL INPUT
!                                    LEVELS.                           (INPUT-C)

!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.  PPINTP - LINEAR INTERPOLATION
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 91-01-16
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Geer        29-Dec-2015 Pre-OOPS: 0:NFLEVG deprecated; better intents
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLOLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPPM
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVB(KPROMA,KLEVP,KPPM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPRES(KPROMA,KLEVP) 
LOGICAL           ,INTENT(IN)    :: LDBELO(KPROMA,KLEVP) 
LOGICAL           ,INTENT(IN)    :: LDBLOW(KLEVP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRXP(KPROMA,0:KFLEV,KPPM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRXPD(KPROMA,0:KFLEV,KPPM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQPP(KPROMA,KLEVP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRXP5(KPROMA,0:KFLEV,KPPM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRXPD5(KPROMA,0:KFLEV,KPPM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQF5(KPROMA,KFLEV) 
INTEGER(KIND=JPIM) :: ISLCT, JL, JLEVP
REAL(KIND=JPRB) :: ZQF(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZQF5(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "ppintptl.intfb.h"

!     ------------------------------------------------------------------

!*       1.    POST-PROCESS SPECIFIC HUMIDITY.
!              -------------------------------

!*       1.1   PREPARE FOR EXTRAPOLATION ABOVE TOP

IF (LHOOK) CALL DR_HOOK('PPQTL',0,ZHOOK_HANDLE)

ZQF(KSTART:KPROF,1:KFLEV)  = PQF(KSTART:KPROF,1:KFLEV)
ZQF5(KSTART:KPROF,1:KFLEV) = PQF5(KSTART:KPROF,1:KFLEV)

DO JL=KSTART,KPROF
  ZQF5(JL,0)=ZQF5(JL,1)
  ZQF(JL,0)=ZQF(JL,1)
ENDDO

!*       1.2   INTERPOLATE SPECIFIC HUMIDITY.
ISLCT=2
CALL PPINTPTL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KPPM,KLEVB,&
 & ISLCT,LDBELO,LDBLOW,PRPRES,PRXP,PRXPD,&
 & ZQF,PQPP,PRXP5,PRXPD5,ZQF5)  

!*       1.3   EXTRAPOLATE  BELOW SURFACE.

DO JLEVP=KLOLEV,KLEVP
  IF(LDBLOW(JLEVP)) THEN
    DO JL=KSTART,KPROF
      IF(LDBELO(JL,JLEVP)) THEN
        PQPP(JL,JLEVP)=ZQF(JL,KFLEV)
      ENDIF
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('PPQTL',1,ZHOOK_HANDLE)
END SUBROUTINE PPQTL

