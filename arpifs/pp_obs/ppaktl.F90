SUBROUTINE PPAKTL(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEV_AK,KPPM,KLEVB,&
 & PRES,PLNPRES,LDBELS,LDBLES,PWEIGHT,&
 & PRXP,PRXPD,PGRGF,&
 & PGRGPP,&
 & PRXP5,PRXPD5,PGRGF5)  

!**** *PPAKTL* - POST-PROCESS GRG fields using AVERAGING KERNELS (AK)
!                Tangent linear version

!     PURPOSE.
!     --------
!       PERFORMS THE VERTICAL INTERPOLATION TO THE GIVEN
!       averaging kernel PRESSURE LEVELS. 
!       COMPUTES model equivalent of obs as SUM(zgrg*pweight)

!**   INTERFACE.
!     ----------
!        *CALL* *PPAKTL(...)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT)
!        KSTART                    - START OF WORK.                    (INPUT)
!        KPROF                     - DEPTH OF WORK.                    (INPUT)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT)
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS  (INPUT)
!        KLOLEV                    - BEGINING FOR THE INTERPOLATION    (INPUT)
!        KPPM     - Number of interpolation methods in post-processing (INPUT-C)

!        KLEVB(KPROMA,KLEV_AK,KPPM,KLEVP)  - INPUT LEVEL BELOW PRES            (INPUT)
!                                    (SEE PPFLEV)
!        PRES(KPROMA,KLEV_AK,KLEVP)        - POST-PROCESSING LEVEL PRESSURES   (INPUT)
!        PLNPRES(KPROMA,KLEV_AK,KLEVP)     - LOG(PRES)                         (INPUT)
!        LDBELS(KPROMA,KLEV_AK,KLEVP)      - .TRUE. IF PRESSURE IS UNDER
!                                     MODEL SURFACE                    (INPUT)
!        LDBLES(KLEV_AK,KLEVP)             - .TRUE. IF LDBELS(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.               (INPUT)
!        PWEIGHT(KPROMA,KLEVP,KLEV_AK,KLEVP)     - Weights for averaging kernel      (INPUT)
!        PRXP(KPROMA,KFLEV,KLEV_AK,KPPM)   - PERTURB IN HALF,FULL AND LN HALF LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT)
!        PRXPD(KPROMA,KFLEV,KPPM)  - PERTURB IN 1./D(P) AND 1./D(LN(P))(INPUT)
!        PGRGF(KPROMA,KFLEV)       - PERTURB IN GRG field ON FULL
!                                    INPUT LEVELS.                     (INPUT)

!        PGRGPP(KPROMA,KLEVP)            - POST-PROCESSED GRG column field   (OUTPUT)
!        PRXP5(KPROMA,0:KFLEV,KPPM)- HALF,FULL AND LN HALF LEVEL
!                                    PRESSURES (SEE PPINIT)            (INPUT-T)
!        PRXPD5(KPROMA,0:KFLEV,KPPM)- 1./D(P) AND 1./D(LN(P))          (INPUT-T)
!        PGRGF5(KPROMA,0:KFLEV)     - GRG FIELD ON FULL INPUT LEVELS.  (INPUT-T)

!        --------------------

!     METHOD.
!     -------
!        CALCULATE model fields on averaging kernel pressure levels and
!        model equivalent of observation as PGRGPP=SUM(ZGRG*PWEIGHT)

!     EXTERNALS.  PPINTP - LINEAR INTERPOLATION

!     REFERENCE.
!     ----------

!     AUTHOR.
!     -------
!        ANTJE DETHOF, BASED ON PP-ROUTINES BY
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 22-Feb-2006
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLOLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV_AK
INTEGER(KIND=JPIM),INTENT(IN)    :: KPPM
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVB(KPROMA,KLEV_AK,KPPM,KLEVP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES(KPROMA,KLEVP,KLEV_AK) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPRES(KPROMA,KLEV_AK,KLEVP) 
LOGICAL           ,INTENT(IN)    :: LDBELS(KPROMA,KLEV_AK,KLEVP) 
LOGICAL           ,INTENT(IN)    :: LDBLES(KLEV_AK,KLEVP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRXP(KPROMA,0:KFLEV,KPPM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRXPD(KPROMA,0:KFLEV,KPPM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGRGF(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWEIGHT(KPROMA,KLEVP,KLEV_AK) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGRGPP(KPROMA,KLEVP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRXP5(KPROMA,0:KFLEV,KPPM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRXPD5(KPROMA,0:KFLEV,KPPM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGRGF5(KPROMA,0:KFLEV)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ISLCT, JL, JLEVP,IAK
INTEGER(KIND=JPIM) :: IAB, IBL

REAL(KIND=JPRB) :: ZCOL(KPROMA,0:KFLEV),ZGRG(KPROMA,KLEVP,0:KLEV_AK),ZRGI
REAL(KIND=JPRB) :: ZCOL5(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "gppwc.intfb.h"
#include "gppwctl.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PPAKTL',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    POST-PROCESS GRG field
!              -----------------------

!*       1.1   COMPUTE PWC ON MODEL HALF LEVELS. PWC=0 AT TOP OF MODEL.

CALL GPPWC(KPROMA,KSTART,KPROF,KFLEV,ZCOL5,PGRGF5(1,1),PRXP5)
CALL GPPWCTL(KPROMA,KSTART,KPROF,KFLEV,ZCOL,PGRGF(1,1),PRXP,PGRGF5(1,1),PRXP5)

!*       1.2   INTERPOLATE GRG field LINEARLY IN LN(P)

ZGRG(:,:,0)=0.0_JPRB
ISLCT=3

DO JLEVP=KLOLEV,KLEVP
  ! LINEAR INTERPOLATION AND UPWARD EXTRAPOLATION of GRG column.
  DO IAK=1,KLEV_AK
    IF(LDBLES(IAK,JLEVP)) THEN
      DO JL=KSTART,KPROF
        IF(.NOT.LDBELS(JL,IAK,JLEVP)) THEN
          IBL=KLEVB(JL,IAK,ISLCT,JLEVP)
          IAB=IBL-1
          ZGRG(JL,JLEVP,IAK)=ZCOL(JL,IAB)+(ZCOL(JL,IBL)-ZCOL(JL,IAB))*&
           & (PLNPRES(JL,IAK,JLEVP)-PRXP5(JL,IAB,ISLCT))*PRXPD5(JL,IAB,ISLCT)+&
           & (ZCOL5(JL,IBL)-ZCOL5(JL,IAB))*&
           & (-PRXP(JL,IAB,ISLCT))*PRXPD5(JL,IAB,ISLCT)+&
           & (ZCOL5(JL,IBL)-ZCOL5(JL,IAB))*&
           & (PLNPRES(JL,IAK,JLEVP)-PRXP5(JL,IAB,ISLCT))*PRXPD(JL,IAB,&
           & ISLCT)
        ENDIF
      ENDDO
    ELSE

      DO JL=KSTART,KPROF
        IBL=KLEVB(JL,IAK,ISLCT,JLEVP)
        IAB=IBL-1
        ZGRG(JL,JLEVP,IAK)=ZCOL(JL,IAB)+(ZCOL(JL,IBL)-ZCOL(JL,IAB))*&
         & (PLNPRES(JL,IAK,JLEVP)-PRXP5(JL,IAB,ISLCT))*PRXPD5(JL,IAB,ISLCT)+&
         & (ZCOL5(JL,IBL)-ZCOL5(JL,IAB))*&
         & (-PRXP(JL,IAB,ISLCT))*PRXPD5(JL,IAB,ISLCT)+&
         & (ZCOL5(JL,IBL)-ZCOL5(JL,IAB))*&
         & (PLNPRES(JL,IAK,JLEVP)-PRXP5(JL,IAB,ISLCT))*PRXPD(JL,IAB,ISLCT)
      ENDDO
    ENDIF
  ENDDO
ENDDO

!*       1.3   EXTRAPOLATE GRG FIELD DOWNWARDS.
!*             ASSUME GRG=0 below surface

DO JLEVP=KLOLEV,KLEVP
  ZRGI=1.0_JPRB/RG
  DO IAK=1,KLEV_AK
    IF(LDBLES(IAK,JLEVP)) THEN
      DO JL=KSTART,KPROF
        IF(LDBELS(JL,IAK,JLEVP)) THEN
          ZGRG(JL,JLEVP,IAK)=ZCOL(JL,KFLEV)&
           & + ( -PGRGF5(JL,KFLEV)*PRXP(JL,KFLEV,1)&
           & +PGRGF(JL,KFLEV)*(PRES(JL,JLEVP,IAK)-PRXP5(JL,KFLEV,1)) )*ZRGI
        ENDIF
      ENDDO
    ENDIF
  ENDDO
ENDDO

!*       1.4   COMPUTE SUM(ZGRG*PWEIGHT)

PGRGPP(:,:)=0.0_JPRB
DO IAK=1,KLEV_AK
  DO JLEVP=KLOLEV,KLEVP
    DO JL=KSTART,KPROF
      PGRGPP(JL,JLEVP)=PGRGPP(JL,JLEVP) + &
       &         (ZGRG(JL,JLEVP,IAK)-ZGRG(JL,JLEVP,IAK-1))*PWEIGHT(JL,JLEVP,IAK)
    ENDDO
  ENDDO
ENDDO
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('PPAKTL',1,ZHOOK_HANDLE)
END SUBROUTINE PPAKTL
