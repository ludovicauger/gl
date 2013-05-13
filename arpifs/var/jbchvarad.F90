SUBROUTINE JBCHVARAD (KNUMB,PT,PQ,PO3,PT5,PQ5,PO35,PSP5,PT7,PQ7,PO37,PSP7)

!      JBCHVARAD - Adjoint of JBCHVAR.
!                  Adjoint of variable transform of model variables in
!                  gridpoint space needed for the control variables.

!     Arguments :
!     -----------
!     Input:
!       KNUMB  - number of elements for which computations
!                are performed (used in message passing version)
!       PT5    - gridpoint trajectory temperature
!       PQ5    - gridpoint trajectory specific humidity
!       PO35   - gridpoint trajectory ozone
!       PSP5   - gridpoint trajectory logarithm of surface pressure
!       PT7    - gridpoint background temperature
!       PQ7    - gridpoint background specific humidity
!       PO37   - gridpoint background ozone
!       PSP7   - gridpoint background logarithm of surface pressure
!     Input and output:
!       PT     - temperature increments
!       PQ     - specific humidity increments
!       PO3    - ozone increments

!     Author:  ELIAS HOLM    *ECMWF*
!     -------

!     Modifications:
!     --------------
!     ORIGINAL 08-10-20       Modularized by separating out from JGNRAD.
!     Elias Holm    12-01-17  Trajectory/background as input arguments
!     END MODIFICATIONS
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : NPROMA
USE YOMDIMV  , ONLY : NFLEVG
USE YOMCST   , ONLY : RV, RCPV, RETV, RCW, RCS, RLVTT, RLSTT, RTT, RALPW, RBETW, &
 & RGAMW, RALPS, RBETS, RGAMS, RALPD, RBETD, RGAMD
USE YOMJG    , ONLY : JB_STRUCT, TYPE_JBCHVAR
!USE YOMJBCHVAR_FUNCTIONS , ONLY : FQSIGMA, FQTBAL, FO3SIGMA 
USE YOETHF   , ONLY : R2ES, R3LES, R3IES, R4LES, R4IES, R5LES, R5IES, R5ALVCP, &
 & R5ALSCP, RALVDCP, RALSDCP, RTWAT, RTICE, RTICECU, RTWAT_RTICE_R, RTWAT_RTICECU_R  
USE YOM_YGFL , ONLY : YO3

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KNUMB
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PT(NPROMA,NFLEVG),PQ(NPROMA,NFLEVG),PO3(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN) ::    PT5(NPROMA,NFLEVG),PQ5(NPROMA,NFLEVG),PO35(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN) ::    PT7(NPROMA,NFLEVG),PQ7(NPROMA,NFLEVG),PO37(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN) ::    PSP5(NPROMA),PSP7(NPROMA)
REAL(KIND=JPRB) :: ZPRE5H(NPROMA,0:NFLEVG), ZPRE5F(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZQ5(NPROMA,NFLEVG), ZES5(NPROMA,NFLEVG), ZRH5(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTM(NPROMA,NFLEVG), ZQM(NPROMA,NFLEVG), ZO3M(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSPM(NPROMA), ZRHM(NPROMA,NFLEVG)

INTEGER(KIND=JPIM) :: ILTROP5(NPROMA), ILTROPM(NPROMA)
INTEGER(KIND=JPIM) :: JROF, JLEV

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcttre.func.h"
#include "fcttrm.func.h"
#include "fjbchvar.func.h"
#include "abor1.intfb.h"
#include "pregprh.intfb.h"
! -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JBCHVARAD',0,ZHOOK_HANDLE)

! -------------------------------------------------------------------

!     *    1.  Setup

!*         1.1 Mean of trajectory and background

ZTM (1:KNUMB,:) = 0.5_JPRB*(PT5 (1:KNUMB,:)+PT7 (1:KNUMB,:))
ZQM (1:KNUMB,:) = 0.5_JPRB*(PQ5 (1:KNUMB,:)+PQ7 (1:KNUMB,:))
ZO3M(1:KNUMB,:) = 0.5_JPRB*(PO35(1:KNUMB,:)+PO37(1:KNUMB,:))
ZSPM(1:KNUMB)   = 0.5_JPRB*(PSP5(1:KNUMB)  +PSP7(1:KNUMB))

!*         1.2  Modified relative humidity, q > 0, full level pressure
!*              and tropopause height

CALL PREGPRH (KNUMB,ZTM,ZQM,ZSPM,ZQ5,ZPRE5H,ZPRE5F,ZES5,ZRHM,ILTROPM)
CALL PREGPRH (KNUMB,PT5,PQ5,PSP5,ZQ5,ZPRE5H,ZPRE5F,ZES5,ZRH5,ILTROP5)

!     *    2.  Adjoint change of variable

!*         2.1  Adjoint ozone transform (o3' --> o3'/sigma(o3_b))

IF (JB_STRUCT%CONFIG%LJB_NONLINEAR_CVO3) THEN
  IF (.NOT.YO3%LACTIVE) CALL ABOR1 ('JBCHVARI: Jb ozone requires YO3%LACTIVE')
  DO JLEV=1,NFLEVG
    DO JROF=1,KNUMB
      PO3(JROF,JLEV) = PO3(JROF,JLEV) &
                    & /FO3SIGMA(JLEV,ZO3M(JROF,JLEV),JB_STRUCT%JBCHVAR)
    ENDDO
  ENDDO
ENDIF

!*         2.2  Adjoint humidity transform (q' --> RH'/sigma(RH_b))

IF (JB_STRUCT%CONFIG%LJB_NONLINEAR_CVHUM) THEN
  DO JLEV=1,NFLEVG
    DO JROF=1,KNUMB
      PT(JROF,JLEV) = PT(JROF,JLEV)                                      &
       & - PQ(JROF,JLEV)*ZRH5(JROF,JLEV)*FOETB(PT5(JROF,JLEV))           &
       &  *FQTBAL(JLEV,ILTROPM(JROF),ZRHM(JROF,JLEV), JB_STRUCT%JBCHVAR) &
       &  /FQSIGMA(JLEV,ILTROPM(JROF),ZRHM(JROF,JLEV),                   &
       &           ZRHM(JROF,JLEV),JB_STRUCT%JBCHVAR)
      PQ(JROF,JLEV) = PQ(JROF,JLEV)                   &
       & *(ZRH5(JROF,JLEV)/ZQ5(JROF,JLEV))            &
       & /FQSIGMA(JLEV,ILTROPM(JROF),ZRHM(JROF,JLEV), &
       &          ZRHM(JROF,JLEV),JB_STRUCT%JBCHVAR)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JBCHVARAD',1,ZHOOK_HANDLE)
END SUBROUTINE JBCHVARAD
