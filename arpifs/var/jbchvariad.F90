SUBROUTINE JBCHVARIAD(YDGEOMETRY,YGFL,KNUMB,PT,PQ,PO3,PT5,PQ5,PO35,PSP5,PT7,PQ7,PO37,PSP7,YD_JB_STRUCT)

!      JBCHVARIAD - Adjoint of JBCHVARI.
!                   Adjoint of the inverse variable transform to model
!                   variables in gridpoint space needed for the control
!                   variables.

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
!     ORIGINAL 08-10-20       Modularized by separating out from JGNRIAD.
!     Elias Holm    12-01-17  Trajectory/background as input arguments
!     Elias Holm    23-09-16  Don't do normalization if LJB_EDAQERR=.T., errors read from EDA
!     End Modifications
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RV, RCPV, RETV, RCW, RCS, RLVTT, RLSTT, RTT, RALPW,&
 & RBETW, RGAMW, RALPS, RBETS, RGAMS, RALPD, RBETD, RGAMD
USE YOMJG    , ONLY : TYPE_JB_STRUCT, TYPE_JBCHVAR
!USE YOMJBCHVAR_FUNCTIONS , ONLY : FQSIGMA, FQTBAL, FO3SIGMA
USE YOETHF   , ONLY : R2ES, R3LES, R3IES, R4LES, R4IES, R5LES, R5IES, R5ALVCP,&
 & R5ALSCP, RALVDCP, RALSDCP, RTWAT, RTICE, RTICECU, RTWAT_RTICE_R, RTWAT_RTICECU_R  
USE YOM_YGFL , ONLY : TYPE_GFLD

IMPLICIT NONE
TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TYPE_GFLD)   ,INTENT(INOUT) :: YGFL
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PT (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG),&
 & PQ (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG),PO3 (YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)  ,INTENT(IN) ::    PT5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG),&
 & PQ5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG),PO35(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)  ,INTENT(IN) ::    PT7(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG),&
 & PQ7(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG),PO37(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)  ,INTENT(IN) ::    PSP5(YDGEOMETRY%YRDIM%NPROMA),PSP7(YDGEOMETRY%YRDIM%NPROMA)
TYPE(TYPE_JB_STRUCT), INTENT(IN) :: YD_JB_STRUCT

REAL(KIND=JPRB) :: ZPRE5H(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG),&
 &  ZPRE5F(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZQ5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG), ZES5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG),&
 &  ZRH5(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZTM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG), ZQM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG),&
 &  ZO3M(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSPM(YDGEOMETRY%YRDIM%NPROMA), ZRHM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
 
INTEGER(KIND=JPIM) :: ILTROP5(YDGEOMETRY%YRDIM%NPROMA), ILTROPM(YDGEOMETRY%YRDIM%NPROMA)
INTEGER(KIND=JPIM) :: JROF, JLEV

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcttre.func.h"
#include "fcttrm.func.h"
#include "fjbchvar.func.h"
#include "abor1.intfb.h"
#include "pregprh.intfb.h"
! -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JBCHVARIAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(YO3=>YGFL%YO3, &
 & NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG)
! -------------------------------------------------------------------

!     *    1.  Setup

!*         1.1 Mean of trajectory and background

ZTM (1:KNUMB,:) = 0.5_JPRB*(PT5 (1:KNUMB,:)+PT7 (1:KNUMB,:))
ZQM (1:KNUMB,:) = 0.5_JPRB*(PQ5 (1:KNUMB,:)+PQ7 (1:KNUMB,:))
IF(YO3%LACTIVE) THEN
  ZO3M(1:KNUMB,:) = 0.5_JPRB*(PO35(1:KNUMB,:)+PO37(1:KNUMB,:))
ENDIF
ZSPM(1:KNUMB)   = 0.5_JPRB*(PSP5(1:KNUMB)  +PSP7(1:KNUMB))

!*         1.2  Modified relative humidity, q > 0, full level pressure
!*              and tropopause height

CALL PREGPRH(YDGEOMETRY,KNUMB,ZTM,ZQM,ZSPM,ZQ5,ZPRE5H,ZPRE5F,ZES5,ZRHM,ILTROPM,YD_JB_STRUCT)
CALL PREGPRH(YDGEOMETRY,KNUMB,PT5,PQ5,PSP5,ZQ5,ZPRE5H,ZPRE5F,ZES5,ZRH5,ILTROP5,YD_JB_STRUCT)

!     *    2.  Adjoint inverse change of variable

!*         2.2  Adjoint inverse ozone transform (o3' <-- o3'/sigma(o3_b))

IF (YD_JB_STRUCT%CONFIG%LJB_NONLINEAR_CVO3) THEN
  IF (.NOT.YO3%LACTIVE) CALL ABOR1 ('JBCHVARI: Jb ozone requires YO3%LACTIVE')
  DO JLEV=1,NFLEVG
    DO JROF=1,KNUMB
      PO3(JROF,JLEV) = PO3(JROF,JLEV)&
                   &  *FO3SIGMA(JLEV,ZO3M(JROF,JLEV),YD_JB_STRUCT%JBCHVAR)
    ENDDO
  ENDDO
ENDIF

!*         2.3  Adjoint inverse humidity transform (q' <-- RH'/sigma(RH_b))
IF (YD_JB_STRUCT%CONFIG%LJB_NONLINEAR_CVHUM) THEN
  IF (YD_JB_STRUCT%CONFIG%LJB_EDAQERR) THEN
    DO JLEV=1,NFLEVG
      DO JROF=1,KNUMB
        PT(JROF,JLEV) = PT(JROF,JLEV)&
         & + PQ(JROF,JLEV)*ZQ5(JROF,JLEV)*FOETB(PT5(JROF,JLEV))&
         &  *FQTBALSAT(JLEV,ILTROPM(JROF),ZRHM(JROF,JLEV),YD_JB_STRUCT%JBCHVAR)
        PQ(JROF,JLEV) = PQ(JROF,JLEV)&
         & *(ZQ5(JROF,JLEV)/ZRH5(JROF,JLEV))&
         & *FQS(JLEV-ILTROPM(JROF),YD_JB_STRUCT%JBCHVAR)
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,NFLEVG
      DO JROF=1,KNUMB
        PT(JROF,JLEV) = PT(JROF,JLEV)&
         & + PQ(JROF,JLEV)*ZQ5(JROF,JLEV)*FOETB(PT5(JROF,JLEV))&
         &  *FQTBAL(JLEV,ILTROPM(JROF),ZRHM(JROF,JLEV),YD_JB_STRUCT%JBCHVAR)
        PQ(JROF,JLEV) = PQ(JROF,JLEV)&
         & *(ZQ5(JROF,JLEV)/ZRH5(JROF,JLEV))&
         & *FQSIGMA(JLEV,ILTROPM(JROF),ZRHM(JROF,JLEV),&
         &          ZRHM(JROF,JLEV),YD_JB_STRUCT%JBCHVAR,YD_JB_STRUCT)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('JBCHVARIAD',1,ZHOOK_HANDLE)
END SUBROUTINE JBCHVARIAD
