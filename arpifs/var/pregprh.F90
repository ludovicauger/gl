SUBROUTINE PREGPRH(YDGEOMETRY,KNUMB,PT,PQ,PSP,PQP,PRSH,PRSF,PES,PQRH,KLTROP,YD_JB_STRUCT)

!      PREGPRH - Calculation of relative humidity and full level
!                pressure, as well as tropopause level

!     Arguments :
!     -----------
!     Input:
!       KNUMB  - number of elements for which computations
!                are performed (used in message passing version)
!       PT     - temperature
!       PQ     - specific humidity
!       PSP    - ln surface pressure
!     Output:
!       PQP    - positive specific humidity
!       PRSH   - pressure on half model levels
!       PRSF   - pressure on full model levels
!       PES    - quasi saturation water vapour pressure
!       PQRH   - quasi relative humidity
!       KLTROP - tropopause level

!     Author:  ELIAS HOLM    *ECMWF* (modified from SUJBWAVGEN)
!     -------

!     Modifications:
!     --------------
!     ORIGINAL     06-07-10   Used by JBCHVAR* change of control variable.
!     E. Holm      07-12-14   Include tropopause calculation and
!                             modify relative humidity in stratosphere
!     E. Holm       12-11-01  Add logical for humidity topopause to troplev call
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMVERT  , ONLY : YRVAB
USE YOMJG    , ONLY : TYPE_JB_STRUCT, TYPE_JBCHVAR
USE YOMCST   , ONLY : RETV

!     ------------------------------------------------------------------

IMPLICIT NONE
TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN) :: KNUMB
INTEGER(KIND=JPIM),INTENT(INOUT):: KLTROP(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB), INTENT(IN)   :: PT(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG), &
 &  PQ(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG), PSP(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB), INTENT(OUT)  :: PQP(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG), &
                               & PES(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG),&
                               & PQRH(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG), PRSH(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG),&
                               & PRSF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
TYPE(TYPE_JB_STRUCT), INTENT(IN) :: YD_JB_STRUCT

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IST, IEND, JROF, JLEV, JLEVM
REAL(KIND=JPRB) :: ZHOOK_HANDLE, ZQSSTR, ZQSTRO, ZQSMIX, ZRHMAX

!     ------------------------------------------------------------------

#include "gphpre.intfb.h"
#include "troplev.intfb.h"
#include "qneglim.intfb.h"
#include "fjbchvar.func.h"
#include "gprh.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREGPRH',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG)
!     ------------------------------------------------------------------

IST=1
IEND=KNUMB

!              PS

DO JROF=1,IEND
  PRSH(JROF,NFLEVG)= EXP(PSP(JROF))
ENDDO

!              P(ETA)

CALL GPHPRE(NPROMA,NFLEVG,IST,IEND,YRVAB,PRSH,PRESF=PRSF)

!              TROPOPAUSE

CALL TROPLEV(NPROMA,IST,IEND,NFLEVG,YD_JB_STRUCT%CONFIG%LJB_SUPSAT,PT,PQ,PRSF,KLTROP) 

!              RELATIVE HUMIDITY

IF (YD_JB_STRUCT%CONFIG%LJB_SUPSAT) THEN
  ZRHMAX = 2.0_JPRB
ELSE
  ZRHMAX = 1.0_JPRB
ENDIF
PQP(:,:)=PQ(:,:)
CALL QNEGLIM (PQP,1,NPROMA,1,NFLEVG,IST,IEND,1,NFLEVG)
CALL GPRH(.FALSE.,NPROMA,IST,IEND,NFLEVG,ZRHMAX,0.0_JPRB,&
 & PQP,PT,PRSF,PES,PQRH)

!              MODIFY RH IN STRATOSPHERE ( --> q/q_sref, q_sref=4.0E-6 )

IF (YD_JB_STRUCT%CONFIG%LJB_SUPSAT) THEN
  ZQSSTR=4.0E-6_JPRB
  DO JROF=1,IEND
    DO JLEV=1,NFLEVG
      JLEVM = MAX(JLEV,KLTROP(JROF))
      ZQSTRO = PES(JROF,JLEVM)/(PRSF(JROF,JLEVM)*(1.0_JPRB+RETV)-PES(JROF,JLEVM)*RETV)
      ZQSMIX= ZQSTRO+FQT(KLTROP(JROF)-JLEV,YD_JB_STRUCT%JBCHVAR)*(ZQSSTR-ZQSTRO)
      PQRH(JROF,JLEV) = PQP(JROF,JLEV)/ZQSMIX
      PES(JROF,JLEV) = ZQSMIX*PRSF(JROF,JLEV)*(1.0_JPRB+RETV)/(1.0_JPRB+RETV*ZQSMIX)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('PREGPRH',1,ZHOOK_HANDLE)
END SUBROUTINE PREGPRH
