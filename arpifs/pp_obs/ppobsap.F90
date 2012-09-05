SUBROUTINE PPOBSAP(KDLEN,KDBDY,KLEN,KDCOUNT,KPNLV,CDPAR,KCOUNT,KFLEVG,KPPM, &
 & PRESO,PTF5,PQF5,PCLWF5,PCIWF5,PUF5,PVF5,PTS5,PRESH5,PALTI,POROG,&
 & KDPP,PXPP)  
!****-------------------------------------------------------------------
!****  PPOBSAP : UPPERAIR POST-PROCESSING CALLING APACHE
!****            FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBS
!****            called from HOP
!****-------------------------------------------------------------------

!     WHERE KDLEN   : FIRST DIMENSION (OBSERVATIONS)       (in)
!           KDBDY   : Second dimension: Max number of bodies, this set  (in)
!           KLEN    : ACTUAL NUMBER OF OBSERVATIONS        (in)
!           KDCOUNT : SECOND DIMENSION (Data)              (in)
!           KPNLV   : ???                                  (in)
!           CDPAR   : PARAMETER FOR POST-PROCESSING        (in)
!           KCOUNT  : COUNTER OF DATA PER OBS              (in)
   !        KPPM    : Number of interpolation methods in post-processing (in)
!           KFLEVG  : Number of model levels (NFLEVG)      (in)
!           PRESO   : Input "full pressure 2" for APACHE   (in)
!           PTF5    : T VALUES (MODEL) AT OB. POINS        (in; out for jlev=0)
!           PQF5    : Q VALUES (MODEL) AT OB. POINS        (in; out for jlev=0)
!           PCLWF5  : QL VALUES (MODEL) AT OB. POINS       (in; out for jlev=0)
!           PCIWF5  : QI VALUES (MODEL) AT OB. POINS       (in; out for jlev=0)
!           PUF5    : U VALUES (MODEL) AT OB. POINS        (in; out for jlev=0)
!           PVF5    : V VALUES (MODEL) AT OB. POINS        (in; out for jlev=0)
!           PTS5    : SURFACE TEMPERATURE                  (in)
!           PRESH5  : HALF LEVEL PRESS. AT OBS. POINTS     (out; in for surf)
!           PALTI   : OBS. OROGRAPHY                       (inout)
!           POROG   : MODEL OROGRAPHY                      (in)
!           KDPP    : Number of fields, dimension of PXPP  (in)
!           PXPP    : POST-PROCESSED VALUES                (out)

!**   EXTERNALS : APACHE
!     ---------

!     MODIFIED :
!     --------
!      R. El Khatib : 01-08-07 Pruning options
!      Y. Bouteloup : 05-01-13  Introduction of cloud condensate liquid and ice
!      Y. Bouteloup : 05-12-25  Set ZXF5 to 0 for security.
!      K. Yessad (July 2009): rewrite APACHE + global treatment of GFL.
!****-------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LCANARI
USE YOMCST   , ONLY : RG
USE YOMSTA   , ONLY : RDTDZ1
USE YOMANCS  , ONLY : RMDI
USE YOMDB
USE YOM_YGFL , ONLY : YI,YL
USE YOMGEM   , ONLY : YRVAB
USE TYPE_GFLFLDS, ONLY: TYPE_IGFLFLD

!****-------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEVG
INTEGER(KIND=JPIM),INTENT(IN)    :: KPPM
INTEGER(KIND=JPIM),INTENT(IN)    :: KPNLV(KDLEN,KDBDY) 
CHARACTER(LEN=3)  ,INTENT(IN)    :: CDPAR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOUNT(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESO(KDLEN,KDCOUNT) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTF5(KDLEN,0:KFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQF5(KDLEN,0:KFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLWF5(KDLEN,0:KFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCIWF5(KDLEN,0:KFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF5(KDLEN,0:KFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF5(KDLEN,0:KFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTS5(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRESH5(KDLEN,0:KFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PALTI(KDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(KDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDPP
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXPP(KDLEN,KDCOUNT,KDPP) 

!****-------------------------------------------------------------------

REAL(KIND=JPRB) :: ZDPBLC, ZRHBNDS(2)
REAL(KIND=JPRB) :: ZTS2(KDLEN),ZEPS2(KDLEN)
REAL(KIND=JPRB), DIMENSION(KDLEN,KDCOUNT) :: ZUPP,ZVPP,ZTPP,ZPDPP,ZHPP,ZZPP,ZPRESO2
REAL(KIND=JPRB),ALLOCATABLE :: ZGFLF5(:,:,:),ZPPGFL(:,:,:) 

REAL(KIND=JPRB) :: ZUSL_XF5(KDLEN,0:KFLEVG)
REAL(KIND=JPRB) :: ZUSL_XPP(KDLEN,KDCOUNT)
REAL(KIND=JPRB) :: ZUSL_XPP2(KDLEN,KDCOUNT,0:1)

REAL(KIND=JPRB) :: ZPRESF5(KDLEN,KFLEVG)
REAL(KIND=JPRB) :: ZLNPR5(KDLEN,KFLEVG),ZALPH5(KDLEN,KFLEVG)
REAL(KIND=JPRB) :: ZR5(KDLEN,KFLEVG),ZKAPA5(KDLEN,KFLEVG)
REAL(KIND=JPRB) :: ZGEOPH5(KDLEN,0:KFLEVG)
REAL(KIND=JPRB) :: ZRHF5(KDLEN,0:KFLEVG)
REAL(KIND=JPRB) :: ZPD5(KDLEN,0:KFLEVG)

! COMPUTED VIA GP.. ROUTINES BUT NOT USED ELSEWHERE IN THIS ROUTINE:
REAL(KIND=JPRB) :: ZUSL_DELP(KDLEN,KFLEVG),ZUSL_RDELP(KDLEN,KFLEVG)
REAL(KIND=JPRB) :: ZUSL_RTGR(KDLEN,KFLEVG),ZUSL_RPRES(KDLEN,KFLEVG)
REAL(KIND=JPRB) :: ZUSL_RPP(KDLEN,KFLEVG)
REAL(KIND=JPRB) :: ZUSL_CP(KDLEN,KFLEVG)
REAL(KIND=JPRB) :: ZUSL_ES(KDLEN,KFLEVG)
REAL(KIND=JPRB) :: ZUSL_GEOPF(KDLEN,KFLEVG)

INTEGER(KIND=JPIM) :: IBODY,JOBS,JWAG
INTEGER(KIND=JPIM) :: IPPGFL

LOGICAL,ALLOCATABLE :: LL_GFL(:)
LOGICAL :: LLRAIN,LLOBS,LLSPCH,LLPDEP,LLWHALF,LLWFULL
TYPE(TYPE_IGFLFLD) :: YLPPIC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!****-------------------------------------------------------------------

#include "apache.intfb.h"
#include "fpps.intfb.h"
#include "gpgeo.intfb.h"
#include "gppref.intfb.h"
#include "gppreh.intfb.h"
#include "gprcp.intfb.h"
#include "gprh.intfb.h"
#include "gpxyb.intfb.h"

#include "openmp_obs.h"

!****-------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PPOBSAP',0,ZHOOK_HANDLE)
!****-------------------------------------------------------------------

!     ------------------------------------------------------------------

!*       1.    INITIALIZATIONS.
!              ---------------

!*    1.1  LOGICAL AND OTHER SCALAR INITIALIZATIONS

!     1.1.1  Define the "standard order" and pointers for post-processed GFL

! we compute here pointers YLPPIC%I[X] to locate GFL in LL_GFL and ZPPGFL,
! and the number of 2D fields (IPPGFL) we have to store in LL_GFL and ZPPGFL.
! Assumptions: we have q,qi,ql,qr,qs,qg,qh allocated and the other GFL ignored here.
! qr,qs,qg,qh are useless in PPOBSAP (assumed to be 0) but they must be allocated
! for APACHE.

IPPGFL=0
YLPPIC%IQ=IPPGFL+1
IPPGFL=IPPGFL+1
YLPPIC%IL=IPPGFL+1
IPPGFL=IPPGFL+1
YLPPIC%ILRAD=IPPGFL+1
IPPGFL=IPPGFL+1
YLPPIC%II=IPPGFL+1
IPPGFL=IPPGFL+1
YLPPIC%IIRAD=IPPGFL+1
IPPGFL=IPPGFL+1
YLPPIC%IRR=IPPGFL+1
IPPGFL=IPPGFL+1
YLPPIC%IS=IPPGFL+1
IPPGFL=IPPGFL+1
YLPPIC%IG=IPPGFL+1
IPPGFL=IPPGFL+1
YLPPIC%IH=IPPGFL+1
IPPGFL=IPPGFL+1

!     1.1.2  LL_GFL

ALLOCATE(LL_GFL(IPPGFL))

LL_GFL(YLPPIC%IQ)=.FALSE.
LL_GFL(YLPPIC%IL)=YL%LACTIVE
LL_GFL(YLPPIC%ILRAD)=.FALSE.
LL_GFL(YLPPIC%II)=YI%LACTIVE
LL_GFL(YLPPIC%IIRAD)=.FALSE.
LL_GFL(YLPPIC%IRR)=.FALSE.
LL_GFL(YLPPIC%IS)=.FALSE.
LL_GFL(YLPPIC%IG)=.FALSE.
LL_GFL(YLPPIC%IH)=.FALSE.

!     1.1.3  LL_[X] for other variables 

LLRAIN=.FALSE.
LLOBS=.TRUE.
LLSPCH=.FALSE.
! NH effects are ignored for the time being in this routine.
LLPDEP=.FALSE.
LLWHALF=.FALSE.
LLWFULL=.FALSE.

!     1.1.4  Other variables.

ZDPBLC=17500._JPRB
DO JOBS=1,KLEN
  IF(PALTI(JOBS) == RMDI .OR. PALTI(JOBS) > 90000._JPRB) THEN
    ZTS2(JOBS)=PTS5(JOBS)
    PALTI(JOBS)=POROG(JOBS)
  ELSE
    ZTS2(JOBS)=PTS5(JOBS)+RDTDZ1*(PALTI(JOBS)-POROG(JOBS))/RG
  ENDIF
ENDDO

! allowed bounds for relative humidity.
ZRHBNDS(1)=0.0_JPRB
ZRHBNDS(2)=1.0_JPRB

!*    1.2  ARRAYS INITIALIZATIONS

!*      1.2.1  GFL: transfer into ZGFLF5. 

ALLOCATE(ZGFLF5(KDLEN,0:KFLEVG,IPPGFL))
ZGFLF5(1:KLEN,1:KFLEVG,YLPPIC%IQ)=PQF5(1:KLEN,1:KFLEVG)
ZGFLF5(1:KLEN,1:KFLEVG,YLPPIC%IL)=PCLWF5(1:KLEN,1:KFLEVG)
ZGFLF5(1:KLEN,1:KFLEVG,YLPPIC%ILRAD)=0.0_JPRB
ZGFLF5(1:KLEN,1:KFLEVG,YLPPIC%II)=PCIWF5(1:KLEN,1:KFLEVG)
ZGFLF5(1:KLEN,1:KFLEVG,YLPPIC%IIRAD)=0.0_JPRB
ZGFLF5(1:KLEN,1:KFLEVG,YLPPIC%IRR)=0.0_JPRB
ZGFLF5(1:KLEN,1:KFLEVG,YLPPIC%IS)=0.0_JPRB
ZGFLF5(1:KLEN,1:KFLEVG,YLPPIC%IG)=0.0_JPRB
ZGFLF5(1:KLEN,1:KFLEVG,YLPPIC%IH)=0.0_JPRB

!*      1.2.2 ALLOCATION OF THE LOCAL PP FIELD ARRAYS (GFL)

ALLOCATE(ZPPGFL(KDLEN,KDCOUNT,IPPGFL))

!*    1.3  DYNAMICS (NH and deep-layer features are currently ignored)

! ky: call to GPPREH+GPXYB+GPPREF (part 1.3) must be replaced by:
! CALL GPHPRE(KDLEN,KFLEVG,1,KLEN,YRVAB,PRESH5,PXYB=ZXYB5,PRESF=ZPRESF5)
! [ZLNPR5,ZALPH5] must be replaced by ZXYB5 (last dim YYTXYB%NDIM)

! Pressure,alpha,delta:
CALL GPPREH(KDLEN,1,KLEN,KFLEVG,YRVAB%VAH,YRVAB%VBH,PRESH5)
CALL GPXYB(KDLEN,1,KLEN,KFLEVG,YRVAB%VDELB,YRVAB%VC,PRESH5,ZUSL_DELP,&
 & ZUSL_RDELP,ZLNPR5,ZALPH5,ZUSL_RTGR,ZUSL_RPRES,ZUSL_RPP)  
CALL GPPREF(KDLEN,1,KLEN,KFLEVG,ZALPH5,PRESH5,ZPRESF5)

! R, CP and KAPA:
CALL GPRCP(KDLEN,1,KLEN,KFLEVG,PQ=ZGFLF5(1,1,YLPPIC%IQ),PQI=ZGFLF5(1,1,YLPPIC%II),&
 & PQL=ZGFLF5(1,1,YLPPIC%IL),PCP=ZUSL_CP,PR=ZR5,PKAP=ZKAPA5)  

! Geopotential height:
ZGEOPH5(1:KLEN,KFLEVG)=POROG(1:KLEN)
CALL GPGEO(KDLEN,1,KLEN,KFLEVG,ZGEOPH5,ZUSL_GEOPF,PTF5(1,1),ZR5,ZLNPR5,ZALPH5)

! Relative humidity RH:
CALL GPRH(.FALSE.,KDLEN,1,KLEN,KFLEVG,ZRHBNDS(2),ZRHBNDS(1),&
 & ZGFLF5(1,1,YLPPIC%IQ),PTF5(1,1),ZPRESF5,ZUSL_ES,ZRHF5(1,1))

! NH effects are ignored in this routine:
ZPD5(:,:)=0.0_JPRB

!*    1.4  PREPARATION TO INTERPOLATIONS

CALL FPPS(KDLEN,1,KLEN,KFLEVG,1,ZGEOPH5,PALTI,PTF5(1,1),&
 & ZR5,PRESH5,PTS5,ZEPS2)

!     ------------------------------------------------------------------

!*       2.    CALL TO APACHE.
!              ---------------

ZUSL_XF5(:,:)=0.0_JPRB
ZUSL_XPP2(:,:,:)=0.0_JPRB
CALL APACHE(KDLEN,1,KLEN,KFLEVG,KDCOUNT,IPPGFL,KPPM,YLPPIC,&
 & LLPDEP,LLWHALF,LLWFULL,LL_GFL,LLOBS,LLSPCH,ZRHBNDS,&
 & POROG,PALTI,ZDPBLC,PTS5,ZTS2,ZEPS2,PRESO,ZUSL_XPP2,&
 & PTF5,PUF5,PVF5,ZPD5,ZUSL_XF5,ZGFLF5,&
 & PRESH5,ZPRESF5,ZLNPR5,ZALPH5,ZR5,ZKAPA5,ZRHF5,&
 & ZTPP,ZUPP,ZVPP,ZPDPP,ZUSL_XPP2,ZUSL_XPP,ZPPGFL,ZZPP,ZHPP,ZPRESO2)

! ky: is it necessary (surely not necessary for 1:KFLEVG)?
PQF5(1:KLEN,0)=ZGFLF5(1:KLEN,0,YLPPIC%IQ)
PCLWF5(1:KLEN,0)=ZGFLF5(1:KLEN,0,YLPPIC%IL)
PCIWF5(1:KLEN,0)=ZGFLF5(1:KLEN,0,YLPPIC%II)

!     ------------------------------------------------------------------

!*       3.    FILL OUTPUT PXPP.
!              -----------------

IF (CDPAR == 'H') THEN
  PXPP(1:KLEN,1:KDCOUNT,1) = ZHPP(1:KLEN,1:KDCOUNT)
ELSEIF (CDPAR == 'U') THEN
  PXPP(1:KLEN,1:KDCOUNT,1) = ZUPP(1:KLEN,1:KDCOUNT)
  PXPP(1:KLEN,1:KDCOUNT,2) = ZVPP(1:KLEN,1:KDCOUNT)
ELSEIF (CDPAR == 'T') THEN
  PXPP(1:KLEN,1:KDCOUNT,1) = ZTPP(1:KLEN,1:KDCOUNT)
ELSEIF (CDPAR == 'Q') THEN
  PXPP(1:KLEN,1:KDCOUNT,1) = ZPPGFL(1:KLEN,1:KDCOUNT,YLPPIC%IQ)
ELSEIF (CDPAR == 'CLW') THEN
  PXPP(1:KLEN,1:KDCOUNT,1) = ZPPGFL(1:KLEN,1:KDCOUNT,YLPPIC%IL)
ELSEIF (CDPAR == 'CIW') THEN
  PXPP(1:KLEN,1:KDCOUNT,1) = ZPPGFL(1:KLEN,1:KDCOUNT,YLPPIC%II)
ELSEIF (CDPAR == 'Z') THEN
  PXPP(1:KLEN,1:KDCOUNT,1) = ZZPP(1:KLEN,1:KDCOUNT)
ELSE
  WRITE(NULOUT,'('' *** ERROR IN PPOBSAP'')')
  WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
ENDIF

!     ------------------------------------------------------------------

!*       4.    Modify the "observed" pressure to be used in CANARI.
!              ----------------------------------------------------

IF(LCANARI)THEN
  DO JOBS = 1 , KLEN
    DO JWAG = 1 , KCOUNT(JOBS)
      IBODY = MLNKH2B(JOBS)+KPNLV(JOBS,JWAG)-1
      ROBODY(IBODY,MDBRBPIO) = LOG(ZPRESO2(JOBS,JWAG))
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------
    
!*       5.    DEALLOCATIONS.
!              --------------

IF (ALLOCATED(LL_GFL)) DEALLOCATE(LL_GFL)
IF (ALLOCATED(ZGFLF5)) DEALLOCATE(ZGFLF5)
IF (ALLOCATED(ZPPGFL)) DEALLOCATE(ZPPGFL)

!**---------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PPOBSAP',1,ZHOOK_HANDLE)

END SUBROUTINE PPOBSAP
