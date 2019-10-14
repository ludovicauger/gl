SUBROUTINE PPOBSAP(YDGP5,ROBODY,KDBDY,KDCOUNT,KPNLV,CDPAR,KCOUNT, &
<<<<<<< HEAD
 & PRESO,PALTI,KDPP,PXPP)  
=======
 & PRESO,PALTI,KDPP,PXPP,YDPHY)  
>>>>>>> mf-CY46T1_bf.02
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
!           KPPM    : Number of interpolation methods in post-processing (in)
!           KFLEVG  : Number of model levels (NFLEVG)      (in)
!           PRESO   : Input "full pressure 2" for APACHE   (in)
!           PTF5    : T VALUES (MODEL) AT OB. POINTS       (in)
!           PQF5    : Q VALUES (MODEL) AT OB. POINTS       (in)
!           PCLWF5  : QL VALUES (MODEL) AT OB. POINTS      (in)
!           PCIWF5  : QI VALUES (MODEL) AT OB. POINTS      (in)
!           PUF5    : U VALUES (MODEL) AT OB. POINTS       (in)
!           PVF5    : V VALUES (MODEL) AT OB. POINTS       (in)
!           PTS5    : SURFACE TEMPERATURE                  (in)
!           PRESH5  : HALF LEVEL PRESS. AT OBS. POINTS     (in)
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
!      K. Yessad (Nov 2012): call GPHPRE.
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      P. Moll and C. Payan (Aug 2017) GOM+ refactoring
!****-------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LCANARI
USE YOMCST   , ONLY : RG
USE YOMSTA   , ONLY : RDTDZ1
USE YOMANCS  , ONLY : RMDI
!USE YOM_YGFL , ONLY : YGFL !CPtoclean
USE YOMVERT  , ONLY : TVERTICAL_GEOM
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE TYPE_GFLFLDS, ONLY: TYPE_IGFLFLD
<<<<<<< HEAD
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH
USE INTDYN_MOD,ONLY : YYTXYB
=======
USE GOM_MOD  , ONLY : GOM_MISSING_VALUE
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH
USE INTDYN_MOD,ONLY : YYTXYB
USE YOMPHY   , ONLY : TPHY
>>>>>>> mf-CY46T1_bf.02

!****-------------------------------------------------------------------

IMPLICIT NONE
TYPE(TYPE_GOM_PLUS), INTENT(IN)  :: YDGP5     ! Model variables at observation locations
<<<<<<< HEAD
TYPE(AVIEW), INTENT(INOUT)       :: ROBODY
=======
TYPE(IFS_DBASE_VIEW), INTENT(INOUT)  :: ROBODY
>>>>>>> mf-CY46T1_bf.02
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY
INTEGER(KIND=JPIM),INTENT(IN)    :: KDCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPNLV(YDGP5%NDLEN,KDBDY) 
CHARACTER(LEN=3)  ,INTENT(IN)    :: CDPAR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCOUNT(YDGP5%NDLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESO(YDGP5%NDLEN,KDCOUNT) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PALTI(YDGP5%NDLEN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDPP
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PXPP(YDGP5%NDLEN,KDCOUNT,KDPP)   ! Processed ouput (IDLEN,IDCOUNT,IDPP)
<<<<<<< HEAD
=======
TYPE(TPHY)        ,INTENT(IN)    :: YDPHY
>>>>>>> mf-CY46T1_bf.02

!****-------------------------------------------------------------------

REAL(KIND=JPRB) :: ZDPBLC, ZRHBNDS(2)
REAL(KIND=JPRB) :: ZTS2(YDGP5%NDLEN),ZEPS2(YDGP5%NDLEN)
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN,KDCOUNT) :: ZUPP,ZVPP,ZTPP,ZPDPP,ZHPP,ZZPP,ZPRESO2
REAL(KIND=JPRB),ALLOCATABLE :: ZGFLF5(:,:,:),ZPPGFL(:,:,:) 

REAL(KIND=JPRB) :: ZUSL_XF5(YDGP5%NDLEN,0:YDGP5%NFLEVG)
REAL(KIND=JPRB) :: ZUSL_XPP(YDGP5%NDLEN,KDCOUNT)
REAL(KIND=JPRB) :: ZUSL_XPP2(YDGP5%NDLEN,KDCOUNT,0:1)

REAL(KIND=JPRB) :: ZRHF5(YDGP5%NDLEN,YDGP5%NFLEVG)
REAL(KIND=JPRB) :: ZPD5(YDGP5%NDLEN,YDGP5%NFLEVG)

! COMPUTED VIA GP.. ROUTINES BUT NOT USED ELSEWHERE IN THIS ROUTINE:
REAL(KIND=JPRB) :: ZUSL_ES(YDGP5%NDLEN,YDGP5%NFLEVG)

INTEGER(KIND=JPIM) :: IBODY,JOBS,JWAG
INTEGER(KIND=JPIM) :: IPPGFL

LOGICAL,ALLOCATABLE :: LL_GFL(:)
LOGICAL :: LLRAIN,LLOBS,LLSPCH,LLPDEP,LLWHALF,LLWFULL,LLNEIGE
TYPE(TYPE_IGFLFLD) :: YLPPIC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!****-------------------------------------------------------------------

#include "apache.intfb.h"
#include "fpps.intfb.h"
#include "gprh.intfb.h"


!****-------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PPOBSAP',0,ZHOOK_HANDLE)
ASSOCIATE(NDLEN=>YDGP5%NDLEN, NLEN=>YDGP5%NDLEN, NFLEVG=>YDGP5%NFLEVG, &
<<<<<<< HEAD
 & NPPM=>YDGP5%NPPM, YI=>YGFL%YI, YL=>YGFL%YL)
=======
 & NPPM=>YDGP5%NPPM, VGEOM=>YDGP5%VGEOM, LNEIGE=>YDPHY%LNEIGE)!CPtoclean, YI=>YGFL%YI, YL=>YGFL%YLE)
>>>>>>> mf-CY46T1_bf.02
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
LL_GFL(YLPPIC%IL)=.NOT.ANY(YDGP5%CLWF==GOM_MISSING_VALUE)
LL_GFL(YLPPIC%ILRAD)=.FALSE.
LL_GFL(YLPPIC%II)=.NOT.ANY(YDGP5%CIWF==GOM_MISSING_VALUE)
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
DO JOBS=1,NLEN
  IF(PALTI(JOBS) == RMDI .OR. PALTI(JOBS) > 90000._JPRB) THEN
    ZTS2(JOBS)=YDGP5%TS(JOBS,IH)
    PALTI(JOBS)=YDGP5%OROG(JOBS,IH)
  ELSE
    ZTS2(JOBS)=YDGP5%TS(JOBS,IH)+RDTDZ1*(PALTI(JOBS)-YDGP5%OROG(JOBS,IH))/RG
  ENDIF
ENDDO

! allowed bounds for relative humidity.
ZRHBNDS(1)=0.0_JPRB
ZRHBNDS(2)=1.0_JPRB

!*    1.2  ARRAYS INITIALIZATIONS

!*      1.2.1  GFL: transfer into ZGFLF5. 

ALLOCATE(ZGFLF5(NDLEN,NFLEVG,IPPGFL))
ZGFLF5(1:NLEN,1:NFLEVG,YLPPIC%IQ)=YDGP5%QF(1:NLEN,1:NFLEVG,IH)
ZGFLF5(1:NLEN,1:NFLEVG,YLPPIC%IL)=YDGP5%CLWF(1:NLEN,1:NFLEVG,IH)
ZGFLF5(1:NLEN,1:NFLEVG,YLPPIC%ILRAD)=0.0_JPRB
ZGFLF5(1:NLEN,1:NFLEVG,YLPPIC%II)=YDGP5%CIWF(1:NLEN,1:NFLEVG,IH)
ZGFLF5(1:NLEN,1:NFLEVG,YLPPIC%IIRAD)=0.0_JPRB
ZGFLF5(1:NLEN,1:NFLEVG,YLPPIC%IRR)=0.0_JPRB
ZGFLF5(1:NLEN,1:NFLEVG,YLPPIC%IS)=0.0_JPRB
ZGFLF5(1:NLEN,1:NFLEVG,YLPPIC%IG)=0.0_JPRB
ZGFLF5(1:NLEN,1:NFLEVG,YLPPIC%IH)=0.0_JPRB

!*      1.2.2 ALLOCATION OF THE LOCAL PP FIELD ARRAYS (GFL)

ALLOCATE(ZPPGFL(NDLEN,KDCOUNT,IPPGFL))

!*    1.3  DYNAMICS (NH and deep-layer features are currently ignored)

!CP it would seem logical to move GPRH towards gom_plus (and create rhu/svp gom+),
! called at least (in obsop context) from obsop_radar/ppnew (through pprh)
! Note the first arg ".TRUE." is under key LECMWF (w/o effect in MF context),
! clearer if it was an optional arg I think

! Relative humidity RH:
CALL GPRH(.TRUE.,NDLEN,1,NLEN,NFLEVG,ZRHBNDS(2),ZRHBNDS(1),&
 & ZGFLF5(1,1,YLPPIC%IQ),YDGP5%TF(:,:,IH),YDGP5%PRESF(:,:,IH),ZUSL_ES,ZRHF5)

! NH effects are ignored in this routine:
ZPD5(:,:)=0.0_JPRB

!*    1.4  PREPARATION TO INTERPOLATIONS

CALL FPPS(NDLEN,1,NLEN,NFLEVG,1,YDGP5%GEOPH(:,:,IH),PALTI,YDGP5%TF(:,:,IH),&
 & YDGP5%RF(:,:,IH),YDGP5%PRESH(:,:,IH),YDGP5%TS(:,IH),ZEPS2)

!     ------------------------------------------------------------------

!*       2.    CALL TO APACHE.
!              ---------------

ZUSL_XF5(:,:)=0.0_JPRB
ZUSL_XPP2(:,:,:)=0.0_JPRB

<<<<<<< HEAD
CALL APACHE(NDLEN,1,NLEN,NFLEVG,KDCOUNT,IPPGFL,NPPM,YLPPIC,&
 & LLPDEP,LLWHALF,LLWFULL,LL_GFL,LLOBS,LLSPCH,ZRHBNDS,&
 & YDGP5%OROG(:,IH),PALTI,ZDPBLC,YDGP5%TS(:,IH),ZTS2,ZEPS2,PRESO,ZUSL_XPP2,&
=======
CALL APACHE(LNEIGE,NDLEN,1,NLEN,NFLEVG,KDCOUNT,IPPGFL,NPPM,YLPPIC,&
 & LLPDEP,LLWHALF,LLWFULL,LL_GFL,LLOBS,LLSPCH,ZRHBNDS,&
 & YDGP5%OROG(:,IH),PALTI,ZDPBLC,YDGP5%TS(:,IH),ZTS2,ZEPS2,PRESO,ZUSL_XPP2,VGEOM, &
>>>>>>> mf-CY46T1_bf.02
 & YDGP5%TF(:,:,IH),YDGP5%UF(:,:,IH),YDGP5%VF(:,:,IH),ZPD5,ZUSL_XF5,&
 & ZGFLF5,YDGP5%PRESH(:,:,IH),YDGP5%PRESF(:,:,IH),YDGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),&
 & YDGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),YDGP5%RF(:,:,IH),YDGP5%KAP(:,:,IH),ZRHF5,&
 & ZTPP,ZUPP,ZVPP,ZPDPP,ZUSL_XPP2,ZUSL_XPP,ZPPGFL,ZZPP,ZHPP,ZPRESO2)

!     ------------------------------------------------------------------

!*       3.    FILL OUTPUT PXPP.
!              -----------------

IF (CDPAR == 'H') THEN
  PXPP(1:NLEN,1:KDCOUNT,1) = ZHPP(1:NLEN,1:KDCOUNT)
ELSEIF (CDPAR == 'U') THEN
  PXPP(1:NLEN,1:KDCOUNT,1) = ZUPP(1:NLEN,1:KDCOUNT)
  PXPP(1:NLEN,1:KDCOUNT,2) = ZVPP(1:NLEN,1:KDCOUNT)
ELSEIF (CDPAR == 'T') THEN
  PXPP(1:NLEN,1:KDCOUNT,1) = ZTPP(1:NLEN,1:KDCOUNT)
ELSEIF (CDPAR == 'Q') THEN
  PXPP(1:NLEN,1:KDCOUNT,1) = ZPPGFL(1:NLEN,1:KDCOUNT,YLPPIC%IQ)
ELSEIF (CDPAR == 'CLW') THEN
  PXPP(1:NLEN,1:KDCOUNT,1) = ZPPGFL(1:NLEN,1:KDCOUNT,YLPPIC%IL)
ELSEIF (CDPAR == 'CIW') THEN
  PXPP(1:NLEN,1:KDCOUNT,1) = ZPPGFL(1:NLEN,1:KDCOUNT,YLPPIC%II)
ELSEIF (CDPAR == 'Z') THEN
  PXPP(1:NLEN,1:KDCOUNT,1) = ZZPP(1:NLEN,1:KDCOUNT)
ELSE
  WRITE(NULOUT,'('' *** ERROR IN PPOBSAP'')')
  WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
ENDIF

!     ------------------------------------------------------------------

!*       4.    Modify the "observed" pressure to be used in CANARI.
!              ----------------------------------------------------

IF(LCANARI)THEN
  DO JOBS = 1 , NLEN
    DO JWAG = 1 , KCOUNT(JOBS)
      IBODY = ROBODY%REPORT_START_ROW(JOBS)+KPNLV(JOBS,JWAG)-1
      ROBODY%BODY%MF_LOG_P(IBODY) = LOG(ZPRESO2(JOBS,JWAG))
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
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('PPOBSAP',1,ZHOOK_HANDLE)


END SUBROUTINE PPOBSAP
