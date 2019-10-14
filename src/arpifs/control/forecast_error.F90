SUBROUTINE FORECAST_ERROR(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YD_BACKGROUND,YD_TRAJEC,YDJOT,&
 & YDVARBC,YDTCV5,YDTCV_BGC,YDGOM,YDGOM5,YDODB)

!     *FORECAST_ERROR*  - Controls forecast error computation. 

!     Purpose.
!     --------
!           Controls forecast error computation.

!     Interface.
!     ----------
!        *CALL* *FORECAST_ERROR

!     Externals.   SIM4D  - simulator (for X computes J and grad(J) )
!     ----------   SCAAS  - scalar product computation
!                  GRTEST - test of gradient
!                  CTONB  - change of base (for M1QN3 only)
!                  CTCAB  - change of base inverse (for M1QN3 only)
!                  CONGRAD- minimization algorithm (X = 2 or 3)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Y. Tremolet   (Split from CVA1)

!     Modifications.
!     --------------
!        Original : 00-06-16
!        02-08-07 Y.Tremolet   Use control_vectors.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        Y.Tremolet    18-Mar-2004 Tests of 4D-Var components
!        D.Dee         19-Mar-2004 Variational bias correction
!        G. Radnoti    03-Dec-2004 Backward tl propagation
!        G.Desroziers  28-Feb-2008 Possible computation of ensemble bg error variance
!        Y.Tremolet    17-Feb-2009 Added ADJOTEST
!        L.Berre       03-Mar-2011 Calculation of ensemble inflation factor
!        V.Guidard     12-Jun-2012 Call WRITE_CTLVEC_GRIB only if L_CHECK_GRADIENT
!        M.Fisher      15-Feb-2013 Introcude CVA_STRUCT and SCALP_STRUCT
!        Y.Michel      10-Mar-2015 Local Correlation Tensor
!        A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!        V.Chabot      27-Janv-2016 Renormalisation coefficient for wavelet correlation matrix 
!        Y.Michel      02-Feb-2016 Calculation of ensemble inflation (LAM)
!        S. Massart    August 2017 Add YDODB to the Interface with GRTEST
!        Y.Michel      26_Sep-2017 diagnose B column

!     ------------------------------------------------------------------

USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE TYPE_MODEL         , ONLY : MODEL
USE FIELDS_MOD         , ONLY : FIELDS
USE MTRAJ_MOD          , ONLY : MTRAJ
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMVAR             , ONLY : CFNSIGF, NSIM4D, NBGVECS, NITER, NITER_MIN,&
 &                              CFNSIGA, LWRISIGA ,CFNSIGB, LWRISIGB, NSIM4DL, LWRISIGF, LGCV,&
 &                              LGCVJO, LJC, LJCDFI, NITERGCV, GCVJO, RCVGE, L3DFGAT, NPCVECS,&
 &                              R_NORM_REDUCTION_ABORT_LEVEL, L_CHECK_CONVERGENCE,&
 &                              NUPTRA, LSKIPMIN, NDIAG, RDX, LTOVSCV,&
 &                              L_INFO_CONTENT, N_INFO_CONTENT_METHOD, N_INFO_CONTENT_SEED ,&
 &                              N_DIAGS_CONVERGENCE, N_DIAGS_EIGENVECS, EVBCGL, LVARBC, LPROPTL,&
 &                              L_ABS_CONVERGENCE, L_INFO_CONVERGENCE, RTOL_CHECK_GRADIENT,&
 &                              LBACKGE, LMODERR, LJBIMPACT, LBACKGECV,&
 &                              L_CHECK_GRADIENT, LDIAG_LCT, LINITCV, LBACKGERENORM
USE YOMDIAGVAR         , ONLY : DIAG_4DVAR
USE YOMCMA             , ONLY : NRESUPD
USE YOMCVA             , ONLY : CVA_STRUCT, SCALP_STRUCT
USE YOMJG              , ONLY : JB_STRUCT
USE JO_TABLE_MOD       , ONLY : JO_TABLE
USE YOMCT0             , ONLY : LBACKG, LOBS, LSIMOB, LECMWF, LELAM
USE YOMCT1             , ONLY : N1POS, N1GDI, N1SDI
USE YOMLUN             , ONLY : NULOUT, NULERR
USE YOMVRTL            , ONLY : LIDMODEL
USE YOMSP              , ONLY : SPAINI
USE YOMTRAJ            , ONLY : TRAJ_TYPE
USE YOMANCS            , ONLY : RMDI
USE YOMVCGL            , ONLY : YVCGLEV, RCGLEV, NVCGLEV
USE TESTVAR_MIX        , ONLY : NTESTVAR, LINTEST, LTLTEST, LADTEST, LGRTEST, LTESTANY
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=),&
 &                              ALLOCATE_SPEC, DEALLOCATE_SPEC
USE VARBC_CLASS        , ONLY : CLASS_VARBC
USE TOVSCV_BGC_MOD     , ONLY : TOVSCV_BGC
USE TOVSCV_MOD         , ONLY : TOVSCV,CREATE_TOVSCV
USE SUPERGOM_CLASS     , ONLY : CLASS_SUPERGOM
USE YOMSPJB            , ONLY : SPA7
USE DBASE_MOD          , ONLY : DBASE
USE CONTROL_VECTORS_MOD
USE RANDOM_NUMBERS_MIX

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY !! INOUT needed for call to SIM4D
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL
TYPE(TRAJ_TYPE)     ,INTENT(INOUT) :: YD_BACKGROUND
TYPE(TRAJ_TYPE)     ,INTENT(IN)    :: YD_TRAJEC
TYPE(JO_TABLE)      ,INTENT(INOUT) :: YDJOT
TYPE(CLASS_VARBC)   ,INTENT(INOUT) :: YDVARBC
TYPE(TOVSCV)        ,INTENT(INOUT) :: YDTCV5
TYPE(TOVSCV_BGC)    ,INTENT(INOUT) :: YDTCV_BGC
TYPE(CLASS_SUPERGOM),INTENT(INOUT) :: YDGOM
TYPE(CLASS_SUPERGOM),INTENT(INOUT) :: YDGOM5
CLASS(DBASE)        ,INTENT(INOUT) :: YDODB


! * LOCAL TYPE "control_vector" VARIABLES:
EXTERNAL PROSCA
TYPE(CONTROL_VECTOR) :: YL_ZLANCZOS, YL_ZVAZXAN, YL_ZVAZGAN
TYPE(CONTROL_VECTOR) :: YLCGLWK(NITER+1)

TYPE(RANDOMNUMBERSTREAM) :: YL_RANDOM_STREAM_INFO
TYPE(TOVSCV) :: YLTCV
INTEGER(KIND=JPIM) :: INOBS, ITER, INDIC, IDUM, INVECS, J, JJ
INTEGER(KIND=JPIM) :: IGRIB(YDMODEL%YRML_GCONF%YRDIMF%NS3D+YDMODEL%YRML_GCONF%YRDIMF%NS2D)

LOGICAL :: LLJC, LLJCDFI, LLGOLUB, LLFAIL

REAL(KIND=JPRB) :: ZEPS, ZF, ZFI, ZGI, ZFE, ZGE, ZGCV, ZGOLUBL_INV, ZGOLUBU_INV,&
 & ZGOLUBL_LOG, ZGOLUBU_LOG, ZVAZGNO
REAL(KIND=JPRB) :: ZWORK(NITER+1,4)
REAL(KIND=JPRB), ALLOCATABLE :: ZRAND(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "bgvecs.intfb.h"
#include "bgevecs.intfb.h"
#include "chavarin.intfb.h"
#include "congrad.intfb.h"
#include "estsig.intfb.h"
#include "estsiga.intfb.h"
#include "grtest.intfb.h"
#include "inflcalc.intfb.h"
#include "einflation_calc.intfb.h"
#include "savmini.intfb.h"
#include "prt_ctlvec_norms.intfb.h"
#include "scaas.intfb.h"
#include "setran.intfb.h"
#include "sim4d.intfb.h"
#include "writeoba.intfb.h"
#include "writesd.intfb.h"
#include "xformev.intfb.h"
#include "tltest.intfb.h"
#include "adtest.intfb.h"
#include "litest.intfb.h"
#include "prt_conv_diags.intfb.h"
#include "save_evecs.intfb.h"
#include "tlprop.intfb.h"
#include "write_ctlvec_grib.intfb.h"
#include "sujbvarens.intfb.h"
#include "adjotest.intfb.h"
#include "djbdy.intfb.h"
#include "writelct.intfb.h"
#include "sujbwavrenorm.intfb.h"
#include "ediagb_psot.intfb.h"
!     ------------------------------------------------------------------

!        1.2 Diagnose background error spread and/or setup, 
!            and inflation factor
!            ----------------------------------------------

IF (LHOOK) CALL DR_HOOK('FORECAST_ERROR',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, &
 & YDGMV5=>YDMTRAJ%YRGMV5, &
 & YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDSP=>YDFIELDS%YRSPEC, YDCFU=>YDFIELDS%YRCFU, YDXFU=>YDFIELDS%YRXFU, &
 & YDGEM=>YDGEOMETRY%YRGEM, &
 & YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP, YDDIMF=>YDMODEL%YRML_GCONF%YRDIMF)

ASSOCIATE(NSMAX=>YDDIM%NSMAX, NUMP=>YDDIM%NUMP, &
 & NS2D=>YDDIMF%NS2D, NS3D=>YDDIMF%NS3D, &
 & NGRBSP3=>YDDIMF%NGRBSP3,NGRBSP2=>YDDIMF%NGRBSP2, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, &
 & MYMS=>YDLAP%MYMS, &
 & NALLMS=>YDMP%NALLMS, NPSURF=>YDMP%NPSURF, NPTRLL=>YDMP%NPTRLL, &
 & NPTRMS=>YDMP%NPTRMS, NUMLL=>YDMP%NUMLL)
IF (LBACKG) THEN
<<<<<<< HEAD
  IF (LBACKGECV) THEN
    WRITE(NULOUT,*) '--- Variational job : Diagnose background ',&
     & 'error variance of control variables from ensemble vectors --'
    CALL SUJBVARENS(YDGEOMETRY)
  ELSE
     IF (JB_STRUCT%CONFIG%LINFLATCALC .AND. LELAM) THEN
        CALL EINFLATION_CALC(YDGEOMETRY,YDGFL,YDGFL5,YDSURF)
     ELSE
        IF (LBACKGE) THEN
           WRITE(NULOUT,*) '--- Variational job : Diagnose background ',&
                & 'error variance of full variables from ensemble vectors ---'
           CALL BGEVECS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
           IF(LWRISIGB) THEN 
              CALL WRITESD(YDGEOMETRY,'sigmab_ens_fullv','eb')
              IF(LDIAG_LCT) THEN
                 CALL WRITELCT(YDGEOMETRY,'lctz_ens_fullv','eb','Z')
                 CALL WRITELCT(YDGEOMETRY,'lctm_ens_fullv','eb','M')
                 CALL WRITELCT(YDGEOMETRY,'lctzm_ens_fullv','eb','C')
              ENDIF
           ENDIF
        ENDIF
!
        WRITE(NULOUT,*) '--- Variational job : Diagnose background ',&
             & 'error setup ----------------------------'
        LBACKGE=.FALSE.
        CALL BGVECS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
        IF(LWRISIGB) THEN 
           CALL WRITESD(YDGEOMETRY,CFNSIGB,'eb')
           IF(LDIAG_LCT) THEN
              CALL WRITELCT(YDGEOMETRY,'lctz_b_fullv','eb','Z')
              CALL WRITELCT(YDGEOMETRY,'lctm_b_fullv','eb','M')
              CALL WRITELCT(YDGEOMETRY,'lctzm_b_fullv','eb','C')
           ENDIF
        ENDIF
        IF (JB_STRUCT%CONFIG%LINFLATCALC) THEN
           CALL INFLCALC(YDDIMV)
        ENDIF
     ENDIF
  ENDIF
  IF(LBACKGERENORM) THEN 
     WRITE(NULOUT,*) '---- Variational job: Compute renormalisation coefficient',&
      & 'for the wavelet correlation matrix  -------------------'
     CALL SUJBWAVRENORM(YDGEOMETRY,YDFIELDS,YDMTRAJ,JB_STRUCT)
  ENDIF
=======
   IF(JB_STRUCT%CONFIG%LJB_PSOT) THEN
      WRITE(NULOUT,*) '--- Variational job : Diagnose background ',&
           & 'error covariance by pseudo single obs test --'
      IF (LELAM) CALL EDIAGB_PSOT(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,JB_STRUCT)
   ELSEIF (LBACKGECV) THEN
      WRITE(NULOUT,*) '--- Variational job : Diagnose background ',&
           & 'error variance of control variables from ensemble vectors --'
      CALL SUJBVARENS(YDGEOMETRY,YDMODEL,YDSP)
   ELSE
      IF (JB_STRUCT%CONFIG%LINFLATCALC .AND. LELAM) THEN
         CALL EINFLCALC(YDGEOMETRY,YDGFL,YDGFL5,YDSURF,YDMODEL,YDSP,YDCFU,YDXFU)
      ELSE
         IF (LBACKGE) THEN
            WRITE(NULOUT,*) '--- Variational job : Diagnose background ',&
                 & 'error variance of full variables from ensemble vectors ---'
            CALL BGEVECS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL)
            IF(LWRISIGB) THEN 
               CALL WRITESD(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,'sigmab_ens_fullv','eb')
               IF(LDIAG_LCT) THEN
                  CALL WRITELCT(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,'lctz_ens_fullv','eb','Z')
                  CALL WRITELCT(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,'lctm_ens_fullv','eb','M')
                  CALL WRITELCT(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,'lctzm_ens_fullv','eb','C')
               ENDIF
            ENDIF
         ENDIF
         WRITE(NULOUT,*) '--- Variational job : Diagnose background ',&
              & 'error setup ----------------------------'
         LBACKGE=.FALSE.
        CALL BGVECS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDTCV5,YDTCV_BGC,YDGOM,YDGOM5)
         IF(LWRISIGB) THEN 
            CALL WRITESD(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,CFNSIGB,'eb')
            IF(LDIAG_LCT) THEN
               CALL WRITELCT(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,'lctz_b_fullv','eb','Z')
               CALL WRITELCT(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,'lctm_b_fullv','eb','M')
               CALL WRITELCT(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,'lctzm_b_fullv','eb','C')
            ENDIF
         ENDIF
         IF (JB_STRUCT%CONFIG%LINFLATCALC) THEN
            CALL INFLCALC(YDDIMV)
         ENDIF
      ENDIF
   ENDIF
   IF(LBACKGERENORM) THEN 
      WRITE(NULOUT,*) '---- Variational job: Compute renormalisation coefficient',&
           & 'for the wavelet correlation matrix  -------------------'
      CALL SUJBWAVRENORM(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL%YRML_GCONF,JB_STRUCT)
   ENDIF
>>>>>>> mf-CY46T1_bf.02
ENDIF

IF (.NOT. LECMWF .AND. (NITER <= 1) ) THEN
  IF (LHOOK) CALL DR_HOOK('FORECAST_ERROR',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!     ------------------------------------------------------------------

!        2.  Compute initial cost-function and gradient.
!            -------------------------------------------

WRITE(NULOUT,*) '--- Variational job : initial call to ',&
 & 'simulator ----------------------------'  

IF (L3DFGAT) THEN
  LIDMODEL=.TRUE.
ENDIF
CALL CREATE_TOVSCV(YLTCV)
IDUM=-999
ZF=0.0_JPRB
NSIM4D=0
N1POS=1
N1SDI=1
N1GDI=1
IF (LPROPTL) THEN
  IGRIB(1:NS3D)=NGRBSP3(:)
  IGRIB(NS3D+1:NS3D+NS2D)=NGRBSP2(:)
  CALL ALLOCATE_SPEC(SPAINI,NFLEVL,NFLEVG,NUMP,MYMS,NSMAX,0,NALLMS,NPTRMS,&
   & NUMLL,NPTRLL,NPSURF,NS3D,NS2D,IGRIB)
  SPAINI = 0.0_JPRB
ENDIF
CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,4,IDUM,CVA_STRUCT%YVAZX,ZF,CVA_STRUCT%YVAZG,NSIM4D,YDJOT,YDVARBC,YDTCV5,YDGOM,YLTCV,YDTCV_BGC,YDGOM5,YDODB)
ZVAZGNO=0.0_JPRB
ZFI=ZF
CALL SCAAS(IDUM,CVA_STRUCT%YVAZG,CVA_STRUCT%YVAZG,ZVAZGNO)
ZGI=ZVAZGNO
WRITE(UNIT=NULOUT,FMT='('' INITIAL GRADIENT NORM SQUARED : ''&
 & ,E14.7,'' COST FUNCTION : '',E14.7)')&
 & ZGI,ZFI  

IF (NTESTVAR==1 .OR. NTESTVAR==3) THEN
  LTESTANY=.TRUE.
  NDIAG=0
  N1POS=0
  N1SDI=1
  N1GDI=0
  IF (LINTEST) CALL LITEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CVA_STRUCT%YVAZX,YDVARBC,YDTCV_BGC)
  IF (LADTEST) CALL ADTEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDTCV_BGC)
  IF (LADTEST) CALL ADJOTEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDTCV5,YDTCV_BGC,YDGOM,YDGOM5,YDODB)
! TL test cannot be run before the minimisation without changing the
! result. This is in particular due to the switches and values which
! are changed in CVA1 after the call to CNT2. These changes cannot
! be switched on and off easily for the test and then back again. If
! you don't mind this, uncomment the following line.
! Otherwise, just dream of a future where the IFS would be modular...
! GR: reproducibility seems to be solved, but here tltest is still useless
! IF (LTLTEST) CALL TLTEST(CVA_STRUCT%YVAZX)
  IF (LGRTEST) CALL GRTEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDGOM,YDGOM5,PROSCA,CVA_STRUCT%YVAZX,RDX,8,NULOUT,YDODB)
  NDIAG=1
  LTESTANY=.FALSE.
ENDIF

!     ------------------------------------------------------------------

!        3.    Minimization.
!              -------------

!        3.1   Initialize.

IF (L_ABS_CONVERGENCE) THEN
  ZEPS=SQRT(RCVGE/ZGI)
ELSE
  ZEPS=RCVGE
ENDIF
ITER=NITER
N1POS=0
N1SDI=0
N1GDI=0

CALL ALLOCATE_CTLVEC(YL_ZLANCZOS)
DO JJ=1,NITER+1
  CALL ALLOCATE_CTLVEC(YLCGLWK(JJ))
ENDDO

IF (L_INFO_CONTENT) THEN

!== For the analysis-difference method, compute and save the unperturbed analysis

  IF (N_INFO_CONTENT_METHOD==2) THEN
    ITER=NITER/2
    INVECS=ITER+1
    CALL CONGRAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CVA_STRUCT%YVAZX,CVA_STRUCT%YVAZG,YL_ZLANCZOS,ZEPS,EVBCGL,ITER,INVECS,&
     & NITER_MIN,&
     & ZGOLUBU_INV,ZGOLUBL_INV,ZGOLUBU_LOG,ZGOLUBL_LOG,&
     & YLCGLWK,ZWORK,&
     & LDEVECS=.FALSE.,LDSOLVE=.TRUE.,LD_LGOLUB=.FALSE.,&
     & LD_INFO_CONVERGENCE=L_INFO_CONVERGENCE,YDVARBC=YDVARBC,YDGOM=YDGOM,YDGOM5=YDGOM5,YDODB=YDODB,YDJOT=YDJOT)
    CALL ALLOCATE_CTLVEC(YL_ZVAZXAN)
    YL_ZVAZXAN=CVA_STRUCT%YVAZX
  ENDIF

!== generate random vector in the Euclidean inner-prouct space
  ALLOCATE (ZRAND(YL_ZLANCZOS%NSIZEG))
  CALL SETRAN (N_INFO_CONTENT_SEED,YL_RANDOM_STREAM_INFO)
  CALL UNIFORM_DISTRIBUTION (ZRAND,YL_RANDOM_STREAM_INFO)
  WHERE (ZRAND(:)>0.5_JPRB)
    ZRAND(:)=1.0_JPRB
  ELSEWHERE
    ZRAND(:)=-1.0_JPRB
  ENDWHERE
  YL_ZLANCZOS = ZRAND(:)
  DEALLOCATE (ZRAND)
  YL_ZLANCZOS%DATA = YL_ZLANCZOS%DATA * SCALP_STRUCT%YRSCALPSQRT%DATA

  IF (N_INFO_CONTENT_METHOD==1) THEN
    LLGOLUB = .TRUE.
  ELSEIF (N_INFO_CONTENT_METHOD==2) THEN
    ITER = NITER/2

!== save the perturbation
    CALL ALLOCATE_CTLVEC(YL_ZVAZGAN)
    YL_ZVAZGAN=YL_ZLANCZOS

!== take the perturbation to model space and perturb the background
    YL_ZLANCZOS%DATA = -YL_ZLANCZOS%DATA * SCALP_STRUCT%YRSCALPSQRT%DATA
    CALL CHAVARIN(YDGEOMETRY,YDMTRAJ,YDFIELDS,YDMODEL,YL_ZLANCZOS,YD_BACKGROUND,YD_TRAJEC, &
 & YDVARBC,JB_STRUCT,YLTCV,YDTCV_BGC)
!   CALL ABOR1('THIS OPTION IS BROKEN BECAUSE SPA7 NO LONGER EXISTS')
    SPA7 = YDFIELDS%YRSPEC  !! was SPA3
    IF(LTOVSCV) THEN
      WHERE(YDTCV_BGC%TOVSCVBG(:,:) /= RMDI) YDTCV_BGC%TOVSCVBG(:,:) = YDTCV5%TOVSCVX(:,:)
    ENDIF


!== calculate starting gradient for the perturbed analysis
    CVA_STRUCT%YVAZX=0.0_JPRB
    CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,4,IDUM,CVA_STRUCT%YVAZX,ZF,CVA_STRUCT%YVAZG,NSIM4D,YDJOT,YDVARBC,YDTCV5,YDGOM,YLTCV,YDTCV_BGC,YDGOM5,YDODB)
    YL_ZLANCZOS = CVA_STRUCT%YVAZG
    LLGOLUB = .FALSE.
  ENDIF
ELSE
  YL_ZLANCZOS = CVA_STRUCT%YVAZG
  YL_ZLANCZOS%DATA = -CVA_STRUCT%YVAZG%DATA
  LLGOLUB = .FALSE.
ENDIF

!        3.3   Minimize.

WRITE(NULOUT,*) '--- Variational job : minimization ',&
 & '(Lanczos method)-----------'  

INVECS=ITER+1
CALL CONGRAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CVA_STRUCT%YVAZX,CVA_STRUCT%YVAZG,YL_ZLANCZOS,ZEPS,EVBCGL,ITER,INVECS,&
 & NITER_MIN,&
 & ZGOLUBU_INV,ZGOLUBL_INV,ZGOLUBU_LOG,ZGOLUBL_LOG,&
 & YLCGLWK,ZWORK,&
 & LDEVECS=.TRUE.,LDSOLVE=.TRUE.,LD_LGOLUB=LLGOLUB,&
 & LD_INFO_CONVERGENCE=L_INFO_CONVERGENCE,PRITZMAX=DIAG_4DVAR%CONDNUM,YDVARBC=YDVARBC,YDGOM=YDGOM,YDGOM5=YDGOM5,YDODB=YDODB,YDJOT=YDJOT)
CALL DEALLOCATE_CTLVEC(YL_ZLANCZOS)

IF (L_INFO_CONTENT) THEN
  IF (N_INFO_CONTENT_METHOD==1) THEN
    WRITE (NULOUT,*) 'Entropy reduction (upper bound) =',ZGOLUBU_LOG
    WRITE (NULOUT,*) 'Entropy reduction (lower bound) =',ZGOLUBL_LOG
    WRITE (NULOUT,*) 'Degrees of freedom for signal (upper bound) =',ZGOLUBU_INV
    WRITE (NULOUT,*) 'Degrees of freedom for signal (lower bound) =',ZGOLUBL_INV
  ELSEIF (N_INFO_CONTENT_METHOD==2) THEN
    CVA_STRUCT%YVAZX%DATA=(CVA_STRUCT%YVAZX%DATA-YL_ZVAZXAN%DATA) * SCALP_STRUCT%YSCALPSQRT%DATA
    ZVAZGNO = -DOT_PRODUCT (YL_ZVAZGAN,CVA_STRUCT%YVAZX)
    WRITE (NULOUT,*) 'Degrees of freedom for signal = ',ZVAZGNO
    CALL DEALLOCATE_CTLVEC(YL_ZVAZXAN)
    CALL DEALLOCATE_CTLVEC(YL_ZVAZGAN)
  ENDIF
ENDIF

IF (LJBIMPACT) CALL DJBDY(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,ITER,NITER,YLCGLWK,ZWORK,CVA_STRUCT%YVAZX,CVA_STRUCT%YVAZ0,YDJOT,YDVARBC)

! Transform the eigenvectors to model space and calculate analysis error variance

INVECS = NPCVECS + NVCGLEV
IF (INVECS>0) CALL XFORMEV(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,INVECS,.TRUE.,YD_BACKGROUND,&
 & YD_TRAJEC,YDVARBC,YDTCV5,YDTCV_BGC,JB_STRUCT,YDGOM=YDGOM,YDGOM5=YDGOM5)

!     ------------------------------------------------------------------

!        4.    Test of the quality of the minimization.
!              ----------------------------------------

!        4.1   Diagnose decrease of cost-function and gradient norm.

CALL ALLOCATE_CTLVEC(YL_ZLANCZOS)
YL_ZLANCZOS%DATA(:) = CVA_STRUCT%YVAZG%DATA(:)

WRITE(NULOUT,*) '--- Variational job : final call to simulator ',&
 & '-----------------------------'  
N1SDI=1
N1GDI=1
N1POS=1
INDIC=4
ZF=0.0_JPRB
NSIM4D=NSIM4DL
CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,INDIC,IDUM,CVA_STRUCT%YVAZX,ZF,CVA_STRUCT%YVAZG,NSIM4D,YDJOT,YDVARBC,YDTCV5,YDGOM,YLTCV,YDTCV_BGC,YDGOM5,YDODB)
ZVAZGNO=0.0_JPRB
CALL SCAAS(IDUM,CVA_STRUCT%YVAZG,CVA_STRUCT%YVAZG,ZVAZGNO)
ZFE=ZF
ZGE=ZVAZGNO
WRITE(UNIT=NULOUT,FMT='(''   FINAL GRADIENT NORM SQUARED : ''&
 & ,E14.7,'' COST FUNCTION : '',E14.7)')&
 & ZGE,ZFE  
WRITE(NULOUT,*) '--- Variational job : diagnose quality of the ',&
 & 'minimization ----------------'  
IF(ZFI <= 0.0_JPRB) ZFI=1.0_JPRB
IF(ZGI <= 0.0_JPRB) ZGI=1.0_JPRB

WRITE(UNIT=NULOUT,FMT='('' RATIO FINAL/INITIAL GRADIENT SQUARED : ''&
 & ,E14.7,'' COST FUNCTION : '',E14.7)')&
 & ZGE/ZGI,ZFE/ZFI  

WRITE(NULOUT,'(A,ES10.3)')'Ratio final/initial gradient norm = ',SQRT(ZGE/ZGI)
WRITE(NULOUT,'(A,ES10.3)')'Ratio final/initial cost function = ',ZFE/ZFI

! Check CONGRAD's idea of the gradient against SIM4D's.

LLFAIL=.FALSE.

YL_ZLANCZOS%DATA(:) = YL_ZLANCZOS%DATA(:) - CVA_STRUCT%YVAZG%DATA(:)
CALL SCAAS(IDUM,YL_ZLANCZOS,YL_ZLANCZOS,ZVAZGNO)
ZVAZGNO=SQRT(ZVAZGNO/MAX(ZGE,1E-20_JPRB))
WRITE(NULOUT,*) 'Relative Error of CONGRAD''s gradient = ',ZVAZGNO
IF ((ZVAZGNO>RTOL_CHECK_GRADIENT).AND.L_CHECK_GRADIENT) THEN
  WRITE (NULERR,*) 'ACCURACY-OF-GRADIENT CHECK FAILS:'
  LLFAIL=.TRUE.
  CALL WRITE_CTLVEC_GRIB(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,'gradient_error',YL_ZLANCZOS)
ENDIF
CALL DEALLOCATE_CTLVEC(YL_ZLANCZOS)

! Before checking convergence because it is when the minimisation
! does not converge that tests are the most needed.
IF (NTESTVAR==2 .OR. NTESTVAR==3) THEN
  LTESTANY=.TRUE.
  NDIAG=0
  N1POS=0
  IF (LINTEST) CALL LITEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CVA_STRUCT%YVAZX,YDVARBC,YDTCV_BGC)
  IF (LADTEST) CALL ADTEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDTCV_BGC)
  IF (LADTEST) CALL ADJOTEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDTCV5,YDTCV_BGC,YDGOM,YDGOM5,YDODB)
  IF (LTLTEST) CALL TLTEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CVA_STRUCT%YVAZX,YDJOT,YDVARBC,YDTCV_BGC,YDTCV5)
  IF (LGRTEST) CALL GRTEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDGOM,YDGOM5,PROSCA,CVA_STRUCT%YVAZX,RDX,8,NULOUT,YDODB)
  LTESTANY=.FALSE.
ENDIF
IF (LPROPTL) THEN
  N1SDI=1
  N1POS=1
  CALL TLPROP(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CVA_STRUCT%YVAZX,YDJOT,YDVARBC,YDTCV_BGC,YDTCV5)
ENDIF

IF (ZGE/ZGI  >  R_NORM_REDUCTION_ABORT_LEVEL .AND.&
   & .NOT. LSKIPMIN .AND.&
   & .NOT.(L_INFO_CONTENT .AND. N_INFO_CONTENT_METHOD==1)) THEN  
  WRITE (NULERR,*) 'CONVERGENCE CHECK FAILS:'
  WRITE (NULERR,*) 'REDUCTION IN GRADIENT NORM SQUARED EXCEEDS',&
   & R_NORM_REDUCTION_ABORT_LEVEL  
  LLFAIL=.TRUE.
ENDIF

IF (LLFAIL) THEN
  IF (N_DIAGS_CONVERGENCE>=1) CALL PRT_CONV_DIAGS(YDGEOMETRY)
  IF (L_CHECK_CONVERGENCE) THEN
    IF (N_DIAGS_EIGENVECS>=1) CALL SAVE_EVECS(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP)
    CALL ABOR1 ('FORECAST_ERROR: CONVERGENCE CHECK FAILS')
  ELSE
    WRITE (NULOUT,*)'ABORT DISABLED BECAUSE L_CHECK_CONVERGENCE==.FALSE.'
  ENDIF
ELSE
  IF (N_DIAGS_CONVERGENCE>=2) CALL PRT_CONV_DIAGS(YDGEOMETRY)
  IF (N_DIAGS_EIGENVECS  >=2) CALL SAVE_EVECS(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP)
ENDIF

IF (ALLOCATED(YVCGLEV)) THEN
  DO J=1,SIZE(YVCGLEV)
    CALL DEALLOCATE_CTLVEC(YVCGLEV(J))
  ENDDO
  DEALLOCATE (YVCGLEV)
ENDIF
IF (ALLOCATED(RCGLEV)) DEALLOCATE (RCGLEV)

DO JJ=1,NITER+1
  CALL DEALLOCATE_CTLVEC(YLCGLWK(JJ))
ENDDO

!     ------------------------------------------------------------------
!        5.0 Write the control vector
!        (Note: CVA2 does not call SAVMINI if NSTOP is zero. Why not?)

IF (JB_STRUCT%CONFIG%LCTLFG) THEN
  CVA_STRUCT%YVAZX%DATA(:)=CVA_STRUCT%YVAZX%DATA(:)+CVA_STRUCT%YVAZ0%DATA(:)
ELSEIF (LMODERR) THEN
  CVA_STRUCT%YVAZX%MODERR(:)=CVA_STRUCT%YVAZX%MODERR(:)+CVA_STRUCT%YVAZ0%MODERR(:)
ENDIF
IF (NUPTRA /= NRESUPD-1) CALL SAVMINI(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,CVA_STRUCT%YVAZX)
IF (LVARBC) THEN
  CALL YDVARBC%PARAM_SET(CVA_STRUCT%YVAZX%PARAMS)
  CALL YDVARBC%CHAVARIN(JB_STRUCT%JB_DATA%LSUBBG)
  CALL YDVARBC%FINALISE_MIN(LD_MYSTERIOUS_SPECIAL_CASE=(.NOT.LINITCV).AND.(.NOT.LTOVSCV))
ENDIF

CALL PRT_CTLVEC_NORMS(YDGEOMETRY,CVA_STRUCT%YVAZX,'CVA_STRUCT%YVAZX')

!        5.1 Estimate and write out standard dev of an/fc errors.

IF (LWRISIGA .OR. LWRISIGF) THEN
  WRITE(NULOUT,*) '--- Variational job : write estimates of ',&
   & 'analysis/forecast errors-----------------'  

  IF (NBGVECS==0) CALL ESTSIGA(YDGEOMETRY,'an')
  IF (LWRISIGA) CALL WRITESD(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,CFNSIGA,'ea')

  IF (LWRISIGF) THEN
    CALL ESTSIG(YDGEOMETRY,YDMODEL%YRML_GCONF)
    CALL WRITESD(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,CFNSIGF,'ef')
  ENDIF
ENDIF

!        5.2  Calculate Generalized Cross-Validation function

IF (LGCV) THEN

!   Save the analysis and gradient for the GCV calculation
  CALL ALLOCATE_CTLVEC(YL_ZVAZXAN)
  CALL ALLOCATE_CTLVEC(YL_ZVAZGAN)
  YL_ZVAZXAN = CVA_STRUCT%YVAZX
  YL_ZVAZGAN = CVA_STRUCT%YVAZG

!         Calculate the numerator (the contribution to Jo at the
!         analysis point from the selected observations). Store in ZGCV.

  NSIM4D=0
  LLJC=LJC
  LLJCDFI=LJCDFI
  LJC=.FALSE.
  LJCDFI=.FALSE.
  ZF=0.0_JPRB
  N1POS=1
  N1SDI=1
  N1GDI=1

  CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,4,IDUM,CVA_STRUCT%YVAZX,ZF,CVA_STRUCT%YVAZG,NSIM4D,YDJOT,YDVARBC,YDTCV5,YDGOM,YLTCV,YDTCV_BGC,YDGOM5,YDODB)

  ZGCV = GCVJO
  LJC=LLJC
  LJCDFI=LLJCDFI

!         Calculate the denominator (trace(I-A))

  CVA_STRUCT%YVAZX = 0.0_JPRB
  LGCVJO=.TRUE.
  NSIM4D=0
  N1POS=1
  N1SDI=1
  N1GDI=1
  CALL ALLOCATE_CTLVEC(YL_ZLANCZOS)
  DO JJ=1,NITER+1
    CALL ALLOCATE_CTLVEC(YLCGLWK(JJ))
  ENDDO

  CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,4,IDUM,CVA_STRUCT%YVAZX,ZF,YL_ZLANCZOS,NSIM4D,YDJOT,YDVARBC,YDTCV5,YDGOM,YLTCV,YDTCV_BGC,YDGOM5,YDODB)

  IF (YL_ZLANCZOS%NMODERR>0) YL_ZLANCZOS%MODERR(:) = 0.0_JPRB
  IF (YL_ZLANCZOS%LTOVSCV  ) YL_ZLANCZOS%TOVSCV(:) = 0.0_JPRB
  IF (YL_ZLANCZOS%LAM1D    ) YL_ZLANCZOS%LAMCV(:)  = 0.0_JPRB
  IF (YL_ZLANCZOS%NPARA>0  ) YL_ZLANCZOS%PARAMS(:) = 0.0_JPRB

  INOBS = NINT(ZF)

  LGCVJO=.FALSE.
  NSIM4D=0
  N1POS=1
  N1SDI=1
  N1GDI=1

  CVA_STRUCT%YVAZX = YL_ZVAZXAN
  CVA_STRUCT%YVAZG = YL_ZVAZGAN
  CALL DEALLOCATE_CTLVEC(YL_ZVAZXAN)
  CALL DEALLOCATE_CTLVEC(YL_ZVAZGAN)

  ITER = NITERGCV
  INVECS=ITER+1

  CALL CONGRAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CVA_STRUCT%YVAZX,CVA_STRUCT%YVAZG,YL_ZLANCZOS,EVBCGL,ZEPS,ITER,INVECS,&
   & NITER_MIN,&
   & ZGOLUBU_INV,ZGOLUBL_INV,ZGOLUBU_LOG,ZGOLUBL_LOG,&
   & YLCGLWK,ZWORK,&
   & LDEVECS=.FALSE.,LDSOLVE=.FALSE.,LD_LGOLUB=.TRUE.,&
   & LD_INFO_CONVERGENCE=L_INFO_CONVERGENCE,YDVARBC=YDVARBC,YDGOM=YDGOM,YDGOM5=YDGOM5,YDODB=YDODB,YDJOT=YDJOT)
  CALL DEALLOCATE_CTLVEC(YL_ZLANCZOS)
  DO JJ=1,NITER+1
    CALL DEALLOCATE_CTLVEC(YLCGLWK(JJ))
  ENDDO

  WRITE (NULOUT,'(''---- Summary of GCV calculation ----''/)')
  WRITE (NULOUT,*) 'Jo at analysis point        =',ZGCV
  WRITE (NULOUT,*) 'Number of obs. departures   =',INOBS
  WRITE (NULOUT,*) 'Bounds on estimated trace(A)=',ZGOLUBU_INV, ZGOLUBL_INV

  IF (ABS(ZGOLUBU_INV-ZGOLUBL_INV)  >  1E-2_JPRB*ABS(ZGOLUBU_INV+ZGOLUBL_INV)) THEN
    WRITE (NULOUT,*) 'WARNING: Bounds have not converged'
  ENDIF

  IF (SQRT(ZGOLUBU_INV*ZGOLUBL_INV) > REAL(INOBS,JPRB)) THEN
    WRITE (NULOUT,*) 'ERROR: Trace(A) > Number of obs'
    CALL ABOR1 ('FORECAST_ERROR: GCV has Trace(A) > Number of obs')
  ENDIF

  ZGCV = INOBS * ZGCV / (REAL(INOBS,JPRB)-SQRT(ZGOLUBU_INV*ZGOLUBL_INV))**2

  WRITE (NULOUT,*) 'Generalized Cross Validation Function = ',ZGCV
  WRITE (NULOUT,*)
ENDIF

CALL DEALLOCATE_SPEC(SPAINI)

!        5.3 Save the observation data base
!            ------------------------------

IF (LOBS .AND. (.NOT.LSIMOB) ) THEN
  CALL GSTATS(47,0)
  WRITE(NULOUT,*) '--- Variational job : write final obs ',&
   & 'files -------------------------------'  
  WRITE(NULOUT,'('' ** WRITE-OUT OBS. '')')
  CALL WRITEOBA(YDODB,YDGEOMETRY)
  CALL GSTATS(47,1)
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FORECAST_ERROR',1,ZHOOK_HANDLE)
END SUBROUTINE FORECAST_ERROR
