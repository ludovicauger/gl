SUBROUTINE CVA2(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YD_BG,YD_TRAJEC,YDVARBC,YDGOM,YDGOM5,YDODB)

!     *CVA2*  - Controls variational assimilation job at level 2.

!     Purpose.
!     --------
!           Controls variational assimilation job at level 2.

!     Interface.
!     ----------
!        *CALL* *CVA2

!     Externals.   SIM4D  - simulator (for X computes J and grad(J) )
!     ----------   PROSCA - scalar product computation (for M1QN3 only)
!                  CTONB  - change of base (for M1QN3 only)
!                  CTCAB  - change of base inverse (for M1QN3 only)
!                  M1QN3  - minimization algorithm (X = 2 or 3)
!                  N1CG1  - minimization algorithm
!                  CONGRAD - minimization algorithm

!     Reference.
!     ----------

!     Author.
!     -------
!        Y. Tremolet

!     Modifications.
!     --------------
!        Original : 00-06-16
!          Split from CVA1.
!        2001-10-17 M. Fisher: added CONGRAD minimization algorithm
!        2002-08-07 Y.Tremolet: use control_vectors
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        Y.Tremolet    18-Mar-2004 Tests of 4D-Var components
!        D. Dee        19-Mar-2004 Variational bias correction
!        G. Radnoti    03-Dec-2004 Backward tl propagation + tltest enabling
!        Y.Tremolet    04-Nov-2004 Save eigenvectors and diags if bad conv.
!        Y.Tremolet    17-Feb-2009 Added ADJOTEST
!        V.Guidard     12-Jun-2012 Call WRITE_CTLVEC_GRIB only if L_CHECK_GRADIENT
!        M.Fisher      15-Feb-2013 Introduce CVA_STRUCT and SCALP_STRUCT
!        K. Yessad (July 2014): Move some variables.
!        A. Geer       27 Jul 2015 More OOPS cleaning: VARBC by argument
!        O. Marsden    August 2016 Remove use of SPA3, replaced by YDFIELDS%YRSPEC

!     ------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE FIELDS_MOD         , ONLY : FIELDS
USE MTRAJ_MOD          , ONLY : MTRAJ
USE VARBC_CLASS        , ONLY : CLASS_VARBC
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMVAR             , ONLY : NITER, NSIMU, NITER_MIN, NINFRA, NMIMP,&
 &                              NSIM4D, NDIAG, NSIM4DL, NUPTRA, MUPTRA, RDX, RXMIN, RCVGE,&
 &                              R_NORM_REDUCTION_ABORT_LEVEL, L_CHECK_CONVERGENCE,LCONGRAD,&
 &                              NPCVECS, L3DFGAT, ZEPSNEG, LN1CG1, N1IMP, NSELECT, NPRECO,&
 &                              NBFGSB, LWRIEVEC, LSKIPMIN, L_INFO_CONTENT, N_INFO_CONTENT_METHOD,&
 &                              N_INFO_CONTENT_SEED, LTOVSCV, EVBCGL, LVARBC, N_DIAGS_CONVERGENCE,&
 &                              N_DIAGS_EIGENVECS, LPROPTL, RTOL_CHECK_GRADIENT, L_ABS_CONVERGENCE,&
 &                              L_INFO_CONVERGENCE, LTSCV, LMODERR, LJBIMPACT    ,&
 &                              L_CHECK_GRADIENT, LINITCV
USE YOMDIAGVAR         , ONLY : DIAG_4DVAR
USE YOMCVA             , ONLY : CVA_STRUCT, SCALP_STRUCT
USE YOMCT0             , ONLY : NCONF, LOBS
USE YOMCT1             , ONLY : N1POS, N1GDI, N1SDI
USE YOMLUN             , ONLY : NULOUT, NULERR
USE YOMIOMI            , ONLY : NMUPD, LWARM_RD, LWARM_WR
USE YOMCOSJO           , ONLY : LVARQC, NITERQC
USE YOMMP0             , ONLY : MYPROC
USE YOMVRTL            , ONLY : LIDMODEL
USE YOMSP              , ONLY : SPAINI
USE YOMTRAJ            , ONLY : TRAJ_TYPE
USE YOMSATS            , ONLY : TOVSCVX, TOVSCVBG
USE YOMANCS            , ONLY : RMDI
USE YOMVCGL            , ONLY : YVCGLEV, RCGLEV, NVCGLEV
USE TESTVAR_MIX        , ONLY : NTESTVAR, LINTEST, LTLTEST, LADTEST, LGRTEST, LTESTANY
USE YOMJG              , ONLY : JB_STRUCT
USE YOMTS              , ONLY : TSCVX, TSCVBG
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=),&
                              & ALLOCATE_SPEC, DEALLOCATE_SPEC
USE SUPERGOM_CLASS     , ONLY : CLASS_SUPERGOM
USE YOMSPJB            , ONLY : SPA7
USE DBASE_MOD          , ONLY : DBASE
USE CONTROL_VECTORS
USE RANDOM_NUMBERS_MIX

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY !! INOUT needed for call to SIM4D
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL
TYPE(TRAJ_TYPE)     ,INTENT(INOUT) :: YD_BG
TYPE(TRAJ_TYPE)     ,INTENT(IN)    :: YD_TRAJEC
TYPE(CLASS_VARBC)   ,INTENT(INOUT) :: YDVARBC
TYPE(CLASS_SUPERGOM),INTENT(INOUT) :: YDGOM, YDGOM5
CLASS(DBASE)        ,INTENT(INOUT) :: YDODB

! * LOCAL TYPE "control_vector" VARIABLES:
EXTERNAL CTONB,CTCAB
TYPE(CONTROL_VECTOR) :: YL_ZYBAR0(NMUPD),YL_ZSBAR0(NMUPD)
TYPE(CONTROL_VECTOR) :: YL_ZYBAR1(NMUPD),YL_ZSBAR1(NMUPD)
TYPE(CONTROL_VECTOR) :: YL_ZYBAR(NMUPD),YL_ZSBAR(NMUPD)
TYPE(CONTROL_VECTOR) :: YL_ZDIAG, YL_ZLANCZOS, YL_ZVAZXAN, YL_ZVAZGAN, YLX
TYPE(CONTROL_VECTOR) :: YLCGLWK(NITER+1)

TYPE(RANDOMNUMBERSTREAM) :: YL_RANDOM_STREAM_INFO

INTEGER(KIND=JPIM) :: IMP, INDIC, INFO, INMUPD, IIO, ISIM, ITER, JUPD,&
 & IDUM, IVADIM  
INTEGER(KIND=JPIM) ::  ISTORE0,ISTORE1,IILM0,IILM1,INEVECS,J, JJ

INTEGER(KIND=JPIM) :: ITBMIN(5),ILM0(NMUPD+3),ILM1(NMUPD+3)

REAL(KIND=JPRB) :: ZDF1, ZDX, ZEPS, ZF, ZFE, ZFI, ZGE, ZGI, ZVAZGNO, ZGOLUBL_INV, ZGOLUBU_INV,&
 & ZGOLUBL_LOG, ZGOLUBU_LOG
REAL(KIND=JPRB) :: ZSIZE0,ZSIZE1,ZWORK(NITER+1,4)

REAL(KIND=JPRB), ALLOCATABLE :: ZRAND(:)

LOGICAL :: LLGOLUB, LLSUBBG, LLFAIL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "chavarin.intfb.h"
#include "congrad.intfb.h"
#include "grtest.intfb.h"
#include "n1cg1.h"
#include "prosca.intfb.h"
#include "savhess.intfb.h"
#include "savmini.intfb.h"
#include "prt_ctlvec_norms.intfb.h"
#include "setran.intfb.h"
#include "sim4d.intfb.h"
#include "suhess.intfb.h"
#include "writeoba.intfb.h"
#include "xformev.intfb.h"
#include "tltest.intfb.h"
#include "adtest.intfb.h"
#include "litest.intfb.h"
#include "prt_conv_diags.intfb.h"
#include "save_evecs.intfb.h"
#include "tlprop.intfb.h"
#include "write_ctlvec_grib.intfb.h"
#include "adjotest.intfb.h"
#include "djbdy.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CVA2',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, &
 & YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, &
 & YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDRIP=>YDMODEL%YRML_GCONF%YRRIP)

ASSOCIATE(NSTOP=>YDRIP%NSTOP)
!     ------------------------------------------------------------------

!        1.  Compute initial cost-function and gradient.
!            -------------------------------------------

WRITE(NULOUT,*) '--- Variational job : initial call to ',&
 & 'simulator ----------------------------'  

IF (L3DFGAT) THEN
  LIDMODEL=.TRUE.
ENDIF

IDUM=-999
ZF=0.0_JPRB
NSIM4D=0
N1POS=1
N1SDI=1
N1GDI=1
IF (LPROPTL) THEN
  CALL ALLOCATE_CTLVEC(YLX)
  YLX=CVA_STRUCT%YVAZX
  LLSUBBG=JB_STRUCT%JB_DATA%LSUBBG
  JB_STRUCT%JB_DATA%LSUBBG=.FALSE.
  CALL CHAVARIN(YDGEOMETRY,YDMTRAJ,YDFIELDS,YDMODEL,YLX,YD_BG,YD_TRAJEC,YDVARBC,JB_STRUCT)
  CALL ALLOCATE_SPEC(SPAINI, YDFIELDS%YRSPEC)  !! YDFIELDS%YRSPEC was SPA3
  SPAINI = YDFIELDS%YRSPEC      !! YDFIELDS%YRSPEC was SPA3 
  JB_STRUCT%JB_DATA%LSUBBG=LLSUBBG
  CALL DEALLOCATE_CTLVEC(YLX)
ENDIF

CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,4,IDUM,CVA_STRUCT%YVAZX,ZF,CVA_STRUCT%YVAZG,NSIM4D,YDVARBC,YDGOM,YDGOM5,YDODB)
ZVAZGNO=0.0_JPRB
ZFI=ZF
CALL PROSCA(IDUM,CVA_STRUCT%YVAZG,CVA_STRUCT%YVAZG,ZVAZGNO)
ZGI=ZVAZGNO
WRITE(UNIT=NULOUT,FMT='('' INITIAL GRADIENT NORM SQUARED : ''&
 & ,E14.7,'' COST FUNCTION : '',E14.7)')&
 & ZGI,ZFI  

!        1.2   CHECK GRADIENT.

IF (NTESTVAR==1 .OR. NTESTVAR==3) THEN
  LTESTANY=.TRUE.
  NDIAG=0
  N1POS=0
  N1SDI=1
  N1GDI=0
  IF (LINTEST) CALL LITEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CVA_STRUCT%YVAZX,YDVARBC)
  IF (LADTEST) CALL ADTEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC)
  IF (LADTEST) CALL ADJOTEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,YDGOM,YDGOM5,YDODB)
! TL test cannot be run before the minimisation without changing the
! result. This is in particular due to the switches and values which
! are changed in CVA1 after the call to CNT2. These changes cannot
! be switched on and off easily for the test and then back again. If
! you don't mind this, uncomment the following line.
! Otherwise, just dream of a future where the IFS would be modular...
! GR: Problem seems to be solved...==> next line uncommented
! IF (LTLTEST) CALL TLTEST(CVA_STRUCT%YVAZX)
  IF (LGRTEST) CALL GRTEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,YDGOM,YDGOM5,SIM4D,PROSCA,CVA_STRUCT%YVAZX,RDX,8,NULOUT)
  NDIAG=1
  LTESTANY=.FALSE. 
ENDIF

!     ------------------------------------------------------------------

!        2.    Minimization.
!              -------------

!        2.1   Initialize.

ZDX = RXMIN
ZDF1=ZF/NINFRA
IF (L_ABS_CONVERGENCE) THEN
  ZEPS=SQRT(RCVGE/ZGI)
ELSE
  ZEPS=RCVGE
ENDIF
IMP=NMIMP
IIO=NULOUT
ITER=NITER
ISIM=NSIMU
N1POS=0
N1GDI=0
INFO=0
IF ( LWARM_RD .AND. NCONF==131 )INFO=2
IVADIM=CVA_STRUCT%YVAZX%NSIZEG

!        2.2   Initialization for N1CG1

ISTORE0=NMUPD
ISTORE1=NMUPD
IILM0=ISTORE0+3
IILM1=ISTORE1+3

!        2.3   Minimize.

WRITE(NULOUT,*) ' '
IF (ZFI < SQRT(TINY(ZFI))) THEN
  WRITE(NULOUT,*) '--- Initial cost is tiny: Skipping the minimization ---'
ELSEIF (LSKIPMIN) THEN
  WRITE(NULOUT,*) '--- Force skipping the minimization ---'
ELSEIF (LN1CG1) THEN
  WRITE(NULOUT,*) '--- Variational job : minimization ',&
   & '(Preconditioned  CG  method)-----------'  
  IF (NPRECO == 2) THEN
    DO JUPD = 1,ISTORE0
      CALL ALLOCATE_CTLVEC(YL_ZYBAR0(JUPD))
      CALL ALLOCATE_CTLVEC(YL_ZSBAR0(JUPD))
    ENDDO

!---- Read the BFGS approximation to the Hessian (for N1CG1 warm start)

    CALL SUHESS(YDGEOMETRY,ISTORE0,YL_ZDIAG,YL_ZYBAR0,YL_ZSBAR0,&
     & ITBMIN,ILM0,IILM0,ZSIZE0,LWARM_RD)  
  ENDIF

  IF (NBFGSB == 2) THEN
    DO JUPD = 1,ISTORE1
      CALL ALLOCATE_CTLVEC(YL_ZYBAR1(JUPD))
      CALL ALLOCATE_CTLVEC(YL_ZSBAR1(JUPD))
    ENDDO
  ENDIF

  CALL ABOR1('THIS OPTION IS BROKEN, BECAUSE N1CG1 IS NOT CALLING SIM4D PROPERLY')
  CALL N1CG1 (SIM4D,IVADIM,CVA_STRUCT%YVAZX,ZEPSNEG,ZEPS,ITER,N1IMP,IIO,INFO,&
   & NPRECO,ISTORE0,ILM0,IILM0,YL_ZYBAR0,YL_ZSBAR0,ZSIZE0,&
   & NBFGSB,ISTORE1,ILM1,IILM1,YL_ZYBAR1,YL_ZSBAR1,ZSIZE1,&
   & NSELECT,NUPTRA,ZF,CVA_STRUCT%YVAZG,SCALP_STRUCT%YSCALPSQRT,SCALP_STRUCT%YRSCALPSQRT)  

  IF (NPRECO == 2) THEN
    DO JUPD = 1,ISTORE0
      CALL DEALLOCATE_CTLVEC(YL_ZYBAR0(JUPD))
      CALL DEALLOCATE_CTLVEC(YL_ZSBAR0(JUPD))
    ENDDO
  ENDIF

!---- Save the BFGS approximation to the Hessian (for N1CG1 warm start)

  IF (NBFGSB == 2) THEN
    IF( LWARM_WR )THEN
      CALL SAVHESS(YDGEOMETRY,ITBMIN,YL_ZDIAG,YL_ZYBAR1,YL_ZSBAR1,ISTORE1,&
       & ILM1,IILM1,ZSIZE1)  
    ENDIF
    DO JUPD = 1,ISTORE1
      CALL DEALLOCATE_CTLVEC(YL_ZYBAR1(JUPD))
      CALL DEALLOCATE_CTLVEC(YL_ZSBAR1(JUPD))
    ENDDO
  ENDIF
ELSEIF (LCONGRAD) THEN
  CALL ALLOCATE_CTLVEC(YL_ZLANCZOS)
  DO JJ=1,NITER+1
    CALL ALLOCATE_CTLVEC(YLCGLWK(JJ))
  ENDDO

  IF (L_INFO_CONTENT) THEN

!== For the analysis-difference method, compute and save the unperturbed analysis

    IF (N_INFO_CONTENT_METHOD==2) THEN
      ITER=NITER/2
      INEVECS=ITER+1
      CALL CONGRAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CVA_STRUCT%YVAZX,CVA_STRUCT%YVAZG,YL_ZLANCZOS,ZEPS,EVBCGL,ITER,INEVECS,&
       & NITER_MIN,&
       & ZGOLUBU_INV, ZGOLUBL_INV, ZGOLUBU_LOG, ZGOLUBL_LOG,&
       & YLCGLWK,ZWORK, ZF,&
       & LDEVECS=.FALSE., LDSOLVE=.TRUE., LD_LGOLUB=.FALSE.,&
       & LD_INFO_CONVERGENCE=L_INFO_CONVERGENCE,YDVARBC=YDVARBC,YDGOM=YDGOM,YDGOM5=YDGOM5,YDODB=YDODB)
      CALL ALLOCATE_CTLVEC(YL_ZVAZXAN)
      YL_ZVAZXAN=CVA_STRUCT%YVAZX
    ENDIF

!== generate a random vector in the Euclidean inner-prouct space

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
      CALL CHAVARIN(YDGEOMETRY,YDMTRAJ,YDFIELDS,YDMODEL,YL_ZLANCZOS,YD_BG,YD_TRAJEC,YDVARBC, &
 &                  JB_STRUCT)
!     CALL ABOR1('THIS OPTION IS BROKEN, BECAUSE SPA7 NO LONGER EXISTS')
      SPA7 = YDFIELDS%YRSPEC  !! was SPA3
      IF(LTOVSCV) THEN
        WHERE(TOVSCVBG(:,:) /= RMDI) TOVSCVBG(:,:) = TOVSCVX(:,:)
      ENDIF
      IF (LTSCV) THEN
        WHERE(TSCVBG(:)/=RMDI) TSCVBG(:)=TSCVX(:)
      ENDIF


!== calculate starting gradient for the perturbed analysis
      CVA_STRUCT%YVAZX=0.0_JPRB
      CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,4,IDUM,CVA_STRUCT%YVAZX,ZF,CVA_STRUCT%YVAZG,NSIM4D,YDVARBC,YDGOM,YDGOM5,YDODB)
      YL_ZLANCZOS = CVA_STRUCT%YVAZG
      LLGOLUB = .FALSE.
    ENDIF
  ELSE
    YL_ZLANCZOS = CVA_STRUCT%YVAZG
    YL_ZLANCZOS%DATA = -CVA_STRUCT%YVAZG%DATA
    LLGOLUB = .FALSE.
  ENDIF

  WRITE(NULOUT,*) '--- Variational job : minimization ',&
   & '(Lanczos method)------------------'  

  INEVECS=ITER+1
  CALL CONGRAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CVA_STRUCT%YVAZX,CVA_STRUCT%YVAZG,YL_ZLANCZOS,ZEPS,EVBCGL,ITER,INEVECS,&
   & NITER_MIN,&
   & ZGOLUBU_INV,ZGOLUBL_INV, ZGOLUBU_LOG, ZGOLUBL_LOG,&
   & YLCGLWK,ZWORK, ZF,&
   & LDEVECS=LWRIEVEC, LDSOLVE=.TRUE., LD_LGOLUB=LLGOLUB,&
   & LD_INFO_CONVERGENCE=L_INFO_CONVERGENCE,PRITZMAX=DIAG_4DVAR%CONDNUM,YDVARBC=YDVARBC,YDGOM=YDGOM,YDGOM5=YDGOM5,YDODB=YDODB)
  CALL DEALLOCATE_CTLVEC(YL_ZLANCZOS)

  IF (L_INFO_CONTENT) THEN
    IF (N_INFO_CONTENT_METHOD==1) THEN
      WRITE (NULOUT,*) 'Entropy reduction (upper bound) =',ZGOLUBU_LOG
      WRITE (NULOUT,*) 'Entropy reduction (lower bound) =',ZGOLUBL_LOG
      WRITE (NULOUT,*) 'Degrees of freedom for signal (upper bound) =',ZGOLUBU_INV
      WRITE (NULOUT,*) 'Degrees of freedom for signal (lower bound) =',ZGOLUBL_INV
    ELSE
      CVA_STRUCT%YVAZX%DATA=(CVA_STRUCT%YVAZX%DATA-YL_ZVAZXAN%DATA) * SCALP_STRUCT%YSCALPSQRT%DATA
      ZVAZGNO = -DOT_PRODUCT (YL_ZVAZGAN,CVA_STRUCT%YVAZX)
      WRITE (NULOUT,*) 'Degrees of freedom for signal = ',ZVAZGNO
      CALL DEALLOCATE_CTLVEC(YL_ZVAZXAN)
      CALL DEALLOCATE_CTLVEC(YL_ZVAZGAN)
    ENDIF
  ENDIF

  IF (LJBIMPACT) CALL DJBDY(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,ITER,NITER,YLCGLWK,ZWORK,CVA_STRUCT%YVAZX,CVA_STRUCT%YVAZ0,YDVARBC)

  DO JJ=1,NITER+1
    CALL DEALLOCATE_CTLVEC(YLCGLWK(JJ))
  ENDDO

!--- calculate and write out preconditioner vectors

  IF (LWRIEVEC) THEN
    INEVECS = NPCVECS + NVCGLEV
    IF (INEVECS>0) CALL XFORMEV(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,INEVECS,.FALSE.,YD_BG,YD_TRAJEC,YDVARBC,JB_STRUCT)
  ENDIF
ELSE

  WRITE(NULOUT,*) '--- Variational job : minimization ',&
   & '(quasi-Newton method)------------------'  
  CALL ALLOCATE_CTLVEC(YL_ZDIAG)
  INMUPD=NMUPD
  DO JUPD=1,INMUPD
    CALL ALLOCATE_CTLVEC(YL_ZYBAR(JUPD))
    CALL ALLOCATE_CTLVEC(YL_ZSBAR(JUPD))
  ENDDO

!---- Read the BFGS approximation to the Hessian (for m1qn3 warm start)

  CALL SUHESS(YDGEOMETRY,NMUPD,YL_ZDIAG,YL_ZYBAR,YL_ZSBAR,ITBMIN,&
   & ILM0,IILM0,ZSIZE0,LWARM_RD)  

  CALL M1QN3(YDGEOMETRY,YDFIELDS,YDMTRAJ,SIM4D,PROSCA,CTONB,CTCAB,IVADIM,&
   & CVA_STRUCT%YVAZX,ZF,CVA_STRUCT%YVAZG,ZDX,&
   & ZDF1,ZEPS,IMP,IIO,INFO,&
   & ITER,ISIM,ITBMIN,NMUPD,INMUPD,YL_ZDIAG,YL_ZYBAR,YL_ZSBAR,YDVARBC)  

  WRITE(NULOUT,*) 'Output mode of m1qn3=',INFO,' which means :'
  IF(INFO<0)  WRITE(NULOUT,*) ' simulator returned indic<0'
  IF(INFO==0) WRITE(NULOUT,*) ' simulator returned indic=0'
  IF(INFO==1) WRITE(NULOUT,*) ' gradient test is satisfied'
  IF(INFO==2) WRITE(NULOUT,*) ' error in m1qn3 input arguments'
  IF(INFO==3) WRITE(NULOUT,*) ' line-search blocked on tmax'
  IF(INFO==4) WRITE(NULOUT,*) ' max number of iterations reached'
  IF(INFO==5) WRITE(NULOUT,*) ' max number of simulations reached'
  IF(INFO==6) WRITE(NULOUT,*) ' line-search blocked on dxmin'
  IF(INFO==7) WRITE(NULOUT,*) ' bad gradient, line-search failed'
  IF(INFO>7)  WRITE(NULOUT,*) '   (unknown output mode ???)'

  IF (MYPROC == 1) THEN
    IF (INFO<0.OR. INFO==2.OR. INFO==3.OR. INFO>6) THEN

      WRITE (NULERR,*) 'CONVERGENCE CHECK FAILS: '//&
       & 'OUTPUT MODE OF M1QN3 UNACCEPTABLE ',INFO  
      LLFAIL=.TRUE.
      IF (INFO==2) L_CHECK_CONVERGENCE=.TRUE.
    ENDIF
  ENDIF

!--- Save the BFGS approximation to the Hessian (for m1qn3 warm start)

  IF( LWARM_WR )THEN
    CALL SAVHESS(YDGEOMETRY,ITBMIN,YL_ZDIAG,YL_ZYBAR,YL_ZSBAR,INMUPD,&
     & ILM0,IILM0,ZSIZE0)  
  ENDIF

ENDIF

!     Variational quality control is disabled after a short minimization
!     On output m1qn3 returns the number of iterations done in ITER
IF (ITER<NITERQC) THEN
  LVARQC(:,:)=.FALSE.
  WRITE(NULOUT,*) 'ITER<NITERQC, FORCING LVARQC=.FALSE.'
ENDIF
WRITE(NULOUT,*) ' '
!     ------------------------------------------------------------------

!        3.    Test of the quality of the minimization.
!              ----------------------------------------

!        3.1   Diagnose decrease of cost-function and gradient norm.

IF (LCONGRAD) THEN
  CALL ALLOCATE_CTLVEC(YL_ZLANCZOS)
  YL_ZLANCZOS%DATA(:) = CVA_STRUCT%YVAZG%DATA(:)
ENDIF

WRITE(NULOUT,*) '--- Variational job : final call to simulator ',&
 & '-----------------------------'  
N1SDI=1
N1GDI=1
N1POS=1
INDIC=4
ZF=0.0_JPRB
NSIM4D=NSIM4DL
CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,INDIC,IDUM,CVA_STRUCT%YVAZX,ZF,CVA_STRUCT%YVAZG,NSIM4D,YDVARBC,YDGOM,YDGOM5,YDODB)
ZVAZGNO=0.0_JPRB
CALL PROSCA(IDUM,CVA_STRUCT%YVAZG,CVA_STRUCT%YVAZG,ZVAZGNO)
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

IF (LCONGRAD) THEN
  YL_ZLANCZOS%DATA(:) = YL_ZLANCZOS%DATA(:) - CVA_STRUCT%YVAZG%DATA(:)
  CALL PROSCA(IDUM,YL_ZLANCZOS,YL_ZLANCZOS,ZVAZGNO)
  ZVAZGNO=SQRT(ZVAZGNO/MAX(ZGE,1E-20_JPRB))
  WRITE(NULOUT,*) 'Relative Error of CONGRAD''s gradient = ',ZVAZGNO
  IF ((ZVAZGNO>RTOL_CHECK_GRADIENT).AND.L_CHECK_GRADIENT) THEN
    WRITE (NULERR,*) 'ACCURACY-OF-GRADIENT CHECK FAILS:'
    LLFAIL=.TRUE.
    CALL WRITE_CTLVEC_GRIB(YDGEOMETRY,YDRIP,'gradient_error',YL_ZLANCZOS)
  ENDIF
  CALL DEALLOCATE_CTLVEC(YL_ZLANCZOS)
ENDIF

! Before checking convergence because it is when the minimisation
! does not converge that these tests are needed the most.
IF (NTESTVAR==2 .OR. NTESTVAR==3) THEN
  LTESTANY=.TRUE.
  NDIAG=0
  N1POS=0
  IF (LINTEST) CALL LITEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CVA_STRUCT%YVAZX,YDVARBC)
  IF (LADTEST) CALL ADTEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC)
  IF (LADTEST) CALL ADJOTEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,YDGOM,YDGOM5,YDODB)
  IF (LTLTEST) CALL TLTEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CVA_STRUCT%YVAZX,YDVARBC)
  IF (LGRTEST) CALL GRTEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,YDGOM,YDGOM5,SIM4D,PROSCA,CVA_STRUCT%YVAZX,RDX,8,NULOUT)
  LTESTANY=.FALSE.
ENDIF
IF (LPROPTL) THEN
  N1SDI=1
  N1POS=1
  CALL TLPROP(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CVA_STRUCT%YVAZX,YDVARBC)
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
    IF (N_DIAGS_EIGENVECS>=1) CALL SAVE_EVECS(YDGEOMETRY,YDRIP)
    CALL ABOR1 ('CVA2: CONVERGENCE CHECK FAILS')
  ELSE
    WRITE (NULOUT,*)'ABORT DISABLED BECAUSE L_CHECK_CONVERGENCE==.FALSE.'
  ENDIF
ELSE
  IF (N_DIAGS_CONVERGENCE>=2) CALL PRT_CONV_DIAGS(YDGEOMETRY)
  IF (N_DIAGS_EIGENVECS  >=2) CALL SAVE_EVECS(YDGEOMETRY,YDRIP)
ENDIF

!--- deallocate the eigenvector arrays
IF (LCONGRAD) THEN
  IF (ALLOCATED(YVCGLEV)) THEN
    DO J=1,SIZE(YVCGLEV)
      CALL DEALLOCATE_CTLVEC(YVCGLEV(J))
    ENDDO
    DEALLOCATE (YVCGLEV)
  ENDIF
  IF (ALLOCATED(RCGLEV)) DEALLOCATE (RCGLEV)
ENDIF
CALL DEALLOCATE_SPEC(SPAINI)
!     ------------------------------------------------------------------

!      4.  Save results of variational job.
!          --------------------------------

!      4.1   Write the control vector

!              SAVMINFP performs internal FullPos - Not Yet!
!              Instead, use normal MX-files, produced by STEPO elsewhere.
!              SAVMINI not needed for 3d-var.

IF (NCONF==131) THEN
  IF(NSTOP > 0.AND.NUPTRA /= MUPTRA-1) THEN
    WRITE(NULOUT,*) '--- Variational job : write the control',&
     & ' vector ----------------------------'  
    IF (JB_STRUCT%CONFIG%LCTLFG) THEN
      CVA_STRUCT%YVAZX%DATA(:)=CVA_STRUCT%YVAZX%DATA(:)+CVA_STRUCT%YVAZ0%DATA(:)
    ELSEIF (LMODERR) THEN
      CVA_STRUCT%YVAZX%MODERR(:)=CVA_STRUCT%YVAZX%MODERR(:)+CVA_STRUCT%YVAZ0%MODERR(:)
    ENDIF
    CALL SAVMINI(YDGEOMETRY,YDRIP,CVA_STRUCT%YVAZX)
  ENDIF
  IF (LVARBC) THEN
    CALL YDVARBC%PARAM_SET(JB_STRUCT%JB_DATA%LSUBBG,CVA_STRUCT%YVAZX%PARAMS,LDCVAR=.TRUE.)
    CALL YDVARBC%FINALISE_MIN(LD_MYSTERIOUS_SPECIAL_CASE=(.NOT.LINITCV).AND.(.NOT.LTOVSCV))
  ENDIF
  IF (N_DIAGS_CONVERGENCE<=1) CALL PRT_CTLVEC_NORMS(YDGEOMETRY,CVA_STRUCT%YVAZX,'CVA_STRUCT%YVAZX')
ENDIF

!      4.2 Save observation files with feed-back diagnostics.

IF (LOBS ) THEN
  CALL GSTATS(47,0)
  WRITE(NULOUT,*) '--- Variational job : write final obs ',&
   & 'files -------------------------------'  
  WRITE(NULOUT,'('' ** WRITE-OUT OBS.  '')')
  CALL WRITEOBA(YDODB,YDGEOMETRY)
  CALL GSTATS(47,1)
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CVA2',1,ZHOOK_HANDLE)
END SUBROUTINE CVA2
