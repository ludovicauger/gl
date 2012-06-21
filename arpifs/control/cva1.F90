SUBROUTINE CVA1


#include "tsmbkind.h"

USE PARDIMO  , ONLY : JPNOTP   ,JPXVAR
USE YOMDIM   , ONLY : NFLEV    ,NFLEVG    ,LGPUA, LGPL, LGPI, LGPA
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ       ,&
            &SPO3     ,SPW      ,SPS      ,SPSPD    ,SPSVD    ,&
            &SPSV     ,SPSP     ,SPOR
USE YOMVAR   , ONLY : CFNSIGF  ,NITER    ,NSIMU    ,NINFRA    ,&
            &NMIMP    ,NSIM4D   ,NDIAG    ,NSIM4DL  ,NUPTRA   ,&
            &NBGVECS  ,RDX      ,RXMIN    ,RCVGE    ,CFNSIGA  ,&
            &R_NORM_REDUCTION_ABORT_LEVEL ,LTEST    ,LTRREF   ,&
            &LAVCGL   ,LWRISIGA ,LWRISIGF ,&
            &L_CHECK_CONVERGENCE,LWRISIGB ,CFNSIGB  ,&
            &LBGM     ,LBGOBS   ,LGCV     ,LGCVJO   ,LJC      ,&
            &LADJUSTAE,NITERGCV ,GCVJO    ,L3DFGAT            ,&
            &ZEPSNEG  ,LTNBFGS  ,LN1CG1                       ,&
            &N1IMP    ,NSELECT  ,NPRECO   ,NBFGSB   ,LMULTINC
USE YOMCVA   , ONLY : NVADIM   ,VAZX     ,VAZG     ,NVAFRE   ,NVAFIE
USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,LGUESS   ,LOBS     ,&
            &LOBSREF ,LSIMOB   ,LELAM    ,LSLAG    ,LOBSC1   ,&
            &LBACKG
USE YOMCT0B  , ONLY : LECMWF
USE YOMCT1   , ONLY : N1POS    ,N1GDI    ,N1SDI    ,LRFILAF
USE YOMLUN   , ONLY : NULOUT   ,NCMAFL   ,NULERR
USE YOMCUN   , ONLY : CMAFILES
USE YOMECTAB , ONLY : NTSLPT   ,NTSLOTNO
USE YOMIOMI  , ONLY : NMUPD    ,LWARM
USE YOEPHY   , ONLY : LEPHYS   ,LEAERO   ,LECOND   ,LECUMF   ,&
            &LEDCLD   ,LEEVAP   ,LEGWDG   ,LEOZOC   ,LEQNGT   ,&
            &LERADC   ,LERADI   ,LERADS   ,LESATU   ,LESICE   ,&
            &LESURF   ,LEVDIF   ,LAGPHY
USE YOPHLC   , ONLY : LSPHLC   ,LVDFLC   ,LSDRLC   ,LZMCON   ,LKEXP
USE YOPHNC   , ONLY : LETRAJP
USE YOMVRTL  , ONLY : L131TL
USE YOMPHY   , ONLY : LMPHYS   ,LNEIGE   ,LCVRA    ,LGWD     ,&
            &LHMTO    ,LNEBCO   ,LNEBT    ,LRAY     ,LSFHYD   ,&
            &LSTRA    ,LTHERMO  ,LVDIF    ,LNEBN    ,LCVPP
USE YOMPHY0  , ONLY : USURIC
USE YOMPHY2  , ONLY : XMULAF
USE YOMSIMPHL, ONLY : LSIMPH   ,LTRAJPS  ,LIOTRPS
USE YEMSP    , ONLY : SPUB     ,SPVB
USE YOMCOSJO , ONLY : LVARQC   ,NITERQC  ,NOTVAR    ,NGCVVAR
USE YOMMP    , ONLY : MYPROC
USE YOMTNEWT , ONLY : LTNEWT   ,NITERIN  ,GREDTN    ,LIDMODEL
USE YOMCMA   , ONLY : NRESUPD
USE YOM_DISTRIBUTED_VECTORS
USE SUB_SCAAS
USE YOMDYN   , ONLY : LFREIN   ,LFREINF  ,LCHDIF

#ifdef DOC

!     *CVA1*  - Controls variational assimilation job at level 1.

!     Purpose.
!     --------
!           Controls variational assimilation job at level 1.

!     Interface.
!     ----------
!        *CALL* *CVA1

!     Externals.   SU1YOM - initialize level 1 commons
!     ----------   SUALLT - allocate additional memory for trajectory
!                  SUSPEC - initialize initial conditions
!                  CNT2   - control integration of model at level 2
!                  CHAVARIN- change variable
!                  SUOBS  - Initialize obs. processing
!                  SIM4D  - simulator (for X computes J and grad(J) )
!                  SCAAS  - scalar product computation
!                  GRTEST - test of gradient
!                  CTONB  - change of base (for M1QN3 only)
!                  CTCAB  - change of base inverse (for M1QN3 only)
!                  M1QN3  - minimization algorithm (X = 2 or 3)
!                  CONGRAD- minimization algorithm (X = 2 or 3)
!                  N1CG1  - minimization algorithm

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        MODIFIED BY D. VASILJEVIC : 90-11-13
!        MODIFIED BY F. RABIER AND J.N THEPAUT : 91-01-15 (diagnostics)
!        MODIFIED BY D. VASILJEVIC : 90-11-13
!        MODIFIED BY W. HECKLEY    : 91-02-20
!        MODIFIED BY D. VASILJEVIC : 91-02-18
!        MODIFIED BY D. VASILJEVIC : 91-05-23
!        MODIFIED BY J.N THEPAUT : 91-09-16 (minimisation algorithms)
!        Bill Heckley and Ross Hoffman: 92-03-06  (RXMIN defined in SUVAR)
!        P.Courtier preconditioning (for cy9).
!        P.Courtier LSIMOB cleaning (for cy10).
!        J.N Thepaut : 94-07-12 - intro of TL incremental.
!        Mike Fisher : 95-01-20 - options to minimize using CONGRAD and
!                                 to generate random background vectors
!        L. Isaksen  : 95-06-06 - Reordering of spectral arrays
!        M. Hamrud   : 95-10-01 - Interface block for SUSPEC
!        M. Fisher   : 95-09-20 - Determine convergence using RCVGE
!        F. Bouttier : 96-01-11 - New GRTEST, cleaning, rm VATRA, call SUHESS
!        P.Courtier  : 96-03-05 - Cleaning lsimob=.t.
!        F.Rabier    : 96-10-15 - Move 'read ITBMIN' from getmini to suhess
!        F.Veerse    : 97-06-04 - Call to GETMINI for cold start at DMN
!        M.Janiskova : 97-06-12 - Set-up simplified phys.param.of Meteo-France
!        J.Barkmeijer: 96-12-12 - option to compute SV's using 3D-Var Hessian
!        F.Bouttier  : 97-07-28 - Clean & Protect gradient test against varQC
!        E.Holm      : 97-12-01 - Ozone included
!        M.Hamrud    : 98-01-10 - Minimisation parallelized
!        M.Hamrud    : 98-03-06 - Moved GETMINI+ to SUVAZX
!        F.Veerse    : 97-11-13 - LFREIN=.T. for DMN eulerian reference traj.
!        M.Janiskova : 97-11-14 - changed set-up of MF low res. physics
!        L.Dragulanescu:97-11-04- 3DVAR ALADIN
!        R. El Khatib: 98-04-02 - Cleanup 3DVAR ALADIN
!        J.N. Thepaut: 98-09-02 - tidy up LFREIN
!        M. Torki    : 99-02-20 - option to minimize using N1CG1 (precond. CG)
!        M. Torki    : 99-04-16 - introduction of Multi-incremental
!        A. Horanyi  : 99-07-08 - call SUCOS before calling CNT2
!        P.Moll      : 99-08-03 - previous call of SUCOS if MF  
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

INTEGER_M :: ITBMIN  (5),IPRINT(2),&
        &ISTORE0,ISTORE1,IILM0,IILM1,&
        &ILM0(NMUPD+3),ILM1(NMUPD+3)
INTEGER_M , ALLOCATABLE, DIMENSION(:,:) :: IGCVVAR

REAL_B :: ZSIZE0,ZSIZE1

TYPE (DISTRIBUTED_VECTOR) :: ZYBAR0(NMUPD),ZSBAR0(NMUPD)
TYPE (DISTRIBUTED_VECTOR) :: ZYBAR1(NMUPD),ZSBAR1(NMUPD)
TYPE (DISTRIBUTED_VECTOR) :: ZYBAR(NMUPD),ZSBAR(NMUPD)
TYPE (DISTRIBUTED_VECTOR) :: ZDIAG, ZLANCZOS, ZVAZXAN, ZVAZGAN

EXTERNAL SIM4D,CTONB,CTCAB

!     LOCAL INTEGER SCALARS
INTEGER_M :: IADDRC, IMP, INDIC, INFO, INMUPD, INOBS,&
             &IO, ISIM, itdone, ITER, JCMNUM, JUPD

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFIRST, LLINOR, LLJC, LLSPOR

!     LOCAL REAL SCALARS
REAL_B :: ZDF1, ZDX, ZEPS, ZF, ZFE, ZFI, ZGCV, ZGE,&
          &ZGI, ZGOLUBL, ZGOLUBU, ZVAZGNO

REAL_B :: ZWORK(NVADIM)

INTERFACE
#include "suspec.h"
END INTERFACE


!     Note : the call to bgvecs has been moved to su0yomb
!     ------------------------------------------------------------------

!        1.1   Initialize level 1 commons.
!              ---------------------------

CALL GSTATS(20,0)
WRITE(NULOUT,*) '--- Variational job : setup initial fields ',&
                &'----------------------------'

CALL SU1YOM     ! Calls SUVAZX

!     ------------------------------------------------------------------

!        2.    SIMULATED OBSERVATIONS.
!              -----------------------

IF(LSIMOB)THEN
  WRITE(NULOUT,*) '--- Variational job : setup simulated ',&
   &'spectral observations ------------'
  CALL SUALLT7
  IF (LELAM) CALL SUELLT7
  LLINOR=.FALSE.
  LLFIRST=.TRUE.
  CALL SUSPEC(LLFIRST,2,SPVOR,SPDIV,SPT,SPQ,SPO3,SPW,SPS,SPSPD,&
   &SPSVD,SPSV,SPSP,SPOR,SPUB,SPVB,LLINOR,LLSPOR)
  LTRREF=.TRUE.

  CALL CNT2
  LTRREF=.FALSE.
ENDIF
!     ------------------------------------------------------------------

!        3.       REAL OBSERVATIONS
!                 -----------------

IF(.NOT.LSIMOB)THEN
  WRITE(NULOUT,*) '--- Variational job : setup observations ',&
   &'----------------------------------'

!       Define time slot
  IF(NCONF == 151.OR.(NCONF == 131.AND.NSTOP == 0))    THEN
    NTSLOTNO=1
  ENDIF
!        Initialise observation processing for Jo cost-function
  IF (LOBS) CALL SUOBS
ENDIF
!     ------------------------------------------------------------------

!        4.       TRAJECTORY FOR LINEARIZATION
!                 ----------------------------

IF(NCONF == 131.AND..NOT.LSIMOB) THEN

  WRITE(NULOUT,*) '--- Variational job : setup linearization ',&
   &'trajectory -----------------------'

  IF (LOBS) THEN
    LOBSREF=.TRUE.
  ELSE
    LOBSREF=.FALSE.
  ENDIF
  LRFILAF=.FALSE.
  N1POS=0
  IF(LECMWF) THEN
    LFREIN=.FALSE.
    IF(LFREINF) LCHDIF=.TRUE.
  ELSE
    CALL SUCOS
  ENDIF
  CALL CNT2

!       switch off brake for adjoint whatever the setup is

  LFREIN=.FALSE.
  N1POS=1
  LOBSREF=.FALSE.
  IF(L131TL) THEN
    IF (LECMWF) THEN
      LEPHYS=.FALSE.
      LEVDIF=.FALSE.
      LESURF=.FALSE.
      LECOND=.FALSE.
      LECUMF=.FALSE.
      LEEVAP=.FALSE.
      LEGWDG=.FALSE.
      LEOZOC=.FALSE.
      LEQNGT=.FALSE.
      LERADC=.FALSE.
      LERADI=.FALSE.
      LERADS=.FALSE.
      LESICE=.FALSE.
      LEAERO=.FALSE.
      LEDCLD=.FALSE.
      LESATU=.FALSE.
      LAGPHY=.FALSE.
      ! TL and AD models do not support cloud fields. yet.
      LGPUA=.FALSE.
      LGPL=.FALSE.
      LGPI=.FALSE.
      LGPA=.FALSE.

      IF (LETRAJP.AND.LSPHLC) THEN
        WRITE(NULOUT,*)&
         &' LINEAR PHYSICS ACTIVATED ',&
         &' ==> SIMPLIFIED VERTICAL DIFFUSION SET TO FALSE '
      ENDIF

      IF (LETRAJP) THEN
        LEPHYS=.TRUE.
        LAGPHY=.TRUE.
        LSPHLC=.FALSE.
      ENDIF

    ELSE
      LMPHYS=.FALSE.
      LCVPP=.FALSE.
      LTHERMO=.FALSE.
      LVDIF=.FALSE.
      LRAY=.FALSE.
      LGWD=.FALSE.
      LCVRA=.FALSE.
      LSTRA=.FALSE.
      LSFHYD=.FALSE.
      LNEBT=.FALSE.
      LNEBCO=.FALSE.
      LNEBN=.FALSE.
      LNEIGE=.FALSE.
      LHMTO=.FALSE.

      IF (LTRAJPS.OR.LIOTRPS) THEN
        LSIMPH=.TRUE.
        LNEIGE=.TRUE.
        LSPHLC=.FALSE.
        USURIC=_ZERO_
        XMULAF=_ZERO_
      ELSE
        LSPHLC=.TRUE.
        LVDFLC=.TRUE.
        LSDRLC=.TRUE.
        LZMCON=.TRUE.
        LKEXP =.TRUE.
      ENDIF
    ENDIF

  ENDIF
ENDIF
!     ------------------------------------------------------------------

!        5.    Preconditioning.  -  Diagnose B-matrix.
!              ---------------------------------------

!        5.2 Diagnose background error setup
IF (LBACKG .AND. LAVCGL) THEN
  WRITE(NULOUT,*) '--- Variational job : Diagnose background ',&
   &'error setup ----------------------------'
  CALL BGVECS
  IF(LWRISIGB)  CALL WRITESD(CFNSIGB,'eb')
ENDIF

!     ------------------------------------------------------------------

!        6.    Test of the quality of the gradient.
!              ------------------------------------

!        6.1 Compute initial cost-function and gradient.

WRITE(NULOUT,*) '--- Variational job : initial call to ',&
                &'simulator ----------------------------'

IF (L3DFGAT) THEN
  LIDMODEL=.TRUE.
ENDIF

ZF=_ZERO_
NSIM4D=0
N1POS=1
N1SDI=1
N1GDI=1
CALL SIM4D(4,NVADIM,VAZX,ZF,VAZG,NSIM4D)
ZVAZGNO=_ZERO_
ZFI=ZF
CALL SCAAS(NVADIM,VAZG,VAZG,ZVAZGNO)
ZGI=ZVAZGNO
WRITE(UNIT=NULOUT,FMT='('' INITIAL GRADIENT NORM SQUARED : ''&
    &,E14.7,'' COST FUNCTION : '',E14.7)')&
     &ZGI,ZFI

!        6.2   CHECK GRADIENT.


IF(LTEST) THEN
  WRITE(NULOUT,*) '--- Variational job : test gradient before ',&
   &'minimization ----------------------'
  NDIAG=0
  N1POS=0
  N1SDI=0
  N1GDI=0
  NSIM4D=0
  CALL GRTEST(SIM4D,SCAAS_DV_DV,NVADIM,VAZX,ZF,VAZG,RDX,28,NULOUT)
  NSIM4D=1
  NDIAG=1
ENDIF

!     ------------------------------------------------------------------

!        7.    Minimization.
!              -------------

!        7.1   Initialize.

ZDX = RXMIN
ZDF1=ZF/NINFRA
ZEPS=RCVGE
IMP=NMIMP
IO=NULOUT
ITER=NITER
ISIM=NSIMU
INFO=0
N1POS=0
N1SDI=0
N1GDI=0
INFO=0
IF ( LWARM .AND. ((NCONF==131).OR.(NCONF==101).OR.(NCONF==151)) )INFO=2

!        7.2   Initialization for N1CG1

ISTORE0=NMUPD
ISTORE1=NMUPD
IILM0=ISTORE0+3
IILM1=ISTORE1+3

!        7.3   Minimize.

WRITE(NULOUT,*) ' '
IF (ZFI.LT.SQRT(TINY(ZFI))) THEN
  WRITE(NULOUT,*) '--- Initial cost is tiny: Skipping the minimization ---'
ELSEIF (LN1CG1) THEN
  WRITE(NULOUT,*) '--- Variational job : minimization ',&
   &'(Preconditioned  CG  method)-----------'
  IF (NPRECO == 2) THEN
    DO JUPD = 1,ISTORE0
      CALL ALLOCATE_VECTOR(ZYBAR0(JUPD),NVADIM)
      CALL ALLOCATE_VECTOR(ZSBAR0(JUPD),NVADIM)
    ENDDO
    IF (LMULTINC) THEN
      CALL SUHMINC(ISTORE0,NVADIM,ZDIAG,ZYBAR0,ZSBAR0,&
       &ITBMIN,ILM0,IILM0,ZSIZE0,LWARM)
    ELSE
      CALL SUHESS(ISTORE0,NVADIM,ZDIAG,ZYBAR0,ZSBAR0,&
       &ITBMIN,ILM0,IILM0,ZSIZE0,LWARM)
    ENDIF
  ENDIF

  IF (NBFGSB == 2) THEN
    DO JUPD = 1,ISTORE1
      CALL ALLOCATE_VECTOR(ZYBAR1(JUPD),NVADIM)
      CALL ALLOCATE_VECTOR(ZSBAR1(JUPD),NVADIM)
    ENDDO
  ENDIF

  CALL N1CG1 (SIM4D,NVADIM,VAZX,ZEPSNEG,ZEPS,ITER,N1IMP,IO,INFO,&
   &NPRECO,ISTORE0,ILM0,IILM0,ZYBAR0,ZSBAR0,ZSIZE0,&
   &NBFGSB,ISTORE1,ILM1,IILM1,ZYBAR1,ZSBAR1,ZSIZE1,&
   &NSELECT,NUPTRA,ZF,VAZG)

  IF (NPRECO == 2) THEN
    DO JUPD = 1,ISTORE0
      CALL DEALLOCATE_VECTOR(ZYBAR0(JUPD))
      CALL DEALLOCATE_VECTOR(ZSBAR0(JUPD))
    ENDDO
  ENDIF

  IF (NBFGSB == 2) THEN
    CALL SAVHESS (ITBMIN,ZDIAG,ZYBAR1,ZSBAR1,NVADIM,ISTORE1,&
     &ILM1,IILM1,ZSIZE1)
    DO JUPD = 1,ISTORE1
      CALL DEALLOCATE_VECTOR(ZYBAR1(JUPD))
      CALL DEALLOCATE_VECTOR(ZSBAR1(JUPD))
    ENDDO
  ENDIF
ELSE
  IF (LAVCGL) THEN
    WRITE(NULOUT,*) '--- Variational job : minimization ',&
     &'(Lanczos method)-----------'

    CALL ALLOCATE_VECTOR(ZLANCZOS,NVADIM)
    ZLANCZOS = VAZG
    CALL CONGRAD (VAZX,VAZG,ZLANCZOS,ZEPS,ITER,ZGOLUBU,ZGOLUBL,.TRUE., .TRUE.)
    CALL DEALLOCATE_VECTOR(ZLANCZOS)

  ELSEIF (LTNEWT) THEN
    WRITE(NULOUT,*) '--- Variational job : minimization ',&
     &'(truncated-Newton method)------------------'
    INFO=1
    call tnewt (VAZX,ZF,VAZG,NVADIM,NITER,NSIMU,NITERIN,&
     &SIM4D,SCAAS_DV_DV,CTONB,CTCAB,itdone,GREDTN,ZDX,&
     &ZDF1,IMP,INFO,ITBMIN)
    WRITE(UNIT=NULOUT,FMT='('' tnewt did '',i4,'' iterations'')')itdone
  ELSE
    WRITE(NULOUT,*) '--- Variational job : minimization ',&
     &'(quasi-Newton method)------------------'
    CALL ALLOCATE_VECTOR(ZDIAG,NVADIM)
    INMUPD=NMUPD
    DO JUPD=1,INMUPD
      CALL ALLOCATE_VECTOR(ZYBAR(JUPD),NVADIM)
      CALL ALLOCATE_VECTOR(ZSBAR(JUPD),NVADIM)
    ENDDO
    IF (LMULTINC) THEN
       CALL SUHMINC(NMUPD,NVADIM,ZDIAG,ZYBAR,ZSBAR,ITBMIN,&
        &ILM0,IILM0,ZSIZE0,LWARM)
    ELSE
       CALL SUHESS(NMUPD,NVADIM,ZDIAG,ZYBAR,ZSBAR,ITBMIN,&
        &ILM0,IILM0,ZSIZE0,LWARM)
    ENDIF
    CALL M1QN3(SIM4D,SCAAS_DV_DV,CTONB,CTCAB,NVADIM,VAZX,ZF,VAZG,ZDX &
     &,ZDF1,ZEPS,IMP,IO,INFO &
     &,ITER,ISIM,ITBMIN,NMUPD,INMUPD,ZDIAG,ZYBAR,ZSBAR)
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
         &'OUTPUT MODE OF M1QN3 UNACCEPTABLE ',INFO
        IF (L_CHECK_CONVERGENCE .OR. INFO==2) THEN
          CALL ABOR1 ('CVA1: CONVERGENCE CHECK FAILS')
        ELSE
          WRITE (NULOUT,*)'ABORT DISABLED BECAUSE L_CHECK_CONVERGENCE==.FALSE.'
        ENDIF
      ENDIF
    ENDIF

    CALL SAVHESS (ITBMIN,ZDIAG,ZYBAR,ZSBAR,NVADIM,INMUPD,&
     &ILM0,IILM0,ZSIZE0)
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

!        8.    Test of the quality of the minimization.
!              ----------------------------------------

!        8.1   Diagnose decrease of cost-function and gradient norm.

WRITE(NULOUT,*) '--- Variational job : final call to simulator ',&
                &'-----------------------------'
N1SDI=1
N1GDI=1
N1POS=1
INDIC=4
ZF=_ZERO_
NSIM4D=NSIM4DL
CALL SIM4D(INDIC,NVADIM,VAZX,ZF,VAZG,NSIM4D)
ZVAZGNO=_ZERO_
CALL SCAAS(NVADIM,VAZG,VAZG,ZVAZGNO)
ZFE=ZF
ZGE=ZVAZGNO
WRITE(UNIT=NULOUT,FMT='(''   FINAL GRADIENT NORM SQUARED : ''&
    &,E14.7,'' COST FUNCTION : '',E14.7)')&
     &ZGE,ZFE
WRITE(NULOUT,*) '--- Variational job : diagnose quality of the ',&
                &'minimization ----------------'
IF(ZFI <= _ZERO_) ZFI=_ONE_
IF(ZGI <= _ZERO_) ZGI=_ONE_

WRITE(UNIT=NULOUT,FMT='('' RATIO FINAL/INITIAL  GRADIENT : ''&
    &,E14.7,'' COST FUNCTION : '',E14.7)')&
     &ZGE/ZGI,ZFE/ZFI

IF (ZGE/ZGI  >  R_NORM_REDUCTION_ABORT_LEVEL) THEN
  WRITE (NULERR,*) 'CONVERGENCE CHECK FAILS:'
  WRITE (NULERR,*) 'REDUCTION IN GRADIENT NORM SQUARED EXCEEDS',&
   &R_NORM_REDUCTION_ABORT_LEVEL
  IF (L_CHECK_CONVERGENCE) THEN
    CALL ABOR1 ('CVA1: CONVERGENCE CHECK FAILS')
  ELSE
    WRITE (NULOUT,*)'ABORT DISABLED BECAUSE L_CHECK_CONVERGENCE==.FALSE.'
  ENDIF
ENDIF

N1SDI=0
N1GDI=0

!         Save the analysis and gradient for the GCV calculation

IF (LAVCGL .AND. LGCV) THEN
  CALL ALLOCATE_VECTOR(ZVAZXAN,NVADIM)
  CALL ALLOCATE_VECTOR(ZVAZGAN,NVADIM)
  ZVAZXAN = VAZX
  ZVAZGAN = VAZG
ENDIF

!        8.2   CHECK GRADIENT.

IF(LTEST .AND. NITER > 0) THEN
  WRITE(NULOUT,*) '--- Variational job : test gradient after ',&
   &'minimization ----------------------'
  NDIAG=0
  N1POS=0
  CALL GRTEST(SIM4D,SCAAS_DV_DV,NVADIM,VAZX,ZF,VAZG,RDX,28,NULOUT)
  NDIAG=1
ENDIF
!     ------------------------------------------------------------------

!      9.  Save results of variational job.
!          --------------------------------

!        9.1   Write estimate of the Hessian

!              SAVMINFP performs internal FullPos - Not Yet!
!              Instead, use normal MX-files, produced by STEPO elsewhere.
!              SAVMINI not needed for 3d-var.

IF ( (.NOT.LAVCGL).AND.&
     &((NCONF==131).OR.(NCONF==101).OR.(NCONF==151)) ) THEN
  WRITE(NULOUT,*) '--- Variational job : write estimate ',&
   &'of the Hessian -----------------------'

  IF(NCONF == 131.AND.NSTOP > 0.AND.NUPTRA /= NRESUPD-1) THEN
    CALL SAVMINI (VAZX)
  ENDIF
ENDIF

!         9.2 Save observation files with feed-back diagnostics.

IF ((.NOT.LSIMOB) .AND. LOBS .AND.(.NOT.LAVCGL)) THEN
  CALL GSTATS(47,0)
  WRITE(NULOUT,*) '--- Variational job : write final obs ',&
   &'files -------------------------------'
  WRITE(NULOUT,'('' ** WRITE-OUT OBS. (CMA) '')')
  WRITE(NULOUT,'(''    FILE UNIT NO.: '',I4)') NCMAFL  (1)
  WRITE(NULOUT,'(''    FILE NAME    : '',A)') CMAFILES(1)
  IADDRC=NTSLPT(1)+1
  CALL WRITEOBA(NCMAFL(1),CMAFILES(1),IADDRC)
  CALL GSTATS(47,1)
ENDIF


!         9.4 Estimate and write out standard dev of an/fc errors.
!             We do ESTSIGA if LBGOBS in order to have BgQC unaffected
!             for all conventional data.

IF (LWRISIGA .OR. LWRISIGF) THEN
  WRITE(NULOUT,*) '--- Variational job : write estimates of ',&
   &'analysis/forecast errors-----------------'

  IF (LADJUSTAE) CALL ADJUSTAE

  IF (NBGVECS==0.OR.(LBGOBS .AND. .NOT.LBGM)) CALL ESTSIGA ('an')
  IF (LWRISIGA) CALL WRITESD (CFNSIGA,'ea')

  IF (LWRISIGF) THEN
    CALL ESTSIG
    CALL WRITESD(CFNSIGF,'ef')
  ENDIF
ENDIF

!        9.5  Calculate Generalized Cross-Validation function

IF (LAVCGL .AND. LGCV) THEN

!         Calculate the numerator (the contribution to Jo at the
!         analysis point from the selected observations). Store in ZGCV.

  NSIM4D=0
  LLJC=LJC
  LJC=.FALSE.
  ALLOCATE (IGCVVAR(JPXVAR,JPNOTP))
  IGCVVAR(:,:) = NOTVAR (:,:)
  NOTVAR (:,:) = NGCVVAR(:,:)
  ZF=_ZERO_
  N1POS=1
  N1SDI=1
  N1GDI=1

  CALL SIM4D(4,NVADIM,VAZX,ZF,VAZG,NSIM4D)

  ZGCV = GCVJO
  LJC=LLJC

!         Calculate the denominator (trace(I-A))

  VAZX = _ZERO_
  LGCVJO=.TRUE.
  NSIM4D=0
  N1POS=1
  N1SDI=1
  N1GDI=1
  CALL ALLOCATE_VECTOR(ZLANCZOS,NVADIM)

  CALL SIM4D(4,NVADIM,VAZX,ZF,ZLANCZOS,NSIM4D)

  ZLANCZOS%local(MAX(ZLANCZOS%local_start,NVAFIE*NVAFRE+1):&
                &MIN(ZLANCZOS%local_end  ,NVADIM         )  ) = 0.

  INOBS = NINT(ZF)

  LGCVJO=.FALSE.
  NSIM4D=0
  N1POS=1
  N1SDI=1
  N1GDI=1
  NOTVAR(:,:) = IGCVVAR(:,:)
  DEALLOCATE (IGCVVAR)

  VAZX = ZVAZXAN
  VAZG = ZVAZGAN
  CALL DEALLOCATE_VECTOR(ZVAZXAN)
  CALL DEALLOCATE_VECTOR(ZVAZGAN)

  ITER = NITERGCV

  CALL CONGRAD (VAZX,VAZG,ZLANCZOS,ZEPS,ITER,ZGOLUBU,ZGOLUBL,&
   &.FALSE., .FALSE.)
  CALL DEALLOCATE_VECTOR(ZLANCZOS)

  WRITE (NULOUT,'(''---- Summary of GCV calculation ----''/)')
  WRITE (NULOUT,*) 'Jo at analysis point        =',ZGCV
  WRITE (NULOUT,*) 'Number of obs. departures   =',INOBS
  WRITE (NULOUT,*) 'Bounds on estimated trace(A)=',ZGOLUBU,ZGOLUBL

  IF (ABS(ZGOLUBU-ZGOLUBL)  >  1E-2_JPRB*ABS(ZGOLUBU+ZGOLUBL)) THEN
    WRITE (NULOUT,*) 'WARNING: Bounds have not converged'
  ENDIF

  IF (SQRT(ZGOLUBU*ZGOLUBL) > REAL(INOBS,JPRB)) THEN
    WRITE (NULOUT,*) 'ERROR: Trace(A) > Number of obs'
    CALL ABOR1 ('CVA1: GCV has Trace(A) > Number of obs')
  ENDIF

  ZGCV = INOBS * ZGCV / (REAL(INOBS,JPRB)-SQRT(ZGOLUBU*ZGOLUBL))**2

  WRITE (NULOUT,*) 'Generalized Cross Validation Function = ',ZGCV
  WRITE (NULOUT,*)
ENDIF


!     ------------------------------------------------------------------

WRITE(NULOUT,*) '--- End of variational job.-------------------'
CALL GSTATS(20,1)
RETURN
END SUBROUTINE CVA1
