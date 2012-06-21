SUBROUTINE CVA1


#include "tsmbkind.h"

USE PARDIMO  , ONLY : JPNOTP   ,JPXVAR
USE YOMDIM   , ONLY : NFLEV    ,NFLEVG
USE YOMDIMO  , ONLY : NOBFNUM
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,&
            &SPO3     ,SPW      ,SPS      ,SPSPD    ,SPSVD    ,&
            &SPSV     ,SPSP     ,SPOR
USE YOMVAR   , ONLY : CFNSIGF  ,NITER    ,NSIMU    ,NINFRA   ,&
            &NMIMP    ,NSIM4D   ,NDIAG    ,NSIM4DL  ,NUPTRA   ,&
            &NBGVECS  ,RDX      ,RXMIN    ,RCVGE    ,CFNSIGA  ,&
            &R_NORM_REDUCTION_ABORT_LEVEL ,LTEST    ,LTRREF   ,&
            &LWRIFI   ,LAVCGL   ,LMOSCARQ ,LWRISIGA ,LWRISIGF ,&
            &L_CHECK_CONVERGENCE,LADVSIGA ,LWRISIGB ,CFNSIGB  ,&
            &LBGM               ,ZEPSNEG  ,LTNBFGS  ,LN1CG1   ,&
            &N1IMP    ,NSELECT  ,NPRECO   ,NBFGSB   ,LMULTINC
USE YOMVFP   , ONLY : LARCHFP
USE YOMCVA   , ONLY : NVADIM   ,VAZX     ,VAZG
USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,LGUESS   ,LOBS     ,&
            &LOBSREF  ,LOBSIO   ,LSIMOB   ,LELAM    ,LSLAG    ,&
            &LBACKG   ,LFDBOP
USE YOMCT0B  , ONLY : LECMWF
USE YOMCT1   , ONLY : N1POS    ,N1GDI    ,N1SDI    ,LRFILAF
USE YOMLUN   , ONLY : NULOUT   ,NCMAFL   ,NULERR
USE YOMCUN   , ONLY : CMAFILES
USE YOMECTAB , ONLY : NTSLPT   ,NTSLOTNO
USE YOMIOMI  , ONLY : NMUPD    ,LINMEM   ,LWARM
USE YOEPHY   , ONLY : LEPHYS   ,LEAERO   ,LECOND   ,LECUMF   ,&
            &LEDCLD   ,LEEVAP   ,LEGWDG   ,LEOZOC   ,LEQNGT   ,&
            &LERADC   ,LERADI   ,LERADS   ,LESATU   ,LESICE   ,&
            &LESURF   ,LEVDIF   ,LEDYNT   ,LEZERO   ,LAGPHY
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
USE YOMCOSJO , ONLY : LVARQC   ,NITERQC
USE YOMMP    , ONLY : MYPROC
USE YOMTNEWT , ONLY : LTNEWT   ,NITERIN  ,GREDTN
USE YOMCMA   , ONLY : NRESUPD
USE YOM_DISTRIBUTED_VECTORS
USE SUB_SCAAS
USE YOMDYN   , ONLY : LFREIN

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
!                  CAIN   - canonical injection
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

USE YOMCAIN , ONLY : CAIN
USE YEMECAIN, ONLY : ECAIN


IMPLICIT NONE

INTEGER_M :: ITBMIN  (5),IPRINT(2),&
        &ISTORE0,ISTORE1,IILM0,IILM1,&
        &ILM0(NMUPD+3),ILM1(NMUPD+3)

LOGICAL LLVARQC(JPXVAR,JPNOTP)

REAL_B :: ZSIZE0,ZSIZE1

TYPE (DISTRIBUTED_VECTOR) :: ZYBAR0(NMUPD),ZSBAR0(NMUPD)
TYPE (DISTRIBUTED_VECTOR) :: ZYBAR1(NMUPD),ZSBAR1(NMUPD)
TYPE (DISTRIBUTED_VECTOR) :: ZYBAR(NMUPD),ZSBAR(NMUPD)
TYPE (DISTRIBUTED_VECTOR) :: ZDIAG

EXTERNAL SIM4D,CTONB,CTCAB

!     LOCAL INTEGER SCALARS
INTEGER_M :: IADDRC, IMP, INDIC, INFO, INMUPD, IO, ISIM,&
             &itdone, ITER, JCMNUM, JUPD

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFIRST, LLINOR, LLSPOR

!     LOCAL REAL SCALARS
REAL_B :: ZDF1, ZDX, ZEPS, ZF, ZFE, ZFI, ZGE, ZGI, ZVAZGNO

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
  IF (.NOT.LECMWF) CALL SUCOS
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
      LEDYNT=.FALSE.
      LEZERO=.FALSE.
      LESATU=.FALSE.
      LAGPHY=.FALSE.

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

!        5.    Preconditioning. (if LSIMOB=.T.)
!              --------------------------------

IF(LMOSCARQ) CALL MOSCA(20)

!        5.1 Diagnose background error setup
IF (LBACKG .AND. (LAVCGL .OR. NBGVECS>0) ) THEN
  WRITE(NULOUT,*) '--- Variational job : Diagnose background ',&
   &'error setup ----------------------------'
  CALL BGVECS
  IF (LWRISIGB .and. .not.LFDBOP)  CALL WRITESD (CFNSIGB,'eb')
ENDIF

!     ------------------------------------------------------------------

!        6.    Test of the quality of the gradient.
!              ------------------------------------

!        6.1 Compute initial cost-function and gradient.

WRITE(NULOUT,*) '--- Variational job : initial call to ',&
                &'simulator ----------------------------'

!     Variational quality control is not allowed until main minimization
LLVARQC(:,:)=LVARQC(:,:)
LVARQC(:,:)=.FALSE.

ZF=_ZERO_
NSIM4D=0
N1POS=1
N1SDI=1
N1GDI=1
call simplify (.false.)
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
  call simplify (.false.)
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

!     Variational quality control may only be allowed during main minimization
LVARQC(:,:)=LLVARQC(:,:)

WRITE(NULOUT,*) ' '
IF (LAVCGL) THEN
  WRITE(NULOUT,*) '--- Variational job : minimization ',&
   &'(conjuguate-gradient method)-----------'
  CALL CONGRAD (NVADIM,VAZX,VAZG,ZEPS,ITER)
ELSEIF (LTNEWT) THEN
  WRITE(NULOUT,*) '--- Variational job : minimization ',&
   &'(truncated-Newton method)------------------'
  CALL SUHESS(NMUPD,NVADIM,ZDIAG,ZYBAR,ZSBAR,ITBMIN,&
   &ILM0,IILM0,ZSIZE0,LINMEM,LWARM)
  INFO=1
  call tnewt (VAZX,ZF,VAZG,NVADIM,NITER,NSIMU,NITERIN,&
   &SIM4D,SCAAS_DV_DV,CTONB,CTCAB,itdone,GREDTN,ZDX,&
   &ZDF1,IMP,INFO,ITBMIN)
  WRITE(UNIT=NULOUT,FMT='('' tnewt did '',i4,'' iterations'')')itdone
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
       &ITBMIN,ILM0,IILM0,ZSIZE0,LINMEM,LWARM)
    ELSE
      CALL SUHESS(ISTORE0,NVADIM,ZDIAG,ZYBAR0,ZSBAR0,&
       &ITBMIN,ILM0,IILM0,ZSIZE0,LINMEM,LWARM)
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
    CALL SAVMINI(ITBMIN,ZDIAG,ZYBAR1,ZSBAR1,VAZX,NVADIM,ISTORE1,&
     &ILM1,IILM1,ZSIZE1)
    DO JUPD = 1,ISTORE1
      CALL DEALLOCATE_VECTOR(ZYBAR1(JUPD))
      CALL DEALLOCATE_VECTOR(ZSBAR1(JUPD))
    ENDDO
  ENDIF
ELSE
  WRITE(NULOUT,*) '--- Variational job : minimization ',&
   &'(quasi-Newton method)------------------'
  CALL ALLOCATE_VECTOR(ZDIAG,NVADIM)
  IF (LINMEM) THEN
    INMUPD=NMUPD
  ELSE
    INMUPD=1
  ENDIF
  DO JUPD=1,INMUPD
    CALL ALLOCATE_VECTOR(ZYBAR(JUPD),NVADIM)
    CALL ALLOCATE_VECTOR(ZSBAR(JUPD),NVADIM)
  ENDDO
  IF (LMULTINC) THEN
    CALL SUHMINC(NMUPD,NVADIM,ZDIAG,ZYBAR,ZSBAR,ITBMIN,&
     &ILM0,IILM0,ZSIZE0,LINMEM,LWARM)
  ELSE
    CALL SUHESS(NMUPD,NVADIM,ZDIAG,ZYBAR,ZSBAR,ITBMIN,&
     &ILM0,IILM0,ZSIZE0,LINMEM,LWARM)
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
LWRIFI=.FALSE.
N1SDI=1
N1GDI=1
N1POS=1
INDIC=4
ZF=_ZERO_
NSIM4D=NSIM4DL
call simplify (.false.)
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

!        8.2   CHECK GRADIENT.

IF(LTEST .AND. NITER > 0) THEN
  WRITE(NULOUT,*) '--- Variational job : test gradient after ',&
   &'minimization ----------------------'
  NDIAG=0
  N1POS=0
  call simplify (.false.)
  CALL GRTEST(SIM4D,SCAAS_DV_DV,NVADIM,VAZX,ZF,VAZG,RDX,28,NULOUT)
  NDIAG=1
ENDIF
!     ------------------------------------------------------------------

!      9.  Save results of variational job.
!          --------------------------------

!        9.1   Write estimate of the Hessian

!              SAVMINFP performs internal FullPos - Not Yet!
!              Instead, use normal MX-files, produced by STEPO elsewhere.
!              SAVMINI not needed for 3d-var, if LARCHFP.

IF ( (.NOT.LAVCGL).AND.(.NOT.LN1CG1).AND.&
     &((NCONF==131).OR.(NCONF==101).OR.(NCONF==151)) ) THEN
  WRITE(NULOUT,*) '--- Variational job : write estimate ',&
   &'of the Hessian -----------------------'

  IF(LARCHFP) THEN
!EA       ------ CALL SAVMINFP(ITBMIN,ZVATRA,VAZX,NMTRA,NVADIM)
    IF(NCONF == 131.AND.NSTOP > 0.AND.NUPTRA /= NRESUPD-1) THEN
      CALL SAVMINI(ITBMIN,ZDIAG,ZYBAR,ZSBAR,VAZX,NVADIM,INMUPD,&
       &ILM0,IILM0,ZSIZE0)
    ELSE
      WRITE(NULOUT,*)' LARCHFP=T, CALL TO SAVMINI SUPPRESSED IN 3D-VAR!'
    ENDIF
  ELSE
    CALL SAVMINI(ITBMIN,ZDIAG,ZYBAR,ZSBAR,VAZX,NVADIM,INMUPD,&
     &ILM0,IILM0,ZSIZE0)
  ENDIF
ENDIF

!         9.2 Save observation files with feed-back diagnostics.

IF ((.NOT.LSIMOB) .AND. LOBS .AND. (.NOT.LOBSIO) .AND.(.NOT.LAVCGL)) THEN
  CALL GSTATS(47,0)
  WRITE(NULOUT,*) '--- Variational job : write final obs ',&
   &'files -------------------------------'
  DO JCMNUM=1,NOBFNUM
    WRITE(NULOUT,'('' ** WRITE-OUT OBS. (CMA) '')')
    WRITE(NULOUT,'(''    FILE UNIT NO.: '',I4)') NCMAFL  (JCMNUM)
    WRITE(NULOUT,'(''    FILE NAME    : '',A)') CMAFILES(JCMNUM)
    IADDRC=NTSLPT(JCMNUM)+1
    CALL WRITEOBA(NCMAFL(JCMNUM),CMAFILES(JCMNUM),JCMNUM,IADDRC)
  ENDDO
  CALL GSTATS(47,1)
ENDIF

!         9.3 Estimate and write out standard dev of analysis/forecast errors

IF (LWRISIGA .OR. LWRISIGF) THEN
  WRITE(NULOUT,*) '--- Variational job : write estimates of ',&
   &'analysis/forecast errors-----------------'
  IF (NBGVECS==0) CALL ESTSIGA ('an')
  IF (LWRISIGA) CALL WRITESD (CFNSIGA,'ea')

  IF (LWRISIGF) THEN
    IF (LADVSIGA) THEN
      IF (LELAM) THEN
        CALL ECAIN (VAZX)
      ELSE
        CALL CAIN (VAZX)
      ENDIF
      CALL CHAVARIN
      CALL ADVSIGA
      CALL ESTSIGA ('an')
    ENDIF
    IF(.NOT.LBGM) CALL ESTSIG
    CALL WRITESD(CFNSIGF,'ef')
  ENDIF
ENDIF

!     ------------------------------------------------------------------

WRITE(NULOUT,*) '--- End of variational job.-------------------'
CALL GSTATS(20,1)
RETURN
END SUBROUTINE CVA1
