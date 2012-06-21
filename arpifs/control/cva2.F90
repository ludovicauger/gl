SUBROUTINE CVA2

#ifdef DOC

!     *CVA2*  - Controls variational assimilation job at level 2.

!     Purpose.
!     --------
!           Controls variational assimilation job at level 2.

!     Interface.
!     ----------
!        *CALL* *CVA2

!     Externals.   SIM4D  - simulator (for X computes J and grad(J) )
!     ----------   SCAAS  - scalar product computation
!                  CTONB  - change of base (for M1QN3 only)
!                  CTCAB  - change of base inverse (for M1QN3 only)
!                  M1QN3  - minimization algorithm (X = 2 or 3)
!                  N1CG1  - minimization algorithm

!     Reference.
!     ----------

!     Author.
!     -------
!        Y. Tremolet

!     Modifications.
!     --------------
!        Original : 00-06-16
!          Split from CVA1.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMVAR   , ONLY : NITER    ,NSIMU    ,NINFRA   ,NMIMP    ,&
           &NSIM4D   ,NDIAG    ,NSIM4DL  ,NUPTRA   ,RDX      ,&
           &RXMIN    ,RCVGE    ,R_NORM_REDUCTION_ABORT_LEVEL ,&
           &L_CHECK_CONVERGENCE,LTEST    ,&
           &L3DFGAT  ,ZEPSNEG  ,LN1CG1   ,N1IMP    ,NSELECT  ,&
           &NPRECO   ,NBFGSB   ,LMULTINC
USE YOMCVA   , ONLY : NVADIM   ,VAZX     ,VAZG
USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LBACKG   ,LOBS     ,&
           &LSIMOB   ,NSTOP
USE YOMCT1   , ONLY : N1POS    ,N1GDI    ,N1SDI
USE YOMLUN   , ONLY : NULOUT   ,NULERR   ,NCMAFL
USE YOMIOMI  , ONLY : NMUPD    ,LWARM_RD ,LWARM_WR
USE YOMCOSJO , ONLY : LVARQC   ,NITERQC
USE YOMMP    , ONLY : MYPROC
USE YOMTNEWT , ONLY : LTNEWT   ,NITERIN  ,GREDTN    ,LIDMODEL
USE YOMCMA   , ONLY : NRESUPD
USE YOMCUN   , ONLY : CMAFILES
USE YOMECTAB , ONLY : NTSLPT
USE YOM_DISTRIBUTED_VECTORS
USE SUB_SCAAS

IMPLICIT NONE

INTEGER_M :: IADDRC, ITBMIN  (5), ISTORE0,ISTORE1,IILM0,IILM1,&
        &ILM0(NMUPD+3),ILM1(NMUPD+3)

REAL_B :: ZSIZE0,ZSIZE1

TYPE (DISTRIBUTED_VECTOR) :: ZYBAR0(NMUPD),ZSBAR0(NMUPD)
TYPE (DISTRIBUTED_VECTOR) :: ZYBAR1(NMUPD),ZSBAR1(NMUPD)
TYPE (DISTRIBUTED_VECTOR) :: ZYBAR(NMUPD),ZSBAR(NMUPD)
TYPE (DISTRIBUTED_VECTOR) :: ZDIAG

!     LOCAL INTEGER SCALARS
INTEGER_M :: IMP, INDIC, INFO, INMUPD, IIO, ISIM, itdone, ITER, JUPD

!     LOCAL REAL SCALARS
REAL_B :: ZDF1, ZDX, ZEPS, ZF, ZFE, ZFI, ZGE, ZGI, ZVAZGNO

EXTERNAL SIM4D,CTONB,CTCAB

!     ------------------------------------------------------------------

!        1.  Compute initial cost-function and gradient.
!            -------------------------------------------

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

!        1.2   CHECK GRADIENT.

IF(LTEST) THEN
  WRITE(NULOUT,*) '--- Variational job : test gradient before ',&
   &'minimization ----------------------'
  NDIAG=0
  N1POS=0
  N1SDI=0
  N1GDI=0
  NSIM4D=0
  CALL GRTEST(SIM4D,SCAAS_DV_DV,NVADIM,VAZX,ZF,VAZG,RDX,8,NULOUT)
  NSIM4D=1
  NDIAG=1
ENDIF

!     ------------------------------------------------------------------

!        2.    Minimization.
!              -------------

!        2.1   Initialize.

ZDX = RXMIN
ZDF1=ZF/NINFRA
ZEPS=RCVGE
IMP=NMIMP
IIO=NULOUT
ITER=NITER
ISIM=NSIMU
N1POS=0
N1GDI=0
INFO=0
IF ( LWARM_RD .AND. ((NCONF==131).OR.(NCONF==101).OR.(NCONF==151)) )INFO=2

!        2.2   Initialization for N1CG1

ISTORE0=NMUPD
ISTORE1=NMUPD
IILM0=ISTORE0+3
IILM1=ISTORE1+3

!        2.3   Minimize.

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
       &ITBMIN,ILM0,IILM0,ZSIZE0,LWARM_RD)
    ELSE
      CALL SUHESS(ISTORE0,NVADIM,ZDIAG,ZYBAR0,ZSBAR0,&
       &ITBMIN,ILM0,IILM0,ZSIZE0,LWARM_RD)
    ENDIF
  ENDIF

  IF (NBFGSB == 2) THEN
    DO JUPD = 1,ISTORE1
      CALL ALLOCATE_VECTOR(ZYBAR1(JUPD),NVADIM)
      CALL ALLOCATE_VECTOR(ZSBAR1(JUPD),NVADIM)
    ENDDO
  ENDIF

  CALL N1CG1 (SIM4D,NVADIM,VAZX,ZEPSNEG,ZEPS,ITER,N1IMP,IIO,INFO,&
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
    IF( LWARM_WR )THEN
      CALL SAVHESS (ITBMIN,ZDIAG,ZYBAR1,ZSBAR1,NVADIM,ISTORE1,&
       &ILM1,IILM1,ZSIZE1)
    ENDIF
    DO JUPD = 1,ISTORE1
      CALL DEALLOCATE_VECTOR(ZYBAR1(JUPD))
      CALL DEALLOCATE_VECTOR(ZSBAR1(JUPD))
    ENDDO
  ENDIF
ELSE
  IF (LTNEWT) THEN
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
        &ILM0,IILM0,ZSIZE0,LWARM_RD)
    ELSE
       CALL SUHESS(NMUPD,NVADIM,ZDIAG,ZYBAR,ZSBAR,ITBMIN,&
        &ILM0,IILM0,ZSIZE0,LWARM_RD)
    ENDIF
    CALL M1QN3(SIM4D,SCAAS_DV_DV,CTONB,CTCAB,NVADIM,VAZX,ZF,VAZG,ZDX &
     &,ZDF1,ZEPS,IMP,IIO,INFO &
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
          CALL ABOR1 ('CVA2: CONVERGENCE CHECK FAILS')
        ELSE
          WRITE (NULOUT,*)'ABORT DISABLED BECAUSE L_CHECK_CONVERGENCE==.FALSE.'
        ENDIF
      ENDIF
    ENDIF

    IF( LWARM_WR )THEN
      CALL SAVHESS (ITBMIN,ZDIAG,ZYBAR,ZSBAR,NVADIM,INMUPD,&
       &ILM0,IILM0,ZSIZE0)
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

!        3.    Test of the quality of the minimization.
!              ----------------------------------------

!        3.1   Diagnose decrease of cost-function and gradient norm.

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
    CALL ABOR1 ('CVA2: CONVERGENCE CHECK FAILS')
  ELSE
    WRITE (NULOUT,*)'ABORT DISABLED BECAUSE L_CHECK_CONVERGENCE==.FALSE.'
  ENDIF
ENDIF

N1SDI=0
N1GDI=0

!     ------------------------------------------------------------------

!      4.  Save results of variational job.
!          --------------------------------

!      4.1   Write estimate of the Hessian

!              SAVMINFP performs internal FullPos - Not Yet!
!              Instead, use normal MX-files, produced by STEPO elsewhere.
!              SAVMINI not needed for 3d-var.

IF ( ((NCONF==131).OR.(NCONF==101).OR.(NCONF==151)) ) THEN
  WRITE(NULOUT,*) '--- Variational job : write estimate ',&
   &'of the Hessian -----------------------'

  IF(NCONF == 131.AND.NSTOP > 0.AND.NUPTRA /= NRESUPD-1) THEN
    CALL SAVMINI (VAZX)
  ENDIF
ENDIF

!      4.2 Save observation files with feed-back diagnostics.

IF (LOBS .AND. (.NOT.LSIMOB) ) THEN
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
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CVA2
