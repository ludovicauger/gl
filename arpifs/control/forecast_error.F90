SUBROUTINE FORECAST_ERROR

#include "tsmbkind.h"

USE PARDIMO  , ONLY : JPNOTP   ,JPXVAR
USE YOMVAR   , ONLY : CFNSIGF  ,NSIM4D   ,NBGVECS  ,NITER    ,&
           &CFNSIGA  ,LWRISIGA ,CFNSIGB  ,LWRISIGB ,NSIM4DL  ,&
           &LWRISIGF ,LGCV     ,LGCVJO   ,LJC      ,LJCDFI   ,&
           &NITERGCV ,GCVJO    ,RCVGE    ,L3DFGAT  ,NPCVECS  ,&
           &R_NORM_REDUCTION_ABORT_LEVEL ,L_CHECK_CONVERGENCE,&
           &NUPTRA   ,LSKIPMIN, NDIAG, LTEST, RDX, LTOVSCV   ,&
           &L_INFO_CONTENT, N_INFO_CONTENT_METHOD, N_INFO_CONTENT_SEED ,&
           &EVBCGL
USE YOMCMA   , ONLY : NRESUPD
USE YOMCVA   , ONLY : VAZX     ,VAZG     ,SCALPSQRT_DV ,RSCALPSQRT_DV
USE YOMCT0   , ONLY : LBACKG   ,LOBS     ,LSIMOB   ,LELAM
USE YOMCT1   , ONLY : N1POS    ,N1GDI    ,N1SDI
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMCOSJO , ONLY : NOTVAR   ,NGCVVAR
USE YOMTNEWT , ONLY : LIDMODEL
USE CONTROL_VECTORS
USE YOMDIM   , ONLY : NFD2D
USE YOMMP    , ONLY : NPSP
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP7A3    ,SP7A2    ,SPA1     ,SP7A1
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVBG
USE YOMANCS  , ONLY : RMDI
USE YOMVCGL  , ONLY : VCGLEV   ,RCGLEV, NVCGLEV
USE RANDOM_NUMBERS


#ifdef DOC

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
!                  N1CG1  - minimization algorithm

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
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * LOCAL EXTERNAL FUNCTIONS:
EXTERNAL SIM4D,PROSCA

! * LOCAL INTEGER ARRAYS:
INTEGER_M , ALLOCATABLE, DIMENSION(:,:) :: IGCVVAR

! * LOCAL TYPE "control_vector" VARIABLES:
TYPE(control_vector) :: ZLANCZOS, ZVAZXAN, ZVAZGAN

! * LOCAL INTEGER SCALARS:
INTEGER_M :: INOBS, ITER, INDIC, IDUM, INVECS, J

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLJC, LLJCDFI, LLGOLUB

! * LOCAL REAL SCALARS:
REAL_B :: ZEPS, ZF, ZFI, ZGI, ZFE, ZGE, ZGCV, ZGOLUBL_INV, ZGOLUBU_INV, &
        & ZGOLUBL_LOG, ZGOLUBU_LOG, ZVAZGNO

! * LOCAL REAL ARRAYS:
REAL_B, ALLOCATABLE :: ZRAND(:)

!     ------------------------------------------------------------------

INTERFACE
#include "savmini.h"
END INTERFACE

!     ------------------------------------------------------------------

!        1.2 Diagnose background error setup
!            -------------------------------

IF (LBACKG) THEN
  WRITE(NULOUT,*) '--- Variational job : Diagnose background ',&
   &'error setup ----------------------------'
  CALL BGVECS
  IF(LWRISIGB)  CALL WRITESD(CFNSIGB,'eb')
ENDIF

!     ------------------------------------------------------------------

!        2.  Compute initial cost-function and gradient.
!            -------------------------------------------

WRITE(NULOUT,*) '--- Variational job : initial call to ',&
                &'simulator ----------------------------'

IF (L3DFGAT) THEN
  LIDMODEL=.TRUE.
ENDIF

IDUM=-999
ZF=_ZERO_
NSIM4D=0
N1POS=1
N1SDI=1
N1GDI=1
CALL SIM4D(4,IDUM,VAZX,ZF,VAZG,NSIM4D)
ZVAZGNO=_ZERO_
ZFI=ZF
CALL SCAAS(IDUM,VAZG,VAZG,ZVAZGNO)
ZGI=ZVAZGNO
WRITE(UNIT=NULOUT,FMT='('' INITIAL GRADIENT NORM SQUARED : ''&
    &,E14.7,'' COST FUNCTION : '',E14.7)')&
     &ZGI,ZFI

IF(LTEST) THEN
  WRITE(NULOUT,*) '--- Variational job : test gradient before ',&
   &'minimization ----------------------'
  NDIAG=0
  N1POS=0
  N1SDI=0
  N1GDI=0
  NSIM4D=0
  CALL GRTEST(SIM4D,PROSCA,VAZX,RDX,8,NULOUT)
  NSIM4D=1
  NDIAG=1
ENDIF

!     ------------------------------------------------------------------

!        3.    Minimization.
!              -------------

!        3.1   Initialize.

ZEPS=RCVGE
ITER=NITER
N1POS=0
N1SDI=0
N1GDI=0

CALL ALLOCATE_CTLVEC(ZLANCZOS)

IF (L_INFO_CONTENT) THEN

!== For the analysis-difference method, compute and save the unperturbed analysis

  IF (N_INFO_CONTENT_METHOD==2) THEN
    ITER=NITER/2
    INVECS=ITER+1
    CALL CONGRAD (VAZX,VAZG,ZLANCZOS,ZEPS,EVBCGL,ITER,INVECS, &
            & ZGOLUBU_INV,ZGOLUBL_INV, ZGOLUBU_LOG,ZGOLUBL_LOG, &
            & .FALSE., .TRUE., .FALSE.)
    CALL ALLOCATE_CTLVEC(ZVAZXAN)
    ZVAZXAN=VAZX
  ENDIF

!== generate random vector in the Euclidean inner-prouct space
  ALLOCATE (ZRAND(ZLANCZOS%nsizeg))
  CALL SETRAN (N_INFO_CONTENT_SEED)
  CALL UNIFORM_DISTRIBUTION (ZRAND)
  WHERE (ZRAND(:)>0.5_JPRB)
    ZRAND(:)=1.0_JPRB
  ELSEWHERE
    ZRAND(:)=-1.0_JPRB
  END WHERE
  ZLANCZOS = ZRAND(:)
  DEALLOCATE (ZRAND)
  ZLANCZOS%data = ZLANCZOS%data * RSCALPSQRT_DV%data

  IF (N_INFO_CONTENT_METHOD==1) THEN
    LLGOLUB = .TRUE.
  ELSE IF (N_INFO_CONTENT_METHOD==2) THEN
    ITER = NITER/2

!== save the perturbation
    CALL ALLOCATE_CTLVEC(ZVAZGAN)
    ZVAZGAN=ZLANCZOS

!== take the perturbation to model space and perturb the background
    ZLANCZOS%data = -ZLANCZOS%data * RSCALPSQRT_DV%data
    CALL CHAVARIN (ZLANCZOS)
    SP7A3(:,:,:) = SPA3(:,:,:)
    IF(NPSP == 1) SP7A2(:,1:NFD2D) = SPA2(:,1:NFD2D)
    IF (LELAM) SP7A1(:,:) = SPA1(:,:)
    IF(LTOVSCV) THEN
      WHERE(TOVSCVBG(:,:) /= RMDI) TOVSCVBG(:,:) = TOVSCVX(:,:)
    ENDIF

!== calculate starting gradient for the perturbed analysis
    VAZX=0.0_JPRB
    CALL SIM4D(4,IDUM,VAZX,ZF,VAZG,NSIM4D)
    ZLANCZOS = VAZG
    LLGOLUB = .FALSE.
  ENDIF
ELSE
  ZLANCZOS = VAZG
  LLGOLUB = .FALSE.
ENDIF

!        3.3   Minimize.

WRITE(NULOUT,*) '--- Variational job : minimization ',&
 &'(Lanczos method)-----------'

INVECS=ITER+1
CALL CONGRAD (VAZX,VAZG,ZLANCZOS,ZEPS,EVBCGL,ITER,INVECS, &
            & ZGOLUBU_INV,ZGOLUBL_INV, ZGOLUBU_LOG,ZGOLUBL_LOG, &
            & .TRUE., .TRUE., LLGOLUB)
CALL DEALLOCATE_CTLVEC(ZLANCZOS)

IF (L_INFO_CONTENT) THEN
  IF (N_INFO_CONTENT_METHOD==1) THEN
    WRITE (NULOUT,*) 'Entropy reduction (upper bound) =',ZGOLUBU_LOG
    WRITE (NULOUT,*) 'Entropy reduction (lower bound) =',ZGOLUBL_LOG
    WRITE (NULOUT,*) 'Degrees of freedom for signal (upper bound) =',ZGOLUBU_INV
    WRITE (NULOUT,*) 'Degrees of freedom for signal (lower bound) =',ZGOLUBL_INV
  ELSE IF (N_INFO_CONTENT_METHOD==2) THEN
    VAZX%data=(VAZX%data-ZVAZXAN%data) * SCALPSQRT_DV%data
    ZVAZGNO = -DOT_PRODUCT (ZVAZGAN,VAZX)
    WRITE (NULOUT,*) 'Degrees of freedom for signal = ',ZVAZGNO
    CALL DEALLOCATE_CTLVEC(ZVAZXAN)
    CALL DEALLOCATE_CTLVEC(ZVAZGAN)
  ENDIF
ENDIF

! Transform the eigenvectors to model space and calculate analysis error variance

INVECS = NPCVECS + NVCGLEV
IF (INVECS>0) CALL XFORMEV (INVECS,.TRUE.)

if (ALLOCATED(VCGLEV)) then
  DO j=1,SIZE(VCGLEV)
    call deallocate_ctlvec(VCGLEV(j))
  ENDDO
  DEALLOCATE (VCGLEV)
endif
if (ALLOCATED(RCGLEV)) DEALLOCATE (RCGLEV)

!     ------------------------------------------------------------------

!        4.    Test of the quality of the minimization.
!              ----------------------------------------

!        4.1   Diagnose decrease of cost-function and gradient norm.

WRITE(NULOUT,*) '--- Variational job : final call to simulator ',&
                &'-----------------------------'
N1SDI=1
N1GDI=1
N1POS=1
INDIC=4
ZF=_ZERO_
NSIM4D=NSIM4DL
CALL SIM4D(INDIC,IDUM,VAZX,ZF,VAZG,NSIM4D)
ZVAZGNO=_ZERO_
CALL SCAAS(IDUM,VAZG,VAZG,ZVAZGNO)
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

IF (ZGE/ZGI  >  R_NORM_REDUCTION_ABORT_LEVEL .AND. &
  &  .NOT. LSKIPMIN .AND. &
  &  .NOT.(L_INFO_CONTENT .AND. N_INFO_CONTENT_METHOD==1)) THEN
  WRITE (NULERR,*) 'CONVERGENCE CHECK FAILS:'
  WRITE (NULERR,*) 'REDUCTION IN GRADIENT NORM SQUARED EXCEEDS',&
   &R_NORM_REDUCTION_ABORT_LEVEL
  IF (L_CHECK_CONVERGENCE) THEN
    CALL ABOR1 ('FORECAST_ERROR: CONVERGENCE CHECK FAILS')
  ELSE
    WRITE (NULOUT,*)'ABORT DISABLED BECAUSE L_CHECK_CONVERGENCE==.FALSE.'
  ENDIF
ENDIF

N1SDI=0
N1GDI=0

!     ------------------------------------------------------------------

!        5.0 Write the control vector
!        (Note: CVA2 does not call SAVMINI if NSTOP is zero. Why not?)

IF (NUPTRA /= NRESUPD-1) CALL SAVMINI(VAZX)
IF (VAZX%LMODERR) CALL WRMODERR(VAZX)
IF (VAZX%NPARA>0) CALL WRVAPARAM(VAZX)

!        5.1 Estimate and write out standard dev of an/fc errors.

IF (LWRISIGA .OR. LWRISIGF) THEN
  WRITE(NULOUT,*) '--- Variational job : write estimates of ',&
   &'analysis/forecast errors-----------------'


  IF (NBGVECS==0) CALL ESTSIGA ('an')
  IF (LWRISIGA) CALL WRITESD (CFNSIGA,'ea')

  IF (LWRISIGF) THEN
    CALL ESTSIG
    CALL WRITESD(CFNSIGF,'ef')
  ENDIF
ENDIF

!        5.2  Calculate Generalized Cross-Validation function

IF (LGCV) THEN

!   Save the analysis and gradient for the GCV calculation
  CALL ALLOCATE_CTLVEC(ZVAZXAN)
  CALL ALLOCATE_CTLVEC(ZVAZGAN)
  ZVAZXAN = VAZX
  ZVAZGAN = VAZG

!         Calculate the numerator (the contribution to Jo at the
!         analysis point from the selected observations). Store in ZGCV.

  NSIM4D=0
  LLJC=LJC
  LLJCDFI=LJCDFI
  LJC=.FALSE.
  LJCDFI=.FALSE.
  ALLOCATE (IGCVVAR(JPXVAR,JPNOTP))
  IGCVVAR(:,:) = NOTVAR (:,:)
  NOTVAR (:,:) = NGCVVAR(:,:)
  ZF=_ZERO_
  N1POS=1
  N1SDI=1
  N1GDI=1

  CALL SIM4D(4,IDUM,VAZX,ZF,VAZG,NSIM4D)

  ZGCV = GCVJO
  LJC=LLJC
  LJCDFI=LLJCDFI

!         Calculate the denominator (trace(I-A))

  VAZX = _ZERO_
  LGCVJO=.TRUE.
  NSIM4D=0
  N1POS=1
  N1SDI=1
  N1GDI=1
  CALL ALLOCATE_CTLVEC(ZLANCZOS)

  CALL SIM4D(4,IDUM,VAZX,ZF,ZLANCZOS,NSIM4D)

  IF (ZLANCZOS%lmoderr) ZLANCZOS%moderr(:) = _ZERO_
  IF (ZLANCZOS%ltovscv) ZLANCZOS%tovscv(:) = _ZERO_
  IF (ZLANCZOS%lam1d  ) ZLANCZOS%lamcv(:)  = _ZERO_
  IF (ZLANCZOS%npara>0) ZLANCZOS%params(:) = _ZERO_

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
  CALL DEALLOCATE_CTLVEC(ZVAZXAN)
  CALL DEALLOCATE_CTLVEC(ZVAZGAN)

  ITER = NITERGCV
  INVECS=ITER+1

  CALL CONGRAD (VAZX,VAZG,ZLANCZOS,EVBCGL,ZEPS,ITER,INVECS, &
              & ZGOLUBU_INV, ZGOLUBL_INV, ZGOLUBU_LOG, ZGOLUBL_LOG, &
              & .FALSE., .FALSE., .TRUE.)
  CALL DEALLOCATE_CTLVEC(ZLANCZOS)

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

!        5.3 Save the observation data base
!            ------------------------------

IF (LOBS .AND. (.NOT.LSIMOB) ) THEN
  CALL GSTATS(47,0)
  WRITE(NULOUT,*) '--- Variational job : write final obs ',&
   &'files -------------------------------'
  WRITE(NULOUT,'('' ** WRITE-OUT OBS. '')')
  CALL WRITEOBA
  CALL GSTATS(47,1)
ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FORECAST_ERROR
