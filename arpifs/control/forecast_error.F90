SUBROUTINE FORECAST_ERROR

#include "tsmbkind.h"

USE PARDIMO  , ONLY : JPNOTP   ,JPXVAR
USE YOMVAR   , ONLY : CFNSIGF  ,NSIM4D   ,NBGVECS  ,NITER    ,&
           &CFNSIGA  ,LWRISIGA ,CFNSIGB  ,LWRISIGB ,NSIM4DL  ,&
           &LWRISIGF ,LGCV     ,LGCVJO   ,LJC      ,LJCDFI   ,&
           &NITERGCV ,GCVJO    ,RCVGE    ,L3DFGAT  ,&
           &R_NORM_REDUCTION_ABORT_LEVEL ,L_CHECK_CONVERGENCE,&
           &NUPTRA
USE YOMCMA   , ONLY : NRESUPD
USE YOMCVA   , ONLY : NVADIM   ,VAZX     ,VAZG     ,NVAFRE   ,NVAFIE
USE YOMCT0   , ONLY : LBACKG   ,LOBS     ,LSIMOB
USE YOMCT1   , ONLY : N1POS    ,N1GDI    ,N1SDI
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMCOSJO , ONLY : NOTVAR   ,NGCVVAR
USE YOMTNEWT , ONLY : LIDMODEL
USE YOM_DISTRIBUTED_VECTORS
USE SUB_SCAAS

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
!        Y. Tremolet

!     Modifications.
!     --------------
!        Original : 00-06-16
!          Split from CVA1.
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

INTEGER_M , ALLOCATABLE, DIMENSION(:,:) :: IGCVVAR

TYPE (DISTRIBUTED_VECTOR) :: ZLANCZOS, ZVAZXAN, ZVAZGAN

!     LOCAL INTEGER SCALARS
INTEGER_M :: INOBS, ITER, INDIC, ISTAT, IADDRC

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLJC,LLJCDFI

!     LOCAL REAL SCALARS
REAL_B :: ZEPS, ZF, ZFI, ZGI, ZFE, ZGE, ZGCV, ZGOLUBL, ZGOLUBU, ZVAZGNO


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

!     ------------------------------------------------------------------

!        3.    Minimization.
!              -------------

!        3.1   Initialize.

ZEPS=RCVGE
ITER=NITER
N1POS=0
N1SDI=0
N1GDI=0

!        3.3   Minimize.

WRITE(NULOUT,*) '--- Variational job : minimization ',&
 &'(Lanczos method)-----------'

CALL ALLOCATE_VECTOR(ZLANCZOS,NVADIM)
ZLANCZOS = VAZG
CALL CONGRAD (VAZX,VAZG,ZLANCZOS,ZEPS,ITER,ZGOLUBU,ZGOLUBL, &
            & .TRUE., .TRUE., .TRUE.)
CALL DEALLOCATE_VECTOR(ZLANCZOS)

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

IF (NUPTRA /= NRESUPD-1) CALL SAVMINI (VAZX)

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

!        5.15 Save the observation data base
!             ------------------------------

IF (LOBS .AND. (.NOT.LSIMOB) ) THEN
  CALL GSTATS(47,0)
  WRITE(NULOUT,*) '--- Variational job : write final obs ',&
   &'files -------------------------------'
  WRITE(NULOUT,'('' ** WRITE-OUT OBS. '')')
  CALL WRITEOBA
  CALL GSTATS(47,1)
ENDIF

!        5.2  Calculate Generalized Cross-Validation function

IF (LGCV) THEN

!   Save the analysis and gradient for the GCV calculation
  CALL ALLOCATE_VECTOR(ZVAZXAN,NVADIM)
  CALL ALLOCATE_VECTOR(ZVAZGAN,NVADIM)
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

  CALL SIM4D(4,NVADIM,VAZX,ZF,VAZG,NSIM4D)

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
              & .FALSE., .FALSE., .FALSE.)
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
    CALL ABOR1 ('FORECAST_ERROR: GCV has Trace(A) > Number of obs')
  ENDIF

  ZGCV = INOBS * ZGCV / (REAL(INOBS,JPRB)-SQRT(ZGOLUBU*ZGOLUBL))**2

  WRITE (NULOUT,*) 'Generalized Cross Validation Function = ',ZGCV
  WRITE (NULOUT,*)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FORECAST_ERROR
