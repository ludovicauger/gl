SUBROUTINE CONGRAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YD_PX,YD_PGRAD,YD_PLANC1,PREDUC,PKAPPA,KMAXIT,KMAXEVECS,&
                  & KMINIT,PGOLUBU_INV,PGOLUBL_INV,PGOLUBU_LOG,PGOLUBL_LOG,&
                  & YDCGLWK,PWORK, PZF,&
                  & LDEVECS,LDSOLVE, LD_LGOLUB,LD_INFO_CONVERGENCE,PRITZMAX,YDVARBC,YDTCV5,YDGOM,YDTCV,YDTCV_BGC,YDGOM5,YDODB,YDJOT)  

!-----------------------------------------------------------------------
!   CONGRAD - Lanczos algorithm linear equation and eigenvalue solver

!   Purpose. Simultaneously minimizes the cost function and determines
!   -------- some of the eigenvalues and eigenvectors of its Hessian.

!   Interface.
!   ----------
!      CALL CONGRAD (...)

!      Explicit arguments: 

!      Inputs: yd_px        -- guess at the vector which minimizes the cost.
!              yd_pgrad     -- gradient of then cost function at initial 'px'.
!              yd_planc1    -- Initial Lanczos vector
!              preduc       -- required reduction in gradient norm,
!                              or dfi-per-iteration if ld_info_convergence.
!              pkappa       -- required precision for eigenvectors.
!              kmaxit       -- iteration stops if number of iterations
!                              exceeds this value.
!              kmaxevecs    -- iteration stops when this number of eigenpairs have converged
!              kminit       -- minimum number of iterations to be performed,
!                              regardless of the convergence criterion.
!                              (Note: if kminit>kmaxit then only kmaxit
!                               iterations will be performed.)
!              ldevecs      -- calculate eigenvectors?
!              ldsolve      -- Solve the linear equation J"(x-x_0)=planc1.
!                              To minimize the cost function, set planc1=-grad(J(x_0))
!              ld_lgolub    -- calculate bounds on d=N-(planc1)'(J'')^-1 planc1
!                              and S=-(planc1)' log_2[(J'')^-1] planc1 /2 ?
!              ld_info_convergence -- use information-based convergence
!                              criterion. Convergence is deemed to have occured
!                              when the relative change in the norm of the solution
!                              vector n one iteration is less than preduc. (In
!                              the un-preconditioned case, the length of the
!                              solution vector is equal to the degrees of
!                              freedom for signal.
!              pzf          -- cost function at initial 'px'
!      Outputs: yd_px       -- improved guess at the vector which minimizes
!                              the cost.
!               yd_pgrad    -- estimate of the gradient of the cost function at final 'px'.
!               preduc      -- achieved estimated reduction in gradient norm,
!                              or dfi-per-iteration
!               pgolubu_inv -- upper bound for: N - (planc1)' (J'')^-1 planc1
!               pgolubl_inv -- lower bound for: N - (planc1)' (J'')^-1 planc1
!               pgolubu_log -- upper bound for: -(planc1)' log_2[(J'')^-1] planc1 /2
!               pgolubl_log -- lower bound for: -(planc1)' log_2[(J'')^-1] planc1 /2
!               kmaxit      -- the number of iterations actually performed
!               kmaxevecs   -- the number of eigenpairs actually converged
!               pritzmax -- largest ritz value
!      Implicit input:  SCALP_STRUCT from YOMCVA

!      Implicit output: eigenvalues and eigenvectors are written by wrevecs to
!                       RCGLEV and YVCGLEV in module YOMVCGL

!   Externals.   SIM4D (or OPK)
!   ----------   SSTEQR/DSTEQR (LAPACK eigen-decomposition routine)
!                SPTSV/DPTSV   (LAPACK symmetric tri-diagonal solver)
!                PRECOND
!                WREVECS
!                ABOR1

!   Reference.
!   ----------
!       None yet!

!   Author.
!   -------
!    Mike Fisher  *ECMWF*
!    Original      94/04/19

!   Modifications.
!   --------------
!    Y.Tremolet:   02-08-05   Use control_vectors.
!    M.Hamrud      01-Oct-2003 CY28 Cleaning
!    M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!    M.Fisher     17-Mar-2004 Optimizations (OpenMP and loop unrolling)
!    M.Fisher     04-Mar-2005 Added L_CHECK_GRADIENT
!    Y.Tremolet   22-Feb-2008 Added YDCGLWK,pwork as arguments
!    D.Dee        04-Mar-2008 Added VarBC gradient diagnostics
!    R. El Khatib  19-Sep-2007 Add a missing PARALLEL directive for OMP
!    C.Loo       21-Apr-2010 Quadratic cost function printed every iteration
!    M.Fisher 15-Feb-2013 SCALP_STRUCT
!    A. Geer       27 Jul 2015 More OOPS cleaning: VARBC by argument

!-----------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE JO_TABLE_MOD , ONLY : JO_TABLE
USE YOMCT0   , ONLY : NCONF, LECMWF
USE YOMCVA   , ONLY : SCALP_STRUCT
USE YOMVAR   , ONLY : LMPCGL, L_CHECK_GRADIENT, RTOL_CHECK_GRADIENT, LVARBC
USE YOMLUN   , ONLY : NULOUT
USE YOMLCZ   , ONLY : XMIN_RITZ
USE YOMMSC   , ONLY : N_DEFAULT_REAL_KIND, N_DOUBLE_KIND
USE VARBC_CLASS,ONLY: CLASS_VARBC   
USE TOVSCV_MOD , ONLY : TOVSCV
USE TOVSCV_BGC_MOD      , ONLY : TOVSCV_BGC
USE CONTROL_VECTORS_MOD, ONLY : CONTROL_VECTOR, ALLOCATE_CTLVEC, DEALLOCATE_CTLVEC,&
 & DOT_PRODUCT,  ASSIGNMENT(=)
USE SUPERGOM_CLASS, ONLY : CLASS_SUPERGOM
USE DBASE_MOD, ONLY : DBASE

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY !! INOUT needed for call to SIM4D
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PX 
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PGRAD 
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PLANC1 
REAL(KIND=JPRB)     ,INTENT(INOUT),OPTIONAL :: PZF 
REAL(KIND=JPRB)     ,INTENT(OUT)  ,OPTIONAL :: PRITZMAX 
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PREDUC 
REAL(KIND=JPRB)     ,INTENT(IN)    :: PKAPPA 
INTEGER(KIND=JPIM)  ,INTENT(INOUT) :: KMAXIT 
INTEGER(KIND=JPIM)  ,INTENT(INOUT) :: KMAXEVECS 
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KMINIT 
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PGOLUBU_INV 
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PGOLUBL_INV 
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PGOLUBU_LOG 
REAL(KIND=JPRB)     ,INTENT(INOUT) :: PGOLUBL_LOG 
LOGICAL             ,INTENT(IN)    :: LDEVECS 
LOGICAL             ,INTENT(IN)    :: LDSOLVE 
LOGICAL             ,INTENT(IN)    :: LD_LGOLUB 
LOGICAL             ,INTENT(IN)    :: LD_INFO_CONVERGENCE
!TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDCGLWK(kmaxit+1)
!REAL(KIND=JPRB), INTENT(OUT) :: pwork(kmaxit+1,4)
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDCGLWK(:)
REAL(KIND=JPRB)     ,INTENT(OUT)   :: PWORK(:,:)
TYPE(CLASS_VARBC)   ,INTENT(INOUT),OPTIONAL :: YDVARBC
TYPE(TOVSCV)        ,INTENT(IN)   ,OPTIONAL :: YDTCV5
TYPE(CLASS_SUPERGOM),INTENT(INOUT),OPTIONAL :: YDGOM
TYPE(TOVSCV)        ,INTENT(INOUT),OPTIONAL :: YDTCV
TYPE(CLASS_SUPERGOM),INTENT(INOUT),OPTIONAL :: YDGOM5
TYPE(TOVSCV_BGC)    ,INTENT(IN)   ,OPTIONAL :: YDTCV_BGC
CLASS(DBASE)        ,INTENT(INOUT),OPTIONAL :: YDODB
TYPE(JO_TABLE)      ,INTENT(INOUT),OPTIONAL :: YDJOT

REAL(KIND=JPRB) :: ZBETA(2:KMAXIT+1),ZDELTA(KMAXIT),ZV(KMAXIT+1,KMAXIT+1),&
 & ZBNDS(KMAXIT),ZRITZ(KMAXIT+1),ZWORK(KMAXIT+1,4),ZTHETA(KMAXIT),&
 & ZQG0(KMAXIT+1),ZDUMMY, ZSSTWRK(2*KMAXIT)  

REAL(KIND=JPRB) :: Z_DLA, ZTOL,Z_DLAV(KMAXIT+1)

TYPE(CONTROL_VECTOR) ::YL_ZX0,YL_ZX1,YL_ZGRAD0,YL_ZW,YL_ZLANC1

LOGICAL :: LL_INV_OK, LL_LOG_OK

INTEGER(KIND=JPIM) :: I, IDUM, INDIC, ING, INGOOD, IDPROB, ITER, ITHETA1, J, JM, IMAXEVECS,&
                    & JI, ISTART, JJ

REAL(KIND=JPRB) ::   ZBNDLM, ZETA, ZGNORM, ZNORM2L1, ZREQRD, ZTHETA1,  ZA,&
 & ZL_INV, ZU_INV, ZL_LOG, ZU_LOG, ZDFI, ZDFI_OLD, ZF0
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "opk.intfb.h"
#include "precond.intfb.h"
#include "predict_runtime.intfb.h"
#include "sim4d.intfb.h"
#include "wrevecs.intfb.h"
#include "write_ctlvec_grib.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CONGRAD',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

WRITE (NULOUT,*) '---- Lanczos Solver ----'

IDPROB = YD_PX%NSIZEG

!--- allocate distributed storage

CALL ALLOCATE_CTLVEC(YL_ZX0)
CALL ALLOCATE_CTLVEC(YL_ZGRAD0)
CALL ALLOCATE_CTLVEC(YL_ZW)
CALL ALLOCATE_CTLVEC(YL_ZLANC1)

IF (PRESENT(PZF)) THEN
  CALL ALLOCATE_CTLVEC(YL_ZX1)
ENDIF
!--- 'zeta' is an upper bound on the relative error of the gradient.

ZETA  = 1E-4_JPRB

ZREQRD = PREDUC

ZDFI = 0.0

!--- change of variable to account for scalar product and preconditioning

YD_PX%DATA = YD_PX%DATA * SCALP_STRUCT%YSCALPSQRT%DATA

IF (LMPCGL) CALL PRECOND(YD_PX,+2)

!--- (Note: the factor 0.5 below is because sim4d defines the cost
!---  function to be J = transpose(chi)*(chi) + 2*Jo, which makes
!---  J''b = 2I, whereas CONGRAD defines J to be half of this value,
!---- so that J''b = I.)

! account for 1/2 J
YD_PGRAD%DATA = YD_PGRAD%DATA * SCALP_STRUCT%YSCALPSQRT%DATA
YL_ZLANC1%DATA =  YD_PLANC1%DATA * SCALP_STRUCT%YSCALPSQRT%DATA
ZGNORM  = SQRT( DOT_PRODUCT (YL_ZLANC1,YL_ZLANC1))

IF ((.NOT. LECMWF) .AND. (NCONF == 601) .AND. (ZGNORM == 0.0_JPRB)) THEN
    WRITE (NULOUT,*) "INFO : zgnorm set to 1.0 to avoid opt. problem"
    ZGNORM = 1.0_JPRB
ENDIF

IF (LDSOLVE) THEN
  WRITE (NULOUT,'('' GREPMIN: Starting point : Estimated gradient norm='',1X,E22.16,1X,Z17)')&
   & ZGNORM, ZGNORM  

IF (PRESENT(PZF)) THEN
  WRITE (NULOUT,'('' GREPMIN: Starting point : Estimated quadratic cost ='',1X,E22.16,        1X,Z17)')&
   & PZF, PZF
  ZF0=PZF
ENDIF

ENDIF

IF (LVARBC) THEN
  IF(.NOT.PRESENT(YDVARBC)) CALL ABOR1('CONGRAD - YDVARBC NEEDED')
  CALL YDVARBC%GRADSTATS(YD_PGRAD%PARAMS,LDINITIAL=.TRUE.)
ENDIF
IF (LMPCGL) CALL PRECOND(YD_PGRAD,-2)
IF (LMPCGL) CALL PRECOND(YL_ZLANC1,-2)

YDCGLWK(1)%DATA = -YL_ZLANC1%DATA 
ZNORM2L1 = DOT_PRODUCT(YDCGLWK(1),YDCGLWK(1))
YDCGLWK(1)%DATA = YDCGLWK(1)%DATA / SQRT(ZNORM2L1)

WRITE (NULOUT,'('' GREPMIN: Starting point : scalar product znorm2l1='',1X,E22.16)')&
   & ZNORM2L1

!--- save initial control vector and gradient

YL_ZGRAD0 = YD_PGRAD
YL_ZX0    = YD_PX

ZQG0(1) = DOT_PRODUCT (YDCGLWK(1),YL_ZLANC1)

!--- Start timer

IF(NCONF == 131) CALL PREDICT_RUNTIME (0,KMAXIT,PREDUC,ZREQRD)

!--- Lanczos iteration starts here

IMAXEVECS = 0
INGOOD = 0
ITER   = 1
LANCZOS_LOOP : DO

!--- evaluate the Hessian applied to the latest Lanczos vector

  CALL GSTATS(1233,0)
! YL_ZW%data = YL_ZX0%data + YDCGLWK(iter)%data
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JJ)
  DO JJ=1,YL_ZW%NSIZEL
    YL_ZW%DATA(JJ) = YL_ZX0%DATA(JJ) + YDCGLWK(ITER)%DATA(JJ)
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1233,1)

  IF (LMPCGL) CALL PRECOND(YL_ZW,-2)

  IF (NCONF == 131) THEN
    CALL GSTATS(1233,0)
!   YL_ZW%data = YL_ZW%data * SCALP_STRUCT%YRSCALPSQRT%data
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JJ)
    DO JJ=1,YL_ZW%NSIZEL
      YL_ZW%DATA(JJ) = YL_ZW%DATA(JJ) * SCALP_STRUCT%YRSCALPSQRT%DATA(JJ)
    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(1233,1)
    IDUM = -999
    INDIC = 4
    CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,INDIC,IDUM,YL_ZW,ZDUMMY,YD_PGRAD,ITER,YDJOT,YDVARBC,YDTCV5,YDGOM,YDTCV,YDTCV_BGC,YDGOM5,YDODB)
    CALL GSTATS(1233,0)
!   YD_PGRAD%data = 0.5_JPRB * YD_PGRAD%data * SCALP_STRUCT%YSCALPSQRT%data
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JJ)
    DO JJ=1,YD_PGRAD%NSIZEL
      YD_PGRAD%DATA(JJ) = YD_PGRAD%DATA(JJ) * SCALP_STRUCT%YSCALPSQRT%DATA(JJ)
    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(1233,1)
  ELSE
    CALL OPK(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YL_ZW,YD_PGRAD)
  ENDIF

  IF (LMPCGL) CALL PRECOND(YD_PGRAD,-2)

  CALL GSTATS(1233,0)
! YD_PGRAD%data = YD_PGRAD%data - YL_ZGRAD0%data
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JJ)
  DO JJ=1,YD_PGRAD%NSIZEL
    YD_PGRAD%DATA(JJ) = YD_PGRAD%DATA(JJ) - YL_ZGRAD0%DATA(JJ)
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1233,1)

!--- calculate zdelta

  ZDELTA(ITER) = DOT_PRODUCT (YDCGLWK(ITER),YD_PGRAD)

  IF (ZDELTA(ITER) <= 0.0_JPRB) THEN
    WRITE(NULOUT,*)'congrad stopping: J" not positive definite',ZDELTA(ITER)
    ITER = ITER-1
    EXIT LANCZOS_LOOP
  ENDIF

!--- Calculate the new Lanczos vector (This is the Lanczos recurrence)

  CALL GSTATS(1233,0)
! YD_PGRAD%data = YD_PGRAD%data - zdelta(iter) * YDCGLWK(iter)%data
! if (iter > 1) YD_PGRAD%data = YD_PGRAD%data -zbeta(iter) * YDCGLWK(iter-1)%data
  IF(ITER <= 1 ) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JJ)
    DO JJ=1,YD_PGRAD%NSIZEL
      YD_PGRAD%DATA(JJ) = YD_PGRAD%DATA(JJ) - ZDELTA(ITER) * YDCGLWK(ITER)%DATA(JJ)
    ENDDO
!$OMP END PARALLEL DO
  ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JJ)
    DO JJ=1,YD_PGRAD%NSIZEL
      YD_PGRAD%DATA(JJ) = (YD_PGRAD%DATA(JJ) - ZDELTA(ITER) * YDCGLWK(ITER)%DATA(JJ))&
                         & - ZBETA(ITER)  * YDCGLWK(ITER-1)%DATA(JJ)
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
  CALL GSTATS(1233,1)


!--- orthonormalize gradient against previous gradients
  Z_DLAV(1:ITER)= DOT_PRODUCT(YDCGLWK(1:ITER),YD_PGRAD)
  DO JM=ITER,1,-1
!    Z_DLA = DOT_PRODUCT(YD_PGRAD,YDCGLWK(jm))
    Z_DLA=Z_DLAV(JM)

    CALL GSTATS(1233,0)
!   YD_PGRAD%data = YD_PGRAD%data - Z_DLA*YDCGLWK(jm)%data
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JJ)
    DO JJ=1,YD_PGRAD%NSIZEL
      YD_PGRAD%DATA(JJ) = YD_PGRAD%DATA(JJ) - Z_DLA*YDCGLWK(JM)%DATA(JJ)
    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(1233,1)
  ENDDO

  IF (LVARBC) CALL YDVARBC%GRADSTATS(YD_PGRAD%PARAMS,LDINITIAL=.FALSE.)

  ZBETA(ITER+1) = SQRT(DOT_PRODUCT(YD_PGRAD,YD_PGRAD))

  CALL GSTATS(1233,0)
! YDCGLWK(iter+1)%data = YD_PGRAD%data / zbeta(iter+1)
! zbetad=1.0_JPRB/zbeta(iter+1)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JJ)
  DO JJ=1,YD_PGRAD%NSIZEL
!   YDCGLWK(iter+1)%data(jj) = YD_PGRAD%data(jj) * zbetad
    YDCGLWK(ITER+1)%DATA(JJ) = YD_PGRAD%DATA(JJ) / ZBETA(ITER+1)
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1233,1)

  ZQG0(ITER+1) = DOT_PRODUCT (YDCGLWK(ITER+1),YL_ZLANC1)

!--- calculate the reduction in the gradient norm and cost

  IF (LDSOLVE) THEN
    ZWORK(1:ITER,1) =  ZDELTA(1:ITER)
    ZWORK(2:ITER,2) =  ZBETA (2:ITER)
    ZWORK(1:ITER,3) =  ZQG0  (1:ITER)

    CALL PTSV

    IF (MOD(ITER,2)==0) THEN
      ISTART=1
    ELSE
      ISTART=2
    ENDIF

    IF (L_CHECK_GRADIENT .OR. .NOT.LD_INFO_CONVERGENCE) THEN
      YD_PX = YL_ZX0
      CALL GSTATS(1233,0)
!     YL_ZW%data = -YL_ZLANC1%data + (zbeta(iter+1)*zwork(iter,3))*YDCGLWK(iter+1)%data
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JJ)
      DO JJ=1,YL_ZW%NSIZEL
        YL_ZW%DATA(JJ) = -YL_ZLANC1%DATA(JJ) + (ZBETA(ITER+1)*ZWORK(ITER,3))*YDCGLWK(ITER+1)%DATA(JJ)
      ENDDO
!$OMP END PARALLEL DO
      CALL GSTATS(1233,1)


      CALL GSTATS(1231,0)
!$OMP PARALLEL PRIVATE(J,JI)

    IF (ISTART==2) THEN
!$OMP DO SCHEDULE(STATIC)
      DO JI=1,YL_ZW%NSIZEL
        YL_ZW%DATA(JI) = YL_ZW%DATA(JI) + YDCGLWK(1)%DATA(JI)*ZQG0(1)
        YD_PX%DATA(JI) = YD_PX%DATA(JI) + YDCGLWK(1)%DATA(JI)*ZWORK(1,3)
      ENDDO
!$OMP END DO NOWAIT
!     Warning: NOWAIT is correct here for STATIC scheduling only.
      ENDIF
      DO J=ISTART,ITER-1,2
!$OMP DO SCHEDULE(STATIC)
        DO JI=1,YL_ZW%NSIZEL
          YD_PX%DATA(JI) = YD_PX%DATA(JI) + YDCGLWK(J  )%DATA(JI) * ZWORK(J  ,3)&
                                        & + YDCGLWK(J+1)%DATA(JI) * ZWORK(J+1,3)
          YL_ZW%DATA(JI) = YL_ZW%DATA(JI) + YDCGLWK(J  )%DATA(JI)*ZQG0(J  )&
                                        & + YDCGLWK(J+1)%DATA(JI)*ZQG0(J+1)
        ENDDO
!$OMP END DO NOWAIT
!     Warning: NOWAIT is correct here for STATIC scheduling only.
      ENDDO
!$OMP END PARALLEL
      CALL GSTATS(1231,1)

      IF (LMPCGL) THEN
        IF (L_CHECK_GRADIENT) THEN
          CALL PRECOND(YD_PX,-2)
        ENDIF
        CALL PRECOND(YL_ZW,+2)
      ENDIF

      PREDUC = SQRT(DOT_PRODUCT(YL_ZW,YL_ZW))
      WRITE (NULOUT,&
     & '('' GREPMIN: Iteration '',I4,'' : Estimated gradient norm='',1X,E22.16,1X,Z17)')&
     & ITER, PREDUC, PREDUC  

      IF (L_CHECK_GRADIENT) THEN
        CALL GSTATS(1233,0)
!       YD_PX%data = YD_PX%data * SCALP_STRUCT%YRSCALPSQRT%data
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JJ)
        DO JJ=1,YD_PX%NSIZEL
          YD_PX%DATA(JJ) = YD_PX%DATA(JJ) * SCALP_STRUCT%YRSCALPSQRT%DATA(JJ)
        ENDDO
!$OMP END PARALLEL DO
        CALL GSTATS(1233,1)
        IDUM = -999
        INDIC = 4
        CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,INDIC,IDUM,YD_PX,ZDUMMY,YD_PGRAD,ITER,YDJOT,YDVARBC,YDTCV5,YDGOM,YDTCV,YDTCV_BGC,YDGOM5,YDODB)
        CALL GSTATS(1233,0)
!       YD_PGRAD%data = YL_ZW%data - 0.5_JPRB * YD_PGRAD%data * SCALP_STRUCT%YSCALPSQRT%data
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JJ)
        DO JJ=1,YD_PGRAD%NSIZEL
          YD_PGRAD%DATA(JJ) = YL_ZW%DATA(JJ) - 0.5_JPRB * YD_PGRAD%DATA(JJ) * SCALP_STRUCT%YSCALPSQRT%DATA(JJ)
        ENDDO
!$OMP END PARALLEL DO
        CALL GSTATS(1233,1)

        ZTOL=SQRT(DOT_PRODUCT(YD_PGRAD,YD_PGRAD))/PREDUC
        WRITE (NULOUT,*) 'Relative accuracy of gradient is : ',ZTOL

        IF (ZTOL>RTOL_CHECK_GRADIENT) THEN
          CALL WRITE_CTLVEC_GRIB(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,'gradient_error',YD_PGRAD)
          CALL ABOR1 ('Gradient Error Exceeds Tolerance')
        ENDIF
      ENDIF

      PREDUC = PREDUC/ZGNORM
      WRITE (NULOUT,*) 'Estimated reduction in norm of gradient is: ',PREDUC
    ENDIF

!--- Information-based convergence criterion. Here, we should really measure the
!--- change in length of the solution vector in the un-preconditioned metric.
!--- But,that would require an extra expensive call to the preconditioner.

    IF (LD_INFO_CONVERGENCE) THEN
      CALL GSTATS(1233,0)
!     YD_PX%data = 0.0
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JI)
      DO JI=1,YD_PX%NSIZEL
        YD_PX%DATA(JI) = 0.0
      ENDDO
!$OMP END PARALLEL  DO
      CALL GSTATS(1233,1)
      CALL GSTATS(1231,0)
!$OMP PARALLEL PRIVATE(J,JI)
      IF (ISTART==2) THEN
!$OMP DO SCHEDULE(STATIC)
        DO JI=1,YD_PX%NSIZEL
          YD_PX%DATA(JI)  = YD_PX%DATA(JI) + YDCGLWK(1)%DATA(JI)*ZWORK(1,3)
        ENDDO
!$OMP END DO NOWAIT
!     Warning: NOWAIT is correct here for STATIC scheduling only.
      ENDIF
      DO J=ISTART,ITER-1,2
!$OMP DO SCHEDULE(STATIC)
        DO JI=1,YD_PX%NSIZEL
          YD_PX%DATA(JI)    = YD_PX%DATA(JI) + YDCGLWK(J  )%DATA(JI) * ZWORK(J  ,3)&
                                           & + YDCGLWK(J+1)%DATA(JI) * ZWORK(J+1,3)
        ENDDO
!$OMP END DO NOWAIT
!     Warning: NOWAIT is correct here for STATIC scheduling only.
      ENDDO
!$OMP END PARALLEL
      CALL GSTATS(1231,1)

      ZDFI_OLD = ZDFI
      ZDFI = 0.5*DOT_PRODUCT(YD_PX,YD_PX)
      PREDUC = (ZDFI - ZDFI_OLD)/ZDFI

      WRITE (NULOUT,&
     & '('' GREPMIN: Iter '',I4,'' Control vector norm**2='',1X,E22.16,1X,Z17)')&
     & ITER, ZDFI, ZDFI

      WRITE (NULOUT,&
     & '('' GREPMIN: Iter '',I4,'' Relative info increase='',1X,E22.16)')&
     & ITER, PREDUC
    ENDIF
  ELSE
    PREDUC = 1.0_JPRB
  ENDIF

IF (PRESENT(PZF)) THEN
  YL_ZX1%DATA = YD_PX%DATA - YL_ZX0%DATA
  PZF         = ZF0 + 0.5_JPRB*DOT_PRODUCT(YL_ZX1,YL_ZGRAD0)
  WRITE (NULOUT,&
     & '('' GREPMIN: Iteration '',I4,'' : Estimated quadratic cost='',1X,        E22.16        ,1X,Z17)')&
     & ITER, PZF, PZF
ENDIF

!--- determine eigenvalues and eigenvectors of the tri-diagonal problem

  CALL GSTATS(1233,0)
  ZWORK(1:ITER  ,4) = ZDELTA(1:ITER)
  ZWORK(1:ITER-1,1) = ZBETA (2:ITER)

  IF (ITER /= 1) THEN
    CALL STEQR
  ELSE
    ZV(1,1) = 1.0_JPRB
  ENDIF

  ZRITZ(1:ITER) = ZWORK(1:ITER,4)

  WRITE (NULOUT,*) 'congrad: ritz values are: ',ZRITZ(1:ITER)
  IF (PRESENT(PRITZMAX)) PRITZMAX=ZRITZ(ITER)
!--- estimate error bounds

  ZBNDLM = ZETA*ZRITZ(ITER)

  ZBNDS(1:ITER) = ABS(ZBETA(ITER+1)*ZV(ITER,1:ITER))
  CALL GSTATS(1233,1)
  WRITE (NULOUT,*) 'congrad: error bounds are: ',ZBNDS(1:ITER)

!--- Check for exploding or negative Ritz values

  IF (ANY(ZRITZ(1:ITER) < 0.0_JPRB)) THEN
    WRITE (NULOUT,*) 'congrad stopping: negative ritz value'
    ITER = ITER-1
    ZWORK(1:ITER  ,4) = ZDELTA(1:ITER)
    ZWORK(1:ITER-1,1) = ZBETA(2:ITER)

    IF (ITER > 1) THEN
      CALL STEQR
    ELSE
      ZV(1,1) = 1.0_JPRB
    ENDIF

    ZRITZ(1:ITER) = ZWORK(1:ITER,4)

    ZBNDS(1:ITER) = ABS(ZBETA(ITER+1)*ZV(ITER,1:ITER))
    EXIT LANCZOS_LOOP
  ENDIF

  IF (INGOOD > 0) THEN
    IF (ZRITZ(ITHETA1) > 1.01_JPRB*ZTHETA1) THEN
      WRITE (NULOUT,*) 'congrad stopping: ritz values exploding'
      WRITE (NULOUT,*) 'leading ritz value=',ZRITZ(ITHETA1)
      WRITE (NULOUT,*) 'leading converged eigenvalue=',ZTHETA1
    ENDIF
  ENDIF

!--- Count the converged eigenvectors

  ING = 0
  DO JM=1,ITER
    IF (ZBNDS(JM) <= ZBNDLM) THEN
      ING = ING+1
      WRITE (NULOUT,*) 'congrad: converged eigenvalue ',ZRITZ(JM)
    ENDIF
  ENDDO

!--- Deal with newly converged eigenvector and recompute eigenvectors

  INGOOD = ING

!--- save leading converged eigenvalue for explosion test

  IF (INGOOD > 0) THEN
    DO JM=ITER,1,-1
      IF (ZBNDS(JM) <= ZBNDLM) THEN
        ZTHETA1 = ZRITZ(JM)
        ITHETA1 = JM
        EXIT
      ENDIF
    ENDDO
  ENDIF

  WRITE (NULOUT,*) 'congrad: End of iteration: ',ITER
  WRITE (NULOUT,'(/)')

  IF (ITER >= KMAXIT .OR. (PREDUC <= ZREQRD .AND. ITER >= KMINIT))&
    & EXIT LANCZOS_LOOP

!--- count how many eigenpairs have converged to PKAPPA precision and have eigenvalue > xmin_ritz (which is 1 by default)
!--- (For the analysis, all eigenvalues should be >1. For the singular vector calculation,
!--- we are not interested in decaying modes.)
!--- However, when SVs are computed with projection operators, 1 may not 
!    be an appropriate choice for xmin_ritz

  IMAXEVECS = COUNT(ZBNDS(1:ITER)/ZRITZ(1:ITER) <= PKAPPA .AND. ZRITZ(1:ITER) > XMIN_RITZ)

  IF (IMAXEVECS >= KMAXEVECS) THEN
    WRITE (NULOUT,*) IMAXEVECS,' eigenpairs converged to precision ',PKAPPA
    WRITE (NULOUT,'(/)')
    EXIT LANCZOS_LOOP
  ENDIF

!--- Estimate when the minimization will end

  IF(NCONF == 131) CALL PREDICT_RUNTIME (ITER,KMAXIT,PREDUC,ZREQRD)

!--- Increment the iteration counter

  ITER = ITER+1
  IF (INGOOD > 0) ITHETA1 = ITHETA1+1

ENDDO LANCZOS_LOOP

!--- end of Lanczos iteration

WRITE (NULOUT,*)'Summary of Lanczos iteration:'
WRITE (NULOUT,*) '   Number of iterations performed: ',ITER
IF (LDSOLVE) THEN
  WRITE (NULOUT,*) '   Maximum allowed number of iterations: ',KMAXIT
  WRITE (NULOUT,*) '   Minimum allowed number of iterations: ',KMINIT
  IF (LD_INFO_CONVERGENCE) THEN
    WRITE (NULOUT,*) '   Required relative dfi change per iteration: ',ZREQRD
    WRITE (NULOUT,*) '   Achieved relative dfi change per iteration: ',PREDUC
  ELSE
    WRITE (NULOUT,*) '   Required reduction in norm of gradient: ',ZREQRD
    WRITE (NULOUT,*) '   Achieved reduction in norm of gradient: ',PREDUC
  ENDIF
  IF (PREDUC > ZREQRD) THEN
    WRITE (NULOUT,*)&
     & '   *** Failed to meet convergence criterion ***'  
  ENDIF
  WRITE (NULOUT,*) '   Number of sufficiently-converged eigenpairs: ',IMAXEVECS
ENDIF

!--- Calculate sufficiently converged eigenvectors of the
!--- preconditioned Hessian

IF (LDEVECS) THEN
  ZBNDLM = PKAPPA
  ZBNDS(1:ITER) = ZBNDS(1:ITER)/ZRITZ(1:ITER)

  CALL WREVECS(ITER,KMAXIT,ZRITZ,ZBNDS,ZBNDLM,XMIN_RITZ,&
   & ZV,YDCGLWK,INGOOD,ZTHETA)  

  IF (INGOOD == 0) THEN
    WRITE (NULOUT,*) 'Warning: congrad found no eigenpairs'
  ENDIF

  WRITE (NULOUT,*)&
   & 'number of eigenpairs converged to requested accuracy=',INGOOD  

  KMAXEVECS = INGOOD
ENDIF

!--- Calculate bounds on (planc1)' (J'')^-1 planc1 and (planc1)' log[(J'')^-1] planc1

IF (LD_LGOLUB) THEN
  PGOLUBU_INV=0.0_JPRB
  PGOLUBU_LOG=0.0_JPRB
  DO JM=1,ITER
    PGOLUBU_INV = PGOLUBU_INV + ZV(1,JM)*ZV(1,JM) / ZRITZ(JM)
    PGOLUBU_LOG = PGOLUBU_LOG + ZV(1,JM)*ZV(1,JM)*LOG(ZRITZ(JM))
  ENDDO

!--- For the Gauss-Radau rule, za is a non-zero lower bound on the eigenvalues
!--- For the analysis Hessian, za=1. For the model, we have to guess.

  IF (NCONF==131) THEN
    ZA = 1.0_JPRB
  ELSE
    ZA = 1.0E-8_JPRB
  ENDIF

  ZWORK(1:ITER,1)   =  ZDELTA(1:ITER) -ZA
  ZWORK(2:ITER,2)   =  ZBETA (2:ITER)
  ZWORK(1:ITER-1,3) =  0.0_JPRB
  ZWORK(ITER,3)     =  ZBETA(ITER+1)*ZBETA(ITER+1)

  CALL PTSV

  ZWORK(1:ITER,4) = ZDELTA(1:ITER)
  ZWORK(ITER+1,4) = ZA + ZWORK(ITER,3)
  ZWORK(1:ITER,1) = ZBETA(2:ITER+1)

  ITER=ITER+1
  CALL STEQR
  ITER=ITER-1

  PGOLUBL_INV=0.0_JPRB
  PGOLUBL_LOG=0.0_JPRB
  DO JM=1,ITER+1
    PGOLUBL_INV = PGOLUBL_INV + ZV(1,JM)*ZV(1,JM) / ZWORK(JM,4)
    PGOLUBL_LOG = PGOLUBL_LOG + ZV(1,JM)*ZV(1,JM)*LOG(ZWORK(JM,4))
  ENDDO

!--- Calculate what the bounds were at the first iteration

  ZWORK(1,4) = ZDELTA(1)
  ZWORK(2,4) = ZA + ZBETA(2)*ZBETA(2)/(ZDELTA(1) -ZA)
  ZWORK(1,1) = ZBETA(2)

  I=ITER
  ITER=2
  CALL STEQR
  ITER=I

  ZL_INV = ZV(1,1)*ZV(1,1)/ZWORK(1,4) + ZV(1,2)*ZV(1,2)/ZWORK(2,4)
  ZL_LOG = ZV(1,1)*ZV(1,1)*LOG(ZWORK(1,4)) + ZV(1,2)*ZV(1,2)*LOG(ZWORK(2,4))

  ZU_INV = 1.0/ZDELTA(1)
  ZU_LOG = LOG(ZDELTA(1))

!--- check that the bounds have converged towards each other.
!--- Failure to converge may indicate that za is too large. za must be
!--- less than the smallest eigenvalue.

  LL_INV_OK = (ZL_INV      < PGOLUBL_INV .AND.&
   & PGOLUBL_INV < PGOLUBU_INV .AND.&
   & PGOLUBU_INV < ZU_INV              ) .OR. (&
   & ZL_INV      > PGOLUBL_INV .AND.&
   & PGOLUBL_INV > PGOLUBU_INV .AND.&
   & PGOLUBU_INV > ZU_INV              )  

  LL_LOG_OK = (ZL_LOG      < PGOLUBL_LOG .AND.&
   & PGOLUBL_LOG < PGOLUBU_LOG .AND.&
   & PGOLUBU_LOG < ZU_LOG              ) .OR. (&
   & ZL_LOG      > PGOLUBL_LOG .AND.&
   & PGOLUBL_LOG > PGOLUBU_LOG .AND.&
   & PGOLUBU_LOG > ZU_LOG              )  

  IF (.NOT.(LL_INV_OK .AND. LL_LOG_OK)) THEN
    WRITE (NULOUT,*) 'Bounds on traces have not converged towards each other'
    WRITE (NULOUT,*) 'Bounds on trace of inverse:'
    WRITE (NULOUT,*) '  first lower bound = ',ZL_INV
    WRITE (NULOUT,*) '  final lower bound = ',PGOLUBL_INV
    WRITE (NULOUT,*) '  final upper bound = ',PGOLUBU_INV
    WRITE (NULOUT,*) '  first upper bound = ',ZU_INV
    WRITE (NULOUT,*) 'Bounds on trace of log:'
    WRITE (NULOUT,*) '  first lower bound = ',ZL_LOG
    WRITE (NULOUT,*) '  final lower bound = ',PGOLUBL_LOG
    WRITE (NULOUT,*) '  final upper bound = ',PGOLUBU_LOG
    WRITE (NULOUT,*) '  first upper bound = ',ZU_LOG
    CALL ABOR1 ('Bounds on traces have not converged towards each other')
  ENDIF

!--- convert bounds to degrees of freedom for signal and entropy

  PGOLUBU_INV = ZNORM2L1 * (1.0_JPRB - PGOLUBU_INV)
  PGOLUBL_INV = ZNORM2L1*(1.0_JPRB - PGOLUBL_INV)
  PGOLUBU_LOG = 0.5_JPRB * ZNORM2L1 * PGOLUBU_LOG / LOG(2.0_JPRB)
  PGOLUBL_LOG = 0.5_JPRB * ZNORM2L1 * PGOLUBL_LOG / LOG(2.0_JPRB)
ENDIF

!--- Calculate the solution vector and gradient

IF (LDSOLVE) THEN
  ZWORK(1:ITER,1) =  ZDELTA(1:ITER)
  ZWORK(2:ITER,2) =  ZBETA (2:ITER)
  ZWORK(1:ITER,3) =  ZQG0  (1:ITER)

  CALL PTSV

  YD_PX = YL_ZX0
  PWORK=ZWORK

CALL GSTATS(1233,0)
! YD_PGRAD%data = -YL_ZLANC1%data + zbeta(iter+1)*YDCGLWK(iter+1)%data*zwork(iter,3)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JJ)
  DO JJ=1,YD_PGRAD%NSIZEL
    YD_PGRAD%DATA(JJ) = -YL_ZLANC1%DATA(JJ) + ZBETA(ITER+1)*YDCGLWK(ITER+1)%DATA(JJ)*ZWORK(ITER,3)
  ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1233,1)
  
  IF (MOD(ITER,2)==0) THEN
    ISTART=1
  ELSE
    ISTART=2
  ENDIF
CALL GSTATS(1231,0)

!$OMP PARALLEL PRIVATE(J,JI)

  IF (ISTART==2) THEN
!$OMP DO SCHEDULE(STATIC)
    DO JI=1,YD_PX%NSIZEL
      YD_PX%DATA(JI)    = YD_PX%DATA(JI) + YDCGLWK(1)%DATA(JI) * ZWORK(1,3)
      YD_PGRAD%DATA(JI) = YD_PGRAD%DATA(JI) + YDCGLWK(1)%DATA(JI)*ZQG0(1)
    ENDDO
!$OMP END DO NOWAIT
!     Warning: NOWAIT is correct here for STATIC scheduling only.
  ENDIF

  DO J=ISTART,ITER-1,2
!$OMP DO SCHEDULE(STATIC)
    DO JI=1,YD_PX%NSIZEL
      YD_PX%DATA(JI)    = YD_PX%DATA(JI) + YDCGLWK(J  )%DATA(JI) * ZWORK(J  ,3)&
                                       & + YDCGLWK(J+1)%DATA(JI) * ZWORK(J+1,3)
      YD_PGRAD%DATA(JI) = YD_PGRAD%DATA(JI) + YDCGLWK(J  )%DATA(JI)*ZQG0(J  )&
                                          & + YDCGLWK(J+1)%DATA(JI)*ZQG0(J+1)
    ENDDO
!$OMP END DO NOWAIT
!     Warning: NOWAIT is correct here for STATIC scheduling only.
  ENDDO

!$OMP END PARALLEL

CALL GSTATS(1231,1)
ELSE
  YD_PGRAD = YL_ZGRAD0
  YD_PX    = YL_ZX0
  PWORK=0.0_JPRB
ENDIF

!--- transform control variable and gradient back to space with scalar
!--- product SCAAS

IF (LMPCGL) THEN
  CALL PRECOND(YD_PX,-2)
  CALL PRECOND(YD_PGRAD,+2)
ENDIF

CALL GSTATS(1233,0)
! YD_PGRAD%data = 2.0_JPRB*YD_PGRAD%data*SCALP_STRUCT%YRSCALPSQRT%data
! YD_PX%data    =       YD_PX   %data*SCALP_STRUCT%YRSCALPSQRT%data
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JJ)
  DO JJ=1,YD_PGRAD%NSIZEL
    YD_PGRAD%DATA(JJ) = YD_PGRAD%DATA(JJ)*SCALP_STRUCT%YRSCALPSQRT%DATA(JJ)
    YD_PX%DATA(JJ)    = YD_PX%DATA(JJ)*SCALP_STRUCT%YRSCALPSQRT%DATA(JJ)
  ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1233,1)

!--- close files, etc.

CALL DEALLOCATE_CTLVEC(YL_ZX0)
IF (PRESENT(PZF)) THEN
  CALL DEALLOCATE_CTLVEC(YL_ZX1)
ENDIF
CALL DEALLOCATE_CTLVEC(YL_ZGRAD0)
CALL DEALLOCATE_CTLVEC(YL_ZW)
CALL DEALLOCATE_CTLVEC(YL_ZLANC1)

!--- return the number of iterations actually performed

KMAXIT=ITER

IF (LHOOK) CALL DR_HOOK('CONGRAD',1,ZHOOK_HANDLE)

CONTAINS
SUBROUTINE STEQR

  !-----------------------------------------------------------------------
  !   STEQR - Simplified interface to LAPACK routines SSTEQR/DSTEQR
  !-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: INFO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CONGRAD:STEQR',0,ZHOOK_HANDLE)
IF (JPRB == N_DEFAULT_REAL_KIND) THEN
  CALL SSTEQR ('I',ITER,ZWORK(1,4),ZWORK,ZV,KMAXIT+1,ZSSTWRK,INFO)
ELSEIF (JPRB == N_DOUBLE_KIND) THEN
  CALL DSTEQR ('I',ITER,ZWORK(1,4),ZWORK,ZV,KMAXIT+1,ZSSTWRK,INFO)
ELSE
  CALL ABOR1 ('REAL(KIND=JPRB) is neither default real nor double precision')
ENDIF

IF (INFO /= 0) THEN
  WRITE (NULOUT,*) 'Error in congrad: SSTEQR/DSTEQR returned info=',INFO
  CALL ABOR1 ('CONGRAD: SSTEQR/DSTEQR returned non-zero info')
ENDIF

IF (LHOOK) CALL DR_HOOK('CONGRAD:STEQR',1,ZHOOK_HANDLE)
END SUBROUTINE STEQR

SUBROUTINE PTSV

  !-----------------------------------------------------------------------
  !   PTSV - Simplified interface to LAPACK routines SPTSV/DPTSV
  !-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: INFO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('CONGRAD:PTSV',0,ZHOOK_HANDLE)
IF (JPRB == N_DEFAULT_REAL_KIND) THEN
  CALL SPTSV (ITER,1,ZWORK(1,1),ZWORK(2,2),ZWORK(1,3),KMAXIT+1,INFO)
ELSEIF (JPRB == N_DOUBLE_KIND) THEN
  CALL DPTSV (ITER,1,ZWORK(1,1),ZWORK(2,2),ZWORK(1,3),KMAXIT+1,INFO)
ELSE
  CALL ABOR1 ('REAL(KIND=JPRB) is neither default real nor double precision')
ENDIF

IF (INFO /= 0) THEN
  WRITE (NULOUT,*) 'Error in congrad: SPTSV/DPTSV returned ',INFO
  CALL ABOR1 ('CONGRAD: SPTSV/DPTSV returned non-zero info')
ENDIF

IF (LHOOK) CALL DR_HOOK('CONGRAD:PTSV',1,ZHOOK_HANDLE)
END SUBROUTINE PTSV
END SUBROUTINE CONGRAD
