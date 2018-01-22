SUBROUTINE BALANCED_REDUCTION(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,PKAPPA,KMAXIT,KMAXEVECS)

!-----------------------------------------------------------------------
!   Balanced_Reduction - Modified Lanczos algorithm to calculate
!                        balancing vectors for balance model reduction.

!   Purpose. Calculate balancing vectors for balance model reduction.
!   -------- 

!      Explicit arguments: 

!      Inputs: pkappa       -- required precision for eigenvectors.
!              kmaxit       -- iteration stops if number of iterations
!                              exceeds this value.
!              kmaxevecs    -- iteration stops when this number of eigenpairs
!                              have converged
!      Outputs: kmaxit      -- the number of iterations actually performed
!               kmaxevecs   -- the number of eigenpairs actually converged

!      Implicit input:  SCALP_STRUCT from YOMCVA

!      Implicit output: Balancing vectors are written to svifs and svevo.

!   Externals.   OPK
!   ----------   SSTEQR/DSTEQR (LAPACK eigen-decomposition routine)
!                SPTSV/DPTSV   (LAPACK symmetric tri-diagonal solver)
!                ABOR1

!   Reference.
!   ----------
!       None yet!

!   Author.
!   -------
!       Mike Fisher  *ECMWF*

!   Modifications.
!   --------------
!       Original      2003/03/25  (Based on CONGRAD)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!        M.Hamrud      01-May-2006 Generalized IO scheme
!        M.Fisher      15-Feb-2013 YSCALPSQRT, YRSCALPSQRT are now in SCALP_STRUCT
!        A. Geer      27-Jul-2015  VarBC is now an object passed by argument, for OOPS
!        O. Marsden   August 2016  Remove use of SPA3

!-----------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE JO_TABLE_MOD , ONLY : JO_TABLE
USE YOMCT0   , ONLY : LECMWF, LOPDIS
USE YOMCVA   , ONLY : SCALP_STRUCT
USE YOMLUN   , ONLY : NULOUT
USE YOMLCZ   , ONLY : L_SOS, L_EOFS, NRITZREAD, NRITZNUMB, NRITZGBH1, NRITZGBH2
USE YOMCT1   , ONLY : N1POS, N1HIS, N1GDI, N1SDI
USE YOMVAR   , ONLY : NSIM4D
USE YOMMSC   , ONLY : N_DEFAULT_REAL_KIND, N_DOUBLE_KIND
USE IOSTREAM_MIX , ONLY : SETUP_IOSTREAM, TYPE_IOSTREAM, CLOSE_IOSTREAM
USE GFL_SUBS_MOD , ONLY : DEACT_CLOUD_GFL

USE CONTROL_VECTORS_MOD

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to CNT3
TYPE(FIELDS)      ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)       ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)       ,INTENT(INOUT) :: YDMODEL
TYPE(JO_TABLE)    ,INTENT(INOUT) :: YDJOT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KMAXIT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMAXEVECS 

REAL(KIND=JPRB) :: Z_DLA

TYPE(CONTROL_VECTOR) :: YL_ZV(KMAXIT+1),YL_ZZ(KMAXIT+1),YL_ZW
TYPE(CONTROL_VECTOR), ALLOCATABLE :: YL_ZY(:), YL_ZX(:)
TYPE(TYPE_IOSTREAM)  :: YL_IOSTR_SVEVO, YL_IOSTR_SVIFS

REAL(KIND=JPRB) :: Z_BETA(KMAXIT+1), Z_ALPHA(KMAXIT), ZBNDS(KMAXIT),&
 & ZRITZ(KMAXIT), ZWORK(KMAXIT,4), ZTHETA(KMAXIT), ZSSTWRK(2*KMAXIT),&
 & Z_EV_MATRIX(KMAXIT,KMAXIT)  

INTEGER(KIND=JPIM) :: ITER, J, JM, IMAXEVECS, ING, ITHETA1, INGOOD, IJ, JK, IOMASTER,&
 & INFO  


REAL(KIND=JPRB) :: ZETA, ZBNDLM, ZTHETA1
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cnt3.intfb.h"
#include "opk.intfb.h"
#include "spnorm.intfb.h"
#include "su2yom.intfb.h"
#include "suallt.intfb.h"
#include "supert.intfb.h"
#include "wrtllcz.intfb.h"

IF (LHOOK) CALL DR_HOOK('BALANCED_REDUCTION',0,ZHOOK_HANDLE)
WRITE (NULOUT,*) '---- Balanced Reduction Solver ----'

!--- Initialize YOMCT2

CALL SU2YOM(YDMODEL%YRML_GCONF%YRRIP)

!     1.2  Allocate extra space for trajectory

IF (LECMWF) THEN
  CALL SUALLT(YDGEOMETRY,YDMTRAJ,YDFIELDS%YRGMV,YDFIELDS%YRSURF,YDMODEL)
ENDIF

!     1.4 Trajectory computation (if LECMWF else -> cun1 : TB)

IF (LECMWF) THEN
  CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC)
  WRITE(NULOUT,'('' >> Sub CUN2 : COMPUTE TRAJECTORY'')')
  N1HIS=1
  CALL CNT3(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT)
ENDIF

!*    2.1 Define parameters

NSIM4D=0
N1SDI=0
N1GDI=0
N1POS=0
LOPDIS=.FALSE.

!     Re-set some variable used in the prognostic cloud scheme to
!     run TL and AD

CALL DEACT_CLOUD_GFL(YDGEOMETRY%YRDIMV,YDMODEL)

!--- allocate distributed storage

DO J=1,KMAXIT+1
  CALL ALLOCATE_CTLVEC(YL_ZZ(J))
  CALL ALLOCATE_CTLVEC(YL_ZV(J))
ENDDO

CALL ALLOCATE_CTLVEC(YL_ZW)

!--- Generate initial Laczos vector

CALL SUPERT(YDGEOMETRY,YL_ZZ(1),SCALP_STRUCT,1.0_JPRB)

!--- Apply P (EOF matrix)

L_EOFS=.TRUE.
CALL OPK(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YL_ZZ(1),YL_ZV(1))
L_EOFS=.FALSE.

!--- Calculate normalization factor (diagonal of the tri-diagonal matrix)

Z_BETA(1) = SQRT(DOT_PRODUCT(YL_ZZ(1),YL_ZV(1)))

!--- Normalize z and v

YL_ZZ(1)%DATA = YL_ZZ(1)%DATA/Z_BETA(1)
YL_ZV(1)%DATA = YL_ZV(1)%DATA/Z_BETA(1)

!--- 'zeta' is an upper bound on the relative error of the gradient.

ZETA  = 1E-4_JPRB
INGOOD = 0

!--- Lanczos loop

ITER=1
LANCZOS_LOOP: DO 

!--- Apply Q (Stochastic Optimal matrix)

  L_SOS=.TRUE.
  CALL OPK(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YL_ZV(ITER),YL_ZW)
  L_SOS=.FALSE.

!--- Calculate the off-diagonal of the tri-diagonal matrix

  Z_ALPHA(ITER) = DOT_PRODUCT (YL_ZV(ITER),YL_ZW)

!--- Generate the next Lanczos vector

  YL_ZZ(ITER+1)%DATA = YL_ZW%DATA - Z_ALPHA(ITER)*YL_ZZ(ITER)%DATA
  IF (ITER > 1) THEN
    YL_ZZ(ITER+1)%DATA = YL_ZZ(ITER+1)%DATA - Z_BETA(ITER)*YL_ZZ(ITER-1)%DATA
  ENDIF

!--- P-orthogonalize against previous Lanczos vectors

  DO J=1,ITER
    Z_DLA = DOT_PRODUCT (YL_ZZ(ITER+1),YL_ZV(J))
    YL_ZZ(ITER+1)%DATA = YL_ZZ(ITER+1)%DATA - Z_DLA*YL_ZZ(J)%DATA
  ENDDO

!--- Apply P (EOF matrix)

  L_EOFS=.TRUE.
  CALL OPK(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YL_ZZ(ITER+1),YL_ZV(ITER+1))
  L_EOFS=.FALSE.

!--- Calculate normalization factor (diagonal of the tri-diagonal matrix)

  Z_BETA(ITER+1) = SQRT(DOT_PRODUCT(YL_ZZ(ITER+1),YL_ZV(ITER+1)))

!--- Normalize z and v

  YL_ZZ(ITER+1)%DATA = YL_ZZ(ITER+1)%DATA/Z_BETA(ITER+1)
  YL_ZV(ITER+1)%DATA = YL_ZV(ITER+1)%DATA/Z_BETA(ITER+1)

!--- Calculate eigenvalues of the tri-diagonal matrix

  ZWORK(1:ITER  ,4) = Z_ALPHA(1:ITER)
  ZWORK(1:ITER-1,1) = Z_BETA(2:ITER)

  IF (ITER /= 1) THEN
    IF (JPRB == N_DEFAULT_REAL_KIND) THEN
      CALL SSTEQR ('I',ITER,ZWORK(1,4),ZWORK,Z_EV_MATRIX,KMAXIT,ZSSTWRK,INFO)
    ELSEIF (JPRB == N_DOUBLE_KIND) THEN
      CALL DSTEQR ('I',ITER,ZWORK(1,4),ZWORK,Z_EV_MATRIX,KMAXIT,ZSSTWRK,INFO)
    ELSE
      CALL ABOR1 ('REAL(KIND=JPRB) is neither default real nor double precision')
    ENDIF

    IF (INFO /= 0) THEN
      WRITE (NULOUT,*) 'Error in balanced_reduction: SSTEQR/DSTEQR returned info=',INFO
      CALL ABOR1 ('BALANCED_REDUCTION: SSTEQR/DSTEQR returned non-zero info')
    ENDIF
  ELSE
    Z_EV_MATRIX(1,1) = 1.0_JPRB
  ENDIF

  ZRITZ(1:ITER) = ZWORK(1:ITER,4)

  WRITE (NULOUT,*) 'Balanced Reduction: ritz values are: ',ZRITZ(1:ITER)

!--- estimate error bounds

  ZBNDLM = ZETA*ZRITZ(ITER)

  ZBNDS(1:ITER) = ABS(Z_BETA(ITER+1)*Z_EV_MATRIX(ITER,1:ITER))
  WRITE (NULOUT,*) 'balanced reduction: error bounds are: ',ZBNDS(1:ITER)

!--- Check for exploding or negative Ritz values

  IF (ANY(ZRITZ(1:ITER) < 0.0_JPRB)) THEN
    WRITE (NULOUT,*) 'ABORTING: negative ritz value'
    CALL ABOR1 ('Negative ritz value')
  ENDIF

  IF (INGOOD > 0) THEN
    IF (ZRITZ(ITHETA1) > 1.01_JPRB*ZTHETA1) THEN
      WRITE (NULOUT,*) 'ABORTING: ritz values exploding'
      WRITE (NULOUT,*) 'leading ritz value=',ZRITZ(ITHETA1)
      WRITE (NULOUT,*) 'leading converged eigenvalue=',ZTHETA1
      CALL ABOR1 ('Ritz values exploding')
    ENDIF
  ENDIF

!--- Count the converged eigenvectors

  ING = 0
  DO JM=1,ITER
    IF (ZBNDS(JM) <= ZBNDLM) THEN
      ING = ING+1
      WRITE (NULOUT,*) 'Balanced Redction: Converged Hankel Singular value ',ZRITZ(JM)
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

  WRITE (NULOUT,*) 'Balanced Reduction: End of iteration: ',ITER
  WRITE (NULOUT,'(/)')

!--- count how many eigenpairs have converged to PKAPPA precision and have eigenvalue >1
!--- (We are not interested in Hankel Singular values less than one.)

  IMAXEVECS = COUNT(ZBNDS(1:ITER)/ZRITZ(1:ITER) <= PKAPPA .AND. ZRITZ(1:ITER) > 1.0_JPRB)

  IF (IMAXEVECS >= KMAXEVECS) THEN
    WRITE (NULOUT,*) IMAXEVECS,' eigenpairs converged to precision ',PKAPPA
    WRITE (NULOUT,'(/)')
    EXIT LANCZOS_LOOP
  ENDIF

  IF (INGOOD > 0) ITHETA1 = ITHETA1+1

  IF (ITER >= KMAXIT) THEN
    WRITE (NULOUT,*) 'Balanced Reduction: WARNING - iteration limit reached'
    EXIT LANCZOS_LOOP
  ENDIF

  ITER = ITER + 1
ENDDO LANCZOS_LOOP

WRITE (NULOUT,'(/)')
WRITE (NULOUT,*)'Summary of Lanczos iteration:'
WRITE (NULOUT,*) '   Number of iterations performed: ',ITER
WRITE (NULOUT,*) '   Number of sufficiently-converged eigenpairs: ',IMAXEVECS

!--- Count the sufficiently-converged eigenvectors of the
!--- preconditioned Hessian

ZBNDS(1:ITER) = ZBNDS(1:ITER)/ZRITZ(1:ITER)

INGOOD = 0
DO JM=ITER,1,-1
  IF (ZBNDS(JM) <= PKAPPA .AND. ZRITZ(JM) > 1.0_JPRB) THEN
    INGOOD=INGOOD+1
    ZTHETA(INGOOD) = SQRT(ZRITZ(JM)) ! Hankel singualar value=sqrt(eigenvalue)
  ENDIF
ENDDO

WRITE (NULOUT,'(/)')
WRITE (NULOUT,*)'Calculating vectors for the following Hankel singular values:'
WRITE (NULOUT,*) ZTHETA(1:INGOOD)
WRITE (NULOUT,'(/)')

!--- Allocate storage for the X and Y vectors

ALLOCATE (YL_ZX(INGOOD))
ALLOCATE (YL_ZY(INGOOD))
DO J=1,INGOOD
  CALL ALLOCATE_CTLVEC(YL_ZX(J))
  CALL ALLOCATE_CTLVEC(YL_ZY(J))
ENDDO

!--- Calculate Y and X

IJ=0
DO JM=ITER,1,-1

  IF (ZBNDS(JM) <= PKAPPA .AND. ZRITZ(JM) > 1.0_JPRB) THEN
    IJ = IJ+1
    YL_ZX(IJ)%DATA = 0.0_JPRB
    YL_ZY(IJ)%DATA = 0.0_JPRB
    DO JK=1,ITER
      YL_ZX(IJ)%DATA = YL_ZX(IJ)%DATA + YL_ZV(JK)%DATA * Z_EV_MATRIX(JK,JM)
      YL_ZY(IJ)%DATA = YL_ZY(IJ)%DATA + YL_ZZ(JK)%DATA * Z_EV_MATRIX(JK,JM)
    ENDDO
    YL_ZX(IJ)%DATA = YL_ZX(IJ)%DATA * SCALP_STRUCT%YRSCALPSQRT%DATA / SQRT(ZTHETA(IJ))
    YL_ZY(IJ)%DATA = YL_ZY(IJ)%DATA * SCALP_STRUCT%YRSCALPSQRT%DATA * SQRT(ZTHETA(IJ))
  ENDIF
ENDDO

!--- Finished with zw, zz and zv

DO J=1,KMAXIT+1
  CALL DEALLOCATE_CTLVEC(YL_ZZ(J))
  CALL DEALLOCATE_CTLVEC(YL_ZV(J))
ENDDO

CALL DEALLOCATE_CTLVEC(YL_ZW)

!--- Open svifs and svevo files

IOMASTER=1
CALL SETUP_IOSTREAM(YL_IOSTR_SVIFS,'CIO','svifs',CDMODE='w',KIOMASTER=IOMASTER)
CALL SETUP_IOSTREAM(YL_IOSTR_SVEVO,'CIO','svevo',CDMODE='w',KIOMASTER=IOMASTER)

!--- Write the vectors Y->svifs, X->svevo

NRITZREAD=INGOOD

DO JM=1,INGOOD
  NRITZNUMB=JM
  NRITZGBH1=NINT( LOG10(ZTHETA(JM))-5 )
  NRITZGBH2=NINT( ZTHETA(JM)/(EXP(LOG(10._JPRB)*NRITZGBH1)) )

  CALL WRTLLCZ(YDGEOMETRY,YDMODEL%YRML_GCONF,YL_IOSTR_SVIFS,YL_ZY(JM))
  CALL WRTLLCZ(YDGEOMETRY,YDMODEL%YRML_GCONF,YL_IOSTR_SVEVO,YL_ZX(JM))
ENDDO

!---  Close the svifs and svevo files

IF (LECMWF) THEN
  CALL CLOSE_IOSTREAM(YL_IOSTR_SVIFS)
  CALL CLOSE_IOSTREAM(YL_IOSTR_SVEVO)
ENDIF

!============================================================
!--- Test bi-orthogonality

DO J=1,INGOOD
  YL_ZY(J)%DATA = YL_ZY(J)%DATA * SCALP_STRUCT%YSCALPSQRT%DATA
  YL_ZX(J)%DATA = YL_ZX(J)%DATA * SCALP_STRUCT%YSCALPSQRT%DATA
ENDDO
  
WRITE (NULOUT,*) 'Check bi-orthogonality of internal vectors'
DO J=1,INGOOD
  DO JM=1,INGOOD
    ZTHETA(JM) = DOT_PRODUCT (YL_ZY(J),YL_ZX(JM))
  ENDDO
  WRITE (NULOUT,*) '<Y('   , J ,  ') , X(:)>='  ,  ZTHETA(1:INGOOD)
ENDDO

!!$GOTO 1234
!!$IOMASTER=1
!!$IF(MYPROC == IOMASTER) THEN
!!$  IRET=0
!!$  CALL PBOPEN(I_LUN_Y,'svifs','R',IRET)
!!$  IF(IRET /= 0) THEN
!!$    WRITE(NULOUT,'('' >> BALANCED_REDUCTION: PBOPEN FAILED on svifs'')')
!!$    WRITE(NULOUT,'(''                IRET='',I10)') IRET
!!$    CALL ABOR1('BALANCED_REDUCTION: PBOPEN ERROR')
!!$  ENDIF
!!$  CALL PBOPEN(I_LUN_X,'svevo','R',IRET)
!!$  IF(IRET /= 0) THEN
!!$    WRITE(NULOUT,'('' >> BALANCED_REDUCTION: PBOPEN FAILED on svevo'')')
!!$    WRITE(NULOUT,'(''                IRET='',I10)') IRET
!!$    CALL ABOR1('BALANCED_REDUCTION: PBOPEN ERROR')
!!$  ENDIF
!!$ENDIF
!!$
!!$!--- read the vectors Y<-svifs, X<-svevo
!!$
!!$DO jm=1,ingood
!!$  YL_ZY(jm)%data = 0.0_JPRB
!!$  YL_ZX(jm)%data = 0.0_JPRB
!!$  call RDTLLCZ (I_LUN_Y,YL_ZY(jm))
!!$  call RDTLLCZ (I_LUN_X,YL_ZX(jm))
!!$ENDDO
!!$
!!$!--- re-check bi-orthogonality
!!$
!!$DO j=1,ingood
!!$  YL_ZY(j)%data = YL_ZY(j)%data * SCALP_STRUCT%YSCALPSQRT%data
!!$  YL_ZX(j)%data = YL_ZX(j)%data * SCALP_STRUCT%YSCALPSQRT%data
!!$ENDDO
!!$  
!!$write (nulout,*) 'Check bi-orthogonality of written vectors'
!!$DO j=1,ingood
!!$  DO jm=1,ingood
!!$    ztheta(jm) = DOT_PRODUCT (YL_ZY(j),YL_ZX(jm))
!!$  ENDDO
!!$  write (nulout,*) '<Y('   , j ,  ') , X(:)>='  ,  ztheta(1:ingood)
!!$ENDDO
!!$
!!$!---  Close the svifs and svevo files
!!$
!!$IF (LECMWF) THEN
!!$  IF(MYPROC == IOMASTER) THEN
!!$    IRET=0
!!$    CALL PBCLOSE(I_LUN_Y,IRET)
!!$    IF(IRET /= 0) THEN
!!$      WRITE(NULOUT,'('' >> BALANCED_REDUCTION: PBCLOSE FAILED on svifs'')')
!!$      WRITE(NULOUT,'(''                IRET='',I10)') IRET
!!$      CALL ABOR1('BALANCED_REDUCTION: PBCLOSE ERROR')
!!$    ENDIF
!!$  ENDIF
!!$  IF(MYPROC == IOMASTER) THEN
!!$    IRET=0
!!$    CALL PBCLOSE(I_LUN_X,IRET)
!!$    IF(IRET /= 0) THEN
!!$      WRITE(NULOUT,'('' >> BALANCED_REDUCTION: PBCLOSE FAILED on svevo'')')
!!$      WRITE(NULOUT,'(''                IRET='',I10)') IRET
!!$      CALL ABOR1('BALANCED_REDUCTION: PBCLOSE ERROR')
!!$    ENDIF
!!$  ENDIF
!!$ENDIF
!!$1234 CONTINUE
!============================================================

!--- Deallocate storage for the X and Y vectors

DO J=1,INGOOD
  CALL DEALLOCATE_CTLVEC(YL_ZX(J))
  CALL DEALLOCATE_CTLVEC(YL_ZY(J))
ENDDO
DEALLOCATE (YL_ZX)
DEALLOCATE (YL_ZY)

!--- return the number of iterations actually performed

KMAXIT=ITER

IF (LHOOK) CALL DR_HOOK('BALANCED_REDUCTION',1,ZHOOK_HANDLE)
END SUBROUTINE BALANCED_REDUCTION
