SUBROUTINE ADTEST

!     Purpose:
!     --------
!       Test of adjoint model inside 4D-Var configuration.

!     Author.
!     -------
!       Y. Tremolet

!     Modifications.
!     --------------
!       Original 31-Oct-2003
!       A. Geer  01-Oct-2008  Clean unneeded rainy 4D-Var code
!       M. Fisher 15-Feb-2013 CVA_DATA and SCLAP_STRUCT
! ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE YOMJG    , ONLY : JB_STRUCT
USE YOMLUN   , ONLY : NULOUT
USE YOMVAR   , ONLY : LJCDFI, NSIM4D, NITER4D, LMODERR,LCVALPHA
USE YOMDIMF  , ONLY : NS1D
USE YOMVRTL  , ONLY : LTLINT
USE YOMCVA   , ONLY : SCALP_STRUCT, CVA_DATA
USE YOMDIM   , ONLY : NSMAX, NMSMAX
USE YOMJQ    , ONLY : SPJQMODERR
USE YOMLCZ   , ONLY : LFORCE, LFORCEWR
USE YOMMODERR, ONLY : NTYPE_MODERR,SPMODERR, GPMODERR,SPGPMODERR,NDIM_MODERR, &
 & NSERR, NVE2D, NVE3D, NGRBMERRCTL, NVE3SP, NVE2SP, NVE3GP, NVE2GP, &
 & NGRBMERRSP, NGRBMERRGP 
USE YEMENSHYB, ONLY : LSIMPLE,SIMPLE 
USE TESTVAR_MIX , ONLY: LTESTADJM
USE GRIDPOINT_FIELDS_MIX, ONLY : ASSIGNMENT(=), GRIDPOINT_FIELD, &
 & SELF_SUB, DEALLOCATE_GRID, ALLOCATE_GRID
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD, &
 & SELF_SUB, DOT_PRODUCT, SELF_MUL, DEALLOCATE_SPEC, ALLOCATE_SPEC, &
 & RANDOM_SPECTRAL_FIELD
USE CONTROL_VECTORS
USE YOMGFL   , ONLY : GFL, GFLT1
IMPLICIT NONE

TYPE(control_vector) :: YLCV_A, YLCV_B, YLCV_X, YLCV_Y
TYPE(control_vector) :: YL_ZWORK1, YL_ZWORK2
TYPE(spectral_field) :: YLSP_B, YLSP_X,YLSP_JQ
TYPE(SPECTRAL_FIELD) :: YLSPEC
TYPE(GRIDPOINT_FIELD) :: YLGRID
REAL(KIND=JPRB) :: zz1, zz2, zz3, zz4
LOGICAL :: LLDFI,LLSUB,LL1,LL0
INTEGER(KIND=JPIM) :: iter4d,isim4d,ISEED,jj
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "chavarin.intfb.h"
#include "chavarinad.intfb.h"
#include "cnt3ad.intfb.h"
#include "cnt3tl.intfb.h"
#include "su2yom.intfb.h"
#include "sucos.intfb.h"
#include "cdsta.intfb.h"
#include "spec_imzero.intfb.h"
#include "random_ctlvec.intfb.h"
#include "state2spec.intfb.h"
#include "state2specad.intfb.h"
#include "caininad.intfb.h"
#include "cainin.intfb.h"
#include "cain.intfb.h"
#include "cainad.intfb.h"
#include "spec_split.intfb.h"
#include "spec_concat.intfb.h"
#include "spec2grid.intfb.h"
#include "spec2gridad.intfb.h"
! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADTEST',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(A)')' ADTEST -------------------------------'
WRITE(NULOUT,'(A)')' ADTEST Starting Adjoint Test'

IF (LMODERR.AND.JB_STRUCT%WJBCONF%LJBWAVELET) THEN
  WRITE(NULOUT,'(A)')' ADTEST ---------------------------------------'
  WRITE(NULOUT,'(A)')' ADTEST CANNOT TEST WITH LMODERR AND LJBWAVELET'
  WRITE(NULOUT,'(A)')' ADTEST ---------------------------------------'
ELSE

! Bias term only has an effect in observation space, not
! in model space. It would require test in the space of
! departures from observations
IF (LMODERR.AND.NTYPE_MODERR==3) THEN
  WRITE(NULOUT,'(A)')' ADTEST ---------------------------------------'
  WRITE(NULOUT,'(A)')' ADTEST ADJOINT TEST MEANINGLESS WITH BIAS TERM'
  WRITE(NULOUT,'(A)')' ADTEST ---------------------------------------'
ENDIF

! Initialize
! -----------
LL1=.true.
LL0=.false.
LLDFI=LJCDFI
LLSUB=JB_STRUCT%JB_DATA%LSUBBG
iter4d=NITER4D
isim4d=NSIM4D
NITER4D=1
NSIM4D =1
LJCDFI=.false.
JB_STRUCT%JB_DATA%LSUBBG=.false.

CALL ALLOCATE_CTLVEC(YLCV_A)
CALL ALLOCATE_CTLVEC(YLCV_Y)
IF (LMODERR) THEN
  CALL ALLOCATE_CTLVEC(YLCV_B)
  CALL ALLOCATE_CTLVEC(YLCV_X)
ELSE
  CALL ALLOCATE_SPEC(YLSP_B,NSMAX,NMSMAX,CVA_DATA%NVA3D,CVA_DATA%NVA2D,NS1D,CVA_DATA%NGRBVAR)
  CALL ALLOCATE_SPEC(YLSP_X,NSMAX,NMSMAX,CVA_DATA%NVA3D,CVA_DATA%NVA2D,NS1D,CVA_DATA%NGRBVAR)
ENDIF

! ------------------------------------------------------------------
! TEST CHAVARIN+CNT3TL/CNT3AD+CHAVARINAD
! ------------------------------------------------------------------
! For a true full adjoint test, ZB should be in the space of
! departures from observations (like ZHOFX in HOPTL).
ISEED=1000000
IF (LCVALPHA) THEN
CALL RANDOM_CTLVEC(YLCV_A,LL1,LL1,LL0,LL0,LL0,LL0,LL1,ISEED)
ELSE
CALL RANDOM_CTLVEC(YLCV_A,LL1,LL1,LL0,LL0,LL0,LL0,LL0,ISEED)
ENDIF
ISEED=2000000
IF (LMODERR) THEN
  CALL RANDOM_CTLVEC(YLCV_B,LL1,LL1,LL0,LL0,LL0,LL0,LL0,ISEED)
ELSE
  CALL RANDOM_SPECTRAL_FIELD(YLSP_B,ISEED)
  CALL SPEC_IMZERO(YLSP_B)
ENDIF

CALL SU2YOM
CALL SUCOS

! ------------------------------------------------------------------
! Direct integration: Calculation of <CNT3TL.ZA,ZB>.
! ----------------------------------------------------

YLCV_Y=YLCV_A
IF (LCVALPHA) THEN
LSIMPLE=.TRUE.
SIMPLE=1.0_JPRB
ENDIF
CALL CHAVARIN(YLCV_Y)

LTLINT=.TRUE.
CALL CNT3TL
LTLINT=.FALSE.

IF (LMODERR) THEN
  IF (NTYPE_MODERR == 1) THEN
    CALL ALLOCATE_GRID(YLGRID,NVE3GP,NVE2GP,NGRBMERRGP)
    CALL ALLOCATE_SPEC(YLSPEC,NSERR,0,NVE3SP,NVE2SP,0,NGRBMERRSP)
    DO jj=1,NDIM_MODERR
      CALL SPEC_SPLIT(SPJQMODERR(jj),YLSPEC,SPGPMODERR)
      CALL SPEC2GRID(SPGPMODERR,YLGRID)
      CALL SELF_SUB(SPMODERR(jj),YLSPEC)
      CALL SELF_SUB(GPMODERR(jj),YLGRID)
    ENDDO
    CALL DEALLOCATE_GRID(YLGRID)
    CALL DEALLOCATE_SPEC(YLSPEC)
  ENDIF
  YLCV_X = 0.0_JPRB
  CALL CAININ(YLCV_X)
  zz1 = DOT_PRODUCT(YLCV_X,YLCV_B,SCALP_STRUCT%YSCALP)
ELSE
  YLSP_X=0.0_JPRB
  CALL STATE2SPEC(YLSP_X)
  IF (LELAM) THEN
  zz1 = DOT_PRODUCT(YLSP_X,YLSP_B,.FALSE.)
  ELSE
  zz1 = DOT_PRODUCT(YLSP_X,YLSP_B,.TRUE.)
  ENDIF
ENDIF

! ------------------------------------------------------------------
! Adjoint integration: Calculation of <ZA,CNT3AD.ZB>.
! -----------------------------------------------------

CALL CDSTA
! make sure all fields are zero
GFL(:,:,:,:)=0.0_JPRB
GFLT1(:,:,:,:)=0.0_JPRB

IF (LMODERR) THEN
  YLCV_X=YLCV_B
  CALL CAININAD(YLCV_X)
  IF (NTYPE_MODERR == 1) THEN
    CALL ALLOCATE_SPEC(YLSP_JQ,NSERR,0,NVE3D,NVE2D,0,NGRBMERRCTL)
    DO jj=1,NDIM_MODERR
      CALL SPEC2GRIDAD(SPGPMODERR,GPMODERR(jj))
      CALL SPEC_CONCAT(SPMODERR(jj),SPGPMODERR,YLSP_JQ)
      SPJQMODERR(jj)=YLSP_JQ
      CALL SELF_MUL(SPJQMODERR(jj),-1._JPRB)
    ENDDO
    CALL DEALLOCATE_SPEC(YLSP_JQ)
  ENDIF
ELSE
  YLSP_X=YLSP_B
  CALL STATE2SPECAD(YLSP_X)
ENDIF

LTESTADJM=.true.
CALL CNT3AD
LTESTADJM=.false.

YLCV_Y=0.0_JPRB
CALL CHAVARINAD(YLCV_Y)

zz2 = DOT_PRODUCT(YLCV_A,YLCV_Y,SCALP_STRUCT%YSCALP)
! ------------------------------------------------------------------

IF (zz1==0.0_JPRB) THEN
  zz3 = ABS(zz1-zz2) / EPSILON(zz3)
ELSE
  zz3 = ABS((zz1-zz2)/zz1) / EPSILON(zz3)
ENDIF

WRITE(NULOUT,'(A)')' ADTEST -------------------------------'
WRITE(NULOUT,'(A)')' ADTEST TEST OF ADJOINT CHAVARIN+CNT3TL'
IF (LCVALPHA) THEN
WRITE(NULOUT,'(A)')' INCLUDING ALPHA CONTROL VARIABLE      '

IF (LSIMPLE) THEN
WRITE(NULOUT,'(A)')' WITHOUT ENSEMBLE CONTRIBUTION         '
ENDIF
ENDIF
WRITE(NULOUT,'(A)')' ADTEST -------------------------------'
WRITE(NULOUT,'(A)')' ADTEST             1234567890123456'
WRITE(NULOUT,'(A,E22.16)')' ADTEST <Y,F .X>= ',zz1
WRITE(NULOUT,'(A,E22.16)')' ADTEST <F*.Y,X>= ',zz2
WRITE(NULOUT,'(A,F8.1,A)')' ADTEST The difference is ',zz3, &
 & ' times machine precision.'  
WRITE(NULOUT,'(A)')' ADTEST -------------------------------'

! ------------------------------------------------------------------
CALL DEALLOCATE_CTLVEC(YLCV_A)
CALL DEALLOCATE_CTLVEC(YLCV_Y)
IF (LMODERR) THEN
  CALL DEALLOCATE_CTLVEC(YLCV_X)
  CALL DEALLOCATE_CTLVEC(YLCV_B)
ELSE
  CALL DEALLOCATE_SPEC(YLSP_X)
  CALL DEALLOCATE_SPEC(YLSP_B)
ENDIF
LJCDFI=LLDFI
JB_STRUCT%JB_DATA%LSUBBG=LLSUB
NITER4D=iter4d
NSIM4D =isim4d

IF (LCVALPHA) THEN
 LSIMPLE=.FALSE.
ENDIF

IF (LMODERR.AND.NTYPE_MODERR==3) THEN
  WRITE(NULOUT,'(A)')' ADTEST ---------------------------------------'
  WRITE(NULOUT,'(A)')' ADTEST ADJOINT TEST MEANINGLESS WITH BIAS TERM'
  WRITE(NULOUT,'(A)')' ADTEST ---------------------------------------'
ENDIF

ENDIF

WRITE(NULOUT,'(A)')' ADTEST End Adjoint Test'
WRITE(NULOUT,'(A)')' ADTEST -------------------------------'

IF (LHOOK) CALL DR_HOOK('ADTEST',1,ZHOOK_HANDLE)
END SUBROUTINE ADTEST
