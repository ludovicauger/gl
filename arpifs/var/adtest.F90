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
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMJG   , ONLY: LSUBBG
USE YOMLUN  , ONLY: NULOUT
USE YOMVAR  , ONLY: LJCDFI, NSIM4D, NITER4D
USE YOMVRTL , ONLY: LTLINT
USE YOMCVA  , ONLY: YSCALP, NVA3D, NVA2D, NGRBVAR
USE YOMSPJB , ONLY: SPA3JB, SPA2JB
USE YOMDIM  , ONLY: NSMAX, NMSMAX
USE TESTVAR , ONLY: LTESTADJ
USE SPECTRAL_FIELDS
USE CONTROL_VECTORS

IMPLICIT NONE

TYPE(control_vector) :: YLCV_H1, YLCV_X
TYPE(spectral_field) :: YLSP_H2, YLSP_Y
REAL(KIND=JPRB) :: zz1, zz2, zz3, zsp1(1,0)
LOGICAL :: LLDFI,LLSUB,LL1,LL0
INTEGER(KIND=JPIM) :: iter4d,isim4d,ISEED
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "chavarin.intfb.h"
#include "chavarinad.intfb.h"
#include "cnt3ad.intfb.h"
#include "cnt3tl.intfb.h"
#include "copy_spa2spec.intfb.h"
#include "copy_spec2spa.intfb.h"
#include "su2yom.intfb.h"
#include "sucos.intfb.h"
#include "random_ctlvec.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADTEST',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(A)')' ADTEST -------------------------------'
WRITE(NULOUT,'(A)')' ADTEST Starting Adjoint Test'

! Initialize
! -----------
LL1=.true.
LL0=.false.
LLDFI=LJCDFI
LLSUB=LSUBBG
iter4d=NITER4D
isim4d=NSIM4D
NITER4D=1
NSIM4D =1
LJCDFI=.false.
LSUBBG=.false.

CALL ALLOCATE_CTLVEC(YLCV_H1)
CALL ALLOCATE_CTLVEC(YLCV_X)
CALL ALLOCATE_SPEC(YLSP_H2,NSMAX,NMSMAX,NVA3D,NVA2D,0,NGRBVAR)
CALL ALLOCATE_SPEC(YLSP_Y ,NSMAX,NMSMAX,NVA3D,NVA2D,0,NGRBVAR)

! ------------------------------------------------------------------
! TEST CHAVARIN+CNT3TL/CNT3AD+CHAVARINAD
! ------------------------------------------------------------------
! For a true full adjoint test, ZH2 should be in the space of
! departures from observations (like ZHOFX in HOPTL).
ISEED=1000000
CALL RANDOM_CTLVEC(YLCV_H1,LL1,LL1,LL0,LL0,LL0,LL0,ISEED)
ISEED=2000000
CALL RANDOM_SPECTRAL_FIELD(YLSP_H2,ISEED)

CALL SU2YOM
CALL SUCOS

! ------------------------------------------------------------------
! Direct integration: Calculation of <CNT3TL.ZH1,ZH2>.
! ----------------------------------------------------

YLCV_X=YLCV_H1

CALL CHAVARIN(YLCV_X,.FALSE.)
LTLINT=.TRUE.
CALL CNT3TL
LTLINT=.FALSE.

YLSP_Y=0.0_JPRB
CALL COPY_SPA2SPEC (NVA3D,NVA2D,0,SPA3JB,SPA2JB,ZSP1,YLSP_Y)
zz1 = DOT_PRODUCT(YLSP_Y,YLSP_H2,.TRUE.)

! ------------------------------------------------------------------
! Adjoint integration: Calculation of <ZH1,CNT3AD.ZH2>.
! -----------------------------------------------------

YLCV_X=0.0_JPRB
YLSP_Y=YLSP_H2
CALL COPY_SPEC2SPA (NVA3D,NVA2D,0,YLSP_Y,SPA3JB,SPA2JB,ZSP1)

LTESTADJ=.true.
CALL CNT3AD
CALL CHAVARINAD(YLCV_X,.FALSE.)
LTESTADJ=.false.

zz2 = DOT_PRODUCT(YLCV_H1,YLCV_X,YSCALP)

! ------------------------------------------------------------------

IF (zz1==0.0_JPRB) THEN
  zz3 = ABS(zz1-zz2) / EPSILON(zz3)
ELSE
  zz3 = ABS((zz1-zz2)/zz1) / EPSILON(zz3)
ENDIF

WRITE(NULOUT,'(A)')' ADTEST -------------------------------'
WRITE(NULOUT,'(A)')' ADTEST TEST OF ADJOINT CHAVARIN+CNT3TL'
WRITE(NULOUT,'(A)')' ADTEST -------------------------------'
WRITE(NULOUT,'(A)')' ADTEST             1234567890123456'
WRITE(NULOUT,'(A,E22.16)')' ADTEST <Y,F .X>= ',zz1
WRITE(NULOUT,'(A,E22.16)')' ADTEST <F*.Y,X>= ',zz2
WRITE(NULOUT,'(A,F8.1,A)')' ADTEST The difference is ',zz3, &
 & ' times machine precision.'  
WRITE(NULOUT,'(A)')' ADTEST -------------------------------'

! ------------------------------------------------------------------
CALL DEALLOCATE_CTLVEC(YLCV_H1)
CALL DEALLOCATE_CTLVEC(YLCV_X)
CALL DEALLOCATE_SPEC(YLSP_H2)
CALL DEALLOCATE_SPEC(YLSP_Y)
LJCDFI=LLDFI
LSUBBG=LLSUB
NITER4D=iter4d
NSIM4D =isim4d

WRITE(NULOUT,'(A)')' ADTEST End Adjoint Test'
WRITE(NULOUT,'(A)')' ADTEST -------------------------------'

IF (LHOOK) CALL DR_HOOK('ADTEST',1,ZHOOK_HANDLE)
END SUBROUTINE ADTEST
