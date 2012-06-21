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
USE YOMCVA  , ONLY: YSCALP
USE TESTVAR , ONLY: LTESTADJ
USE CONTROL_VECTORS

IMPLICIT NONE

TYPE(control_vector) :: YLH1, YLH2, YLX, YLY
REAL(KIND=JPRB) :: zz1, zz2, zz3
LOGICAL :: LLDFI,LLSUB,LL1,LL0
INTEGER(KIND=JPIM) :: iter4d,isim4d
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cain.intfb.h"
#include "cainin.intfb.h"
#include "chavarin.intfb.h"
#include "chavarinad.intfb.h"
#include "cnt3ad.intfb.h"
#include "cnt3tl.intfb.h"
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

CALL ALLOCATE_CTLVEC(YLH1)
CALL ALLOCATE_CTLVEC(YLH2)
CALL ALLOCATE_CTLVEC(YLX)
CALL ALLOCATE_CTLVEC(YLY)

! ------------------------------------------------------------------
! TEST CHAVARIN+CNT3TL/CNT3AD+CHAVARINAD
! ------------------------------------------------------------------
! For a true full adjoint test, ZH2 should be in the space of
! departures from observations (like ZHOFX in HOPTL).
CALL RANDOM_CTLVEC(YLH1,LL1,LL1,LL0,LL0,LL0)
CALL RANDOM_CTLVEC(YLH2,LL1,LL1,LL0,LL0,LL0)

CALL SU2YOM
CALL SUCOS

! ------------------------------------------------------------------
! Direct integration: Calculation of <CNT3TL.ZH1,ZH2>.
! ----------------------------------------------------

YLX=YLH1
YLY=0.0_JPRB

CALL CHAVARIN(YLX)
LTLINT=.TRUE.
CALL CNT3TL
LTLINT=.FALSE.

CALL CAININ(YLY)
zz1 = DOT_PRODUCT(YLY,YLH2,YSCALP)

! ------------------------------------------------------------------
! Adjoint integration: Calculation of <ZH1,CNT3AD.ZH2>.
! -----------------------------------------------------

YLX=0.0_JPRB
YLY=YLH2
CALL CAIN(YLY)

LTESTADJ=.true.
CALL CNT3AD
CALL CHAVARINAD(YLX)
LTESTADJ=.false.

zz2 = DOT_PRODUCT(YLH1,YLX,YSCALP)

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
CALL DEALLOCATE_CTLVEC(YLH1)
CALL DEALLOCATE_CTLVEC(YLH2)
CALL DEALLOCATE_CTLVEC(YLX)
CALL DEALLOCATE_CTLVEC(YLY)
LJCDFI=LLDFI
LSUBBG=LLSUB
NITER4D=iter4d
NSIM4D =isim4d

WRITE(NULOUT,'(A)')' ADTEST End Adjoint Test'
WRITE(NULOUT,'(A)')' ADTEST -------------------------------'

IF (LHOOK) CALL DR_HOOK('ADTEST',1,ZHOOK_HANDLE)
END SUBROUTINE ADTEST
