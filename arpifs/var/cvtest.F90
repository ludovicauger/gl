SUBROUTINE CVTEST(YDINCR)

!     Purpose:
!     --------
!       Test inverse and adjoint change of variable
!
!     Author.
!     -------
!       Y. Tremolet
!
!     Modifications.
!     --------------
!       Original 20-Nov-2003
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMLUN  , ONLY: NULOUT
USE YOMJG   , ONLY: LSUBBG
USE YOMCVA  , ONLY: YSCALP
USE CONTROL_VECTORS

! ----------------------------------------------------------------------

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(IN) :: YDINCR

TYPE(control_vector) :: YLX, YLY, YLA, YLB
REAL(KIND=JPRB) :: zz1, zz2, zz3
LOGICAL :: llsub, ll1, ll0
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cain.intfb.h"
#include "cainin.intfb.h"
#include "chavar.intfb.h"
#include "chavarin.intfb.h"
#include "chavarinad.intfb.h"
#include "random_ctlvec.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVTEST',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(A)')' CVTEST ------------------------'
WRITE(NULOUT,'(A)')' CVTEST Start CHAVAR Test'
llsub =LSUBBG
LSUBBG =.false.
LL1=.true.
LL0=.false.

! ------------------------------------------------------------------
! TEST CHAVARIN/CHAVAR
! ------------------------------------------------------------------

CALL ALLOCATE_CTLVEC(YLX)
CALL ALLOCATE_CTLVEC(YLY)
CALL ALLOCATE_CTLVEC(YLA)
CALL ALLOCATE_CTLVEC(YLB)
YLX%data=YDINCR%data

CALL CHAVARIN(YLX)
CALL CHAVAR(YLY)

YLA%data(:)=YLY%data(:)-YLX%data(:)
zz1=CTLVEC_NORM(YLX)
zz2=CTLVEC_NORM(YLY)
zz3=CTLVEC_NORM(YLA)
WRITE(NULOUT,'(A)')' CVTEST ------------------------'
WRITE(NULOUT,'(A)')' CVTEST Test of CHAVARIN inverse'
WRITE(NULOUT,'(A)')' CVTEST ------------------------'
WRITE(NULOUT,'(A,E22.16)')' CVTEST norm ZX   =',zz1
WRITE(NULOUT,'(A,E22.16)')' CVTEST norm ZY   =',zz2
WRITE(NULOUT,'(A,E22.16)')' CVTEST norm error=',zz3
IF (zz1>TINY(zz1)) THEN
  zz2=zz3/zz1*100.0_JPRB
  WRITE(NULOUT,'(A,F9.1,A)')' CVTEST Relative Error=',zz2,'%'
ENDIF

! ------------------------------------------------------------------
! TEST CHAVARIN/CHAVARINAD
! ------------------------------------------------------------------
CALL RANDOM_CTLVEC(YLA,LL1,LL1,LL0,LL0,LL0)
CALL RANDOM_CTLVEC(YLB,LL1,LL1,LL0,LL0,LL0)

! ------------------------------------------------------------------
! Direct integration: Calculation of <CHAVARIN.ZA,ZB>.
! ------------------------------------------------------

YLX = 0.0_JPRB
CALL CHAVARIN(YLA)
CALL CAININ(YLX)
zz1 = DOT_PRODUCT(YLX,YLB,YSCALP)

! ------------------------------------------------------------------
! Adjoint integration: Calculation of <ZA,CHAVARINAD.ZB>.
! ---------------------------------------------------------

YLY = 0.0_JPRB
CALL CAIN(YLB)
CALL CHAVARINAD(YLY)
zz2 = DOT_PRODUCT(YLA,YLY,YSCALP)

! ------------------------------------------------------------------

IF (zz1==0.0_JPRB) THEN
  zz3 = ABS(zz1-zz2) / EPSILON(zz3)
ELSE
  zz3 = ABS((zz1-zz2)/zz1) / EPSILON(zz3)
ENDIF

WRITE(NULOUT,'(A)')' CVTEST ------------------------'
WRITE(NULOUT,'(A)')' CVTEST Test of CHAVARIN adjoint'
WRITE(NULOUT,'(A)')' CVTEST ------------------------'
WRITE(NULOUT,'(A)')' CVTEST             1234567890123456'
WRITE(NULOUT,'(A,E22.16)')' CVTEST <Y,F .X>= ',zz1
WRITE(NULOUT,'(A,E22.16)')' CVTEST <F*.Y,X>= ',zz2
WRITE(NULOUT,'(A,F8.1,A)')' CVTEST The difference is ',zz3, &
 & ' times machine precision.'  
WRITE(NULOUT,'(A)')' CVTEST ------------------------'

! ------------------------------------------------------------------

CALL DEALLOCATE_CTLVEC(YLX)
CALL DEALLOCATE_CTLVEC(YLY)
CALL DEALLOCATE_CTLVEC(YLA)
CALL DEALLOCATE_CTLVEC(YLB)
LSUBBG =llsub
WRITE(NULOUT,'(A)')' CVTEST End CHAVAR Test'
WRITE(NULOUT,'(A)')' CVTEST ------------------------'

IF (LHOOK) CALL DR_HOOK('CVTEST',1,ZHOOK_HANDLE)
END SUBROUTINE CVTEST
