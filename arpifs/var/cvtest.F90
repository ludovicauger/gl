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
!       Y.Tremolet    28-Sep-2004 Print test for each component
!       C.Fischer  30-May-2005 Add Ts control variable
!     ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMLUN  , ONLY: NULOUT
USE YOMJG   , ONLY: LSUBBG
USE YOMCVA  , ONLY: YSCALP, NVA3D, NVA2D, NGRBVAR
USE YOMSPJB , ONLY: SPA3JB, SPA2JB
USE YOMDIM  , ONLY: NSMAX, NMSMAX
USE YOMWAVELET, ONLY: LJBWAVELET
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS

! ----------------------------------------------------------------------

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(IN) :: YDINCR

TYPE(control_vector) :: YLCV_Y, YLCV_A
TYPE(spectral_field) :: YLSP_X, YLSP_B

REAL(KIND=JPRB) :: zz1, zz2, zz3, znorm(6,5), zsp1(1,0)
INTEGER(KIND=JPIM) :: jj
LOGICAL :: llsub, ll1, ll0
INTEGER(KIND=JPIM) :: ISEED
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=30) :: clfmt

#include "chavar.intfb.h"
#include "chavarin.intfb.h"
#include "chavarinad.intfb.h"
#include "copy_spa2spec.intfb.h"
#include "copy_spec2spa.intfb.h"
#include "random_ctlvec.intfb.h"
#include "prt_ctlvec_norms.intfb.h"
#include "spnorm.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVTEST',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(A)')' CVTEST ------------------------'
WRITE(NULOUT,'(A)')' CVTEST Start CHAVAR Test'
llsub =LSUBBG
LSUBBG =.false.
LL1=.true.
LL0=.false.

znorm(:,:)=0.0_JPRB
clfmt='(A,4(ES12.6,2X),F8.1)'

CALL ALLOCATE_CTLVEC(YLCV_Y)
CALL ALLOCATE_CTLVEC(YLCV_A)
CALL ALLOCATE_SPEC(YLSP_X,NSMAX,NMSMAX,NVA3D,NVA2D,0,NGRBVAR)
CALL ALLOCATE_SPEC(YLSP_B,NSMAX,NMSMAX,NVA3D,NVA2D,0,NGRBVAR)

! ------------------------------------------------------------------
! TEST CHAVARIN/CHAVAR
! ------------------------------------------------------------------

YLCV_A=YDINCR

!--- remove the component of YDINCR that projects onto the null space
IF (LJBWAVELET) THEN
  CALL CHAVARIN(YLCV_A,.FALSE.)
  CALL CHAVAR(YLCV_A)
ENDIF

!--- test
CALL CHAVARIN(YLCV_A,.FALSE.)
CALL CHAVAR(YLCV_Y)

CALL CTLVEC_SQNORM(YLCV_A,znorm(1,1),znorm(2,1),znorm(3,1),znorm(4,1),znorm(5,1),znorm(6,1))
CALL CTLVEC_SQNORM(YLCV_Y,znorm(1,2),znorm(2,2),znorm(3,2),znorm(4,2),znorm(5,2),znorm(6,2))

YLCV_Y%data(:)=YLCV_Y%data(:)-YLCV_A%data(:)
CALL CTLVEC_SQNORM(YLCV_Y,znorm(1,3),znorm(2,3),znorm(3,3),znorm(4,3),znorm(5,3),znorm(6,3))

zz1=SQRT(SUM(znorm(:,1)))
zz2=SQRT(SUM(znorm(:,2)))
zz3=SQRT(SUM(znorm(:,3)))
znorm(:,:)=SQRT(znorm(:,:))

DO jj=1,6
  IF (znorm(jj,1)>TINY(zz1)) THEN
    znorm(jj,4)=znorm(jj,3)/znorm(jj,1)
  ELSE
    znorm(jj,4)=-1.0_JPRB
  ENDIF
  IF (znorm(jj,4)>0.0_JPRB) znorm(jj,5)=znorm(jj,4)/EPSILON(zz1)
ENDDO

WRITE(NULOUT,'(A)') ' CVTEST ------------------------'
WRITE(NULOUT,'(A)') ' CVTEST Test of CHAVARIN inverse'
WRITE(NULOUT,'(A)') ' CVTEST ------------------------'
WRITE(NULOUT,'(2A)')' CVTEST           Input         Output',&
                           & '        Error        Rel. Err    /EPSILON'
IF (YLCV_A%linitcv)   WRITE(NULOUT,clfmt)' CVTEST INITCV ',znorm(1,:)
IF (YLCV_A%nmoderr>0) WRITE(NULOUT,clfmt)' CVTEST MODERR ',znorm(2,:)
IF (YLCV_A%ltovscv)   WRITE(NULOUT,clfmt)' CVTEST TOVSCV ',znorm(3,:)
IF (YLCV_A%lam1d)     WRITE(NULOUT,clfmt)' CVTEST LAMCV  ',znorm(4,:)
IF (YLCV_A%npara>0)   WRITE(NULOUT,clfmt)' CVTEST PARACV ',znorm(5,:)
IF (YLCV_A%ltscv)     WRITE(NULOUT,clfmt)' CVTEST TSCV   ',znorm(6,:)

WRITE(NULOUT,'(A)')' CVTEST ------------------------'
WRITE(NULOUT,'(A)')' CVTEST Test of CHAVARIN inverse'
WRITE(NULOUT,'(A)')' CVTEST ------------------------'
WRITE(NULOUT,'(A,ES22.16)')' CVTEST norm ZX   =',zz1
WRITE(NULOUT,'(A,ES22.16)')' CVTEST norm ZY   =',zz2
WRITE(NULOUT,'(A,ES22.16)')' CVTEST norm error=',zz3
IF (zz1>TINY(zz1)) THEN
  zz2=zz3/zz1*100.0_JPRB
  WRITE(NULOUT,'(A,F9.1,A)')' CVTEST Relative Error=',zz2,'%'
ENDIF

! ------------------------------------------------------------------
! TEST CHAVARIN/CHAVARINAD
! ------------------------------------------------------------------
ISEED=1
CALL RANDOM_CTLVEC(YLCV_A,LL1,LL1,LL0,LL0,LL0,LL0,ISEED)
ISEED=101
CALL RANDOM_SPECTRAL_FIELD(YLSP_B,ISEED)

! ------------------------------------------------------------------
! Direct integration: Calculation of <CHAVARIN.ZA,ZB>.
! ------------------------------------------------------

CALL CHAVARIN(YLCV_A,.FALSE.)

YLSP_X = 0.0_JPRB
CALL COPY_SPA2SPEC (NVA3D,NVA2D,0,SPA3JB,SPA2JB,ZSP1,YLSP_X)
zz1 = DOT_PRODUCT(YLSP_X,YLSP_B,.TRUE.)

! ------------------------------------------------------------------
! Adjoint integration: Calculation of <ZA,CHAVARINAD.ZB>.
! ---------------------------------------------------------

CALL COPY_SPEC2SPA (NVA3D,NVA2D,0,YLSP_B,SPA3JB,SPA2JB,ZSP1)
call spnorm(1)
YLCV_Y = 0.0_JPRB
CALL CHAVARINAD(YLCV_Y,.FALSE.)
CALL PRT_CTLVEC_NORMS(YLCV_Y,'YLCV_Y')
zz2 = DOT_PRODUCT(YLCV_A,YLCV_Y,YSCALP)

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

CALL DEALLOCATE_CTLVEC(YLCV_Y)
CALL DEALLOCATE_CTLVEC(YLCV_A)
CALL DEALLOCATE_SPEC(YLSP_X)
CALL DEALLOCATE_SPEC(YLSP_B)
LSUBBG =llsub
WRITE(NULOUT,'(A)')' CVTEST End CHAVAR Test'
WRITE(NULOUT,'(A)')' CVTEST ------------------------'

IF (LHOOK) CALL DR_HOOK('CVTEST',1,ZHOOK_HANDLE)
END SUBROUTINE CVTEST
