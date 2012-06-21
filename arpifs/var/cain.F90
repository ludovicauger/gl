SUBROUTINE CAIN(YDVAZX)

!     Purpose.
!     --------
!       Canonical injection.

!     Explicit arguments :
!     --------------------
!       YDVAZX  : CONTROL VARIABLE (INPUT)

!     Author.
!     -------
!       Y.Tremolet (from Mike Fisher's CAIN_SCALE_HELPER)

!     Modifications.
!     --------------
!        Original : 2002-08-05
!     C.Fischer   03-04-02 Aladin spectral treatment added.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM  , ONLY: NSMAX, NS3D, NS2D, NFLEVL, NSPEC2, NUMP
USE YOMCT0  , ONLY: NCONF, LELAM
USE YOMMP   , ONLY: MYSETW, NPROCM, NPSP
USE YOMLAP  , ONLY: NSPZERO, MYMS
USE YEMLAP  , ONLY: NESPZERO, NESM0
USE YOMSP   , ONLY: SPA3, SPA2, SPA1
USE YOMTVRAD, ONLY: TOVSCVX
USE YOMDIMO , ONLY: NOBTOV
USE YOMCVA  , ONLY: NVA3SP, NVA3GP, NVA2D, NVATOVV, YSCALP
USE YEMCVA  , ONLY: NVA1D
USE MODEL_ERROR, ONLY: SPMODERR
USE ESTIM_PARAM, ONLY: ESTPARAM
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDVAZX 
INTEGER(KIND=JPIM) :: jl, js, jn, jf, jnm, ii, im
LOGICAL :: LL2DIMO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAIN',0,ZHOOK_HANDLE)
CALL GSTATS(657,0)

!     2.1   ADJOINT OF CAINAD IF SCALP=0.
!           -----------------------------
IF (NCONF/100 /= 1.AND.NCONF /= 801) THEN
  WHERE (YSCALP%data==0.0_JPRB) YDVAZX%data=0.0_JPRB
ENDIF

!     2.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
IF (NCONF/100 == 2.OR.NCONF/10 == 42.OR.NCONF/10 == 52) THEN
  LL2DIMO=.TRUE.
ELSE
  LL2DIMO=.FALSE.
ENDIF

! 2D fields
! ---------
ii=0
IF (NPSP==1) THEN
  DO jf=1,NVA2D
    DO js=1,NSPEC2
      ii=ii+1
      SPA2(js,jf)=YDVAZX%initcv(ii)
    ENDDO
  ENDDO
  IF (LL2DIMO) THEN
    DO jf=NVA2D+1,NS2D
      SPA2(:,jf)=0.0_JPRB
    ENDDO
  ENDIF
ENDIF
! 3D fields
! ---------
DO jf=1,NVA3SP
  DO js=1,NSPEC2
    DO jl=1,NFLEVL
      ii=ii+1
      SPA3(jl,js,jf)=YDVAZX%initcv(ii)
    ENDDO
  ENDDO
ENDDO
IF (NVA3GP>0) CALL ABOR1('CAIN: NVA3GP>0')
IF (LL2DIMO) THEN
  DO jf=NVA3SP+1,NS3D
    SPA3(:,:,jf)=0.0_JPRB
  ENDDO
ENDIF
IF (ii/=SIZE(YDVAZX%initcv) .AND. .NOT.ll2dimo) &
 & CALL ABOR1('CAIN: initial condition wrong length')  

! Model error
! -----------
IF (YDVAZX%lmoderr) THEN
  SPMODERR=YDVAZX%moderr(:)
ENDIF

! TOVS control variable
! ---------------------
IF (YDVAZX%ltovscv) THEN
  ii=0
  DO jf=1,NVATOVV
    DO js=1,NOBTOV
      ii=ii+1
      TOVSCVX(js,jf)=YDVAZX%tovscv(ii)
    ENDDO
  ENDDO
  IF (ii/=SIZE(YDVAZX%tovscv)) &
   & CALL ABOR1('CAIN: TOVS control variable wrong length')  
ENDIF

! MEAN WIND (LAM)
! ---------------
IF (YDVAZX%lam1d) THEN
  ii=0
  DO jf=1,NVA1D
    DO jl=1,NFLEVL
      ii=ii+1
      SPA1(jl,jf)=YDVAZX%lamcv(ii)
    ENDDO
  ENDDO
  IF (ii/=SIZE(YDVAZX%lamcv)) &
   & CALL ABOR1('CAIN: LAM control variable wrong length')  
ELSEIF (LELAM .AND. LL2DIMO) THEN
  SPA1(:,:)=0.0_JPRB
ENDIF

! Parameter estimation
! --------------------
DO ii=1,YDVAZX%NPARA
  ESTPARAM(ii)=YDVAZX%PARAMS(ii)
ENDDO

! Set imaginary coef for m=0 to zero.
IF (MYSETW == NPROCM(0)) THEN
  IF (LELAM) THEN
    DO JNM=1,2*(NSMAX+1)
      SPA2(NESPZERO(JNM),:)=0.0_JPRB
    ENDDO 
    DO JNM=1,2*(NSMAX+1)
      SPA3(:,NESPZERO(JNM),:)=0.0_JPRB
    ENDDO 
  ELSE
    DO jn=0,NSMAX
      SPA2(NSPZERO(jn),:)=0.0_JPRB
    ENDDO
    DO jn=0,NSMAX
      SPA3(:,NSPZERO(jn),:)=0.0_JPRB
    ENDDO
  ENDIF
ENDIF

! Set imaginary coef for n=0 to zero.
IF (LELAM) THEN
  DO JNM=1,NUMP
    IM=MYMS(JNM)
    SPA2(NESM0(IM)+1,:)=0.0_JPRB
    SPA2(NESM0(IM)+3,:)=0.0_JPRB
  ENDDO 
  DO JNM=1,NUMP
    IM=MYMS(JNM)
    SPA3(:,NESM0(IM)+1,:)=0.0_JPRB
    SPA3(:,NESM0(IM)+3,:)=0.0_JPRB
  ENDDO
ENDIF

CALL GSTATS(657,1)

IF (LHOOK) CALL DR_HOOK('CAIN',1,ZHOOK_HANDLE)
END SUBROUTINE CAIN
