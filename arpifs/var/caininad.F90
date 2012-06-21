SUBROUTINE CAININAD(YDVAZG)

!     Purpose.
!     --------
!       Inverse adjoint canonical injection.

!     Explicit arguments :
!     --------------------
!       YDVAZG  : CONTROL VARIABLE (INPUT)

!     Author.
!     -------
!       Y.Tremolet (from CAININAD_SCALE_HELPER)

!     Modifications.
!     --------------
!        Original : 2002-08-05
!     C.Fischer   03-04-02 Aladin spectral treatment added.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM  , ONLY: NSMAX, NSPEC2, NS3D, NS2D, NFLEVL, NUMP
USE YOMCT0  , ONLY: NCONF, LELAM
USE YOMMP   , ONLY: MYSETW, NPROCM, NPSP
USE YOMLAP  , ONLY: NSPZERO, NASM0, MYMS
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

TYPE(CONTROL_VECTOR),INTENT(IN)    :: YDVAZG 
REAL(KIND=JPRB) :: ZMULM(NSPEC2)
INTEGER(KIND=JPIM) ::  jn, im, js, jl, jf, jnm, ii
LOGICAL :: LL2DIMO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAININAD',0,ZHOOK_HANDLE)
CALL GSTATS(657,0)

!     1.2   PARTICULAR CASE FOR 2D MODELS
!           -----------------------------
IF(NCONF/100 == 2.OR.NCONF/10 == 42.OR.NCONF/10 == 52)THEN
  LL2DIMO=.TRUE.
ELSE
  LL2DIMO=.FALSE.
ENDIF

IF (LELAM) THEN
! LAM case - no filtering of coefficients
  zmulm(:) = 1.0_JPRB
ELSE
  zmulm(:) = 0.5_JPRB
  IF (MYSETW == NPROCM(0)) THEN
    DO jn=0,NSMAX
      zmulm(NASM0(0)+2*jn  ) = 1.0_JPRB  ! Real part
      zmulm(NASM0(0)+2*jn+1) = 0.0_JPRB ! Imaginary part
    ENDDO
  ENDIF
ENDIF

! 2D fields
! ---------
ii=0
IF (NPSP==1) THEN
  DO jf=1,NVA2D
    DO js=1,NSPEC2
      ii=ii+1
      SPA2(js,jf) = YDVAZG%initcv(ii) * YSCALP%initcv(ii) * zmulm(js)
    ENDDO
  ENDDO
  IF (LL2DIMO) THEN
    DO jf=NVA2D+1,NS2D
      SPA2(:,jf) = 0.0_JPRB
    ENDDO
  ENDIF
ENDIF
! 3D fields
! ---------
DO jf=1,NVA3SP
  DO js=1,NSPEC2
    DO jl=1,NFLEVL
      ii=ii+1
      SPA3(jl,js,jf) = YDVAZG%initcv(ii) * YSCALP%initcv(ii) * zmulm(js)
    ENDDO
  ENDDO
ENDDO
IF (NVA3GP>0) CALL ABOR1('CAININAD: NVA3GP>0')
IF (LL2DIMO) THEN
  DO jf=NVA3SP+1,NS3D
    SPA3(:,:,jf) = 0.0_JPRB
  ENDDO
ENDIF
IF (ii/=SIZE(YDVAZG%initcv) .AND. .NOT.ll2dimo) &
 & CALL ABOR1('CAININAD: initial condition wrong length')  

! Model error
! -----------
IF (YDVAZG%lmoderr) THEN
  SPMODERR=YDVAZG%moderr(:)
ENDIF

! TOVS control variable
! ---------------------
IF (YDVAZG%ltovscv) THEN
  ii=0
  DO jf=1,NVATOVV
    DO js=1,NOBTOV
      ii=ii+1
      TOVSCVX(js,jf)=YDVAZG%tovscv(ii)
    ENDDO
  ENDDO
  IF (ii/=SIZE(YDVAZG%tovscv)) &
   & CALL ABOR1('CAININAD: TOVS control variable wrong length')  
ENDIF

! MEAN WIND (LAM)
! ---------------
IF (YDVAZG%lam1d) THEN
  ii=0
  DO jf=1,NVA1D
    DO jl=1,NFLEVL
      ii=ii+1
      SPA1(jl,jf) = YDVAZG%lamcv(ii) * YSCALP%lamcv(ii)
    ENDDO
  ENDDO
  IF (ii/=SIZE(YDVAZG%lamcv)) &
   & CALL ABOR1('CAININAD: LAM control variable wrong length')  
ELSEIF (LELAM .AND. LL2DIMO) THEN
  SPA1(:,:) = 0.0_JPRB
ENDIF

! Parameter estimation
! --------------------
DO ii=1,YDVAZG%NPARA
  ESTPARAM(ii)=YDVAZG%PARAMS(ii)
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

IF (LHOOK) CALL DR_HOOK('CAININAD',1,ZHOOK_HANDLE)
END SUBROUTINE CAININAD
