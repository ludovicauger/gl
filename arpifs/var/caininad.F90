SUBROUTINE CAININAD(PVAZG)

!     Purpose.
!     --------
!       Inverse adjoint canonical injection.
!
!     Explicit arguments :
!     --------------------
!       PVAZG  : CONTROL VARIABLE (INPUT)
!
!     Author.
!     -------
!       Y.Tremolet (from CAININAD_SCALE_HELPER)
!
!     Modifications.
!     --------------
!        Original : 2002-08-05
!     C.Fischer   03-04-02 Aladin spectral treatment added.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM  , ONLY: NSMAX, NSPEC2, NS3D, NS2D, NFLEVL, NUMP
USE YOMCT0  , ONLY: NCONF, LELAM
USE YOMMP   , ONLY: MYSETW, NPROCM, NPSP
USE YOMLAP  , ONLY: NSPZERO, NASM0, MYMS
USE YEMLAP  , ONLY: NESPZERO, NESM0
USE YOMSP   , ONLY: SPA3, SPA2, SPA1
USE YOMTVRAD, ONLY: TOVSCVX
USE YOMDIMO , ONLY: NOBTOV
USE YOMCVA  , ONLY: NVA3SP, NVA3GP, NVA2D, NVATOVV, SCALP_DV
USE YEMCVA  , ONLY: NVA1D
USE MODEL_ERROR, ONLY: SPMODERR
USE ESTIM_PARAM, ONLY: ESTPARAM
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS

IMPLICIT NONE

TYPE(control_vector), INTENT(IN) :: PVAZG

REAL_B :: ZMULM(NSPEC2)
INTEGER_M :: jm, jn, im, js, jl, jf, len, jnm, ii
LOGICAL LL2DIMO

!     ------------------------------------------------------------------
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
  zmulm(:) = _ONE_
ELSE
  zmulm(:) = _HALF_
  IF (MYSETW == NPROCM(0)) THEN
    DO jn=0,NSMAX
      zmulm(NASM0(0)+2*jn  ) = _ONE_  ! Real part
      zmulm(NASM0(0)+2*jn+1) = _ZERO_ ! Imaginary part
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
      SPA2(js,jf) = PVAZG%initcv(ii) * SCALP_DV%initcv(ii) * zmulm(js)
    ENDDO
  ENDDO
  IF (LL2DIMO) THEN
    DO jf=NVA2D+1,NS2D
      SPA2(:,jf) = _ZERO_
    ENDDO
  ENDIF
ENDIF
! 3D fields
! ---------
DO jf=1,NVA3SP
  DO js=1,NSPEC2
    DO jl=1,NFLEVL
      ii=ii+1
      SPA3(jl,js,jf) = PVAZG%initcv(ii) * SCALP_DV%initcv(ii) * zmulm(js)
    ENDDO
  ENDDO
ENDDO
IF (NVA3GP>0) CALL ABOR1('CAININAD: NVA3GP>0')
IF (LL2DIMO) THEN
  DO jf=NVA3SP+1,NS3D
    SPA3(:,:,jf) = _ZERO_
  ENDDO
ENDIF
IF (ii/=SIZE(PVAZG%initcv) .AND. .NOT.ll2dimo) &
  & CALL ABOR1('CAININAD: initial condition wrong length')

! Model error
! -----------
IF (PVAZG%lmoderr) THEN
  SPMODERR=PVAZG%moderr(:)
ENDIF

! TOVS control variable
! ---------------------
IF (PVAZG%ltovscv) THEN
  ii=0
  DO jf=1,NVATOVV
    DO js=1,NOBTOV
      ii=ii+1
      TOVSCVX(js,jf)=PVAZG%tovscv(ii)
    ENDDO
  ENDDO
  IF (ii/=SIZE(PVAZG%tovscv)) &
    & CALL ABOR1('CAININAD: TOVS control variable wrong length')
ENDIF

! MEAN WIND (LAM)
! ---------------
IF (PVAZG%lam1d) THEN
  ii=0
  DO jf=1,NVA1D
    DO jl=1,NFLEVL
      ii=ii+1
      SPA1(jl,jf) = PVAZG%lamcv(ii) * SCALP_DV%lamcv(ii)
    ENDDO
  ENDDO
  IF (ii/=SIZE(PVAZG%lamcv)) &
    & CALL ABOR1('CAININAD: LAM control variable wrong length')
ELSEIF (LELAM .AND. LL2DIMO) THEN
  SPA1(:,:) = _ZERO_
ENDIF

! Parameter estimation
! --------------------
DO ii=1,PVAZG%NPARA
  ESTPARAM(ii)=PVAZG%PARAMS(ii)
ENDDO

! Set imaginary coef for m=0 to zero.
IF (MYSETW == NPROCM(0)) THEN
  IF (LELAM) THEN
    DO JNM=1,2*(NSMAX+1)
      SPA2(NESPZERO(JNM),:)=_ZERO_
    ENDDO
    DO JNM=1,2*(NSMAX+1)
      SPA3(:,NESPZERO(JNM),:)=_ZERO_
    ENDDO
  ELSE
    DO jn=0,NSMAX
      SPA2(NSPZERO(jn),:)=_ZERO_
    ENDDO
    DO jn=0,NSMAX
      SPA3(:,NSPZERO(jn),:)=_ZERO_
    ENDDO
  ENDIF
ENDIF

! Set imaginary coef for n=0 to zero.
IF (LELAM) THEN
  DO JNM=1,NUMP
    IM=MYMS(JNM)
    SPA2(NESM0(IM)+1,:)=_ZERO_
    SPA2(NESM0(IM)+3,:)=_ZERO_
  ENDDO 
  DO JNM=1,NUMP
    IM=MYMS(JNM)
    SPA3(:,NESM0(IM)+1,:)=_ZERO_
    SPA3(:,NESM0(IM)+3,:)=_ZERO_
  ENDDO
ENDIF

CALL GSTATS(657,1)

RETURN
END SUBROUTINE CAININAD
