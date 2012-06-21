SUBROUTINE CAININAD_HELPER(PVAZG,KSCALE)

!     Purpose.
!     --------
!       Inverse adjoint canonical injection.
!
!     Explicit arguments :
!     --------------------
!       PVAZG  : CONTROL VARIABLE (INPUT)
!       KSCALE : Wavelet scale if wavelet Jb, otherwise zero (INPUT)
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
USE YOMSP   , ONLY: SPA3, SPA2
USE YEMSP   , ONLY: SPA1
USE YOMTVRAD, ONLY: TOVSCVX
USE YOMDIMO , ONLY: NOBTOV
USE YOMCVA  , ONLY: NVA3D, NVA2D, NVATOVV, SCALP_DV
USE YEMCVA  , ONLY: NVA1D
USE CONTROL_VECTORS

IMPLICIT NONE

TYPE(control_vector), INTENT(IN) :: PVAZG
INTEGER_M, INTENT(IN) :: KSCALE
REAL_B :: ZMULM(NSPEC2)
INTEGER_M :: jm, jn, im, js, jl, jf, len, jnm, ii
LOGICAL LL2DIMO

!     ------------------------------------------------------------------

IF (KSCALE/=0) CALL ABOR1('Jb wavelet not implemented yet.')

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
  DO jf=1,NS2D
    IF (NVA2D(jf)==1) THEN
      DO js=1,NSPEC2
        ii=ii+1
        SPA2(js,jf) = PVAZG%data(ii) * SCALP_DV%data(ii) * zmulm(js)
      ENDDO
    ELSEIF (LL2DIMO) THEN
      SPA2(:,jf) = _ZERO_
    ENDIF
  ENDDO
ENDIF
! 3D fields
! ---------
DO jf=1,NS3D
  IF (NVA3D(jf)==1) THEN
    DO js=1,NSPEC2
      DO jl=1,NFLEVL
        ii=ii+1
        SPA3(jl,js,jf) = PVAZG%data(ii) * SCALP_DV%data(ii) * zmulm(js)
      ENDDO
    ENDDO
  ELSEIF (LL2DIMO) THEN
    SPA3(:,:,jf) = _ZERO_
  ENDIF
ENDDO
IF (ii/=PVAZG%end_ic .AND. .NOT.ll2dimo) &
  & CALL ABOR1('CAININAD: initial condition wrong length')

! TOVS control variable
! ---------------------
IF (PVAZG%ltovscv) THEN
  ii=PVAZG%bgn_tv-1
  DO jf=1,NVATOVV
    DO js=1,NOBTOV
      ii=ii+1
      TOVSCVX(js,jf)=PVAZG%data(ii)
    ENDDO
  ENDDO
  IF (ii/=PVAZG%end_tv) &
    &  CALL ABOR1('CAININAD: TOVS control variable wrong length')
ENDIF

! MEAN WIND (LAM)
! ---------------
IF (PVAZG%lam1d) THEN
  ii=PVAZG%bgn_la-1
  DO jf=1,2
    DO jl=1,NFLEVL
      IF (NVA1D(jf,jl)==1) THEN
        ii=ii+1
        SPA1(jl,jf) = PVAZG%data(ii) * SCALP_DV%data(ii)
      ENDIF
    ENDDO
  ENDDO
  IF (ii/=PVAZG%end_la) &
    &  CALL ABOR1('CAININAD: LAM control variable wrong length')
ELSEIF (LELAM .AND. LL2DIMO) THEN
  SPA1(:,:) = _ZERO_
ENDIF

! Set imaginary coef for m=0 to zero.
IF (MYSETW == NPROCM(0)) THEN
  IF (LELAM) THEN
    DO JNM=1,2*(NSMAX+1)
      SPA2(NESPZERO(JNM),:)=_ZERO_
    ENDDO
    DO JNM=1,2*(NSMAX+1)
      SPA3(:,NESPZERO(JNM),:)=_ZERO_
    ENDDO
!  ELSE
!    DO jn=0,NSMAX
!      SPA2(NSPZERO(jn),:)=_ZERO_
!    ENDDO
!    DO jn=0,NSMAX
!      SPA3(:,NSPZERO(jn),:)=_ZERO_
!    ENDDO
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

RETURN
END SUBROUTINE CAININAD_HELPER
