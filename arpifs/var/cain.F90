SUBROUTINE CAIN(PVAZX)

!     Purpose.
!     --------
!       Canonical injection.
!
!     Explicit arguments :
!     --------------------
!       PVAZX  : CONTROL VARIABLE (INPUT)
!
!     Author.
!     -------
!       Y.Tremolet (from Mike Fisher's CAIN_SCALE_HELPER)
!
!     Modifications.
!     --------------
!        Original : 2002-08-05
!     C.Fischer   03-04-02 Aladin spectral treatment added.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM  , ONLY: NSMAX, NS3D, NS2D, NFLEVL, NSPEC2, NUMP
USE YOMCT0  , ONLY: NCONF, LELAM
USE YOMMP   , ONLY: MYSETW, NPROCM, NPSP
USE YOMLAP  , ONLY: NSPZERO, MYMS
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

TYPE(control_vector), INTENT(INOUT) :: PVAZX

INTEGER_M :: jl, js, jn, jf, jnm, ii, im
LOGICAL :: LL2DIMO

!     ------------------------------------------------------------------
CALL GSTATS(657,0)

!     2.1   ADJOINT OF CAINAD IF SCALP=0.
!           -----------------------------
IF (NCONF/100 /= 1.AND.NCONF /= 801) THEN
  WHERE (SCALP_DV%data==_ZERO_) PVAZX%data=_ZERO_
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
      SPA2(js,jf)=PVAZX%initcv(ii)
    ENDDO
  ENDDO
  IF (LL2DIMO) THEN
    DO jf=NVA2D+1,NS2D
      SPA2(:,jf)=_ZERO_
    ENDDO
  ENDIF
ENDIF
! 3D fields
! ---------
DO jf=1,NVA3SP
  DO js=1,NSPEC2
    DO jl=1,NFLEVL
      ii=ii+1
      SPA3(jl,js,jf)=PVAZX%initcv(ii)
    ENDDO
  ENDDO
ENDDO
IF (NVA3GP>0) CALL ABOR1('CAIN: NVA3GP>0')
IF (LL2DIMO) THEN
  DO jf=NVA3SP+1,NS3D
    SPA3(:,:,jf)=_ZERO_
  ENDDO
ENDIF
IF (ii/=SIZE(PVAZX%initcv) .AND. .NOT.ll2dimo) &
  & CALL ABOR1('CAIN: initial condition wrong length')

! Model error
! -----------
IF (PVAZX%lmoderr) THEN
  SPMODERR=PVAZX%moderr(:)
ENDIF

! TOVS control variable
! ---------------------
IF (PVAZX%ltovscv) THEN
  ii=0
  DO jf=1,NVATOVV
    DO js=1,NOBTOV
      ii=ii+1
      TOVSCVX(js,jf)=PVAZX%tovscv(ii)
    ENDDO
  ENDDO
  IF (ii/=SIZE(PVAZX%tovscv)) &
    & CALL ABOR1('CAIN: TOVS control variable wrong length')
ENDIF

! MEAN WIND (LAM)
! ---------------
IF (PVAZX%lam1d) THEN
  ii=0
  DO jf=1,NVA1D
    DO jl=1,NFLEVL
      ii=ii+1
      SPA1(jl,jf)=PVAZX%lamcv(ii)
    ENDDO
  ENDDO
  IF (ii/=SIZE(PVAZX%lamcv)) &
    & CALL ABOR1('CAIN: LAM control variable wrong length')
ELSEIF (LELAM .AND. LL2DIMO) THEN
  SPA1(:,:)=_ZERO_
ENDIF

! Parameter estimation
! --------------------
DO ii=1,PVAZX%NPARA
  ESTPARAM(ii)=PVAZX%PARAMS(ii)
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
END SUBROUTINE CAIN
