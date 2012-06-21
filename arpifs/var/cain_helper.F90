SUBROUTINE CAIN_HELPER(PVAZX,KSCALE)

!     Purpose.
!     --------
!       Canonical injection.
!
!     Explicit arguments :
!     --------------------
!       PVAZX  : CONTROL VARIABLE (INPUT)
!       KSCALE : Wavelet scale, or zero if wavelet Jb is not used.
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
USE YOMSP   , ONLY: SPA3, SPA2
USE YEMSP   , ONLY: SPA1
USE YOMTVRAD, ONLY: TOVSCVX
USE YOMDIMO , ONLY: NOBTOV
USE YOMCVA  , ONLY: NVA3D, NVA2D, NVATOVV, SCALP_DV
USE YEMCVA  , ONLY: NVA1D
USE CONTROL_VECTORS

IMPLICIT NONE

TYPE(control_vector), INTENT(INOUT) :: PVAZX
INTEGER_M, INTENT(IN) :: KSCALE
INTEGER_M :: jl, js, jn, jf, jnm, ii, im
LOGICAL :: LL2DIMO

!     ------------------------------------------------------------------

IF (KSCALE/=0) CALL ABOR1('Jb wavelet not implemented yet.')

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
  DO jf=1,NS2D
    IF (NVA2D(jf)==1) THEN
      DO js=1,NSPEC2
        ii=ii+1
        SPA2(js,jf)=PVAZX%data(ii)
      ENDDO
    ELSEIF (LL2DIMO) THEN
      SPA2(:,jf)=_ZERO_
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
        SPA3(jl,js,jf)=PVAZX%data(ii)
      ENDDO
    ENDDO
  ELSEIF (LL2DIMO) THEN
    SPA3(:,:,jf)=_ZERO_
  ENDIF
ENDDO
IF (ii/=PVAZX%end_ic .AND. .NOT.ll2dimo) &
  & CALL ABOR1('CAIN: initial condition wrong length')

! TOVS control variable
! ---------------------
IF (PVAZX%ltovscv) THEN
  ii=PVAZX%bgn_tv-1
  DO jf=1,NVATOVV
    DO js=1,NOBTOV
      ii=ii+1
      TOVSCVX(js,jf)=PVAZX%data(ii)
    ENDDO
  ENDDO
  IF (ii/=PVAZX%end_tv) CALL ABOR1('CAIN: TOVS control variable wrong length')
ENDIF

! MEAN WIND (LAM)
! ---------------
IF (PVAZX%lam1d) THEN
  ii=PVAZX%bgn_la-1
  DO jf=1,2
    DO jl=1,NFLEVL
      IF (NVA1D(jf,jl)==1) THEN
        ii=ii+1
        SPA1(jl,jf)=PVAZX%data(ii)
      ENDIF
    ENDDO
  ENDDO
  IF (ii/=PVAZX%end_la) CALL ABOR1('CAIN: LAM control variable wrong length')
ELSEIF (LELAM .AND. LL2DIMO) THEN
  SPA1(:,:)=_ZERO_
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

RETURN
END SUBROUTINE CAIN_HELPER
