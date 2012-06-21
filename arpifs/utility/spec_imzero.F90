SUBROUTINE SPEC_IMZERO(YDSP)

!   Purpose.
!   --------
!     Set/check imaginary coef M=0 to 0.
!
!   Author.
!   -------
!     Y. Tremolet
!
!   Modifications.
!   --------------
!     Original   08-Jul-2005
!     L. Auger   08-Jul-2005 add ALADIN case
! ------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE YOMCT0  , ONLY: LELAM
USE SPECTRAL_FIELDS

IMPLICIT NONE
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP

INTEGER(KIND=JPIM) :: jf,jn,jl,ii
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPEC_IMZERO',0,ZHOOK_HANDLE)

IF ((.NOT. LELAM) .AND. (YDSP%nasm0(0)>0) )THEN
  DO jn=0,YDSP%NSMAX
    ii=YDSP%nasm0(0)+1+2*jn
    DO jf=1,YDSP%ns2d
      YDSP%SP2D(ii,jf)=0.0_JPRB
    ENDDO
    DO jf=1,YDSP%ns3d
      DO jl=1,YDSP%nflevl
        YDSP%SP3D(jl,ii,jf)=0.0_JPRB
      ENDDO
    ENDDO
  ENDDO

! Set div, vor mean value to zero.
  IF (ASSOCIATED(YDSP%DIV)) YDSP%DIV(:,YDSP%nasm0(0))=0.0_JPRB
  IF (ASSOCIATED(YDSP%VOR)) YDSP%VOR(:,YDSP%nasm0(0))=0.0_JPRB
ENDIF


!Only that for LELAM case, as it is done in previous cycles
IF ((LELAM).AND.(YDSP%nesm0(0)>0)) THEN
  IF (ASSOCIATED(YDSP%DIV)) YDSP%DIV(:,YDSP%nesm0(0))=0.0_JPRB
  IF (ASSOCIATED(YDSP%VOR)) YDSP%VOR(:,YDSP%nesm0(0))=0.0_JPRB
ENDIF

IF (LHOOK) CALL DR_HOOK('SPEC_IMZERO',1,ZHOOK_HANDLE)
END SUBROUTINE SPEC_IMZERO
