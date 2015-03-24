SUBROUTINE CALC_RECF_ALPHA(PSIGMA,KNORDER,PALPHA)

!**** *CALC_RECF_ALPHA*

!     PURPOSE.
!     --------
! calculate alpha value for homogeneous high order recursive filters

!     INTERFACE.
!     ----------
!       CALL CALC_RECF_ALPHA(RF_LENGTHSCALE,KNORDER,PALPHA)

!     METHOD.
!     -------
!     from Purser et.al. MWR 2003 Part I

!     EXTERNALS.
!     ----------
!     ABOR1
!     Uses LAPACK: DPOTRF, SPOTRF

!     AUTHORS.
!     --------
!     Y. MICHEL - 2007 (WRF), 2012 (ARPEGE/IFS)

!     MODIFICATIONS.
!     --------------
!     F. Vana  05-Mar-2015  Support for single precision
!
!-------------------------------------------------------------------------------

  USE PARKIND1  ,ONLY : JPRD, JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  
  IMPLICIT NONE

  REAL(KIND=JPRB),   INTENT(IN)   :: PSIGMA        ! NON-DIM. R.F. LENGTHSCALE.
  INTEGER(KIND=JPIM),INTENT(IN)   :: KNORDER
  REAL(KIND=JPRB),   INTENT(OUT)  :: PALPHA(:)           ! RF ALPHA FACTOR

  INTEGER(KIND=JPIM),PARAMETER  :: I_N_GRID = 100            ! GRID DIMENSION
  REAL(KIND=JPRB)      :: Z_BETA
  INTEGER(KIND=JPIM)   :: JI,JJ,JK,JN                 ! LOOP COUNTERS
  INTEGER (KIND=JPIM)  :: INFO_LAPACK

  REAL(KIND=JPRB), DIMENSION(1:KNORDER,1:KNORDER) :: ZB                             ! B COEFFICIENT IN DN 
  REAL(KIND=JPRB), DIMENSION(1:KNORDER)             :: ZSUMB                          ! 
  REAL(KIND=JPRB), DIMENSION(1:I_N_GRID,1:I_N_GRID)   :: ZMATA, ZMATK, ZMATDNSTAR, ZMATKN  ! DIFFERENTIAL OPERATORS
  REAL(KIND=JPRB) :: FCGENERALIZED_GAMMA

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

  IF (LHOOK) CALL DR_HOOK('CALC_RECF_ALPHA',0,ZHOOK_HANDLE)

  !-------------------------------------------------------------------------
  ! 1.1 INITIALIZE B COEFFICIENTS
  !-------------------------------------------------------------------------
  ZB(:,:)=0.0_JPRB
  DO JJ=1,KNORDER
     ZB(1,JJ)=2.0*FCGENERALIZED_GAMMA(REAL(JJ+1,JPRB))**2/((JJ**2)*FCGENERALIZED_GAMMA(REAL(2*JJ+1,JPRB)))
     ZB(JJ,JJ)=1.0_JPRB
     DO JI=2,(JJ-1)
        DO JK=1,(JJ+1-JI)
           ZB(JI,JJ)=ZB(JI,JJ)+ZB(1,JK)*ZB(JI-1,JJ-JK)
        ENDDO
     ENDDO
  ENDDO

  !-------------------------------------------------------------------------
  ! 1.2 INITIALIZE DIFFERENTIAL OPERATOR K
  !-------------------------------------------------------------------------
  ZMATK(:,:)=0.0_JPRB
  DO JI=1,I_N_GRID
     ZMATK(JI,JI)=2.0_JPRB
  ENDDO
  DO JI=1,(I_N_GRID-1)
     ZMATK(JI,JI+1)=-1.0_JPRB
  ENDDO
  DO JI=2,I_N_GRID
     ZMATK(JI,JI-1)=-1.0_JPRB
  ENDDO

  !-------------------------------------------------------------------------
  ! 2.1 COMPUTE ZMATDNSTAR DIFFERENTIAL OPERATOR
  !-------------------------------------------------------------------------  
  ZSUMB(:) = 0.0_JPRB
  ZMATDNSTAR(:,:)=0.0_JPRB
  DO JI=1,I_N_GRID
     ZMATDNSTAR(JI,JI)=1.0_JPRB
  ENDDO
  ZMATKN(:,:)=ZMATK(:,:)
  DO JN=1,KNORDER
     DO JJ=1,JN
        ZSUMB(JN)=ZSUMB(JN)+ZB(JJ,JN)/FCGENERALIZED_GAMMA(REAL(JJ+1,JPRB))*(0.5_JPRB*PSIGMA**2)**JJ
     ENDDO
     ZMATDNSTAR(:,:)=ZMATDNSTAR(:,:)+ZSUMB(JN)*ZMATKN(:,:)
     ZMATKN=MATMUL(ZMATKN,ZMATK)
  ENDDO

  !-------------------------------------------------------------------------
  ! 2.2: CHOLESKI ALGORITHM TO COMPUTE A - USE LAPACK ROUTINE DPOTRF
  !-------------------------------------------------------------------------   
  ZMATA(:,:)=ZMATDNSTAR(:,:)
  IF (JPRB == JPRD) THEN
    CALL DPOTRF('L', I_N_GRID, ZMATA, I_N_GRID, INFO_LAPACK )
  ELSE
    CALL SPOTRF('L', I_N_GRID, ZMATA, I_N_GRID, INFO_LAPACK )
  ENDIF
  IF (.NOT.(INFO_LAPACK==0)) THEN
     CALL ABOR1 ('FAILURE OF DPOTRF IN CALC_RECF_ALPHA')
  ENDIF

  !-------------------------------------------------------------------------
  ! 2.4: COMPUTE ALPHA VALUES FROM A, THE LOWER TRIANGULAR MATRIX DN=A A**T
  !-------------------------------------------------------------------------  
  Z_BETA=1.0_JPRB/ZMATA(I_N_GRID-KNORDER,I_N_GRID-KNORDER)
  DO JJ=1,KNORDER
     PALPHA(JJ)=-Z_BETA*ZMATA(I_N_GRID-KNORDER,I_N_GRID-KNORDER-JJ)
  ENDDO

  IF (LHOOK) CALL DR_HOOK('CALC_RECF_ALPHA',1,ZHOOK_HANDLE)

END SUBROUTINE CALC_RECF_ALPHA
