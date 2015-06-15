!  Differentiation of kernel_pbp in reverse (adjoint) mode:
!   gradient, with respect to input variables: pbetal
!   of linear combination of output variables: pbetal pbp

SUBROUTINE KERNEL_PBP_AD(KIS, PPSL, PBETAL, PBETALB, PXPL, PBP, PBPB)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE RT6SVALUES, ONLY: KNT, KNANG, KMU, ZEPS

IMPLICIT NONE

!****KERNEL*** COMPUTES THE VALUES OF LEGENDRE POLYNOMIALS USED IN THE 
!              SUCCESSIVE ORDER OF SCATTERING METHOD.

!     INTERFACE
!     ---------
! KERNEL IS CALLED BY OS

!     INPUTS
!     ------
! kIS                  : LEGENDRE COEFFICIENT
! PRM(-KMU:KMU)       : GAUSSIAN ANGLES FOR THE ZENITH
! PBETAL(KNT,KNANG+1) : COEFFICIENTS OF LEGENDRE POLYNOM

!     OUTPUTS
!     -------
! PXPL(-KMU:KMU)          :
! PBP(KNT,0:KMU,-KMU:KMU) :

!     EXTERNALS.
!     ----------

!     MODIFICATIONS.
!     -------------

!     SOURCE
!     ------
! ADAPTED FROM KERNEL.f FROM ORIGINAL 6S CODE, SEE VERMOTE ET AL. (1997)

!     MODEL PARAMETERS
!     ----------------
!--------------------------------------------------------------------------------------
  INTEGER(KIND=JPIM), INTENT(IN) :: KIS
  REAL(KIND=JPRB), INTENT(IN) :: PBETAL(0:KNT, 0:KNANG)
  REAL(KIND=JPRB), INTENT(INOUT) :: PBETALB(0:KNT, 0:KNANG)
  REAL(KIND=JPRB), INTENT(IN) :: PPSL(0:KNANG, -1:KNANG, -KMU:KMU)
  REAL(KIND=JPRB), INTENT(INOUT) :: PXPL(-KMU:KMU)
  REAL(KIND=JPRB), INTENT(INOUT) :: PBP(0:KNT, 0:KMU, -KMU:KMU)
  REAL(KIND=JPRB), INTENT(INOUT) :: PBPB(0:KNT, 0:KMU, -KMU:KMU)
! LOCAL VARIABLES
! ---------------
  INTEGER(KIND=JPIM) :: J, JJ, JJJ, JLEV
  REAL(KIND=JPRB) :: ZSBP, ZBT
  REAL(KIND=JPRB) :: ZSBPB, ZBTB
  LOGICAL, DIMENSION(0:KNT, 0:KMU, -KMU:KMU) :: LL_MASK
  LOGICAL, DIMENSION(0:KNT, 0:KMU, -KMU:KMU) :: LL_MASK0
  INTRINSIC ABS
  REAL(KIND=JPRB) :: Z_ABS1(0:KNT, 0:KMU, -KMU:KMU)

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!#include "popreal8array.intfb.h"
!#include "pushreal8array.intfb.h"

  IF (LHOOK) CALL DR_HOOK('KERNEL_PBP_AD',0,ZHOOK_HANDLE)

  CALL PUSHREAL8ARRAY(PBP, 27*26*51)

! INITIALIZATION OF VARIABLES
! ---------------------------

  PBP(:, :, :) = 0.0_JPRB
  DO JLEV=0,KNT
    DO J=0,KMU
      DO JJ=-KMU,KMU
        ZSBP = 0.0_JPRB
        DO JJJ=KIS,KNANG
          ZBT = PBETAL(JLEV, JJJ)
          ZSBP = ZSBP + PPSL(KIS, JJJ, J)*PPSL(KIS, JJJ, JJ)*ZBT
        ENDDO
        PBP(JLEV, J, JJ) = ZSBP
      ENDDO
    ENDDO
  ENDDO
  LL_MASK(:, :, :) = PBP(:, :, :)  >=  0.0
  WHERE (LL_MASK(:, :, :)) 
    Z_ABS1 = PBP(:, :, :)
  ELSEWHERE
    Z_ABS1 = -PBP(:, :, :)
  ENDWHERE
  LL_MASK0 = Z_ABS1  <   ZEPS
  WHERE (LL_MASK0) PBPB(:, :, :) = 0._JPRB
  DO JLEV=KNT,0,-1
    DO J=KMU,0,-1
      DO JJ=KMU,-KMU,-1
        ZSBPB = PBPB(JLEV, J, JJ)
        PBPB(JLEV, J, JJ) = 0._JPRB
        DO JJJ=KNANG,KIS,-1
          ZBTB = PPSL(KIS, JJJ, JJ)*PPSL(KIS, JJJ, J)*ZSBPB
          PBETALB(JLEV, JJJ) = PBETALB(JLEV, JJJ) + ZBTB
        ENDDO
      ENDDO
    ENDDO
  ENDDO
  CALL POPREAL8ARRAY(PBP, 27*26*51)

  IF (LHOOK) CALL DR_HOOK('KERNEL_PBP_AD',1,ZHOOK_HANDLE)

END SUBROUTINE KERNEL_PBP_AD
