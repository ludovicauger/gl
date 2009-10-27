!**** *KFGRID_GET* - GET ESTIMATION FROM KALMAN FILTER GRIDBOX

!     Purpose.
!     --------
!       Get estimation from the Kalman Filter gridbox

!**   Interface.
!     ----------
!        *CALL* *KFGRID_GET (KF, X, Y, H, ESTIM)

!        Explicit arguments :
!        --------------------
!          KF       - Kalman Filter object (IN)
!          X, Y     - gridbox coordinates (IN)
!          H        - forward operator
!          ESTIM(:) - estimation (OUT)

!        Implicit arguments :
!        --------------------
!          None

!     Method.
!     -------
!       Compute ESTIM = H * x
!
!       REMARK: H must be prepared in the calling
!       subroutine beforehand.

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------

!     Author.
!     -------
!        Blazej KRZEMINSKI  *ECMWF*

!     Modifications.
!     --------------
!        Original : 08-02-10
!
!     ------------------------------------------------------------------


SUBROUTINE KFGRID_GET (KF, X, Y, H, ESTIM)

  USE YOMANCS, ONLY: RMDI
  USE MOD_KFGRID
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK

  IMPLICIT NONE

  TYPE (KFGRID_TYPE), INTENT(INOUT) :: KF
  REAL (KIND=JPRB),   INTENT(IN)    :: X, Y
  REAL (KIND=JPRB),   INTENT(IN)    :: H(1:KF%M,1:KF%N)
  REAL (KIND=JPRB),   INTENT(OUT)   :: ESTIM(1:KF%M)
  INTEGER (KIND=JPIM) :: I, J, IX, IY
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('KFGRID_GET',0,ZHOOK_HANDLE)

  IX = NINT(FLOOR((X-KF%MINX)/KF%DX) + 1.0_JPRB)
  IY = NINT(FLOOR((Y-KF%MINY)/KF%DY) + 1.0_JPRB)
  IF (IX<1_JPIM .OR. IX>KF%NX .OR. IY<1_JPIM .OR. IY>KF%NY) THEN
    ESTIM(1:KF%M) = RMDI
  ELSE IF (KF%NOBS(IX,IY) == 0_JPIM) THEN
    ESTIM(1:KF%M) = RMDI
  ELSE
    DO I=1,KF%M
      ESTIM(I) = 0.0_JPRB
      DO J=1,KF%N
        ESTIM(I) = ESTIM(I) + H(I,J)*KF%X(IX,IY,J)
      ENDDO
    ENDDO
  ENDIF

  IF (LHOOK) CALL DR_HOOK('KFGRID_GET',1,ZHOOK_HANDLE)

  RETURN

END SUBROUTINE
