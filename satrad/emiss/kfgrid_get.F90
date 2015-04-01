!**** *KFGRID_GET* - GET ESTIMATION FROM KALMAN FILTER GRIDBOX

!     Purpose.
!     --------
!       Get estimation from the Kalman Filter gridbox

!**   Interface.
!     ----------
!        *CALL* *KFGRID_GET (KF, X, Y, H, ESTIM, ESTIM_ERR)

!        Explicit arguments :
!        --------------------
!          KF       - Kalman Filter object (IN)
!          X, Y     - gridbox coordinates (IN)
!          H        - forward operator
!          ESTIM(:) - estimation (OUT)
!          ESTIM_ERR(:.:) - error in estimate (OUT)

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


SUBROUTINE KFGRID_GET (KF, X, Y, H, ESTIM, ESTIM_ERR)

  USE YOMANCS, ONLY: RMDI
  USE MOD_KFGRID
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK

  IMPLICIT NONE

  TYPE (KFGRID_TYPE), INTENT(INOUT) :: KF
  REAL (KIND=JPRB),   INTENT(IN)    :: X, Y
  REAL (KIND=JPRB),   INTENT(IN)    :: H(1:KF%M,1:KF%N)
  REAL (KIND=JPRB),   INTENT(OUT)   :: ESTIM(1:KF%M)
  REAL (KIND=JPRB),   INTENT(OUT)   :: ESTIM_ERR(1:KF%M,1:KF%M)
  INTEGER (KIND=JPIM) :: I, J, K, IX, IY
  REAL (KIND=JPRB) :: TMP(KF%N,KF%M)
  REAL (KIND=JPRB) :: TMP2(KF%N,KF%N)
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('KFGRID_GET',0,ZHOOK_HANDLE)

  IX = NINT(FLOOR((X-KF%MINX)/KF%DX) + 1.0_JPRB)
  IY = NINT(FLOOR((Y-KF%MINY)/KF%DY) + 1.0_JPRB)

  IF (IX<1_JPIM .OR. IX>KF%NX .OR. IY<1_JPIM .OR. IY>KF%NY &
   &  .OR. KF%NOBS(IX,IY) == 0_JPIM) THEN
    ESTIM(1:KF%M) = RMDI
    TMP2(:,:) = KF%Q0(:,:)
  ELSE
    DO I=1,KF%M
      ESTIM(I) = 0.0_JPRB
      DO J=1,KF%N
        ESTIM(I) = ESTIM(I) + H(I,J)*KF%X(IX,IY,J)
      ENDDO
    ENDDO
    TMP2(:,:) = KF%P(IX,IY,:,:)
  ENDIF

  ! Calculate error
  TMP(:,:) = 0.0_JPRB
  DO I=1,KF%M
    DO J=1, KF%N
      DO K=1, KF%N
        TMP(J,I) = TMP(J,I) + TMP2(J,K) * H(I,K)
      ENDDO
    ENDDO
  ENDDO
  ESTIM_ERR(:,:) = 0.0_JPRB
  DO I=1,KF%M
    DO J=1, KF%M
      DO K=1, KF%N
        ESTIM_ERR(I,J) = ESTIM_ERR(I,J) + H(I,K) * TMP(K,J) 
      ENDDO
    ENDDO
  ENDDO

  IF (LHOOK) CALL DR_HOOK('KFGRID_GET',1,ZHOOK_HANDLE)

  RETURN

END SUBROUTINE
