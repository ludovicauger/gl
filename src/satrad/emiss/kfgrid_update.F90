!**** *KFGRID_UPDATE* - UPDATE KALMAN FILTER GRIDBOX WITH OBSERVATION

!     Purpose.
!     --------
!       Update Kalman Filter state with observation, at gridbox (X,Y)

!**   Interface.
!     ----------
!        *CALL* *KFGRID_UPDATE (KF, X, Y, H, OBS)

!        Explicit arguments :
!        --------------------
!          KF       - Kalman Filter Grid object (INOUT)
!          X,Y      - gridbox coordinates (IN)
!          H        - forward operator (IN)
!          OBS      - observation vector (IN)

!        Implicit arguments :
!        --------------------
!          None

!     Method.
!     -------
!       Implementation of Predict/Update phases of Simple Linear Kalman Filter
!       (see satrad/emiss/emiskf_prep_h.F90 for an example)
!         REMARK: not thread-safe; two observations simultaneously updating the
!       same gridbox would cause problems!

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


SUBROUTINE KFGRID_UPDATE (KF, X, Y, H, OBS)


  USE PARKIND1, ONLY: JPIM, JPRB
  USE YOMANCS, ONLY: RMDI
  USE MOD_KFGRID

  IMPLICIT NONE

  TYPE (KFGRID_TYPE), INTENT(INOUT) :: KF
  REAL (KIND=JPRB), INTENT(IN)      :: X, Y
  REAL (KIND=JPRB), INTENT(IN)      :: H (1:KF%M,1:KF%N)
  REAL (KIND=JPRB), INTENT(IN)      :: OBS(1:KF%M)

  INTEGER (KIND=JPIM) :: I,J,K,M,N,IX,IY
  REAL (KIND=JPRB)    :: S
  REAL (KIND=JPRB), ALLOCATABLE :: GAIN (:,:)
  REAL (KIND=JPRB), ALLOCATABLE :: TMP  (:,:)
  REAL (KIND=JPRB), ALLOCATABLE :: TMQ  (:,:)

  M = KF% M
  N = KF% N

  IX = NINT(FLOOR((X-KF%MINX)/KF%DX) + 1.0_JPRB)
  IY = NINT(FLOOR((Y-KF%MINY)/KF%DY) + 1.0_JPRB)
  IF (IX<1 .OR. IX>KF%NX .OR. IY<1 .OR. IY>KF%NY) THEN
    RETURN
  ENDIF

  ALLOCATE (GAIN (N,M))
  ALLOCATE (TMP (MAX(M,N),MAX(M,N)))
  ALLOCATE (TMQ (MAX(M,N),MAX(M,N)))


  !(Predict.1) project the state ahead x = Ax (here A=I, skip) ------
  !
  !   (i.e. next state prediction = previous state (we assume persistence)
  !    - not very general KF implementation, but so far KFGRID is used only for
  !    estimating surface emissivities for which such assumption seems reasonable.
  !    TODO: add support for time-transition operator A if necessary)


  !(Predict.2) project the covariance ahead: P = APA'+Q = P+Q -------


  IF (KF%NOBS(IX,IY) == 0) THEN
    !first observation - cold start
    KF% P(IX,IY,1:N,1:N) = KF%P(IX,IY,1:N,1:N) + KF%Q0(1:N,1:N)
  ELSE
    KF% P(IX,IY,1:N,1:N) = KF%P(IX,IY,1:N,1:N) + KF%Q(1:N,1:N)
  ENDIF


  !(Update.1) compute gain matrix K = PH'(HPH'+R)**-1 --------------

                      !tmp = P*H'
  DO I=1,N
    DO J=1,M
      S = 0.0_JPRB
      DO K=1,N
        S = S + KF%P(IX,IY,I,K) * H(J,K)
      ENDDO
      TMP(I,J) = S
    ENDDO
  ENDDO
                    !tmq = H*tmp + R
  DO I=1,M
    DO J=1,M
      S = 0.0_JPRB
      DO K=1,N
        S = S + H(I,K) * TMP(K,J)
      ENDDO
      TMQ(I,J) = S + KF%R(I,J)
    ENDDO
  ENDDO

              !tmp = inv(tmq). !!VALID FOR SCALAR OBS ONLY!!
              !Implement proper matrix inversion if you
              !need multivariate observations (M>1)!

  TMP(1:M,1:M) = 1.0_JPRB / TMQ(1:M,1:M)

                    !tmp = H'*tmp
  DO I=1,N
    DO J=1,M
      S = 0.0_JPRB
      DO K=1,M
        S = S + H(K,I) * TMP(K,J)
      ENDDO
      TMQ(I,J) = S
    ENDDO
  ENDDO
                     !K = P*tmq
  DO I=1,N
    DO J=1,M
      S = 0.0_JPRB
      DO K=1,N
        S = S + KF%P(IX,IY,I,K) * TMQ(K,J)
      ENDDO
      GAIN(I,J) = S
    ENDDO
  ENDDO


  !(Update.2) update X with new measurement: x = x + K(y - Hx)

                    !tmp = y - Hx
  DO I=1,M
    TMP(I,1) = OBS(I)
    DO J=1,N
      TMP(I,1) = TMP(I,1) - H(I,J) * KF%X(IX,IY,J)
    ENDDO
  ENDDO
                   !x = x + K*tmp
  DO I=1,N
    DO J=1,M
      KF%X(IX,IY,I) = KF%X(IX,IY,I) + GAIN(I,J)*TMP(J,1)
    ENDDO
  ENDDO


  !(Update.3) update estimate of covariance matrix:  P = (I - KH)P

                   !tmp = I - KH
  DO I=1,N
    DO J=1,N
      S=0.0_JPRB
      IF (I==J) S=1.0_JPRB
      DO K=1,M
        S = S - GAIN(I,K) * H(K,J)
      ENDDO
      TMP(I,J) = S
    ENDDO
  ENDDO
                    !P = tmp*P
  DO I=1,N
    DO J=1,N
      S=0.0_JPRB
      DO K=1,N
        S = S + TMP(I,K) * KF%P(IX,IY,K,J)
      ENDDO
      TMQ(I,J) = S
    ENDDO
  ENDDO

  KF%P(IX,IY,1:N,1:N) = TMQ(1:N,1:N)

  ! increase obs count for that gridbox
  ! (but stop doing it at some point avoid overflow)

  IF (KF% NOBS (IX,IY) < 999999) THEN
    KF% NOBS(IX,IY) = KF% NOBS(IX,IY) + 1
  ENDIF

END SUBROUTINE


