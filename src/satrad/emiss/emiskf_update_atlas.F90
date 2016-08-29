!**** *EMISKF_UPDATE_ATLAS*  - UPDATE EMISSIVITY ATLAS

!     Purpose.
!     --------
!     Update Kalman Filter Grid (emissivity atlas) with dynamic emissivity datum.

!**   Interface.
!     ----------
!        *CALL* *EMISKF_UPDATE_ATLAS (NOBS, SATID, SENSOR, LON, LAT, CHAN, EMIS, ZENITH)

!        Explicit arguments :
!        --------------------
!        NOBS    - number of observations
!        SATID   - satellite identifier
!        SENSOR  - sensor ID (as defined in ifs/module/yomsats.F90) (IN)
!        LON     - longitude (IN)
!        LAT     - latitude (IN)
!        CHAN    - channel number (IN)
!        ZENITH  - zenith angle in degrees (IN)
!        EMIS    - dynamic emissivity datum (IN)

!        Implicit arguments :
!        --------------------
!        EMISKF    - array of sensor objects from MOD_EMISKF module (INOUT)

!     Method.
!     -------
!       * Call EMISKF_PREP_H to prepare Kalman Filter observation operator
!       * Call KFGRID_GET to get a priori emissivity
!       * Reject emissivity datum if it is too far from a priori emissivity
!       * Update atlas with (good quality) emissivity datum.

!     Externals.
!     ----------
!       EMISKF_PREP_H, KFGRID_GET, EMISKF_UPDATE_STATS

!     Reference.
!     ----------

!     Author.
!     -------
!       Blazej KRZEMINSKI  *ECMWF*

!     Modifications.
!     --------------
!       Original : 08-02-10
!     E. Di Tomaso  29-Nov-2011 : revised QC of atlas updating
!     N. Bormann 20-Nov-2013 : Revised Kalman Filter atlas
!     ------------------------------------------------------------------


SUBROUTINE EMISKF_UPDATE_ATLAS (NOBS, SATID, SENSOR, LON, LAT, CHAN, ZENITH, EMIS)

  USE PARKIND1, ONLY: JPIM, JPRB
  USE MOD_EMISKF, ONLY : EMISKF, EMISKF_CFG_DEFAULT_EMIS, &
   &    EMISKF_QC_INVALID_INPUT, EMISKF_QC_OK, EMISKF_OBS, IOBS_SENSOR
  USE MOD_EMISKF_STATS
  USE MOD_KFGRID
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK
  USE YOMANCS, ONLY: RMDI

  IMPLICIT NONE

  INTEGER (KIND=JPIM), INTENT(IN) ::  NOBS
  INTEGER (KIND=JPIM), INTENT(IN) ::  SATID(NOBS)
  INTEGER (KIND=JPIM), INTENT(IN) ::  SENSOR(NOBS)
  REAL (KIND=JPRB), INTENT(IN)    ::  LON(NOBS)
  REAL (KIND=JPRB), INTENT(IN)    ::  LAT(NOBS)
  REAL (KIND=JPRB), INTENT(IN)    ::  ZENITH(NOBS)
  INTEGER (KIND=JPIM), INTENT(IN) ::  CHAN(NOBS)
  REAL (KIND=JPRB), INTENT(IN)    ::  EMIS(NOBS)

  TYPE (KFGRID_TYPE), POINTER :: KF
  INTEGER (KIND=JPIM) :: I, J, K, IOBS, IKF
  INTEGER (KIND=JPIM) :: QC(NOBS)
  REAL (KIND=JPRB) :: S
  REAL (KIND=JPRB) :: BGEMIS2(NOBS)
  REAL (KIND=JPRB) :: BGEMIS_ERR2(NOBS)
  REAL (KIND=JPRB) :: NEWEMIS(1)
  REAL (KIND=JPRB) :: NEWEMIS_ERR(1,1)
  REAL (KIND=JPRB), ALLOCATABLE :: H (:,:)
  REAL (KIND=JPRB), ALLOCATABLE :: GAIN (:,:)
  REAL (KIND=JPRB), ALLOCATABLE :: TMP  (:,:)
  REAL (KIND=JPRB), ALLOCATABLE :: TMQ  (:,:)
  INTEGER (KIND=JPIM) :: IX,IY, N
  INTEGER (KIND=2*JPIM) :: DUMMY
  LOGICAL :: ERR
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!=====================================================================

  IF (LHOOK) CALL DR_HOOK('EMISKF_UPDATE_ATLAS',0,ZHOOK_HANDLE)

  IF (EMISKF%NKF==0) THEN
    ! hmm, but there is nothing to update!
    IF (LHOOK) CALL DR_HOOK('EMISKF_UPDATE_ATLAS',1,ZHOOK_HANDLE)
    RETURN
  ENDIF

  QC = EMISKF_QC_OK

  DO IKF = 1, EMISKF%NKF
    KF => EMISKF%KF(IKF)

    IF( KF%M /= 1)THEN
      PRINT*, 'Multivariate Kalman Filter not supported.'
      STOP
    ENDIF

    N = KF%N

    ! Perform update

    ALLOCATE (H (NOBS, N))
    ALLOCATE (GAIN (NOBS,N))
    ALLOCATE (TMP (N,N))
    ALLOCATE (TMQ (N,N))
    DO IOBS = 1, NOBS
      IF(EMISKF%C2I(SENSOR(IOBS),CHAN(IOBS)) /= IKF) CYCLE

      IX = NINT(FLOOR((LON(IOBS)-KF%MINX)/KF%DX) + 1.0)
      IY = NINT(FLOOR((LAT(IOBS)-KF%MINY)/KF%DY) + 1.0)

      IF (IX<1 .OR. IX>KF%NX .OR. IY<1 .OR. IY>KF%NY) THEN
        QC(IOBS) = EMISKF_QC_INVALID_INPUT
        CYCLE
      ENDIF

      !(Update.1) compute gain matrix K = PH'(HPH'+R)**-1 --------------

      ! Calculate a priori emissivity estimation

      CALL EMISKF_PREP_H (EMISKF%C2POL(SENSOR(IOBS),CHAN(IOBS)),&
       &                  ZENITH(IOBS), 1, N, H(IOBS:IOBS,:), ERR)

      IF (ERR) THEN
        ! atlas not available for parameters outside valid range
        QC(IOBS) = EMISKF_QC_INVALID_INPUT
        CYCLE
      ENDIF

      CALL KFGRID_GET (KF, LON(IOBS), LAT(IOBS), H(IOBS:IOBS,:), &
       &               BGEMIS2(IOBS:IOBS), NEWEMIS_ERR)

      BGEMIS_ERR2(IOBS) = NEWEMIS_ERR(1,1)

                    !tmq = H*P*H' + R
      TMQ(1,1) = BGEMIS_ERR2(IOBS) + KF%R(1,1)

                    !tmp = inv(tmq). 
      TMP(1,1) = 1.0_JPRB / TMQ(1,1)

                    !tmp = H'*tmp
      DO I=1,N
        TMQ(I,1) = H(IOBS,I) * TMP(1,1)
      ENDDO
                     !K = P*tmq
      DO I=1,N
        S = 0.0_JPRB
        DO K=1,N
          S = S + KF%P(IX,IY,I,K) * TMQ(K,1)
        ENDDO
        GAIN(IOBS,I) = S
      ENDDO

      !(Update.2) update X with new measurement: x = x + K(y - Hx)

      IF(BGEMIS2(IOBS) /= RMDI)THEN
        DO I=1,N      
          KF%X(IX,IY,I) = KF%X(IX,IY,I) + GAIN(IOBS,I)*(EMIS(IOBS) - BGEMIS2(IOBS)) 
        ENDDO
      ELSE
        IF(KF% NOBS(IX,IY) == 0)THEN
          KF%X(IX,IY,1) = EMISKF_CFG_DEFAULT_EMIS/H(IOBS,1)
          KF%X(IX,IY,2:KF%N) = 0.0_JPRB
        ENDIF
        DO I=1,N      
          KF%X(IX,IY,I) = KF%X(IX,IY,I) + GAIN(IOBS,I)*(EMIS(IOBS) - EMISKF_CFG_DEFAULT_EMIS)
        ENDDO
      ENDIF

      !(Update.3) update estimate of covariance matrix:  P = (I - KH)P
                   !tmp = I - KH
      DO I=1,N
        DO J=1,N
          S=0.0_JPRB
          IF (I==J) S=1.0_JPRB
          TMP(I,J) = S - GAIN(IOBS,I) * H(IOBS,J)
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
  ! (but stop doing it at some point to avoid overflow)

      IF (KF% NOBS (IX,IY) < 999999) THEN
        KF% NOBS(IX,IY) = KF% NOBS(IX,IY) + 1
      ENDIF

    ENDDO

    DEALLOCATE(GAIN, TMP, TMQ)
    DEALLOCATE (H)

  ENDDO

  IF (LHOOK) CALL DR_HOOK('EMISKF_UPDATE_ATLAS',1,ZHOOK_HANDLE)

END SUBROUTINE
