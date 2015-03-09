!**** *EMISKF_TRAJ*  - SCREEN ATLAS TO CALCULATE SITUATION-DEPENDENT STATS

!     Purpose.
!     --------
!     Screen dynamic emissivities and calculate situation-dependent statistics.

!**   Interface.
!     ----------
!        *CALL* *EMISKF_TRAJ (NOBS, SATID, SENSOR, LON, LAT, CHAN, ZENITH, EMIS)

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

!     Externals.
!     ----------
!       EMISKF_PREP_H, KFGRID_GET

!     Reference.
!     ----------

!     Author.
!     -------
!       Blazej KRZEMINSKI  *ECMWF*

!     Modifications.
!     --------------
!       Original : 02-12-13
!     ------------------------------------------------------------------


SUBROUTINE EMISKF_TRAJ (MODE, NOBS, SATID, SENSOR, LON, LAT, CHAN, ZENITH, EMIS)

  USE PARKIND1, ONLY: JPIM, JPRB
  USE MOD_EMISKF
  USE MOD_EMISKF_STATS
  USE MOD_KFGRID
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK
  USE YOMANCS, ONLY: RMDI

  IMPLICIT NONE

  CHARACTER(LEN=*), INTENT(IN)    ::  MODE
  INTEGER (KIND=JPIM), INTENT(IN) ::  NOBS
  INTEGER (KIND=JPIM), INTENT(IN) ::  SENSOR(NOBS)
  INTEGER (KIND=JPIM), INTENT(IN) ::  SATID(NOBS)
  REAL (KIND=JPRB), INTENT(IN)    ::  LON(NOBS)
  REAL (KIND=JPRB), INTENT(IN)    ::  LAT(NOBS)
  REAL (KIND=JPRB), INTENT(IN)    ::  ZENITH(NOBS)
  INTEGER (KIND=JPIM), INTENT(IN) ::  CHAN(NOBS)
  REAL (KIND=JPRB), INTENT(IN)    ::  EMIS(NOBS)

  TYPE (KFGRID_TYPE), POINTER :: KF
  INTEGER (KIND=JPIM) :: I, J, K, IOBS, IKF
  INTEGER (KIND=JPIM) :: QC(NOBS)
  REAL (KIND=JPRB) :: S
  REAL (KIND=JPRB) :: BGEMIS(NOBS)
  REAL (KIND=JPRB) :: BGEMIS_ERR(NOBS,1)
  REAL (KIND=JPRB), ALLOCATABLE :: H (:)
  INTEGER (KIND=JPIM) :: IX,IY, N
  INTEGER (KIND=JPIM) :: RET
  INTEGER (KIND=2*JPIM) :: DUMMY

  LOGICAL :: ERR
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!=====================================================================

  IF (LHOOK) CALL DR_HOOK('EMISKF_TRAJ',0,ZHOOK_HANDLE)

  IF (EMISKF%NKF==0) THEN
    ! hmm, but there is nothing to update!
    PRINT*, 'No Kalman filter'
    IF (LHOOK) CALL DR_HOOK('EMISKF_TRAJ',1,ZHOOK_HANDLE)
    RETURN
  ENDIF

  DO IKF = 1, EMISKF%NKF
    KF => EMISKF%KF(IKF)

    IF( KF%M /= 1)THEN
      PRINT*, 'Multivariate Kalman Filter not supported.'
      STOP
    ENDIF

    N = KF%N

    ALLOCATE (H (N))
    IF(MODE == "FG")THEN
      RET=0
      IF(.NOT. ASSOCIATED(KF%DEPSUM)) THEN
        ALLOCATE (KF%DEPSUM (KF%NX, KF%NY),STAT=RET)
        KF%DEPSUM = 0.0_JPRB
      ENDIF
      IF (RET==0 .AND. .NOT. ASSOCIATED(KF%NSUM)) THEN
        ALLOCATE (KF%NSUM (KF%NX, KF%NY), STAT=RET)
        KF%NSUM = 0
      ENDIF
      IF (RET/=0) CALL ABOR1('EMISKF_TRAJ: allocation error')
    ENDIF

    QC = EMISKF_QC_OK
    DO IOBS = 1, NOBS
      IF(EMISKF%C2I(SENSOR(IOBS),CHAN(IOBS)) /= IKF) CYCLE

      IX = NINT(FLOOR((LON(IOBS)-KF%MINX)/KF%DX) + 1.0)
      IY = NINT(FLOOR((LAT(IOBS)-KF%MINY)/KF%DY) + 1.0)

      IF (IX<1 .OR. IX>KF%NX .OR. IY<1 .OR. IY>KF%NY) THEN
        QC(IOBS) = EMISKF_QC_INVALID_INPUT
        CYCLE
      ENDIF

      CALL EMISKF_PREP_H (EMISKF%C2POL(SENSOR(IOBS),CHAN(IOBS)),&
       &                  ZENITH(IOBS), 1, N, H(:), ERR)
      IF (ERR) THEN
        ! atlas not available for parameters outside valid range
        QC(IOBS) = EMISKF_QC_INVALID_INPUT
        CYCLE
      ENDIF

      ! Calculate a priori emissivity estimation

      CALL KFGRID_GET (KF, LON(IOBS), LAT(IOBS), H(:), &
       &               BGEMIS(IOBS), BGEMIS_ERR(IOBS,:))

      IF(MODE == "FG")THEN
        ! Accumulate some statistics
        IF(BGEMIS(IOBS) /= RMDI)THEN
          KF%DEPSUM(IX,IY)  = KF%DEPSUM(IX,IY) + EMIS(IOBS) - BGEMIS(IOBS)
          KF%NSUM(IX,IY)    = KF%NSUM(IX,IY) + 1
        ENDIF
      ENDIF

    ENDDO

    ! Monitoring statistics

    DO IOBS = 1, NOBS

      IF(EMISKF%C2I(SENSOR(IOBS),CHAN(IOBS)) /= IKF) CYCLE

      CALL EMISKF_UPDATE_STATS (MODE,SATID(IOBS), SENSOR(IOBS), CHAN(IOBS), ZENITH(IOBS),&
       &                        EMIS(IOBS), BGEMIS(IOBS), QC(IOBS))

    ENDDO

    DEALLOCATE(H)
  ENDDO

  IF (LHOOK) CALL DR_HOOK('EMISKF_TRAJ',1,ZHOOK_HANDLE)

END SUBROUTINE
