!**** *EMISKF_PREP_H*  - PREPARE FORWARD OPERATOR FOR KALMAN FILTER

!     Purpose.
!     --------
!     For internal use in EMISKF_* routines.
!     Constructs H operator for Kalman Filter

!**   Interface.
!     ----------
!        *CALL* *EMISKF_PREP_H (SENSOR_ID, CHAN, SCANPOS, M, N, H, ERR)

!        Explicit arguments :
!        --------------------
!        SENSOR_ID - sensor ID (as defined in ifs/module/yomsats.F90) (IN)
!        CHAN      - channel number (IN)
!        SCANPOS   - scan position (relevant for cross-track instruments) (IN)
!        M         - size of observation space (IN)
!        N         - size of state space (IN)
!        H         - forward operator (OUT)
!        ERR       - FALSE:success, TRUE:invalid input parameter(s) (OUT)

!        Implicit arguments :
!        --------------------
!        None.

!     Method.
!     -------
!       From input parameters, construct H operator for Kalman Filter.
!       This subroutine should be called prior to calling KFGRID_GET (estimating emissivity
!       from atlas) and KFGRID_UPDATE (updating atlas with dynamic emissivity datum)
!       For examples of usage, see:
!         satrad/emiss/emiskf_estimate_emissivity.F90
!         satrad/emiss/emiskf_update_atlas.F90

!     Externals.
!     ----------
!       EMISKF_MSG

!     Reference.
!     ----------

!     Author.
!     -------
!       Blazej KRZEMINSKI  *ECMWF*

!     Modifications.
!     --------------
!       Original : 08-02-10
!        Niels Bormann  12-Feb-2014   Introduce ATMS
!
!     ------------------------------------------------------------------


SUBROUTINE EMISKF_PREP_H (SENSOR_ID, CHAN, SCANPOS, M, N, H, ERR)

  USE PARKIND1, ONLY: JPIM, JPRB
  USE YOMANCS, ONLY: RMDI
  USE YOMSATS, ONLY: MSENSOR_AMSUA, MSENSOR_AMSUB, MSENSOR_MHS, MSENSOR_ATMS
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK

  IMPLICIT NONE

  INTEGER (KIND=JPIM), INTENT (IN)  :: SENSOR_ID
  INTEGER (KIND=JPIM), INTENT (IN)  :: CHAN
  INTEGER (KIND=JPIM), INTENT (IN)  :: SCANPOS
  INTEGER (KIND=JPIM), INTENT (IN)  :: M, N
  REAL    (KIND=JPRB), INTENT (OUT) :: H(M,N)
  LOGICAL,             INTENT (OUT) :: ERR

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('EMISKF_PREP_H',0,ZHOOK_HANDLE)

  ERR = .FALSE.

  H(:,:) = 0.0_JPRB

  SELECT CASE (SENSOR_ID)

    CASE (MSENSOR_AMSUA)

      !----------------------------------------------------------------------
      ! Some explanation:
      !   H is constructed from predictors, in this case predictors are:
      !     - a constant (1.0)
      !     - square of (centered and within valid range) scan position
      !     - fourth power of (centered and within valid range) scan position
      !   Predictors are normalized here (for example mean value of
      !   centered_scan_position**2 is substracted, and it is divided by the
      !   standard deviation of the centered_scan_postion**2
      !----------------------------------------------------------------------

      IF (SCANPOS >= 4_JPIM .AND. SCANPOS <= 27_JPIM .AND. M==1 .AND. N==3) THEN
        H(1,1) = 1.0_JPRB
        H(1,2) = ((SCANPOS-15.5_JPRB)**2_JPIM - 47.917_JPRB) / 43.665_JPRB
        H(1,3) = ((SCANPOS-15.5_JPRB)**4_JPIM - 4123.2_JPRB) / 5575.2_JPRB
      ELSE
        ERR = .TRUE.
      ENDIF

    CASE (MSENSOR_AMSUB : MSENSOR_MHS)

      IF (SCANPOS >= 10_JPIM .AND. SCANPOS <= 81_JPIM .AND. M==1 .AND. N==3) THEN
        H(1,1) = 1.0_JPRB
        H(1,2) = ((SCANPOS-45.5_JPRB)**2_JPIM - 431.92_JPRB) / 388.92_JPRB
        H(1,3) = ((SCANPOS-45.5_JPRB)**4_JPIM - 3.3571E+05_JPRB) / 4.5039E+05_JPRB
      ELSE
        ERR = .TRUE.
      ENDIF

    CASE (MSENSOR_ATMS)

      IF (SCANPOS >= 1 .AND. SCANPOS <= 96_JPIM .AND. M==1 .AND. N==3) THEN
        H(1,1) = 1.0_JPRB
        H(1,2) = ((SCANPOS-48.5_JPRB)**2_JPIM - 756.0_JPRB) / 682.0_JPRB
        H(1,3) = ((SCANPOS-48.5_JPRB)**4_JPIM - 1036873.0_JPRB) / 1391613.0_JPRB
      ELSE
        ERR = .TRUE.
      ENDIF

    CASE DEFAULT

      CALL EMISKF_MSG ('EMISKF_PREP_H(): WARNING: UNSUPPORTED SENSOR!')
      ERR = .TRUE.

  END SELECT

  IF (LHOOK) CALL DR_HOOK('EMISKF_PREP_H',1,ZHOOK_HANDLE)

  RETURN

END SUBROUTINE

