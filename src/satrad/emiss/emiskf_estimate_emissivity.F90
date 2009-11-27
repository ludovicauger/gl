!**** *EMISKF_ESTIMATE_EMISSIVITY* - GET EMISSIVITY FROM ATLAS

!     Purpose.
!     --------
!     Estimate emissivity from Kalman Filter Grid for given
!     sensor, location, channel number and scan position.

!**   Interface.
!     ----------
!        *CALL* *EMISKF_ALLOC_READ_INPUT (MSENSOR,LON,LAT,CHAN,EMIS,FOV)

!        Explicit arguments :
!        --------------------
!          MSENSOR  - sensor ID            (IN)
!          LON, LAT - location (degrees)   (IN)
!          CHAN     - channel number       (IN)
!          EMIS     - estimated emissivity (OUT)
!          FOV      - scan position (relevant for cross-track sensors) (IN)

!        Implicit arguments :
!        --------------------
!          EMISKF   - array of sensor objects from MOD_EMISKF (INOUT)

!     Method.
!     -------
!       - From input parameters, construct forward operator H for Kalman Filter
!       - Call KFGRID_GET() to get emissivity estimation from Kalman Filter Grid

!     Externals.
!     ----------
!          EMISKF_PREP_H, KFGRID_GET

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


SUBROUTINE EMISKF_ESTIMATE_EMISSIVITY (MSENSOR, LON, LAT, CHAN, EMIS, FOV)

  USE PARKIND1, ONLY: JPIM, JPRB
  USE YOMLUN, ONLY: NULOUT
  USE YOMANCS, ONLY: RMDI
  USE MOD_EMISKF
  USE YOMTVRAD, ONLY : MSENSOR_MHS, MSENSOR_AMSUB
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK

  IMPLICIT NONE

  INTEGER (KIND=JPIM), INTENT (IN) :: MSENSOR
  REAL (KIND=JPRB),    INTENT(IN)  :: LON, LAT
  INTEGER (KIND=JPIM), INTENT(IN)  :: CHAN
  REAL (KIND=JPRB),    INTENT(OUT) :: EMIS
  INTEGER (KIND=JPIM), INTENT(IN)  :: FOV

  TYPE (EMISKF_SENSOR_TYPE), POINTER :: SE
  REAL (KIND=JPRB), ALLOCATABLE :: EM(:)
  REAL (KIND=JPRB), ALLOCATABLE :: H(:,:)
  INTEGER (KIND=JPIM) :: I, SENSORID, M, N
  LOGICAL :: ERR
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('EMISKF_ESTIMATE_EMISSIVITY',0,ZHOOK_HANDLE)

  IF (MSENSOR==MSENSOR_MHS) THEN
    SENSORID=MSENSOR_AMSUB
  ELSE
    SENSORID=MSENSOR
  ENDIF

  SE => EMISKF(SENSORID)%P
  I = SE%C2I(CHAN)
  M = SE%KF(I)%M
  N = SE%KF(I)%N

  ALLOCATE (H(M,N))
  ALLOCATE (EM(M))

  H(:,:) = 0.0_JPRB
  CALL EMISKF_PREP_H (SENSORID, CHAN, FOV, M, N, H, ERR)
  IF (ERR) THEN
    EMIS = RMDI
  ELSE
    CALL KFGRID_GET (SE%KF(I), LON, LAT, H, EM)
    EMIS = EM(1)
  ENDIF

  DEALLOCATE (EM)
  DEALLOCATE (H)

  IF (LHOOK) CALL DR_HOOK('EMISKF_ESTIMATE_EMISSIVITY',1,ZHOOK_HANDLE)

END SUBROUTINE
