!**** *EMISKF_ESTIMATE_EMISSIVITY* - GET EMISSIVITY FROM ATLAS

!     Purpose.
!     --------
!     Estimate emissivity from Kalman Filter Grid for given
!     sensor, location, channel number and scan position.

!**   Interface.
!     ----------
!        *CALL* *EMISKF_ESTIMATE_EMISSIVITY (INST_ID,LON,LAT,CHAN,ZENITH,EMIS,EMIS_ERR)

!        Explicit arguments :
!        --------------------
!          INST_ID  - sensor ID            (IN)
!          LON, LAT - location (degrees)   (IN)
!          CHAN     - channel number       (IN)
!          ZENITH   - zenith angle in degrees (IN)
!          EMIS     - estimated emissivity (OUT)
!          EMIS_ERR - error in estimated emissivity (OUT)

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
!      28 January 2014  Niels Bormann    Revised Kalman Filter atlas
!      19 Nov 2014 C. Lupu        Updates to sensors and platform lists from rttov_consts
!     ------------------------------------------------------------------


SUBROUTINE EMISKF_ESTIMATE_EMISSIVITY (INST_ID, LON, LAT, CHAN, ZENITH, EMIS, EMIS_ERR)

  USE PARKIND1, ONLY: JPIM, JPRB
  USE YOMLUN, ONLY: NULOUT
  USE YOMANCS, ONLY: RMDI
  USE MOD_EMISKF
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK

  IMPLICIT NONE

  INTEGER (KIND=JPIM), INTENT (IN) :: INST_ID
  REAL (KIND=JPRB),    INTENT(IN)  :: LON, LAT
  INTEGER (KIND=JPIM), INTENT(IN)  :: CHAN
  REAL (KIND=JPRB),    INTENT(IN)  :: ZENITH
  REAL (KIND=JPRB),    INTENT(OUT) :: EMIS
  REAL (KIND=JPRB),    INTENT(OUT) :: EMIS_ERR

  REAL (KIND=JPRB), ALLOCATABLE :: EM(:)
  REAL (KIND=JPRB), ALLOCATABLE :: EM_ERR(:,:)
  REAL (KIND=JPRB), ALLOCATABLE :: H(:,:)
  INTEGER (KIND=JPIM) :: I, M, N, IKF
  CHARACTER(LEN=2)    :: POL
  LOGICAL :: ERR
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('EMISKF_ESTIMATE_EMISSIVITY',0,ZHOOK_HANDLE)

  IKF = EMISKF%C2I(INST_ID,CHAN)
  POL = EMISKF%C2POL(INST_ID,CHAN)

  M = EMISKF%KF(IKF)%M
  N = EMISKF%KF(IKF)%N

  ALLOCATE (H(M,N))
  ALLOCATE (EM(M))
  ALLOCATE (EM_ERR(M,M))

  H(:,:) = 0.0_JPRB
  CALL EMISKF_PREP_H (POL, ZENITH, M, N, H, ERR)
  IF (ERR) THEN
    EMIS = RMDI
    EMIS_ERR = RMDI
  ELSE
    CALL KFGRID_GET (EMISKF%KF(IKF), LON, LAT, H, EM, EM_ERR)
    EMIS = EM(1)
    IF(EM_ERR(1,1) > 0.0_JPRB)THEN
      EMIS_ERR = SQRT(EM_ERR(1,1))
    ELSE
      EMIS_ERR = RMDI
    ENDIF
  ENDIF

  DEALLOCATE (EM)
  DEALLOCATE (EM_ERR)
  DEALLOCATE (H)

  IF (LHOOK) CALL DR_HOOK('EMISKF_ESTIMATE_EMISSIVITY',1,ZHOOK_HANDLE)

END SUBROUTINE
