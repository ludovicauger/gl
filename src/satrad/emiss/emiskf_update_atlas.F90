!**** *EMISKF_UPDATE_ATLAS*  - UPDATE EMISSIVITY ATLAS

!     Purpose.
!     --------
!     Update Kalman Filter Grid (emissivity atlas) with dynamic emissivity datum.

!**   Interface.
!     ----------
!        *CALL* *EMISKF_UPDATE_ATLAS (MSENSOR, LON, LAT, CHAN, EMIS, FOV,
!                                       BGEMIS, NEWEMIS, QC)

!        Explicit arguments :
!        --------------------
!        MSENSOR - sensor ID (as defined in ifs/module/yomsats.F90) (IN)
!        LON     - longitude (IN)
!        LAT     - latitude (IN)
!        CHAN    - channel number (IN)
!        EMIS    - dynamic emissivity datum (IN)
!        FOV     - scan position (relevant for cross-track instruments) (IN)
!        BGEMIS  - a priori atlas emissivity (OUT)
!        NEWEMIS - a posteriori atlas emissivity (OUT)
!        QC      - quality control info (OUT)

!        Implicit arguments :
!        --------------------
!        EMISKF    - array of sensor objects from MOD_EMISKF module (INOUT)

!     Method.
!     -------
!       * Call EMISKF_PREP_H to prepare Kalman Filter observation operator
!       * Call KFGRID_GET to get a priori emissivity
!       * Reject emissivity datum if it is too far from a priori emissivity
!       * Call KFGRID_UPDATE to update atlas with (good quality) emissivity datum.
!       * Give some feedback to the calling routine: return a priori
!         emissivity, a posteriori emissivity, quality control info

!     Externals.
!     ----------
!       EMISKF_PREP_H, KFGRID_GET, KFGRID_UPDATE

!     Reference.
!     ----------

!     Author.
!     -------
!       Blazej KRZEMINSKI  *ECMWF*

!     Modifications.
!     --------------
!       Original : 08-02-10
!     E. Di Tomaso  29-Nov-2011 : revised QC of atlas updating
!     ------------------------------------------------------------------


SUBROUTINE EMISKF_UPDATE_ATLAS (MSENSOR, LON, LAT, CHAN, EMIS, FOV, BGEMIS, NEWEMIS, QC)

  USE PARKIND1, ONLY: JPIM, JPRB
  USE MOD_EMISKF
  USE MOD_KFGRID
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK
  USE YOMANCS, ONLY: RMDI

  IMPLICIT NONE

  INTEGER (KIND=JPIM), INTENT(IN) ::  MSENSOR
  REAL (KIND=JPRB),    INTENT(IN) ::  LON, LAT
  REAL (KIND=JPRB),    INTENT(IN) ::  EMIS
  INTEGER (KIND=JPIM), INTENT(IN) ::  CHAN
  INTEGER (KIND=JPIM), INTENT(IN) ::  FOV
  REAL (KIND=JPRB),    INTENT(OUT) :: BGEMIS
  REAL (KIND=JPRB),    INTENT(OUT) :: NEWEMIS
  INTEGER (KIND=JPIM), INTENT(OUT) :: QC

  TYPE (EMISKF_SENSOR_TYPE), POINTER :: SE
  TYPE (KFGRID_TYPE), POINTER :: KF
  INTEGER (KIND=JPIM) :: I
  REAL (KIND=JPRB) :: OB
  REAL (KIND=JPRB), ALLOCATABLE :: Y (:)
  REAL (KIND=JPRB), ALLOCATABLE :: H (:,:)
  INTEGER (KIND=JPIM) :: IX,IY, M, N
  LOGICAL :: ERR
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('EMISKF_UPDATE_ATLAS',0,ZHOOK_HANDLE)

  BGEMIS = RMDI
  NEWEMIS = RMDI
  QC = EMISKF_QC_OK

  SE => EMISKF(MSENSOR)%P
  IF (SE%NKF==0) THEN
    ! hmm, but there is nothing to update!
    GOTO 9999
  ENDIF

  I = SE%C2I(CHAN)
  KF => SE%KF(I)
  M = KF%M
  N = KF%N

  ALLOCATE (H (M,N))
  ALLOCATE (Y (M))

  CALL EMISKF_PREP_H (MSENSOR, CHAN, FOV, M, N, H, ERR)
  IF (ERR) THEN
    ! atlas not available for parameters outside valid range
    QC = EMISKF_QC_INVALID_INPUT
    GOTO 9999
  ENDIF

  IX = NINT(FLOOR((LON-KF%MINX)/KF%DX) + 1.0)
  IY = NINT(FLOOR((LAT-KF%MINY)/KF%DY) + 1.0)
  IF (IX<1 .OR. IX>KF%NX .OR. IY<1 .OR. IY>KF%NY) THEN
    QC = EMISKF_QC_INVALID_INPUT
    GOTO 9999
  ENDIF

  ! Calculate a priori emissivity estimation

  CALL KFGRID_GET (KF, LON, LAT, H, Y)

  BGEMIS = Y(1)

  ! Detect and ignore outliers (except for the first 30 observations
  ! - if the atlas was initialized with gross outlier, we give it
  ! a chance to recover by accepting any incoming data)

  OB = EMIS - BGEMIS
  IF (KF%NOBS(IX,IY) > 30) THEN
    IF (ABS(OB) > KF%R(1,1) * 10.0_JPRB) THEN
      QC = EMISKF_QC_OUTLIER
      GOTO 9999
    ENDIF
  ENDIF


  ! update atlas with good data

  Y(1) = EMIS

  CALL KFGRID_UPDATE (KF, LON, LAT, H, Y)

  ! calculate a posteriori emissivity estimation

  CALL KFGRID_GET (KF, LON, LAT, H, Y)

  NEWEMIS = Y(1)

9999 CONTINUE

  IF (ALLOCATED(H)) DEALLOCATE (H)
  IF (ALLOCATED(Y)) DEALLOCATE (Y)
  IF (LHOOK) CALL DR_HOOK('EMISKF_UPDATE_ATLAS',1,ZHOOK_HANDLE)

END SUBROUTINE
