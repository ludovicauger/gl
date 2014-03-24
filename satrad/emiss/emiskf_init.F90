!**** *EMISKF_INIT*  - INITIALIZE KALMAN FILTER EMISSIVITY MODULE

!     Purpose.
!     --------
!     Sets up Kalman Filter emissivity module

!**   Interface.
!     ----------
!        *CALL* *EMISKF_INIT

!        Explicit arguments :
!        --------------------
!          PRINT_UNIT - for diagnostic messages
!          READ_UNIT, WRITE_UNIT - for file I/O
!          USE_MPL    - switch for parallel environment
!          MYPROC     - processor ID

!        Implicit arguments :
!        --------------------
!          None

!     Method.
!     -------
!     - set unit numbers used by EMISKF_* routines
!     - set unit numbers used in lower level KFGRID_* routines
!     - set processor number used for I/O for EMISKF_* and KFGRID_* routines
!     - configure Kalman Filter parameters (EMISKF_CFG_*):
!          Atlas resolution for each sensor
!          Dimension of the KF observation vector (M) and state vector (N)
!          System noise matrix for each sensor Q(SENSOR,N,N)
!          System noise matrix used for first observation (cold start) (Q0)
!          Observation errors for each sensor R(SENSOR,M,M)
!     REMARK: this routine should be called once, before any other EMISKF_* routines

!     Externals.
!     ----------
!          (NONE)

!     Reference.
!     ----------

!     Author.
!     -------
!        Blazej KRZEMINSKI  *ECMWF*

!     Modifications.
!     --------------
!        Original : 08-02-10
!        Niels Bormann  12-Feb-2014   Introduce ATMS
!
!     ------------------------------------------------------------------

SUBROUTINE EMISKF_INIT (PRINT_UNIT, READ_UNIT, WRITE_UNIT, USE_MPL, MYPROC)

  USE PARKIND1, ONLY: JPIM, JPRB
  USE MOD_EMISKF
  USE MOD_KFGRID
  USE YOMSATS
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK

  IMPLICIT NONE

  INTEGER (KIND=JPIM), INTENT(IN) :: PRINT_UNIT
  INTEGER (KIND=JPIM), INTENT(IN) :: READ_UNIT
  INTEGER (KIND=JPIM), INTENT(IN) :: WRITE_UNIT
  LOGICAL (KIND=JPIM), INTENT(IN) :: USE_MPL
  INTEGER (KIND=JPIM), INTENT(IN) :: MYPROC
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('EMISKF_INIT',0,ZHOOK_HANDLE)

  EMISKF_PRINT_UNIT = PRINT_UNIT
  KFGRID_READ_UNIT  = READ_UNIT
  KFGRID_WRITE_UNIT = WRITE_UNIT
  KFGRID_USE_MPL    = USE_MPL
  EMISKF_MYPROC     = MYPROC
  KFGRID_MYPROC     = MYPROC


  ! atlas resolution

  EMISKF_CFG_NLON (:)  = 720
  EMISKF_CFG_NLAT (:)  = 360


  ! length of the observation vector

  EMISKF_CFG_M (:) = 1


  ! length of the state vector

  EMISKF_CFG_N (:) = 1
  EMISKF_CFG_N (MSENSOR_AMSUA) = 3
  EMISKF_CFG_N (MSENSOR_AMSUB) = 3
  EMISKF_CFG_N (MSENSOR_ATMS) = 3


  ! system noise matrix

  EMISKF_CFG_Q (:,:,:) = 0.0_JPRB

  EMISKF_CFG_Q (MSENSOR_AMSUA, 1,1) = 7.E-5_JPRB
  EMISKF_CFG_Q (MSENSOR_AMSUA, 2,2) = 5.E-6_JPRB
  EMISKF_CFG_Q (MSENSOR_AMSUA, 3,3) = 1.E-6_JPRB

  EMISKF_CFG_Q (MSENSOR_AMSUB, 1,1) = 7.E-5_JPRB
  EMISKF_CFG_Q (MSENSOR_AMSUB, 2,2) = 1.E-7_JPRB
  EMISKF_CFG_Q (MSENSOR_AMSUB, 3,3) = 1.E-6_JPRB

  EMISKF_CFG_Q (MSENSOR_ATMS, 1,1) = 9.E-4_JPRB
  EMISKF_CFG_Q (MSENSOR_ATMS, 2,2) = 5.E-6_JPRB
  EMISKF_CFG_Q (MSENSOR_ATMS, 3,3) = 1.E-6_JPRB

  ! system noise matrix used for cold start (for first observation)

  EMISKF_CFG_Q0 (:,:,:) = 0.0_JPRB

  EMISKF_CFG_Q0 (MSENSOR_AMSUA, 1,1) = EMISKF_CFG_Q (MSENSOR_AMSUA, 1,1) * 1.0E6_JPRB
  EMISKF_CFG_Q0 (MSENSOR_AMSUA, 2,2) = EMISKF_CFG_Q (MSENSOR_AMSUA, 2,2) * 1.0E2_JPRB
  EMISKF_CFG_Q0 (MSENSOR_AMSUA, 3,3) = EMISKF_CFG_Q (MSENSOR_AMSUA, 3,3) * 1.0E2_JPRB

  EMISKF_CFG_Q0 (MSENSOR_AMSUB, 1,1) = EMISKF_CFG_Q (MSENSOR_AMSUB, 1,1) * 1.0E6_JPRB
  EMISKF_CFG_Q0 (MSENSOR_AMSUB, 2,2) = EMISKF_CFG_Q (MSENSOR_AMSUB, 2,2) * 1.0E2_JPRB
  EMISKF_CFG_Q0 (MSENSOR_AMSUB, 3,3) = EMISKF_CFG_Q (MSENSOR_AMSUB, 3,3) * 1.0E2_JPRB

  EMISKF_CFG_Q0 (MSENSOR_ATMS, 1,1) = EMISKF_CFG_Q (MSENSOR_ATMS, 1,1) * 1.0E6_JPRB
  EMISKF_CFG_Q0 (MSENSOR_ATMS, 2,2) = EMISKF_CFG_Q (MSENSOR_ATMS, 2,2) * 1.0E2_JPRB
  EMISKF_CFG_Q0 (MSENSOR_ATMS, 3,3) = EMISKF_CFG_Q (MSENSOR_ATMS, 3,3) * 1.0E2_JPRB

  ! observation error

  EMISKF_CFG_R (:,:,:) = 0.0_JPRB
  EMISKF_CFG_R (:,1,1) = 0.02_JPRB

  IF (LHOOK) CALL DR_HOOK('EMISKF_INIT',1,ZHOOK_HANDLE)

END SUBROUTINE
