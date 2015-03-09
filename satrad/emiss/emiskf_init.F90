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
!
!     28 Jan 2014  Niels Bormann    Revised Kalman Filter atlas
!     19 Nov 2014  C. Lupu  Updates to sensors and platform lists from rttov_consts
!
!     ------------------------------------------------------------------

SUBROUTINE EMISKF_INIT (PRINT_UNIT, READ_UNIT, WRITE_UNIT, USE_MPL, MYPROC)

  USE PARKIND1, ONLY: JPIM, JPRB
  USE MOD_EMISKF
  USE MOD_KFGRID
  USE RTTOV_CONST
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

  EMISKF_CFG_NLON = 720
  EMISKF_CFG_NLAT = 360

  ! system noise matrix

  EMISKF_CFG_Q (:,:) = 0.0_JPRB

  EMISKF_CFG_Q (1,1) = (0.005_JPRB)**2
  EMISKF_CFG_Q (2,2) = 1.E-7_JPRB
  EMISKF_CFG_Q (3,3) = 1.E-7_JPRB
  EMISKF_CFG_Q (4,4) = 1.E-7_JPRB
  EMISKF_CFG_Q (5,5) = 1.E-7_JPRB


  ! climatological system noise matrix

  EMISKF_CFG_Q0 (:,:) = 0.0_JPRB

  EMISKF_CFG_Q0 (1,1) = (0.2_JPRB)**2
  EMISKF_CFG_Q0 (2,2) = 5.0E-4_JPRB
  EMISKF_CFG_Q0 (3,3) = 5.0E-4_JPRB
  EMISKF_CFG_Q0 (4,4) = 5.0E-4_JPRB
  EMISKF_CFG_Q0 (5,5) = 5.0E-4_JPRB


  ! observation error

  EMISKF_CFG_R (:,:) = 0.0_JPRB
  EMISKF_CFG_R (1,1) = 0.025_JPRB**2

  ! default emissivities

  EMISKF_CFG_DEFAULT_EMIS = 0.95_JPRB

  ! approximate number of cycles to relax QSIT for

  EMISKF_CFG_NQSIT = 16

  ! emissivity atlas structure

  EMISKF%NKF = 0
  EMISKF%MAXCHAN = 0
  NULLIFY(EMISKF%FREQUENCY)
  NULLIFY(EMISKF%KF)
  NULLIFY(EMISKF%C2I)
  NULLIFY(EMISKF%C2POL)

  ! look-up table for emissivity channels
  ALLOCATE(LUT_EMISCHAN(6))

  LUT_EMISCHAN(1)%SENSOR = INST_ID_AMSUA
  LUT_EMISCHAN(1)%EMISCHAN = 3
  LUT_EMISCHAN(1)%FREQUENCY = 50.0_JPRB
  LUT_EMISCHAN(1)%POLARISATION = "qv"

  LUT_EMISCHAN(2)%SENSOR = INST_ID_AMSUB
  LUT_EMISCHAN(2)%EMISCHAN = 1
  LUT_EMISCHAN(2)%FREQUENCY = 89.0_JPRB
  LUT_EMISCHAN(2)%POLARISATION = "qv"

  LUT_EMISCHAN(3)%SENSOR = INST_ID_MHS
  LUT_EMISCHAN(3)%EMISCHAN = 1
  LUT_EMISCHAN(3)%FREQUENCY = 89.0_JPRB
  LUT_EMISCHAN(3)%POLARISATION = "qv"

  LUT_EMISCHAN(4)%SENSOR = INST_ID_ATMS
  LUT_EMISCHAN(4)%EMISCHAN = 3
  LUT_EMISCHAN(4)%FREQUENCY = 50.0_JPRB
  LUT_EMISCHAN(4)%POLARISATION = "qh"

  LUT_EMISCHAN(5)%SENSOR = INST_ID_ATMS
  LUT_EMISCHAN(5)%EMISCHAN = 16
  LUT_EMISCHAN(5)%FREQUENCY = 89.0_JPRB
  LUT_EMISCHAN(5)%POLARISATION = "qv"

  LUT_EMISCHAN(6)%SENSOR = INST_ID_MWTS2
  LUT_EMISCHAN(6)%EMISCHAN = 1
  LUT_EMISCHAN(6)%FREQUENCY = 50.0_JPRB
  LUT_EMISCHAN(6)%POLARISATION = "qv"       

  IF (LHOOK) CALL DR_HOOK('EMISKF_INIT',1,ZHOOK_HANDLE)

END SUBROUTINE
