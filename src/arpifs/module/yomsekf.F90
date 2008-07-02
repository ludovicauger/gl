MODULE YOMSEKF

USE PARKIND1  ,ONLY : JPIM, JPRB
USE PARSEKF   ,ONLY : N_OBSTIME_MAX, N_ANALTIME_MAX, N_SOILM_MAX

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    Variables for the simplfied EKF soil moisture analysis.
!*    ------------------------------------------------------------------

!     Control variables for the EKF
!     -----------------------------
!     N_SEKF_CV  :    Number of control variables in the SEKF
!     N_SEKF_PT  :    Number of perturbation run
!     NSLAY      :    Number of perturbed (= analysed soil layers)

!     Debugg variables for output
!     ---------------------------
!     NREF_BLOCK
!     NREF_GP

!     Perturbation runs
!     -----------------
!     VSM_PERT_INC:   Increments for soil moisture perturbation
!     VSM_PERT_RES:   Response to soil moisture perturbation for H-check

!     Save tendencies and selected surface forcing from the reference fc
!     ------------------------------------------------------------------
!     FKF_TENT_1  :    Debug field for KF run 1 (4 dim) not used operationally
!     FKF_TENT_2  :    Debug field for KF run 2 (4 dim) not used operationally
!     FKF_TENT_3  :    Debug field for KF run 1 (3 dim) not used operationally
!     FKF_TENT_4  :    Debug field for KF run 2 (3 dim) not used operationally

!     FKF_TENT    :    Temperature tendencies from the moist physics parts
!                     (CALLPAR.F90 sections 5 and 6)
!     FKF_TENQ    :    Moisture tendencies from the moist physics parts
!     FKF_TENU    :    Wind tendencies from the moist physics parts
!     FKF_TENV    :    Wind tendencies from the moist physics parts
!                      KF_TEN* are global 4D (NPROMA, NLEV, NBLOCK, NSTEP)
!     FKF_SURF_SO :    Net surface radiation (solar) at the surface (W/m2)
!     FKF_SURF_TH :    Net surface radiation (thermal) at the surface (W/m2)
!     FKF_SURF_CR :    Convective rain at the surface
!     FKF_SURF_LR :    Large scale rain at the surface
!                      KF_SURF_* are global 3D (NPROMA, NBLOCK, NSTEP)

!     Store bg fields from the reference and the perturbed runs
!     ---------------------------------------------------------
!     VOL_SM_FG  :     Volumetric soil moisture from the fg & pert. runs
!     T2M_FG     :     Temperature at 2 m from the fg & pert. runs
!     TD2M_FG    :     Dew point temperature at 2 m from the fg & pert. runs
!                               *FG are global 5D (NPROMA, NSLAY, NBLOCK, NSTEP, N_SEKF_CV+1)

!     Observation screening and spatial / temporal matching
!     -----------------------------------------------------
!     NOBS_SCREEN    : Number of screen level observations within time window
!     NOBS_SEKF_MAX  : Max. number of observations
!     NANAL          : Number of analyses
!     NSCREENTIME    : 'Observation times' for the screen level parameters (HH)
!     NANATIME       : Analyses times within the time window (HH)
!     NSCREENDATE    : 'Observation times' for the screen level parameters (YYYYMMDD)
!     NANADATE       : Analyses times within the time window (YYYYMMDD)
!     NOBS_TSTEP     : Model time step for observations
!     NANA_TSTEP     : Model time step for analyses
!     VSM_FG_OBS_S   : Vol. soil moisture at observation time (screen level variables)
!                               global 5D (NPROMA, NSLAY, NBLOCK, NOBS_SEKF_T/H_MAX, N_SEKF_CV+1)
!     VSM_FG_ANA :     FG volumetric soil moisture at analyses times
!                               global 4D (NPROMA, NSLAY, NBLOCK, NANAL)
!     T2M_FG_OBS_S   : 2m temperature at observation time (screen level parameters)
!     TD2M_FG_OBS_S  : Dew point temperature at observation time (screen level parameters)
!                               global 4D (NPROMA, NBLOCK, NOBS_SEKF_T/H_MAX, N_SEKF_CV+1)
!     T2M_OBS        : 2m temperature observations (analysis)
!     TD2M_OBS       : dew point temperature observations (analysis)
!                               global 3D (NPROMA, NBLOCK, NOBS_SEKF_T/H_MAX)

!     Output from the EKF soil moisture analysis
!     ------------------------------------------
!     NSEKFQ         : Quality flag
!     VSM_ANAL_INC   : Soil moisture analysis increment
!                      (local) 1D (N_SEKF_CV)
!     SEKF_INC       : Soil moisture analysis increments at t0
!                      (global) 3D (NPROMA,NSLAY,1)
!     SEKF_F         : Soil moisture analyses at analyses times
!                      (global) 3D (NPROMA,NSLAY*NANAL,1)
!     VSM_INC_L1     : Increment layer 1 (NPROMA, NBLOCK)
!     VSM_INC_L2     : Increment layer 2 (NPROMA, NBLOCK)
!     VSM_INC_L3     : Increment layer 3 (NPROMA, NBLOCK)
!     SEKF_Q         : SEKF quality flag (NGPTOT,1,1)
!     SEKF_DEBUG     : Debug fields from the local SEKF analysis (8)
!     SEKF_DEBUG_3D  : Debug fields global (NGPTOT,8,1)
!     SEKF_A         : Analysis error (NGPTOT, N_SEKF_CV*N_SEKF_CV,1)
!     SEKF_B         : Background error (NGPTOT, N_SEKF_CV*N_SEKF_CV,1)
!     SEKF_G         : Kalman Gain (NGPTOT, N_SEKF_CV*NOBS_SEKF,1)
!     SEKF_J         : Jacobians (NGPTOT, NOBS_SEKF*N_SEKF_CV,1)

!     Logicals
!     --------
!     LUSEKF_REF     : True if the SEKF soil moisture analysis is used
!                      (nconf = 302)
!     LUSE_T2M       : True if analysed 2 m temperature data are used for the SEKF
!     LUSE_RH2M      : True if analysed 2 m relativ humidity data are used for the SEKF
!     LUSE_ASCAT     : True if ASCAT soil moisture is used for the SEKF

!     Author:
!     M. Drusch *ECMWF* 17/07/07

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: N_SEKF_CV
INTEGER(KIND=JPIM) :: N_SEKF_PT
INTEGER(KIND=JPIM) :: NSLAY

INTEGER(KIND=JPIM) :: NOBS_SCREEN
INTEGER(KIND=JPIM), ALLOCATABLE :: NOBS_ASCAT(:,:)
INTEGER(KIND=JPIM) :: NOBS_ASCAT_TOT
INTEGER(KIND=JPIM) :: NOBS_SEKF_MAX
INTEGER(KIND=JPIM) :: NANAL

INTEGER(KIND=JPIM) :: NREF_BLOCK
INTEGER(KIND=JPIM) :: NREF_GP
INTEGER(KIND=JPIM) :: NSEKFQ

INTEGER(KIND=JPIM) :: NSCREENTIME(N_OBSTIME_MAX)
INTEGER(KIND=JPIM) :: NANATIME(N_ANALTIME_MAX)
INTEGER(KIND=JPIM) :: NSCREENDATE(N_OBSTIME_MAX)
INTEGER(KIND=JPIM) :: NANADATE(N_ANALTIME_MAX)
INTEGER(KIND=JPIM), ALLOCATABLE :: NOBS_TSTEP(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NANA_TSTEP(:)

REAL(KIND=JPRB)    :: VSM_PERT_INC(N_SOILM_MAX)

REAL(KIND=JPRB), ALLOCATABLE :: FKF_TENT_1(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: FKF_TENT_2(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: FKF_TENT_3(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: FKF_TENT_4(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: FKF_TENT(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: FKF_TENQ(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: FKF_TENU(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: FKF_TENV(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: FKF_SURF_SO(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: FKF_SURF_TH(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: FKF_SURF_CR(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: FKF_SURF_LR(:,:,:)

REAL(KIND=JPRB), ALLOCATABLE :: VOL_SM_FG(:,:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: T2M_FG(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: TD2M_FG(:,:,:,:)

!REAL(KIND=JPRB), ALLOCATABLE :: VSM_FG_OBS_S(:,:,:,:,:)
!REAL(KIND=JPRB), ALLOCATABLE :: VSM_FG_ANA(:,:,:,:)
!REAL(KIND=JPRB), ALLOCATABLE :: T2M_FG_OBS_S(:,:,:,:)
!REAL(KIND=JPRB), ALLOCATABLE :: TD2M_FG_OBS_S(:,:,:,:)

REAL(KIND=JPRB), ALLOCATABLE :: T2M_OBS(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: TD2M_OBS(:,:,:)

REAL(KIND=JPRB), ALLOCATABLE :: VSM_PERT_RES(:)

REAL(KIND=JPRB), ALLOCATABLE :: VSM_ANAL_INC(:)
REAL(KIND=JPRB), ALLOCATABLE :: SEKF_INC(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SEKF_F(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: VSM_INC_L1(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: VSM_INC_L2(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: VSM_INC_L3(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SEKF_Q(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SEKF_DEBUG_3D(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SEKF_DEBUG(:)

REAL(KIND=JPRB), ALLOCATABLE :: SEKF_A(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SEKF_B(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SEKF_G(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: SEKF_J(:,:,:)

LOGICAL :: LUSEKF_REF
LOGICAL :: LUSE_T2M, LUSE_RH2M, LUSE_ASCAT


TYPE TYPE_ASCAT_OBS
  REAL(KIND=JPRB)     :: ZOBS
  INTEGER(KIND=JPIM)  :: ISTEP, IPROMA, IGPBLCK, IBODY, IHDR, IGP
END TYPE TYPE_ASCAT_OBS

TYPE(TYPE_ASCAT_OBS), ALLOCATABLE :: YLASCATOBS(:)

!     ------------------------------------------------------------------
END MODULE YOMSEKF
