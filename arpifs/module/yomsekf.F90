MODULE YOMSEKF

USE PARKIND1  ,ONLY : JPIM, JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    Variables for the simplfied EKF soil moisture analysis.
!
!     Control variables for the EKF
!     N_SEKF_CV  :    Number of control variables in the SEKF
!     N_SEKF_PT  :    Number of perturbation run
!     NSLAY      :    Number of perturbed (= analysed soil layers)
!
!     Debugg variables for output
!     NREF_BLOCK
!     NREF_GP
!     Perturbation runs
!     VSM_PERT_INC:   Increments for soil moisture perturbation
!
!     Save tendencies and selected surface forcing from the reference fc
!     FKF_TENT_1  :    Debug field for KF run 1 (4 dim) not used operationally
!     FKF_TENT_2  :    Debug field for KF run 2 (4 dim) not used operationally
!     FKF_TENT_3  :    Debug field for KF run 1 (3 dim) not used operationally
!     FKF_TENT_4  :    Debug field for KF run 2 (3 dim) not used operationally
!
!     FKF_TENT    :    Temperature tendencies from the moist physics parts
!                     (CALLPAR.F90 sections 5 and 6)
!     FKF_TENQ    :    Moisture tendencies from the moist physics parts
!     FKF_TENU    :    Wind tendencies from the moist physics parts
!     FKF_TENV    :    Wind tendencies from the moist physics parts
!                     KF_TEN* are global 4D (NPROMA, NLEV, NBLOCK, NSTEP)
!     FKF_SURF_SO :    Net surface radiation (solar) at the surface (W/m2)
!     FKF_SURF_TH :    Net surface radiation (thermal) at the surface (W/m2)
!     FKF_SURF_CR :    Convective rain at the surface
!     FKF_SURF_LR :    Large scale rain at the surface
!                     KF_SURF_* are global 3D (NPROMA, NBLOCK, NSTEP)
!
!     Store bg fields from the reference and the perturbed runs
!     VOL_SM_FG  :    Volumetric soil moisture from the fg & pert. runs
!     T2M_FG     :    Temperature at 2 m from the fg & pert. runs
!     TD2M_FG    :    Dew point temperature at 2 m from the fg & pert. runs
!		      *FG are global 5D (NPROMA, NSLAY, NBLOCK, NSTEP, N_SEKF_CV+1)
!
!     Observation screening and spatial / temporal matching
!     NOBS_SEKF_T:    Number of temperature observations available
!     NOBS_SEKF_H:    Number of humidity observations available
!                     global 2D (NPROMA, NBLOCK)
!     NOBS_SEKF_T_MAX:Max. number of temperature observations available
!     NOBS_SEKF_H_MAX:Max. number of humidity observations available
!     NOBSTIME_ANAL:  'Observation times' for the analyses
!     NOBS_TSTEP:     Model time step for observations
!     VSM_FG_OBS_T:   Vol. soil moisture at observation time (2m temperatures)
!     VSM_FG_OBS_H:   Vol. soil moisture at observation time (2m rel. humidity)
!		      global 5D (NPROMA, NSLAY, NBLOCK, NOBS_SEKF_T/H, N_SEKF_CV+1)
!     T2M_FG_OBS_T:   2m temperature at observation time (2m temperatures)
!     T2M_FG_OBS_H:   2m temperature at observation time (2m rel. humidity)
!     TD2M_FG_OBS_T:  Dew point temperature at observation time (temperature)
!     TD2M_FG_OBS_H:  Dew point temperature at observation time (2m rel. humidity)
!		      global 4D (NPROMA, NBLOCK, NOBS_SEKF_T/H, N_SEKF_CV+1)
!     T2M_OBS     :   2m temperature observations (analysis)
!     TD2M_OBS    :   dew point temperature observations (analysis)
!		      global 3D (NPROMA, NBLOCK, NOBS_SEKF_T/H)
!     
!     Gain computation, minimization, and error propagation
!
!     Logicals ...
!     LUSEKF_REF :    True if the SEKF soil moisture analysis is used
!                     (nconf = 302)
!     LUSE_SLP_T :    True if analysed 2 m temperature data are used for the SEKF
!     LUSE_SLP_H :    True if analysed 2 m relativ humidity data are used for the SEKF
!
!     Author:
!     M. Drusch *ECMWF* 08/06/05
!
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: N_SEKF_CV
INTEGER(KIND=JPIM) :: N_SEKF_PT
INTEGER(KIND=JPIM) :: NSLAY

INTEGER(KIND=JPIM) :: NOBS_SEKF_T_MAX
INTEGER(KIND=JPIM) :: NOBS_SEKF_H_MAX

INTEGER(KIND=JPIM) :: NREF_BLOCK
INTEGER(KIND=JPIM) :: NREF_GP

INTEGER(KIND=JPIM), ALLOCATABLE :: NOBS_SEKF_T(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NOBS_SEKF_H(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NOBSTIME_ANAL(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NOBS_TSTEP(:)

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

REAL(KIND=JPRB), ALLOCATABLE :: VSM_FG_OBS_T(:,:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: VSM_FG_OBS_H(:,:,:,:,:)

REAL(KIND=JPRB), ALLOCATABLE :: T2M_FG_OBS_T(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: T2M_FG_OBS_H(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: TD2M_FG_OBS_T(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: TD2M_FG_OBS_H(:,:,:,:)

REAL(KIND=JPRB), ALLOCATABLE :: T2M_OBS(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: TD2M_OBS(:,:,:)

REAL(KIND=JPRB), ALLOCATABLE :: VSM_PERT_INC(:)

LOGICAL :: LUSEKF_REF
LOGICAL :: LUSE_SLP_T, LUSE_SLP_H

!     ------------------------------------------------------------------
END MODULE YOMSEKF
