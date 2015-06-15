SUBROUTINE ONEDVAR_RAINTB ( KSTART, KEND, &
 &      KASSIM_MODE, &   ! in: Passive or active assimilation?
 &      pt         , &   ! in:  3-d temperature
 &      pq         , &   ! in:  3-d spec. humidity
 &      pten_t     , &   ! in:  3-d temperature tendency 
 &      pten_q     , &   ! in:  3-d spec. humidity tendency         
 &      prain      , &   ! in:  3-d liquid precipitation
 &      psnow      , &   ! in:  3-d solid precipitation       
 &      pclfr      , &   ! in:  3-d cloud fraction    
 &      pcllw      , &   ! in:  3-d cloud liquid water content   
 &      pcliw      , &   ! in:  3-d cloud ice water content               
 &      pt_2m      , &   ! in:  2-d temperature @ 2m
 &      pq_2m      , &   ! in:  2-d spec. humidity @ 2m
 &      ptd_2m     , &   ! in:  2-d dew-point temperature @ 2m
 &      pu_star    , &   ! in:  2-d wind stress, u
 &      pv_star    , &   ! in:  2-d wind stress, v                             
 &      pu_10m_fg  , &   ! in:  2-d wind speed, u @ 10m, FG
 &      pv_10m_fg  , &   ! in:  2-d wind speed, v @ 10m, FG
 &      psh_sfc    , &   ! in:  2-d sensible heat flux @ sfc
 &      plh_sfc    , &   ! in:  2-d latent heat flux @ sfc
 &      psea_ice   , &   ! in:  2-d sea-ice matrix
 &      pland_sea  , &   ! in:  2-d land-sea matrix
 &      p_sfc      , &   ! in:  2-d pressure @ sfc
 &      pt_sfc     , &   ! in:  2-d skin temperature @ sfc   
! Observations:
 &      ptb_obs    , &   ! in:  3-d radiance      
 &      pslat_obs  , &   ! in:  2-d sin latitude
 &      pclon_obs  , &   ! in:  2-d cos longitude
 &      pslon_obs  , &   ! in:  2-d sin longitude
 &      ksat_obs   , &   ! in:  2-d satellite ID
 &      kfov_obs   , &   ! in:  2-d IFOV number  
 &      pzen_obs   , &   ! in:  2-d zenith angle
! Retrievals:
 &      kid_dv     , &   ! out: q/c indicator (0 = OK)                        
 &      kit_dv     , &   ! out: no. of iterations  
 &      kis_dv     , &   ! out: no. of simulations    
 &      pepsg      , &   ! out: ratio of norm of cost function gradients  
 &      kim_dv     , &   ! out: M1QN3 minimisation failure code (0 = OK)                        
 &      p_fg       , &   ! out: 3-d pressure
 &      pt_an      , &   ! out: 3-d temperature
 &      pq_an      , &   ! out: 3-d spec. humidity
 &      prr_fg     , &   ! out: 3-d rain, FG
 &      prs_fg     , &   ! out: 3-d snow, FG
 &      prl_fg     , &   ! out: 3-d cloud water, FG
 &      pri_fg     , &   ! out: 3-d cloud ice, FG
 &      prc_fg     , &   ! out: 3-d cloud cover, FG
 &      prr_an     , &   ! out: 3-d rain, AN
 &      prs_an     , &   ! out: 3-d snow, AN
 &      prl_an     , &   ! out: 3-d cloud water, AN
 &      pri_an     , &   ! out: 3-d cloud ice, AN
 &      prc_an     , &   ! out: 3-d cloud cover, AN
 &      pu_10m_an  , &   ! out: 2-d 10m u wind, AN 
 &      pv_10m_an  , &   ! out: 2-d 10m v wind, AN 
 &      prst_fg    , &   ! out: 2-d strat. precip. @ sfc, FG 
 &      prco_fg    , &   ! out: 2-d conv.  precip. @ sfc, FG 
 &      prst_an    , &   ! out: 2-d strat. precip. @ sfc, AN 
 &      prco_an    , &   ! out: 2-d conv.  precip. @ sfc, AN 
 &      ptcwv_fg   , &   ! out: 2-d total column water vapor, FG
 &      ptcwv_an   , &   ! out: 2-d total column water vapor, AN
 &      ptcwv_fg_er, &   ! out: 2-d total column water vapor error
 &      ptcwv_an_er, &   ! out: 2-d total column water vapor error
 &      pco        , &   ! out: 2-d cost function ratio, Jo_1/Jo_n 
 &      ptb_fg     , &   ! out: 3-d radiance, FG
 &      ptb_an     , &   ! out: 3-d radiance, AN
 &      ptb_er     , &   ! out: 3-d radiance, OBS-Err.
 &      ptb_bi     , &   ! out: 3-d radiance, Bias 
 &      ptb_fg_3d  , &   ! out: 3-d radiance, FG from 3D model clouds not 1D 
 &      p1ddiag     )    ! out: 2-d diagnostics of rain and cloud
     
!**** 1D-Var in clouds/precipitation for SSM/I radiances

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     Activates 1D-Var retrievals of TCWV using SSM/I TB's on gridpoint locations by:
!     1. Selecting active profiles and active channels
!     2. Applying a bias-correction to active channels
!     3. Interpolating background error standard deviations to grid point locations
!     4. Calculating BG-equivalent TB's, initializing cost-function
!     5. Minimizing the cost-function for new humidity variable
!     6. Calculating AN-equivalent TB's, analyzed TCWV and error (by fit)

!     ONEDVAR_RAINTB is called from EC_PHYS, ONEDVAR_RAINTB_HLP. It is called twice:

!     1. On the first trajectory of the 4D-var minimisation, when
!        the 1D-Var retrieval is run.

!     2. On the final trajectory of the 4D-Var minimisation, when
!        TBs are calculated from the analysis state. No retrieval is done.

!     ifail = 0 => OK; Any bits set = passive obs or failure
!     ifail = -1 reserved as an initialisation value to indicate coding errors


!     Modifications:

!     A. Geer     4-Apr-2006   Add 10m wind to control vector; check Tb analysis
!                              departures; new bitwise failure codes (ifail)
!     A. Geer    23-Oct-2006   Check M1QN3 minimisation, info to ODB   
!     C. O'Dell   17-Oct-2006  Multiple changes to allow for multiple sensors (still one
!                              sensor per profile only).  In particular, call to screening
!                              now performed INSIDE the profile loop.  Other small changes as well.
!     A. Geer    12-Dec-2006   Streamline the optional linearity test
!     C. O'Dell  15-Jan-2007   Finalize code changes for multiple sensors
!     A. Geer    06-Mar-2007   More code changes for multiple sensors. Calculate 4D-analysed 
!                              Tb and also use the 3D rain fields. Tidy code. 
!     A. Geer    12-Nov-2007   Relax FG departure limits

!**** MODULES
USE YOMLUN   , ONLY: NULERR
USE YOMVAR   , ONLY: NUPTRA
USE YOMANCS  , ONLY: RMDI 

!* KIND     
USE PARKIND1     , ONLY: JPIM, JPRB
USE YOMHOOK      , ONLY: LHOOK,   DR_HOOK

!* IFS
USE YOMDIM       , ONLY: YRDIM
USE YOMDIMV      , ONLY: YRDIMV
USE YOMCST       , ONLY: RG, RPI

!* 1D-VAR
USE PARONEDVAR, ONLY: N_MAX, NMAX_CHANNELS, N_MODE, RQ_MIN
USE YOMONEDVAR, ONLY: LERAIN_ANERR, LERAIN_LINTEST, RAN_ERR, RCOR_T, &
 &  RCOR_Q, RLIMIT_INC, RSIG_UV10, RLIMIT_AN_DEP, RCONVERGENCE, REPSG_MAX, &
 &  RLIMIT_ERR, ONEDVAR_ID, STREAM1D_PASSIVE, LERAIN_ADJTEST, &
 &  IFAIL_SENSOR, IFAIL_TCWV_INCREMENT, IFAIL_AN_TB_DEPAR, IFAIL_TB_INCREMENT, &
 &  IFAIL_COST_FUNCTION, IFAIL_NO_CONVERGENCE, IFAIL_MINIM_FAILED, &
 &  IFAIL_NO_ITERATIONS, IFAIL_CLEAR, IFAIL_PASSIVE, LERAIN_CLEARSKY, &
 &  IFAIL_FG_T_Q                 
USE YOM_PTR_SSMI, ONLY: MFLDS_1DDIAG, &
 &  M_TCWV_3D, M_RWP_3D, M_SWP_3D, M_CWP_3D, M_IWP_3D, M_RA_3D, M_SN_3D, &
 &  M_TCWV_FG, M_RWP_FG, M_SWP_FG, M_CWP_FG, M_IWP_FG, M_RA_FG, M_SN_FG, &
 &  M_TCWV_AN, M_RWP_AN, M_SWP_AN, M_CWP_AN, M_IWP_AN, M_RA_AN, M_SN_AN 

IMPLICIT NONE                         

!**** VARIABLES
!* IN/OUTPUT
INTEGER (KIND=JPIM), INTENT (IN) :: KSTART, KEND
INTEGER (KIND=JPIM), INTENT (IN) :: KASSIM_MODE

REAL (KIND=JPRB), INTENT (IN), DIMENSION (YRDIM%NPROMA,YRDIMV%NFLEVG) :: &
 & PT, PQ, PTEN_T, PTEN_Q, PRAIN, PSNOW, PCLFR,  PCLLW,  PCLIW   
                                                                      
REAL (KIND=JPRB), INTENT (IN), DIMENSION (YRDIM%NPROMA) :: &
 & PT_2M, PQ_2M, PTD_2M, PU_STAR, PV_STAR, PU_10M_FG, PV_10M_FG, &
 & PSH_SFC, PLH_SFC, PSEA_ICE, PLAND_SEA, P_SFC, PT_SFC
  
REAL (KIND=JPRB), INTENT (IN), DIMENSION (YRDIM%NPROMA,NMAX_CHANNELS) :: &
 & PTB_OBS
 
REAL (KIND=JPRB), INTENT (IN), DIMENSION (YRDIM%NPROMA) :: &
 & PSLAT_OBS, PSLON_OBS, PCLON_OBS, PZEN_OBS 
   
REAL (KIND=JPRB), INTENT (OUT), DIMENSION (YRDIM%NPROMA,YRDIMV%NFLEVG) ::  &  
  & PT_AN    , &   
  & PQ_AN    , &
  & P_FG     , &
  & PRR_FG   , &   ! out: 3-d rain, FG
  & prs_fg   , &   ! out: 3-d snow, FG
  & prl_fg   , &   ! out: 3-d cloud water, FG
  & pri_fg   , &   ! out: 3-d cloud ice, FG
  & prc_fg   , &   ! out: 3-d cloud cover, FG
  & prr_an   , &   ! out: 3-d rain, AN
  & prs_an   , &   ! out: 3-d snow, AN
  & prl_an   , &   ! out: 3-d cloud water, AN
  & pri_an   , &   ! out: 3-d cloud ice, AN
  & prc_an         ! out: 3-d cloud cover, AN

REAL (KIND=JPRB), INTENT (OUT), DIMENSION (YRDIM%NPROMA) ::  &
  & PU_10M_AN  , &    ! out: 2-d 10m wind u, AN
  & pv_10m_an  , &    ! out: 2-d 10m wind v, AN
  & ptcwv_fg   , &    ! out: 2-d TCWV, FG
  & ptcwv_an   , &    ! out: 2-d TCWV, AN
  & ptcwv_fg_er, &    ! out: 2-d TCWV, FG-Error
  & ptcwv_an_er, &    ! out: 2-d TCWV, FG-Error
  & prst_fg    , &    ! out: 2-d strat. precip. @ sfc, FG
  & prco_fg    , &    ! out: 2-d conv.  precip. @ sfc, FG
  & prst_an    , &    ! out: 2-d strat. precip. @ sfc, AN
  & prco_an    , &    ! out: 2-d conv.  precip. @ sfc, AN
  & pco               ! out: 2-d cost function ratio, Jo_1/Jo_n 
  
REAL (KIND=JPRB), INTENT (OUT), DIMENSION (YRDIM%NPROMA,NMAX_CHANNELS) :: &
  & PTB_FG     , &    ! out: 3-d TB, FG
  & ptb_an     , &    ! out: 3-d TB, AN
  & ptb_er     , &    ! out: 3-d TB, Error
  & ptb_bi     , &    ! out: 3-d TB, Bias
  & ptb_fg_3d         ! out: 3-d TB, Cost

REAL (KIND=JPRB), INTENT (OUT), DIMENSION (YRDIM%NPROMA, MFLDS_1DDIAG) :: P1DDIAG

INTEGER (KIND=JPIM), INTENT (OUT), DIMENSION (YRDIM%NPROMA)      :: KID_DV
INTEGER (KIND=JPIM), INTENT (OUT), DIMENSION (YRDIM%NPROMA)      :: KIT_DV, KIM_DV, KIS_DV
REAL (KIND=JPRB), INTENT (OUT), DIMENSION (YRDIM%NPROMA)         :: PEPSG
INTEGER (KIND=JPIM), INTENT ( IN), DIMENSION (YRDIM%NPROMA)      :: KSAT_OBS  ,  KFOV_OBS 
                   
!* other
REAL (KIND=JPRB), DIMENSION (YRDIMV%NFLEVG)    :: ZSIG_T, ZSIG_Q, ZDP
REAL (KIND=JPRB), DIMENSION (YRDIM%NPROMA,YRDIMV%NFLEVG+1)  :: ZPH_FG
REAL (KIND=JPRB), DIMENSION (YRDIM%NPROMA,YRDIMV%NFLEVG)    :: ZT, ZQ

REAL (KIND=JPRB) :: ZLAT_OBS_RAD, ZLON_OBS_RAD, ZEPS, ZAN_DEP_GROWTH
REAL (KIND=JPRB) :: ZXJ_S, ZXJ_E, ZDXN_MIN, ZEPS_G, ZDJ_1, ZDTB_NORM, Z1D_TCWV_A, Z1D_TCWV_B
REAL (KIND=JPRB), DIMENSION (0:N_MAX) :: ZXJ_O, ZXJ_B

REAL    (KIND=JPRB), ALLOCATABLE :: ZRZ (:), ZXN (:), ZDJ (:)
INTEGER (KIND=JPIM), ALLOCATABLE :: IZ (:)

INTEGER (KIND=JPIM) :: I_WORK, J_WORK, I_ITER, I_SIMUL, I1D_X, I1D_Y, I1D_Z, I_PRINT
INTEGER (KIND=JPIM) :: I_PROF, J_LEV, I_LEV, IY, JY, IX, JX, IXX, INFO
INTEGER (KIND=JPIM) :: IFAIL, INUMB, IPROMA, ISTGLO, IOPT
INTEGER (KIND=JPIM) :: ISAT
LOGICAL :: LL_ESSL, LL_DEPAR, LLXZ_ALLOCATED, LLY_ALLOCATED, LLXY_ALLOCATED
LOGICAL :: LLCONTINUE_CLEARSKY
INTEGER (KIND=JPIM) :: IMINIM_MODE  
REAL (KIND=JPRB), DIMENSION (YRDIM%NPROMA,NMAX_CHANNELS) :: ZTB_FG_3D_CLEAR
 
!* 1D-VAR   
REAL (KIND=JPRB), ALLOCATABLE, DIMENSION (:)   :: ZWORK                                     ! for Lapack subroutine
REAL (KIND=JPRB), ALLOCATABLE, DIMENSION (:)   :: Z1D_X_FG, Z1D_X_AN, ZZ1D_X_FG, Z1D_X_SIGB ! control variables
REAL (KIND=JPRB), ALLOCATABLE, DIMENSION (:)   :: Z1D_X_TL, Z1D_XT_TL
REAL (KIND=JPRB), ALLOCATABLE, DIMENSION (:)   :: Z1D_X_XT, Z1D_X_XT_AN                     ! extra fields
REAL (KIND=JPRB), ALLOCATABLE, DIMENSION (:)   :: Z1D_B_EVAL, ZZ1D_B_EVAL                   ! eigenvalues B

! background covariance matrices (B) and (B^-1)
REAL (KIND=JPRB), ALLOCATABLE, DIMENSION (:,:) :: ZZ1D_B, Z1D_B, Z1D_B_EVEC, ZZ1D_B_EVEC     

REAL (KIND=JPRB), ALLOCATABLE, DIMENSION (:,:) :: Z1D_HT, Z1D_HBHT, Z1D_A_B, Z1D_A_O, Z1D_A, ZIDENTITY

! Lower-triangular packed B  
REAL (KIND=JPRB), ALLOCATABLE, DIMENSION (:)   :: Z1D_B_PACKED                                                   

REAL (KIND=JPRB), ALLOCATABLE, DIMENSION (:,:) :: ZZ1D_X, ZZ1D_Y, ZZ1D_X_XT           
REAL (KIND=JPRB), ALLOCATABLE, DIMENSION (:,:) :: Z1D_DJ_O, Z1D_DJ_OX

! observation covariance matrices (R) and (R^-1)
REAL (KIND=JPRB), ALLOCATABLE, DIMENSION (:,:) :: Z1D_R, Z1D_R_INV        

! observed radiances [K]                   
REAL (KIND=JPRB), ALLOCATABLE, DIMENSION (:)   :: Z1D_Y, Z1D_Y_AN, Z1D_Y_FG, Z1D_Y_LIN       

REAL (KIND=JPRB) :: ZHOOK_HANDLE

!* Externals
EXTERNAL EUCLID_1DV, CTONB_1DV, CTCAB_1DV

!* External functions
LOGICAL, EXTERNAL :: ONEDVAR_PASSIVE_OK

!* INTERFACES
#include "onedvar_fstscrn.intfb.h"
#include "onedvar_screen.intfb.h"
#include "onedvar_obsop.intfb.h"
#include "onedvar_obsop_gr.intfb.h"
#include "onedvar_simul.intfb.h"
#include "onedvar_get_bgsig.intfb.h"
#include "onedvar_lintest.intfb.h"
#include "onedvar_adjoint_test.intfb.h"
#include "onedvar_find_satsens.intfb.h"
#include "matrixin.intfb.h"
#include "onedvar_diagnostics.intfb.h"

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_RAINTB',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & NPROMA=>YRDIM%NPROMA)

!* START 
LL_ESSL    = .TRUE.
I_PRINT    = 0
INUMB      = 1
INFO       = 0
IPROMA     = NPROMA
LLXZ_ALLOCATED = .FALSE.
LLY_ALLOCATED = .FALSE.
LLXY_ALLOCATED = .FALSE.
I1D_Z  = 7 * NFLEVG + 14  ! lots of other stuff, including skin temperature

! Initialise 4D-Var and 1D-Var observation output. Used by hdepart.F90 and in 
! other places even when the 1D-Var retrieval failed: these must be 
! flagged as RMDI.
PTCWV_FG (KSTART:KEND) = RMDI
PTCWV_AN (KSTART:KEND) = RMDI
PTCWV_FG_ER (KSTART:KEND) = RMDI
PTCWV_AN_ER (KSTART:KEND) = RMDI
PTB_FG (KSTART:KEND,:) = RMDI  
PTB_AN (KSTART:KEND,:) = RMDI      
PTB_ER (KSTART:KEND,:) = RMDI     
PTB_BI (KSTART:KEND,:) = RMDI     
PTB_FG_3D (KSTART:KEND,:) = RMDI             
ZTB_FG_3D_CLEAR (KSTART:KEND,:) = RMDI            

! Initialise 1D-Var specific output
KIT_DV (KSTART:KEND) = 0 
KIM_DV (KSTART:KEND) = 0 
KIS_DV (KSTART:KEND) = 0 
KID_DV (KSTART:KEND) = 0
PEPSG (KSTART:KEND)  = RMDI 
PRST_FG (KSTART:KEND) = RMDI
PRCO_FG (KSTART:KEND) = RMDI
PRST_AN (KSTART:KEND) = RMDI
PRCO_AN (KSTART:KEND) = RMDI
PCO (KSTART:KEND) = RMDI
PU_10M_AN (KSTART:KEND) = RMDI
PV_10M_AN (KSTART:KEND) = RMDI
P_FG (KSTART:KEND,:) = RMDI
PRR_FG (KSTART:KEND,:) = RMDI
PRS_FG (KSTART:KEND,:) = RMDI
PRL_FG (KSTART:KEND,:) = RMDI
PRI_FG (KSTART:KEND,:) = RMDI
PRC_FG (KSTART:KEND,:) = RMDI
PT_AN (KSTART:KEND,:) = RMDI    
PQ_AN (KSTART:KEND,:) = RMDI   
PRR_AN (KSTART:KEND,:) = RMDI  
PRS_AN (KSTART:KEND,:) = RMDI 
PRL_AN (KSTART:KEND,:) = RMDI 
PRI_AN (KSTART:KEND,:) = RMDI
PRC_AN (KSTART:KEND,:) = RMDI        
P1DDIAG (KSTART:KEND,:) = RMDI

ZT (1:IPROMA,1:NFLEVG) = PT (1:IPROMA,1:NFLEVG)
ZQ (1:IPROMA,1:NFLEVG) = PQ (1:IPROMA,1:NFLEVG)
   
DO I_PROF = KSTART, KEND  ! loop over active profiles
  ISTGLO = I_PROF 

  !----------------------------------------------------------------------------
  ! 1.0 Screening of observation and first guess
  !----------------------------------------------------------------------------

  ! find isat using satellite id number
  CALL ONEDVAR_FIND_SATSENS( KSAT_OBS(I_PROF), ISAT)
  IF (ISAT == 0) THEN
    ! failed: not a recognized sensor
    KID_DV(I_PROF) = IBSET(KID_DV(I_PROF),IFAIL_SENSOR) 
    CYCLE
  ENDIF
      
  ! Set dimensions for various arrays (control vector, obs vector, extra vector, associated matrices)
  I1D_X  = 2 * NFLEVG + 2   ! T & Q profiles + u and v 10m wind speeds
  I1D_Y = ONEDVAR_ID(ISAT) % NCHANNELS

  ! Passively monitored observations are flagged 
  IF (KASSIM_MODE == STREAM1D_PASSIVE) THEN
    KID_DV(I_PROF) = IBSET (KID_DV(I_PROF), IFAIL_PASSIVE)
  ENDIF

  ! Call fast screen test
  CALL ONEDVAR_FSTSCRN(ONEDVAR_ID(ISAT) % SENSID, I1D_Y, &
    & PTB_OBS(I_PROF,1:I1D_Y), PSLAT_OBS(I_PROF), PSEA_ICE(I_PROF), &
    & PLAND_SEA(I_PROF), PT_SFC(I_PROF), KID_DV(I_PROF))
    
  ! Continue processing successful observations (either active or passive) 
  IF ( .NOT. ONEDVAR_PASSIVE_OK(KID_DV(I_PROF)) ) CYCLE
               
  ! get lat and longitude in radians
  ZLAT_OBS_RAD = ASIN (PSLAT_OBS (I_PROF))
  ZLON_OBS_RAD = ACOS (PCLON_OBS (I_PROF))
  IF (PSLON_OBS (I_PROF) <= 0.0_JPRB) ZLON_OBS_RAD = -1.0_JPRB * ZLON_OBS_RAD 
                
  CALL ONEDVAR_SCREEN( INUMB, I1D_X     , &   ! in: scalar
   &      i1d_y, i1d_z     , &   ! in: scalar
   &      isat             , &   ! in:  satellite index number
   &      kfov_obs(i_prof) , &   ! in:  IFOV number
   &      zt(i_prof,:)     , &   ! in:  temperature profile
   &      zq(i_prof,:)     , &   ! in:  spec. humidity profile
   &      pten_t(i_prof,:) , &   ! in:  temperature tendency profile
   &      pten_q(i_prof,:) , &   ! in:  temperature tendency profile       
   &      prain(i_prof,:)  , &   ! in:  liquid precipitation profile 
   &      psnow(i_prof,:)  , &   ! in:  solid precipitation profile 
   &      pclfr(i_prof,:)  , &   ! in:  3-d cloud fraction    
   &      pcllw(i_prof,:)  , &   ! in:  3-d cloud liquid water content   
   &      pcliw(i_prof,:)  , &   ! in:  3-d cloud ice water content      
   &      pt_2m(i_prof)    , &   ! in:  temperature @ 2m
   &      pq_2m(i_prof)    , &   ! in:  spec. humidity @ 2m
   &      ptd_2m(i_prof)   , &   ! in:  dew-point temperature @ 2m
   &      pu_star(i_prof)  , &   ! in:  wind stress, u
   &      pv_star(i_prof)  , &   ! in:  wind stress, v                             
   &      pu_10m_fg(i_prof), &   ! in:  wind speed, u @ 10m
   &      pv_10m_fg(i_prof), &   ! in:  wind speed, v @ 10m
   &      psh_sfc(i_prof)  , &   ! in:  sensible heat flux @ sfc
   &      plh_sfc(i_prof)  , &   ! in:  latent heat flux @ sfc
   &      psea_ice(i_prof) , &   ! in:  sea-ice matrix
   &      pland_sea(i_prof), &   ! in:  land-sea matrix
   &      p_sfc(i_prof)    , &   ! in:  pressure @ sfc
   &      pt_sfc(i_prof)   , &   ! in:  skin temperature @ sfc
   &      pzen_obs(i_prof) , &   ! in:  zenith angle [degrees]   
   &      zlat_obs_rad     , &   ! in:  observation longitude [radians]   
   &      zlon_obs_rad     , &   ! in:  observation latitude [radians]   
   &      ptb_obs(i_prof,1:i1d_y), &   ! in: observed radiances 
   &      p_fg(i_prof,:)   , &   ! out: pressure profile FG
   &      zph_fg(i_prof,:) , &   ! out: half-pressure profile FG
   &      prr_fg(i_prof,:) , &   ! out: rain rate profile FG
   &      prs_fg(i_prof,:) , &   ! out: snow rate profile FG
   &      prl_fg(i_prof,:) , &   ! out: liq cloud profile FG
   &      pri_fg(i_prof,:) , &   ! out: ice cloud profile FG
   &      prc_fg(i_prof,:) , &   ! out: cloud fraction profile FG
   &      prst_fg(i_prof)  , &   ! out: stratiform rain FG
   &      prco_fg(i_prof)  , &   ! out: convective rain FG
   &      ptcwv_fg(i_prof) , &   ! out: tcwv fg 
   &      ptb_bi(i_prof,1:i1d_y) , &   ! out: TB bias array
   &      ptb_fg(i_prof,1:i1d_y) , &   ! out: TB first-guess array
   &      ptb_fg_3d(i_prof,1:i1d_y), &   ! out: TB first-guess array
   &      ztb_fg_3d_clear(i_prof,1:i1d_y), &   ! out: TB clear sky 3D
   &      kid_dv(i_prof))        ! out: onedvar failure code

  ! Skip profile if it failed sanity checks on T and q profile
  IF ( BTEST(KID_DV(I_PROF), IFAIL_FG_T_Q) ) CYCLE
  
  ! 3D trajectory diagnostics
  CALL ONEDVAR_DIAGNOSTICS ( 1, 1, 1, &  
    & P_SFC(I_PROF), &             ! in: pressure @ sfc
    & zt(i_prof,:), &              ! in: temperature
    & zq(i_prof,:), &              ! in: spec. humidity
    & prain(i_prof,:), &           ! in: rain
    & psnow(i_prof,:), &           ! in: snow
    & pcllw(i_prof,:), &           ! in: cloud water
    & pcliw(i_prof,:), &           ! in: cloud ice
    & p1ddiag(i_prof,m_tcwv_3d), & ! out: total column water vapour
    & p1ddiag(i_prof,m_rwp_3d), &  ! out: rain water path
    & p1ddiag(i_prof,m_swp_3d), &  ! out: snow water path
    & p1ddiag(i_prof,m_cwp_3d), &  ! out: cloud water path
    & p1ddiag(i_prof,m_iwp_3d), &  ! out: cloud ice water path
    & p1ddiag(i_prof,m_ra_3d), &   ! out: surface rain rate
    & p1ddiag(i_prof,m_sn_3d)  )   ! out: surface snow rate       

  ! 1DVAR FG diagnostics (cloud inputs are initialised to zero in 
  ! onedvar_screen whether or not moist physics is run.)
  CALL ONEDVAR_DIAGNOSTICS ( 1, 1, 1, &     
    & P_SFC(I_PROF), &             ! in: pressure @ sfc
    & zt(i_prof,:), &              ! in: temperature
    & zq(i_prof,:), &              ! in: spec. humidity
    & prr_fg(i_prof,:), &          ! in: rain
    & prs_fg(i_prof,:), &          ! in: snow
    & prl_fg(i_prof,:), &          ! in: cloud water
    & pri_fg(i_prof,:), &          ! in: cloud ice
    & p1ddiag(i_prof,m_tcwv_fg), & ! out: total column water vapour
    & p1ddiag(i_prof,m_rwp_fg), &  ! out: rain water path
    & p1ddiag(i_prof,m_swp_fg), &  ! out: snow water path
    & p1ddiag(i_prof,m_cwp_fg), &  ! out: cloud water path
    & p1ddiag(i_prof,m_iwp_fg), &  ! out: cloud ice water path
    & p1ddiag(i_prof,m_ra_fg), &   ! out: surface rain rate
    & p1ddiag(i_prof,m_sn_fg)  )   ! out: surface snow rate       

  ! Only do a retrieval on successful active observations (and optionally
  ! for clear sky profiles too)     
  LLCONTINUE_CLEARSKY = (KID_DV(I_PROF) == IBSET(0, IFAIL_CLEAR)) .AND. LERAIN_CLEARSKY
  IF (KID_DV(I_PROF) /= 0 .AND. (.NOT. LLCONTINUE_CLEARSKY) ) CYCLE 

  ! Only do a retrieval on the first guess trajectory
  IF (NUPTRA /= 0 ) CYCLE

  !----------------------------------------------------------------------------
  ! 2.0 1D-Var retrieval
  !----------------------------------------------------------------------------

  ! Deallocate all the relevant variables if their size has changed
  IF (LLXZ_ALLOCATED) THEN
    IF (SIZE(Z1D_X_FG) /= I1D_X) THEN
      DEALLOCATE (ZXN, ZDJ, ZRZ, IZ)    
      DEALLOCATE (ZZ1D_X_FG, Z1D_X_FG, Z1D_X_SIGB, Z1D_X_AN, Z1D_X_XT, Z1D_X_TL)
      DEALLOCATE (ZZ1D_X, ZZ1D_X_XT, ZWORK, Z1D_XT_TL)
      DEALLOCATE (Z1D_DJ_OX, Z1D_A_B, Z1D_A_O, Z1D_A, ZZ1D_B, Z1D_X_XT_AN)
      DEALLOCATE (Z1D_B, Z1D_B_PACKED, Z1D_B_EVAL, Z1D_B_EVEC, ZZ1D_B_EVAL, ZZ1D_B_EVEC)
      DEALLOCATE (ZIDENTITY)
      LLXZ_ALLOCATED = .FALSE.
    ENDIF
  ENDIF            
  IF (LLY_ALLOCATED) THEN
    IF (SIZE(Z1D_Y) /= I1D_Y) THEN 
      DEALLOCATE (Z1D_Y, Z1D_Y_AN, Z1D_Y_FG, Z1D_Y_LIN, Z1D_R, Z1D_R_INV, ZZ1D_Y, Z1D_HBHT, Z1D_DJ_O)
      LLY_ALLOCATED = .FALSE.
   ENDIF
  ENDIF            
  IF (LLXY_ALLOCATED) THEN 
    IF ((SIZE(Z1D_HT,1) /= I1D_X)  .OR.  (SIZE(Z1D_HT,2) /= I1D_Y)) THEN
      DEALLOCATE(Z1D_HT)
      LLXY_ALLOCATED = .FALSE.
    ENDIF
  ENDIF
      
  !* Allocate 1D-Var OBS arrays
  I_WORK = I1D_X * 64
  J_WORK = I1D_X * 10      
  IF (.NOT. LLXZ_ALLOCATED) THEN
    ALLOCATE (ZWORK      (I_WORK))   
    ALLOCATE (Z1D_X_FG   (I1D_X))
    ALLOCATE (Z1D_X_SIGB (I1D_X))
    ALLOCATE (ZZ1D_X_FG  (I1D_X))
    ALLOCATE (Z1D_X_AN   (I1D_X))
    ALLOCATE (Z1D_X_TL   (I1D_X))
    ALLOCATE (Z1D_XT_TL  (I1D_Z))
    ALLOCATE (Z1D_X_XT   (I1D_Z))
    ALLOCATE (Z1D_B        (I1D_X,I1D_X)) 
    ALLOCATE (Z1D_B_PACKED (I1D_X*(I1D_X+1)/2))
    ALLOCATE (Z1D_B_EVAL   (I1D_X))
    ALLOCATE (Z1D_B_EVEC   (I1D_X,I1D_X))
    ALLOCATE (ZZ1D_B_EVAL  (I1D_X))
    ALLOCATE (ZZ1D_B_EVEC  (I1D_X,I1D_X))
    ALLOCATE (ZXN (I1D_X))
    ALLOCATE (ZDJ (I1D_X))
    ALLOCATE (ZRZ (J_WORK))
    ALLOCATE (IZ (5))
    ALLOCATE (ZZ1D_X    (INUMB,I1D_X))
    ALLOCATE (Z1D_X_XT_AN (I1D_Z))
    ALLOCATE (ZZ1D_B      (I1D_X,I1D_X))
    ALLOCATE (Z1D_A       (I1D_X,I1D_X))
    ALLOCATE (Z1D_A_B     (I1D_X,I1D_X))
    ALLOCATE (Z1D_A_O     (I1D_X,I1D_X))
    ALLOCATE (Z1D_DJ_OX   (INUMB,I1D_X))
    ALLOCATE (ZZ1D_X_XT (INUMB,I1D_Z)) 
    ALLOCATE (ZIDENTITY   (I1D_X,I1D_X))
    LLXZ_ALLOCATED = .TRUE.
  ENDIF        
  IF (.NOT. LLY_ALLOCATED) THEN 
    ALLOCATE (Z1D_Y      (I1D_Y))
    ALLOCATE (Z1D_Y_FG   (I1D_Y))
    ALLOCATE (Z1D_Y_AN   (I1D_Y))
    ALLOCATE (Z1D_Y_LIN  (I1D_Y))
    ALLOCATE (Z1D_R      (I1D_Y,I1D_Y))
    ALLOCATE (Z1D_R_INV  (I1D_Y,I1D_Y))
    ALLOCATE (ZZ1D_Y     (INUMB,I1D_Y))
    ALLOCATE (Z1D_HBHT   (I1D_Y,I1D_Y))   
    ALLOCATE (Z1D_DJ_O   (INUMB,I1D_Y))
    LLY_ALLOCATED = .TRUE.
  ENDIF
  IF (.NOT. LLXY_ALLOCATED) THEN 
    ALLOCATE(Z1D_HT(I1D_X,I1D_Y))
    LLXY_ALLOCATED = .TRUE.
  ENDIF
             
  IFAIL = 0
           
  !* set control variables + extra fields common to both land and ocean retrievals
  Z1D_X_FG (         1:  NFLEVG) = ZT        (I_PROF,1:NFLEVG)
  Z1D_X_FG (  NFLEVG+1:2*NFLEVG) = ZQ        (I_PROF,1:NFLEVG)
  Z1D_X_FG (2*NFLEVG+1         ) = PU_10M_FG (I_PROF)
  Z1D_X_FG (2*NFLEVG+2         ) = PV_10M_FG (I_PROF)
              
  Z1D_X_XT (         1:  NFLEVG) = PTEN_T    (I_PROF,1:NFLEVG)
  Z1D_X_XT (  NFLEVG+1:2*NFLEVG) = PTEN_Q    (I_PROF,1:NFLEVG)
  Z1D_X_XT (7*NFLEVG+1         ) = PT_2M     (I_PROF)
  Z1D_X_XT (7*NFLEVG+2         ) = PQ_2M     (I_PROF)
  Z1D_X_XT (7*NFLEVG+3         ) = PTD_2M    (I_PROF)
  Z1D_X_XT (7*NFLEVG+4         ) = PU_STAR   (I_PROF)
  Z1D_X_XT (7*NFLEVG+5         ) = PV_STAR   (I_PROF)
  Z1D_X_XT (7*NFLEVG+6         ) = PSH_SFC   (I_PROF)
  Z1D_X_XT (7*NFLEVG+7         ) = PLH_SFC   (I_PROF)
  Z1D_X_XT (7*NFLEVG+8         ) = PLAND_SEA (I_PROF)
  Z1D_X_XT (7*NFLEVG+9         ) = P_SFC     (I_PROF)
  Z1D_X_XT (7*NFLEVG+10        ) = PT_SFC    (I_PROF) ! only used by ocean pixels, but always put it in
 
  !* Use zenith angle if supplied, else a known fixed value for this satellite     
  IF (PZEN_OBS(I_PROF) >= 0.0_JPRB) THEN
    Z1D_X_XT(7*NFLEVG+13) = PZEN_OBS(I_PROF)
  ELSE
    Z1D_X_XT(7*NFLEVG+13) = ONEDVAR_ID(ISAT) % ZENANGLE
  ENDIF

  ! Latitude, converted into degrees
  Z1D_X_XT (7*NFLEVG+14        ) = ZLAT_OBS_RAD * 180.0_JPRB / RPI
      
  !* set observations, inverse of observation error covariance matrix (diagonal)
  Z1D_R     (:,:) = 0.0_JPRB
  Z1D_R_INV (:,:) = 0.0_JPRB

  DO IY = 1, I1D_Y
    Z1D_Y (IY)    = PTB_OBS (I_PROF,IY) - PTB_BI (I_PROF,IY)
    Z1D_Y_FG (IY) = PTB_FG (I_PROF,IY)
    Z1D_R (IY,IY) = ONEDVAR_ID(ISAT)%ROBS_ERR(IY) ** 2.0_JPRB
    Z1D_R_INV (IY,IY) = 1.0_JPRB / Z1D_R (IY,IY)
  ENDDO
             
  !* background error covariance matrix 
  CALL ONEDVAR_GET_BGSIG (P_SFC (I_PROF), ZLAT_OBS_RAD, ZLON_OBS_RAD, ZSIG_T, ZSIG_Q)

  Z1D_B (:,:) = 0.0_JPRB

  DO I_LEV = 1, NFLEVG
    DO J_LEV = 1, NFLEVG   
      Z1D_B (       I_LEV,       J_LEV) = RCOR_T (I_LEV,J_LEV) * ZSIG_T (I_LEV) * ZSIG_T (J_LEV)
      Z1D_B (NFLEVG+I_LEV,NFLEVG+J_LEV) = RCOR_Q (I_LEV,J_LEV) * ZSIG_Q (I_LEV) * ZSIG_Q (J_LEV)
    ENDDO
    Z1D_X_SIGB (I_LEV)        = ZSIG_T (I_LEV)
    Z1D_X_SIGB (I_LEV+NFLEVG) = ZSIG_Q (I_LEV)
  ENDDO

  Z1D_B (2*NFLEVG+1,2*NFLEVG+1) = RSIG_UV10 * RSIG_UV10 ! 10m wind BG errors
  Z1D_B (2*NFLEVG+2,2*NFLEVG+2) = RSIG_UV10 * RSIG_UV10
  Z1D_X_SIGB (2*NFLEVG+1)       = RSIG_UV10 
  Z1D_X_SIGB (2*NFLEVG+2)       = RSIG_UV10 

  ZZ1D_B_EVEC (:,:) = Z1D_B (:,:)
  ZZ1D_B      (:,:) = Z1D_B (:,:)

  ZIDENTITY(:,:) = 0.0_JPRB
  IF (LL_ESSL) THEN 

    ! Convert B to lower-packed storage
    IXX = 0
    DO JX = 1, I1D_X
      DO IX = JX, I1D_X
        IXX=IXX+1
        Z1D_B_PACKED(IXX)=Z1D_B(IX,JX)
      ENDDO
    ENDDO

    ! ESSL library: eigenvectors of a symmetric matrix 
    IOPT = 1
    CALL DSPEV (IOPT, Z1D_B_PACKED, Z1D_B_EVAL, Z1D_B_EVEC, I1D_X, I1D_X, ZWORK, I_WORK)

    DO IX = 1, I1D_X
      Z1D_B_EVAL (IX) = MAX (Z1D_B_EVAL (IX), 1.0E-12_JPRB)
      ZIDENTITY(IX,IX) = 1.0_JPRB
    ENDDO

  ELSE      
    !* Eigenvectors/-values
!$OMP CRITICAL
    CALL DSYEV ('V', 'U', I1D_X, ZZ1D_B_EVEC, I1D_X, ZZ1D_B_EVAL, ZWORK, I_WORK, INFO)
!$OMP END CRITICAL
    IF (INFO /= 0) WRITE (NULERR,*) 'DSYEV Problem: onedvar_raintb', INFO
    Z1D_B_EVEC(:,:) = ZZ1D_B_EVEC(:,:)
    Z1D_B_EVAL = ZZ1D_B_EVAL(:)

    DO IX = 1, I1D_X
      Z1D_B_EVAL (IX) = MAX (Z1D_B_EVAL (IX), 1.0E-10_JPRB)
      ZIDENTITY(IX, IX) = 1.0_JPRB
    ENDDO
  ENDIF
      
  !     Eigenvalues Test
  ZXN = SUM(ABS(MATMUL(Z1D_B_EVEC, TRANSPOSE(Z1D_B_EVEC)) - ZIDENTITY),1)
  IF (SUM(ZXN) > 1E-6_JPRB) WRITE(NULERR,*) &
   &  'onedvar_raintb: Eigenvector Test FAILED! Sum = ', SUM(ZXN)

  !* 1D-Var
  Z1D_X_AN (1:I1D_X) = Z1D_X_FG (1:I1D_X)
                               
  !* 1st dJ at FG, ie x=x_fg       
  ZXN   (:) = 0.0_JPRB
  ZDJ   (:) = 0.0_JPRB
  ZXJ_O (:) = 0.0_JPRB
  ZXJ_B (:) = 0.0_JPRB
  I_ITER = 0

  CALL ONEDVAR_SIMUL (ISAT, I1D_X, I1D_Y, I1D_Z, N_MAX, INUMB, ISTGLO, &
   &  ZXN                 , &
   &  Z1D_X_FG            , &
   &  Z1D_X_XT            , &
   &  Z1D_B_EVEC          , &
   &  Z1D_B_EVAL          , &
   &  Z1D_X_SIGB          , &
   &  Z1D_Y               , &     
   &  Z1D_R_INV           , &
   &  I_ITER              , &
   &  ZXJ_O               , &
   &  ZXJ_B               , &
   &  ZDJ                 , &
   &  IFAIL)

  ZXJ_S = ZXJ_B (0) + ZXJ_O (0)       

  !* Minimization
  ZXJ_E    = 0.0_JPRB
  ZDXN_MIN = 1.0E-20_JPRB 
  ZDJ_1    = 0.1_JPRB * ZXJ_S
  ZEPS_G   = RCONVERGENCE
  I_ITER   = N_MAX - 1
  I_SIMUL  = N_MAX - 1

  ZZ1D_X_FG (:) = Z1D_X_FG (:) ! changed in m1qn3_1dv

  IMINIM_MODE = N_MODE ! On output, this becomes a return status code 

  CALL M1QN3_1DV (ISAT, I1D_X, I1D_Y, I1D_Z, N_MAX, INUMB, ISTGLO, &
   &  ZZ1D_X_FG          , &
   &  Z1D_X_XT           , &
   &  Z1D_B_EVEC         , &
   &  Z1D_B_EVAL         , &
   &  Z1D_X_SIGB          , &
   &  Z1D_Y              , &     
   &  Z1D_R_INV          , &     
   &  ZXJ_O              , &
   &  ZXJ_B              , &
   &  EUCLID_1DV, CTONB_1DV, CTCAB_1DV , &       
   &  I1D_X              , &
   &  ZXN                , &
   &  ZXJ_S              , &
   &  ZDJ                , &
   &  ZDXN_MIN           , &
   &  ZDJ_1              , &
   &  ZEPS_G             , &
   &  I_PRINT            , &
   &  NULERR             , &
   &  IMINIM_MODE         , &
   &  I_ITER             , &
   &  I_SIMUL            , &
   &  IZ                 , &
   &  ZRZ                , &
   &  J_WORK             , &
   &  IFAIL)

  !----------------------------------------------------------------------------
  ! 3.0 Post-retrieval screening and output processing
  !----------------------------------------------------------------------------

  IF (I_ITER == 0) IFAIL = IBSET (IFAIL, IFAIL_NO_ITERATIONS)       

  IF (IFAIL == 0) THEN     

    !* Only accept solutions where minimisation has converged (1) or the
    !* maximum number of simulations or iterations has been reached (4,5)
    IF (IMINIM_MODE /= 1 .AND. IMINIM_MODE /= 4 .AND. IMINIM_MODE /= 5) THEN
      IFAIL = IBSET (IFAIL, IFAIL_MINIM_FAILED) 
    ENDIF      
                                  
    !* Exclude profiles which have not sufficiently converged (test of cost
    !* function gradient)
    IF (ZEPS_G > REPSG_MAX) THEN
      IFAIL = IBSET (IFAIL, IFAIL_NO_CONVERGENCE)   
    ENDIF    
                                                                      
    !* zxn -> x
    Z1D_X_AN (:) = 0.0_JPRB
    DO IX = 1, I1D_X
      DO JX = 1, I1D_X
        Z1D_X_AN (IX) = Z1D_X_AN (IX) + &
          & SQRT (Z1D_B_EVAL (JX)) * Z1D_B_EVEC (IX,JX) * ZXN (JX)
      ENDDO
    ENDDO

    Z1D_X_AN (:) = Z1D_X_AN (:) + Z1D_X_FG (:)

    !* remove any negative or very small humidities
    DO IX = NFLEVG+1, NFLEVG*2 
      IF (Z1D_X_AN (IX) < RQ_MIN) THEN
        Z1D_X_AN (IX) = RQ_MIN
      ENDIF
    ENDDO         
                      
    !* observation operator: AN 
    ZZ1D_X    (INUMB,:) = Z1D_X_AN (:)
    ZZ1D_X_XT (INUMB,:) = Z1D_X_XT (:)

    CALL ONEDVAR_OBSOP (ISAT, INUMB, I1D_X, I1D_Y, I1D_Z, ZZ1D_X, ZZ1D_X_XT, ZZ1D_Y)     

    Z1D_X_XT_AN (:) = ZZ1D_X_XT (INUMB,:)
    Z1D_Y_AN    (:) = ZZ1D_Y    (INUMB,:)

    !* check that total cost-function decreased   
    IF (I_ITER > 0) THEN     
       ZXJ_S = ZXJ_B (         0) + ZXJ_O (         0)         
       ZXJ_E = ZXJ_B (I_ITER - 1) + ZXJ_O (I_ITER - 1)         
    ENDIF    

    IF (ZXJ_E > ZXJ_S) IFAIL = IBSET (IFAIL, IFAIL_COST_FUNCTION)     
     
    !* check Tb departures
    ZDTB_NORM = 0.0
    DO JY = 1, I1D_Y
      IF (ONEDVAR_ID(ISAT)%ROBS_ERR(JY) < RLIMIT_ERR) ZDTB_NORM = ZDTB_NORM + &
        & ABS (Z1D_Y_AN (JY) - Z1D_Y (JY)) / (3.0_JPRB * SQRT( Z1D_R (JY,JY)))
    ENDDO

    IF (ZDTB_NORM / I1D_Y > 1.0_JPRB) IFAIL = IBSET (IFAIL, IFAIL_TB_INCREMENT) 

    !* Check for AN departures that are significantly larger than FG departures
    LL_DEPAR = .FALSE.
    DO JY = 1, I1D_Y
      ZAN_DEP_GROWTH = (ABS (Z1D_Y_AN (JY) - Z1D_Y (JY)) - &
      & ABS (Z1D_Y_FG (JY) - Z1D_Y (JY))) / SQRT( Z1D_R (JY,JY))  
      LL_DEPAR = LL_DEPAR .OR. (ZAN_DEP_GROWTH > RLIMIT_AN_DEP)
    ENDDO

    IF (LL_DEPAR) IFAIL = IBSET (IFAIL, IFAIL_AN_TB_DEPAR)

    !* integrate TCWV in kg/m2, check increment
    PTCWV_AN (I_PROF) = 0.0_JPRB
    DO J_LEV = 1, NFLEVG
      ZDP (J_LEV) = (ZPH_FG (I_PROF,J_LEV+1) - ZPH_FG (I_PROF,J_LEV)) / RG           
      PTCWV_AN (I_PROF) = PTCWV_AN (I_PROF) + Z1D_X_AN (J_LEV+NFLEVG) * ZDP (J_LEV)
    ENDDO

    IF (ABS (PTCWV_AN (I_PROF) - PTCWV_FG (I_PROF)) / PTCWV_FG (I_PROF) > RLIMIT_INC) &
    &  IFAIL = IBSET (IFAIL, IFAIL_TCWV_INCREMENT)

    !* output (observations with succesful minimisation)
    PT_AN  (I_PROF,1:NFLEVG) = ZZ1D_X    (INUMB,         1:  NFLEVG)
    PQ_AN  (I_PROF,1:NFLEVG) = ZZ1D_X    (INUMB,  NFLEVG+1:2*NFLEVG)      
    PU_10M_AN (I_PROF)       = ZZ1D_X (INUMB, 2*NFLEVG+1) ! u10 Analysis
    PV_10M_AN (I_PROF)       = ZZ1D_X (INUMB, 2*NFLEVG+2) ! v10 Analysis
    PRR_AN (I_PROF,1:NFLEVG) = ZZ1D_X_XT (INUMB,2*NFLEVG+1:3*NFLEVG)
    PRS_AN (I_PROF,1:NFLEVG) = ZZ1D_X_XT (INUMB,3*NFLEVG+1:4*NFLEVG) 
    PRL_AN (I_PROF,1:NFLEVG) = ZZ1D_X_XT (INUMB,4*NFLEVG+1:5*NFLEVG)
    PRI_AN (I_PROF,1:NFLEVG) = ZZ1D_X_XT (INUMB,5*NFLEVG+1:6*NFLEVG)
    PRC_AN (I_PROF,1:NFLEVG) = ZZ1D_X_XT (INUMB,6*NFLEVG+1:7*NFLEVG)

    PRST_AN (I_PROF) = ZZ1D_X_XT (INUMB,7*NFLEVG+11)  
    PRCO_AN (I_PROF) = ZZ1D_X_XT (INUMB,7*NFLEVG+12)  

    DO JY = 1, I1D_Y  
       PTB_AN (I_PROF,JY) = Z1D_Y_AN (JY)
       PTB_ER (I_PROF,JY) = ONEDVAR_ID(ISAT)%ROBS_ERR (JY)
    ENDDO

    IF (ABS (ZXJ_E) > 1.0E-20_JPRB)  THEN
        PCO (I_PROF) = ZXJ_S / ZXJ_E
    ELSE
        PCO (I_PROF) = 1.0E-20_JPRB
    ENDIF

  ENDIF
  
  IF (IFAIL == 0) THEN

    ! 1dvar analysis diagnostics
    CALL ONEDVAR_DIAGNOSTICS ( 1, 1, 1, &  
      & P_SFC(I_PROF), &             ! in: pressure @ sfc
      & pt_an(i_prof,:), &           ! in: temperature
      & pq_an(i_prof,:), &           ! in: spec. humidity
      & prr_an(i_prof,:), &          ! in: rain
      & prs_an(i_prof,:), &          ! in: snow
      & prl_an(i_prof,:), &          ! in: cloud water
      & pri_an(i_prof,:), &          ! in: cloud ice
      & p1ddiag(i_prof,m_tcwv_an), & ! out: total column water vapour
      & p1ddiag(i_prof,m_rwp_an), &  ! out: rain water path
      & p1ddiag(i_prof,m_swp_an), &  ! out: snow water path
      & p1ddiag(i_prof,m_cwp_an), &  ! out: cloud water path
      & p1ddiag(i_prof,m_iwp_an), &  ! out: cloud ice water path
      & p1ddiag(i_prof,m_ra_an), &   ! out: surface rain rate
      & p1ddiag(i_prof,m_sn_an)  )   ! out: surface snow rate      

  ENDIF
      
  !* output (all observations that we attempted a retrieval on)           
  KIT_DV (I_PROF) = I_ITER    
  KIS_DV (I_PROF) = I_SIMUL 
  PEPSG (I_PROF)  = ZEPS_G   
  KIM_DV (I_PROF) = IMINIM_MODE 
  KID_DV (I_PROF) = IOR(KID_DV(I_PROF), IFAIL) ! Retains any existing flags     

  !----------------------------------------------------------------------------
  ! 4.0 Calculate TCWV observation error
  !----------------------------------------------------------------------------                                 
  IF (IFAIL == 0) THEN
  
    IF (LERAIN_ANERR) THEN

      !* 1D-Var H-linearity test and linear 1D-Var Analysis Error calculation
   
      IF (LERAIN_LINTEST) THEN                
        CALL ONEDVAR_LINTEST (ISAT, I1D_X, I1D_Y, I1D_Z, INUMB , &      
           &  PT        (I_PROF,1:NFLEVG), &   ! in:  temperature
           &  pq        (i_prof,1:nflevg), &   ! in:  spec. humidity
           &  pten_t    (i_prof,1:nflevg), &   ! in:  temperature tendency 
           &  pten_q    (i_prof,1:nflevg), &   ! in:  spec. humidity tendency         
           &  pt_2m     (i_prof)         , &   ! in:  temperature @ 2m
           &  pq_2m     (i_prof)         , &   ! in:  spec. humidity @ 2m
           &  ptd_2m    (i_prof)         , &   ! in:  dew-point temperature @ 2m
           &  pu_star   (i_prof)         , &   ! in:  wind stress, u
           &  pv_star   (i_prof)         , &   ! in:  wind stress, v                             
           &  pu_10m_fg (i_prof)         , &   ! in:  wind speed, u @ 10m
           &  pv_10m_fg (i_prof)         , &   ! in:  wind speed, v @ 10m
           &  psh_sfc   (i_prof)         , &   ! in:  sensible heat flux @ sfc
           &  plh_sfc   (i_prof)         , &   ! in:  latent heat flux @ sfc
           &  psea_ice  (i_prof)         , &   ! in:  sea-ice matrix
           &  pland_sea (i_prof)         , &   ! in:  land-sea matrix
           &  p_sfc     (i_prof)         , &   ! in:  pressure @ sfc
           &  pt_sfc    (i_prof)         , &   ! in:  skin temperature @ sfc   
           &  z1d_x_an(:) - z1d_x_fg(:)  , &   ! in:  perturbation in x 
           &  z1d_y_lin (1:i1d_y))             ! out: 1-d linearity test

        !* Overwrite 3D TB  with linearity test
        PTB_FG_3D (I_PROF,1:I1D_Y) = Z1D_Y_LIN (1:I1D_Y)         
      ENDIF      

      !* Error calculation      
      Z1D_HT   (:,:) = 0.0_JPRB
      Z1D_HBHT (:,:) = 0.0_JPRB

      !* H^T
      DO JY = 1, I1D_Y
        ZZ1D_X    (INUMB,:) = Z1D_X_AN    (:)
        ZZ1D_X_XT (INUMB,:) = Z1D_X_XT_AN (:)
        ZZ1D_Y    (INUMB,:) = Z1D_Y_AN    (:) 

        Z1D_DJ_O (INUMB,:)  = 0.0_JPRB
        Z1D_DJ_O (INUMB,JY) = 1.0_JPRB

        CALL ONEDVAR_OBSOP_GR (ISAT, INUMB, I1D_X, I1D_Y, I1D_Z, &
                      &  ZZ1D_X, ZZ1D_X_XT, ZZ1D_Y, Z1D_DJ_O, Z1D_DJ_OX)

        Z1D_HT (1:I1D_X,JY) = Z1D_DJ_OX (INUMB,1:I1D_X) 
      ENDDO 

      !* B, H^T R^-1 H
      Z1D_A_B (:,:) = ZZ1D_B (:,:)
      Z1D_A_O (:,:) = MATMUL (Z1D_HT (:,:), MATMUL (Z1D_R_INV (:,:), TRANSPOSE (Z1D_HT (:,:))))

      !* H B H^T  
      Z1D_HBHT (:,:) = MATMUL (TRANSPOSE (Z1D_HT (:,:)), MATMUL (Z1D_A_B (:,:), Z1D_HT (:,:)))

      !* Overwrite TB-observation error with H B H^T for ODB output (since R-entries are constant)
      DO JY = 1, I1D_Y
        PTB_ER (I_PROF,JY) = Z1D_HBHT (JY,JY)
      ENDDO     

      ZEPS = 100.0_JPRB * TINY (1.0_JPRB)

      !* B^-1
      CALL MATRIXIN ("CHOLESKI", .FALSE., Z1D_A_B (:,:), I1D_X, I1D_X, ZEPS)

      !* A^-1 = B^-1 + H^T R^-1 H
      Z1D_A (:,:) = Z1D_A_B (:,:) + Z1D_A_O (:,:)

      CALL MATRIXIN ("CHOLESKI", .FALSE., Z1D_A (:,:) , I1D_X, I1D_X, ZEPS)

      !* TCWV-FG/AN error, (dp^T A dp)^1/2
      Z1D_TCWV_B = DOT_PRODUCT (ZDP (1:NFLEVG), MATMUL (ZZ1D_B (NFLEVG+1:2*NFLEVG,NFLEVG+1:2*NFLEVG), ZDP (1:NFLEVG)))
      Z1D_TCWV_A = DOT_PRODUCT (ZDP (1:NFLEVG), MATMUL (Z1D_A  (NFLEVG+1:2*NFLEVG,NFLEVG+1:2*NFLEVG), ZDP (1:NFLEVG)))

      PTCWV_FG_ER (I_PROF) = SQRT (MAX (0.0_JPRB, Z1D_TCWV_B)) 
      PTCWV_AN_ER (I_PROF) = SQRT (MAX (0.0_JPRB, Z1D_TCWV_A))

    ELSE
    
      ! Parametrised analysis error   
      Z1D_TCWV_B = DOT_PRODUCT (ZDP (1:NFLEVG), MATMUL (ZZ1D_B (NFLEVG+1:2*NFLEVG,NFLEVG+1:2*NFLEVG), ZDP (1:NFLEVG)))
      Z1D_TCWV_A = RAN_ERR * Z1D_TCWV_B

      PTCWV_FG_ER (I_PROF) = SQRT (MAX (0.0_JPRB, Z1D_TCWV_B))   
      PTCWV_AN_ER (I_PROF) = SQRT (MAX (0.0_JPRB, Z1D_TCWV_A)) 
      
    ENDIF    
  ENDIF
        
  IF (LERAIN_ADJTEST) THEN 

    ! Optional adjoint tests
    Z1D_X_XT(1:NFLEVG) = PTEN_T(I_PROF,:)  ! reset tendencies to original values
    Z1D_X_XT(NFLEVG+1:2*NFLEVG) = PTEN_Q(I_PROF,:) 
    Z1D_X_TL = 0.0_JPRB
    Z1D_XT_TL = 0.0_JPRB
    Z1D_X_TL(2*NFLEVG+1:2*NFLEVG+2) = Z1D_X_SIGB(2*NFLEVG+1:2*NFLEVG+2)  ! Wind
    Z1D_X_TL(1:NFLEVG) = Z1D_X_SIGB(1:NFLEVG) * 0.1_JPRB  ! T
    Z1D_X_TL(NFLEVG+1:2*NFLEVG) = -Z1D_X_SIGB(NFLEVG+1:2*NFLEVG) * 0.01_JPRB ! Q

    CALL ONEDVAR_ADJOINT_TEST(ISAT, I1D_X, I1D_Y, I1D_Z, &
      & Z1D_X_FG, Z1D_X_XT, Z1D_X_TL, Z1D_XT_TL)

  ENDIF                        

ENDDO  ! loop over profiles

IF (LLXZ_ALLOCATED) THEN
  DEALLOCATE (ZXN, ZDJ, ZRZ, IZ)    
  DEALLOCATE (ZZ1D_X_FG, Z1D_X_FG, Z1D_X_SIGB, Z1D_X_AN, Z1D_X_XT, Z1D_X_TL)
  DEALLOCATE (ZZ1D_X, ZZ1D_X_XT, ZWORK, Z1D_XT_TL)
  DEALLOCATE (Z1D_DJ_OX, Z1D_A_B, Z1D_A_O, Z1D_A, ZZ1D_B, Z1D_X_XT_AN)
  DEALLOCATE (Z1D_B, Z1D_B_PACKED, Z1D_B_EVAL, Z1D_B_EVEC, ZZ1D_B_EVAL, ZZ1D_B_EVEC)
  DEALLOCATE (ZIDENTITY)
  LLXZ_ALLOCATED = .FALSE.
ENDIF            
IF (LLY_ALLOCATED) THEN      
  DEALLOCATE (Z1D_Y, Z1D_Y_AN, Z1D_Y_FG, Z1D_Y_LIN, Z1D_R, Z1D_R_INV, ZZ1D_Y, Z1D_HBHT, Z1D_DJ_O)
  LLY_ALLOCATED = .FALSE.       
ENDIF            
IF (LLXY_ALLOCATED) THEN         
  DEALLOCATE(Z1D_HT)
  LLXY_ALLOCATED = .FALSE.       
ENDIF

END ASSOCIATE  
IF (LHOOK) CALL DR_HOOK('ONEDVAR_RAINTB',1,ZHOOK_HANDLE)
END SUBROUTINE ONEDVAR_RAINTB
