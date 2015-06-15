SUBROUTINE ONEDVAR_SCREEN ( KNUMB, &
      & K1D_X      , &   ! in:  size of control vector
      & k1d_y      , &   ! in:  number of channels (size of obs vector)
      & k1d_z      , &   ! in:  size of extra-parameters vector
      & ksat       , &   ! in:  satellite ID
      & kfov       , &   ! in:  IFOV number 
      & pt         , &   ! in:  temperature profile
      & pq         , &   ! in:  spec. humidity profile
      & pten_t     , &   ! in:  temperature tendency profile
      & pten_q     , &   ! in:  spec. humidity tendency profile         
      & prain      , &   ! in:  liquid precipitation profile 
      & psnow      , &   ! in:  solid precipitation profile  
      & pclfr      , &   ! in:  3-d cloud fraction    
      & pcllw      , &   ! in:  3-d cloud liquid water content   
      & pcliw      , &   ! in:  3-d cloud ice water content         
      & pt_2m      , &   ! in:  temperature @ 2m 
      & pq_2m      , &   ! in:  spec. humidity @ 2m
      & ptd_2m     , &   ! in:  dew-point temperature @ 2m 
      & pu_star    , &   ! in:  wind stress, u
      & pv_star    , &   ! in:  wind stress, v                        
      & pu_10m     , &   ! in:  wind speed, u @ 10m
      & pv_10m     , &   ! in:  wind speed, v @ 10m 
      & psh_sfc    , &   ! in:  sensible heat flux @ sfc
      & plh_sfc    , &   ! in:  latent heat flux @ sfc
      & psea_ice   , &   ! in:  sea-ice matrix
      & pland_sea  , &   ! in:  land-sea matrix
      & p_sfc      , &   ! in:  pressure @ sfc
      & pt_sfc     , &   ! in:  skin temperature @ sfc
      & pzen_obs   , &   ! in:  zenith angle [degrees]
      & plat_obs   , &   ! in:  obs latitude [radians]
      & plon_obs   , &   ! in:  obs longitude [radians]
      & ptb_obs    , &   ! in:  radiance array  
      & p_fg       , &   ! out: pressure profile FG
      & ph_fg      , &   ! out: half-pressure profile FG
      & prr_fg     , &   ! out: rain rate profile FG
      & prs_fg     , &   ! out: snow rate profile FG
      & prl_fg     , &   ! out: liq cloud profile FG
      & pri_fg     , &   ! out: ice cloud profile FG
      & prc_fg     , &   ! out: cloud fraction profile FG
      & prst_fg    , &   ! out: stratiform rain flux at FG
      & prco_fg    , &   ! out: convective rain flux at FG
      & ptcwv_fg   , &   ! out: tcwv fg 
      & ptb_bi     , &   ! out: TB bias array
      & ptb_fg     , &   ! out: TB first-guess array
      & ptb_fg_3d  , &   ! out: FG calculated from 3D clouds, not 1D
      & ptb_fg_3d_clear, & ! out: FG calculated from 3D ; clear sky part 
      & kid_dv       )   ! out: ondevar failure code
     
!**** 1D-Var in clouds/precipitation for SSM/I radiances

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     Screening of observations prior to 1DVar retrieval; also used for
!     calculation of analysis TBs on final analysis trajectory

!     ONEDVAR_SCREEN can be called by ONEDVAR_RAINTB

!     Modifications:

!     A. Geer     4-Apr-2006   New bitwise failure codes (ifail)
!     A. Geer     5-Feb-2007   Store 3D as well as 1D TBs; analysis too
!     C. O'Dell   17-Oct-2006  Changed to work for a single profile
!     A. Geer     24-Aug-2007  Channel and sat dependent departure check
 
!**** MODULES

!* KIND     
USE PARKIND1     , ONLY: JPIM, JPRB
USE YOMHOOK      , ONLY: LHOOK, DR_HOOK
USE YOMANCS      , ONLY: RMDI 

!* IFS
USE YOMDIMV      , ONLY: YRDIMV
USE YOMVERT      , ONLY: YRVAB
USE YOMCST       , ONLY: RG, RPI
      
USE PARONEDVAR, ONLY: NPRED_BIAS, RT_MIN, RT_MAX, RQ_MIN, RQ_MAX
USE YOMONEDVAR, ONLY: RLIMIT_ERR, RLIMIT_SF, ONEDVAR_ID, &
 & IFAIL_FG_T_Q, IFAIL_FROZEN_PRECIP, IFAIL_FG_TB_DEPAR
      
IMPLICIT NONE                         

!**** VARIABLES
!* IN/OUTPUT
INTEGER (KIND=JPIM), INTENT (IN) :: KNUMB, K1D_X, K1D_Y, K1D_Z

REAL (KIND=JPRB), INTENT (INOUT), DIMENSION (YRDIMV%NFLEVG) :: &
  & PT, &
  & PQ      

REAL (KIND=JPRB), INTENT (IN) , DIMENSION (YRDIMV%NFLEVG) :: &
  & PTEN_T, &
  & PTEN_Q, &
  & PRAIN, &
  & PSNOW, &
  & PCLFR, &
  & PCLLW, &
  & PCLIW    
         
REAL (KIND=JPRB), INTENT (IN) :: &
  & PT_2M, &
  & PQ_2M, &
  & PTD_2M, &
  & PU_STAR, &
  & PV_STAR, &
  & PU_10M, &
  & PV_10M, &
  & PSH_SFC, &
  & PLH_SFC, &
  & PSEA_ICE, &
  & PLAND_SEA, &
  & P_SFC, &
  & PT_SFC, &
  & PZEN_OBS, &
  & PLAT_OBS, &
  & PLON_OBS

REAL (KIND=JPRB), INTENT (IN), DIMENSION (K1D_Y) :: PTB_OBS

REAL (KIND=JPRB), INTENT (OUT), DIMENSION (YRDIMV%NFLEVG) :: &
  & P_FG, &
  & PRR_FG, &  
  & PRS_FG, &  
  & PRL_FG, &  
  & PRI_FG, &  
  & PRC_FG    
  
REAL (KIND=JPRB), INTENT (OUT), DIMENSION (YRDIMV%NFLEVG+1) ::   PH_FG  
      
REAL (KIND=JPRB), INTENT (OUT) :: &
  & PTCWV_FG, &
  & PRST_FG, &
  & PRCO_FG  
  
REAL (KIND=JPRB), INTENT (OUT), DIMENSION (K1D_Y) :: &
  & PTB_BI, &
  & PTB_FG, &
  & PTB_FG_3D, &
  & PTB_FG_3D_CLEAR
  
INTEGER (KIND=JPIM), INTENT (IN) :: KSAT, KFOV
INTEGER (KIND=JPIM), INTENT (INOUT) :: KID_DV

!* LOCAL
REAL (KIND=JPRB), DIMENSION (KNUMB,K1D_X) :: Z1D_X 
REAL (KIND=JPRB), DIMENSION (KNUMB,K1D_Y) :: Z1D_Y, Z1D_Y_CLEAR
REAL (KIND=JPRB), DIMENSION (KNUMB,K1D_Z) :: Z1D_X_XT 
REAL (KIND=JPRB), DIMENSION (KNUMB)       :: ZCFRAC

REAL (KIND=JPRB), DIMENSION (NPRED_BIAS) :: ZBIAS_PRED

REAL    (KIND=JPRB) :: ZRWP, ZSWP
INTEGER (KIND=JPIM) :: I_LEV, JY
REAL (KIND=JPRB) :: ZHOOK_HANDLE

!* External functions
LOGICAL, EXTERNAL :: ONEDVAR_PASSIVE_OK

!* INTERFACES
#include "onedvar_get_bias.intfb.h"
#include "onedvar_obsop.intfb.h"

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_SCREEN',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG)

!* Initialize output
P_FG    (:) = RMDI
PH_FG   (:) = RMDI
PRR_FG  (:) = RMDI
PRS_FG  (:) = RMDI 
PRL_FG  (:) = RMDI
PRI_FG  (:) = RMDI
PRC_FG  (:) = RMDI
PRST_FG  = RMDI
PRCO_FG  = RMDI
PTCWV_FG = RMDI
PTB_BI (:) = RMDI
PTB_FG (:) = RMDI
PTB_FG_3D (:) = RMDI

! Test for temperature and moisture out-of-bounds (most profiles should pass)
DO I_LEV = 1, NFLEVG      
  IF (PT (I_LEV) < RT_MIN) KID_DV = IBSET(KID_DV, IFAIL_FG_T_Q)
  IF (PT (I_LEV) > RT_MAX) KID_DV = IBSET(KID_DV, IFAIL_FG_T_Q)
  IF (PQ (I_LEV) < RQ_MIN) KID_DV = IBSET(KID_DV, IFAIL_FG_T_Q)
  IF (PQ (I_LEV) > RQ_MAX) KID_DV = IBSET(KID_DV, IFAIL_FG_T_Q)
ENDDO
  
IF (ONEDVAR_PASSIVE_OK(KID_DV)) THEN

  ! Successful obervations only        
  Z1D_X    (KNUMB,         1:  NFLEVG) = PT        (1:NFLEVG)
  Z1D_X    (KNUMB,  NFLEVG+1:2*NFLEVG) = PQ        (1:NFLEVG)
  Z1D_X    (KNUMB,         2*NFLEVG+1) = PU_10M    
  Z1D_X    (KNUMB,         2*NFLEVG+2) = PV_10M
  Z1D_X_XT (KNUMB,         1:  NFLEVG) = PTEN_T    (1:NFLEVG)
  Z1D_X_XT (KNUMB,  NFLEVG+1:2*NFLEVG) = PTEN_Q    (1:NFLEVG)
  Z1D_X_XT (KNUMB,7*NFLEVG+1         ) = PT_2M    
  Z1D_X_XT (KNUMB,7*NFLEVG+2         ) = PQ_2M     
  Z1D_X_XT (KNUMB,7*NFLEVG+3         ) = PTD_2M    
  Z1D_X_XT (KNUMB,7*NFLEVG+4         ) = PU_STAR   
  Z1D_X_XT (KNUMB,7*NFLEVG+5         ) = PV_STAR   
  Z1D_X_XT (KNUMB,7*NFLEVG+6         ) = PSH_SFC   
  Z1D_X_XT (KNUMB,7*NFLEVG+7         ) = PLH_SFC   
  Z1D_X_XT (KNUMB,7*NFLEVG+8         ) = PLAND_SEA 
  Z1D_X_XT (KNUMB,7*NFLEVG+9         ) = P_SFC     
  Z1D_X_XT (KNUMB,7*NFLEVG+10        ) = PT_SFC 
  IF (PZEN_OBS >= 0.0_JPRB) THEN
    Z1D_X_XT (KNUMB,7*NFLEVG+13) = PZEN_OBS
  ELSE
    Z1D_X_XT (KNUMB,7*NFLEVG+13) = ONEDVAR_ID(KSAT) % ZENANGLE
  ENDIF
  Z1D_X_XT (KNUMB,7*NFLEVG+14        ) = PLAT_OBS * 180.0_JPRB / RPI

  ! Construct Pressures & TCWV
  PTCWV_FG = 0.0_JPRB
  PH_FG (1:NFLEVG+1) = YRVAB%VBH (0:NFLEVG) * P_SFC + YRVAB%VAH (0:NFLEVG)      
  DO I_LEV = 1, NFLEVG
    P_FG (I_LEV) = 0.5 * (PH_FG (I_LEV+1) + PH_FG (I_LEV))
    PTCWV_FG = PTCWV_FG + PQ (I_LEV) &
        & * (PH_FG (I_LEV+1) - PH_FG (I_LEV)) / RG
  ENDDO       

  !* FG-TB (Using 1D physics)
  CALL ONEDVAR_OBSOP (KSAT, KNUMB, K1D_X, K1D_Y, K1D_Z, Z1D_X, Z1D_X_XT, Z1D_Y)

  !* Background precip fluxes / cloud water/ice/coverage
  PRR_FG (1:NFLEVG) = Z1D_X_XT (KNUMB,2*NFLEVG+1:3*NFLEVG)
  PRS_FG (1:NFLEVG) = Z1D_X_XT (KNUMB,3*NFLEVG+1:4*NFLEVG) 
  PRL_FG (1:NFLEVG) = Z1D_X_XT (KNUMB,4*NFLEVG+1:5*NFLEVG)
  PRI_FG (1:NFLEVG) = Z1D_X_XT (KNUMB,5*NFLEVG+1:6*NFLEVG)
  PRC_FG (1:NFLEVG) = Z1D_X_XT (KNUMB,6*NFLEVG+1:7*NFLEVG)

  PRST_FG = Z1D_X_XT (KNUMB,7*NFLEVG+11)
  PRCO_FG = Z1D_X_XT (KNUMB,7*NFLEVG+12)

  !* TB-Bias
  ZBIAS_PRED (1) = PTCWV_FG                                     ! FG TCWV
  ZBIAS_PRED (2) = SQRT (PU_10M * PU_10M + PV_10M * PV_10M )    ! FG SWS
  ZBIAS_PRED (3) = (PT_SFC - 273.2) * 6.0 * (PRST_FG + PRCO_FG) ! FG rain column

  CALL ONEDVAR_GET_BIAS (KSAT, KFOV, K1D_Y, ZBIAS_PRED, PTB_BI (1:K1D_Y))    

  !* Screening excessive snow
  ZRWP = 0.0_JPRB
  ZSWP = 0.0_JPRB

  DO I_LEV = 1, NFLEVG
    ZRWP = ZRWP + PRR_FG (I_LEV) * (PH_FG (I_LEV+1) - PH_FG (I_LEV))
    ZSWP = ZSWP + PRS_FG (I_LEV) * (PH_FG (I_LEV+1) - PH_FG (I_LEV))
  ENDDO

  IF (ZSWP >= RLIMIT_SF * ZRWP) THEN
    KID_DV = IBSET (KID_DV, IFAIL_FROZEN_PRECIP)
  ENDIF
  !Load FG TB
  DO JY = 1, K1D_Y
    PTB_FG (JY) = Z1D_Y (KNUMB,JY)
  ENDDO

  !* Screening excessive dTB FG
  IF (KID_DV == 0) THEN  ! Obsop must have run succesfully
    DO JY = 1, K1D_Y

      ! Only for actively assimilated channels
      IF (ONEDVAR_ID(KSAT)%ROBS_ERR(JY) < RLIMIT_ERR) THEN

        IF (ABS (PTB_OBS(JY) - PTB_BI(JY) - PTB_FG(JY)) > &
     &    ONEDVAR_ID(KSAT) % RLIMIT_DEP(JY) ) THEN

          KID_DV = IBSET (KID_DV, IFAIL_FG_TB_DEPAR)  
  
        ENDIF 

      ENDIF  

    ENDDO
  ENDIF

  ! Replace the 1D-generated cloud parameters with those from ec_phys:
  ! NB the surface rain and snow fluxes are not used in obsop - we
  ! leave them set to 1D values.
  Z1D_X_XT (KNUMB,2*NFLEVG+1:3*NFLEVG) = PRAIN(1:NFLEVG)
  Z1D_X_XT (KNUMB,3*NFLEVG+1:4*NFLEVG) = PSNOW(1:NFLEVG)
  Z1D_X_XT (KNUMB,4*NFLEVG+1:5*NFLEVG) = PCLLW(1:NFLEVG)
  Z1D_X_XT (KNUMB,5*NFLEVG+1:6*NFLEVG) = PCLIW(1:NFLEVG)
  Z1D_X_XT (KNUMB,6*NFLEVG+1:7*NFLEVG) = PCLFR(1:NFLEVG)

  ! Calculate FG-TB from 3D cloud/rain amounts: 
  CALL ONEDVAR_OBSOP (KSAT, KNUMB, K1D_X, K1D_Y, K1D_Z, Z1D_X, Z1D_X_XT, Z1D_Y, &
    &  LD1D_PHYSICS = .FALSE., P1D_Y_CLEAR = Z1D_Y_CLEAR, PCFRAC = ZCFRAC) 
  PTB_FG_3D (:) = Z1D_Y (KNUMB,:)

  PTB_FG_3D_CLEAR (:) = Z1D_Y_CLEAR (KNUMB,:)  

ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK ('ONEDVAR_SCREEN',1,ZHOOK_HANDLE)
END SUBROUTINE ONEDVAR_SCREEN
