SUBROUTINE ONEDVAR_OBSOP_TL(YDVAB,YDDIMV,KSAT, KPROMA, K1D_X, K1D_Y, K1D_Z, &
                             & P1D_X5, P1D_X_XT5, P1D_Y5,&
                             &  P1D_X , P1D_X_XT , P1D_Y)

!**** Observation operator for 
!     1D-Var in clouds/precipitation for SSM/I radiances 

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Call simplified moist physics
!     2. Call RTTOV-interface of observation operator

!     ONEDVAR_OBSOP is called from ONEDVAR_RAINTB, ONEDVAR_SIMUL

!     Modifications:

!     29-Nov-2006  Alan Geer    Add 10m wind to control vector (should have been
!                               done at 31R1 but was not: this module only used
!                               by the optional linearity test.)

!     Dec-2006    Chris O'Dell  Slight changes necessary for multiple sensors
!     11-Nov-2007  A. Geer      RTTOV9 compatible

!**** MODULES      

!* KIND     
USE YOMVERT , ONLY : TVAB
USE YOMDIMV , ONLY : TDIMV
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK,   DR_HOOK

!* IFS
    
IMPLICIT NONE
         
!**** VARIABLES
!* IN/OUTPUT
TYPE(TVAB)         , INTENT    (IN)                           :: YDVAB
TYPE(TDIMV)        , INTENT    (IN)                           :: YDDIMV
INTEGER (KIND=JPIM), INTENT    (IN)                           :: KSAT, KPROMA, K1D_X, K1D_Y, K1D_Z
REAL    (KIND=JPRB), INTENT    (IN), DIMENSION (KPROMA,K1D_X) :: P1D_X5   , P1D_X
REAL    (KIND=JPRB), INTENT (INOUT), DIMENSION (KPROMA,K1D_Z) :: P1D_X_XT5, P1D_X_XT
REAL    (KIND=JPRB), INTENT   (OUT), DIMENSION (KPROMA,K1D_Y) :: P1D_Y5   , P1D_Y
   
!* OTHER                      
INTEGER (KIND=JPIM) :: I_LEV, I_FLEVG, I_PROMA
INTEGER (KIND=JPIM) :: ICHANNELS

REAL    (KIND=JPRB), DIMENSION (KPROMA,YDDIMV%NFLEVG+1) :: ZPHYS_PH5
REAL    (KIND=JPRB), DIMENSION (KPROMA,YDDIMV%NFLEVG)   :: ZPHYS_RFL5, ZPHYS_SFL5, ZPHYS_TET5, ZPHYS_TEQ5  
REAL    (KIND=JPRB), DIMENSION (KPROMA,YDDIMV%NFLEVG)   :: ZPHYS_CWC5, ZPHYS_CIC5, ZPHYS_CC5, ZPHYS_T5
REAL    (KIND=JPRB), DIMENSION (KPROMA,YDDIMV%NFLEVG)   :: ZPHYS_Q5, ZPHYS_P5  
REAL    (KIND=JPRB), DIMENSION (KPROMA)          :: ZPHYS_PS5 , ZPHYS_SH5 , ZPHYS_LH5, ZPHYS_US5, ZPHYS_VS5   
REAL    (KIND=JPRB), DIMENSION (KPROMA)          :: ZPHYS_CRF5, ZPHYS_SRF5, Z_SFC  
             
REAL    (KIND=JPRB), DIMENSION (KPROMA,YDDIMV%NFLEVG+1) :: ZPHYS_PH
REAL    (KIND=JPRB), DIMENSION (KPROMA,YDDIMV%NFLEVG)   :: ZPHYS_RFL, ZPHYS_SFL, ZPHYS_TET, ZPHYS_TEQ  
REAL    (KIND=JPRB), DIMENSION (KPROMA,YDDIMV%NFLEVG)   :: ZPHYS_CWC, ZPHYS_CIC, ZPHYS_CC, ZPHYS_T
REAL    (KIND=JPRB), DIMENSION (KPROMA,YDDIMV%NFLEVG)   :: ZPHYS_Q, ZPHYS_P  
REAL    (KIND=JPRB), DIMENSION (KPROMA)          :: ZPHYS_PS , ZPHYS_SH , ZPHYS_LH, ZPHYS_US, ZPHYS_VS   
REAL    (KIND=JPRB), DIMENSION (KPROMA)          :: ZPHYS_CRF, ZPHYS_SRF  
             
! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE
    
!* INTERFACES
#include "phys_tl.intfb.h"
!#include "onedvar_obsop_rttov.intfb.h"

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_OBSOP_TL',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)
I_FLEVG   = NFLEVG
  
!* Control variable 
ZPHYS_T5  (1:KPROMA,1:NFLEVG)  = P1D_X5 (1:KPROMA,       1:  NFLEVG)
ZPHYS_Q5  (1:KPROMA,1:NFLEVG)  = P1D_X5 (1:KPROMA,NFLEVG+1:2*NFLEVG)
 
ZPHYS_T   (1:KPROMA,1:NFLEVG)  = P1D_X  (1:KPROMA,       1:  NFLEVG)
ZPHYS_Q   (1:KPROMA,1:NFLEVG)  = P1D_X  (1:KPROMA,NFLEVG+1:2*NFLEVG)
 
!* Others
ZPHYS_TET5 (1:KPROMA,1:NFLEVG) = P1D_X_XT5 (1:KPROMA,       1:  NFLEVG)
ZPHYS_TEQ5 (1:KPROMA,1:NFLEVG) = P1D_X_XT5 (1:KPROMA,NFLEVG+1:2*NFLEVG)
        
ZPHYS_TET  (1:KPROMA,1:NFLEVG) = P1D_X_XT  (1:KPROMA,       1:  NFLEVG)
ZPHYS_TEQ  (1:KPROMA,1:NFLEVG) = P1D_X_XT  (1:KPROMA,NFLEVG+1:2*NFLEVG)
        
ZPHYS_PS5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+9)
ZPHYS_SH5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+6)
ZPHYS_LH5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+7)
ZPHYS_US5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+4)
ZPHYS_VS5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+5)

ZPHYS_PS   (1:KPROMA) = P1D_X_XT  (1:KPROMA,7*NFLEVG+9)
ZPHYS_SH   (1:KPROMA) = P1D_X_XT  (1:KPROMA,7*NFLEVG+6)
ZPHYS_LH   (1:KPROMA) = P1D_X_XT  (1:KPROMA,7*NFLEVG+7)
ZPHYS_US   (1:KPROMA) = P1D_X_XT  (1:KPROMA,7*NFLEVG+4)
ZPHYS_VS   (1:KPROMA) = P1D_X_XT  (1:KPROMA,7*NFLEVG+5)

!* Set up pressure at ML
DO I_PROMA = 1, KPROMA
   Z_SFC (I_PROMA) = P1D_X_XT5 (I_PROMA,7*NFLEVG+9)
   ZPHYS_PH5 (I_PROMA,1:NFLEVG+1) = YDVAB%VBH (0:NFLEVG) * Z_SFC (I_PROMA) + YDVAB%VAH (0:NFLEVG)
   ZPHYS_PH  (I_PROMA,1:NFLEVG+1) = 0.0_JPRB
ENDDO
    
DO I_LEV =  NFLEVG, 1, -1
  ZPHYS_P5 (1:KPROMA,I_LEV) = 0.5_JPRB * (ZPHYS_PH5 (1:KPROMA,I_LEV) + ZPHYS_PH5 (1:KPROMA,I_LEV+1))
  ZPHYS_P  (1:KPROMA,I_LEV) = 0.0_JPRB
ENDDO
     
!* Initialize for safety
ZPHYS_RFL5 (:,:) = 0.0_JPRB
ZPHYS_SFL5 (:,:) = 0.0_JPRB
ZPHYS_CWC5 (:,:) = 0.0_JPRB
ZPHYS_CIC5 (:,:) = 0.0_JPRB
ZPHYS_CC5  (:,:) = 0.0_JPRB
ZPHYS_CRF5 (:)   = 0.0_JPRB
ZPHYS_SRF5 (:)   = 0.0_JPRB

ZPHYS_RFL  (:,:) = 0.0_JPRB
ZPHYS_SFL  (:,:) = 0.0_JPRB
ZPHYS_CWC  (:,:) = 0.0_JPRB
ZPHYS_CIC  (:,:) = 0.0_JPRB
ZPHYS_CC   (:,:) = 0.0_JPRB
ZPHYS_CRF  (:)   = 0.0_JPRB
ZPHYS_SRF  (:)   = 0.0_JPRB

!* Moist physics
CALL PHYS_TL (I_FLEVG, KPROMA, &
 &   ZPHYS_T5                  , &            ! in:  T
 &   ZPHYS_Q5                  , &            ! in:  q, rh'
 &   ZPHYS_P5                  , &            ! in:  p
 &   ZPHYS_PH5                 , &            ! in:  ph
 &   ZPHYS_TET5                , &            ! in:  ten_t
 &   ZPHYS_TEQ5                , &            ! in:  ten_q
 &   ZPHYS_SH5                 , &            ! in:  sh_sfc
 &   ZPHYS_LH5                 , &            ! in:  lh_sfc
 &   ZPHYS_RFL5                , &            ! out: rain flux
 &   ZPHYS_SFL5                , &            ! out: snow flux
 &   ZPHYS_CWC5                , &            ! out: cloud water
 &   ZPHYS_CIC5                , &            ! out: cloud ice
 &   ZPHYS_CC5                 , &            ! out: cloud cover
 &   ZPHYS_SRF5                , &            ! out: strt. rain flux at sfc
 &   ZPHYS_CRF5                , &            ! out: conv. rain flux at sfc      
 &   ZPHYS_T                   , &            ! in:  T
 &   ZPHYS_Q                   , &            ! in:  q, rh'
 &   ZPHYS_P                   , &            ! in:  p
 &   ZPHYS_PH                  , &            ! in:  ph
 &   ZPHYS_TET                 , &            ! in:  ten_t
 &   ZPHYS_TEQ                 , &            ! in:  ten_q
 &   ZPHYS_SH                  , &            ! in:  sh_sfc
 &   ZPHYS_LH                  , &            ! in:  lh_sfc
 &   ZPHYS_RFL                 , &            ! out: rain flux
 &   ZPHYS_SFL                 , &            ! out: snow flux
 &   ZPHYS_CWC                 , &            ! out: cloud water
 &   ZPHYS_CIC                 , &            ! out: cloud ice
 &   ZPHYS_CC                  , &            ! out: cloud cover
 &   ZPHYS_SRF                 , &            ! out: strt. rain flux at sfc
 &   ZPHYS_CRF )                              ! out: conv. rain flux at sfc      

P1D_X_XT5 (1:KPROMA,2*NFLEVG+1:3*NFLEVG) = ZPHYS_RFL5 (1:KPROMA,1:NFLEVG)
P1D_X_XT5 (1:KPROMA,3*NFLEVG+1:4*NFLEVG) = ZPHYS_SFL5 (1:KPROMA,1:NFLEVG)
P1D_X_XT5 (1:KPROMA,4*NFLEVG+1:5*NFLEVG) = ZPHYS_CWC5 (1:KPROMA,1:NFLEVG)
P1D_X_XT5 (1:KPROMA,5*NFLEVG+1:6*NFLEVG) = ZPHYS_CIC5 (1:KPROMA,1:NFLEVG)
P1D_X_XT5 (1:KPROMA,6*NFLEVG+1:7*NFLEVG) = ZPHYS_CC5  (1:KPROMA,1:NFLEVG)

P1D_X_XT  (1:KPROMA,2*NFLEVG+1:3*NFLEVG) = ZPHYS_RFL  (1:KPROMA,1:NFLEVG)
P1D_X_XT  (1:KPROMA,3*NFLEVG+1:4*NFLEVG) = ZPHYS_SFL  (1:KPROMA,1:NFLEVG)
P1D_X_XT  (1:KPROMA,4*NFLEVG+1:5*NFLEVG) = ZPHYS_CWC  (1:KPROMA,1:NFLEVG)
P1D_X_XT  (1:KPROMA,5*NFLEVG+1:6*NFLEVG) = ZPHYS_CIC  (1:KPROMA,1:NFLEVG)
P1D_X_XT  (1:KPROMA,6*NFLEVG+1:7*NFLEVG) = ZPHYS_CC   (1:KPROMA,1:NFLEVG)

P1D_X_XT5 (1:KPROMA,7*NFLEVG+11) = ZPHYS_SRF5 (1:KPROMA)                  
P1D_X_XT5 (1:KPROMA,7*NFLEVG+12) = ZPHYS_CRF5 (1:KPROMA)
                                            
P1D_X_XT  (1:KPROMA,7*NFLEVG+11) = ZPHYS_SRF  (1:KPROMA)                  
P1D_X_XT  (1:KPROMA,7*NFLEVG+12) = ZPHYS_CRF  (1:KPROMA)
                                            
!* RTTOVSCATT-interface
ICHANNELS = K1D_Y * KPROMA
    
CALL ONEDVAR_OBSOP_TL_RTTOV (KSAT                 , &       ! sens num
                          &  k1d_x, k1d_y, k1d_z  , &       ! dimensions       
                          &  ichannels            , &       ! for rttov 
                          &  i_flevg, kproma      , &       ! in: levels, profiles
                          &  p1d_x5               , &       ! in: control variable
                          &  p1d_x_xt5            , &       ! in: extra fields
                          &  zphys_p5             , &       ! in: pressure
                          &  zphys_ph5            , &       ! in: pressure at i/f
                          &  p1d_y5               , &       ! out: radiances
                          &  p1d_x                , &       ! in: control variable
                          &  p1d_x_xt             , &       ! in: extra fields
                          &  zphys_p              , &       ! in: pressure
                          &  zphys_ph             , &       ! in: pressure at i/f
                          &  p1d_y)                         ! out: radiances

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK ('ONEDVAR_OBSOP_TL',1,ZHOOK_HANDLE) 

END SUBROUTINE ONEDVAR_OBSOP_TL
