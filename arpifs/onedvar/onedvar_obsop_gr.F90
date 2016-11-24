SUBROUTINE ONEDVAR_OBSOP_GR(YDVAB,YDDIMV,KSAT, KPROMA, K1D_X, K1D_Y, K1D_Z, &
                           &   P1D_X5, P1D_X_XT5, P1D_Y, PDJ_O, PDJ_OX)

!**** Gradient of observation operator for 
!     1D-Var in clouds/precipitation for SSM/I radiances 

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Call simplified moist physics
!     2. Call RTTOV-interface of gradient of observation operator
!     3. Call adjoint of simplified moist physics

!     ONEDVAR_OBSOP is called from ONEDVAR_RAINTB, ONEDVAR_SIMUL

!     Modifications:

!     A. Geer     22-Mar-2006  Add 10m wind to control vector
!     C. O'Dell   Dec-2006  Slight changes necessary for multiple sensors
!     A. Geer     11-Nov-2007  RTTOV9 compatible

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
INTEGER (KIND=JPIM), INTENT    (IN)                           :: KSAT, KPROMA
INTEGER (KIND=JPIM), INTENT    (IN)                           :: K1D_X, K1D_Y, K1D_Z
REAL    (KIND=JPRB), INTENT    (IN), DIMENSION (KPROMA,K1D_X) :: P1D_X5
REAL    (KIND=JPRB), INTENT (INOUT), DIMENSION (KPROMA,K1D_Z) :: P1D_X_XT5
REAL    (KIND=JPRB), INTENT    (IN), DIMENSION (KPROMA,K1D_Y) :: PDJ_O   
REAL    (KIND=JPRB), INTENT (INOUT), DIMENSION (KPROMA,K1D_Y) :: P1D_Y  
REAL    (KIND=JPRB), INTENT   (OUT), DIMENSION (KPROMA,K1D_X) :: PDJ_OX  

!* OTHER                      
INTEGER (KIND=JPIM) :: I_LEV, I_PRINT, I_FLEVG, I_PROMA
INTEGER (KIND=JPIM) :: ICHANNELS
    
REAL    (KIND=JPRB), DIMENSION (KPROMA,K1D_X) :: Z1D_X
REAL    (KIND=JPRB), DIMENSION (KPROMA,K1D_Z) :: Z1D_X_XT
    
REAL    (KIND=JPRB), DIMENSION (KPROMA,YDDIMV%NFLEVG+1) :: ZPHYS_PH5, ZPHYS_PH
    
REAL    (KIND=JPRB), DIMENSION (KPROMA,YDDIMV%NFLEVG) :: ZPHYS_RFL5, ZPHYS_SFL5, ZPHYS_TET5, ZPHYS_TEQ5  
REAL    (KIND=JPRB), DIMENSION (KPROMA,YDDIMV%NFLEVG) :: ZPHYS_RFL , ZPHYS_SFL , ZPHYS_TET , ZPHYS_TEQ  
REAL    (KIND=JPRB), DIMENSION (KPROMA,YDDIMV%NFLEVG) :: ZPHYS_CWC5, ZPHYS_CIC5, ZPHYS_CC5, ZPHYS_T5, ZPHYS_Q5, ZPHYS_P5  
REAL    (KIND=JPRB), DIMENSION (KPROMA,YDDIMV%NFLEVG) :: ZPHYS_CWC , ZPHYS_CIC , ZPHYS_CC , ZPHYS_T , ZPHYS_Q , ZPHYS_P
REAL    (KIND=JPRB), DIMENSION (KPROMA)        :: ZPHYS_PS5 , ZPHYS_SH5 , ZPHYS_LH5, ZPHYS_US5, ZPHYS_VS5   
REAL    (KIND=JPRB), DIMENSION (KPROMA)        :: ZPHYS_PS  , ZPHYS_SH  , ZPHYS_LH , ZPHYS_US , ZPHYS_VS
REAL    (KIND=JPRB), DIMENSION (KPROMA)        :: ZPHYS_SRF5, ZPHYS_CRF5,  Z_SFC
REAL    (KIND=JPRB), DIMENSION (KPROMA)        :: ZPHYS_SRF , ZPHYS_CRF  

REAL (KIND=JPRB) :: ZHOOK_HANDLE

!* INTERFACES
#include "phys_nl.intfb.h"
#include "phys_ad.intfb.h"
!#include "onedvar_obsop_rttov.intfb.h"
!#include "onedvar_obsop_grad_rttov.intfb.h"

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_OBSOP_GR',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)
!* START 

PDJ_OX (:,:) = 0.0_JPRB
I_PRINT      = 0     
I_FLEVG      = NFLEVG
        
!* Control variable 
ZPHYS_T5   (1:KPROMA,1:NFLEVG) = P1D_X5   (1:KPROMA,       1:  NFLEVG)
ZPHYS_Q5   (1:KPROMA,1:NFLEVG) = P1D_X5   (1:KPROMA,NFLEVG+1:2*NFLEVG)
    
!* Others
ZPHYS_TET5 (1:KPROMA,1:NFLEVG) = P1D_X_XT5 (1:KPROMA,       1:  NFLEVG)
ZPHYS_TEQ5 (1:KPROMA,1:NFLEVG) = P1D_X_XT5 (1:KPROMA,NFLEVG+1:2*NFLEVG)
    
ZPHYS_PS5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+9)
ZPHYS_SH5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+6)
ZPHYS_LH5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+7)
ZPHYS_US5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+4)
ZPHYS_VS5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+5)

!* Set up pressure at ML
DO I_PROMA = 1, KPROMA
   Z_SFC (I_PROMA) = P1D_X_XT5 (I_PROMA,7*NFLEVG+9)
   ZPHYS_PH5 (I_PROMA,1:NFLEVG+1) = YDVAB%VBH (0:NFLEVG) * Z_SFC (I_PROMA) + YDVAB%VAH (0:NFLEVG)
ENDDO
    
DO I_LEV =  NFLEVG, 1, -1
  ZPHYS_P5 (1:KPROMA,I_LEV) = 0.5_JPRB * (ZPHYS_PH5 (1:KPROMA,I_LEV) + ZPHYS_PH5 (1:KPROMA,I_LEV+1))
ENDDO
                
!* Initialize for safety
ZPHYS_RFL5 (:,:) = 0.0_JPRB
ZPHYS_SFL5 (:,:) = 0.0_JPRB
ZPHYS_CWC5 (:,:) = 0.0_JPRB
ZPHYS_CIC5 (:,:) = 0.0_JPRB
ZPHYS_CC5  (:,:) = 0.0_JPRB
ZPHYS_CRF5 (:)   = 0.0_JPRB
ZPHYS_SRF5 (:)   = 0.0_JPRB

!* Moist physics
CALL PHYS_NL (I_FLEVG, KPROMA, &
 &   ZPHYS_T5                  , &            ! in:  T
 &   ZPHYS_Q5                  , &            ! in:  q, rh'
 &   ZPHYS_P5                  , &            ! in:  p
 &   ZPHYS_PH5                 , &            ! in:  ph
 &   ZPHYS_TET5                , &            ! in:  ten_t
 &   ZPHYS_TEQ5                , &            ! in:  ten_q
 &   ZPHYS_SH5                 , &            ! in:  sh_sfc
 &   ZPHYS_LH5                 , &            ! in:  lh_sfc
 &   ZPHYS_US5                 , &            ! in:  u_star
 &   ZPHYS_VS5                 , &            ! in:  v_star
 &   ZPHYS_RFL5                , &            ! out: rain flux
 &   ZPHYS_SFL5                , &            ! out: snow flux
 &   ZPHYS_CWC5                , &            ! out: cloud water
 &   ZPHYS_CIC5                , &            ! out: cloud ice
 &   ZPHYS_CC5                 , &            ! out: cloud cover
 &   ZPHYS_SRF5                , &            ! out: strt. rain flux at sfc
 &   ZPHYS_CRF5)                              ! out: conv. rain flux at sfc

                        
P1D_X_XT5 (1:KPROMA,2*NFLEVG+1:3*NFLEVG) = ZPHYS_RFL5 (1:KPROMA,1:NFLEVG)
P1D_X_XT5 (1:KPROMA,3*NFLEVG+1:4*NFLEVG) = ZPHYS_SFL5 (1:KPROMA,1:NFLEVG)
P1D_X_XT5 (1:KPROMA,4*NFLEVG+1:5*NFLEVG) = ZPHYS_CWC5 (1:KPROMA,1:NFLEVG)
P1D_X_XT5 (1:KPROMA,5*NFLEVG+1:6*NFLEVG) = ZPHYS_CIC5 (1:KPROMA,1:NFLEVG)
P1D_X_XT5 (1:KPROMA,6*NFLEVG+1:7*NFLEVG) = ZPHYS_CC5  (1:KPROMA,1:NFLEVG)

P1D_X_XT5 (1:KPROMA,7*NFLEVG+11) = ZPHYS_SRF5 (1:KPROMA)                  
P1D_X_XT5 (1:KPROMA,7*NFLEVG+12) = ZPHYS_CRF5 (1:KPROMA)

Z1D_X    (:,:) = 0.0_JPRB
Z1D_X_XT (:,:) = 0.0_JPRB                       

ICHANNELS = K1D_Y * KPROMA

CALL ONEDVAR_OBSOP_GRAD_RTTOV (KSAT, &
 &  K1D_X, K1D_Y, K1D_Z, &        
 &  ICHANNELS           , &
 &  I_FLEVG, KPROMA     , &            ! in: levels, profiles
 &  p1d_x5              , &
 &  p1d_x_xt5           , &
 &  z1d_x               , &
 &  z1d_x_xt            , &
 &  zphys_p5            , &            ! in: pressure
 &  zphys_ph5           , &            ! in: pressure at i/f
 &  p1d_y               , &
 &  pdj_o)

ZPHYS_T   (1:KPROMA,1:NFLEVG) = Z1D_X      (1:KPROMA,       1:  NFLEVG)
ZPHYS_Q   (1:KPROMA,1:NFLEVG) = Z1D_X      (1:KPROMA,NFLEVG+1:2*NFLEVG)
    
ZPHYS_RFL (1:KPROMA,1:NFLEVG) = Z1D_X_XT (1:KPROMA,2*NFLEVG+1:3*NFLEVG)
ZPHYS_SFL (1:KPROMA,1:NFLEVG) = Z1D_X_XT (1:KPROMA,3*NFLEVG+1:4*NFLEVG)
ZPHYS_CWC (1:KPROMA,1:NFLEVG) = Z1D_X_XT (1:KPROMA,4*NFLEVG+1:5*NFLEVG)
ZPHYS_CIC (1:KPROMA,1:NFLEVG) = Z1D_X_XT (1:KPROMA,5*NFLEVG+1:6*NFLEVG)
ZPHYS_CC  (1:KPROMA,1:NFLEVG) = Z1D_X_XT (1:KPROMA,6*NFLEVG+1:7*NFLEVG)

!* Reset Reset local trajectory fields to input
ZPHYS_TET5 (1:KPROMA,1:NFLEVG) = P1D_X_XT5 (1:KPROMA,       1:  NFLEVG)
ZPHYS_TEQ5 (1:KPROMA,1:NFLEVG) = P1D_X_XT5 (1:KPROMA,NFLEVG+1:2*NFLEVG)
    
ZPHYS_PS5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+9)
ZPHYS_SH5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+6)
ZPHYS_LH5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+7)
ZPHYS_US5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+4)
ZPHYS_VS5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+5)

!* Set up pressure at ML
DO I_PROMA = 1, KPROMA
   Z_SFC (I_PROMA) = P1D_X_XT5 (I_PROMA,7*NFLEVG+9)
   ZPHYS_PH5 (I_PROMA,1:NFLEVG+1) = YDVAB%VBH (0:NFLEVG) * Z_SFC (I_PROMA) + YDVAB%VAH (0:NFLEVG)
ENDDO
    
DO I_LEV =  NFLEVG, 1, -1
  ZPHYS_P5 (1:KPROMA,I_LEV) = 0.5_JPRB * (ZPHYS_PH5 (1:KPROMA,I_LEV) + ZPHYS_PH5 (1:KPROMA,I_LEV+1))
ENDDO
                
!* Reset increments that are not output from RTTOV_SCATT_AD
ZPHYS_P   (:,:) = 0.0_JPRB           
ZPHYS_PH  (:,:) = 0.0_JPRB   
ZPHYS_TET (:,:) = 0.0_JPRB    
ZPHYS_TEQ (:,:) = 0.0_JPRB   
ZPHYS_PS  (:)   = 0.0_JPRB 
ZPHYS_SH  (:)   = 0.0_JPRB 
ZPHYS_LH  (:)   = 0.0_JPRB    
ZPHYS_US  (:)   = 0.0_JPRB   
ZPHYS_VS  (:)   = 0.0_JPRB    
ZPHYS_SRF (:)   = 0.0_JPRB  
ZPHYS_CRF (:)   = 0.0_JPRB            

ZPHYS_RFL5 (:,:) = 0.0_JPRB
ZPHYS_SFL5 (:,:) = 0.0_JPRB
ZPHYS_CWC5 (:,:) = 0.0_JPRB
ZPHYS_CIC5 (:,:) = 0.0_JPRB
ZPHYS_CC5  (:,:) = 0.0_JPRB
ZPHYS_CRF5 (:)   = 0.0_JPRB
ZPHYS_SRF5 (:)   = 0.0_JPRB

!* Moist physics, AD
CALL PHYS_AD (I_FLEVG, KPROMA, &
 &   ZPHYS_T5                  , &            ! in:  T
 &   ZPHYS_Q5                  , &            ! in:  q, rh'
 &   ZPHYS_P5                  , &            ! in:  p
 &   ZPHYS_PH5                 , &            ! in:  ph
 &   ZPHYS_TET5                , &            ! in:  ten_t
 &   ZPHYS_TEQ5                , &            ! in:  ten_q
 &   ZPHYS_SH5                 , &            ! in:  sh_sfc
 &   ZPHYS_LH5                 , &            ! in:  lh_sfc
 &   ZPHYS_RFL5                , &            ! inout: rain flux
 &   ZPHYS_SFL5                , &            ! inout: snow flux
 &   ZPHYS_CWC5                , &            ! inout: cloud water
 &   ZPHYS_CIC5                , &            ! inout: cloud ice
 &   ZPHYS_CC5                 , &            ! inout: cloud cover
 &   ZPHYS_SRF5                , &            ! inout: strt. rain flux at sfc
 &   ZPHYS_CRF5                , &            ! inout: conv. rain flux at sfc            
 &   ZPHYS_T                   , &            ! out: T, inc.
 &   ZPHYS_Q                   , &            ! out: q, rh', inc.
 &   ZPHYS_P                   , &            ! out: p, inc.
 &   ZPHYS_PH                  , &            ! out: ph, rh', inc.
 &   ZPHYS_TET                 , &            ! out: ten_t, inc.
 &   ZPHYS_TEQ                 , &            ! out: ten_q, inc.
 &   ZPHYS_SH                  , &            ! out: sh_sfc, inc.
 &   ZPHYS_LH                  , &            ! out: lh_sfc, inc.
 &   ZPHYS_RFL                 , &            ! out: rain flux, inc.
 &   ZPHYS_SFL                 , &            ! out: snow flux, inc.
 &   ZPHYS_CWC                 , &            ! out: cloud water, inc.
 &   ZPHYS_CIC                 , &            ! out: cloud ice, inc.
 &   ZPHYS_CC                  , &            ! out: cloud cover, inc.
 &   ZPHYS_SRF                 , &            ! out: strt. rain flux at sfc, inc.
 &   ZPHYS_CRF)                                ! out: conv. rain flux at sfc, inc.            

PDJ_OX (1:KPROMA,       1:  NFLEVG) = ZPHYS_T (1:KPROMA,1:NFLEVG)       
PDJ_OX (1:KPROMA,NFLEVG+1:2*NFLEVG) = ZPHYS_Q (1:KPROMA,1:NFLEVG)
PDJ_OX (1:KPROMA,       2*NFLEVG+1) = Z1D_X   (1:KPROMA,2*NFLEVG+1) ! u10
PDJ_OX (1:KPROMA,       2*NFLEVG+2) = Z1D_X   (1:KPROMA,2*NFLEVG+2) ! v10
              
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK ('ONEDVAR_OBSOP_GR',1,ZHOOK_HANDLE)
END SUBROUTINE ONEDVAR_OBSOP_GR
