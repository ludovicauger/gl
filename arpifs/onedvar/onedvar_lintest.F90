SUBROUTINE ONEDVAR_LINTEST (KSAT, K1D_X, K1D_Y, K1D_Z, KNUMB, &
 &      PT         , &   ! in:  temperature
 &      pq         , &   ! in:  spec. humidity
 &      pten_t     , &   ! in:  temperature tendency 
 &      pten_q     , &   ! in:  spec. humidity tendency         
 &      pt_2m      , &   ! in:  temperature @ 2m
 &      pq_2m      , &   ! in:  spec. humidity @ 2m
 &      ptd_2m     , &   ! in:  dew-point temperature @ 2m
 &      pu_star    , &   ! in:  wind stress, u
 &      pv_star    , &   ! in:  wind stress, v                             
 &      pu_10m     , &   ! in:  wind speed, u @ 10m
 &      pv_10m     , &   ! in:  wind speed, v @ 10m
 &      psh_sfc    , &   ! in:  sensible heat flux @ sfc
 &      plh_sfc    , &   ! in:  latent heat flux @ sfc
 &      psea_ice   , &   ! in:  sea-ice matrix
 &      pland_sea  , &   ! in:  land-sea matrix
 &      p_sfc      , &   ! in:  pressure @ sfc
 &      pt_sfc     , &   ! in:  skin temperature @ sfc  
 &      pperturb   , &   ! in:  (x) perturbation 
 &      p1d_y_lin )      ! out: (y) linearity test
     
!**** 1D-Var linearity test in clouds/precipitation for SSM/I radiances
!     P. Bauer    May 2005

!     Runs TL vs. finite differences for testing observation operator linearity

!     ONEDVAR_LINTEST is called from ONEDVAR_RAINTB

!     Modifications:
!      A Geer 28/11/06 to run linearity test with a supplied perturbation and state
!                      Any reference to the FG/analysis is now irrelevant here.
!                      Also updated to use 10m u&v wind in the control vector

!**** MODULES

!* KIND     
USE PARKIND1     , ONLY: JPIM, JPRB
USE YOMHOOK      , ONLY: LHOOK,   DR_HOOK

!* IFS
USE YOMDIMV      , ONLY: YRDIMV

IMPLICIT NONE 

!**** VARIABLES
!* IN/OUTPUT
INTEGER (KIND=JPIM), INTENT (IN) :: KSAT, K1D_X, K1D_Y, K1D_Z, KNUMB

REAL (KIND=JPRB), INTENT (IN), DIMENSION (YRDIMV%NFLEVG) :: &
 & PT       , &
 & PQ       , &
 & PTEN_T   , &
 & PTEN_Q   
         
REAL (KIND=JPRB), INTENT (IN) :: &
 & PT_2M    , &
 & PQ_2M    , &
 & PTD_2M   , &
 & PU_STAR  , &
 & PV_STAR  , &
 & PU_10M   , &
 & PV_10M   , &
 & PSH_SFC  , &
 & PLH_SFC  , &
 & PSEA_ICE , &
 & PLAND_SEA, &
 & P_SFC    , &
 & PT_SFC
 
REAL (KIND=JPRB), INTENT (IN), DIMENSION (K1D_X) :: PPERTURB 
 
REAL (KIND=JPRB), INTENT (OUT), DIMENSION (K1D_Y) :: P1D_Y_LIN 

!* OTHER
REAL (KIND=JPRB), DIMENSION (K1D_X)       :: Z1D_X   , Z1D_X_FD   , Z1D_X_TL   
REAL (KIND=JPRB), DIMENSION (K1D_Y)       :: Z1D_Y   , Z1D_Y_FD   , Z1D_Y_TL    

REAL (KIND=JPRB), DIMENSION (K1D_Z)       :: Z1D_X_XT, Z1D_X_XT_FD, Z1D_X_XT_TL   
              
REAL (KIND=JPRB), DIMENSION (KNUMB,K1D_X) :: ZZ1D_X   , ZZ1D_X_TL
REAL (KIND=JPRB), DIMENSION (KNUMB,K1D_Y) :: ZZ1D_Y   , ZZ1D_Y_TL
REAL (KIND=JPRB), DIMENSION (KNUMB,K1D_Z) :: ZZ1D_X_XT, ZZ1D_X_XT_TL

REAL (KIND=JPRB) :: ZHOOK_HANDLE

#include "onedvar_obsop.intfb.h"
#include "onedvar_obsop_tl.intfb.h"

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_LINTEST',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG)

!* Initialize
Z1D_X    (:) = 0.0_JPRB
Z1D_Y    (:) = 0.0_JPRB
Z1D_X_XT (:) = 0.0_JPRB

!** Linearisation state
ZZ1D_X    (:,:) = 0.0_JPRB
ZZ1D_Y    (:,:) = 0.0_JPRB
ZZ1D_X_XT (:,:) = 0.0_JPRB

ZZ1D_X    (KNUMB,         1:  NFLEVG) = PT     (1:NFLEVG) 
ZZ1D_X    (KNUMB,  NFLEVG+1:2*NFLEVG) = PQ     (1:NFLEVG) 
ZZ1D_X    (KNUMB,  2*NFLEVG+1       ) = PU_10M  
ZZ1D_X    (KNUMB,  2*NFLEVG+2       ) = PV_10M 
        
ZZ1D_X_XT (KNUMB,         1:  NFLEVG) = PTEN_T (1:NFLEVG)
ZZ1D_X_XT (KNUMB,  NFLEVG+1:2*NFLEVG) = PTEN_Q (1:NFLEVG)
ZZ1D_X_XT (KNUMB,7*NFLEVG+1         ) = PT_2M     
ZZ1D_X_XT (KNUMB,7*NFLEVG+2         ) = PQ_2M     
ZZ1D_X_XT (KNUMB,7*NFLEVG+3         ) = PTD_2M       
ZZ1D_X_XT (KNUMB,7*NFLEVG+4         ) = PU_STAR   
ZZ1D_X_XT (KNUMB,7*NFLEVG+5         ) = PV_STAR   
ZZ1D_X_XT (KNUMB,7*NFLEVG+6         ) = PSH_SFC   
ZZ1D_X_XT (KNUMB,7*NFLEVG+7         ) = PLH_SFC   
ZZ1D_X_XT (KNUMB,7*NFLEVG+8         ) = PLAND_SEA 
ZZ1D_X_XT (KNUMB,7*NFLEVG+9         ) = P_SFC     
ZZ1D_X_XT (KNUMB,7*NFLEVG+10        ) = PT_SFC    
      
Z1D_X    (:) = ZZ1D_X    (KNUMB,:)
Z1D_X_XT (:) = ZZ1D_X_XT (KNUMB,:)

CALL ONEDVAR_OBSOP (KSAT, KNUMB, K1D_X, K1D_Y, K1D_Z, ZZ1D_X, ZZ1D_X_XT, ZZ1D_Y, .TRUE.)
 
Z1D_Y    (:) = ZZ1D_Y (KNUMB,:)
Z1D_X_XT (2*NFLEVG+1 :7*NFLEVG   ) = ZZ1D_X_XT (KNUMB,2*NFLEVG+1 :7*NFLEVG   )
Z1D_X_XT (7*NFLEVG+11:7*NFLEVG+12) = ZZ1D_X_XT (KNUMB,7*NFLEVG+11:7*NFLEVG+12)

!** tangent linear
ZZ1D_X_TL    (:,:) = 0.0_JPRB
ZZ1D_Y_TL    (:,:) = 0.0_JPRB
ZZ1D_X_XT_TL (:,:) = 0.0_JPRB

!* Perturbation
ZZ1D_X_TL (KNUMB,:) = PPERTURB(:)  

!* Reset input
ZZ1D_X    (KNUMB,:                  ) = Z1D_X    (:)
ZZ1D_Y    (:    ,:                  ) = 0.0_JPRB
ZZ1D_X_XT (KNUMB,:                  ) = Z1D_X_XT (:)
ZZ1D_X_XT (KNUMB,2*NFLEVG+1:7*NFLEVG) = 0.0_JPRB

CALL ONEDVAR_OBSOP_TL (KSAT, KNUMB, K1D_X, K1D_Y, K1D_Z, ZZ1D_X, &
 & ZZ1D_X_XT, ZZ1D_Y, ZZ1D_X_TL, ZZ1D_X_XT_TL, ZZ1D_Y_TL)

Z1D_X_TL    (:) = ZZ1D_X_TL    (KNUMB,:)
Z1D_Y_TL    (:) = ZZ1D_Y_TL    (KNUMB,:)
Z1D_X_XT_TL (:) = ZZ1D_X_XT_TL (KNUMB,:)

!** finite difference
ZZ1D_X    (KNUMB,:) = Z1D_X(:) + PPERTURB(:) 
      
ZZ1D_X_XT (KNUMB,:                  ) = Z1D_X_XT (:)
ZZ1D_X_XT (KNUMB,2*NFLEVG+1:7*NFLEVG) = 0.0_JPRB
ZZ1D_Y    (:    ,:                  ) = 0.0_JPRB

CALL ONEDVAR_OBSOP (KSAT, KNUMB, K1D_X, K1D_Y, K1D_Z, ZZ1D_X, ZZ1D_X_XT, ZZ1D_Y)
      
Z1D_X_FD    (:) = ZZ1D_X    (KNUMB,:)
Z1D_Y_FD    (:) = ZZ1D_Y    (KNUMB,:)
Z1D_X_XT_FD (:) = ZZ1D_X_XT (KNUMB,:)

!* Linearity test 
P1D_Y_LIN (:) = 1.0E+10_JPRB
WHERE (Z1D_Y_TL (:) /= 0.0_JPRB) &
 & P1D_Y_LIN (:) = (Z1D_Y_FD (:) - Z1D_Y (:)) / Z1D_Y_TL (:)
      
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK ('ONEDVAR_LINTEST',1,ZHOOK_HANDLE)

END SUBROUTINE ONEDVAR_LINTEST

