SUBROUTINE ONEDVAR_LINTEST(YDVAB,YDDIMV,KSAT, K1D_X, K1D_Y, K1D_Z, KNUMB,&
 &      PT         ,&! in:  temperature
 &      PQ         ,&! in:  spec. humidity
 &      PTEN_T     ,&! in:  temperature tendency 
 &      PTEN_Q     ,&! in:  spec. humidity tendency         
 &      PT_2M      ,&! in:  temperature @ 2m
 &      PQ_2M      ,&! in:  spec. humidity @ 2m
 &      PTD_2M     ,&! in:  dew-point temperature @ 2m
 &      PU_STAR    ,&! in:  wind stress, u
 &      PV_STAR    ,&! in:  wind stress, v                             
 &      PU_10M     ,&! in:  wind speed, u @ 10m
 &      PV_10M     ,&! in:  wind speed, v @ 10m
 &      PSH_SFC    ,&! in:  sensible heat flux @ sfc
 &      PLH_SFC    ,&! in:  latent heat flux @ sfc
 &      PSEA_ICE   ,&! in:  sea-ice matrix
 &      PLAND_SEA  ,&! in:  land-sea matrix
 &      P_SFC      ,&! in:  pressure @ sfc
 &      PT_SFC     ,&! in:  skin temperature @ sfc  
 &      PPERTURB   ,&! in:  (x) perturbation 
 &      P1D_Y_LIN )      ! out: (y) linearity test)
     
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
USE YOMVERT      , ONLY : TVAB
USE YOMDIMV      , ONLY : TDIMV
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK

!* IFS

IMPLICIT NONE 

!**** VARIABLES
!* IN/OUTPUT
TYPE(TVAB)         , INTENT (IN) :: YDVAB
TYPE(TDIMV)        , INTENT (IN) :: YDDIMV
INTEGER (KIND=JPIM), INTENT (IN) :: KSAT, K1D_X, K1D_Y, K1D_Z, KNUMB

REAL (KIND=JPRB), INTENT (IN), DIMENSION (YDDIMV%NFLEVG) ::&
 & PT       ,&
 & PQ       ,&
 & PTEN_T   ,&
 & PTEN_Q   
         
REAL (KIND=JPRB), INTENT (IN) ::&
 & PT_2M    ,&
 & PQ_2M    ,&
 & PTD_2M   ,&
 & PU_STAR  ,&
 & PV_STAR  ,&
 & PU_10M   ,&
 & PV_10M   ,&
 & PSH_SFC  ,&
 & PLH_SFC  ,&
 & PSEA_ICE ,&
 & PLAND_SEA,&
 & P_SFC    ,&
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
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)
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

CALL ONEDVAR_OBSOP(YDVAB,YDDIMV,KSAT, KNUMB, K1D_X, K1D_Y, K1D_Z, ZZ1D_X, ZZ1D_X_XT, ZZ1D_Y, .TRUE.)
 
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

CALL ONEDVAR_OBSOP_TL(YDVAB,YDDIMV,KSAT, KNUMB, K1D_X, K1D_Y, K1D_Z, ZZ1D_X,&
 & ZZ1D_X_XT, ZZ1D_Y, ZZ1D_X_TL, ZZ1D_X_XT_TL, ZZ1D_Y_TL)

Z1D_X_TL    (:) = ZZ1D_X_TL    (KNUMB,:)
Z1D_Y_TL    (:) = ZZ1D_Y_TL    (KNUMB,:)
Z1D_X_XT_TL (:) = ZZ1D_X_XT_TL (KNUMB,:)

!** finite difference
ZZ1D_X    (KNUMB,:) = Z1D_X(:) + PPERTURB(:) 
      
ZZ1D_X_XT (KNUMB,:                  ) = Z1D_X_XT (:)
ZZ1D_X_XT (KNUMB,2*NFLEVG+1:7*NFLEVG) = 0.0_JPRB
ZZ1D_Y    (:    ,:                  ) = 0.0_JPRB

CALL ONEDVAR_OBSOP(YDVAB,YDDIMV,KSAT, KNUMB, K1D_X, K1D_Y, K1D_Z, ZZ1D_X, ZZ1D_X_XT, ZZ1D_Y)
      
Z1D_X_FD    (:) = ZZ1D_X    (KNUMB,:)
Z1D_Y_FD    (:) = ZZ1D_Y    (KNUMB,:)
Z1D_X_XT_FD (:) = ZZ1D_X_XT (KNUMB,:)

!* Linearity test 
P1D_Y_LIN (:) = 1.0E+10_JPRB
WHERE (Z1D_Y_TL (:) /= 0.0_JPRB)&
 & P1D_Y_LIN (:) = (Z1D_Y_FD (:) - Z1D_Y (:)) / Z1D_Y_TL (:)
      
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK ('ONEDVAR_LINTEST',1,ZHOOK_HANDLE)

END SUBROUTINE ONEDVAR_LINTEST

