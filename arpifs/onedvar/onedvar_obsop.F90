SUBROUTINE ONEDVAR_OBSOP(YDVAB,YDDIMV,KSAT, KPROMA, K1D_X, K1D_Y, K1D_Z, &
                       &  P1D_X5, P1D_X_XT5, P1D_Y, LD1D_PHYSICS,&
                       &  P1D_Y_CLEAR, PCFRAC)

!**** Observation operator for 
!     1D-Var in clouds/precipitation for SSM/I radiances 

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Call simplified moist physics (by default or if optional
!        parameter ld1d_physics is true. If ld1d_physics is false,
!        cloud profiles may be supplied in p1d_x_xt5 - note, not in ad or tl)
!     2. Call RTTOV-interface of observation operator

!     ONEDVAR_OBSOP is called from ONEDVAR_RAINTB, ONEDVAR_SIMUL,
!                                  ONEDVAR_SCREEN, ONEDVAR_LINTEST

!     Modifications:

!     A. Geer     22-Mar-2006  Add 10m wind to control vector
!     A. Geer     05-Feb-2007  Add option to bypass the linear physics
!     C. O'Dell      Dec-2006  Slight changes necessary for multiple sensors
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
INTEGER (KIND=JPIM), INTENT    (IN)                           :: KSAT, KPROMA, K1D_X, K1D_Y, K1D_Z
REAL    (KIND=JPRB), INTENT    (IN), DIMENSION (KPROMA,K1D_X) :: P1D_X5
REAL    (KIND=JPRB), INTENT (INOUT), DIMENSION (KPROMA,K1D_Z) :: P1D_X_XT5
REAL    (KIND=JPRB), INTENT   (OUT), DIMENSION (KPROMA,K1D_Y) :: P1D_Y   
LOGICAL,             INTENT    (IN), OPTIONAL                 :: LD1D_PHYSICS
! Optional diagnostic variables
REAL    (KIND=JPRB), INTENT   (OUT), OPTIONAL, DIMENSION (KPROMA,K1D_Y) :: P1D_Y_CLEAR  
REAL    (KIND=JPRB), INTENT   (OUT), OPTIONAL, DIMENSION (KPROMA)       :: PCFRAC  
   
!* OTHER                      
INTEGER (KIND=JPIM) :: I_LEV, I_PRINT, I_FLEVG, I_PROMA
INTEGER (KIND=JPIM) :: ICHANNELS
REAL    (KIND=JPRB), DIMENSION (KPROMA,YDDIMV%NFLEVG+1) :: ZPHYS_PH5
REAL    (KIND=JPRB), DIMENSION (KPROMA,YDDIMV%NFLEVG)   :: ZPHYS_RFL5, ZPHYS_SFL5, ZPHYS_TET5, ZPHYS_TEQ5  
REAL    (KIND=JPRB), DIMENSION (KPROMA,YDDIMV%NFLEVG)   :: ZPHYS_CWC5, ZPHYS_CIC5, ZPHYS_CC5, ZPHYS_T5
REAL    (KIND=JPRB), DIMENSION (KPROMA,YDDIMV%NFLEVG)   :: ZPHYS_Q5, ZPHYS_P5  
REAL    (KIND=JPRB), DIMENSION (KPROMA)          :: ZPHYS_PS5 , ZPHYS_SH5 , ZPHYS_LH5, ZPHYS_US5, ZPHYS_VS5   
REAL    (KIND=JPRB), DIMENSION (KPROMA)          :: ZPHYS_CRF5, ZPHYS_SRF5, Z_SFC 
LOGICAL :: LLUSE_1D_PHYSICS
REAL    (KIND=JPRB), DIMENSION (KPROMA,K1D_Y) :: Z1D_Y_CLEAR  
REAL    (KIND=JPRB), DIMENSION (KPROMA)       :: ZCFRAC
           
! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE
    
!* INTERFACES
#include "phys_nl.intfb.h"
!#include "onedvar_obsop_rttov.intfb.h"

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_OBSOP',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)
! Determine if we should use the linearised 1D moist physics 
IF (PRESENT(LD1D_PHYSICS)) THEN 
  LLUSE_1D_PHYSICS = LD1D_PHYSICS
ELSE
  ! Default: use 1D moist physics
  LLUSE_1D_PHYSICS = .TRUE.
ENDIF 

I_PRINT   = 0  
I_FLEVG   = NFLEVG
  
!* Set up pressure at ML
DO I_PROMA = 1, KPROMA
   Z_SFC (I_PROMA) = P1D_X_XT5 (I_PROMA,7*NFLEVG+9)
   ZPHYS_PH5 (I_PROMA,1:NFLEVG+1) = YDVAB%VBH (0:NFLEVG) * Z_SFC (I_PROMA) + YDVAB%VAH (0:NFLEVG)
ENDDO
    
DO I_LEV =  NFLEVG, 1, -1
  ZPHYS_P5 (1:KPROMA,I_LEV) = 0.5_JPRB * (ZPHYS_PH5 (1:KPROMA,I_LEV) + ZPHYS_PH5 (1:KPROMA,I_LEV+1))
ENDDO

IF (LLUSE_1D_PHYSICS) THEN

  !* Control variable 
  ZPHYS_T5  (1:KPROMA,1:NFLEVG)  = P1D_X5 (1:KPROMA,       1:  NFLEVG)
  ZPHYS_Q5  (1:KPROMA,1:NFLEVG)  = P1D_X5 (1:KPROMA,NFLEVG+1:2*NFLEVG)

  !* Others
  ZPHYS_TET5 (1:KPROMA,1:NFLEVG) = P1D_X_XT5 (1:KPROMA,       1:  NFLEVG)
  ZPHYS_TEQ5 (1:KPROMA,1:NFLEVG) = P1D_X_XT5 (1:KPROMA,NFLEVG+1:2*NFLEVG)

  ZPHYS_PS5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+9)
  ZPHYS_SH5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+6)
  ZPHYS_LH5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+7)
  ZPHYS_US5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+4)
  ZPHYS_VS5  (1:KPROMA) = P1D_X_XT5 (1:KPROMA,7*NFLEVG+5)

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

ENDIF
                                            
ICHANNELS = K1D_Y * KPROMA

CALL ONEDVAR_OBSOP_RTTOV (KSAT, &
&  K1D_X, K1D_Y, K1D_Z, &       
&  ICHANNELS,       &
&  I_FLEVG, KPROMA, &   ! in: levels, profiles
&  p1d_x5,          &   ! in: control variable
&  p1d_x_xt5,       &   ! in: extra fields
&  zphys_p5,        &   ! in: pressure
&  zphys_ph5,       &   ! in: pressure at i/f
&  p1d_y,           &   ! out: radiances 
&  z1d_y_clear,     &   ! out: clear sky radiances (diagnostics only)
&  zcfrac)              ! out: cloud fraction used in 2-IC (diagnostics only)

IF ( PRESENT(P1D_Y_CLEAR) ) P1D_Y_CLEAR = Z1D_Y_CLEAR
IF ( PRESENT(PCFRAC) )      PCFRAC      = ZCFRAC

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK ('ONEDVAR_OBSOP',1,ZHOOK_HANDLE) 

END SUBROUTINE ONEDVAR_OBSOP
