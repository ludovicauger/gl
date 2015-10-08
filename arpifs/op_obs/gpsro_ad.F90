SUBROUTINE GPSRO_AD(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, &
                  & KDLEN,KDBDY,K_IMXCOUNT,KLEN,K_IVNMRQ,PRESF5,&
                  & PRESF5_HAT,P_TF5,P_TF5_HAT,P_QF5,P_QF5_HAT,&
                  & P_GEOPF5,P_GEOPF5_HAT,P_ZXPP_HAT)  

!**** *gpsro_AD* - Operator routine for gps radio occultation observations.

!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.  

!     PURPOSE
!     -------
!     It simulates GPSRO bending angles with a 1D operator :

!**   INTERFACE
!     ---------

!    CALL gpsro_tl(kdlen,kdbdy,K_IMXCOUNT,klen,K_IVNMRQ,presf5,presf5_prime,
!     P_TF5,P_TF5_PRIME,P_QF5,P_QF5_PRIME,P_GEOPF5,P_GEOPF5,P_ZXPP_PRIME,P_ZXPP_PRIME)  
!     WHERE KDLEN            = First dimension: Max number of observations, this set (INPUT)
!           KDBDY            = Second dimension: Max number of bodies, this set (INPUT)
!           K_IMXCOUNT       = Maximum number of bending angles per body (INPUT)
!           klen             = Number of bodies (number of bending angle profiles) (INPUT)
!           K_IVNMRQ         = Identifier of variable type (INPUT)
!           presf5           = Pressure on full levels (INPUT)
!           presf5_HAT       = Adjoint pressure on full levels (INOUT) 
!           P_TF5            = Temperature on full levels (INPUT)
!           P_TF5_HAT        = Adjoint temperature on full levels (INOUT)
!           P_QF5            = Specific humidity on full levels (INPUT)
!           P_QF5_HAT        = Adjoint specific humidity on full levels (INOUT)
!           P_GEOPF5         = Geopotential on full levels (INPUT)
!           P_GEOPF5_HAT     = Adjoint Geopotential on full levels (INOUT)
!           P_ZXPP_HAT       = Adjoint bending angle values (INOUT)  

!     gpsro_AD is called from HOPAD

!**   METHOD
!     ------
!     1) Extract the impact parameter values from ROBODY%DATA
!     2) Copy the temperature, humidity and pressure data into temporary arrays
!     3) Calculate the refractivity on the model (full) levels
!     4) Calculate the "nr" product on full levels
!     5) Evaluate the bending angles    

!**   EXTERNALS
!     ---------
!        gpscalc_refrac   - Calculate the refractivity on model (full) levels
!        gpscalc_refracAD - ADJOINT Calculate the refractivity on model (full) levels
!        gpscalc_nr       - Calculate the refractive index - radius product on full levels
!        gpscalc_nrAD     - ADJOINT Calculate the refractive index - radius product on full levels
!        gpscalc_alphaAD  - ADJOINT Calculate the bending angles

!**   MODIFICATIONS
!     -------------
!     Sean Healy      2004/10/26 : Original
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     -------------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMANCS  , ONLY : RDEGREES, RMDI
USE YOMVNMB  , ONLY : NVNUMB
USE YOMCST   , ONLY : RG
USE VARNO_MODULE, ONLY : VARNO
USE ODB_INTERFACE, ONLY: AVIEW
USE YOMLIMB,  ONLY : ROC_MAX, ROC_MIN, RUNDUL_MAX

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(AVIEW), INTENT(INOUT)       :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_IMXCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_IVNMRQ(KDLEN,KDBDY) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,YDDIMV%NFLEVG) ! pressure on **full levels**
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRESF5_HAT(KDLEN,YDDIMV%NFLEVG) ! pressure on **full levels**
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_TF5(KDLEN,0:YDDIMV%NFLEVG) ! Z_TEMP. values     "
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_TF5_HAT(KDLEN,YDDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_QF5(KDLEN,0:YDDIMV%NFLEVG) ! spec.humid values "
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_QF5_HAT(KDLEN,YDDIMV%NFLEVG) ! spec.humid values "
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_GEOPF5(KDLEN,YDDIMV%NFLEVG) ! geopotential heights "
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_GEOPF5_HAT(KDLEN,YDDIMV%NFLEVG) ! geopotential heights "
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_ZXPP_HAT(KDLEN,K_IMXCOUNT) ! bending angles (0 on exit)    
REAL(KIND=JPRB) :: Z_ALPHA_HAT(K_IMXCOUNT)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! local variables           
           
INTEGER(KIND=JPIM) :: I,J,I_K,I_L       ! loops
REAL(KIND=JPRB) :: Z_LAT                ! latitude 
REAL(KIND=JPRB) :: Z_ROC                ! radius of curvature
REAL(KIND=JPRB) :: Z_PRES(YDDIMV%NFLEVG)       ! pressure on model levels
REAL(KIND=JPRB) :: Z_PRES_HAT(YDDIMV%NFLEVG)   ! ADJOINT pressure on model levels
REAL(KIND=JPRB) :: Z_TEMP(YDDIMV%NFLEVG)       ! temperature on model levels
REAL(KIND=JPRB) :: Z_TEMP_HAT(YDDIMV%NFLEVG)   ! ADJOINT temperature on model levels
REAL(KIND=JPRB) :: Z_Q(YDDIMV%NFLEVG)          ! specific humidity on model levels 
REAL(KIND=JPRB) :: Z_Q_HAT(YDDIMV%NFLEVG)      ! ADJOINT specific humidity on model levels 
REAL(KIND=JPRB) :: ZG(YDDIMV%NFLEVG)           ! geopotential height 
REAL(KIND=JPRB) :: ZG_HAT(YDDIMV%NFLEVG)       ! ADJOINT geopotential height  
REAL(KIND=JPRB) :: Z_REFRAC(YDDIMV%NFLEVG)     ! refractivity on model levels
REAL(KIND=JPRB) :: Z_REFRAC_HAT(YDDIMV%NFLEVG) ! ADJOINT refractivity on model levels
REAL(KIND=JPRB) :: Z_NR(YDDIMV%NFLEVG)         ! refractive-index radius product on model levels
REAL(KIND=JPRB) :: Z_NR_HAT(YDDIMV%NFLEVG)     ! ADJOINT refractive-index radius product on model levels
REAL(KIND=JPRB) :: Z_A(K_IMXCOUNT)      ! impact parameter values

! new compressibility factors

REAL(KIND=JPRB) :: ZCOMP_MIX(YDDIMV%NFLEVG)            ! compressibility of moist air 
REAL(KIND=JPRB) :: ZCOMP_MIX_HAT(YDDIMV%NFLEVG)            ! compressibility of moist air 
REAL(KIND=JPRB) :: ZCOMP_DRY_INV(YDDIMV%NFLEVG)        ! inverse of comp. of dry air
REAL(KIND=JPRB) :: ZCOMP_DRY_INV_HAT(YDDIMV%NFLEVG)        ! inverse of comp. of dry air
REAL(KIND=JPRB) :: ZCOMP_WET_INV(YDDIMV%NFLEVG)        ! inverse of comp. of water vap.
REAL(KIND=JPRB) :: ZCOMP_WET_INV_HAT(YDDIMV%NFLEVG)        ! inverse of comp. of water vap.


#include "gpscalc_compress.intfb.h"
#include "gpscalc_compressad.intfb.h"
#include "gpscalc_refrac.intfb.h"
#include "gpscalc_nr.intfb.h"
#include "gpscalc_refracad.intfb.h"
#include "gpscalc_nrad.intfb.h"
#include "gpscalc_alphaad.intfb.h"


! initialise local adjoint variables

IF (LHOOK) CALL DR_HOOK('GPSRO_AD',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)
Z_PRES_HAT(:)   = 0.0_JPRB
Z_TEMP_HAT(:)   = 0.0_JPRB
Z_Q_HAT(:)      = 0.0_JPRB
ZG_HAT(:)     = 0.0_JPRB
Z_REFRAC_HAT(:) = 0.0_JPRB
Z_NR_HAT(:)     = 0.0_JPRB
Z_ALPHA_HAT(:)  = 0.0_JPRB
ZCOMP_MIX_HAT(:) = 0.0_JPRB
ZCOMP_DRY_INV_HAT(:) = 0.0_JPRB
ZCOMP_WET_INV_HAT(:) = 0.0_JPRB

! loop through each ob

DO I = 1, KLEN   

! lat and radius of curvature at each location

  Z_LAT = ROBHDR%DATA(I,ROBHDR%LAT_AT_HDR)*RDEGREES
  Z_ROC = SATHDR%DATA(I,SATHDR%RADCURV_AT_GNSSRO) + SATHDR%DATA(I,SATHDR%UNDULATION_AT_GNSSRO)

!  
! Simple check for physically reasonable RoC and undulation
! The H(x) have been initialised to missing.  
!
  
  IF (SATHDR%DATA(I,SATHDR%RADCURV_AT_GNSSRO) > ROC_MAX .OR. SATHDR%DATA(I,SATHDR%RADCURV_AT_GNSSRO) < ROC_MIN ) CYCLE  

  IF (ABS(SATHDR%DATA(I,SATHDR%UNDULATION_AT_GNSSRO)) > RUNDUL_MAX) CYCLE
   
! extract the impact parameters from ROBODY%DATA

  Z_A(:) = RMDI
   
  J=1
  I_L=1 
       
  DO I_K = ROBODY%MLNKH2B(I),ROBODY%MLNKH2B(I+1) - 1
           
    IF (K_IVNMRQ(I,I_L) == VARNO%BEND_ANGLE) THEN
      
      Z_A(J) = ROBODY%DATA(I_K,ROBODY%VERTCO_REFERENCE_1_AT_BODY) 
      
      J=J+1
      
    ENDIF       
      
    I_L = I_L + 1
      
    IF (J > K_IMXCOUNT) EXIT
               
  ENDDO

! copy pressure, temp, humidity and geopotential height in temporary arrays 
! and reverse ordering

  I_K = NFLEVG
   
  DO J = 1,NFLEVG
   
    Z_PRES(I_K) = PRESF5(I,J)
    Z_TEMP(I_K) = P_TF5(I,J) 
    Z_Q(I_K)    = P_QF5(I,J)
    ZG(I_K)   = P_GEOPF5(I,J)/RG    ! in  m   
      
    I_K = I_K-1
      
  ENDDO        
               

! calculate the compressibility factors 
 
  CALL GPSCALC_COMPRESS(NFLEVG, &
   & Z_PRES, &
   & Z_TEMP, &
   & Z_Q,     &
   & ZCOMP_MIX, &
   & ZCOMP_DRY_INV, &
   & ZCOMP_WET_INV)            
 
! calculate the refractivity on model levels

  CALL GPSCALC_REFRAC(NFLEVG, &
   & Z_PRES, &
   & Z_TEMP, &
   & Z_Q, & 
   & ZCOMP_DRY_INV, &
   & ZCOMP_WET_INV, &     
   & Z_REFRAC)  ! output   

! calculate the nr product and geometric heights
   
  CALL GPSCALC_NR(NFLEVG, &
   & Z_ROC,     &
   & Z_LAT,     &
   & ZG,      &
   & Z_REFRAC,  &
   & ZCOMP_MIX, &   
   & Z_NR)  


! now do the adjoint bit

  Z_ALPHA_HAT(:) = Z_ALPHA_HAT(:) + P_ZXPP_HAT(I,1:K_IMXCOUNT) 
   
  P_ZXPP_HAT(I,1:K_IMXCOUNT) = 0.0_JPRB
   
  CALL GPSCALC_ALPHAAD(K_IMXCOUNT, &
   & NFLEVG,   &
   & Z_ROC,     &  ! radius of curvature      
   & Z_A,        &
   & Z_REFRAC,   &
   & Z_REFRAC_HAT, &
   & Z_NR,       &
   & Z_NR_HAT, &
   & Z_TEMP, &
   & Z_TEMP_HAT, &   
   & Z_ALPHA_HAT)   
           
! alpha_hat(:) should now be zero 

  CALL GPSCALC_NRAD(NFLEVG, &
   & Z_ROC,     &
   & Z_LAT,     &
   & ZG,      &
   & ZG_HAT, &
   & Z_REFRAC,  &
   & Z_REFRAC_HAT, &
   & ZCOMP_MIX, &   
   & ZCOMP_MIX_HAT, &         
   & Z_NR_HAT)  

! nr_hat(:) should now be zero

  CALL GPSCALC_REFRACAD(NFLEVG, &
   & Z_PRES, &
   & Z_PRES_HAT, &
   & Z_TEMP,   &
   & Z_TEMP_HAT, &
   & Z_Q,       &
   & Z_Q_HAT, &
   & ZCOMP_DRY_INV, &
   & ZCOMP_DRY_INV_HAT, &
   & ZCOMP_WET_INV, &     
   & ZCOMP_WET_INV_HAT, &        
   & Z_REFRAC_HAT)     

! refrac_hat(:) should now be zero

! calculate the compressibility factors 
 
  CALL GPSCALC_COMPRESSAD(NFLEVG, &
   & Z_PRES, &
   & Z_PRES_HAT, &
   & Z_TEMP, &
   & Z_TEMP_HAT, &
   & Z_Q,     &
   & Z_Q_HAT, &
   & ZCOMP_MIX_HAT, &
   & ZCOMP_DRY_INV_HAT, &
   & ZCOMP_WET_INV_HAT)   

  I_K = NFLEVG
   
  DO J = 1,NFLEVG
   
    PRESF5_HAT(I,J) = PRESF5_HAT(I,J) + Z_PRES_HAT(I_K)
    Z_PRES_HAT(I_K) = 0.0_JPRB
      
    P_TF5_HAT(I,J) = P_TF5_HAT(I,J) + Z_TEMP_HAT(I_K)
    Z_TEMP_HAT(I_K) = 0.0_JPRB
       
    P_QF5_HAT(I,J) = P_QF5_HAT(I,J) + Z_Q_HAT(I_K)
    Z_Q_HAT(I_K) = 0.0_JPRB
           
    P_GEOPF5_HAT(I,J) = P_GEOPF5_HAT(I,J) + ZG_HAT(I_K)/RG   
    ZG_HAT(I_K) = 0.0_JPRB
      
    I_K = I_K-1
      
  ENDDO        

ENDDO

P_ZXPP_HAT(:,:)=0.0_JPRB

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPSRO_AD',1,ZHOOK_HANDLE)


END SUBROUTINE GPSRO_AD
