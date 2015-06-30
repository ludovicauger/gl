SUBROUTINE GPSRO_TL(KDLEN,KDBDY,K_IMXCOUNT,KLEN,K_IVNMRQ,PRESF5,   &
                  & PRESF5_PRIME,P_TF5,P_TF5_PRIME,P_QF5,P_QF5_PRIME, &
                  & P_GEOPF5,P_GEOPF5_PRIME,P_ZXPP_PRIME)  

!**** *gpsro_TL* - Operator routine for gps radio occultation observations.

!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.  

!     PURPOSE
!     -------
!     It simulates GPSRO bending angles with a 1D operator :

!**   INTERFACE
!     ---------

!    CALL gpsro_tl(kdlen,kdbdy,K_IMXCOUNT,klen,K_IVNMRQ,presf5,presf5_prime,
!    P_TF5,P_TF5_PRIME,P_QF5,P_QF5_PRIME,P_GEOPF5,P_GEOPF5,P_ZXPP_PRIME,P_ZXPP_PRIME)  
!     WHERE KDLEN            = First dimension: Max number of observations, this set (INPUT)
!           KDBDY            = Second dimension: Max number of bodies, this set (INPUT)
!           K_IMXCOUNT       = Maximum number of bending angles per body (INPUT)
!           klen             = Number of bodies (number of bending angle profiles) (INPUT)
!           K_IVNMRQ         = Identifier of variable type (INPUT)
!           presf5           = Pressure on full levels (INPUT)
!           presf5_prime     = Perturbed pressure on full levels (INPUT) 
!           P_TF5            = Temperature on full levels (INPUT)
!           P_TF5_PRIME      = Perturbed temperature on full levels (INPUT)
!           P_QF5            = Specific humidity on full levels (INPUT)
!           P_QF5_PRIME      = Perturbed specific humidity on full levels (INPUT)
!           P_GEOPF5         = Geopotential on full levels (INPUT)
!           P_GEOPF5_PRIME   = Perturbed Geopotential on full levels (INPUT)
!           P_ZXPP_PRIME     = Perturbed bending angle values (OUTPUT)  

!     gpsro_tl is called from HOPTL

!**   METHOD
!     ------
!     1) Extract the impact parameter values from ROBODY
!     2) Copy the temperature, humidity and pressure data into temporary arrays
!     3) Calculate the refractivity on the model (full) levels
!     4) Calculate the "nr" product on full levels
!     5) Evaluate the bending angles    

!**   EXTERNALS
!     ---------
!        gpscalc_refractl - Calculate the refractivity on model (full) levels
!        gpscalc_nrtl     - Calculate the refractive index - radius product on full levels
!        gpscalc_alphatl  - Calculate the bending angles

!**   MODIFICATIONS
!     -------------
!     Sean Healy      2004/10/26 : Original
!     -------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMANCS  , ONLY : RDEGREES, RMDI
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDB
USE YOMVNMB  , ONLY : NVNUMB
USE YOMCST   , ONLY : RG
USE VARNO_MODULE, ONLY : VARNO
USE YOMLIMB,  ONLY : ROC_MAX, ROC_MIN, RUNDUL_MAX

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_IMXCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_IVNMRQ(KDLEN,KDBDY) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,YRDIMV%NFLEVG) ! pressure on **full levels**
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5_PRIME(KDLEN,YRDIMV%NFLEVG) ! pressure on **full levels**
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_TF5(KDLEN,0:YRDIMV%NFLEVG) ! Z_TEMP. values     "
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_TF5_PRIME(KDLEN,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_QF5(KDLEN,0:YRDIMV%NFLEVG) ! spec.humid values "
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_QF5_PRIME(KDLEN,YRDIMV%NFLEVG) ! spec.humid values "
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_GEOPF5(KDLEN,YRDIMV%NFLEVG) ! geopotential heights "
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_GEOPF5_PRIME(KDLEN,YRDIMV%NFLEVG) ! geopotential heights "
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_ZXPP_PRIME(KDLEN,K_IMXCOUNT) ! bending angles       
REAL(KIND=JPRB) :: Z_ALPHA_PRIME(K_IMXCOUNT)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! local variables           
           
INTEGER(KIND=JPIM) :: I,J,I_K,I_L         ! loops
REAL(KIND=JPRB) :: Z_LAT                  ! latitude
REAL(KIND=JPRB) :: Z_ROC                  ! radius of curvature
REAL(KIND=JPRB) :: Z_PRES(YRDIMV%NFLEVG)         ! pressure on model levels
REAL(KIND=JPRB) :: Z_PRES_PRIME(YRDIMV%NFLEVG)   ! " perturbed
REAL(KIND=JPRB) :: Z_TEMP(YRDIMV%NFLEVG)         ! Temperature on model levels 
REAL(KIND=JPRB) :: Z_TEMP_PRIME(YRDIMV%NFLEVG)   ! " perturbed 
REAL(KIND=JPRB) :: Z_Q(YRDIMV%NFLEVG)            ! Specific humidity on model levels
REAL(KIND=JPRB) :: Z_Q_PRIME(YRDIMV%NFLEVG)      ! " perturbed
REAL(KIND=JPRB) :: ZG(YRDIMV%NFLEVG)             ! geopotential height on model levels
REAL(KIND=JPRB) :: ZG_PRIME(YRDIMV%NFLEVG)       ! " perturbed 
REAL(KIND=JPRB) :: Z_REFRAC(YRDIMV%NFLEVG)       ! refractivity on model levels
REAL(KIND=JPRB) :: Z_REFRAC_PRIME(YRDIMV%NFLEVG) ! " perturbed
REAL(KIND=JPRB) :: Z_NR(YRDIMV%NFLEVG)           ! refractive index radius product
REAL(KIND=JPRB) :: Z_NR_PRIME(YRDIMV%NFLEVG)     ! " perturbed
REAL(KIND=JPRB) :: Z_A(K_IMXCOUNT)        ! impact parameter values

! new compressibility factors

REAL(KIND=JPRB) :: ZCOMP_MIX(YRDIMV%NFLEVG)            ! compressibility of moist air 
REAL(KIND=JPRB) :: ZCOMP_MIX_PRIME(YRDIMV%NFLEVG)            ! compressibility of moist air 
REAL(KIND=JPRB) :: ZCOMP_DRY_INV(YRDIMV%NFLEVG)        ! inverse of comp. of dry air
REAL(KIND=JPRB) :: ZCOMP_DRY_INV_PRIME(YRDIMV%NFLEVG)        ! inverse of comp. of dry air
REAL(KIND=JPRB) :: ZCOMP_WET_INV(YRDIMV%NFLEVG)        ! inverse of comp. of water vap.
REAL(KIND=JPRB) :: ZCOMP_WET_INV_PRIME(YRDIMV%NFLEVG)        ! inverse of comp. of water vap.


#include "gpscalc_compresstl.intfb.h"
#include "gpscalc_refractl.intfb.h"
#include "gpscalc_nrtl.intfb.h"
#include "gpscalc_alphatl.intfb.h"

#include "openmp_obs.h"

! loop through each ob

IF (LHOOK) CALL DR_HOOK('GPSRO_TL',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG)

P_ZXPP_PRIME(:,:) = RMDI ! used to be set to 0.0

DO I = 1, KLEN

! lat and radius of curvature at each location

  Z_LAT = ROBHDR(I,MDBLAT)*RDEGREES
  Z_ROC = SATHDR(I,MDB_RADCURV) + SATHDR(I,MDB_UNDULATION)
  
!  
! Simple check for physically reasonable RoC and undulation
! The H(x) have been initialised to missing.  
!

  IF (SATHDR(I,MDB_RADCURV) > ROC_MAX .OR. SATHDR(I,MDB_RADCURV) < ROC_MIN ) CYCLE  

  IF (ABS(SATHDR(I,MDB_UNDULATION)) > RUNDUL_MAX) CYCLE
   
! extract the impact parameters from ROBODY

  Z_A(:) = RMDI
   
  J=1
  I_L=1
       
  DO I_K = MLNKH2B(I),MLNKH2B(I+1) - 1
      
    IF (K_IVNMRQ(I,I_L) == VARNO%BEND_ANGLE) THEN
      
      Z_A(J) = ROBODY(I_K,MDBPPP) 
      
      J=J+1
      
    ENDIF   
      
    I_L = I_L + 1    
      
    IF (J > K_IMXCOUNT) EXIT
                     
  ENDDO
              
! copy pressure, temp, humidity and geopotential height in temporary arrays 
! and reverse ordering

  I_K = NFLEVG
   
  DO J = 1,NFLEVG
   
    Z_PRES(I_K)       = PRESF5(I,J)
    Z_PRES_PRIME(I_K) = PRESF5_PRIME(I,J)
 
    Z_TEMP(I_K)       = P_TF5(I,J) 
    Z_TEMP_PRIME(I_K) = P_TF5_PRIME(I,J)       
 
    Z_Q(I_K)          = P_QF5(I,J)
    Z_Q_PRIME(I_K)    = P_QF5_PRIME(I,J)
     
    ZG(I_K)         = P_GEOPF5(I,J)/RG              ! in m
    ZG_PRIME(I_K)   = P_GEOPF5_PRIME(I,J)/RG  
     
    I_K = I_K-1
        
  ENDDO        

! calculate the compressibility factors 
 
  CALL GPSCALC_COMPRESSTL(NFLEVG, &
   & Z_PRES, &
   & Z_PRES_PRIME, &
   & Z_TEMP, &
   & Z_TEMP_PRIME, &
   & Z_Q,     &
   & Z_Q_PRIME,     &
   & ZCOMP_MIX, &
   & ZCOMP_MIX_PRIME, &
   & ZCOMP_DRY_INV, &
   & ZCOMP_DRY_INV_PRIME, &
   & ZCOMP_WET_INV, &
   & ZCOMP_WET_INV_PRIME)   
               
! calculate the refractivity on model levels

  CALL GPSCALC_REFRACTL(NFLEVG, &
   & Z_PRES, &
   & Z_PRES_PRIME, &
   & Z_TEMP,   &
   & Z_TEMP_PRIME, &
   & Z_Q,       &
   & Z_Q_PRIME, &
   & ZCOMP_DRY_INV, &
   & ZCOMP_DRY_INV_PRIME, &
   & ZCOMP_WET_INV, &     
   & ZCOMP_WET_INV_PRIME, &     
   & Z_REFRAC,       &! output
   & Z_REFRAC_PRIME)  ! output   
   
! calculate the refractive index - radius product

  CALL GPSCALC_NRTL(NFLEVG, &
   & Z_ROC,     &
   & Z_LAT,     &
   & ZG,      &
   & ZG_PRIME, &
   & Z_REFRAC,  &
   & Z_REFRAC_PRIME, &
   & ZCOMP_MIX, &   
   & ZCOMP_MIX_PRIME, &      
   & Z_NR,      &
   & Z_NR_PRIME)  

! bending angle
        
  CALL GPSCALC_ALPHATL(K_IMXCOUNT, &
   & NFLEVG,   &
   & Z_ROC,     &  ! radius of curvature   
   & Z_A,        &
   & Z_REFRAC,   &
   & Z_REFRAC_PRIME, &
   & Z_NR,       &
   & Z_NR_PRIME, &
   & Z_TEMP, &
   & Z_TEMP_PRIME, &
   & Z_ALPHA_PRIME)           
        
! Now store the bending angles

  P_ZXPP_PRIME(I,1:K_IMXCOUNT) = Z_ALPHA_PRIME(1:K_IMXCOUNT)           
   
ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPSRO_TL',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE GPSRO_TL
