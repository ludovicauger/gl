SUBROUTINE GPSRO_AD(KFLEVG,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, &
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

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMANCS  , ONLY : RDEGREES, RMDI
USE YOMCST   , ONLY : RG
USE VARNO_MODULE, ONLY : VARNO
USE ODB_INTERFACE, ONLY: AVIEW
USE YOMLIMB,  ONLY : ROC_MAX, ROC_MIN, RUNDUL_MAX

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEVG
TYPE(AVIEW), INTENT(INOUT)       :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_IMXCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_IVNMRQ(KDLEN,KDBDY) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,KFLEVG) ! pressure on **full levels**
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRESF5_HAT(KDLEN,KFLEVG) ! pressure on **full levels**
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_TF5(KDLEN,KFLEVG) ! Z_TEMP. values     "
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_TF5_HAT(KDLEN,KFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_QF5(KDLEN,KFLEVG) ! spec.humid values "
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_QF5_HAT(KDLEN,KFLEVG) ! spec.humid values "
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_GEOPF5(KDLEN,KFLEVG) ! geopotential heights "
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_GEOPF5_HAT(KDLEN,KFLEVG) ! geopotential heights "
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_ZXPP_HAT(KDLEN,K_IMXCOUNT) ! bending angles (0 on exit)    
REAL(KIND=JPRB) :: Z_ALPHA_HAT(K_IMXCOUNT)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! local variables           
           
INTEGER(KIND=JPIM) :: I,J,I_K,I_L       ! loops
REAL(KIND=JPRB) :: Z_LAT                ! latitude 
REAL(KIND=JPRB) :: Z_ROC                ! radius of curvature
REAL(KIND=JPRB) :: Z_PRES(KFLEVG)       ! pressure on model levels
REAL(KIND=JPRB) :: Z_PRES_HAT(KFLEVG)   ! ADJOINT pressure on model levels
REAL(KIND=JPRB) :: Z_TEMP(KFLEVG)       ! temperature on model levels
REAL(KIND=JPRB) :: Z_TEMP_HAT(KFLEVG)   ! ADJOINT temperature on model levels
REAL(KIND=JPRB) :: Z_Q(KFLEVG)          ! specific humidity on model levels
REAL(KIND=JPRB) :: Z_Q_HAT(KFLEVG)      ! ADJOINT specific humidity on model levels
REAL(KIND=JPRB) :: ZG(KFLEVG)           ! geopotential height
REAL(KIND=JPRB) :: ZG_HAT(KFLEVG)       ! ADJOINT geopotential height
REAL(KIND=JPRB) :: Z_REFRAC(KFLEVG)     ! refractivity on model levels
REAL(KIND=JPRB) :: Z_REFRAC_HAT(KFLEVG) ! ADJOINT refractivity on model levels
REAL(KIND=JPRB) :: Z_NR(KFLEVG)         ! refractive-index radius product on model levels
REAL(KIND=JPRB) :: Z_NR_HAT(KFLEVG)     ! ADJOINT refractive-index radius product on model levels
REAL(KIND=JPRB) :: Z_A(K_IMXCOUNT)      ! impact parameter values

! new compressibility factors

REAL(KIND=JPRB) :: ZCOMP_MIX(KFLEVG)            ! compressibility of moist air
REAL(KIND=JPRB) :: ZCOMP_MIX_HAT(KFLEVG)            ! compressibility of moist air
REAL(KIND=JPRB) :: ZCOMP_DRY_INV(KFLEVG)        ! inverse of comp. of dry air
REAL(KIND=JPRB) :: ZCOMP_DRY_INV_HAT(KFLEVG)        ! inverse of comp. of dry air
REAL(KIND=JPRB) :: ZCOMP_WET_INV(KFLEVG)        ! inverse of comp. of water vap.
REAL(KIND=JPRB) :: ZCOMP_WET_INV_HAT(KFLEVG)        ! inverse of comp. of water vap.


#include "gpscalc_compress.intfb.h"
#include "gpscalc_compressad.intfb.h"
#include "gpscalc_refrac.intfb.h"
#include "gpscalc_nr.intfb.h"
#include "gpscalc_refracad.intfb.h"
#include "gpscalc_nrad.intfb.h"
#include "gpscalc_alphaad.intfb.h"


! initialise local adjoint variables

IF (LHOOK) CALL DR_HOOK('GPSRO_AD',0,ZHOOK_HANDLE)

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

  I_K = KFLEVG
   
  DO J = 1,KFLEVG
   
    Z_PRES(I_K) = PRESF5(I,J)
    Z_TEMP(I_K) = P_TF5(I,J) 
    Z_Q(I_K)    = P_QF5(I,J)
    ZG(I_K)   = P_GEOPF5(I,J)/RG    ! in  m   
      
    I_K = I_K-1
      
  ENDDO        
               

! calculate the compressibility factors 
 
  CALL GPSCALC_COMPRESS(KFLEVG, &
   & Z_PRES, &
   & Z_TEMP, &
   & Z_Q,     &
   & ZCOMP_MIX, &
   & ZCOMP_DRY_INV, &
   & ZCOMP_WET_INV)            
 
! calculate the refractivity on model levels

  CALL GPSCALC_REFRAC(KFLEVG, &
   & Z_PRES, &
   & Z_TEMP, &
   & Z_Q, & 
   & ZCOMP_DRY_INV, &
   & ZCOMP_WET_INV, &     
   & Z_REFRAC)  ! output   

! calculate the nr product and geometric heights
   
  CALL GPSCALC_NR(KFLEVG, &
   & Z_ROC,     &
   & Z_LAT,     &
   & ZG,      &
   & Z_REFRAC,  &
   & ZCOMP_MIX, &   
   & Z_NR)  


! now do the adjoint bit

  J=1
  I_L=1
  DO I_K = ROBODY%MLNKH2B(I),ROBODY%MLNKH2B(I+1) - 1
    IF (K_IVNMRQ(I,I_L) == VARNO%BEND_ANGLE) THEN
      Z_ALPHA_HAT(J) = Z_ALPHA_HAT(J) + P_ZXPP_HAT(I,I_L)
      P_ZXPP_HAT(I,I_L) = 0.0_JPRB
      J=J+1
    ENDIF
    I_L = I_L + 1
    IF (J > K_IMXCOUNT) EXIT
  ENDDO
   
  CALL GPSCALC_ALPHAAD(K_IMXCOUNT, &
   & KFLEVG,   &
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

  CALL GPSCALC_NRAD(KFLEVG, &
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

  CALL GPSCALC_REFRACAD(KFLEVG, &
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
 
  CALL GPSCALC_COMPRESSAD(KFLEVG, &
   & Z_PRES, &
   & Z_PRES_HAT, &
   & Z_TEMP, &
   & Z_TEMP_HAT, &
   & Z_Q,     &
   & Z_Q_HAT, &
   & ZCOMP_MIX_HAT, &
   & ZCOMP_DRY_INV_HAT, &
   & ZCOMP_WET_INV_HAT)   

  I_K = KFLEVG
   
  DO J = 1,KFLEVG
   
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

IF (LHOOK) CALL DR_HOOK('GPSRO_AD',1,ZHOOK_HANDLE)


END SUBROUTINE GPSRO_AD
