 SUBROUTINE GPSRO_2DOP(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, &
                     & KDLEN,KDBDY,KHORIZ,K_IMXCOUNT,KLEN,K_IVNMRQ,PRESF5,&
                  & P_TF5,P_QF5,P_GEOPF5,P_ZXPP)  

!**** *gpsro_op* - Operator routine for gps radio occultation observations.

!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.  

!     PURPOSE
!     -------
!     It simulates GPSRO bending angles with a 1D operator :

!**   INTERFACE
!     ---------

!    CALL gpsro_op(kdlen,kdbdy,K_IMXCOUNT,klen,K_IVNMRQ,presf5,P_TF5,P_QF5,P_GEOPF5,P_ZXPP)  
!     WHERE KDLEN      = First dimension: Max number of observations, this set (INPUT)
!           KDBDY      = Second dimension: Max number of bodies, this set (INPUT)
!           K_IMXCOUNT = Maximum number of bending angles per body (INPUT)
!           klen       = Number of bodies (number of bending angle profiles) (INPUT)
!           K_IVNMRQ   = Identifier of variable type (INPUT)
!           presf5     = Pressure on full levels (INPUT)
!           P_TF5      = Temperature on full levels (INPUT)
!           P_QF5      = Specific humidity on full levels (INPUT)
!           P_GEOPF5   = Geopotential on full levels (INPUT)
!           P_ZXPP     = Bending angle values (OUTPUT)  

!     gpsro_op is called from HOP

!**   METHOD
!     ------
!     1) Extract the impact parameter values from ROBODY%DATA
!     2) Copy the temperature, humidity and pressure data into temporary arrays
!     3) Calculate the refractivity on the model (full) levels
!     4) Calculate the "nr" product on full levels
!     5) Evaluate the bending angles    

!**   EXTERNALS
!     ---------
!        gpscalc_refrac2d - Calculate the refractivity on model (full) levels
!        gpscalc_nr2d     - Calculate the refractive index - radius product on full levels
!        gpscalc_alpha2d  - Calculate the bending angles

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
USE YOMLIMB, ONLY : DTHETA,ZED_2D_TRAJ,ISPLIT_TRAJ,INUM_TRAJ,ROC_MAX, ROC_MIN, RUNDUL_MAX


IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(AVIEW), INTENT(INOUT)       :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY
INTEGER(KIND=JPIM),INTENT(IN)    :: KHORIZ 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_IMXCOUNT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN
 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_IVNMRQ(KDLEN,KDBDY) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESF5(KDLEN,YDDIMV%NFLEVG,KHORIZ)   ! pressure on **full levels**
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_TF5(KDLEN,0:YDDIMV%NFLEVG,KHORIZ)  ! Z_TEMP. values     "
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_QF5(KDLEN,0:YDDIMV%NFLEVG,KHORIZ)  ! spec.humid values "
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_GEOPF5(KDLEN,YDDIMV%NFLEVG,KHORIZ) ! geopotential heights "
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_ZXPP(KDLEN,K_IMXCOUNT)      ! bending angles          

! local variables           


INTEGER(KIND=JPIM) :: I,J,I_K,I_L,ISPLIT,ICEN 
INTEGER(KIND=JPIM) :: I_LEVM(K_IMXCOUNT) ! model level number
REAL(KIND=JPRB) :: Z_LAT                     ! latitude 
REAL(KIND=JPRB) :: Z_ROC                     ! radius of curvature
REAL(KIND=JPRB) :: Z_PRES(YDDIMV%NFLEVG,KHORIZ)     ! pressure values
REAL(KIND=JPRB) :: Z_TEMP(YDDIMV%NFLEVG,KHORIZ)     ! temperature values
REAL(KIND=JPRB) :: Z_Q(YDDIMV%NFLEVG,KHORIZ)        ! specific humidity values
REAL(KIND=JPRB) :: ZG(YDDIMV%NFLEVG,KHORIZ)         ! geopotential heights
REAL(KIND=JPRB) :: Z_REFRAC(YDDIMV%NFLEVG,KHORIZ)   ! refractivity values
REAL(KIND=JPRB) :: Z_REFRAC_INT(YDDIMV%NFLEVG,KHORIZ) ! refrac vals interpolated to fixed heights. 
REAL(KIND=JPRB) :: Z_RAD(YDDIMV%NFLEVG,KHORIZ)      ! radius value
REAL(KIND=JPRB) :: Z_NR(YDDIMV%NFLEVG,KHORIZ)       ! radius - refractive index product  
REAL(KIND=JPRB) :: Z_A(K_IMXCOUNT)           ! impact parameter values
REAL(KIND=JPRB) :: Z_ALPHA(K_IMXCOUNT)       ! bending angles
REAL(KIND=JPRB) :: Z_APATH(K_IMXCOUNT,2)     ! impact parameter calculated at ray endpoints
REAL(KIND=JPRB) :: Z_2D

! new compressibility factors

REAL(KIND=JPRB) :: ZCOMP_MIX(YDDIMV%NFLEVG,KHORIZ)            ! compressibility of moist air 
REAL(KIND=JPRB) :: ZCOMP_DRY_INV(YDDIMV%NFLEVG,KHORIZ)        ! inverse of comp. of dry air
REAL(KIND=JPRB) :: ZCOMP_WET_INV(YDDIMV%NFLEVG,KHORIZ)        ! inverse of comp. of water vap.
REAL(KIND=JPRB) :: ZDTHETA_USE

! for EnKF

REAL(KIND=JPRB) :: Z_PWT(K_IMXCOUNT)  ! For estimating the pressure at the ob.
REAL(KIND=JPRB) :: Z_PRES_AT_OB

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gpscalc_compress2d.intfb.h"
#include "gpscalc_nr2d.intfb.h"
#include "gpscalc_refrac2d.intfb.h"
#include "gpscalc_alpharkm2.intfb.h"



IF (LHOOK) CALL DR_HOOK('GPSRO_2DOP',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)

! initialise zxpp

P_ZXPP(:,:) = RMDI

! set the splitting and the 2d calculation height limit

ISPLIT = ISPLIT_TRAJ
Z_2D = ZED_2D_TRAJ

! central profile

ICEN = KHORIZ/2 +1

! fudge - nasty

ZDTHETA_USE = (REAL(INUM_TRAJ-1)/REAL(KHORIZ-1))*DTHETA

! loop through each ob

DO I = 1, KLEN

! lat and radius of curvature at each location

  Z_LAT = ROBHDR%DATA(I,ROBHDR%LAT_AT_HDR)*RDEGREES
  Z_ROC = SATHDR%DATA(I,SATHDR%RADCURV_AT_GNSSRO)+ SATHDR%DATA(I,SATHDR%UNDULATION_AT_GNSSRO)

!  
! Simple SCREENING check for physically reasonable RoC and undulation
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

! copy the impact parameter value
      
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
   
    Z_PRES(I_K,:) = PRESF5(I,J,:)
    Z_TEMP(I_K,:) = P_TF5(I,J,:) 
    Z_Q(I_K,:)    = P_QF5(I,J,:)
    ZG(I_K,:)     = P_GEOPF5(I,J,:)/RG       ! geopotential height in m 
    
    I_K = I_K-1
      
  ENDDO
          
! calculate the compressibility factors 
 
  CALL GPSCALC_COMPRESS2D(NFLEVG, &
   & KHORIZ, &
   & Z_PRES, &
   & Z_TEMP, &
   & Z_Q,     &
   & ZCOMP_MIX, &
   & ZCOMP_DRY_INV, &
   & ZCOMP_WET_INV)   
 
! calculate the refractivity on model levels

  CALL GPSCALC_REFRAC2D(NFLEVG, &
   & KHORIZ,  &
   & Z_PRES,  &
   & Z_TEMP,  &
   & Z_Q,     &
   & ZCOMP_DRY_INV, &
   & ZCOMP_WET_INV, &        
   & Z_REFRAC)  ! output   


! calculate the nr product
 
  CALL GPSCALC_NR2D(NFLEVG, &
   & KHORIZ,    &
   & Z_ROC,     &
   & Z_LAT,     &
   & ZG,        &
   & Z_REFRAC,  &
   & Z_RAD,     &   ! will be the same as the central value 
   & ZCOMP_MIX, &   
   & Z_NR,      &
   & Z_REFRAC_INT)  ! interpolated to fixed radius values
   
! calculate the bending angles
 
  CALL GPSCALC_ALPHARKM2(K_IMXCOUNT, &
   & NFLEVG,       &
   & KHORIZ,       &
   & ISPLIT,       &
   & ZDTHETA_USE,  &
   & Z_A,          &
   & Z_REFRAC_INT, &
   & Z_RAD,        &
   & Z_NR,         &
   & Z_ROC,        &
   & Z_2D,         &
   & Z_APATH,      &
   & Z_ALPHA,      &
   & I_LEVM,       &  ! for EnKF
   & Z_PWT)           ! for EnKF
   

! Now store the bending angles

  P_ZXPP(I,1:K_IMXCOUNT) = Z_ALPHA(1:K_IMXCOUNT)

!
! Approximate pressure at tangent point for EnKF
!

  J=1
  I_L=1
       
  DO I_K = ROBODY%MLNKH2B(I),ROBODY%MLNKH2B(I+1) - 1
     
    IF (K_IVNMRQ(I,I_L) == VARNO%BEND_ANGLE) THEN

       IF (Z_ALPHA(J) == RMDI .OR. Z_PWT(J) == RMDI) THEN
       
           ROBODY%DATA(I_K,ROBODY%JACOBIAN_PEAK_AT_BODY) = RMDI
       ELSE   

! interpolate pressure between model levels to ob.
           Z_PRES_AT_OB = & 
          &Z_PWT(J)*LOG(Z_PRES(I_LEVM(J),ICEN)) + (1.0_JPRB- Z_PWT(J))*LOG(Z_PRES(I_LEVM(J)+1,ICEN))    

           Z_PRES_AT_OB = EXP(Z_PRES_AT_OB)
! store value in body
           ROBODY%DATA(I_K,ROBODY%JACOBIAN_PEAK_AT_BODY) = Z_PRES_AT_OB

       ENDIF  

      J=J+1

    ENDIF 
      
    I_L = I_L + 1
      
    IF (J > K_IMXCOUNT) EXIT
            
  ENDDO


   
ENDDO

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPSRO_2DOP',1,ZHOOK_HANDLE)


END SUBROUTINE GPSRO_2DOP
