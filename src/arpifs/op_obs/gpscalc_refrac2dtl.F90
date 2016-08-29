SUBROUTINE GPSCALC_REFRAC2DTL(KLEV,        &
 & KHORIZ, &
 & PRES,       &
 & PRES_PRIME, &
 & P_TEMP,       &
 & P_TEMP_PRIME,  &
 & P_Q,          &
 & P_Q_PRIME,    &
 & PZ_DRY,    &
 & PZ_DRY_PRIME,    &
 & PZ_WET,   &  
 & PZ_WET_PRIME,   &   
 & P_REFRAC,     &
 & P_REFRAC_PRIME)  

!**** *gpscalc_refracTL* - part of the GPSRO observation operator.

!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.  

!     PURPOSE
!     -------
!     It calculates the refractivity values on the model levels :

!**   INTERFACE
!     ---------

!     CALL gpscalc_refrac2dTL
!     (KLEV,pres,pres_prime,P_TEMP,P_TEMP_PRIME,P_Q,P_Q_PRIME,P_REFRAC,P_REFRAC_PRIME)  
!     WHERE KLEV         = number of full model levels
!           pres           = pressure on the full model levels
!           pres_prime     = perturbed pressure on the full model levels
!           P_TEMP         = temperature on the full model levels
!           P_TEMP_PRIME   = perturbed temperature on the full model levels
!           P_Q            = specific humidity on full model levels
!           P_Q_PRIME      = perturbed  specific humidity on full model levels
!           P_REFRAC       = refractivity on full model levels 
!           P_REFRAC_PRIME = perturbed refractivity on full model levels 


!     gpscalc_refracTL is called from gpsro_tl

!**   METHOD
!     ------
!     1) calculate the dry and wey refractivity terms and add them. 

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Sean Healy      2004/10/26 : Original
!     -------------------------------------------------------------------------
               
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMANCS, ONLY : RMDI

USE YOMCST, ONLY : RMV, &
 & RMD   

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHORIZ
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES_PRIME(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_TEMP(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_TEMP_PRIME(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_Q(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_Q_PRIME(KLEV,KHORIZ)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ_DRY(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ_DRY_PRIME(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ_WET(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ_WET_PRIME(KLEV,KHORIZ) 
 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_REFRAC(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_REFRAC_PRIME(KLEV,KHORIZ) 

! local variables

REAL(KIND=JPRB), PARAMETER :: Z_AVAL = 0.77643_JPRB
REAL(KIND=JPRB), PARAMETER :: Z_BVAL = 3.75463E3_JPRB
REAL(KIND=JPRB), PARAMETER :: Z_CVAL = 0.712952_JPRB

INTEGER(KIND=JPIM) :: I,J                        ! counter
REAL(KIND=JPRB)    :: Z_NDRY,Z_NWET              ! wet and dry refractivity
REAL(KIND=JPRB)    :: Z_NDRY_PRIME,Z_NWET_PRIME  ! " perturbed
REAL(KIND=JPRB)    :: Z_PW                       ! water vapour pressure  
REAL(KIND=JPRB)    :: Z_PW_PRIME                 ! water vapour pressure  
REAL(KIND=JPRB)    :: Z_PD 
REAL(KIND=JPRB)    :: Z_PD_PRIME 

REAL(KIND=JPRB)    :: Z_EPS                      ! ratio of vapour/dry molecular weights
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! set the ratio of molecular weights (vapour/dry)

IF (LHOOK) CALL DR_HOOK('GPSCALC_REFRAC2DTL',0,ZHOOK_HANDLE)
Z_EPS = RMV/RMD

! initialise the refractivity to missing

P_REFRAC(:,:)  = RMDI
P_REFRAC_PRIME(:,:) = 0.0_JPRB

Z_NDRY = 0.0_JPRB
Z_NWET = 0.0_JPRB

! calculate the refrac values

DO J = 1, KHORIZ

   DO I = 1, KLEV

      Z_PW = PRES(I,J)*P_Q(I,J)/(Z_EPS+(1.0_JPRB-Z_EPS)*P_Q(I,J))
      
      Z_PW_PRIME = Z_PW/PRES(I,J)*PRES_PRIME(I,J) + &
  &       Z_EPS*PRES(I,J)/(Z_EPS+(1.0_JPRB-Z_EPS)*P_Q(I,J))**2*P_Q_PRIME(I,J)        
      

      Z_PD = PRES(I,J) - Z_PW

      Z_PD_PRIME = PRES_PRIME(I,J) - Z_PW_PRIME
  
      Z_NDRY = Z_AVAL*Z_PD/P_TEMP(I,J)
  
      Z_NDRY_PRIME = Z_NDRY/Z_PD*Z_PD_PRIME - &
   &  Z_NDRY/P_TEMP(I,J)*P_TEMP_PRIME(I,J)  
  
   
      Z_NWET = Z_PW/P_TEMP(I,J)*(Z_BVAL/P_TEMP(I,J)+ Z_CVAL)  
      
      Z_NWET_PRIME = (Z_BVAL/P_TEMP(I,J)+Z_CVAL)/P_TEMP(I,J)*Z_PW_PRIME - &
  &   Z_PW*(2.0_JPRB*Z_BVAL/P_TEMP(I,J)+Z_CVAL)/P_TEMP(I,J)**2*P_TEMP_PRIME(I,J)
      
         
      P_REFRAC(I,J) = Z_NDRY*PZ_DRY(I,J) + Z_NWET*PZ_WET(I,J)

      P_REFRAC_PRIME(I,J) = Z_NDRY_PRIME*PZ_DRY(I,J) + Z_NWET_PRIME*PZ_WET(I,J) + &
 &                    Z_NDRY*PZ_DRY_PRIME(I,J) + Z_NWET*PZ_WET_PRIME(I,J)   
 
   
   ENDDO
   
ENDDO

IF (LHOOK) CALL DR_HOOK('GPSCALC_REFRAC2DTL',1,ZHOOK_HANDLE)

END SUBROUTINE GPSCALC_REFRAC2DTL
