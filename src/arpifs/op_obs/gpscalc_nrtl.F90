SUBROUTINE GPSCALC_NRTL(K_NLEV,P_ROC,P_LAT,P_ZG,P_ZG_PRIME,P_REFRAC,P_REFRAC_PRIME, &
                      & PZ_COMP,PZ_COMP_PRIME,P_NR,P_NR_PRIME)  

!**** *gpscalc_nrTL* - part of the GPSRO observation operator.

!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.  

!     PURPOSE
!     -------
!     It calculates the refractive index * radius on the model levels :

!**   INTERFACE
!     ---------

!     CALL gpscalc_nrTL(K_NLEV,P_ROC,P_LAT,P_ZG,P_ZG_PRIME,P_REFRAC,P_REFRAC_PRIME, &
!                      & P_NR,& P_NR_PRIME)  

!     WHERE K_NLEV         =  number of full model levels
!           P_ROC          =  radius of curvature
!           P_LAT          =  pressure on the full model levels
!           P_ZG           =  geopotential height on the full model levels
!           P_ZG_PRIME     =  Perturbed geopotential height on the full model levels
!           P_REFRAC       =  refractivity on full model levels
!           P_REFRAC_PRIME =  Perturbed refractivity on full model levels
!           P_NR           =  refractive index - radius product 
!           P_NR_PRIME     =  Perturbed refractive index - radius product 



!     gpscalc_nrtl is called from gpsro_tl

!**   METHOD
!     ------
!     1) calculate the geometric and radius of full model levels
!     2) calculate the refractive index - radius product  

!**   EXTERNALS
!     ---------
!     1) fcseradi calculates the radius used to convert geopotential to geometric height
!     2) variation of gravity with latitude

!**   MODIFICATIONS
!     -------------
!     Sean Healy      2004/10/26 : Original
!     -------------------------------------------------------------------------
           

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMANCS  , ONLY : RMDI 

USE YOMCST   , ONLY : RG           

IMPLICIT NONE

! subroutine args. 

INTEGER(KIND=JPIM),INTENT(IN)    :: K_NLEV! no. of p levels in state vec. 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ROC 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_LAT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZG(K_NLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZG_PRIME(K_NLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_REFRAC(K_NLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_REFRAC_PRIME(K_NLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ_COMP(K_NLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ_COMP_PRIME(K_NLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_NR(K_NLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_NR_PRIME(K_NLEV) 
! local variables

INTEGER(KIND=JPIM) :: I
REAL(KIND=JPRB) :: ZED(K_NLEV)            ! geometric height
REAL(KIND=JPRB) :: ZG(K_NLEV)             ! geopotential including compress
REAL(KIND=JPRB) :: ZG_PRIME(K_NLEV)       ! geopotential including compress
REAL(KIND=JPRB) :: Z_RAD(K_NLEV)          ! radius
REAL(KIND=JPRB) :: ZED_PRIME(K_NLEV)      ! perturbed geometric height 
REAL(KIND=JPRB) :: Z_RAD_PRIME(K_NLEV)    ! perturbed radius
REAL(KIND=JPRB) :: Z_GRAT                 ! ratio of glat/g0
REAL(KIND=JPRB) :: Z_RADIUS               ! effective radius used by List
REAL(KIND=JPRB) :: FCSERADI               ! function to calculate effective radius 
REAL(KIND=JPRB) :: FCSGLAT                ! g varying with latitude
REAL(KIND=JPRB) :: ZHOOK_HANDLE 

! calculate the radius and g values used in the geopotential/geometric height
! conversion.

IF (LHOOK) CALL DR_HOOK('GPSCALC_NRTL',0,ZHOOK_HANDLE)
Z_GRAT   = FCSGLAT(P_LAT)/RG
Z_RADIUS = FCSERADI(P_LAT)

! calculate the geometric heights

Z_RAD(:) = RMDI
P_NR(:)  = RMDI 
ZG(:) = RMDI

Z_RAD_PRIME(:) = 0.0_JPRB
P_NR_PRIME(:) = 0.0_JPRB
ZG_PRIME(:) = 0.0_JPRB

DO I=1,K_NLEV

  IF (P_ZG(I) > 0.0_JPRB .AND. P_REFRAC(I) > 0.0_JPRB ) THEN

! include the compressibility
    
    IF (I == 1) THEN
    
       ZG(I) = PZ_COMP(I)*P_ZG(I)
       
       ZG_PRIME(I) = PZ_COMP(I)*P_ZG_PRIME(I) + &
                   & P_ZG(I)*PZ_COMP_PRIME(I)        
              
    ELSE 
    
       IF (ZG(I-1) == RMDI) THEN 
       
          ZG(I) = PZ_COMP(I)*P_ZG(I)

          ZG_PRIME(I) = PZ_COMP(I)*P_ZG_PRIME(I) + &
                   & P_ZG(I)*PZ_COMP_PRIME(I)        
       ELSE   
     
          ZG(I) = ZG(I-1) + PZ_COMP(I)*(P_ZG(I)-P_ZG(I-1))   

          ZG_PRIME(I) = ZG_PRIME(I-1) + &
                   & PZ_COMP(I)*(P_ZG_PRIME(I)-P_ZG_PRIME(I-1)) + &
                   & (P_ZG(I)-P_ZG(I-1))*PZ_COMP_PRIME(I)            

       ENDIF 

    ENDIF 

    ZED(I)=ZG(I)/(Z_GRAT - ZG(I)/Z_RADIUS)
      
    ZED_PRIME(I) = Z_GRAT/(Z_GRAT-ZG(I)/Z_RADIUS)**2 * ZG_PRIME(I)    

! calculate radius value

    Z_RAD(I) = P_ROC + ZED(I) 

    Z_RAD_PRIME(I) = ZED_PRIME(I) 

! calculate the radius times refractive index product.

    P_NR(I) = Z_RAD(I) * (1.0_JPRB+1.0E-6_JPRB*P_REFRAC(I))

    P_NR_PRIME(I) = Z_RAD_PRIME(I) * (1.0_JPRB+1.0E-6_JPRB*P_REFRAC(I)) &
     & + 1.0E-6_JPRB* Z_RAD(I)* P_REFRAC_PRIME(I)     
          
  ENDIF

ENDDO

IF (LHOOK) CALL DR_HOOK('GPSCALC_NRTL',1,ZHOOK_HANDLE)

END SUBROUTINE GPSCALC_NRTL
