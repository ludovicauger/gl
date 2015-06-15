SUBROUTINE GPSCALC_NRAD(K_NLEV,P_ROC,P_LAT,P_ZG,P_ZG_HAT,P_REFRAC,P_REFRAC_HAT,&
                       &PZ_COMP,PZ_COMP_HAT,P_NR_HAT)  
           

!**** *gpscalc_nrAD* - part of the GPSRO observation operator.

!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.  

!     PURPOSE
!     -------
!     It calculates the refractive index * radius on the model levels :

!**   INTERFACE
!     ---------

!     CALL gpscalc_nrAD(K_NLEV,P_ROC,P_LAT,P_ZG,P_ZG_PRIME,P_REFRAC,P_REFRAC_PRIME, &
!                     & P_NR_PRIME)  

!     WHERE K_NLEV         =  number of full model levels
!           P_ROC          =  radius of curvature
!           P_LAT          =  pressure on the full model levels
!           P_ZG           =  geopotential height on the full model levels
!           P_ZG_HAT       =  Adjoint geopotential height on the full model levels
!           P_REFRAC       =  refractivity on full model levels
!           P_REFRAC_HAT   =  Adjoint refractivity on full model levels
!           P_NR_HAT       =  Adjoint refractive index - radius product 



!     gpscalc_nrad is called from gpsro_ad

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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_ZG_HAT(K_NLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_REFRAC(K_NLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_REFRAC_HAT(K_NLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ_COMP(K_NLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PZ_COMP_HAT(K_NLEV)  
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_NR_HAT(K_NLEV) 
! local variables

INTEGER(KIND=JPIM) :: I
REAL(KIND=JPRB) :: ZED(K_NLEV)          ! geometric height
REAL(KIND=JPRB) :: ZG(K_NLEV)           ! geopotential including compress
REAL(KIND=JPRB) :: ZG_HAT(K_NLEV)       ! geopotential including compress
REAL(KIND=JPRB) :: Z_RAD(K_NLEV)        ! radius 
REAL(KIND=JPRB) :: ZED_HAT(K_NLEV)      ! Adjoint geometric height  
REAL(KIND=JPRB) :: Z_RAD_HAT(K_NLEV)    ! Adjoint radius
REAL(KIND=JPRB) :: Z_GRAT               ! Ratio of g(lat)/g0
REAL(KIND=JPRB) :: Z_RADIUS             ! effective radius used by List
REAL(KIND=JPRB) :: FCSERADI             ! function for calculating the effective radius
REAL(KIND=JPRB) :: FCSGLAT              ! function for g value at latitude
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! initialse adjoint variables

IF (LHOOK) CALL DR_HOOK('GPSCALC_NRAD',0,ZHOOK_HANDLE)
Z_RAD_HAT(:) = 0.0_JPRB
ZED_HAT(:) = 0.0_JPRB
ZG_HAT(:) = 0.0_JPRB

! calculate the radius and g values used in the geopotential/geometric height
! conversion.

Z_GRAT   = FCSGLAT(P_LAT)/RG
Z_RADIUS = FCSERADI(P_LAT)

! calculate the geometric heights

Z_RAD(:) = RMDI
ZG(:) = RMDI

DO I=1,K_NLEV

  IF (P_ZG(I) > 0.0_JPRB .AND. P_REFRAC(I) > 0.0_JPRB ) THEN

! include the compressibility
    
    IF (I == 1) THEN
    
       ZG(I) = PZ_COMP(I)*P_ZG(I)
       
    ELSE 
    
       IF (ZG(I-1) == RMDI) THEN 
       
          ZG(I) = PZ_COMP(I)*P_ZG(I)
 
       ELSE   
    
          ZG(I) = ZG(I-1) + PZ_COMP(I)*(P_ZG(I)-P_ZG(I-1))   

       ENDIF

    ENDIF 

    ZED(I)=ZG(I)/(Z_GRAT - ZG(I)/Z_RADIUS)

! calculate radius value

    Z_RAD(I) = P_ROC + ZED(I) 

! calculate the radius times refractive index product.

  ENDIF

ENDDO

! now adjoint bit


DO I=K_NLEV,1,-1

  IF (P_ZG(I) > 0.0_JPRB .AND. P_REFRAC(I) > 0.0_JPRB ) THEN

! Adjoint code.

    Z_RAD_HAT(I) =  &
     & Z_RAD_HAT(I) + (1.0_JPRB+1.0E-6_JPRB*P_REFRAC(I))*P_NR_HAT(I)   
      
    P_REFRAC_HAT(I) = &
     & P_REFRAC_HAT(I) + 1.0E-6_JPRB*Z_RAD(I)*P_NR_HAT(I)  
      
    P_NR_HAT(I) = 0.0_JPRB
      
    ZED_HAT(I) = ZED_HAT(I)+Z_RAD_HAT(I)
    Z_RAD_HAT(I) = 0.0_JPRB
      
    ZG_HAT(I) = &
    & ZG_HAT(I) + Z_GRAT/(Z_GRAT-ZG(I)/Z_RADIUS)**2*ZED_HAT(I)  
    ZED_HAT(I) = 0.0_JPRB
    
    
    IF (I == 1) THEN
           
       P_ZG_HAT(I) = P_ZG_HAT(I) + PZ_COMP(I)*ZG_HAT(I)
       PZ_COMP_HAT(I) = PZ_COMP_HAT(I) + P_ZG(I)*ZG_HAT(I)
       ZG_HAT(I) = 0.0_JPRB
              
    ELSE 
    
       IF (ZG(I-1) == RMDI) THEN 
      
          P_ZG_HAT(I) = P_ZG_HAT(I) + PZ_COMP(I)*ZG_HAT(I)
          PZ_COMP_HAT(I) = PZ_COMP_HAT(I) + P_ZG(I)*ZG_HAT(I)
          ZG_HAT(I) = 0.0_JPRB
       
       ELSE
           
          ZG_HAT(I-1)    = ZG_HAT(I-1) + ZG_HAT(I)
          P_ZG_HAT(I)    = P_ZG_HAT(I) + PZ_COMP(I)*ZG_HAT(I)
          P_ZG_HAT(I-1)  = P_ZG_HAT(I-1) - PZ_COMP(I)*ZG_HAT(I)
          PZ_COMP_HAT(I) = PZ_COMP_HAT(I) + (P_ZG(I)-P_ZG(I-1))*ZG_HAT(I)
          ZG_HAT(I) = 0.0_JPRB

       ENDIF

    ENDIF 
    
    
      
  ENDIF

ENDDO

Z_RAD_HAT(:) = 0.0_JPRB
ZG_HAT(:) = 0.0_JPRB
P_NR_HAT(:) = 0.0_JPRB

IF (LHOOK) CALL DR_HOOK('GPSCALC_NRAD',1,ZHOOK_HANDLE)

END SUBROUTINE GPSCALC_NRAD
