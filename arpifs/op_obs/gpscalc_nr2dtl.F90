SUBROUTINE GPSCALC_NR2DTL(KLEV,KHORIZ,&
&P_ROC,P_LAT,P_ZG,P_ZG_PRIME,P_REFRAC,P_REFRAC_PRIME, &
&P_RAD,P_RAD_PRIME,PZ_COMP,PZ_COMP_PRIME,P_NR,P_NR_PRIME, &
&P_REFRAC_INT,P_REFRAC_INT_PRIME)  
 
!**** *gpscalc_nr* - part of the GPSRO observation operator.

!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.  

!     PURPOSE
!     -------
!     It calculates the refractive index * radius on the model levels :

!**   INTERFACE
!     ---------

!     CALL gpscalc_nr(KLEV,KVERT,KHORIZ,P_ROC,P_LAT,P_ZG,P_REFRAC,P_NR)  

!     WHERE KLEV   =  number of full model levels
!           KHORIZ   =  no. of horizontal locations 
!           P_ROC    =  radius of curvature
!           P_LAT    =  pressure on the full model levels
!           P_ZG     =  geopotential height on the full model levels
!           P_REFRAC =  refractivity on full model levels
!           P_NR     =  refractive index - radius product 

!     gpscalc_nr is called from gpsro_op and gpsro_ad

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

INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV   ! no. of p levels in state vec. 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHORIZ
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ROC 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_LAT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZG(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZG_PRIME(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_REFRAC(KLEV,KHORIZ)
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_REFRAC_PRIME(KLEV,KHORIZ)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_RAD(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_RAD_PRIME(KLEV,KHORIZ)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ_COMP(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ_COMP_PRIME(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_NR(KLEV,KHORIZ)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_NR_PRIME(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_REFRAC_INT(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_REFRAC_INT_PRIME(KLEV,KHORIZ) 

! local variables

INTEGER(KIND=JPIM) :: I,J,IKCEN,JJ,JK
REAL(KIND=JPRB) :: ZED(KLEV)          ! geometric height
REAL(KIND=JPRB) :: ZED_PRIME(KLEV)    ! geometric height
REAL(KIND=JPRB) :: ZG(KLEV)         ! geopotential including compress
REAL(KIND=JPRB) :: ZG_PRIME(KLEV)   ! geopotential including compress
REAL(KIND=JPRB) :: Z_GRAT             ! ratio of g(lat)/g0
REAL(KIND=JPRB) :: Z_RADIUS           ! effective radius used by List
REAL(KIND=JPRB) :: FCSERADI           ! function to calculate effective radius
REAL(KIND=JPRB) :: FCSGLAT            ! g varying with latitude

REAL(KIND=JPRB) :: Z_KVAL,Z_KVAL_PRIME
REAL(KIND=JPRB) :: Z_RAD_BOT,Z_RAD(KLEV,KHORIZ)
REAL(KIND=JPRB) :: Z_RAD_PRIME(KLEV,KHORIZ)

REAL(KIND=JPRB) :: ZHOOK_HANDLE   

IF (LHOOK) CALL DR_HOOK('GPSCALC_NR2DTL',0,ZHOOK_HANDLE)

! position of central profile

IKCEN = KHORIZ/2+1

! calculate the radius and g values used in the geopotential/geometric height
! conversion.

Z_GRAT   = FCSGLAT(P_LAT)/RG     ! RG is gravity value 9.80...   
Z_RADIUS = FCSERADI(P_LAT)

! calculate the geometric heights

P_RAD(:,:) = RMDI
P_RAD_PRIME(:,:) = 0.0_JPRB
P_NR(:,:)  = RMDI
P_NR_PRIME(:,:)  = 0.0_JPRB 
ZED(:) = 0.0_JPRB
ZED_PRIME(:) = 0.0_JPRB

Z_RAD(:,:) = RMDI
Z_RAD_PRIME(:,:) = 0.0_JPRB

P_REFRAC_INT(:,:) = RMDI
P_REFRAC_INT_PRIME(:,:) = 0.0_JPRB
   
! calculate the geometric height of the model levels and interpolate


DO J = 1,KHORIZ 
  
  DO I=1,KLEV

    IF ( P_REFRAC(I,J) > 0.0_JPRB ) THEN
    
    
     IF (I == 1) THEN
    
       ZG(I) = PZ_COMP(I,J)*P_ZG(I,J)
       
       ZG_PRIME(I) = PZ_COMP(I,J)*P_ZG_PRIME(I,J) + &
                   & P_ZG(I,J)*PZ_COMP_PRIME(I,J)        
              
    ELSE 
    
       IF (ZG(I-1) == RMDI) THEN 
       
          ZG(I) = PZ_COMP(I,J)*P_ZG(I,J)

          ZG_PRIME(I) = PZ_COMP(I,J)*P_ZG_PRIME(I,J) + &
                   & P_ZG(I,J)*PZ_COMP_PRIME(I,J)        
       ELSE   
     
          ZG(I) = ZG(I-1) + PZ_COMP(I,J)*(P_ZG(I,J)-P_ZG(I-1,J))   

          ZG_PRIME(I) = ZG_PRIME(I-1) + &
                   & PZ_COMP(I,J)*(P_ZG_PRIME(I,J)-P_ZG_PRIME(I-1,J)) + &
                   & (P_ZG(I,J)-P_ZG(I-1,J))*PZ_COMP_PRIME(I,J)            

       ENDIF 

    ENDIF 

    ZED(I)=ZG(I)/(Z_GRAT - ZG(I)/Z_RADIUS)
      
    ZED_PRIME(I) = Z_GRAT/(Z_GRAT-ZG(I)/Z_RADIUS)**2 * ZG_PRIME(I)    

! calculate radius value

    Z_RAD(I,J) = P_ROC + ZED(I) 

    Z_RAD_PRIME(I,J) = ZED_PRIME(I) 

! calculate the radius times refractive index product.


    IF (J == IKCEN) THEN

       P_RAD(I,J) = Z_RAD(I,J)
       
       P_RAD_PRIME(I,J) = Z_RAD_PRIME(I,J)
       
       P_REFRAC_INT(I,J) = P_REFRAC(I,J)
       
       P_REFRAC_INT_PRIME(I,J) = P_REFRAC_PRIME(I,J)
       
       
       P_NR(I,J) = P_RAD(I,J) * (1.0_JPRB+1.0E-6_JPRB*P_REFRAC(I,J))

       P_NR_PRIME(I,J) = P_RAD_PRIME(I,J)*(1.0_JPRB+1.0E-6_JPRB*P_REFRAC(I,J))+&
      &P_RAD(I,J)*1.0E-6_JPRB*P_REFRAC_PRIME(I,J)
                
    ENDIF 
          
  ENDIF
   
  ENDDO

ENDDO


! now interpolate refractivity to the heights of the central values

DO J = 1,KHORIZ 
  
  Z_RAD_BOT = Z_RAD(1,J) - 10.0_JPRB ! allow extrapolation 10 m below surface
 
  IF (J == IKCEN) CYCLE
   
  DO I=1,KLEV
    
     JJ = 1
       
     DO JK = 1, KLEV-2

! identify the correct layers
     
        IF (P_RAD(I,IKCEN) < Z_RAD(JJ+1,J)) EXIT
          
        JJ = JJ + 1  

     ENDDO   

! calculate the exponential decay factor
            
     Z_KVAL = LOG(P_REFRAC(JJ,J)/P_REFRAC(JJ+1,J))/ &
&    MAX(1.0_JPRB,(Z_RAD(JJ+1,J)-Z_RAD(JJ,J)))
     
     
     IF (Z_RAD(JJ+1,J)-Z_RAD(JJ,J) > 1.0_JPRB) THEN
     
        Z_KVAL_PRIME = ((Z_KVAL * (Z_RAD_PRIME(JJ,J)-Z_RAD_PRIME(JJ+1,J))) + &
        &  (P_REFRAC_PRIME(JJ,J)/P_REFRAC(JJ,J)-  &
        &   P_REFRAC_PRIME(JJ+1,J)/P_REFRAC(JJ+1,J)))/ &
        &   MAX(1.0_JPRB,(Z_RAD(JJ+1,J)-Z_RAD(JJ,J)))

     ELSE
     
        Z_KVAL_PRIME = P_REFRAC_PRIME(JJ,J)/P_REFRAC(JJ,J)-  &
        &   P_REFRAC_PRIME(JJ+1,J)/P_REFRAC(JJ+1,J)
        
     
     ENDIF 


! don't extrapolate below surface

    
     IF (P_RAD(I,IKCEN) > Z_RAD_BOT) THEN  ! it has to be above the surface
          
         P_REFRAC_INT(I,J) = P_REFRAC(JJ,J)*EXP(-Z_KVAL*(P_RAD(I,IKCEN)-Z_RAD(JJ,J)))
 
         P_REFRAC_INT_PRIME(I,J) = P_REFRAC_INT(I,J) * ( &
        &P_REFRAC_PRIME(JJ,J)/P_REFRAC(JJ,J) - &
        &Z_KVAL_PRIME*(P_RAD(I,IKCEN)-Z_RAD(JJ,J)) - &
        &Z_KVAL*(P_RAD_PRIME(I,IKCEN)-Z_RAD_PRIME(JJ,J)))


         P_RAD(I,J) = P_RAD(I,IKCEN)

         P_RAD_PRIME(I,J) = P_RAD_PRIME(I,IKCEN)
 
         P_NR(I,J) = P_RAD(I,J) * (1.0_JPRB+1.0E-6_JPRB*P_REFRAC_INT(I,J))  
       
         P_NR_PRIME(I,J) = P_RAD_PRIME(I,J)* &
        &(1.0_JPRB+1.0E-6_JPRB*P_REFRAC_INT(I,J)) + &
        &P_RAD(I,J)*1.0E-6_JPRB*P_REFRAC_INT_PRIME(I,J)
       
       
     ELSE

! below the surfacac missing
         
         P_REFRAC_INT(I,J) = RMDI
 
         P_REFRAC_INT_PRIME(I,J) = 0.0_JPRB

         P_RAD(I,J) = RMDI
         P_RAD_PRIME(I,J) = 0.0_JPRB

         P_NR(I,J) = RMDI
         P_NR_PRIME(I,J) = 0.0_JPRB


     ENDIF
        

  ENDDO
  
ENDDO


 
IF (LHOOK) CALL DR_HOOK('GPSCALC_NR2DTL',1,ZHOOK_HANDLE)

END SUBROUTINE GPSCALC_NR2DTL

