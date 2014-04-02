SUBROUTINE gpscalc_nr2dtl(KLEV,KHORIZ,&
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

INTEGER(KIND=JPIM) :: i,j,IKCEN,jj,jk
REAL(KIND=JPRB) :: zed(KLEV)          ! geometric height
REAL(KIND=JPRB) :: zed_prime(KLEV)    ! geometric height
REAL(KIND=JPRB) :: ZG(KLEV)         ! geopotential including compress
REAL(KIND=JPRB) :: ZG_PRIME(KLEV)   ! geopotential including compress
REAL(KIND=JPRB) :: Z_GRAT             ! ratio of g(lat)/g0
REAL(KIND=JPRB) :: Z_RADIUS           ! effective radius used by List
REAL(KIND=JPRB) :: fcseradi           ! function to calculate effective radius
REAL(KIND=JPRB) :: fcsglat            ! g varying with latitude

REAL(KIND=JPRB) :: Z_KVAL,Z_KVAL_PRIME
REAL(KIND=JPRB) :: Z_RAD_BOT,Z_RAD(KLEV,KHORIZ)
REAL(KIND=JPRB) :: Z_RAD_PRIME(KLEV,KHORIZ)

REAL(KIND=JPRB) :: ZHOOK_HANDLE   

IF (LHOOK) CALL DR_HOOK('GPSCALC_NR2DTL',0,ZHOOK_HANDLE)

! position of central profile

IKCEN = KHORIZ/2+1

! calculate the radius and g values used in the geopotential/geometric height
! conversion.

Z_GRAT   = fcsglat(P_LAT)/RG     ! RG is gravity value 9.80...   
Z_RADIUS = fcseradi(P_LAT)

! calculate the geometric heights

P_RAD(:,:) = RMDI
P_RAD_PRIME(:,:) = 0.0_JPRB
P_NR(:,:)  = RMDI
P_NR_PRIME(:,:)  = 0.0_JPRB 
zed(:) = 0.0_JPRB
zed_prime(:) = 0.0_JPRB

Z_RAD(:,:) = RMDI
Z_RAD_PRIME(:,:) = 0.0_JPRB

P_REFRAC_INT(:,:) = RMDI
P_REFRAC_INT_PRIME(:,:) = 0.0_JPRB
   
! calculate the geometric height of the model levels and interpolate


DO j = 1,KHORIZ 
  
  DO i=1,KLEV

    IF ( P_REFRAC(i,j) > 0.0_JPRB ) THEN
    
    
     IF (i == 1) THEN
    
       ZG(i) = PZ_COMP(i,j)*P_ZG(i,j)
       
       ZG_PRIME(i) = PZ_COMP(i,j)*P_ZG_PRIME(i,j) + &
                   & P_ZG(i,j)*PZ_COMP_PRIME(i,j)        
              
    ELSE 
    
       IF (ZG(i-1) == RMDI) THEN 
       
          ZG(i) = PZ_COMP(i,j)*P_ZG(i,j)

          ZG_PRIME(i) = PZ_COMP(i,j)*P_ZG_PRIME(i,j) + &
                   & P_ZG(i,j)*PZ_COMP_PRIME(i,j)        
       ELSE   
     
          ZG(i) = ZG(i-1) + PZ_COMP(i,j)*(P_ZG(i,j)-P_ZG(i-1,j))   

          ZG_PRIME(i) = ZG_PRIME(i-1) + &
                   & PZ_COMP(i,j)*(P_ZG_PRIME(i,j)-P_ZG_PRIME(i-1,j)) + &
                   & (P_ZG(i,j)-P_ZG(i-1,j))*PZ_COMP_PRIME(i,j)            

       ENDIF 

    ENDIF 

    zed(i)=ZG(i)/(Z_GRAT - ZG(i)/Z_RADIUS)
      
    zed_prime(i) = Z_GRAT/(Z_GRAT-ZG(i)/Z_RADIUS)**2 * ZG_PRIME(i)    

! calculate radius value

    Z_RAD(i,j) = P_ROC + zed(i) 

    Z_RAD_PRIME(i,j) = zed_prime(i) 

! calculate the radius times refractive index product.


    IF (j == IKCEN) THEN

       P_RAD(i,j) = Z_RAD(i,j)
       
       P_RAD_PRIME(i,j) = Z_RAD_PRIME(i,j)
       
       P_REFRAC_INT(i,j) = P_REFRAC(i,j)
       
       P_REFRAC_INT_PRIME(i,j) = P_REFRAC_PRIME(i,j)
       
       
       P_NR(i,j) = P_RAD(i,j) * (1.0_JPRB+1.0E-6_JPRB*P_REFRAC(i,j))

       P_NR_PRIME(i,j) = P_RAD_PRIME(i,j)*(1.0_JPRB+1.0E-6_JPRB*P_REFRAC(i,j))+&
      &P_RAD(i,j)*1.0E-6_JPRB*P_REFRAC_PRIME(i,j)
                
    ENDIF 
          
  ENDIF
   
  ENDDO

ENDDO


! now interpolate refractivity to the heights of the central values

DO j = 1,KHORIZ 
  
  Z_RAD_BOT = Z_RAD(1,j) - 10.0_JPRB ! allow extrapolation 10 m below surface
 
  IF (j == IKCEN) CYCLE
   
  DO i=1,KLEV
    
     jj = 1
       
     DO jk = 1, KLEV-2

! identify the correct layers
     
        IF (P_RAD(i,IKCEN) < Z_RAD(jj+1,j)) EXIT
          
        jj = jj + 1  
	  
     ENDDO   

! calculate the exponential decay factor
            
     Z_KVAL = LOG(P_REFRAC(jj,j)/P_REFRAC(jj+1,j))/ &
&    MAX(1.0_JPRB,(Z_RAD(jj+1,j)-Z_RAD(jj,j)))
     
     
     IF (Z_RAD(jj+1,j)-Z_RAD(jj,j) > 1.0_JPRB) THEN
     
        Z_KVAL_PRIME = ((Z_KVAL * (Z_RAD_PRIME(jj,j)-Z_RAD_PRIME(jj+1,j))) + &
        &  (P_REFRAC_PRIME(jj,j)/P_REFRAC(jj,j)-  &
        &   P_REFRAC_PRIME(jj+1,j)/P_REFRAC(jj+1,j)))/ &
        &   MAX(1.0_JPRB,(Z_RAD(jj+1,j)-Z_RAD(jj,j)))

     ELSE
     
        Z_KVAL_PRIME = P_REFRAC_PRIME(jj,j)/P_REFRAC(jj,j)-  &
        &   P_REFRAC_PRIME(jj+1,j)/P_REFRAC(jj+1,j)
        
     
     ENDIF 


! don't extrapolate below surface

    
     IF (P_RAD(i,IKCEN) > Z_RAD_BOT) THEN  ! it has to be above the surface
          
         P_REFRAC_INT(i,j) = P_REFRAC(jj,j)*EXP(-Z_KVAL*(P_RAD(i,IKCEN)-Z_RAD(jj,j)))
	 	 
         P_REFRAC_INT_PRIME(i,j) = P_REFRAC_INT(i,j) * ( &
        &P_REFRAC_PRIME(jj,j)/P_REFRAC(jj,j) - &
        &Z_KVAL_PRIME*(P_RAD(i,IKCEN)-Z_RAD(jj,j)) - &
        &Z_KVAL*(P_RAD_PRIME(i,IKCEN)-Z_RAD_PRIME(jj,j)))
	 
	 
         P_RAD(i,j) = P_RAD(i,IKCEN)
	 
         P_RAD_PRIME(i,j) = P_RAD_PRIME(i,IKCEN)
	 	 
         P_NR(i,j) = P_RAD(i,j) * (1.0_JPRB+1.0E-6_JPRB*P_REFRAC_INT(i,j))  
       
         P_NR_PRIME(i,j) = P_RAD_PRIME(i,j)* &
        &(1.0_JPRB+1.0E-6_JPRB*P_REFRAC_INT(i,j)) + &
        &P_RAD(i,j)*1.0E-6_JPRB*P_REFRAC_INT_PRIME(i,j)
       
       
     ELSE

! below the surfacac missing
         
         P_REFRAC_INT(i,j) = RMDI
	 	 
         P_REFRAC_INT_PRIME(i,j) = 0.0_JPRB
	 
         P_RAD(i,j) = RMDI
         P_RAD_PRIME(i,j) = 0.0_JPRB
	 
         P_NR(i,j) = RMDI
         P_NR_PRIME(i,j) = 0.0_JPRB
	 
	 
     ENDIF
        
	 
  ENDDO
  
ENDDO


 
IF (LHOOK) CALL DR_HOOK('GPSCALC_NR2DTL',1,ZHOOK_HANDLE)

END SUBROUTINE gpscalc_nr2dtl

