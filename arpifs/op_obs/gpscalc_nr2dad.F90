SUBROUTINE gpscalc_nr2dad(KLEV,KHORIZ,&
&P_ROC,P_LAT,P_ZG,P_ZG_HAT,P_REFRAC,P_REFRAC_HAT, &
&P_RAD_HAT,PZ_COMP,PZ_COMP_HAT,P_NR_HAT,P_REFRAC_INT,P_REFRAC_INT_HAT)  
 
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
!           P_REFRAC2=   
!           P_NR     =  refractive index - radius product 


!     gpscalc_2dnr is called from gpsro_2dop and gpsro_2dad

!**   METHOD
!     ------

!     1) calculate the geometric and radius of full model levels
!     2) calculate the refractive index - radius product  
!    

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

INTEGER(KIND=JPIM),INTENT(IN)      :: KLEV! no. of p levels in state vec. 
INTEGER(KIND=JPIM),INTENT(IN)      :: KHORIZ
REAL(KIND=JPRB)   ,INTENT(IN)      :: P_ROC 
REAL(KIND=JPRB)   ,INTENT(IN)      :: P_LAT 
REAL(KIND=JPRB)   ,INTENT(IN)      :: P_ZG(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(INOUT)   :: P_ZG_HAT(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)      :: P_REFRAC(KLEV,KHORIZ)
REAL(KIND=JPRB)   ,INTENT(INOUT)   :: P_REFRAC_HAT(KLEV,KHORIZ)
REAL(KIND=JPRB)   ,INTENT(INOUT)   :: P_RAD_HAT(KLEV,KHORIZ)
REAL(KIND=JPRB)   ,INTENT(IN)      :: PZ_COMP(KLEV,KHORIZ)
REAL(KIND=JPRB)   ,INTENT(INOUT)   :: PZ_COMP_HAT(KLEV,KHORIZ)
REAL(KIND=JPRB)   ,INTENT(INOUT)   :: P_NR_HAT(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)      :: P_REFRAC_INT(KLEV,KHORIZ)
REAL(KIND=JPRB)   ,INTENT(INOUT)   :: P_REFRAC_INT_HAT(KLEV,KHORIZ)

! local variables

INTEGER(KIND=JPIM) :: i,j,IKCEN,jj,jk
REAL(KIND=JPRB) :: zed(KLEV)          ! geometric height
REAL(KIND=JPRB) :: zed_hat(KLEV)      ! geometric height
REAL(KIND=JPRB) :: ZG(KLEV)           ! geopotential including compress
REAL(KIND=JPRB) :: ZG_HAT(KLEV)       ! geopotential including compress
REAL(KIND=JPRB) :: Z_GRAT               ! ratio of g(lat)/g0
REAL(KIND=JPRB) :: Z_RADIUS             ! effective radius used by List
REAL(KIND=JPRB) :: fcseradi              ! function to calculate effective radius
REAL(KIND=JPRB) :: fcsglat              ! g varying with latitude
REAL(KIND=JPRB) :: Z_KVAL,Z_KVAL_HAT

REAL(KIND=JPRB) :: Z_RAD_BOT,Z_RAD(KLEV,KHORIZ)
REAL(KIND=JPRB) :: Z_RAD_BOT_HAT,Z_RAD_HAT(KLEV,KHORIZ)

REAL(KIND=JPRB) :: ZHOOK_HANDLE   

IF (LHOOK) CALL DR_HOOK('GPSCALC_NR2DAD',0,ZHOOK_HANDLE)

! position of central profile

IKCEN = KHORIZ/2+1

! calculate the radius and g values used in the geopotential/geometric height
! conversion.

Z_GRAT   = fcsglat(P_LAT)/RG     ! RG is gravity value 9.80...   
Z_RADIUS = fcseradi(P_LAT)

! calculate the geometric heights

Z_RAD(:,:) = RMDI
zed(:) = 0.0_JPRB

zed_hat(:) = 0.0_JPRB
ZG_HAT(:) = 0.0_JPRB

Z_KVAL_HAT = 0.0_JPRB
Z_RAD_BOT_HAT = 0.0_JPRB   ! not used.
Z_RAD_HAT(:,:) = 0.0_JPRB

! recompute the height of the model levels


DO j = 1,KHORIZ 
  
  DO i=1,KLEV
    
    IF ( P_REFRAC(i,j) > 0.0_JPRB ) THEN

! include the compressibility
    
      IF (i == 1) THEN
    
         ZG(i) = PZ_COMP(i,j)*P_ZG(i,j)
       
      ELSE 
    
         IF (ZG(i-1) == RMDI) THEN 
       
            ZG(i) = PZ_COMP(i,j)*P_ZG(i,j)
	   
         ELSE   
    
            ZG(i) = ZG(i-1) + PZ_COMP(i,j)*(P_ZG(i,j)-P_ZG(i-1,j))   

         ENDIF

      ENDIF 

      zed(i)=ZG(i)/(Z_GRAT - ZG(i)/Z_RADIUS)

! calculate radius value

      Z_RAD(i,j) = P_ROC + zed(i) 

! calculate the radius times refractive index product.

    ENDIF

  ENDDO

ENDDO

! adjoint of interpolation loop


DO j = 1,KHORIZ  ! order of loops shouldn't matter here.
 
  Z_RAD_BOT = Z_RAD(1,j) - 10.0_JPRB ! allow extrapolation 10 m below surface 
 
  IF (j == IKCEN) CYCLE
   
  DO i=1,KLEV
   
     jj = 1
   
     DO jk = 1, KLEV-2

! identify the correct layers
     
        IF (Z_RAD(i,IKCEN) < Z_RAD(jj+1,j)) EXIT
     
        jj = jj + 1
          
     ENDDO   

! calculate the exponential decay factor
            
     Z_KVAL = LOG(P_REFRAC(jj,j)/P_REFRAC(jj+1,j))/ &
&    MAX(1.0_JPRB,(Z_RAD(jj+1,j)-Z_RAD(jj,j)))
     

     IF (Z_RAD(i,IKCEN) > Z_RAD_BOT) THEN  ! it has to be above the surface
          
	
        P_RAD_HAT(i,j) = P_RAD_HAT(i,j) + &
       &(1.0_JPRB+1.0E-6_JPRB*P_REFRAC_INT(i,j))*P_NR_HAT(i,j) 
	
        P_REFRAC_INT_HAT(i,j) = P_REFRAC_INT_HAT(i,j) + &
       &1.0E-6_JPRB*Z_RAD(i,IKCEN)*P_NR_HAT(i,j)                 ! note the use of Z_RAD(i,IKCEN)
       
        P_NR_HAT(i,j) = 0.0_JPRB
       
        P_RAD_HAT(i,IKCEN) = P_RAD_HAT(i,IKCEN) + P_RAD_HAT(i,j)
        P_RAD_HAT(i,j) = 0.0_JPRB
	 
! interpolated refractivity value

        P_REFRAC_HAT(jj,j) = P_REFRAC_HAT(jj,j) + P_REFRAC_INT(i,j)* &
       &P_REFRAC_INT_HAT(i,j)/P_REFRAC(jj,j)
       
        Z_KVAL_HAT = Z_KVAL_HAT - P_REFRAC_INT(i,j)* &
       &(Z_RAD(i,IKCEN)-Z_RAD(jj,j))*P_REFRAC_INT_HAT(i,j)
       
        P_RAD_HAT(i,IKCEN) = P_RAD_HAT(i,IKCEN) - P_REFRAC_INT(i,j)* &
       &Z_KVAL*P_REFRAC_INT_HAT(i,j)
       
        Z_RAD_HAT(jj,j) = Z_RAD_HAT(jj,j) + P_REFRAC_INT(i,j)* &
       &Z_KVAL*P_REFRAC_INT_HAT(i,j)
       
        P_REFRAC_INT_HAT(i,j) = 0.0_JPRB
              
       
     ELSE

! below the surfacac missing
         
        P_REFRAC_INT_HAT(i,j) = 0.0_JPRB

        P_RAD_HAT(i,j) = 0.0_JPRB

        P_NR_HAT(i,j) = 0.0_JPRB
	 
	 
     ENDIF

     
     IF (Z_RAD(jj+1,j)-Z_RAD(jj,j) > 1.0_JPRB) THEN
     

         Z_RAD_HAT(jj,j) = Z_RAD_HAT(jj,j) + Z_KVAL/MAX(1.0_JPRB,(Z_RAD(jj+1,j)-Z_RAD(jj,j)))* &
        &Z_KVAL_HAT
	 
         Z_RAD_HAT(jj+1,j) = Z_RAD_HAT(jj+1,j) - Z_KVAL/MAX(1.0_JPRB,(Z_RAD(jj+1,j)-Z_RAD(jj,j)))* &
        &Z_KVAL_HAT

         P_REFRAC_HAT(jj,j) = P_REFRAC_HAT(jj,j) + Z_KVAL_HAT / &
        &(P_REFRAC(jj,j)*MAX(1.0_JPRB,(Z_RAD(jj+1,j)-Z_RAD(jj,j))))
         	
        P_REFRAC_HAT(jj+1,j) = P_REFRAC_HAT(jj+1,j) - Z_KVAL_HAT / &
       &(P_REFRAC(jj+1,j)*MAX(1.0_JPRB,(Z_RAD(jj+1,j)-Z_RAD(jj,j))))

         Z_KVAL_HAT = 0.0_JPRB

     ELSE
     
!        Z_KVAL_PRIME = P_REFRAC_PRIME(jj,j)/P_REFRAC(jj,j)-  &
!        &   P_REFRAC_PRIME(jj+1,j)/P_REFRAC(jj+1,j) &
        
        P_REFRAC_HAT(jj,j) = P_REFRAC_HAT(jj,j) + Z_KVAL_HAT/P_REFRAC(jj,j)
        P_REFRAC_HAT(jj+1,j) = P_REFRAC_HAT(jj+1,j) - Z_KVAL_HAT/P_REFRAC(jj+1,j)
        Z_KVAL_HAT = 0.0_JPRB
			
     
     ENDIF 



   ENDDO

ENDDO





DO j = 1,KHORIZ 
  
  DO i=1,KLEV
    
    IF ( P_REFRAC(i,j) > 0.0_JPRB ) THEN

! include the compressibility
    
      IF (i == 1) THEN
    
         ZG(i) = PZ_COMP(i,j)*P_ZG(i,j)
       
      ELSE 
    
         IF (ZG(i-1) == RMDI) THEN 
       
            ZG(i) = PZ_COMP(i,j)*P_ZG(i,j)
	   
         ELSE   
    
            ZG(i) = ZG(i-1) + PZ_COMP(i,j)*(P_ZG(i,j)-P_ZG(i-1,j))   

         ENDIF

      ENDIF 

      zed(i)=ZG(i)/(Z_GRAT - ZG(i)/Z_RADIUS)

! calculate radius value

      Z_RAD(i,j) = P_ROC + zed(i) 

! calculate the radius times refractive index product.

    ENDIF

  ENDDO

  DO i=KLEV,1,-1

  IF (P_REFRAC(i,j) > 0.0_JPRB ) THEN

! Adjoint code.

    IF (j == IKCEN) THEN

      P_RAD_HAT(i,j) =  &
     &P_RAD_HAT(i,j) + (1.0_JPRB+1.0E-6_JPRB*P_REFRAC(i,j))*P_NR_HAT(i,j)   
      
      P_REFRAC_HAT(i,j) = &
     &P_REFRAC_HAT(i,j) + 1.0E-6_JPRB*Z_RAD(i,j)*P_NR_HAT(i,j)  
      
      P_NR_HAT(i,j) = 0.0_JPRB
   
      P_REFRAC_HAT(i,j) =  P_REFRAC_HAT(i,j) + P_REFRAC_INT_HAT(i,j) 
      P_REFRAC_INT_HAT(i,j) = 0.0_JPRB
    
      Z_RAD_HAT(i,j) = Z_RAD_HAT(i,j) + P_RAD_HAT(i,j)
      P_RAD_HAT(i,j) = 0.0_JPRB
    
    ENDIF 
    
      
    zed_hat(i) = zed_hat(i)+Z_RAD_HAT(i,j)
    Z_RAD_HAT(i,j) = 0.0_JPRB
      
    ZG_HAT(i) = &
    & ZG_HAT(i) + Z_GRAT/(Z_GRAT-ZG(i)/Z_RADIUS)**2*zed_hat(i)  
    zed_hat(i) = 0.0_JPRB
    
    
    IF (i == 1) THEN
           
       P_ZG_HAT(i,j) = P_ZG_HAT(i,j) + PZ_COMP(i,j)*ZG_HAT(i)
       PZ_COMP_HAT(i,j) = PZ_COMP_HAT(i,j) + P_ZG(i,j)*ZG_HAT(i)
       ZG_HAT(i) = 0.0_JPRB
              
    ELSE 
    
       IF (ZG(i-1) == RMDI) THEN 
      
          P_ZG_HAT(i,j) = P_ZG_HAT(i,j) + PZ_COMP(i,j)*ZG_HAT(i)
          PZ_COMP_HAT(i,j) = PZ_COMP_HAT(i,j) + P_ZG(i,j)*ZG_HAT(i)
          ZG_HAT(i) = 0.0_JPRB
       
       ELSE
           
          ZG_HAT(i-1)    = ZG_HAT(i-1) + ZG_HAT(i)
          P_ZG_HAT(i,j)    = P_ZG_HAT(i,j) + PZ_COMP(i,j)*ZG_HAT(i)
          P_ZG_HAT(i-1,j)  = P_ZG_HAT(i-1,j) - PZ_COMP(i,j)*ZG_HAT(i)
          PZ_COMP_HAT(i,j) = PZ_COMP_HAT(i,j) + (P_ZG(i,j)-P_ZG(i-1,j))*ZG_HAT(i)
          ZG_HAT(i) = 0.0_JPRB

       ENDIF

    ENDIF 
          
  ENDIF

  ENDDO  ! i


ENDDO  ! j


P_NR_HAT(:,:) = 0.0_JPRB
P_RAD_HAT(:,:) = 0.0_JPRB
P_REFRAC_INT_HAT(:,:) = 0.0_JPRB


IF (LHOOK) CALL DR_HOOK('GPSCALC_NR2DAD',1,ZHOOK_HANDLE)

END SUBROUTINE gpscalc_nr2dad
