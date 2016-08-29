SUBROUTINE GPSCALC_NR2DAD(KLEV,KHORIZ,&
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

INTEGER(KIND=JPIM) :: I,J,IKCEN,JJ,JK
REAL(KIND=JPRB) :: ZED(KLEV)          ! geometric height
REAL(KIND=JPRB) :: ZED_HAT(KLEV)      ! geometric height
REAL(KIND=JPRB) :: ZG(KLEV)           ! geopotential including compress
REAL(KIND=JPRB) :: ZG_HAT(KLEV)       ! geopotential including compress
REAL(KIND=JPRB) :: Z_GRAT               ! ratio of g(lat)/g0
REAL(KIND=JPRB) :: Z_RADIUS             ! effective radius used by List
REAL(KIND=JPRB) :: FCSERADI              ! function to calculate effective radius
REAL(KIND=JPRB) :: FCSGLAT              ! g varying with latitude
REAL(KIND=JPRB) :: Z_KVAL,Z_KVAL_HAT

REAL(KIND=JPRB) :: Z_RAD_BOT,Z_RAD(KLEV,KHORIZ)
REAL(KIND=JPRB) :: Z_RAD_BOT_HAT,Z_RAD_HAT(KLEV,KHORIZ)

REAL(KIND=JPRB) :: ZHOOK_HANDLE   

IF (LHOOK) CALL DR_HOOK('GPSCALC_NR2DAD',0,ZHOOK_HANDLE)

! position of central profile

IKCEN = KHORIZ/2+1

! calculate the radius and g values used in the geopotential/geometric height
! conversion.

Z_GRAT   = FCSGLAT(P_LAT)/RG     ! RG is gravity value 9.80...   
Z_RADIUS = FCSERADI(P_LAT)

! calculate the geometric heights

Z_RAD(:,:) = RMDI
ZED(:) = 0.0_JPRB

ZED_HAT(:) = 0.0_JPRB
ZG_HAT(:) = 0.0_JPRB

Z_KVAL_HAT = 0.0_JPRB
Z_RAD_BOT_HAT = 0.0_JPRB   ! not used.
Z_RAD_HAT(:,:) = 0.0_JPRB

! recompute the height of the model levels


DO J = 1,KHORIZ 
  
  DO I=1,KLEV
    
    IF ( P_REFRAC(I,J) > 0.0_JPRB ) THEN

! include the compressibility
    
      IF (I == 1) THEN
    
         ZG(I) = PZ_COMP(I,J)*P_ZG(I,J)
       
      ELSE 
    
         IF (ZG(I-1) == RMDI) THEN 
       
            ZG(I) = PZ_COMP(I,J)*P_ZG(I,J)
   
         ELSE   
    
            ZG(I) = ZG(I-1) + PZ_COMP(I,J)*(P_ZG(I,J)-P_ZG(I-1,J))   

         ENDIF

      ENDIF 

      ZED(I)=ZG(I)/(Z_GRAT - ZG(I)/Z_RADIUS)

! calculate radius value

      Z_RAD(I,J) = P_ROC + ZED(I) 

! calculate the radius times refractive index product.

    ENDIF

  ENDDO

ENDDO

! adjoint of interpolation loop


DO J = 1,KHORIZ  ! order of loops shouldn't matter here.
 
  Z_RAD_BOT = Z_RAD(1,J) - 10.0_JPRB ! allow extrapolation 10 m below surface 
 
  IF (J == IKCEN) CYCLE
   
  DO I=1,KLEV
   
     JJ = 1
   
     DO JK = 1, KLEV-2

! identify the correct layers
     
        IF (Z_RAD(I,IKCEN) < Z_RAD(JJ+1,J)) EXIT
     
        JJ = JJ + 1
          
     ENDDO   

! calculate the exponential decay factor
            
     Z_KVAL = LOG(P_REFRAC(JJ,J)/P_REFRAC(JJ+1,J))/ &
&    MAX(1.0_JPRB,(Z_RAD(JJ+1,J)-Z_RAD(JJ,J)))
     

     IF (Z_RAD(I,IKCEN) > Z_RAD_BOT) THEN  ! it has to be above the surface
          

        P_RAD_HAT(I,J) = P_RAD_HAT(I,J) + &
       &(1.0_JPRB+1.0E-6_JPRB*P_REFRAC_INT(I,J))*P_NR_HAT(I,J) 

        P_REFRAC_INT_HAT(I,J) = P_REFRAC_INT_HAT(I,J) + &
       &1.0E-6_JPRB*Z_RAD(I,IKCEN)*P_NR_HAT(I,J)                 ! note the use of Z_RAD(i,IKCEN)
       
        P_NR_HAT(I,J) = 0.0_JPRB
       
        P_RAD_HAT(I,IKCEN) = P_RAD_HAT(I,IKCEN) + P_RAD_HAT(I,J)
        P_RAD_HAT(I,J) = 0.0_JPRB
 
! interpolated refractivity value

        P_REFRAC_HAT(JJ,J) = P_REFRAC_HAT(JJ,J) + P_REFRAC_INT(I,J)* &
       &P_REFRAC_INT_HAT(I,J)/P_REFRAC(JJ,J)
       
        Z_KVAL_HAT = Z_KVAL_HAT - P_REFRAC_INT(I,J)* &
       &(Z_RAD(I,IKCEN)-Z_RAD(JJ,J))*P_REFRAC_INT_HAT(I,J)
       
        P_RAD_HAT(I,IKCEN) = P_RAD_HAT(I,IKCEN) - P_REFRAC_INT(I,J)* &
       &Z_KVAL*P_REFRAC_INT_HAT(I,J)
       
        Z_RAD_HAT(JJ,J) = Z_RAD_HAT(JJ,J) + P_REFRAC_INT(I,J)* &
       &Z_KVAL*P_REFRAC_INT_HAT(I,J)
       
        P_REFRAC_INT_HAT(I,J) = 0.0_JPRB
              
       
     ELSE

! below the surfacac missing
         
        P_REFRAC_INT_HAT(I,J) = 0.0_JPRB

        P_RAD_HAT(I,J) = 0.0_JPRB

        P_NR_HAT(I,J) = 0.0_JPRB
 
 
     ENDIF

     
     IF (Z_RAD(JJ+1,J)-Z_RAD(JJ,J) > 1.0_JPRB) THEN
     

         Z_RAD_HAT(JJ,J) = Z_RAD_HAT(JJ,J) + Z_KVAL/MAX(1.0_JPRB,(Z_RAD(JJ+1,J)-Z_RAD(JJ,J)))* &
        &Z_KVAL_HAT
 
         Z_RAD_HAT(JJ+1,J) = Z_RAD_HAT(JJ+1,J) - Z_KVAL/MAX(1.0_JPRB,(Z_RAD(JJ+1,J)-Z_RAD(JJ,J)))* &
        &Z_KVAL_HAT

         P_REFRAC_HAT(JJ,J) = P_REFRAC_HAT(JJ,J) + Z_KVAL_HAT / &
        &(P_REFRAC(JJ,J)*MAX(1.0_JPRB,(Z_RAD(JJ+1,J)-Z_RAD(JJ,J))))
         
        P_REFRAC_HAT(JJ+1,J) = P_REFRAC_HAT(JJ+1,J) - Z_KVAL_HAT / &
       &(P_REFRAC(JJ+1,J)*MAX(1.0_JPRB,(Z_RAD(JJ+1,J)-Z_RAD(JJ,J))))

         Z_KVAL_HAT = 0.0_JPRB

     ELSE
     
!        Z_KVAL_PRIME = P_REFRAC_PRIME(jj,j)/P_REFRAC(jj,j)-  &
!        &   P_REFRAC_PRIME(jj+1,j)/P_REFRAC(jj+1,j) &
        
        P_REFRAC_HAT(JJ,J) = P_REFRAC_HAT(JJ,J) + Z_KVAL_HAT/P_REFRAC(JJ,J)
        P_REFRAC_HAT(JJ+1,J) = P_REFRAC_HAT(JJ+1,J) - Z_KVAL_HAT/P_REFRAC(JJ+1,J)
        Z_KVAL_HAT = 0.0_JPRB

     
     ENDIF 



   ENDDO

ENDDO





DO J = 1,KHORIZ 
  
  DO I=1,KLEV
    
    IF ( P_REFRAC(I,J) > 0.0_JPRB ) THEN

! include the compressibility
    
      IF (I == 1) THEN
    
         ZG(I) = PZ_COMP(I,J)*P_ZG(I,J)
       
      ELSE 
    
         IF (ZG(I-1) == RMDI) THEN 
       
            ZG(I) = PZ_COMP(I,J)*P_ZG(I,J)
   
         ELSE   
    
            ZG(I) = ZG(I-1) + PZ_COMP(I,J)*(P_ZG(I,J)-P_ZG(I-1,J))   

         ENDIF

      ENDIF 

      ZED(I)=ZG(I)/(Z_GRAT - ZG(I)/Z_RADIUS)

! calculate radius value

      Z_RAD(I,J) = P_ROC + ZED(I) 

! calculate the radius times refractive index product.

    ENDIF

  ENDDO

  DO I=KLEV,1,-1

  IF (P_REFRAC(I,J) > 0.0_JPRB ) THEN

! Adjoint code.

    IF (J == IKCEN) THEN

      P_RAD_HAT(I,J) =  &
     &P_RAD_HAT(I,J) + (1.0_JPRB+1.0E-6_JPRB*P_REFRAC(I,J))*P_NR_HAT(I,J)   
      
      P_REFRAC_HAT(I,J) = &
     &P_REFRAC_HAT(I,J) + 1.0E-6_JPRB*Z_RAD(I,J)*P_NR_HAT(I,J)  
      
      P_NR_HAT(I,J) = 0.0_JPRB
   
      P_REFRAC_HAT(I,J) =  P_REFRAC_HAT(I,J) + P_REFRAC_INT_HAT(I,J) 
      P_REFRAC_INT_HAT(I,J) = 0.0_JPRB
    
      Z_RAD_HAT(I,J) = Z_RAD_HAT(I,J) + P_RAD_HAT(I,J)
      P_RAD_HAT(I,J) = 0.0_JPRB
    
    ENDIF 
    
      
    ZED_HAT(I) = ZED_HAT(I)+Z_RAD_HAT(I,J)
    Z_RAD_HAT(I,J) = 0.0_JPRB
      
    ZG_HAT(I) = &
    & ZG_HAT(I) + Z_GRAT/(Z_GRAT-ZG(I)/Z_RADIUS)**2*ZED_HAT(I)  
    ZED_HAT(I) = 0.0_JPRB
    
    
    IF (I == 1) THEN
           
       P_ZG_HAT(I,J) = P_ZG_HAT(I,J) + PZ_COMP(I,J)*ZG_HAT(I)
       PZ_COMP_HAT(I,J) = PZ_COMP_HAT(I,J) + P_ZG(I,J)*ZG_HAT(I)
       ZG_HAT(I) = 0.0_JPRB
              
    ELSE 
    
       IF (ZG(I-1) == RMDI) THEN 
      
          P_ZG_HAT(I,J) = P_ZG_HAT(I,J) + PZ_COMP(I,J)*ZG_HAT(I)
          PZ_COMP_HAT(I,J) = PZ_COMP_HAT(I,J) + P_ZG(I,J)*ZG_HAT(I)
          ZG_HAT(I) = 0.0_JPRB
       
       ELSE
           
          ZG_HAT(I-1)    = ZG_HAT(I-1) + ZG_HAT(I)
          P_ZG_HAT(I,J)    = P_ZG_HAT(I,J) + PZ_COMP(I,J)*ZG_HAT(I)
          P_ZG_HAT(I-1,J)  = P_ZG_HAT(I-1,J) - PZ_COMP(I,J)*ZG_HAT(I)
          PZ_COMP_HAT(I,J) = PZ_COMP_HAT(I,J) + (P_ZG(I,J)-P_ZG(I-1,J))*ZG_HAT(I)
          ZG_HAT(I) = 0.0_JPRB

       ENDIF

    ENDIF 
          
  ENDIF

  ENDDO  ! i


ENDDO  ! j


P_NR_HAT(:,:) = 0.0_JPRB
P_RAD_HAT(:,:) = 0.0_JPRB
P_REFRAC_INT_HAT(:,:) = 0.0_JPRB


IF (LHOOK) CALL DR_HOOK('GPSCALC_NR2DAD',1,ZHOOK_HANDLE)

END SUBROUTINE GPSCALC_NR2DAD
