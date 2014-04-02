SUBROUTINE gpscalc_nr2d(KLEV,KHORIZ,&
&                       P_ROC,P_LAT,P_ZG,P_REFRAC,P_RAD,PZ_COMP,P_NR,P_REFRAC_INT)  
 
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

INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV! no. of p levels in state vec.
INTEGER(KIND=JPIM),INTENT(IN)    :: KHORIZ
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ROC 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_LAT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZG(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_REFRAC(KLEV,KHORIZ)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_RAD(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ_COMP(KLEV,KHORIZ)

REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_NR(KLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_REFRAC_INT(KLEV,KHORIZ) 

! local variables

INTEGER(KIND=JPIM) :: i,j,ibot,IKCEN,jj,jk
REAL(KIND=JPRB) :: zed(KLEV)          ! geometric height
REAL(KIND=JPRB) :: zg(KLEV)           ! geopotential height
REAL(KIND=JPRB) :: Z_GRAT               ! ratio of g(lat)/g0
REAL(KIND=JPRB) :: Z_RADIUS             ! effective radius used by List
REAL(KIND=JPRB) :: fcseradi              ! function to calculate effective radius
REAL(KIND=JPRB) :: fcsglat              ! g varying with latitude
REAL(KIND=JPRB) :: Z_KVAL,Z_RAD_BOT,Z_RAD(KLEV,KHORIZ)
REAL(KIND=JPRB) :: ZHOOK_HANDLE   

IF (LHOOK) CALL DR_HOOK('GPSCALC_NR2D',0,ZHOOK_HANDLE)

! calculate the radius and g values used in the geopotential/geometric height
! conversion.

Z_GRAT   = fcsglat(P_LAT)/RG     ! RG is gravity value 9.80...   
Z_RADIUS = fcseradi(P_LAT)

! calculate the geometric heights

P_RAD(:,:) = RMDI
P_NR(:,:)  = RMDI
P_REFRAC_INT(:,:) = RMDI

zed(:) = 0.0_JPRB
 
! position of central profile

IKCEN = KHORIZ/2+1

! calculate the geometric height of the model levels and interpolate


DO j = 1,KHORIZ 
 
  ibot = 1
   
  DO i=1,KLEV

! only calculate if positive

    IF (P_REFRAC(i,j) > 0.0_JPRB ) THEN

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

    Z_RAD(i,j) = P_ROC + zed(i)
    
    IF (j == IKCEN) THEN
    
       P_RAD(i,j) = Z_RAD(i,j)
       P_REFRAC_INT(i,j) = P_REFRAC(i,j)
       P_NR(i,j) = P_RAD(i,j) * (1.0_JPRB+1.0E-6_JPRB*P_REFRAC(i,j))
     

    ENDIF 
  
    ENDIF
  
       
  ENDDO ! i


ENDDO ! j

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
     

! don't extrapolate below surface

    
     IF (P_RAD(i,IKCEN) > Z_RAD_BOT) THEN  ! it has to be above the surface
          
         P_REFRAC_INT(i,j) = P_REFRAC(jj,j)*EXP(-Z_KVAL*(P_RAD(i,IKCEN)-Z_RAD(jj,j)))
	 
         P_RAD(i,j) = P_RAD(i,IKCEN)
	 
         P_NR(i,j) = P_RAD(i,j) * (1.0_JPRB+1.0E-6_JPRB*P_REFRAC_INT(i,j))  
       
     ELSE

! below the surfacac missing
         
         P_REFRAC_INT(i,j) = RMDI
	 
         P_RAD(i,j) = RMDI
	 
         P_NR(i,j) = RMDI
	 
     ENDIF
        
	 
  ENDDO
  
ENDDO


IF (LHOOK) CALL DR_HOOK('GPSCALC_NR2D',1,ZHOOK_HANDLE)

END SUBROUTINE gpscalc_nr2d
