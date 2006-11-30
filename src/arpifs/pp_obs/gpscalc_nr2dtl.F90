SUBROUTINE gpscalc_nr2dtl(K_NLEV,KVERT,KHORIZ,&
&P_ROC,P_LAT,P_ZG,P_ZG_PRIME,P_REFRAC,P_REFRAC_PRIME, &
&P_REFRAC2,P_REFRAC2_PRIME,P_RAD,P_RAD_PRIME,P_NR,P_NR_PRIME)  
 
!**** *gpscalc_nr* - part of the GPSRO observation operator.
!
!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.  

!     PURPOSE
!     -------
!     It calculates the refractive index * radius on the model levels :

!**   INTERFACE
!     ---------
!
!     CALL gpscalc_nr(K_NLEV,KVERT,KHORIZ,P_ROC,P_LAT,P_ZG,P_REFRAC,P_NR)  
!
!     WHERE K_NLEV   =  number of full model levels
!           KVERT    =  no of interpolated variables
!           KHORIZ   =  no. of horizontal locations 
!           P_ROC    =  radius of curvature
!           P_LAT    =  pressure on the full model levels
!           P_ZG     =  geopotential height on the full model levels
!           P_REFRAC =  refractivity on full model levels
!           P_REFRAC2=   
!           P_NR     =  refractive index - radius product 
!
!
!     gpscalc_nr is called from gpsro_op and gpsro_ad

!**   METHOD
!     ------
!    
!     1) calculate the geometric and radius of full model levels
!     2) calculate the refractive index - radius product  
!    

!**   EXTERNALS
!     ---------
!     1) gpserad calculates the radius used to convert geopotential to geometric height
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
INTEGER(KIND=JPIM),INTENT(IN)    :: KVERT
INTEGER(KIND=JPIM),INTENT(IN)    :: KHORIZ
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ROC 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_LAT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZG(K_NLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ZG_PRIME(K_NLEV,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_REFRAC(K_NLEV,KHORIZ)
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_REFRAC_PRIME(K_NLEV,KHORIZ)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_REFRAC2(KVERT,KHORIZ)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_REFRAC2_PRIME(KVERT,KHORIZ)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_RAD(KVERT,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_RAD_PRIME(KVERT,KHORIZ) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_NR(KVERT,KHORIZ)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_NR_PRIME(KVERT,KHORIZ) 

! local variables

INTEGER(KIND=JPIM) :: i,j,jval,ibot
REAL(KIND=JPRB), PARAMETER :: zdr=250.0_JPRB
REAL(KIND=JPRB) :: zed(K_NLEV)          ! geometric height
REAL(KIND=JPRB) :: zed2(KVERT)
REAL(KIND=JPRB) :: zed_prime(K_NLEV)          ! geometric height
REAL(KIND=JPRB) :: zkval
REAL(KIND=JPRB) :: zkval_prime
REAL(KIND=JPRB) :: Z_GRAT               ! ratio of g(lat)/g0
REAL(KIND=JPRB) :: Z_RADIUS             ! effective radius used by List
REAL(KIND=JPRB) :: gpserad              ! function to calculate effective radius
REAL(KIND=JPRB) :: gpsglat              ! g varying with latitude
REAL(KIND=JPRB) :: ZHOOK_HANDLE   

IF (LHOOK) CALL DR_HOOK('GPSCALC_NR2DTL',0,ZHOOK_HANDLE)

! calculate the radius and g values used in the geopotential/geometric height
! conversion.

Z_GRAT   = gpsglat(P_LAT)/RG     ! RG is gravity value 9.80...   
Z_RADIUS = gpserad(P_LAT)

! calculate the geometric heights

P_REFRAC2(:,:) = RMDI
P_REFRAC2_PRIME(:,:) = 0.0_JPRB
P_RAD(:,:) = RMDI
P_RAD_PRIME(:,:) = 0.0_JPRB
P_NR(:,:)  = RMDI
P_NR_PRIME(:,:)  = 0.0_JPRB 
 
!
! set the geometric heights of the interpolated levels
!

DO i = 1,KVERT

   zed2(i) = REAL(i-1)*zdr
   
ENDDO   

!
! calculate the geometric height of the model levels and interpolate
!

DO j = 1,KHORIZ 

  ibot = 1
  
  DO i=1,K_NLEV

    IF (P_ZG(i,j) > 0.0_JPRB .AND. P_REFRAC(i,j) > 0.0_JPRB ) THEN

      zed(i)=P_ZG(i,j)/(Z_GRAT - P_ZG(i,j)/Z_RADIUS) ! geometric heights

      zed_prime(i) = Z_GRAT/(Z_GRAT - P_ZG(i,j)/Z_RADIUS)**2*P_ZG_PRIME(i,j)

    ELSE
      
      zed(i) = RMDI
      
      zed_prime(i) = 0.0_JPRB
      
      ibot = i+1 
 
    ENDIF

  ENDDO

!
! now interpolate onto finer grid. 
!
  jval = KVERT

  DO i = K_NLEV - 1, ibot, -1
    
     zkval = LOG(P_REFRAC(i,j)/P_REFRAC(i+1,j))/(zed(i+1)-zed(i))       

     zkval_prime =   (zkval *(zed_prime(i)-zed_prime(i+1)) + &
                      &(P_REFRAC_PRIME(i,j)/P_REFRAC(i,j) - &
                      & P_REFRAC_PRIME(i+1,j)/P_REFRAC(i+1,j)))/ &
                      &(zed(i+1)-zed(i))     

     DO 
       
         IF(zed2(jval) < zed(i) .OR. jval < 1) EXIT
   
         P_REFRAC2(jval,j) = P_REFRAC(i,j)*EXP(-zkval*(zed2(jval)-zed(i)))
   
         P_REFRAC2_PRIME(jval,j) = P_REFRAC2(jval,j)* &
                     &(P_REFRAC_PRIME(i,j)/P_REFRAC(i,j) - &
                     & zkval_prime*(zed2(jval)-zed(i)) + &
                     & zkval*zed_prime(i))
   
         P_RAD(jval,j) = P_ROC + zed2(jval)
         P_RAD_PRIME(jval,j) = 0.0_JPRB
   
         P_NR(jval,j) = P_RAD(jval,j)* &
          & (1.0_JPRB + 1.0E-6_JPRB*P_REFRAC2(jval,j))
   
         P_NR_PRIME(jval,j) = &
          & P_RAD_PRIME(jval,j)* &
          & (1.0_JPRB + 1.0E-6_JPRB*P_REFRAC2(jval,j)) + &
          & 1.0E-6_JPRB*P_RAD(jval,j)*P_REFRAC2_PRIME(jval,j)
   
        jval = jval - 1
       
       
     ENDDO
       
  ENDDO
  
  
  
  

ENDDO

IF (LHOOK) CALL DR_HOOK('GPSCALC_NR2DTL',1,ZHOOK_HANDLE)

END SUBROUTINE gpscalc_nr2dtl

