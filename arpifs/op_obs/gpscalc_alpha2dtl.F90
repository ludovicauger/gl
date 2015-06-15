SUBROUTINE GPSCALC_ALPHA2DTL(KOBS,   & ! no.of observations
                           & klev,   & ! no. of vertical levels
                           & khoriz, & ! no. of horizontal layers  ODD
                           & pdsep,   & ! the angular spacing 
                           & pa,      & ! impact parameter values
                           & prefrac, & ! refractivity
                           & prefrac_prime, &
                           & pradius, & ! radius values
                           & pradius_prime, &
                           & pnr,     & ! nr product
                           & pnr_prime, &
                           & pa_path_prime, & ! the impact params at end points
                           & palpha_prime)    ! 2d bending angles. 


!**** *gpscalc_alpha2dtl* - part of the GPSRO observation operator.

!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.  

!     PURPOSE
!     -------
!     It evaluates the bending angle integral for each impact parameter

!**   INTERFACE
!     ---------

!     CALL gpscalc_alpha2dtl()    

!     WHERE 

!     gpscalc_alpha2dtl is called from gpsro_2dtl

!**   METHOD
!     ------
!     1) calculate the exponential decay of refractivity with nr between model levels
!     2) evaluates the bending angle integral for each impact parameter

!**   EXTERNALS
!     ---------
!     1) fcserf calculates the Gaussian error function

!**   MODIFICATIONS
!     -------------
!     Sean Healy      2004/10/26 : Original
!     -------------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMANCS  , ONLY : RMDI 
USE YOMCST   , ONLY : RPI

IMPLICIT NONE

! subroutine args. 

INTEGER(KIND=JPIM), INTENT(IN)  :: KOBS           ! size of ob. vector
INTEGER(KIND=JPIM), INTENT(IN)  :: KLEV           ! no. of refractivity levels
INTEGER(KIND=JPIM), INTENT(IN)  :: KHORIZ         ! no. of horizontal locations
REAL(KIND=JPRB),    INTENT(IN)  :: PDSEP           ! angular spacing of grid
REAL(KIND=JPRB),    INTENT(IN)  :: PA(KOBS)        ! impact parameter - NOW assumed to be on pressure levels
REAL(KIND=JPRB),    INTENT(IN)  :: PREFRAC(KLEV,KHORIZ)   ! refractivity values on levels
REAL(KIND=JPRB),    INTENT(IN)  :: PREFRAC_PRIME(KLEV,KHORIZ)   ! refractivity values on levels
REAL(KIND=JPRB),    INTENT(IN)  :: PRADIUS(KLEV,KHORIZ)   ! radius values
REAL(KIND=JPRB),    INTENT(IN)  :: PRADIUS_PRIME(KLEV,KHORIZ)   ! radius values
REAL(KIND=JPRB),    INTENT(IN)  :: PNR(KLEV,KHORIZ)       ! index * radius product
REAL(KIND=JPRB),    INTENT(IN)  :: PNR_PRIME(KLEV,KHORIZ)       ! index * radius product
REAL(KIND=JPRB),    INTENT(OUT) :: PA_PATH_PRIME(KOBS,2)        
REAL(KIND=JPRB),    INTENT(OUT) :: PALPHA_PRIME(KOBS) ! 2d bending angles 

       

! local variables


INTEGER(KIND=JPIM) :: I,IN,IBOT,JBOT,IKBOT,ISIDE,IK,IKP1
INTEGER(KIND=JPIM) :: ICEN
REAL(KIND=JPRB) :: ZKVAL
REAL(KIND=JPRB) :: ZKVAL_PRIME
REAL(KIND=JPRB) :: ZROOT_HALFPI
REAL(KIND=JPRB) :: ZTUP,ZTLOW
REAL(KIND=JPRB) :: ZTUP_PRIME,ZTLOW_PRIME
REAL(KIND=JPRB) :: FCSERF,ZDIFF_ERF
REAL(KIND=JPRB) :: ZDIFF_ERF_PRIME
REAL(KIND=JPRB) :: ZDALPHA
REAL(KIND=JPRB) :: ZDALPHA_PRIME
REAL(KIND=JPRB) :: ZDTHI,ZTHI_UP,ZTHI_LOW
REAL(KIND=JPRB) :: ZDTHI_PRIME,ZTHI_UP_PRIME,ZTHI_LOW_PRIME
REAL(KIND=JPRB) :: ZRAD
REAL(KIND=JPRB) :: ZRAD_PRIME
REAL(KIND=JPRB) :: ZSINTHI,ZRAD_OVER_SINTHI
REAL(KIND=JPRB) :: ZSINTHI_PRIME,ZRAD_OVER_SINTHI_PRIME
REAL(KIND=JPRB) :: ZAVAR
REAL(KIND=JPRB) :: ZAVAR_PRIME
REAL(KIND=JPRB) :: ZHWT1,ZHWT2
REAL(KIND=JPRB) :: ZHWT1_PRIME,ZHWT2_PRIME
REAL(KIND=JPRB) :: ZDN_DTHETA
REAL(KIND=JPRB) :: ZDN_DTHETA_PRIME
REAL(KIND=JPRB) :: ZALPHA_HALF(2)
REAL(KIND=JPRB) :: ZALPHA_HALF_PRIME(2)
REAL(KIND=JPRB) :: ZTHETA,ZDTHETA,ZTHETA_TAN,ZTHETA_MIN,ZTHETA_MAX
REAL(KIND=JPRB) :: ZTHETA_PRIME,ZDTHETA_PRIME
REAL(KIND=JPRB) :: ZREF_LOW,ZREF_UP
REAL(KIND=JPRB) :: ZREF_LOW_PRIME,ZREF_UP_PRIME
REAL(KIND=JPRB) :: ZNR_LOW,ZNR_UP 
REAL(KIND=JPRB) :: ZNR_LOW_PRIME,ZNR_UP_PRIME
REAL(KIND=JPRB) :: ZA_PATH(KOBS,2)        
REAL(KIND=JPRB) :: ZALPHA(KOBS) ! 2d bending angles 
REAL(KIND=JPRB) :: ZDS,ZDS_PRIME
REAL(KIND=JPRB) :: ZERF_UP_PRIME,ZERF_LOW_PRIME
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcserf_tl.intfb.h"

IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHA2DTL',0,ZHOOK_HANDLE)



! the central profile kcen


ICEN = KHORIZ/2 + 1
ZTHETA_TAN = REAL(ICEN-1)*PDSEP 
ZTHETA_MIN = -ZTHETA_TAN
ZTHETA_MAX =  ZTHETA_TAN


! cannot integrate through super refracting layer



JBOT = 1

DO IN = 1,KHORIZ

  DO

    IF ((PREFRAC(JBOT,IN) > 0.0_JPRB .AND. PNR(JBOT,IN) > 0.0_JPRB) .OR. &
    &JBOT == KLEV) EXIT
  
    JBOT = JBOT + 1

  ENDDO

ENDDO

DO IN = 1,KHORIZ

   IKBOT = KLEV

   DO I=KLEV,JBOT+1,-1

      IF (PNR(IKBOT,IN) < PNR(IKBOT-1,IN)) EXIT 

      IKBOT = IKBOT - 1

   ENDDO
 
   JBOT = MAX(JBOT,IKBOT)

ENDDO


! set the outputs to missing


ZALPHA(:)=RMDI
PALPHA_PRIME(:) = 0.0_JPRB
ZA_PATH(:,:)= RMDI
PA_PATH_PRIME(:,:)=0.0_JPRB


! now calculate the bending angles


ZROOT_HALFPI = SQRT(0.5_JPRB*RPI)

DO IN=1,KOBS

   IF (PA(IN) < PNR(JBOT,ICEN) .OR. PA(IN) > PNR(KLEV,ICEN)) CYCLE  

   IBOT = JBOT

   DO 

      IF (PA(IN) < PNR(IBOT+1,ICEN)) EXIT   !

      IBOT=IBOT+1

   ENDDO
  

!  initialise bending angle value   

   ZALPHA_HALF(:) = 0.0_JPRB
   ZALPHA_HALF_PRIME(:) = 0.0_JPRB

   DO ISIDE = 1,2 
    
      ZAVAR = PA(IN) 
      ZAVAR_PRIME = 0.0_JPRB
      
      ZTHETA = 0.0_JPRB
      ZTHETA_PRIME = 0.0_JPRB
      
      ZTHI_LOW = 0.5_JPRB*RPI
      ZTHI_LOW_PRIME = 0.0_JPRB
      
      
      DO I = IBOT, KLEV-1
      
         IF (I == IBOT) THEN

            IK=ICEN 

            ZNR_LOW = ZAVAR
            ZNR_LOW_PRIME = ZAVAR_PRIME
     
            ZNR_UP  = PNR(I+1,IK)
            ZNR_UP_PRIME = PNR_PRIME(I+1,IK)

! refractivity at tangent point   

            ZKVAL=LOG(PREFRAC(I,IK)/PREFRAC(I+1,IK))/ &
             &  MAX(1.0_JPRB,(PNR(I+1,IK)-PNR(I,IK)))
            ZKVAL = MAX(1.0E-6_JPRB,ZKVAL)
            ZKVAL_PRIME = 0.0_JPRB
            IF (ZKVAL > 1.0E-6_JPRB) &
             &  ZKVAL_PRIME = ((ZKVAL*(PNR_PRIME(I,IK)-PNR_PRIME(I+1,IK))) + &
             &  (PREFRAC_PRIME(I,IK)/PREFRAC(I,IK)-              &
             &  PREFRAC_PRIME(I+1,IK)/PREFRAC(I+1,IK)))/        &
             &  MAX(1.0_JPRB,(PNR(I+1,IK)-PNR(I,IK)))


            ZREF_LOW = PREFRAC(I,IK)*EXP(-ZKVAL*(ZAVAR-PNR(I,IK)))
    
            ZREF_LOW_PRIME = ZREF_LOW*               &
             &  (PREFRAC_PRIME(I,IK)/PREFRAC(I,IK) -  &
             &  ZKVAL_PRIME*(ZAVAR-PNR(I,IK)) + &
             &  ZKVAL*(PNR_PRIME(I,IK)-ZAVAR_PRIME))     ! new bit

    
 
            ZREF_UP  = PREFRAC(I+1,IK)
            ZREF_UP_PRIME = PREFRAC_PRIME(I+1,IK)

            ZTLOW = 0.0_JPRB
            ZTLOW_PRIME = 0.0_JPRB

            ZTUP = SQRT(ZKVAL*(ZNR_UP-ZAVAR))
            ZTUP_PRIME = 0.5_JPRB*(ZKVAL_PRIME*(ZNR_UP -ZAVAR) + &
             &  ZKVAL*(ZNR_UP_PRIME-ZAVAR_PRIME))/ZTUP   ! new bit


! calculate the horizontal gradient - for the impact parameter change

   
            IF (ISIDE == 1) THEN  ! LEO side 
    
              ZDN_DTHETA = 0.5E-6_JPRB*(PREFRAC(I,IK+1) + PREFRAC(I+1,IK+1) - &
               &  PREFRAC(I,IK)   - PREFRAC(I+1,IK))/PDSEP
   
              ZDN_DTHETA_PRIME = &
               &  0.5E-6_JPRB*(PREFRAC_PRIME(I,IK+1) + PREFRAC_PRIME(I+1,IK+1) - &
               &  PREFRAC_PRIME(I,IK)   - PREFRAC_PRIME(I+1,IK))/PDSEP
 
 
            ELSE 
   
              ZDN_DTHETA = 0.5E-6_JPRB*(PREFRAC(I,IK)   + PREFRAC(I+1,IK) - &
               &  PREFRAC(I,IK-1) - PREFRAC(I+1,IK-1))/PDSEP
 
              ZDN_DTHETA_PRIME = &
               &  0.5E-6_JPRB*(PREFRAC_PRIME(I,IK)   + PREFRAC_PRIME(I+1,IK) - &
               &  PREFRAC_PRIME(I,IK-1) - PREFRAC_PRIME(I+1,IK-1))/PDSEP
 

            ENDIF 
    
      
         ELSE


! not the first level

 
 
            IK=INT((ZTHETA + ZTHETA_TAN)/PDSEP)+1
            IK = MIN(MAX(1,IK),KHORIZ-1)
            IKP1 = IK+1
       
! horizontal weighting factor      
       
            ZHWT1 = (REAL(IK)*PDSEP - (ZTHETA+ZTHETA_TAN))/PDSEP
            ZHWT1 = MAX(MIN(1.0_JPRB,ZHWT1),0.0_JPRB)
   
            IF (ZHWT1 > 0.0_JPRB .AND. ZHWT1 < 1.0_JPRB) THEN
  
               ZHWT1_PRIME = - ZTHETA_PRIME/PDSEP

            ELSE
    
               ZHWT1_PRIME = 0.0_JPRB
       
            ENDIF        
       
        
            ZHWT2 = 1.0_JPRB - ZHWT1
            ZHWT2_PRIME = - ZHWT1_PRIME
   
   
!  interpolated nr value
               
            ZNR_LOW = ZHWT1*PNR(I,IK) + ZHWT2*PNR(I,IKP1)
            ZNR_LOW_PRIME = ZHWT1_PRIME*PNR(I,IK) + &
             &  ZHWT1*PNR_PRIME(I,IK) + &
             &  ZHWT2_PRIME*PNR(I,IKP1) + &
             &  ZHWT2*PNR_PRIME(I,IKP1) 
    
    
            ZNR_UP  = ZHWT1*PNR(I+1,IK) + ZHWT2*PNR(I+1,IKP1)
            ZNR_UP_PRIME = ZHWT1_PRIME*PNR(I+1,IK) + &
             &  ZHWT1*PNR_PRIME(I+1,IK) + &
             &  ZHWT2_PRIME*PNR(I+1,IKP1) + &
             &  ZHWT2*PNR_PRIME(I+1,IKP1)
 

! intepolated refractivity value
       
            ZREF_LOW = ZHWT1*PREFRAC(I,IK) + ZHWT2*PREFRAC(I,IKP1)
            ZREF_LOW_PRIME = ZHWT1_PRIME*PREFRAC(I,IK) + &
             &  ZHWT1*PREFRAC_PRIME(I,IK) + &
             &  ZHWT2_PRIME*PREFRAC(I,IKP1) + &
             &  ZHWT2*PREFRAC_PRIME(I,IKP1)
    
    
    
            ZREF_UP  = ZHWT1*PREFRAC(I+1,IK) + ZHWT2*PREFRAC(I+1,IKP1)
            ZREF_UP_PRIME = ZHWT1_PRIME*PREFRAC(I+1,IK) + &
             &  ZHWT1*PREFRAC_PRIME(I+1,IK) + &
             &  ZHWT2_PRIME*PREFRAC(I+1,IKP1) + &
             &  ZHWT2*PREFRAC_PRIME(I+1,IKP1)


            ZKVAL = LOG(ZREF_LOW/ZREF_UP)/MAX(1.0_JPRB,(ZNR_UP-ZNR_LOW))
            ZKVAL = MAX(1.0E-6_JPRB,ZKVAL)
    
    
            ZKVAL_PRIME = 0.0_JPRB
            IF (ZKVAL > 1.0E-6_JPRB) &
             & ZKVAL_PRIME = ((ZKVAL*(ZNR_LOW_PRIME-ZNR_UP_PRIME)) + &
             &  (ZREF_LOW_PRIME/ZREF_LOW-              &
             &   ZREF_UP_PRIME/ZREF_UP))/        &
             &   MAX(1.0_JPRB,(ZNR_UP-ZNR_LOW))
   
            ZTLOW = 0.0_JPRB
            ZTLOW_PRIME = 0.0_JPRB
     
            IF (ZNR_LOW > ZAVAR) ZTLOW = SQRT(ZKVAL*(ZNR_LOW-ZAVAR))
            IF (ZNR_LOW > ZAVAR ) &
             &  ZTLOW_PRIME = 0.5_JPRB*(ZKVAL_PRIME*(ZNR_LOW-ZAVAR) + &
             &  ZKVAL*(ZNR_LOW_PRIME-ZAVAR_PRIME))/ZTLOW     
    
            ZTUP = 0.0_JPRB
            ZTUP_PRIME = 0.0_JPRB
 
            IF (ZNR_UP > ZAVAR) ZTUP = SQRT(ZKVAL*(ZNR_UP-ZAVAR))
            IF (ZNR_UP > ZAVAR) &
             &  ZTUP_PRIME = 0.5_JPRB*(ZKVAL_PRIME*(ZNR_UP -ZAVAR) + &
             &  ZKVAL*(ZNR_UP_PRIME-ZAVAR_PRIME))/ZTUP   ! new bit


! calculate the horizontal gradient - for the impact parameter change

    
            ZDN_DTHETA = 0.0_JPRB
            ZDN_DTHETA_PRIME = 0.0_JPRB
    
            IF (ZTHETA > ZTHETA_MIN .AND. ZTHETA < ZTHETA_MAX) THEN
    
               ZDN_DTHETA = 0.5E-6_JPRB*(PREFRAC(I,IKP1)  + PREFRAC(I+1,IKP1) - &
                &  PREFRAC(I,IK)    - PREFRAC(I+1,IK))/PDSEP

               ZDN_DTHETA_PRIME = 0.5E-6_JPRB*&
                &  (PREFRAC_PRIME(I,IKP1)  + PREFRAC_PRIME(I+1,IKP1) - &
                &  PREFRAC_PRIME(I,IK)    - PREFRAC_PRIME(I+1,IK))/PDSEP
 

            ENDIF  


         ENDIF

       

! the bending over the element of path 


         IF (I == KLEV-1) THEN 

! this will handle the extrapolation above the model top

           ZDIFF_ERF = 1.0_JPRB - FCSERF(ZTLOW)  

           CALL FCSERF_TL(ZTLOW,ZTLOW_PRIME,ZERF_LOW_PRIME)

           ZDIFF_ERF_PRIME = - ZERF_LOW_PRIME 

         ELSE    

           ZDIFF_ERF = FCSERF(ZTUP) - FCSERF(ZTLOW)
     
           CALL FCSERF_TL(ZTUP,ZTUP_PRIME,ZERF_UP_PRIME) 
           CALL FCSERF_TL(ZTLOW,ZTLOW_PRIME,ZERF_LOW_PRIME)
           ZDIFF_ERF_PRIME = ZERF_UP_PRIME - ZERF_LOW_PRIME
    
         ENDIF 
 
 
         ZDALPHA = 1.0E-6_JPRB*ZROOT_HALFPI*SQRT(ZAVAR*ZKVAL)* &
          &  ZREF_LOW*EXP(ZKVAL*(ZNR_LOW-ZAVAR))*ZDIFF_ERF
  
         ZDALPHA_PRIME = ZDALPHA*(  &
          &  ZREF_LOW_PRIME/MAX(1.0E-10_JPRB,ZREF_LOW)  + &
          &  ZDIFF_ERF_PRIME/MAX(1.0E-10_JPRB,ZDIFF_ERF) + &
          &  (0.5_JPRB/ZAVAR - ZKVAL)*ZAVAR_PRIME + &
          &  (ZNR_LOW -ZAVAR + 0.5_JPRB/ZKVAL)*ZKVAL_PRIME + &
          &  ZKVAL*ZNR_LOW_PRIME ) 



! total bending angle on current side


         ZALPHA_HALF(ISIDE) = ZALPHA_HALF(ISIDE) + ZDALPHA

         ZALPHA_HALF_PRIME(ISIDE) = &
          &  ZALPHA_HALF_PRIME(ISIDE) + ZDALPHA_PRIME


! change in angle made with local radius vector


   
         ZTHI_UP  = ASIN(MIN(1.0_JPRB,ZAVAR/ZNR_UP))
         ZTHI_UP_PRIME = 0.0_JPRB
 
         IF (ZAVAR < ZNR_UP) ZTHI_UP_PRIME = &
          &  ZAVAR_PRIME/SQRT(ZNR_UP**2 - ZAVAR**2) -  &                ! new line
          &  zavar/(znr_up*SQRT(znr_up**2 - zavar**2))*znr_up_prime

    
         ZDTHI = ZTHI_UP - ZTHI_LOW
 
         ZDTHI_PRIME = ZTHI_UP_PRIME - ZTHI_LOW_PRIME

! For next calculation 
 
         ZTHI_LOW = ZTHI_UP
         ZTHI_LOW_PRIME = ZTHI_UP_PRIME
 

! change in angular position in plane

        
         ZDTHETA = ZDALPHA - ZDTHI ! (dthi is always -ve, )
         ZDTHETA_PRIME = ZDALPHA_PRIME - ZDTHI_PRIME
 
! radius and sinthi value used for path-length calculation, ds = rad_over_sinthi*dtheta.

                           
         ZRAD    = 0.5_JPRB*(PRADIUS(I,IK)+PRADIUS(I+1,IK))
         ZRAD_PRIME = 0.5_JPRB*(PRADIUS_PRIME(I,IK)+PRADIUS_PRIME(I+1,IK))

         ZSINTHI = 0.5_JPRB*ZAVAR*(1.0_JPRB/PNR(I,IK) + 1.0_JPRB/PNR(I+1,IK)) 
         ZSINTHI_PRIME = ZSINTHI/ZAVAR*ZAVAR_PRIME - &
          &  0.5_JPRB*ZAVAR*(1.0_JPRB/PNR(I,IK)**2*PNR_PRIME(I,IK) + &
          &  1.0_JPRB/PNR(I+1,IK)**2*PNR_PRIME(I+1,IK))
 
         ZRAD_OVER_SINTHI = ZRAD/ZSINTHI
 
         ZRAD_OVER_SINTHI_PRIME = ZRAD_PRIME/ZSINTHI - &
          &  ZRAD_OVER_SINTHI/ZSINTHI * ZSINTHI_PRIME

! element of path 
 
         ZDS = ZRAD_OVER_SINTHI*ZDTHETA
          

         ZDS_PRIME = ZRAD_OVER_SINTHI*ZDTHETA_PRIME + &
          &  ZDTHETA*ZRAD_OVER_SINTHI_PRIME
        


         IF (ISIDE == 1) THEN
    
           ZTHETA = ZTHETA + ZDTHETA    ! LEO satellite side

           ZTHETA = MIN(ZTHETA,ZTHETA_MAX)

           IF (ZTHETA < ZTHETA_MAX) THEN
     
             ZTHETA_PRIME = ZTHETA_PRIME + ZDTHETA_PRIME

           ELSE
     
             ZTHETA_PRIME = 0.0_JPRB
 
           ENDIF 
     
     
           ZAVAR = ZAVAR + ZDN_DTHETA*ZDS

           ZAVAR_PRIME = ZAVAR_PRIME + &
            &  ZDN_DTHETA_PRIME*ZDS + &
            &  ZDN_DTHETA*ZDS_PRIME
  
         ELSE
    
           ZTHETA = ZTHETA - ZDTHETA ! back towards the GPS transmitter

           ZTHETA = MAX(ZTHETA,ZTHETA_MIN)
     
           IF (ZTHETA > ZTHETA_MIN) THEN
     
             ZTHETA_PRIME = ZTHETA_PRIME - ZDTHETA_PRIME

           ELSE
     
             ZTHETA_PRIME = 0.0_JPRB
 
           ENDIF 
         

           ZAVAR = ZAVAR - ZDN_DTHETA*ZDS
     
           ZAVAR_PRIME = ZAVAR_PRIME - &
            &  ZDN_DTHETA_PRIME*ZDS - &
            &  ZDN_DTHETA*ZDS_PRIME
  
     
         ENDIF 

      ENDDO  ! i the layers
 
      ZA_PATH(IN,ISIDE) = ZAVAR

      PA_PATH_PRIME(IN,ISIDE) = ZAVAR_PRIME
         

   ENDDO ! iside

! total bending angle

   ZALPHA(IN) = ZALPHA_HALF(1) + ZALPHA_HALF(2)   
   
! perturbed b.a.    
   
   PALPHA_PRIME(IN) = ZALPHA_HALF_PRIME(1) + ZALPHA_HALF_PRIME(2)
    

ENDDO ! all the observations


IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHA2DTL',1,ZHOOK_HANDLE)


END SUBROUTINE GPSCALC_ALPHA2DTL
