SUBROUTINE GPSCALC_ALPHA2DAD(KOBS,        & ! no.of observations
                          &  klev,        & ! no. of vertical levels
                          &  khoriz,      & ! no. of horizontal layers  ODD
                          &  pdsep,       & ! the angular spacing 
                          &  pa,          & ! impact parameter values
                          &  prefrac,     & ! refractivity
                          &  prefrac_hat, &
                          &  pradius,     & ! radius values
                          &  pradius_hat, &
                          &  pnr,         & ! nr product
                          &  pnr_hat,     &
                          &  pa_path_hat, & ! the impact params at end points
                          &  palpha_hat)    ! 2d bending angles. 

!**** *gpscalc_alpha2dad* - part of the GPSRO observation operator.

!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine.  

!     PURPOSE
!     -------
!     It evaluates the bending angle integral for each impact parameter

!**   INTERFACE
!     ---------

!     CALL gpscalc_alpha2dad(...)    

!     WHERE 

!     gpscalc_alpha2dad is called from gpsro_2dad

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

USE YOMCST   , ONLY : RPI


IMPLICIT NONE


! subroutine args. 


INTEGER(KIND=JPIM), INTENT(IN)  :: KOBS           ! size of ob. vector
INTEGER(KIND=JPIM), INTENT(IN)  :: KLEV           ! no. of refractivity levels
INTEGER(KIND=JPIM), INTENT(IN)  :: KHORIZ         ! no. of horizontal locations
REAL(KIND=JPRB),    INTENT(IN)  :: PDSEP           ! angular spacing of grid
REAL(KIND=JPRB),    INTENT(IN)  :: PA(KOBS)        ! impact parameter - NOW assumed to be on pressure levels
REAL(KIND=JPRB),    INTENT(IN)  :: PREFRAC(KLEV,KHORIZ)   ! refractivity values on levels
REAL(KIND=JPRB),    INTENT(INOUT)  :: PREFRAC_HAT(KLEV,KHORIZ)   ! refractivity values on levels
REAL(KIND=JPRB),    INTENT(IN)  :: PRADIUS(KLEV,KHORIZ)   ! radius values
REAL(KIND=JPRB),    INTENT(INOUT)  :: PRADIUS_HAT(KLEV,KHORIZ)   ! radius values
REAL(KIND=JPRB),    INTENT(IN)  :: PNR(KLEV,KHORIZ)       ! index * radius product
REAL(KIND=JPRB),    INTENT(INOUT)  :: PNR_HAT(KLEV,KHORIZ)       ! index * radius product
REAL(KIND=JPRB),    INTENT(INOUT) :: PA_PATH_HAT(KOBS,2)        
REAL(KIND=JPRB),    INTENT(INOUT) :: PALPHA_HAT(KOBS) ! 2d bending angles 

       

! local variables


INTEGER(KIND=JPIM) :: I,IN,IBOT,JBOT,IKBOT,ISIDE,IK,IKP1
INTEGER(KIND=JPIM) :: ICEN
REAL(KIND=JPRB) :: ZKVAL(KLEV-1)
REAL(KIND=JPRB) :: ZKVAL_HAT
REAL(KIND=JPRB) :: ZROOT_HALFPI
REAL(KIND=JPRB) :: ZTUP(KLEV-1),ZTLOW(KLEV-1)
REAL(KIND=JPRB) :: ZTUP_HAT,ZTLOW_HAT
REAL(KIND=JPRB) :: FCSERF,ZDIFF_ERF(KLEV-1)
REAL(KIND=JPRB) :: ZDIFF_ERF_HAT
REAL(KIND=JPRB) :: ZDALPHA(KLEV-1)
REAL(KIND=JPRB) :: ZDALPHA_HAT
REAL(KIND=JPRB) :: ZDTHI,ZTHI_UP(KLEV-1),ZTHI_LOW(KLEV)
REAL(KIND=JPRB) :: ZDTHI_HAT,ZTHI_UP_HAT,ZTHI_LOW_HAT
REAL(KIND=JPRB) :: ZRAD(KLEV-1)
REAL(KIND=JPRB) :: ZRAD_HAT
REAL(KIND=JPRB) :: ZSINTHI(KLEV-1),ZRAD_OVER_SINTHI(KLEV-1)
REAL(KIND=JPRB) :: ZSINTHI_HAT,ZRAD_OVER_SINTHI_HAT
REAL(KIND=JPRB) :: ZAVAR(KLEV)
REAL(KIND=JPRB) :: ZAVAR_HAT
REAL(KIND=JPRB) :: ZHWT1(KLEV-1),ZHWT2(KLEV-1)
REAL(KIND=JPRB) :: ZHWT1_HAT,ZHWT2_HAT
REAL(KIND=JPRB) :: ZDN_DTHETA(KLEV-1)
REAL(KIND=JPRB) :: ZDN_DTHETA_HAT
REAL(KIND=JPRB) :: ZALPHA_HALF(2)
REAL(KIND=JPRB) :: ZALPHA_HALF_HAT(2)
REAL(KIND=JPRB) :: ZTHETA(KLEV),ZDTHETA(KLEV-1),ZTHETA_TAN,ZTHETA_MIN,ZTHETA_MAX
REAL(KIND=JPRB) :: ZTHETA_HAT,ZDTHETA_HAT
REAL(KIND=JPRB) :: ZREF_LOW(KLEV-1),ZREF_UP(KLEV-1)
REAL(KIND=JPRB) :: ZREF_LOW_HAT,ZREF_UP_HAT
REAL(KIND=JPRB) :: ZNR_LOW(KLEV-1),ZNR_UP(KLEV-1) 
REAL(KIND=JPRB) :: ZNR_LOW_HAT,ZNR_UP_HAT
REAL(KIND=JPRB) :: ZALPHA(KOBS) ! 2d bending angles 
REAL(KIND=JPRB) :: ZDS(KLEV-1),ZDS_HAT
REAL(KIND=JPRB) :: ZERF_UP_HAT,ZERF_LOW_HAT
REAL(KIND=JPRB) :: ZHOOK_HANDLE


#include "fcserf_ad.intfb.h"

IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHA2DAD',0,ZHOOK_HANDLE)



! the central profile icen


ZALPHA(:) = 0.0_JPRB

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



! initialise local adjoint variables



ZALPHA_HALF_HAT(:) = 0.0_JPRB
ZDALPHA_HAT = 0.0_JPRB
ZDTHETA_HAT = 0.0_JPRB
ZTHETA_HAT = 0.0_JPRB
ZREF_LOW_HAT = 0.0_JPRB
ZREF_UP_HAT = 0.0_JPRB
ZNR_UP_HAT = 0.0_JPRB
ZNR_LOW_HAT = 0.0_JPRB
ZTUP_HAT = 0.0_JPRB
ZTLOW_HAT = 0.0_JPRB
ZAVAR_HAT = 0.0_JPRB
ZKVAL_HAT = 0.0_JPRB
ZDS_HAT = 0.0_JPRB
ZDN_DTHETA_HAT = 0.0_JPRB
ZSINTHI_HAT = 0.0_JPRB
ZRAD_HAT = 0.0_JPRB
ZRAD_OVER_SINTHI_HAT = 0.0_JPRB
ZHWT1_HAT = 0.0_JPRB
ZHWT2_HAT = 0.0_JPRB
ZDIFF_ERF_HAT = 0.0_JPRB
ZTHI_UP_HAT = 0.0_JPRB
ZTHI_LOW_HAT = 0.0_JPRB
ZERF_UP_HAT = 0.0_JPRB
ZERF_LOW_HAT = 0.0_JPRB
ZDTHI_HAT = 0.0_JPRB



! now calculate the bending angles


ZROOT_HALFPI = SQRT(0.5_JPRB*RPI)

DO IN=KOBS,1,-1

   IF (PA(IN) < PNR(JBOT,ICEN) .OR. PA(IN) > PNR(KLEV,ICEN)) CYCLE  

   IBOT = JBOT

   DO 

      IF (PA(IN) < PNR(IBOT+1,ICEN)) EXIT   !

      IBOT=IBOT+1

   ENDDO
 

!  initialise bending angle value   

   ZALPHA_HALF_HAT(1) = ZALPHA_HALF_HAT(1) + PALPHA_HAT(IN)
   ZALPHA_HALF_HAT(2) = ZALPHA_HALF_HAT(2) + PALPHA_HAT(IN)
   PALPHA_HAT(IN) = 0.0_JPRB
   

! Forwrad bit
  
  
   DO ISIDE = 2,1,-1 
    
            
      ZAVAR(IBOT) = PA(IN)      
      ZTHETA(IBOT) = 0.0_JPRB
      ZTHI_LOW(IBOT) = 0.5_JPRB*RPI
      ZHWT1(:) = 0.0_JPRB
      ZHWT2(:) = 0.0_JPRB
            
      DO I = IBOT, KLEV-1
     
         IF (I == IBOT) THEN

            IK=ICEN 

            ZNR_LOW(I) = ZAVAR(I)
            ZNR_UP(I)  = PNR(I+1,IK)

! refractivity at tangent point   

            ZKVAL(I)=LOG(PREFRAC(I,IK)/PREFRAC(I+1,IK))/(PNR(I+1,IK)-PNR(I,IK))
            ZKVAL(I) = MAX(1.0E-6_JPRB,ZKVAL(I))

            ZREF_LOW(I) = PREFRAC(I,IK)*EXP(-ZKVAL(I)*(ZAVAR(I)-PNR(I,IK)))
    
            ZREF_UP(I)  = PREFRAC(I+1,IK)

            ZTLOW(I) = 0.0_JPRB
            ZTUP(I) = SQRT(ZKVAL(I)*(ZNR_UP(I)-ZAVAR(I)))


! calculate the horizontal gradient - for the impact parameter change

   
            IF (ISIDE == 1) THEN  ! LEO side 
   
              ZDN_DTHETA(I) = 0.5E-6_JPRB*(PREFRAC(I,IK+1) + PREFRAC(I+1,IK+1) - &
               &  PREFRAC(I,IK)   - PREFRAC(I+1,IK))/PDSEP
   
            ELSE 
  
              ZDN_DTHETA(I) = 0.5E-6_JPRB*(PREFRAC(I,IK)   + PREFRAC(I+1,IK) - &
               &  PREFRAC(I,IK-1) - PREFRAC(I+1,IK-1))/PDSEP
 
            ENDIF 
 
   
         ELSE


! not the first level


  
        IK=INT((ZTHETA(I) + ZTHETA_TAN)/PDSEP)+1
        IK = MIN(MAX(1,IK),KHORIZ-1)
        IKP1 = IK+1
       
! horizontal weighting factor       
       
        ZHWT1(I) = (REAL(IK)*PDSEP - (ZTHETA(I)+ZTHETA_TAN))/PDSEP
        ZHWT1(I) = MAX(MIN(1.0_JPRB,ZHWT1(I)),0.0_JPRB)
        ZHWT2(I) = 1.0_JPRB - ZHWT1(I)
   
!  interpolated nr value
               
        ZNR_LOW(I) = ZHWT1(I)*PNR(I,IK) + ZHWT2(I)*PNR(I,IKP1)
        ZNR_UP(I)  = ZHWT1(I)*PNR(I+1,IK) + ZHWT2(I)*PNR(I+1,IKP1)

! intepolated refractivity value
      
        ZREF_LOW(I) = ZHWT1(I)*PREFRAC(I,IK) + ZHWT2(I)*PREFRAC(I,IKP1)
        ZREF_UP(I)  = ZHWT1(I)*PREFRAC(I+1,IK) + ZHWT2(I)*PREFRAC(I+1,IKP1)

        ZKVAL(I) = LOG(ZREF_LOW(I)/ZREF_UP(I))/MAX(1.0_JPRB,(ZNR_UP(I)-ZNR_LOW(I)))
            ZKVAL(I) = MAX(1.0E-6_JPRB,ZKVAL(I))
 
            ZTLOW(I) = 0.0_JPRB
        IF (ZNR_LOW(I) > ZAVAR(I)) ZTLOW(I) = SQRT(ZKVAL(I)*(ZNR_LOW(I)-ZAVAR(I)))

          ZTUP(I) = 0.0_JPRB
          IF (ZNR_UP(I) > ZAVAR(I)) &
           &  ZTUP(I) = SQRT(ZKVAL(I)*(ZNR_UP(I)-ZAVAR(I)))



! calculate the horizontal gradient - for the impact parameter change

   
          ZDN_DTHETA(I) = 0.0_JPRB
    
    
          IF (ZTHETA(I) > ZTHETA_MIN .AND. ZTHETA(I) < ZTHETA_MAX) &
           &    ZDN_DTHETA(I) = 0.5E-6_JPRB*(PREFRAC(I,IKP1)  + PREFRAC(I+1,IKP1) - &
           &    PREFRAC(I,IK)    - PREFRAC(I+1,IK))/PDSEP



         ENDIF

        

! the bending over the element of path 


         IF (I == KLEV-1) THEN 

! this will handle the extrapolation above the model top

           ZDIFF_ERF(I) = 1.0_JPRB - FCSERF(ZTLOW(I))  
     
         ELSE    

           ZDIFF_ERF(I) = FCSERF(ZTUP(I)) - FCSERF(ZTLOW(I))
     
         ENDIF 

                   
         ZDALPHA(I) = 1.0E-6_JPRB*ZROOT_HALFPI*SQRT(ZAVAR(I)*ZKVAL(I))* &
          &  ZREF_LOW(I)*EXP(ZKVAL(I)*(ZNR_LOW(I)-ZAVAR(I)))*ZDIFF_ERF(I)


! testing
         ZALPHA(IN) = ZALPHA(IN) + ZDALPHA(I)

! total bending angle on current side


         ZALPHA_HALF(ISIDE) = ZALPHA_HALF(ISIDE) + ZDALPHA(I)

! change in angle made with local radius vector


         ZTHI_UP(I)  = ASIN(MIN(1.0_JPRB,ZAVAR(I)/ZNR_UP(I)))
    
         ZDTHI = ZTHI_UP(I) - ZTHI_LOW(I)
 

! For next calculation
 
         ZTHI_LOW(I+1) = ZTHI_UP(I)
 

! change in angular position in plane

        
         ZDTHETA(I) = ZDALPHA(I) - ZDTHI   ! (dthi is always -ve, )


! radius and sinthi value used for path-length calculation, ds = rad_over_sinthi*dtheta.

                          
         ZRAD(I)    = 0.5_JPRB*(PRADIUS(I,IK)+PRADIUS(I+1,IK))

         ZSINTHI(I) = 0.5_JPRB*ZAVAR(I)*(1.0_JPRB/PNR(I,IK) + 1.0_JPRB/PNR(I+1,IK))
 
         ZRAD_OVER_SINTHI(I) = ZRAD(I)/ZSINTHI(I)

! element of path

         ZDS(I) = ZRAD_OVER_SINTHI(I)*ZDTHETA(I)
 
         IF (ISIDE == 1) THEN
    
             ZTHETA(I+1) = ZTHETA(I) + ZDTHETA(I)    ! LEO satellite side

             ZTHETA(I+1) = MIN(ZTHETA(I+1),ZTHETA_MAX)
    
             ZAVAR(I+1) = ZAVAR(I) + ZDN_DTHETA(I)*ZDS(I)

         ELSE
    
             ZTHETA(I+1) = ZTHETA(I) - ZDTHETA(I)  ! back towards the GPS transmitter

             ZTHETA(I+1) = MAX(ZTHETA(I+1),ZTHETA_MIN)
    
             ZAVAR(I+1) = ZAVAR(I) - ZDN_DTHETA(I)*ZDS(I)
     
         ENDIF 
         

      ENDDO  ! i the layers
     
     
      ZAVAR_HAT = ZAVAR_HAT + PA_PATH_HAT(IN,ISIDE)
      PA_PATH_HAT(IN,ISIDE) = 0.0_JPRB    

      DO I = KLEV-1,IBOT,-1

      
         IF (ISIDE == 1) THEN
   

            IF (ZTHETA(I) < ZTHETA_MAX) THEN
    
              ZDTHETA_HAT = ZDTHETA_HAT + ZTHETA_HAT

              ZTHETA_HAT = ZTHETA_HAT
 

            ELSE
 
              ZTHETA_HAT = 0.0_JPRB
 
            ENDIF
     
     
            ZDN_DTHETA_HAT = ZDN_DTHETA_HAT + ZDS(I)*ZAVAR_HAT
            ZDS_HAT = ZDS_HAT + ZDN_DTHETA(I)*ZAVAR_HAT
            ZAVAR_HAT = ZAVAR_HAT
 
  
         ELSE
    
     
         IF (ZTHETA(I) > ZTHETA_MIN) THEN
     
            ZDTHETA_HAT = ZDTHETA_HAT - ZTHETA_HAT

            ZTHETA_HAT = ZTHETA_HAT 
      

         ELSE
     
            ZTHETA_HAT = 0.0_JPRB
 
         ENDIF 
 
         ZDN_DTHETA_HAT = ZDN_DTHETA_HAT - ZDS(I)*ZAVAR_HAT
         ZDS_HAT = ZDS_HAT - ZDN_DTHETA(I)*ZAVAR_HAT
         ZAVAR_HAT = ZAVAR_HAT
     
     
         ENDIF 

          
         ZDTHETA_HAT = ZDTHETA_HAT + ZRAD_OVER_SINTHI(I)*ZDS_HAT
         ZRAD_OVER_SINTHI_HAT = ZRAD_OVER_SINTHI_HAT + ZDTHETA(I)*ZDS_HAT
         ZDS_HAT = 0.0_JPRB  


         ZRAD_HAT = ZRAD_HAT + ZRAD_OVER_SINTHI_HAT/ZSINTHI(I)
         ZSINTHI_HAT = ZSINTHI_HAT - ZRAD_OVER_SINTHI(I)/ZSINTHI(I)* &
          &  ZRAD_OVER_SINTHI_HAT   
         ZRAD_OVER_SINTHI_HAT = 0.0_JPRB

! need to know k
 
 
         IF (I == IBOT) THEN
 
           IK = ICEN
    
         ELSE
 
           IK=INT((ZTHETA(I) + ZTHETA_TAN)/PDSEP)+1
           IK = MIN(MAX(1,IK),KHORIZ-1)
   
         ENDIF 
 
         IKP1 = IK+1

         ZAVAR_HAT = ZAVAR_HAT + ZSINTHI(I)/ZAVAR(I)*ZSINTHI_HAT
         PNR_HAT(I,IK) = PNR_HAT(I,IK) - 0.5_JPRB*ZAVAR(I)/PNR(I,IK)**2*ZSINTHI_HAT
         PNR_HAT(I+1,IK) = PNR_HAT(I+1,IK) - 0.5_JPRB*ZAVAR(I)/PNR(I+1,IK)**2*ZSINTHI_HAT
         ZSINTHI_HAT = 0.0_JPRB
      
      
         PRADIUS_HAT(I,IK) = PRADIUS_HAT(I,IK) + 0.5_JPRB*ZRAD_HAT
         PRADIUS_HAT(I+1,IK) = PRADIUS_HAT(I+1,IK) + 0.5_JPRB*ZRAD_HAT
         ZRAD_HAT = 0.0_JPRB  

         ZDALPHA_HAT = ZDALPHA_HAT + ZDTHETA_HAT
         ZDTHI_HAT = ZDTHI_HAT - ZDTHETA_HAT
         ZDTHETA_HAT = 0.0_JPRB

         ZTHI_UP_HAT = ZTHI_UP_HAT + ZTHI_LOW_HAT
         ZTHI_LOW_HAT = 0.0_JPRB
 
         ZTHI_UP_HAT = ZTHI_UP_HAT + ZDTHI_HAT
         ZTHI_LOW_HAT = ZTHI_LOW_HAT - ZDTHI_HAT
         ZDTHI_HAT = 0.0_JPRB 
 
         IF (ZAVAR(I) < ZNR_UP(I)) THEN
 
            ZAVAR_HAT = ZAVAR_HAT + &
             &  ZTHI_UP_HAT/SQRT(ZNR_UP(I)**2 - ZAVAR(I)**2)

            ZNR_UP_HAT = ZNR_UP_HAT - &
             &  ZAVAR(I)/(ZNR_UP(I)*SQRT(ZNR_UP(I)**2 - ZAVAR(I)**2))*ZTHI_UP_HAT

            ZTHI_UP_HAT = 0.0_JPRB


         ENDIF
         
         ZTHI_UP_HAT = 0.0_JPRB 
 
         ZDALPHA_HAT = ZDALPHA_HAT + ZALPHA_HALF_HAT(ISIDE)
         ZALPHA_HALF_HAT(ISIDE) = ZALPHA_HALF_HAT(ISIDE)
      
         ZREF_LOW_HAT = ZREF_LOW_HAT + &
          &  ZDALPHA(I)/MAX(1.0E-10_JPRB,ZREF_LOW(I))*ZDALPHA_HAT
       
         ZDIFF_ERF_HAT = ZDIFF_ERF_HAT+ &
          &  ZDALPHA(I)/MAX(1.0E-10_JPRB,ZDIFF_ERF(I))*ZDALPHA_HAT

         ZAVAR_HAT = ZAVAR_HAT + &
          &  ZDALPHA(I)*(0.5_JPRB/ZAVAR(I)-ZKVAL(I))*ZDALPHA_HAT

         ZKVAL_HAT = ZKVAL_HAT + &
          &  ZDALPHA(I)*(ZNR_LOW(I) -ZAVAR(I) + 0.5_JPRB/ZKVAL(I))*ZDALPHA_HAT


         ZNR_LOW_HAT = ZNR_LOW_HAT + ZDALPHA(I)*ZKVAL(I)*ZDALPHA_HAT
 
         ZDALPHA_HAT = 0.0_JPRB 
 
         IF (I == KLEV-1) THEN 
 
! this will handle the extrapolation above the model top
  
           ZERF_LOW_HAT = ZERF_LOW_HAT - ZDIFF_ERF_HAT
           ZDIFF_ERF_HAT = 0.0_JPRB 
     
           CALL FCSERF_AD(ZTLOW(I),ZTLOW_HAT,ZERF_LOW_HAT)    
 
         ELSE    

           ZERF_UP_HAT  = ZERF_UP_HAT + ZDIFF_ERF_HAT
           ZERF_LOW_HAT = ZERF_LOW_HAT - ZDIFF_ERF_HAT
           ZDIFF_ERF_HAT = 0.0_JPRB

           CALL FCSERF_AD(ZTUP(I),ZTUP_HAT,ZERF_UP_HAT)
           CALL FCSERF_AD(ZTLOW(I),ZTLOW_HAT,ZERF_LOW_HAT) 
 

         ENDIF 


         IF (I == IBOT) THEN

           IF (ISIDE == 1) THEN  ! LEO side 
    
             PREFRAC_HAT(I,IKP1) = PREFRAC_HAT(I,IKP1) + &
              &  0.5E-6_JPRB*ZDN_DTHETA_HAT/PDSEP

             PREFRAC_HAT(I+1,IKP1) = PREFRAC_HAT(I+1,IKP1) + &
              &  0.5E-6_JPRB*ZDN_DTHETA_HAT/PDSEP
 
             PREFRAC_HAT(I,IK) = PREFRAC_HAT(I,IK) - &
              &  0.5E-6_JPRB*ZDN_DTHETA_HAT/PDSEP

             PREFRAC_HAT(I+1,IK) = PREFRAC_HAT(I+1,IK) - &
              &  0.5E-6_JPRB*ZDN_DTHETA_HAT/PDSEP

             ZDN_DTHETA_HAT = 0.0_JPRB
    
 
           ELSE 
    
             PREFRAC_HAT(I,IK) = PREFRAC_HAT(I,IK) + &
              &  0.5E-6_JPRB*ZDN_DTHETA_HAT/PDSEP

             PREFRAC_HAT(I+1,IK) = PREFRAC_HAT(I+1,IK) + &
              &  0.5E-6_JPRB*ZDN_DTHETA_HAT/PDSEP
 
             PREFRAC_HAT(I,IK-1) = PREFRAC_HAT(I,IK-1) - &
              &  0.5E-6_JPRB*ZDN_DTHETA_HAT/PDSEP

             PREFRAC_HAT(I+1,IK-1) = PREFRAC_HAT(I+1,IK-1) - &
              &  0.5E-6_JPRB*ZDN_DTHETA_HAT/PDSEP

             ZDN_DTHETA_HAT = 0.0_JPRB   
   
 
  
           ENDIF 

 
           ZKVAL_HAT = ZKVAL_HAT + &
            &  0.5_JPRB*(ZNR_UP(I)-ZAVAR(I))/ZTUP(I)*ZTUP_HAT
      
           ZNR_UP_HAT = ZNR_UP_HAT + &
            &  0.5_JPRB*ZKVAL(I)/ZTUP(I)*ZTUP_HAT
  
           ZAVAR_HAT = ZAVAR_HAT - 0.5_JPRB*ZKVAL(I)/ZTUP(I)*ZTUP_HAT
       
           ZTUP_HAT = 0.0_JPRB
       
           ZTLOW_HAT = 0.0_JPRB
 
           PREFRAC_HAT(I+1,IK) = PREFRAC_HAT(I+1,IK) + ZREF_UP_HAT
           ZREF_UP_HAT = 0.0_JPRB
      
           PREFRAC_HAT(I,IK) = PREFRAC_HAT(I,IK) + &
            & ZREF_LOW(I)/PREFRAC(I,IK)*ZREF_LOW_HAT

           ZKVAL_HAT = ZKVAL_HAT - ZREF_LOW(I)*(ZAVAR(I)-PNR(I,IK))* &
            & ZREF_LOW_HAT

           PNR_HAT(I,IK) = PNR_HAT(I,IK)+ZREF_LOW(I)*ZKVAL(I)*ZREF_LOW_HAT
   
           ZAVAR_HAT = ZAVAR_HAT - ZREF_LOW(I)*ZKVAL(I)*ZREF_LOW_HAT
           ZREF_LOW_HAT = 0.0_JPRB
 

           IF (ZKVAL(I) > 1.0E-6_JPRB)  THEN 
                  
             PNR_HAT(I,IK) = PNR_HAT(I,IK) + &
              &  ZKVAL(I)/MAX(1.0_JPRB,(PNR(I+1,IK)-PNR(I,IK)))*ZKVAL_HAT
    
             PNR_HAT(I+1,IK) = PNR_HAT(I+1,IK) - &
              &  ZKVAL(I)/MAX(1.0_JPRB,(PNR(I+1,IK)-PNR(I,IK)))*ZKVAL_HAT
 
             PREFRAC_HAT(I,IK) = PREFRAC_HAT(I,IK) + &
              &  ZKVAL_HAT/(PREFRAC(I,IK)*MAX(1.0_JPRB,(PNR(I+1,IK)-PNR(I,IK))))
     
             PREFRAC_HAT(I+1,IK) = PREFRAC_HAT(I+1,IK) - &
              &  ZKVAL_HAT/(PREFRAC(I+1,IK)*MAX(1.0_JPRB,(PNR(I+1,IK)-PNR(I,IK))))
     
             ZKVAL_HAT = 0.0_JPRB
              

           ENDIF
    
           ZKVAL_HAT = 0.0_JPRB

           PNR_HAT(I+1,IK) = PNR_HAT(I+1,IK) + ZNR_UP_HAT
           ZNR_UP_HAT = 0.0_JPRB
    
           ZAVAR_HAT = ZAVAR_HAT + ZNR_LOW_HAT
           ZNR_LOW_HAT = 0.0_JPRB
 
 
         ELSE
 
           IF (ZTHETA(I) > ZTHETA_MIN .AND. ZTHETA(I) < ZTHETA_MAX) THEN
   
             PREFRAC_HAT(I,IKP1) = PREFRAC_HAT(I,IKP1) + &
              &  0.5E-6_JPRB*ZDN_DTHETA_HAT/PDSEP
     
             PREFRAC_HAT(I+1,IKP1) = PREFRAC_HAT(I+1,IKP1) + &
              &  0.5E-6_JPRB*ZDN_DTHETA_HAT/PDSEP
     
             PREFRAC_HAT(I,IK) = PREFRAC_HAT(I,IK) - &
              &  0.5E-6_JPRB*ZDN_DTHETA_HAT/PDSEP
 
             PREFRAC_HAT(I+1,IK) = PREFRAC_HAT(I+1,IK) - &
              &  0.5E-6_JPRB*ZDN_DTHETA_HAT/PDSEP

             ZDN_DTHETA_HAT = 0.0_JPRB

           ENDIF  

           ZDN_DTHETA_HAT = 0.0_JPRB 
 
           IF (ZNR_UP(I) > ZAVAR(I)) THEN
    
             ZKVAL_HAT = ZKVAL_HAT + &
              &  0.5_JPRB*(ZNR_UP(I)-ZAVAR(I))/ZTUP(I)*ZTUP_HAT
      
             ZNR_UP_HAT = ZNR_UP_HAT + &
              &  0.5_JPRB*ZKVAL(I)/ZTUP(I)*ZTUP_HAT
  
             ZAVAR_HAT = ZAVAR_HAT - 0.5_JPRB*ZKVAL(I)/ZTUP(I)*ZTUP_HAT
       
             ZTUP_HAT = 0.0_JPRB
 
           ENDIF 
    
           ZTUP_HAT = 0.0_JPRB
    
           IF (ZNR_LOW(I) > ZAVAR(I) ) THEN
    
             ZKVAL_HAT = ZKVAL_HAT + &
              &  0.5_JPRB*(ZNR_LOW(I)-ZAVAR(I))/ZTLOW(I)*ZTLOW_HAT
      
             ZNR_LOW_HAT = ZNR_LOW_HAT + &
              &  0.5_JPRB*ZKVAL(I)/ZTLOW(I)*ZTLOW_HAT
  
             ZAVAR_HAT = ZAVAR_HAT - 0.5_JPRB*ZKVAL(I)/ZTLOW(I)*ZTLOW_HAT
       
             ZTLOW_HAT = 0.0_JPRB
    

           ENDIF  
 
 
           ZTLOW_HAT =0.0_JPRB 
 
           IF (ZKVAL(I) > 1.0E-6_JPRB)  THEN
               
             ZNR_LOW_HAT = ZNR_LOW_HAT + &
              &  ZKVAL(I)/MAX(1.0_JPRB,(ZNR_UP(I)-ZNR_LOW(I)))*ZKVAL_HAT
     
             ZNR_UP_HAT = ZNR_UP_HAT - &
              &  ZKVAL(I)/MAX(1.0_JPRB,(ZNR_UP(I)-ZNR_LOW(I)))*ZKVAL_HAT
 
             ZREF_LOW_HAT = ZREF_LOW_HAT + &
              &  ZKVAL_HAT/(ZREF_LOW(I)*MAX(1.0_JPRB,(ZNR_UP(I)-ZNR_LOW(I))))
     
             ZREF_UP_HAT = ZREF_UP_HAT - &
              &  ZKVAL_HAT/(ZREF_UP(I)*MAX(1.0_JPRB,(ZNR_UP(I)-ZNR_LOW(I))))
     
               ZKVAL_HAT = 0.0_JPRB
              

           ENDIF
    
           ZKVAL_HAT = 0.0_JPRB
 
           ZHWT1_HAT = ZHWT1_HAT + PREFRAC(I+1,IK)*ZREF_UP_HAT
           PREFRAC_HAT(I+1,IK) = PREFRAC_HAT(I+1,IK) + ZHWT1(I)*ZREF_UP_HAT
           ZHWT2_HAT = ZHWT2_HAT + PREFRAC(I+1,IKP1)*ZREF_UP_HAT
           PREFRAC_HAT(I+1,IKP1) = PREFRAC_HAT(I+1,IKP1) + ZHWT2(I)*ZREF_UP_HAT
           ZREF_UP_HAT=0.0_JPRB

 
           ZHWT1_HAT = ZHWT1_HAT + PREFRAC(I,IK)*ZREF_LOW_HAT
           PREFRAC_HAT(I,IK) = PREFRAC_HAT(I,IK) + ZHWT1(I)*ZREF_LOW_HAT
           ZHWT2_HAT = ZHWT2_HAT + PREFRAC(I,IKP1)*ZREF_LOW_HAT
           PREFRAC_HAT(I,IKP1) = PREFRAC_HAT(I,IKP1) + ZHWT2(I)*ZREF_LOW_HAT
           ZREF_LOW_HAT=0.0_JPRB

            
           ZHWT1_HAT = ZHWT1_HAT + PNR(I+1,IK)*ZNR_UP_HAT
           PNR_HAT(I+1,IK) = PNR_HAT(I+1,IK) + ZHWT1(I)*ZNR_UP_HAT
           ZHWT2_HAT = ZHWT2_HAT + PNR(I+1,IKP1)*ZNR_UP_HAT
           PNR_HAT(I+1,IKP1) = PNR_HAT(I+1,IKP1) +ZHWT2(I)*ZNR_UP_HAT
           ZNR_UP_HAT=0.0_JPRB


           ZHWT1_HAT = ZHWT1_HAT + PNR(I,IK)*ZNR_LOW_HAT
           PNR_HAT(I,IK) = PNR_HAT(I,IK) + ZHWT1(I)*ZNR_LOW_HAT
           ZHWT2_HAT = ZHWT2_HAT + PNR(I,IKP1)*ZNR_LOW_HAT
           PNR_HAT(I,IKP1) = PNR_HAT(I,IKP1) +ZHWT2(I)*ZNR_LOW_HAT
           ZNR_LOW_HAT=0.0_JPRB


           ZHWT1_HAT = ZHWT1_HAT - ZHWT2_HAT
           ZHWT2_HAT = 0.0_JPRB
    
           IF (ZHWT1(I) > 0.0_JPRB .AND. ZHWT1(I) < 1.0_JPRB) THEN
    
             ZTHETA_HAT = ZTHETA_HAT - ZHWT1_HAT/PDSEP
             ZHWT1_HAT = 0.0_JPRB
    
           ELSE
    
             ZHWT1_HAT = 0.0_JPRB
       
           ENDIF        
  
         ENDIF
      
      ENDDO  ! layers

      ZTHETA_HAT = 0.0_JPRB
      ZTHI_LOW_HAT = 0.0_JPRB      
      ZAVAR_HAT = 0.0_JPRB
      
   ENDDO  ! sides
   
   ZALPHA_HALF_HAT(:) = 0.0_JPRB
   
ENDDO ! all the observations

PALPHA_HAT(:) = 0.0_JPRB
PA_PATH_HAT(:,:) = 0.0_JPRB


IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHA2DAD',1,ZHOOK_HANDLE)


END SUBROUTINE GPSCALC_ALPHA2DAD
