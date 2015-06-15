SUBROUTINE GPSCALC_ALPHA2D(KOBS,    & ! no.of observations
                         & klev,    & ! no. of vertical levels
                         & khoriz,  & ! no. of horizontal layers  ODD
                         & pdsep,   & ! the angular spacing 
                         & pa,      & ! impact parameter values
                         & prefrac, & ! refractivity
                         & pradius, & ! radius values
                         & pnr,     & ! nr product
                         & pa_path, & ! the impact params at end points
                         & palpha)    ! 2d bending angles. 

!**** *gpscalc_alpha2d* - part of the GPSRO observation operator.

!     S. Healy             ECMWF          2004/10/26
!     Based on a GRAS-SAF routine.   

!     PURPOSE
!     -------
!     It evaluates the bending angle integral for each impact parameter

!**   INTERFACE
!     ---------

!     CALL gpscalc_alpha2d(....)    

!     WHERE kobs   =  number of observed bending angles 
!           klev   =  number of vertical levels
!           khoriz =  number of horizontal locations
!           pdsep  =  angular spacing
!           pa     =  impact parameters
!           prefrac=  refractivity values
!           pradius=  radius values
!           pnr    =  nr product 
!           pa_path= impact parameter at end points of ray path
!           paloha  = bending angle values 


!     gpscalc_alpha2d is called from gpsro_op2d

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


INTEGER(KIND=JPIM), INTENT(IN)  :: KOBS                 ! size of ob. vector
INTEGER(KIND=JPIM), INTENT(IN)  :: KLEV                 ! no. of refractivity levels
INTEGER(KIND=JPIM), INTENT(IN)  :: KHORIZ               ! no. of horizontal locations
REAL(KIND=JPRB),    INTENT(IN)  :: PDSEP                ! angular spacing of grid
REAL(KIND=JPRB),    INTENT(IN)  :: PA(KOBS)             ! impact parameter
REAL(KIND=JPRB),    INTENT(IN)  :: PREFRAC(KLEV,KHORIZ) ! refractivity values on levels
REAL(KIND=JPRB),    INTENT(IN)  :: PRADIUS(KLEV,KHORIZ) ! radius values
REAL(KIND=JPRB),    INTENT(IN)  :: PNR(KLEV,KHORIZ)     ! index * radius product
REAL(KIND=JPRB),    INTENT(OUT) :: PA_PATH(KOBS,2)        
REAL(KIND=JPRB),    INTENT(OUT) :: PALPHA(KOBS)         ! 2d bending angles 
       

! local variables


INTEGER(KIND=JPIM) :: I,IN,IBOT,JBOT,IKBOT,ISIDE,IK,IKP1
INTEGER(KIND=JPIM) :: ICEN
REAL(KIND=JPRB) :: ZKVAL
REAL(KIND=JPRB) :: ZROOT_HALFPI
REAL(KIND=JPRB) :: FCSERF,ZDIFF_ERF
REAL(KIND=JPRB) :: ZDALPHA
REAL(KIND=JPRB) :: ZDTHI,ZTHI_UP,ZTHI_LOW
REAL(KIND=JPRB) :: ZRAD,ZDS
REAL(KIND=JPRB) :: ZSINTHI,ZRAD_OVER_SINTHI
REAL(KIND=JPRB) :: ZAVAR
REAL(KIND=JPRB) :: ZHWT1,ZHWT2
REAL(KIND=JPRB) :: ZDN_DTHETA
REAL(KIND=JPRB) :: ZALPHA_HALF(2)
REAL(KIND=JPRB) :: ZTHETA,ZDTHETA,ZTHETA_TAN,ZTHETA_MIN,ZTHETA_MAX
REAL(KIND=JPRB) :: ZREF_LOW,ZREF_UP
REAL(KIND=JPRB) :: ZNR_LOW,ZNR_UP
REAL(KIND=JPRB) :: ZTUP,ZTLOW
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHA2D',0,ZHOOK_HANDLE)


! the central profile icen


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


PALPHA(:)=RMDI
PA_PATH(:,:)= RMDI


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

   DO ISIDE = 1,2 
    
      ZAVAR = PA(IN) 
      ZTHETA = 0.0_JPRB
      ZTHI_LOW = 0.5_JPRB*RPI
      
      DO I = IBOT, KLEV-1
     

         IF (I == IBOT) THEN

            IK = ICEN  
          
            ZNR_LOW = ZAVAR  
            ZNR_UP  = PNR(I+1,IK)

! refractivity at tangent point   

            ZKVAL=&
             & LOG(PREFRAC(I,IK)/PREFRAC(I+1,IK))/ &
             & MAX(1.0_JPRB,(PNR(I+1,IK)-PNR(I,IK)))
            ZKVAL = MAX(1.0E-6_JPRB,ZKVAL)
   
            ZREF_LOW = PREFRAC(I,IK)*EXP(-ZKVAL*(ZAVAR-PNR(I,IK)))       
            ZREF_UP  = PREFRAC(I+1,IK)

            ZTLOW = 0.0_JPRB
            ZTUP = SQRT(ZKVAL*(ZNR_UP-ZAVAR))


! calculate the horizontal gradient - for the impact parameter change

   
            IF (ISIDE == 1) THEN  ! LEO side 
    
              ZDN_DTHETA = 0.5E-6_JPRB* &
               & (PREFRAC(I,IK+1) + PREFRAC(I+1,IK+1) - &
               & PREFRAC(I,IK)   - PREFRAC(I+1,IK))/PDSEP 


            ELSE 
    
              ZDN_DTHETA = 0.5E-6_JPRB* &
               & (PREFRAC(I,IK)   + PREFRAC(I+1,IK) - &
               & PREFRAC(I,IK-1) - PREFRAC(I+1,IK-1))/PDSEP 

            ENDIF 
 
     
         ELSE


! not the first level


            IK=INT((ZTHETA + ZTHETA_TAN)/PDSEP)+1
            IK = MIN(MAX(1,IK),KHORIZ-1)
            IKP1 = MIN(KHORIZ,IK+1)

! horizontal weighting factor       
       
            ZHWT1 = (REAL(IK)*PDSEP - (ZTHETA+ZTHETA_TAN))/PDSEP 
            ZHWT1 = MAX(MIN(1.0_JPRB,ZHWT1),0.0_JPRB) 
            ZHWT2 = 1.0_JPRB - ZHWT1
    

!  interpolated nr value
               
            ZNR_LOW = ZHWT1*PNR(I,IK) + ZHWT2*PNR(I,IKP1)
            ZNR_UP  = ZHWT1*PNR(I+1,IK) + ZHWT2*PNR(I+1,IKP1)

! intepolated refractivity value
      
            ZREF_LOW = ZHWT1*PREFRAC(I,IK) + ZHWT2*PREFRAC(I,IKP1)
            ZREF_UP  = ZHWT1*PREFRAC(I+1,IK) + ZHWT2*PREFRAC(I+1,IKP1)


            ZKVAL = LOG(ZREF_LOW/ZREF_UP)/MAX(1.0_JPRB,(ZNR_UP-ZNR_LOW))
            ZKVAL = MAX(1.0E-6_JPRB,ZKVAL)

            ZTLOW = 0.0_JPRB
            IF (ZNR_LOW > ZAVAR) &
             &  ZTLOW = SQRT(ZKVAL*(ZNR_LOW-ZAVAR)) 
    
            ZTUP = 0.0_JPRB
            IF (ZNR_UP > ZAVAR) &    
             & ZTUP = SQRT(ZKVAL*(ZNR_UP-ZAVAR))
  

! calculate the horizontal gradient - for the impact parameter change


            ZDN_DTHETA = 0.0_JPRB
   
    
            IF (ZTHETA > ZTHETA_MIN .AND. ZTHETA < ZTHETA_MAX) &
             & ZDN_DTHETA = 0.5E-6*(PREFRAC(I,IKP1)  + PREFRAC(I+1,IKP1) - &
             & PREFRAC(I,IK)    - PREFRAC(I+1,IK))/PDSEP    
         
         ENDIF


! the bending over the element of path 


         IF (I == KLEV-1) THEN 
 
! this will handle the extrapolation above the model top
 
           ZDIFF_ERF = 1.0_JPRB - FCSERF(ZTLOW)  
     
         ELSE    

           ZDIFF_ERF = FCSERF(ZTUP) - FCSERF(ZTLOW)

         ENDIF 
 
 
 
         ZDALPHA = 1.0E-6_JPRB*ZROOT_HALFPI*SQRT(ZAVAR*ZKVAL)* &
          & ZREF_LOW*EXP(ZKVAL*(ZNR_LOW-ZAVAR))*ZDIFF_ERF


! total bending angle on current side


         ZALPHA_HALF(ISIDE) = ZALPHA_HALF(ISIDE) + ZDALPHA


! change in angle made with local radius vector


         ZTHI_UP  = ASIN(MIN(1.0_JPRB,ZAVAR/ZNR_UP))
         ZDTHI = ZTHI_UP - ZTHI_LOW

! For next calculation
 
         ZTHI_LOW = ZTHI_UP
 

! change in angular position in plane

        
         ZDTHETA = ZDALPHA - ZDTHI  ! (dthi is always -ve, )
 
! radius and sinthi value used for path-length calculation, ds = rad_over_sinthi*dtheta.

                           
         ZRAD    = 0.5_JPRB*(PRADIUS(I,IK)+PRADIUS(I+1,IK))
         ZSINTHI = 0.5_JPRB*ZAVAR*(1.0_JPRB/PNR(I,IK) + 1.0_JPRB/PNR(I+1,IK))
         ZRAD_OVER_SINTHI = ZRAD/ZSINTHI


! element of path

         ZDS = ZRAD_OVER_SINTHI*ZDTHETA

         IF (ISIDE == 1) THEN
    
           ZTHETA = ZTHETA + ZDTHETA    ! LEO satellite side

           ZTHETA = MIN(ZTHETA,ZTHETA_MAX)

           ZAVAR = ZAVAR + ZDN_DTHETA*ZDS

         ELSE
    
           ZTHETA = ZTHETA - ZDTHETA  ! back towards the GPS transmitter

             ZTHETA = MAX(ZTHETA,ZTHETA_MIN)

             ZAVAR = ZAVAR - ZDN_DTHETA*ZDS

         ENDIF 
 
      ENDDO  ! i the layers
 
      PA_PATH(IN,ISIDE) = ZAVAR

   ENDDO ! iside
   

   PALPHA(IN) = ZALPHA_HALF(1) + ZALPHA_HALF(2)


ENDDO ! all the observations


IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHA2D',1,ZHOOK_HANDLE)


END SUBROUTINE GPSCALC_ALPHA2D
