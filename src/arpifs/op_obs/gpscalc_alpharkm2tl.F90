!**************************************************************
! calculate the bending angle "alpha" for impact parameters a

SUBROUTINE GPSCALC_ALPHARKM2TL(KOBS,    & ! no.of observations
                             & klev,    & ! no. of vertical levels
                             & khoriz,  & ! no. of horizontal layers  ODD
                             & ksplit,  &
                             & pdsep,   & ! the angular spacing 
                             & pa,      & ! impact parameter values
                             & prefrac, & ! refractivity
                             & prefrac_prime, &
                             & pradius, & ! radius values
                             & pradius_prime, &
                             & pnr,     &
                             & pnr_prime, &
                             & proc, &
                             & pz_2d, &
                             & pa_path_prime, &
                             & palpha_prime) ! partial path length along rays


!**** *gpscalc_alpharkm2* - part of the GPSRO observation operator.

!     S. Healy             ECMWF          2007/12/11
!     Based on a GRAS-SAF routine.   

!     PURPOSE
!     -------
!     It evaluates the bending angle integral for each impact parameter

!**   INTERFACE
!     ---------

!     CALL gpscalc_alpharkm2(....)    

!     WHERE kobs   =  number of observed bending angles 
!           klev   =  number of vertical levels
!           khoriz =  number of horizontal locations
!           ksplit = splitting of model levels
!           pdsep  =  angular spacing
!           pa     =  impact parameters
!           prefrac=  refractivity values
!           pradius=  radius values
!           pnr    =  nr product 
!           pa_path= impact parameter at end points of ray path
!           palpha  = bending angle values 


!     gpscalc_alphark is called from gpsro_op2d

!**   METHOD
!     ------
    
!     1) calculate the ray bending angle for each impact param - using Runge-Kutta 
    

!**   EXTERNALS
!     ---------
!     1) gpspderivs evaluates the derivs for the Runge-Kutta

!**   MODIFICATIONS
!     -------------
!     Sean Healy      2005/08/01 : Original
!     -------------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMANCS  , ONLY : RMDI 

USE YOMCST   , ONLY : RPI
USE YOMLIMB  , ONLY : DN_DX_MAX


IMPLICIT NONE


! subroutine args. 


INTEGER(KIND=JPIM), INTENT(IN)  :: KOBS           ! size of ob. vector
INTEGER(KIND=JPIM), INTENT(IN)  :: KLEV           ! no. of refractivity levels
INTEGER(KIND=JPIM), INTENT(IN)  :: KHORIZ         ! no. of horizontal locations
INTEGER(KIND=JPIM), INTENT(IN)  :: KSPLIT
REAL(KIND=JPRB),    INTENT(IN)  :: PDSEP           ! angular spacing of grid
REAL(KIND=JPRB),    INTENT(IN)  :: PA(KOBS)        ! impact parameter - NOW assumed to be on pressure levels
REAL(KIND=JPRB),    INTENT(IN)  :: PREFRAC(KLEV,KHORIZ)   ! refractivity values on levels
REAL(KIND=JPRB),    INTENT(IN)  :: PREFRAC_PRIME(KLEV,KHORIZ)   ! refractivity values on levels
REAL(KIND=JPRB),    INTENT(IN)  :: PRADIUS(KLEV,KHORIZ)   ! radius values
REAL(KIND=JPRB),    INTENT(IN)  :: PRADIUS_PRIME(KLEV,KHORIZ)   ! radius values
REAL(KIND=JPRB),    INTENT(IN)  :: PNR(KLEV,KHORIZ)
REAL(KIND=JPRB),    INTENT(IN)  :: PNR_PRIME(KLEV,KHORIZ)
REAL(KIND=JPRB),    INTENT(IN)  :: PROC
REAL(KIND=JPRB),    INTENT(IN)  :: PZ_2D
REAL(KIND=JPRB),    INTENT(OUT) :: PA_PATH_PRIME(KOBS,2)        
REAL(KIND=JPRB),    INTENT(OUT) :: PALPHA_PRIME(KOBS)   ! path length
                       

! local variables


INTEGER(KIND=JPIM) :: I,J,IN,IBOT,JBOT,IKBOT,ISIDE,IK,IKP1,IN_2D,JJ,ISPLIT,I_BELOW
INTEGER(KIND=JPIM) :: IKCEN
REAL(KIND=JPRB), PARAMETER :: ZHMAX = 5.0E4_JPRB
REAL(KIND=JPRB), PARAMETER :: ZHMIN = 1.0E2_JPRB
REAL(KIND=JPRB) :: ZRAD,ZDNDR
REAL(KIND=JPRB) :: ZRAD_PRIME,ZDNDR_PRIME
REAL(KIND=JPRB) :: ZHWT1,ZHWT2
REAL(KIND=JPRB) :: ZHWT1_PRIME,ZHWT2_PRIME
REAL(KIND=JPRB) :: ZAMULT
REAL(KIND=JPRB) :: ZH,ZH2,ZHUSE,ZHNEW,ZH_UP
REAL(KIND=JPRB) :: ZH_PRIME,ZH2_PRIME,ZHUSE_PRIME,ZHNEW_PRIME,ZH_UP_PRIME
REAL(KIND=JPRB) :: ZY(4),ZYT(4)
REAL(KIND=JPRB) :: ZY_PRIME(4),ZYT_PRIME(4)
REAL(KIND=JPRB) :: ZDYDH(4)
REAL(KIND=JPRB) :: ZDYDH_PRIME(4)
REAL(KIND=JPRB) :: ZTHETA_TAN,ZTHETA_MIN,ZTHETA_MAX
REAL(KIND=JPRB) :: ZDR_MAX,ZDR_DTHETA,ZRTAN,ZDR
REAL(KIND=JPRB) :: ZDR_MAX_PRIME,ZDR_DTHETA_PRIME,ZRTAN_PRIME,ZDR_PRIME
REAL(KIND=JPRB) :: ZALPHA_HALF(2)
REAL(KIND=JPRB) :: ZALPHA_HALF_PRIME(2)
REAL(KIND=JPRB) :: ZKVAL(KLEV-1,KHORIZ)
REAL(KIND=JPRB) :: ZKVAL_PRIME(KLEV-1,KHORIZ)
REAL(KIND=JPRB) :: ZTLOW,ZTUP,ZDALPHA,ZROOT_HALFPI
REAL(KIND=JPRB) :: ZTLOW_PRIME,ZTUP_PRIME,ZDALPHA_PRIME
REAL(KIND=JPRB) :: ZERF_UP,ZERF_LOW,ZT,ZDIFF_ERF,ZNR_LOW,ZREF_LOW,ZAVAL
REAL(KIND=JPRB) :: ZERF_UP_PRIME,ZERF_LOW_PRIME,ZT_PRIME,ZDIFF_ERF_PRIME,ZNR_LOW_PRIME
REAL(KIND=JPRB) :: ZREF_LOW_PRIME,ZAVAL_PRIME
REAL(KIND=JPRB) :: ZRAD_UP,ZRAD_LOW,ZREF_UP,ZKVAL_THETA,ZDNDR2,ZDN_DX,ZED
REAL(KIND=JPRB) :: ZRAD_UP_PRIME,ZRAD_LOW_PRIME,ZREF_UP_PRIME,ZKVAL_THETA_PRIME,ZDNDR2_PRIME,ZDN_DX_PRIME,ZED_PRIME
INTEGER(KIND=JPIM) :: IKDUM
LOGICAL :: LLFIRST_1D,LLEAVING,LLONE_D_CALC,LL_INTERCEPT         
REAL(KIND=JPRB) :: ZALPHA(KOBS),ZA_PATH(KOBS,2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE


IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHARKM2TL',0,ZHOOK_HANDLE)


! the central profile kcen


IKCEN = KHORIZ/2 + 1
ZTHETA_TAN = REAL(IKCEN-1)*PDSEP 
ZTHETA_MIN = -ZTHETA_TAN
ZTHETA_MAX =  ZTHETA_TAN


! set the kvals used in the 1d calculation

ZKVAL(:,:) = 1.5E-4_JPRB ! climatological value 
ZKVAL_PRIME(:,:) = 0.0_JPRB


DO I = 1,KLEV-1

   DO J = 1, KHORIZ
     
     IF (PREFRAC(I,J) > 0.0_JPRB .AND. PREFRAC(I+1,J) > 0.0_JPRB) THEN 
   
       ZKVAL(I,J) = LOG(PREFRAC(I,J)/PREFRAC(I+1,J))/MAX((PNR(I+1,J) - PNR(I,J)),1.0_JPRB)
      
       IF (ZKVAL(I,J) > 1.0E-6_JPRB) THEN
      
        ZKVAL_PRIME(I,J) = ((ZKVAL(I,J)*(PNR_PRIME(I,J)-PNR_PRIME(I+1,J))) + &
                  & (PREFRAC_PRIME(I,J)/PREFRAC(I,J)-              &
                  &  PREFRAC_PRIME(I+1,J)/PREFRAC(I+1,J)))/        &
                  &  MAX(1.0_JPRB,(PNR(I+1,J)-PNR(I,J)))
                    
       ELSE
      
        ZKVAL(I,J)=1.0E-6_JPRB
        ZKVAL_PRIME(I,J) = 0.0_JPRB
            
       ENDIF        
      
! limit the maximum gradient      
      
       IF (ZKVAL(I,J) > (DN_DX_MAX/PREFRAC(I,J))) THEN
      
          ZKVAL(I,J) = DN_DX_MAX/PREFRAC(I,J)
          ZKVAL_PRIME(I,J) = - ZKVAL(I,J)/PREFRAC(I,J)*PREFRAC_PRIME(I,J)
      
       ENDIF 
      
    ENDIF        
            
  ENDDO
   
ENDDO   



! set n_2d level. For levels below n_2d we do 2D ray bending calculation
! above n_2d we do the 1D calculation


IN_2D = 0 

DO WHILE ((PNR(IN_2D+1,IKCEN)-PROC < PZ_2D) .AND. (IN_2D < KLEV - 1)) 

    IN_2D = IN_2D + 1
    
ENDDO    

JBOT = 1

DO

  IF (PREFRAC(JBOT,IKCEN) > 0.0_JPRB .AND. PNR(JBOT,IKCEN) > 0.0_JPRB) EXIT
  
  JBOT = JBOT + 1

ENDDO

IKBOT = KLEV

DO I=KLEV,JBOT+1,-1

   IF ((PNR(IKBOT,IKCEN) - PNR(IKBOT-1,IKCEN)) < 10.0_JPRB ) EXIT 

   IKBOT = IKBOT - 1

ENDDO
 
JBOT = MAX(JBOT,IKBOT)



! set the outputs to missing


ZALPHA(:)=RMDI
PALPHA_PRIME(:) = RMDI
ZA_PATH(:,:)= RMDI
PA_PATH_PRIME(:,:) = 0.0_JPRB


ZROOT_HALFPI = SQRT(0.5_JPRB*RPI)

OBLOOP: DO IN=1,KOBS
   
   IF (PA(IN) < PNR(JBOT,IKCEN) .OR. PA(IN) > PNR(KLEV,IKCEN)) CYCLE  
      
   IBOT = JBOT

   DO 

      IF (PNR(IBOT+1,IKCEN) - PA(IN) > 1.0_JPRB) EXIT   ! assuming "a" is on one of the pressure levels

      IBOT=IBOT+1

   ENDDO


! calculate the radius at tangent point   

   ZRAD = 0.5_JPRB*(PRADIUS(IBOT,IKCEN)+PRADIUS(IBOT+1,IKCEN))   
   ZRAD_PRIME = 0.5_JPRB*(PRADIUS_PRIME(IBOT,IKCEN)+PRADIUS_PRIME(IBOT+1,IKCEN))
   
   ZDNDR = 1.0E-6_JPRB*(PREFRAC(IBOT+1,IKCEN)-PREFRAC(IBOT,IKCEN))/ &
                & (PRADIUS(IBOT+1,IKCEN)-PRADIUS(IBOT,IKCEN)) 
  
   ZDNDR_PRIME = (1.0E-6_JPRB*(PREFRAC_PRIME(IBOT+1,IKCEN)-PREFRAC_PRIME(IBOT,IKCEN)) -  &
 & ZDNDR*(PRADIUS_PRIME(IBOT+1,IKCEN)-PRADIUS_PRIME(IBOT,IKCEN)))/(PRADIUS(IBOT+1,IKCEN)-PRADIUS(IBOT,IKCEN))


 
   IF ( ZRAD*ZDNDR > -1.0_JPRB) THEN
  
       ZRTAN = PRADIUS(IBOT,IKCEN) + &
           &  (PA(IN)-PNR(IBOT,IKCEN))/(1.0_JPRB + ZRAD*ZDNDR)


       ZRTAN_PRIME = PRADIUS_PRIME(IBOT,IKCEN) - &
                 &   (PNR_PRIME(IBOT,IKCEN) + &
                 &   (PA(IN)-PNR(IBOT,IKCEN))/ &
                 &    (1.0_JPRB + ZRAD*ZDNDR)*(ZRAD*ZDNDR_PRIME + ZDNDR*ZRAD_PRIME))/&  
                 &   (1.0_JPRB + ZRAD*ZDNDR)   

   ELSE
   
       ZRTAN = ZRAD   ! probably in a super-refracting layer
       
       ZRTAN_PRIME = ZRAD_PRIME
       
       
   ENDIF                

! if zrtan is within a 1 m of upper level set to upper level
   
   IF ((ZRTAN - PRADIUS(IBOT+1,IKCEN)) > -1.0_JPRB) THEN
   
       IBOT = IBOT + 1
   
       ZRTAN = PRADIUS(IBOT,IKCEN)
       
       ZRTAN_PRIME = PRADIUS_PRIME(IBOT,IKCEN) 
              
   ENDIF     

! don't calculate BA's that may hit orography 
        
   I_BELOW = 0
   
   DO I = IKCEN-1, IKCEN+1
   
      IF (PREFRAC(IBOT,I) < 0.0_JPRB .OR.PREFRAC(IBOT,I) == RMDI) I_BELOW = I_BELOW + 1
      
   ENDDO
   
   IF (I_BELOW /= 0) CYCLE    
                       


!  set bending angle value  
   

   ZALPHA_HALF(:) = 0.0_JPRB   
   ZALPHA_HALF_PRIME(:) = 0.0_JPRB
   
   LL_INTERCEPT = .FALSE.

   DO ISIDE = 1,2 
   
 
      ZA_PATH(IN,ISIDE) = PA(IN)
      PA_PATH_PRIME(IN,ISIDE) = 0.0_JPRB
      LLFIRST_1D = .TRUE.
      LLONE_D_CALC = .FALSE.        
      ZAMULT = 1.0_JPRB
      IF (ISIDE == 2) ZAMULT  = -1.0_JPRB
      

! initialise vector


      ZY(1) = 0.0_JPRB           ! height above tangent point           
      ZY(2) = 0.0_JPRB           ! theta
      ZY(3) = ASIN(1.0_JPRB)     ! thi
      ZY(4) = 0.0_JPRB           ! bending angle 
      
      
      ZY_PRIME(:) = 0.0_JPRB
      
        
      DO I = IBOT,KLEV-1
        
        
         IF ( I < MIN(IN_2D,KLEV-1)) THEN

! set the set the splitting
  
             ISPLIT = KSPLIT

! smaller steps near tangent point.

                IF (I - IBOT < 2) ISPLIT = 2*KSPLIT
        
             IF (I == IBOT) THEN
         
                IK = IKCEN
                ZDR_MAX = (PRADIUS(I+1,IK)- ZRTAN)/REAL(ISPLIT)                        
                ZDR_MAX_PRIME = (PRADIUS_PRIME(I+1,IK)-ZRTAN_PRIME)/REAL(ISPLIT)
                ZH = SQRT(2.0_JPRB*PRADIUS(IBOT,IK)*ZDR_MAX)                    
                ZH_PRIME = &
             &  (PRADIUS(IBOT,IK)*ZDR_MAX_PRIME + ZDR_MAX*PRADIUS_PRIME(IBOT,IK))/ZH
                        
             ELSE

                IK = INT((ZY(2) + ZTHETA_TAN)/PDSEP)+1
                IK = MIN(MAX(1,IK),KHORIZ)
                

                IF ((PREFRAC(I,IK) < 0.0_JPRB)   .OR.&
                &    PREFRAC(I,IK) == RMDI) THEN
       
                   LL_INTERCEPT = .TRUE.
       
                ELSE

    
                ZDR_MAX = (PRADIUS(I+1,IK)-PRADIUS(I,IK))/REAL(ISPLIT)
                ZDR_MAX_PRIME = (PRADIUS_PRIME(I+1,IK)-PRADIUS_PRIME(I,IK))/REAL(ISPLIT)
            
            
                ZH_UP = SQRT(2.0_JPRB*PRADIUS(I,IK)*ZDR_MAX)
                ZH_UP_PRIME = &
             &  (PRADIUS(I,IK)*ZDR_MAX_PRIME + ZDR_MAX*PRADIUS_PRIME(I,IK))/ZH_UP
                          
                ZH = ZDR_MAX/MAX(COS(ZY(3)),1.0E-10_JPRB)
            

                IF (COS(ZY(3)) < 1.0E-10_JPRB) THEN
            
                   ZH_PRIME = 1.0E10_JPRB*ZDR_MAX_PRIME
                
                ELSE 
            
                   ZH_PRIME = ZH/ZDR_MAX*ZDR_MAX_PRIME + ZH*TAN(ZY(3))*ZY_PRIME(3)           
               
                ENDIF 

! use zh_up when cos(phi) cose to 0.0
              
                IF (ZH > ZH_UP) THEN
              
                    ZH = ZH_UP
                    ZH_PRIME = ZH_UP_PRIME
                  
                ENDIF  
               
                ENDIF  

             ENDIF


             IF (LL_INTERCEPT) EXIT 


! limit the step-length

             IF (ZH > ZHMAX) THEN
         
               ZH = ZHMAX
               ZH_PRIME = 0.0_JPRB
            
             ELSEIF (ZH < ZHMIN) THEN
         
               ZH = ZHMIN    
               ZH_PRIME = 0.0_JPRB
         
             ENDIF 


             ZH2 = 0.5_JPRB*ZH         
             ZH2_PRIME = 0.5_JPRB*ZH_PRIME
         

! now calculate the path-length with a RUNGE-KUTTA


             LLEAVING=.FALSE.
         
             DO J = 1,ISPLIT          
            
                IKDUM = IKDUM + 1 
            
                DO JJ = 1, 2
    
                   ZYT(:) = ZY(:)            
                   ZYT_PRIME(:) = ZY_PRIME(:)  
                      
                   IF (JJ == 2) THEN

                      ZYT(:) = ZYT(:) + ZDYDH(:)*ZH2
                      ZYT_PRIME(:) = ZYT_PRIME(:) + ZDYDH(:)*ZH2_PRIME + ZDYDH_PRIME(:)*ZH2
            
                   ENDIF


! where are we in the plane    
                   
                   IK = INT((ZYT(2) + ZTHETA_TAN)/PDSEP)+1
                   IK = MIN(MAX(1,IK),KHORIZ-1)
                   IKP1 = IK+1


! intercepted the orography

                   IF ((PREFRAC(I,IK) < 0.0_JPRB)   .OR.&
                   &   (PREFRAC(I,IKP1) < 0.0_JPRB) .OR. &
                   &    PREFRAC(I,IK) == RMDI       .OR. &
                   &    PREFRAC(I,IKP1) == RMDI ) THEN 

                  ! intercepted the orography - EXIT

                      LL_INTERCEPT = .TRUE.
   
                   ENDIF 

 
                   IF (LL_INTERCEPT) EXIT  ! jj loop 
         
! horizontal weighting factor               
            
                   IF ( ZYT(2) < ZTHETA_MAX .AND. ZYT(2) > ZTHETA_MIN) THEN
                           
                       ZHWT1 = (REAL(IK)*PDSEP - (ZYT(2)+ZTHETA_TAN))/PDSEP  
                       ZHWT1_PRIME = - ZYT_PRIME(2)/PDSEP
                
                       ZHWT2 = 1.0_JPRB - ZHWT1
                       ZHWT2_PRIME = - ZHWT1_PRIME            
                   
                   ELSEIF (ZYT(2) < ZTHETA_MIN) THEN
            
                       ZHWT1 = 1.0_JPRB
                       ZHWT2 = 0.0_JPRB
       
                       ZHWT1_PRIME = 0.0_JPRB
                       ZHWT2_PRIME = 0.0_JPRB
              
                   ELSEIF (ZYT(2) > ZTHETA_MAX) THEN
                       
                       ZHWT1 = 0.0_JPRB
                       ZHWT2 = 1.0_JPRB
       
                       ZHWT1_PRIME = 0.0_JPRB
                       ZHWT2_PRIME = 0.0_JPRB
              
                   ENDIF    


!   
! calculate the gradients at that point
!

                   ZDYDH(1) = MAX(1.0E-10_JPRB,COS(ZYT(3)))
   
                   IF (COS(ZYT(3)) > 1.0E-10_JPRB) THEN
   
                      ZDYDH_PRIME(1) = -SIN(ZYT(3))*ZYT_PRIME(3)
      
                   ELSE
      
                      ZDYDH_PRIME(1) = 0.0_JPRB
             
                   ENDIF        

                   ZDYDH(2) = ZAMULT*SIN(ZYT(3))/(ZYT(1)+ZRTAN)

                   ZDYDH_PRIME(2) = (ZAMULT*COS(ZYT(3))*ZYT_PRIME(3)-ZDYDH(2)* &
              &    (ZYT_PRIME(1) + ZRTAN_PRIME))/(ZYT(1)+ZRTAN)
   

!
! interpolate refractivity and radius to point in plane.
!
     
                   ZREF_UP  = ZHWT1*PREFRAC(I+1,IK)+ZHWT2*PREFRAC(I+1,IKP1)

                   ZREF_UP_PRIME = ZHWT1*PREFRAC_PRIME(I+1,IK) + &
              &                    PREFRAC(I+1,IK)*ZHWT1_PRIME + &
              &                    ZHWT2*PREFRAC_PRIME(I+1,IKP1) + &
              &                    PREFRAC(I+1,IKP1)*ZHWT2_PRIME 

                   ZREF_LOW = ZHWT1*PREFRAC(I,IK) + ZHWT2*PREFRAC(I,IKP1)


                   ZREF_LOW_PRIME = ZHWT1*PREFRAC_PRIME(I,IK) + &
               &                    PREFRAC(I,IK)*ZHWT1_PRIME + &
               &                    ZHWT2*PREFRAC_PRIME(I,IKP1) + &
               &                    PREFRAC(I,IKP1)*ZHWT2_PRIME 


                   ZRAD_UP = ZHWT1*PRADIUS(I+1,IK)+ZHWT2*PRADIUS(I+1,IKP1)

                   ZRAD_UP_PRIME = ZHWT1*PRADIUS_PRIME(I+1,IK) + &
              &                    PRADIUS(I+1,IK)*ZHWT1_PRIME + &
              &                    ZHWT2*PRADIUS_PRIME(I+1,IKP1) + &
              &                    PRADIUS(I+1,IKP1)*ZHWT2_PRIME 



                   ZRAD_LOW = ZHWT1*PRADIUS(I,IK) + ZHWT2*PRADIUS(I,IKP1)

                   ZRAD_LOW_PRIME = ZHWT1*PRADIUS_PRIME(I,IK) + &
               &                    PRADIUS(I,IK)*ZHWT1_PRIME + &
               &                    ZHWT2*PRADIUS_PRIME(I,IKP1) + &
               &                    PRADIUS(I,IKP1)*ZHWT2_PRIME 




! estimate radial gradient
    
                   IF ((ZREF_UP - ZREF_LOW) > -1.0E-10_JPRB) THEN
      
                      ZDNDR2 = 1.0E-6_JPRB*(ZREF_UP-ZREF_LOW)/(ZRAD_UP-ZRAD_LOW)  ! +ve refrac gradient
       
                      ZDNDR2_PRIME = 1.0E-6_JPRB*(ZREF_UP_PRIME-ZREF_LOW_PRIME) &
                    & /(ZRAD_UP-ZRAD_LOW) - &
                    & ZDNDR2/(ZRAD_UP-ZRAD_LOW)*(ZRAD_UP_PRIME-ZRAD_LOW_PRIME)

                   ELSE
    
                       ZKVAL_THETA = LOG(ZREF_LOW/ZREF_UP)/(ZRAD_UP-ZRAD_LOW)

                       ZKVAL_THETA_PRIME = (ZREF_LOW_PRIME/ZREF_LOW - ZREF_UP_PRIME/ZREF_UP + &
            &          ZKVAL_THETA*(ZRAD_LOW_PRIME - ZRAD_UP_PRIME))/(ZRAD_UP-ZRAD_LOW)

                       ZED = MAX(0.0_JPRB,(ZYT(1)+ZRTAN-ZRAD_LOW))

                       IF ((ZYT(1)+ZRTAN-ZRAD_LOW) >  0.0_JPRB) THEN

                           ZED_PRIME = ZYT_PRIME(1) + ZRTAN_PRIME - ZRAD_LOW_PRIME
   
                       ELSE   

                           ZED_PRIME = 0.0_JPRB

                       ENDIF 
          
                       ZDNDR = - 1.0E-6_JPRB*ZKVAL_THETA*ZREF_LOW*EXP(-ZKVAL_THETA*ZED)

                       ZDNDR_PRIME = ZDNDR*((1.0_JPRB/ZKVAL_THETA - ZED)*ZKVAL_THETA_PRIME + &
                     & ZREF_LOW_PRIME/ZREF_LOW - &
                     & ZKVAL_THETA*ZED_PRIME)

                       ZDNDR2 = MAX(-0.75E-7_JPRB,ZDNDR)

                        
                       IF (ZDNDR > -0.75E-7_JPRB) THEN

                          ZDNDR2_PRIME = ZDNDR_PRIME

                       ELSE

                          ZDNDR2_PRIME = 0.0_JPRB

                       ENDIF

  
                   ENDIF  


                   ZDYDH(3) = -SIN(ZYT(3))*(1.0_JPRB/(ZYT(1)+ZRTAN) + ZDNDR2)

                   ZDYDH_PRIME(3)  = - COS(ZYT(3))*(1.0_JPRB/(ZYT(1)+ZRTAN) + ZDNDR2)*ZYT_PRIME(3) - &
                &  SIN(ZYT(3))*(ZDNDR2_PRIME - 1.0_JPRB/(ZYT(1)+ZRTAN)**2* &
                &  (ZYT_PRIME(1) + ZRTAN_PRIME))
                   
   
                   ZDYDH(4) = - SIN(ZYT(3))*ZDNDR2
                   ZDYDH_PRIME(4)  = - COS(ZYT(3))*ZDNDR2*ZYT_PRIME(3) - SIN(ZYT(3))*ZDNDR2_PRIME               
       
              ENDDO  ! jj

              IF (LL_INTERCEPT) EXIT 
  
! update with latest estimate of gradient            
    
              ZYT(:) = ZY(:) + ZDYDH(:)*ZH

              ZYT_PRIME(:) = ZY_PRIME(:) +  ZDYDH_PRIME(:)*ZH +  ZDYDH(:)*ZH_PRIME 


! check the radius - have we exited the level
            
            
              IK = INT((ZYT(2) + ZTHETA_TAN)/PDSEP)+1
              IK = MIN(MAX(1,IK),KHORIZ-1)
              IKP1 = IK+1
      
      
! next step
       
              IF ((PREFRAC(I,IK) < 0.0_JPRB)   .OR.&
              &   (PREFRAC(I,IKP1) < 0.0_JPRB) .OR. &
              &    PREFRAC(I,IK) == RMDI       .OR. &
              &    PREFRAC(I,IKP1) == RMDI ) LL_INTERCEPT = .TRUE.


! will next step hit orography
       
              IF (LL_INTERCEPT) EXIT 
      
      
         
! horizontal weighting factor               
            
              IF ( ZYT(2) < ZTHETA_MAX .AND. ZYT(2) > ZTHETA_MIN) THEN
                           
                 ZHWT1 = (REAL(IK)*PDSEP - (ZYT(2)+ZTHETA_TAN))/PDSEP    
                 ZHWT2 = 1.0_JPRB - ZHWT1
               
                 ZHWT1_PRIME = -ZYT_PRIME(2)/PDSEP
                 ZHWT2_PRIME = - ZHWT1_PRIME 
            
              ELSEIF (ZYT(2) < ZTHETA_MIN) THEN            
            
                 ZHWT1 = 1.0_JPRB
                 ZHWT2 = 0.0_JPRB
               
                 ZHWT1_PRIME = 0.0_JPRB
                 ZHWT2_PRIME = 0.0_JPRB
               
              ELSEIF (ZYT(2) > ZTHETA_MAX) THEN
            
                 ZHWT1 = 0.0_JPRB
                 ZHWT2 = 1.0_JPRB
               
                 ZHWT1_PRIME = 0.0_JPRB
                 ZHWT2_PRIME = 0.0_JPRB
               
              ENDIF    

         
! radius of pressure level
             
              ZRAD = ZHWT1*PRADIUS(I+1,IK)+ZHWT2*PRADIUS(I+1,IKP1)
            
              ZRAD_PRIME = ZHWT1*PRADIUS_PRIME(I+1,IK)+ZHWT2*PRADIUS_PRIME(I+1,IKP1) + &
             & ZHWT1_PRIME*PRADIUS(I+1,IK)+ZHWT2_PRIME*PRADIUS(I+1,IKP1)
               
            
! if gone over the boundary scale h
            
              IF ( J == ISPLIT .OR. (ZYT(1)+ZRTAN - ZRAD) > 0.0_JPRB) THEN
            
            
                 LLEAVING = .TRUE. 
                  
                 ZDR_DTHETA = 0.0_JPRB
                 ZDR_DTHETA_PRIME = 0.0_JPRB 
            
                 IF (ZYT(2) < ZTHETA_MAX .AND. ZYT(2) > ZTHETA_MIN) THEN
                
                    ZDR_DTHETA = (PRADIUS(I+1,IKP1)-PRADIUS(I+1,IK))/PDSEP
               
                    ZDR_DTHETA_PRIME = &
                   & (PRADIUS_PRIME(I+1,IKP1)-PRADIUS_PRIME(I+1,IK))/PDSEP
        
                 ENDIF                
                            
                 ZHUSE = ZH - (ZYT(1)+ZRTAN-ZRAD)/(ZDYDH(1) - ZDR_DTHETA*ZDYDH(2))
                        
                 ZHUSE_PRIME = ZH_PRIME - &
                & (ZYT_PRIME(1) + ZRTAN_PRIME - ZRAD_PRIME)/(ZDYDH(1) - ZDR_DTHETA*ZDYDH(2))  &
                & + (ZYT(1)+ZRTAN-ZRAD)/(ZDYDH(1) - ZDR_DTHETA*ZDYDH(2))**2* &
                & (ZDYDH_PRIME(1) - ZDR_DTHETA_PRIME*ZDYDH(2) - ZDR_DTHETA*ZDYDH_PRIME(2))              

! limit the step

               
               IF (ZHUSE > ZHMAX) THEN
               
                   ZHUSE = ZHMAX
            
                   ZHUSE_PRIME = 0.0_JPRB
            
               ELSEIF (ZHUSE < ZHMIN) THEN
               
                   ZHUSE = ZHMIN
                   
                   ZHUSE_PRIME = 0.0_JPRB
            
               ENDIF

                
                
              ELSE
                
                 ZHUSE = ZH
                 ZHUSE_PRIME = ZH_PRIME                             
                     
              ENDIF 

! update the position vector

                     
              ZY(:) = ZY(:) + ZDYDH(:)*ZHUSE 
              ZY_PRIME(:) = ZY_PRIME(:) + ZDYDH(:)*ZHUSE_PRIME + ZDYDH_PRIME(:)*ZHUSE
      
              ZALPHA_HALF(ISIDE) = ZY(4)
              ZALPHA_HALF_PRIME(ISIDE) = ZY_PRIME(4)
      
         
              IF (LLEAVING) EXIT
                             
! try to maintain roughly the same radial increment by adjusting h
        
              IF (J < ISPLIT) THEN
            
        
                 ZDR = (ZRAD-ZY(1)-ZRTAN)/REAL(MAX(ISPLIT-J,1))
                 ZDR_PRIME = (ZRAD_PRIME-ZY_PRIME(1)-ZRTAN_PRIME)/ &
               &        REAL(ISPLIT-J) 
                
                 ZHNEW = MIN(ZH,ZDR/MAX(1.0E-10_JPRB,COS(ZY(3))))
               
            
                 IF (ZHNEW < ZH) THEN
            
                    ZHNEW_PRIME = ZHNEW/ZDR*ZDR_PRIME + ZHNEW*TAN(ZY(3))*ZY_PRIME(3)
               
                 ELSE
            
                    ZHNEW_PRIME = ZH_PRIME    

                 ENDIF  
                
                 ZH = ZHNEW
                 ZH_PRIME = ZHNEW_PRIME


! set minimum step-length
            
                 IF (ZH > ZHMAX) THEN
               
                    ZH = ZHMAX
            
                    ZH_PRIME = 0.0_JPRB
            
                 ELSEIF (ZH < ZHMIN) THEN
               
                    ZH = ZHMIN
                    
                    ZH_PRIME = 0.0_JPRB
            
                 ENDIF

            
                 ZH2 = 0.5_JPRB*ZH
                 ZH2_PRIME = 0.5_JPRB*ZH_PRIME

              ENDIF 


           ENDDO  ! complete path thru ith layer

          
      ELSE


! DO 1D calculation


         IF (LLFIRST_1D) THEN
         
         
            IK = NINT((ZY(2) + ZTHETA_TAN)/PDSEP)+1
            IK = MIN(MAX(1,IK),KHORIZ-1)
            
            ZA_PATH(IN,ISIDE) = (1.0_JPRB+1.0E-6_JPRB*PREFRAC(I,IK))*((ZY(1)+ZRTAN)*SIN(ZY(3)))

            PA_PATH_PRIME(IN,ISIDE) = ZA_PATH(IN,ISIDE)* &
          &  (1.0E-6_JPRB/(1.0_JPRB+1.0E-6_JPRB*PREFRAC(I,IK))*PREFRAC_PRIME(I,IK) + &
          &  (ZY_PRIME(1)+ZRTAN_PRIME)/(ZY(1)+ZRTAN) + &
          &  COS(ZY(3))/SIN(ZY(3))*ZY_PRIME(3) ) 
                        
            ZAVAL = ZA_PATH(IN,ISIDE)
            ZAVAL_PRIME = PA_PATH_PRIME(IN,ISIDE)            

            ZAVAL = PA(IN)
            ZAVAL_PRIME = 0.0_JPRB
                       
                        
            ZALPHA_HALF(ISIDE) = ZY(4)
            ZALPHA_HALF_PRIME(ISIDE) = ZY_PRIME(4)
            
            
            
            LLFIRST_1D = .FALSE.
            
          ENDIF     

! Continue with 1D bending angle calculation

         
         IF ( I == IBOT) THEN 
      
! we are doing a 1d calc for entire ray path
            
            LLONE_D_CALC = .TRUE.             
            ZREF_LOW = PREFRAC(I,IK)*EXP(-ZKVAL(I,IK)*(PA(IN)-PNR(I,IK)))
            
            ZREF_LOW_PRIME = ZREF_LOW*               &
                 & (PREFRAC_PRIME(I,IK)/PREFRAC(I,IK) -  &
                 &  ZKVAL_PRIME(I,IK)*(PA(IN)-PNR(I,IK)) + &
                 &  ZKVAL(I,IK)*PNR_PRIME(I,IK))  

            ZA_PATH(IN,ISIDE) = PA(IN)
            PA_PATH_PRIME(IN,ISIDE) = 0.0_JPRB

            ZAVAL = PA(IN)
            ZAVAL_PRIME = 0.0_JPRB
                         
            ZNR_LOW = PA(IN)
            ZNR_LOW_PRIME = 0.0_JPRB


         ELSE 
      
            ZREF_LOW = PREFRAC(I,IK)
            ZREF_LOW_PRIME = PREFRAC_PRIME(I,IK)
             
            ZNR_LOW  = PNR(I,IK) 
            ZNR_LOW_PRIME = PNR_PRIME(I,IK)
                  
         ENDIF


         IF ((PREFRAC(I+1,IK)-PREFRAC(I,IK)) > -1.0E-10_JPRB) THEN  
!
! Allow the refractivity to increase with height when calculating bending angle 
! Occurs in ~ 8% of cases.

! Assume a constant gradient 
    
             ZDN_DX = (PREFRAC(I+1,IK)-PREFRAC(I,IK))/(PNR(I+1,IK)-PNR(I,IK))
     
             ZDN_DX_PRIME = (PREFRAC_PRIME(I+1,IK)-PREFRAC_PRIME(I,IK))/(PNR(I+1,IK)-PNR(I,IK)) - &
           & ZDN_DX/(PNR(I+1,IK)-PNR(I,IK))*(PNR_PRIME(I+1,IK)-PNR_PRIME(I,IK))
       
      
             ZTUP = SQRT( PNR(I+1,IK)-PA(IN))       
             ZTUP_PRIME = 0.5_JPRB/SQRT( PNR(I+1,IK)-PA(IN))*PNR_PRIME(I+1,IK)
          
             ZTLOW = 0.0_JPRB
             ZTLOW_PRIME = 0.0_JPRB
       
             IF (I > IBOT)  THEN
       
                ZTLOW = SQRT( PNR(I,IK)-PA(IN))
                ZTLOW_PRIME = 0.5_JPRB/SQRT( PNR(I,IK)-PA(IN))*PNR_PRIME(I,IK)

             ENDIF
                
             ZDALPHA  = - 1.0E-6_JPRB*SQRT(2.0_JPRB*PA(IN))* ZDN_DX*(ZTUP-ZTLOW)
       
             ZDALPHA_PRIME  = - 1.0E-6_JPRB*SQRT(2.0_JPRB*PA(IN))* &
       &     (ZDN_DX_PRIME*(ZTUP-ZTLOW) + ZDN_DX*(ZTUP_PRIME-ZTLOW_PRIME))
            
      
         ELSE


             ZTLOW = 0.0_JPRB
             ZTLOW_PRIME = 0.0_JPRB 
       
       
             IF (I > IBOT) THEN
         
               ZTLOW = SQRT(MAX(ZKVAL(I,IK)*(PNR(I,IK) - ZAVAL),1.0E-10_JPRB))
            
               IF (ZKVAL(I,IK)*(PNR(I,IK) - ZAVAL) > 1.0E-10_JPRB) THEN
            
                 ZTLOW_PRIME = 0.5_JPRB*(ZKVAL_PRIME(I,IK)*(PNR(I,IK)-ZAVAL) + &
             &   ZKVAL(I,IK)*(PNR_PRIME(I,IK)-ZAVAL_PRIME))/ZTLOW
               
               ELSE
            
                  ZTLOW_PRIME = 0.0_JPRB                
                
               ENDIF                  

             ENDIF 
 
             ZTUP = SQRT(MAX(ZKVAL(I,IK)*(PNR(I+1,IK)-ZAVAL),1.0E-10_JPRB))
  
             IF (ZKVAL(I,IK)*(PNR(I+1,IK)-ZAVAL) > 1.0E-10_JPRB) THEN 
 
               ZTUP_PRIME = 0.5_JPRB*(ZKVAL_PRIME(I,IK)*(PNR(I+1,IK)-ZAVAL) + &
         &     ZKVAL(I,IK)*(PNR_PRIME(I+1,IK)-ZAVAL_PRIME))/ZTUP

             ELSE
            
               ZTUP_PRIME = 0.0_JPRB
            
             ENDIF   


! calculate the error functions within this routine rather than an external function call.


            IF (I == IBOT) THEN
                                   
               ZERF_LOW = 0.0_JPRB
            
               ZERF_LOW_PRIME = 0.0_JPRB
                                      
               ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*ZTUP)
            
               ZT_PRIME = - ZT/(1.0_JPRB+0.47047_JPRB*ZTUP)*0.47047_JPRB*ZTUP_PRIME
                        
               ZERF_UP= &
            &1.0_JPRB-(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(ZTUP*ZTUP))
            
               ZERF_UP_PRIME = &
           &-(0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*ZT)*ZT)*EXP(-(ZTUP*ZTUP))*ZT_PRIME + &
           & (0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(ZTUP*ZTUP))&
           &*2.0_JPRB*ZTUP*ZTUP_PRIME
            
            ELSEIF (I > IBOT .AND. I < KLEV-1) THEN
                    
! lower
               ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*ZTLOW)            
               ZT_PRIME = - ZT/(1.0_JPRB+0.47047_JPRB*ZTLOW)*0.47047_JPRB*ZTLOW_PRIME
            
               ZERF_LOW = -(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(ZTLOW*ZTLOW))
             
               ZERF_LOW_PRIME = &
          &  -(0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*ZT)*ZT)*EXP(-(ZTLOW*ZTLOW))*ZT_PRIME + &
          &  (0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)* &
          &  ZT*EXP(-(ZTLOW*ZTLOW))*2.0_JPRB*ZTLOW*ZTLOW_PRIME

! upper

               ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*ZTUP)
               ZT_PRIME = - ZT/(1.0_JPRB+0.47047_JPRB*ZTUP)*0.47047_JPRB*ZTUP_PRIME

            
               ZERF_UP= -(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(ZTUP*ZTUP))            
            
               ZERF_UP_PRIME = &
          &  -(0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*ZT)*ZT)*&
          &   EXP(-(ZTUP*ZTUP))*ZT_PRIME + &
          &  (0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(ZTUP*ZTUP))* &
          &   2.0_JPRB*ZTUP*ZTUP_PRIME
                        
            ELSE
         
               ZERF_UP = 0.0_JPRB
               ZERF_UP_PRIME = 0.0_JPRB 
         
               ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*ZTLOW)            
               ZT_PRIME = - ZT/(1.0_JPRB+0.47047_JPRB*ZTLOW)*0.47047_JPRB*ZTLOW_PRIME
            
               ZERF_LOW = -(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(ZTLOW*ZTLOW))
             
               ZERF_LOW_PRIME = &
           &-(0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*ZT)*ZT)*&
           &EXP(-(ZTLOW*ZTLOW))*ZT_PRIME + &
           &(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(ZTLOW*ZTLOW)) &
           &*2.0_JPRB*ZTLOW*ZTLOW_PRIME
                  
                                 
            ENDIF          
         
          
            ZDIFF_ERF = ZERF_UP - ZERF_LOW 
            ZDIFF_ERF_PRIME = ZERF_UP_PRIME - ZERF_LOW_PRIME
         


! bending angle          
         
         
            ZDALPHA    =  &
        & + 1.0E-6_JPRB * ZROOT_HALFPI* SQRT(ZAVAL*ZKVAL(I,IK)) & 
        & * ZREF_LOW*EXP(ZKVAL(I,IK)*(ZNR_LOW-ZAVAL))*ZDIFF_ERF 
 
 
            ZDALPHA_PRIME = ZDALPHA*(  &
                      & ZREF_LOW_PRIME/MAX(1.0E-10_JPRB,ZREF_LOW)  + &
                      &        ZDIFF_ERF_PRIME/MAX(1.0E-10_JPRB,ZDIFF_ERF) + &
                      &        (0.5_JPRB/ZAVAL - ZKVAL(I,IK))*ZAVAL_PRIME + &
                      &        (ZNR_LOW -ZAVAL + 0.5_JPRB/ZKVAL(I,IK))*ZKVAL_PRIME(I,IK) + &
                      &        ZKVAL(I,IK)*ZNR_LOW_PRIME ) 
        


           ENDIF


          ZALPHA_HALF(ISIDE) = ZALPHA_HALF(ISIDE) + ZDALPHA 
          ZALPHA_HALF_PRIME(ISIDE) = ZALPHA_HALF_PRIME(ISIDE) + ZDALPHA_PRIME  


        ENDIF 
      
      IF (LL_INTERCEPT) EXIT   ! the model level loop                                
                  
      ENDDO  ! i the layers

      IF (LL_INTERCEPT) EXIT   ! the iside loop              

! if we performed a 1d calculation don't evaluate iside = 2

     
      IF (LLONE_D_CALC) THEN
      
         ZALPHA_HALF(2) = ZALPHA_HALF(1)

         ZALPHA_HALF_PRIME(2) = ZALPHA_HALF_PRIME(1)
          
         EXIT  ! exiting the iside loop
     
     ENDIF      


   ENDDO ! iside


! the total bending angle adding both sides

   IF (LL_INTERCEPT) THEN
   
      PALPHA_PRIME(IN) = RMDI   
   
   ELSE
       
      ZALPHA(IN) = ZALPHA_HALF(1) + ZALPHA_HALF(2) 
   
      PALPHA_PRIME(IN) = ZALPHA_HALF_PRIME(1) + ZALPHA_HALF_PRIME(2)
   
   ENDIF 

   
ENDDO OBLOOP


! we're not using the impact variation

PA_PATH_PRIME = 0.0_JPRB

IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHARKM2TL',1,ZHOOK_HANDLE)

END SUBROUTINE GPSCALC_ALPHARKM2TL
