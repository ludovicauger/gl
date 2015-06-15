!**************************************************************
! calculate the bending angle "alpha" for impact parameters a

SUBROUTINE GPSCALC_ALPHARKM2(KOBS,    & ! no.of observations
                           & klev,    & ! no. of vertical levels
                           & khoriz,  & ! no. of horizontal layers  ODD
                           & ksplit,  &  
                           & pdsep,   & ! the angular spacing 
                           & pa,      & ! impact parameter values
                           & prefrac, & ! refractivity
                           & pradius, & ! radius values
                           & pnr,     &
                           & proc,    &
                           & pz_2d,   &
                           & pa_path, &
                           & palpha,  &
                           & K_LEVM,  &
                           & P_PWT)   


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
!     1) fcserf calculates the Gaussian error function
!     2) gpspderivs evaluates the derivs for the Runge-Kutta

!**   MODIFICATIONS
!     -------------
!     Sean Healy      2005/08/01 : Original
!     Sean Healy      2012/07/13 : use mid point method and calc.grads in this routine
!     -------------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMANCS  , ONLY : RMDI 
USE YOMCST   , ONLY : RPI
USE YOMLIMB  , ONLY : DN_DX_MAX


IMPLICIT NONE


! subroutine args. 

INTEGER(KIND=JPIM), INTENT(IN)  :: KOBS                 ! size of ob. vector
INTEGER(KIND=JPIM), INTENT(IN)  :: KLEV                 ! no. of refractivity levels
INTEGER(KIND=JPIM), INTENT(IN)  :: KHORIZ               ! no. of horizontal locations
INTEGER(KIND=JPIM), INTENT(IN)  :: KSPLIT
REAL(KIND=JPRB),    INTENT(IN)  :: PDSEP                ! angular spacing of grid
REAL(KIND=JPRB),    INTENT(IN)  :: PA(KOBS)             ! impact parameter 
REAL(KIND=JPRB),    INTENT(IN)  :: PREFRAC(KLEV,KHORIZ) ! refractivity values on levels
REAL(KIND=JPRB),    INTENT(IN)  :: PRADIUS(KLEV,KHORIZ) ! radius values
REAL(KIND=JPRB),    INTENT(IN)  :: PNR(KLEV,KHORIZ)
REAL(KIND=JPRB),    INTENT(IN)  :: PROC                 ! radius of curvature
REAL(KIND=JPRB),    INTENT(IN)  :: PZ_2D
REAL(KIND=JPRB),    INTENT(OUT) :: PA_PATH(KOBS,2)        
REAL(KIND=JPRB),    INTENT(OUT) :: PALPHA(KOBS)         ! path length

INTEGER(KIND=JPIM), INTENT(OUT) :: K_LEVM(KOBS) ! for the EnKF                   
REAL(KIND=JPRB)   , INTENT(OUT) :: P_PWT(KOBS)  ! for the EnKF

! local variables

INTEGER(KIND=JPIM) :: I,J,IN,IBOT,JBOT,IKBOT,ISIDE,IK,IKP1,IN_2D,IKCEN,JJ,ISPLIT,I_BELOW
REAL(KIND=JPRB), PARAMETER :: ZHMAX = 5.0E4_JPRB
REAL(KIND=JPRB), PARAMETER :: ZHMIN = 1.0E2_JPRB
REAL(KIND=JPRB) :: ZRAD,ZDNDR
REAL(KIND=JPRB) :: ZHWT1,ZHWT2
REAL(KIND=JPRB) :: ZAMULT
REAL(KIND=JPRB) :: ZH,ZH2,ZHUSE,ZH_UP
REAL(KIND=JPRB) :: ZY(4),ZYT(4)
REAL(KIND=JPRB) :: ZDYDH(4)
REAL(KIND=JPRB) :: ZTHETA_TAN,ZTHETA_MIN,ZTHETA_MAX
REAL(KIND=JPRB) :: ZDR_MAX,ZDR_DTHETA,ZRTAN,ZDR
REAL(KIND=JPRB) :: ZALPHA_HALF(2)
REAL(KIND=JPRB) :: ZKVAL(KLEV-1,KHORIZ)
REAL(KIND=JPRB) :: ZTLOW,ZTUP,ZDALPHA,ZROOT_HALFPI
REAL(KIND=JPRB) :: ZERF_UP,ZERF_LOW,ZT,ZDIFF_ERF,ZNR_LOW,ZREF_LOW,ZAVAL
REAL(KIND=JPRB) :: ZRAD_UP,ZRAD_LOW,ZREF_UP,ZKVAL_THETA,ZDNDR2,ZDN_DX,ZED
LOGICAL :: LLFIRST_1D,LLEAVING,LLONE_D_CALC,LL_INTERCEPT
REAL(KIND=JPRB) :: ZHOOK_HANDLE


IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHARKM2',0,ZHOOK_HANDLE)


! the central profile kcen


IKCEN = KHORIZ/2 + 1
ZTHETA_TAN = REAL(IKCEN-1)*PDSEP 
ZTHETA_MIN = -ZTHETA_TAN
ZTHETA_MAX =  ZTHETA_TAN


! set the kvals used in the 1d calculation

ZKVAL(:,:) = 1.5E-4_JPRB ! climatological value 

DO I = 1,KLEV-1

   DO J = 1, KHORIZ
   
      IF (PREFRAC(I,J) > 0.0_JPRB .AND. PREFRAC(I+1,J) > 0.0_JPRB) THEN
   
       ZKVAL(I,J) = LOG(PREFRAC(I,J)/PREFRAC(I+1,J))/MAX((PNR(I+1,J) - PNR(I,J)),1.0_JPRB)
       ZKVAL(I,J) = MAX(1.0E-6_JPRB,ZKVAL(I,J))
       ZKVAL(I,J) = MIN(ZKVAL(I,J),(DN_DX_MAX/PREFRAC(I,J)))
      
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

   IF ((PNR(IKBOT,IKCEN) - PNR(IKBOT-1,IKCEN)) < 10.0_JPRB) EXIT 

   IKBOT = IKBOT - 1

ENDDO
 
JBOT = MAX(JBOT,IKBOT)


! set the outputs to missing

PALPHA(:)=RMDI
PA_PATH(:,:)= RMDI
P_PWT(:)   = RMDI   !

ZROOT_HALFPI = SQRT(0.5_JPRB*RPI)

OBLOOP: DO IN=1,KOBS
      
   IF (PA(IN) < PNR(JBOT,IKCEN) .OR. PA(IN) > PNR(KLEV,IKCEN)) CYCLE  
         
   IBOT = JBOT

   DO 

      IF (PNR(IBOT+1,IKCEN) - PA(IN) > 1.0_JPRB) EXIT 

      IBOT=IBOT+1

   ENDDO

! calculate the radius at tangent point   

   ZRAD = 0.5_JPRB*(PRADIUS(IBOT,IKCEN)+PRADIUS(IBOT+1,IKCEN))
   ZDNDR = 1.0E-6_JPRB*(PREFRAC(IBOT+1,IKCEN)-PREFRAC(IBOT,IKCEN))/ &
               &  (PRADIUS(IBOT+1,IKCEN)-PRADIUS(IBOT,IKCEN)) 
  
   IF ( ZRAD*ZDNDR > -1.0_JPRB) THEN
  
       ZRTAN = PRADIUS(IBOT,IKCEN) + &
             & (PA(IN)-PNR(IBOT,IKCEN))/(1.0_JPRB + ZRAD*ZDNDR)

   ELSE
   
       ZRTAN = ZRAD   ! probably in a super-refracting layer
       
   ENDIF   
   
! if zrtan is within a 1 m of upper level set to upper level
   
   IF ((ZRTAN - PRADIUS(IBOT+1,IKCEN)) > -1.0_JPRB) THEN

       IBOT = IBOT + 1
          
       ZRTAN = PRADIUS(IBOT,IKCEN)
       
   ENDIF     

! save the tangent level number for the EnKF
 
   K_LEVM(IN) = IBOT
   
! for computing the pressure at the tangent point   
   
   P_PWT(IN) = (PRADIUS(IBOT+1,IKCEN)-ZRTAN)/ &
&  MAX(1.0_JPRB,(PRADIUS(IBOT+1,IKCEN)-PRADIUS(IBOT,IKCEN)))

   P_PWT(IN) = MIN(MAX(P_PWT(IN),0.0_JPRB),1.0_JPRB)

! don't calculate BA's that may hit orography 
        
   I_BELOW = 0
   
   DO I = IKCEN-1, IKCEN+1
   
      IF (PREFRAC(IBOT,I) < 0.0_JPRB .OR.PREFRAC(IBOT,I) == RMDI) I_BELOW = I_BELOW + 1
      
   ENDDO
   
   IF (I_BELOW /= 0) CYCLE    
                       

!  set bending angle value  

   ZALPHA_HALF(:) = 0.0_JPRB
   
   LL_INTERCEPT = .FALSE.

   DO ISIDE = 1,2 
      
      PA_PATH(IN,ISIDE) = PA(IN)
      LLFIRST_1D = .TRUE.
      LLONE_D_CALC = .FALSE.
      ZAMULT = 1.0_JPRB
      IF (ISIDE == 2) ZAMULT  = -1.0_JPRB
      

! initialise vector


      ZY(1) = 0.0_JPRB           ! height above tangent point           
      ZY(2) = 0.0_JPRB           ! theta
      ZY(3) = ASIN(1.0_JPRB)     ! thi
      ZY(4) = 0.0_JPRB           ! bending angle 
        
      DO I = IBOT,KLEV-1
        
         IF ( I < MIN(IN_2D,KLEV-1)) THEN  
       
! set the set the splitting  

            ISPLIT = KSPLIT

! smaller steps near tangent point.

            IF (I - IBOT < 2) ISPLIT = 2*KSPLIT


            IF (I == IBOT) THEN
         
               IK = IKCEN         

               ZDR_MAX = (PRADIUS(I+1,IK)- ZRTAN)/REAL(ISPLIT) 
                
               ZH = SQRT(2.0_JPRB*PRADIUS(IBOT,IK)*ZDR_MAX)
            
            ELSE 
 
               IK = INT((ZY(2) + ZTHETA_TAN)/PDSEP)+1
               IK = MIN(MAX(1,IK),KHORIZ)
      
               IF ((PREFRAC(I,IK) < 0.0_JPRB)   .OR.&
               &PREFRAC(I,IK) == RMDI) THEN 
      
                  LL_INTERCEPT = .TRUE.
      
               ELSE
      
               ZDR_MAX = (PRADIUS(I+1,IK)- PRADIUS(I,IK))/REAL(ISPLIT)               
               ZH_UP = SQRT(2.0_JPRB*PRADIUS(I,IK)*ZDR_MAX)                                        
               ZH = ZDR_MAX/MAX(COS(ZY(3)),1.0E-10_JPRB)        
               ZH = MIN(ZH_UP,ZH) 
        
            ENDIF 

            ENDIF

            IF (LL_INTERCEPT) EXIT 

! estimate the step-length        

                 
! limit to horizontal distance between grid points


            ZH = MAX(MIN(ZH,ZHMAX),ZHMIN)          
         
            ZH2 = 0.5_JPRB*ZH


! now calculate the path with a RUNGE-KUTTA

            LLEAVING = .FALSE. 
         
            DO  J = 1,ISPLIT 
                 
                DO JJ = 1, 2 
                            
                   ZYT(:) = ZY(:)  
            
                   IF (JJ == 2) ZYT(:) = ZYT(:) + ZDYDH(:)*ZH2   ! use gradients from jj=1 loop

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

                   IF (LL_INTERCEPT) EXIT

! horizontal weighting factor               
            
                   IF ( ZYT(2) < ZTHETA_MAX .AND. ZYT(2) > ZTHETA_MIN) THEN
                           
                       ZHWT1 = (REAL(IK)*PDSEP - (ZYT(2)+ZTHETA_TAN))/PDSEP    
                       ZHWT2 = 1.0_JPRB - ZHWT1
            
                   ELSEIF (ZYT(2) < ZTHETA_MIN) THEN            
            
                       ZHWT1 = 1.0_JPRB
                       ZHWT2 = 0.0_JPRB
               
                   ELSEIF (ZYT(2) > ZTHETA_MAX) THEN
                       
                       ZHWT1 = 0.0_JPRB
                       ZHWT2 = 1.0_JPRB
               
                   ENDIF
!   
! calculate the gradients at that point
!

                   ZDYDH(1) = MAX(1.0E-10_JPRB,COS(ZYT(3)))       

                   ZDYDH(2) = ZAMULT*SIN(ZYT(3))/(ZYT(1)+ZRTAN)

!
! interpolate refractivity and radius to point in plane.
!
    
                   ZREF_UP  = ZHWT1*PREFRAC(I+1,IK)+ZHWT2*PREFRAC(I+1,IKP1)
                   ZREF_LOW = ZHWT1*PREFRAC(I,IK) + ZHWT2*PREFRAC(I,IKP1)

                   ZRAD_UP = ZHWT1*PRADIUS(I+1,IK)+ZHWT2*PRADIUS(I+1,IKP1)
                   ZRAD_LOW = ZHWT1*PRADIUS(I,IK) + ZHWT2*PRADIUS(I,IKP1)
   
! estimate radial gradient
   
                   IF ((ZREF_UP - ZREF_LOW) > -1.0E-10_JPRB) THEN
      
                      ZDNDR2 = 1.0E-6_JPRB*(ZREF_UP-ZREF_LOW)/(ZRAD_UP-ZRAD_LOW)  ! +ve refrac gradient
   
                   ELSE
   
                      ZKVAL_THETA = LOG(ZREF_LOW/ZREF_UP)/(ZRAD_UP-ZRAD_LOW)

                      ZED = MAX(0.0_JPRB,(ZYT(1)+ZRTAN-ZRAD_LOW))
         
                      ZDNDR = - 1.0E-6_JPRB*ZKVAL_THETA*ZREF_LOW*EXP(-ZKVAL_THETA*ZED)

                      ZDNDR2 = MAX(-0.75E-7_JPRB,ZDNDR)
  
                   ENDIF  
  
                   ZDYDH(3) = -SIN(ZYT(3))*(1.0_JPRB/(ZYT(1)+ZRTAN) + ZDNDR2)

                   ZDYDH(4) = - SIN(ZYT(3))*ZDNDR2
  
               ENDDO  ! jj

! ray has intercepted the model surface

               IF (LL_INTERCEPT) EXIT 
        
! update with latest estimate of gradient            
   
               ZYT(:) = ZY(:) + ZDYDH(:)*ZH
            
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
            
               ELSEIF (ZYT(2) < ZTHETA_MIN) THEN            
            
                  ZHWT1 = 1.0_JPRB
                  ZHWT2 = 0.0_JPRB
               
               ELSEIF (ZYT(2) > ZTHETA_MAX) THEN
            
                  ZHWT1 = 0.0_JPRB
                  ZHWT2 = 1.0_JPRB
               
               ENDIF    
                              
                    
! radius of pressure level             

               ZRAD = ZHWT1*PRADIUS(I+1,IK)+ZHWT2*PRADIUS(I+1,IKP1)   
      
            
! if gone over the boundary scale h
            
               IF ( J == ISPLIT .OR. (ZYT(1)+ZRTAN - ZRAD) > 0.0_JPRB ) THEN
            
                  LLEAVING = .TRUE.
            
                  ZDR_DTHETA = 0.0_JPRB
            
                  IF (ZYT(2) < ZTHETA_MAX .AND. ZYT(2) > ZTHETA_MIN) &            
                 & ZDR_DTHETA = (PRADIUS(I+1,IKP1)-PRADIUS(I+1,IK))/PDSEP
        
                  ZHUSE = ZH - (ZYT(1)+ZRTAN-ZRAD)/(ZDYDH(1) - ZDR_DTHETA*ZDYDH(2))

                  ZHUSE = MAX(MIN(ZHUSE,ZHMAX),ZHMIN)
                                             
               ELSE 
            
                  ZHUSE = ZH  
                           
               ENDIF 
         
                        
! update the position vector

               ZY(:) = ZY(:) + ZDYDH(:)*ZHUSE
                   
               IF (LLEAVING) EXIT  

! try to maintain roughly the same radial increment by adjusting h

               IF (J < ISPLIT) THEN
         
               ZDR = (ZRAD-ZY(1)-ZRTAN)/REAL(ISPLIT-J)
         
               ZH = MIN(ZH,ZDR/MAX(COS(ZY(3)),1.0E-10_JPRB))
            
               ZH = MAX(MIN(ZH,ZHMAX),ZHMIN)
            
               ZH2 = 0.5_JPRB*ZH
                                
               ENDIF 

            ENDDO  ! complete path thru ith layer

      ELSE 


! DO 1D calculation


         IF (LLFIRST_1D) THEN
         
            IK = NINT((ZY(2) + ZTHETA_TAN)/PDSEP)+1
            IK = MIN(MAX(1,IK),KHORIZ-1)
            PA_PATH(IN,ISIDE) = &
           &(1.0_JPRB+1.0E-6_JPRB*PREFRAC(I,IK))*((ZY(1)+ZRTAN)*SIN(ZY(3)))
            ZAVAL = PA_PATH(IN,ISIDE)
   
! testing.
   
            ZAVAL = PA(IN)
   
 
            ZALPHA_HALF(ISIDE) = ZY(4)
   
   
            LLFIRST_1D = .FALSE.
            
          ENDIF     

!
! Continue with 1D bending angle calculation
!
         IF ( I == IBOT) THEN 

! we are doing a 1d calc for entire ray path
      
            LLONE_D_CALC = .TRUE. 
            ZREF_LOW = PREFRAC(IBOT,IK)*EXP(-ZKVAL(IBOT,IK)*(PA(IN)-PNR(IBOT,IK)))
            ZAVAL = PA(IN)
            PA_PATH(IN,ISIDE) = PA(IN)  
            ZNR_LOW = PA(IN)
        
         ELSE 
      
            ZREF_LOW = PREFRAC(I,IK) 
            ZNR_LOW  = PNR(I,IK) 
         
         ENDIF

         
         IF ((PREFRAC(I+1,IK)-PREFRAC(I,IK)) > -1.0E-10_JPRB) THEN  
!
! Allow the refractivity to increase with height when calculating bending angle 
! Occurs in ~ 8% of cases.

! Assume a constant gradient 
    
             ZDN_DX = (PREFRAC(I+1,IK)-PREFRAC(I,IK))/(PNR(I+1,IK)-PNR(I,IK))
       
             ZTUP = SQRT( PNR(I+1,IK)-PA(IN))       
      
             ZTLOW = 0.0_JPRB
       
             IF (I > IBOT)  ZTLOW = SQRT( PNR(I,IK)-PA(IN))
           
             ZDALPHA  = - 1.0E-6_JPRB*SQRT(2.0_JPRB*PA(IN))* ZDN_DX*(ZTUP-ZTLOW)
      
         ELSE


            ZTLOW = 0.0_JPRB
            IF (I > IBOT) ZTLOW = SQRT(MAX(ZKVAL(I,IK)*(PNR(I,IK) - ZAVAL),1.0E-10_JPRB))

            ZTUP = SQRT(MAX(ZKVAL(I,IK)*(PNR(I+1,IK)-ZAVAL),1.0E-10_JPRB))


! calculate the error functions within this routine rather than an external function call.


            IF (I == IBOT) THEN
                                   
               ZERF_LOW = 0.0_JPRB         
                 
               ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*ZTUP)
            
               ZERF_UP= &
              &1.0_JPRB-(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(ZTUP*ZTUP))            
         
            ELSEIF (I > IBOT .AND. I < KLEV-1) THEN
                    
! lower
               ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*ZTLOW) 
            
               ZERF_LOW = -(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(ZTLOW*ZTLOW)) 

! upper

               ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*ZTUP)
            
               ZERF_UP= -(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(ZTUP*ZTUP))            
                        
            ELSE
         
               ZERF_UP = 0.0_JPRB 
         
               ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*ZTLOW) 
            
               ZERF_LOW = -(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(ZTLOW*ZTLOW)) 
            
            ENDIF     
          
          
            ZDIFF_ERF = ZERF_UP - ZERF_LOW 

! bending angle          
         
            ZDALPHA    =  &
           & 1.0E-6_JPRB * ZROOT_HALFPI* SQRT(ZAVAL*ZKVAL(I,IK)) & 
           & * ZREF_LOW*EXP(ZKVAL(I,IK)*(ZNR_LOW-ZAVAL))*ZDIFF_ERF 
 
 
         ENDIF 
 
         ZALPHA_HALF(ISIDE) = ZALPHA_HALF(ISIDE) + ZDALPHA 
          

      ENDIF 
      
      IF (LL_INTERCEPT) EXIT   ! the model level loop                                
          
      ENDDO  ! i the layers
      
      IF (LL_INTERCEPT) EXIT   ! the iside loop              

! if we performed a 1d calculation don't evaluate iside = 2

     
      IF (LLONE_D_CALC) THEN
      
         ZALPHA_HALF(2) = ZALPHA_HALF(1)
          
         EXIT  ! exiting the iside loop
     
     ENDIF      


   ENDDO ! iside

! the total bending angle adding both sides

   IF (LL_INTERCEPT) THEN

! hit the model orography along 2d path

      PALPHA(IN) = RMDI
   
   ELSE
       
      PALPHA(IN) = ZALPHA_HALF(1) + ZALPHA_HALF(2) 
      
   ENDIF  
     
   
ENDDO OBLOOP

IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHARKM2',1,ZHOOK_HANDLE)

END SUBROUTINE GPSCALC_ALPHARKM2
