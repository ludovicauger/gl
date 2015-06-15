!**************************************************************
! calculate the bending angle "alpha" for impact parameters a

SUBROUTINE GPSCALC_ALPHARKM2AD(KOBS,   &  ! no.of observations
                             & klev,   &  ! no. of vertical levels
                             & khoriz, &  ! no. of horizontal layers  ODD
                             & ksplit, &
                             & pdsep,  &  ! the angular spacing 
                             & pa,     &  ! impact parameter values
                             & prefrac,&  ! refractivity
                             & prefrac_hat, &
                             & pradius, & ! radius values
                             & pradius_hat, &
                             & pnr, &
                             & pnr_hat, &
                             & proc, &
                             & pz_2d, &
                             & pa_path_hat, &
                             & palpha_hat) ! partial path length along rays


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
    

!**   EXTERNALS
!     ---------
!     1) fcseradi calculates the Gaussian error function
!     2) gpspderivs, gpspderivsad calculates the gradients used in the RK
!**   MODIFICATIONS
!     -------------
!     Sean Healy      2005/08/01 : Original
!     -------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMANCS  , ONLY : RMDI 
USE YOMCST   , ONLY : RPI
USE YOMLIMB, ONLY : DN_DX_MAX

IMPLICIT NONE


! subroutine args. 


INTEGER(KIND=JPIM), INTENT(IN)  :: KOBS           ! size of ob. vector
INTEGER(KIND=JPIM), INTENT(IN)  :: KLEV           ! no. of refractivity levels
INTEGER(KIND=JPIM), INTENT(IN)  :: KHORIZ         ! no. of horizontal locations
INTEGER(KIND=JPIM), INTENT(IN)  :: KSPLIT 
REAL(KIND=JPRB),    INTENT(IN)  :: PDSEP           ! angular spacing of grid
REAL(KIND=JPRB),    INTENT(IN)  :: PA(KOBS)        ! impact parameter - NOW assumed to be on pressure levels
REAL(KIND=JPRB),    INTENT(IN)  :: PREFRAC(KLEV,KHORIZ)   ! refractivity values on levels
REAL(KIND=JPRB),    INTENT(INOUT)  :: PREFRAC_HAT(KLEV,KHORIZ)   ! refractivity values on levels
REAL(KIND=JPRB),    INTENT(IN)  :: PRADIUS(KLEV,KHORIZ)   ! radius values
REAL(KIND=JPRB),    INTENT(INOUT)  :: PRADIUS_HAT(KLEV,KHORIZ)   ! radius values
REAL(KIND=JPRB),    INTENT(IN)  :: PNR(KLEV,KHORIZ)
REAL(KIND=JPRB),    INTENT(INOUT)  :: PNR_HAT(KLEV,KHORIZ)
REAL(KIND=JPRB),    INTENT(IN)  :: PROC                   ! radius of curvature
REAL(KIND=JPRB),    INTENT(IN)  :: PZ_2D
REAL(KIND=JPRB),    INTENT(INOUT) :: PA_PATH_HAT(KOBS,2)        
REAL(KIND=JPRB),    INTENT(INOUT) :: PALPHA_HAT(KOBS)   ! path length
                       

! local variables


INTEGER(KIND=JPIM) :: I,J,JJ,IN,IBOT,JBOT,IKBOT,ISIDE,IK,IKP1,IBOT_OLD,JDUM,ISPLIT,I_BELOW
INTEGER(KIND=JPIM) :: IKCEN
REAL(KIND=JPRB), PARAMETER :: ZHMAX = 5.0E4_JPRB
REAL(KIND=JPRB), PARAMETER :: ZHMIN = 1.0E2_JPRB
REAL(KIND=JPRB) :: ZRAD(KLEV,2*KSPLIT),ZDNDR
REAL(KIND=JPRB) :: ZRAD_HAT,ZDNDR_HAT
REAL(KIND=JPRB) :: ZHWT1,ZHWT2
REAL(KIND=JPRB) :: ZHWT1_HAT,ZHWT2_HAT
REAL(KIND=JPRB) :: ZAMULT
REAL(KIND=JPRB) :: ZH(KLEV,2*KSPLIT),ZH2,ZHUSE(KLEV,2*KSPLIT),ZHNEW,ZH_UP(KLEV)
REAL(KIND=JPRB) :: ZH_HAT,ZH2_HAT,ZHUSE_HAT,ZHNEW_HAT,ZH_UP_HAT
REAL(KIND=JPRB) :: ZY(4,KLEV,2*KSPLIT),ZYT_SAVE(4,KLEV,2*KSPLIT),ZYT(4)
REAL(KIND=JPRB) :: ZY_HAT(4),ZYT_HAT(4)
REAL(KIND=JPRB) :: ZDYDH(4,KLEV,2*KSPLIT),ZDYDH_SAVE(4,KLEV,2*KSPLIT),ZDYDH_TMP
REAL(KIND=JPRB) :: ZDYDH_HAT(4)
REAL(KIND=JPRB) :: ZTHETA_TAN,ZTHETA_MIN,ZTHETA_MAX
REAL(KIND=JPRB) :: ZDR_MAX,ZDR_DTHETA(KLEV),ZRTAN,ZDR(KLEV,2*KSPLIT)
REAL(KIND=JPRB) :: ZDR_MAX_HAT,ZDR_DTHETA_HAT,ZRTAN_HAT,ZDR_HAT
REAL(KIND=JPRB) :: ZALPHA_HALF(2)
REAL(KIND=JPRB) :: ZALPHA_HALF_HAT(2)
REAL(KIND=JPRB) :: ZKVAL(KLEV-1,KHORIZ),ZKVAL_SAVE(KLEV-1,KHORIZ)
REAL(KIND=JPRB) :: ZKVAL_HAT(KLEV-1,KHORIZ)
REAL(KIND=JPRB) :: ZTLOW(KLEV),ZTUP(KLEV),ZDALPHA(KLEV),ZROOT_HALFPI
REAL(KIND=JPRB) :: ZTLOW_HAT,ZTUP_HAT,ZDALPHA_HAT
REAL(KIND=JPRB) :: ZERF_UP(KLEV),ZERF_LOW(KLEV),ZTL(KLEV),ZTU(KLEV),ZDIFF_ERF(KLEV)
REAL(KIND=JPRB) :: ZNR_LOW(KLEV),ZREF_LOW_1D(KLEV),ZAVAL
REAL(KIND=JPRB) :: ZERF_UP_HAT,ZERF_LOW_HAT,ZT_HAT,ZDIFF_ERF_HAT,ZNR_LOW_HAT,ZAVAL_HAT
REAL(KIND=JPRB) :: ZRAD_UP,ZRAD_LOW,ZREF_UP,ZREF_LOW,ZKVAL_THETA,ZDNDR2,ZDN_DX(KLEV),ZED
REAL(KIND=JPRB) :: ZRAD_UP_HAT,ZRAD_LOW_HAT,ZREF_UP_HAT,ZREF_LOW_HAT,ZKVAL_THETA_HAT,ZDNDR2_HAT,ZDN_DX_HAT,ZED_HAT


REAL(KIND=JPRB) :: ZALPHA(KOBS),ZA_PATH(KOBS,2)
INTEGER(KIND=JPIM) :: IN_2D
INTEGER(KIND=JPIM) :: ISTEP(KLEV)
LOGICAL :: LLFIRST_1D,LLEAVING,LLONE_D_CALC,LL_INTERCEPT

REAL(KIND=JPRB) :: ZHOOK_HANDLE


IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHARKM2AD',0,ZHOOK_HANDLE)


!initialise local adjoint variables


ZALPHA_HALF_HAT(:) = 0.0_JPRB 

! 1d

ZDALPHA_HAT = 0.0_JPRB
ZERF_UP_HAT = 0.0_JPRB
ZERF_LOW_HAT = 0.0_JPRB
ZREF_LOW_HAT = 0.0_JPRB
ZDIFF_ERF_HAT = 0.0_JPRB
ZT_HAT = 0.0_JPRB
ZNR_LOW_HAT = 0.0_JPRB
ZAVAL_HAT = 0.0_JPRB
ZKVAL_HAT = 0.0_JPRB
ZTLOW_HAT = 0.0_JPRB
ZTUP_HAT = 0.0_JPRB

! 2d

ZRTAN_HAT = 0.0_JPRB
ZY_HAT(:) = 0.0_JPRB
ZYT_HAT(:) = 0.0_JPRB
ZH2_HAT = 0.0_JPRB
ZH_HAT = 0.0_JPRB
ZHNEW_HAT = 0.0_JPRB
ZHUSE_HAT = 0.0_JPRB
ZHWT1_HAT = 0.0_JPRB
ZHWT2_HAT = 0.0_JPRB
ZRAD_HAT   = 0.0_JPRB

ZDYDH_HAT(:) = 0.0_JPRB
ZDR_MAX_HAT = 0.0_JPRB
ZDR_DTHETA_HAT = 0.0_JPRB
ZRAD_HAT = 0.0_JPRB
ZDNDR_HAT = 0.0_JPRB
ZHWT1_HAT = 0.0_JPRB
ZHWT2_HAT = 0.0_JPRB
ZDR_HAT = 0.0_JPRB
ZH_UP_HAT = 0.0_JPRB

ZRAD_UP_HAT = 0.0_JPRB
ZRAD_LOW_HAT = 0.0_JPRB
ZREF_UP_HAT = 0.0_JPRB
ZKVAL_THETA_HAT = 0.0_JPRB
ZDNDR2_HAT = 0.0_JPRB
ZDN_DX_HAT = 0.0_JPRB
ZED_HAT = 0.0_JPRB

! the central profile kcen


! we're not using the impact parameter variation.

PA_PATH_HAT = 0.0_JPRB        

IKCEN = KHORIZ/2 + 1
ZTHETA_TAN = REAL(IKCEN-1)*PDSEP 
ZTHETA_MIN = -ZTHETA_TAN
ZTHETA_MAX =  ZTHETA_TAN


ZKVAL(:,:) = 1.5E-4_JPRB ! climatological value 
ZKVAL_SAVE(:,:) = ZKVAL(:,:)

DO I = 1,KLEV-1

   DO J = 1, KHORIZ
   
      IF (PREFRAC(I,J) > 0.0_JPRB .AND. PREFRAC(I+1,J) > 0.0_JPRB) THEN
   
        ZKVAL(I,J) = LOG(PREFRAC(I,J)/PREFRAC(I+1,J))/MAX((PNR(I+1,J) - PNR(I,J)),1.0_JPRB)      

        ZKVAL_SAVE(I,J) = ZKVAL(I,J) ! before limiting value
      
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


ZALPHA(:)=RMDI
ZA_PATH(:,:)= RMDI


ZROOT_HALFPI = SQRT(0.5_JPRB*RPI)

OBLOOP: DO IN=1,KOBS
              
   IF (PA(IN) < PNR(JBOT,IKCEN) .OR. PA(IN) > PNR(KLEV,IKCEN)) CYCLE  

! if the departure is missing cycle loop
        
   IF (PALPHA_HAT(IN) == RMDI) CYCLE
   
! adjoint code
    
   ZALPHA_HALF_HAT(1) = ZALPHA_HALF_HAT(1) + PALPHA_HAT(IN)
   ZALPHA_HALF_HAT(2) = ZALPHA_HALF_HAT(2) + PALPHA_HAT(IN)
   PALPHA_HAT(IN) = 0.0_JPRB
      
   IBOT = JBOT

   DO 
    IF (PNR(IBOT+1,IKCEN) - PA(IN) > 1.0_JPRB) EXIT   ! assuming "a" is on one of the pressure levels
    IBOT=IBOT+1
   ENDDO

! calculate the radius at tangent point   

   ZRAD(1,1) = 0.5_JPRB*(PRADIUS(IBOT,IKCEN)+PRADIUS(IBOT+1,IKCEN))   
   
   ZDNDR = 1.0E-6_JPRB*(PREFRAC(IBOT+1,IKCEN)-PREFRAC(IBOT,IKCEN))/ &
         & (PRADIUS(IBOT+1,IKCEN)-PRADIUS(IBOT,IKCEN)) 
  
                   
   IF ( ZRAD(1,1)*ZDNDR > -1.0_JPRB) THEN
  
       ZRTAN = PRADIUS(IBOT,IKCEN) + &
             & (PA(IN)-PNR(IBOT,IKCEN))/(1.0_JPRB + ZRAD(1,1)*ZDNDR)

   ELSE
   
       ZRTAN = ZRAD(1,1)   ! probably in a super-refracting layer
              
   ENDIF                

! if zrtan is within a 1 m of upper level set to upper level
   
   IBOT_OLD = IBOT
   
   IF ((ZRTAN - PRADIUS(IBOT+1,IKCEN)) > -1.0_JPRB) THEN
   
       IBOT = IBOT + 1
          
       ZRTAN = PRADIUS(IBOT,IKCEN)
       
   ENDIF     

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
   
      ISTEP(:) = 0
   
      ZA_PATH(IN,ISIDE) = PA(IN)  ! adjoint = ??
      LLFIRST_1D = .TRUE.
      LLONE_D_CALC = .FALSE.  
      ZAMULT = 1.0_JPRB
      IF (ISIDE == 2) ZAMULT  = -1.0_JPRB

! initialise vector

      ZY(1,IBOT,1) = 0.0_JPRB           ! height above tangent point           
      ZY(2,IBOT,1) = 0.0_JPRB           ! theta
      ZY(3,IBOT,1) = ASIN(1.0_JPRB)     ! thi
      ZY(4,IBOT,1) = 0.0_JPRB           ! bending angle 
      
      
      DO I = IBOT,KLEV-1
          
  
         IF ( I < MIN(IN_2D,KLEV-1)) THEN
 
 ! set the set the splitting
  
            ISPLIT = KSPLIT

! smaller steps near tangent point.

            IF (I - IBOT < 2) ISPLIT = 2*KSPLIT

        
            IF (I == IBOT) THEN
         
               IK = IKCEN
               ZDR_MAX = (PRADIUS(I+1,IK)- ZRTAN)/REAL(ISPLIT)                        
               ZH(I,1) = SQRT(2.0_JPRB*PRADIUS(IBOT,IK)*ZDR_MAX)                    
            
            ELSE

               IK = INT((ZY(2,I,1) + ZTHETA_TAN)/PDSEP)+1
               IK = MIN(MAX(1,IK),KHORIZ)
               
               IF ((PREFRAC(I,IK) < 0.0_JPRB)   .OR.&
               &    PREFRAC(I,IK) == RMDI) THEN 
       
                  LL_INTERCEPT = .TRUE.
       
               ELSE
       
               ZDR_MAX = (PRADIUS(I+1,IK)-PRADIUS(I,IK))/REAL(ISPLIT)
            
               ZH_UP(I) = SQRT(2.0_JPRB*PRADIUS(I,IK)*ZDR_MAX)            
               ZH(I,1) = ZDR_MAX/MAX(COS(ZY(3,I,1)),1.0E-10_JPRB)

! physical limit on step size
               
               ZH(I,1) = MIN(ZH_UP(I),ZH(I,1))
       
               ENDIF

            ENDIF

            IF (LL_INTERCEPT) EXIT              

! limit the step-length
         
            IF (ZH(I,1) > ZHMAX) THEN
         
              ZH(I,1) = ZHMAX
            
            ELSEIF (ZH(I,1) < ZHMIN) THEN
         
              ZH(I,1) = ZHMIN    
                     
            ENDIF 


            ZH2 = 0.5_JPRB*ZH(I,1)         
         

! now calculate the path-length with a RUNGE-KUTTA

         
            LLEAVING = .FALSE. 
           
            DO J = 1,ISPLIT          
           
               ISTEP(I) = ISTEP(I) + 1

               DO JJ = 1, 2 
                                   
                  ZYT(:) = ZY(:,I,J)           
   
                  IF (JJ == 2) THEN
  
                     ZYT(:) = ZYT(:) + ZDYDH_SAVE(:,I,J)*ZH2   ! use gradients from jj=1 loop
                     ZYT_SAVE(:,I,J) = ZYT(:)  ! use this in adjoint
  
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

                   IF (LL_INTERCEPT) EXIT  ! leave jj
         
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

                   ZDYDH(1,I,J) = MAX(1.0E-10_JPRB,COS(ZYT(3)))       

                   ZDYDH(2,I,J) = ZAMULT*SIN(ZYT(3))/(ZYT(1)+ZRTAN)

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
  
                   ZDYDH(3,I,J) = -SIN(ZYT(3))*(1.0_JPRB/(ZYT(1)+ZRTAN) + ZDNDR2)

                   ZDYDH(4,I,J) = - SIN(ZYT(3))*ZDNDR2

! need to save this for the adjoint   
   
                   IF (JJ == 1) ZDYDH_SAVE(:,I,J) = ZDYDH(:,I,J)
  
       
               ENDDO  ! jj
       
               IF (LL_INTERCEPT) EXIT    ! exit isplit
       
! update with latest estimate of gradient            
    
               ZYT(:) = ZY(:,I,J) + ZDYDH(:,I,J)*ZH(I,J)
            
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

               ZRAD(I,J) = ZHWT1*PRADIUS(I+1,IK)+ZHWT2*PRADIUS(I+1,IKP1)   
       
            
! if gone over the boundary scale h
            
               IF ( J == ISPLIT .OR. (ZYT(1)+ZRTAN - ZRAD(I,J)) > 0.0_JPRB ) THEN
            
                  LLEAVING = .TRUE.
            
                  ZDR_DTHETA(I) = 0.0_JPRB
            
                  IF (ZYT(2) < ZTHETA_MAX .AND. ZYT(2) > ZTHETA_MIN) &            
                 & ZDR_DTHETA(I) = (PRADIUS(I+1,IKP1)-PRADIUS(I+1,IK))/PDSEP
        
                  ZHUSE(I,J) = ZH(I,J) - (ZYT(1)+ZRTAN-ZRAD(I,J))/(ZDYDH(1,I,J) - ZDR_DTHETA(I)*ZDYDH(2,I,J))

                  ZHUSE(I,J) = MAX(MIN(ZHUSE(I,J),ZHMAX),ZHMIN)
                                             
               ELSE 
            
                  ZHUSE(I,J) = ZH(I,J)  
                           
               ENDIF 
          
                        
! update the position vector

              IF ( J == ISPLIT .OR. LLEAVING) THEN
                        
                 ZY(:,I+1,1) = ZY(:,I,J) + ZDYDH(:,I,J)*ZHUSE(I,J)
            
              ELSE
            
                 ZY(:,I,J+1) = ZY(:,I,J) + ZDYDH(:,I,J)*ZHUSE(I,J)                

              ENDIF   
                    
               IF (LLEAVING) EXIT  

! try to maintain roughly the same radial increment by adjusting h
               IF (J < ISPLIT) THEN

                 ZDR(I,J) = (ZRAD(I,J)-ZY(1,I,J+1)-ZRTAN)/REAL(ISPLIT-J)
                 ZHNEW = MIN(ZH(I,J),ZDR(I,J)/MAX(1.0E-10_JPRB,COS(ZY(3,I,J+1))))            
                 
                 ZH(I,J+1) = MAX(MIN(ZHMAX,ZHNEW),ZHMIN)

                 ZH2 = 0.5_JPRB*ZH(I,J+1)
               
               ENDIF   

            ENDDO  ! complete path thru ith layer


      ELSE


! DO 1D calculation


         IF (LLFIRST_1D) THEN
         
         
            IK = NINT((ZY(2,I,1) + ZTHETA_TAN)/PDSEP)+1
            IK = MIN(MAX(1,IK),KHORIZ-1)
            
            ZA_PATH(IN,ISIDE) = &
           & (1.0_JPRB+1.0E-6_JPRB*PREFRAC(I,IK))*((ZY(1,I,1)+ZRTAN)*SIN(ZY(3,I,1)))
                        
             ZAVAL = ZA_PATH(IN,ISIDE)

! testing
     
            ZAVAL = PA(IN) 
     
            ZALPHA_HALF(ISIDE) = ZY(4,I,1)
            
            LLFIRST_1D = .FALSE.
            
          ENDIF     

         ! Continue with 1D bending angle calculation

         IF ( I == IBOT) THEN 
 
 
 ! we are doing a 1d calc for entire ray path
            
            LLONE_D_CALC = .TRUE.             
      
            ZREF_LOW_1D(I) = PREFRAC(IBOT,IK)*EXP(-ZKVAL(IBOT,IK)*(PA(IN)-PNR(IBOT,IK)))
            
            ZAVAL = PA(IN) 
            ZNR_LOW(I) = PA(IN)
        
         ELSE 
      
            ZREF_LOW_1D(I) = PREFRAC(I,IK) 
            ZNR_LOW(I)  = PNR(I,IK) 
         
         ENDIF
         
 
         IF ((PREFRAC(I+1,IK)-PREFRAC(I,IK)) > -1.0E-10_JPRB) THEN  
!
! Allow the refractivity to increase with height when calculating bending angle 
! Occurs in ~ 8% of cases.

! Assume a constant gradient 
    
             ZDN_DX(I) = (PREFRAC(I+1,IK)-PREFRAC(I,IK))/(PNR(I+1,IK)-PNR(I,IK))
       
             ZTUP(I) = SQRT( PNR(I+1,IK)-PA(IN))       
      
             ZTLOW(I) = 0.0_JPRB
       
             IF (I > IBOT)  ZTLOW(I) = SQRT( PNR(I,IK)-PA(IN))
            
             ZDALPHA(I)  = - 1.0E-6_JPRB*SQRT(2.0_JPRB*PA(IN))* ZDN_DX(I)*(ZTUP(I)-ZTLOW(I))
      
         ELSE

            ZTLOW(I) = 0.0_JPRB
            IF (I > IBOT) ZTLOW(I) = SQRT(MAX(ZKVAL(I,IK)*(PNR(I,IK) - ZAVAL),1.0E-10_JPRB))

            ZTUP(I) = SQRT(MAX(ZKVAL(I,IK)*(PNR(I+1,IK)-ZAVAL),1.0E-10_JPRB))


! calculate the error functions within this routine rather than an external function call.


            IF (I == IBOT) THEN
                                   
               ZERF_LOW(I) = 0.0_JPRB         
                 
               ZTU(I) = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*ZTUP(I))
            
               ZERF_UP(I)= &
         &   1.0_JPRB-(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZTU(I))*ZTU(I))*ZTU(I)*EXP(-(ZTUP(I)*ZTUP(I)))            
         
            ELSEIF (I > IBOT .AND. I < KLEV-1) THEN
                    
! lower
               ZTL(I) = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*ZTLOW(I)) 
            
              ZERF_LOW(I) = &
          & -(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZTL(I))*ZTL(I))*ZTL(I)*EXP(-(ZTLOW(I)*ZTLOW(I))) 

! upper

               ZTU(I) = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*ZTUP(I))
              
               ZERF_UP(I)= &
             & -(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZTU(I))*ZTU(I))*ZTU(I)*EXP(-(ZTUP(I)*ZTUP(I)))            
                        
            ELSE
         
               ZERF_UP(I) = 0.0_JPRB 
         
               ZTL(I) = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*ZTLOW(I)) 
            
               ZERF_LOW(I) = &
             & -(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZTL(I))*ZTL(I))*ZTL(I)*EXP(-(ZTLOW(I)*ZTLOW(I))) 
            
            ENDIF     
          
          
            ZDIFF_ERF(I) = ZERF_UP(I) - ZERF_LOW(I) 
         

! bending angle          
         
            ZDALPHA(I)    =  &
            & + 1.0E-6_JPRB * ZROOT_HALFPI* SQRT(ZAVAL*ZKVAL(I,IK)) & 
            & * ZREF_LOW_1D(I)*EXP(ZKVAL(I,IK)*(ZNR_LOW(I)-ZAVAL))*ZDIFF_ERF(I) 
 
 
         ENDIF  
 
         ZALPHA_HALF(ISIDE) = ZALPHA_HALF(ISIDE) + ZDALPHA(I) 

      ENDIF 

      IF (LL_INTERCEPT) EXIT
                  
      ENDDO  ! i the layers

      IF (LL_INTERCEPT) EXIT

! now start the adjoint

      IF (LLONE_D_CALC) THEN
      
         ZALPHA_HALF_HAT(1) = ZALPHA_HALF_HAT(1) + ZALPHA_HALF_HAT(2)
         ZALPHA_HALF_HAT(2) = 0.0_JPRB
 
      ENDIF 
 
 
! loop through levels
      
      DO I = KLEV-1,IBOT,-1                      
         

! set the set the splitting
  
         ISPLIT = KSPLIT

! smaller steps near tangent point.

         IF (I - IBOT < 2) ISPLIT = 2*KSPLIT

      
         IF (I >= MIN(IN_2D,KLEV-1)) THEN


! 1d calculation         
                  
            ZDALPHA_HAT = ZDALPHA_HAT + ZALPHA_HALF_HAT(ISIDE)
            ZALPHA_HALF_HAT(ISIDE) = ZALPHA_HALF_HAT(ISIDE)  
    
    
            IF ((PREFRAC(I+1,IK)-PREFRAC(I,IK)) > -1.0E-10_JPRB) THEN  
            
! adjoint bit     
  
             ZDN_DX_HAT = ZDN_DX_HAT - 1.0E-6_JPRB*SQRT(2.0_JPRB*PA(IN))*(ZTUP(I)-ZTLOW(I))*ZDALPHA_HAT
             ZTUP_HAT = ZTUP_HAT - 1.0E-6_JPRB*SQRT(2.0_JPRB*PA(IN))*ZDN_DX(I)*ZDALPHA_HAT  
             ZTLOW_HAT = ZTLOW_HAT + 1.0E-6_JPRB*SQRT(2.0_JPRB*PA(IN))*ZDN_DX(I)*ZDALPHA_HAT
             ZDALPHA_HAT = 0.0_JPRB
       
             IF (I > IBOT)  THEN

                PNR_HAT(I,IK) = PNR_HAT(I,IK) + 0.5_JPRB/SQRT( PNR(I,IK)-PA(IN))*ZTLOW_HAT
                ZTLOW_HAT = 0.0_JPRB

             ENDIF
    
             ZTLOW_HAT = 0.0_JPRB
     
             PNR_HAT(I+1,IK) = PNR_HAT(I+1,IK) + 0.5_JPRB/SQRT( PNR(I+1,IK)-PA(IN))*ZTUP_HAT
             ZTUP_HAT = 0.0_JPRB
     
             PREFRAC_HAT(I+1,IK) = PREFRAC_HAT(I+1,IK) + ZDN_DX_HAT/(PNR(I+1,IK)-PNR(I,IK))
             PREFRAC_HAT(I,IK) =   PREFRAC_HAT(I,IK)   - ZDN_DX_HAT/(PNR(I+1,IK)-PNR(I,IK))
     
             PNR_HAT(I+1,IK) = PNR_HAT(I+1,IK) - ZDN_DX(I)/(PNR(I+1,IK)-PNR(I,IK))*ZDN_DX_HAT
             PNR_HAT(I,IK)   = PNR_HAT(I,IK)   + ZDN_DX(I)/(PNR(I+1,IK)-PNR(I,IK))*ZDN_DX_HAT
             ZDN_DX_HAT = 0.0_JPRB
     
      
          ELSE
    
                    
            ZREF_LOW_HAT = ZREF_LOW_HAT + &
         &   ZDALPHA(I)/MAX(1.0E-10_JPRB,ZREF_LOW_1D(I))*ZDALPHA_HAT
         
            ZDIFF_ERF_HAT = ZDIFF_ERF_HAT + &
         &  ZDALPHA(I)/MAX(1.0E-10_JPRB,ZDIFF_ERF(I))*ZDALPHA_HAT
         
            ZAVAL_HAT = ZAVAL_HAT + &
         &  ZDALPHA(I)*(0.5_JPRB/ZAVAL - ZKVAL(I,IK))*ZDALPHA_HAT
         
            ZKVAL_HAT(I,IK) = ZKVAL_HAT(I,IK) + &
         &  ZDALPHA(I)*(ZNR_LOW(I) -ZAVAL + 0.5_JPRB/ZKVAL(I,IK))*ZDALPHA_HAT 
            
            ZNR_LOW_HAT = ZNR_LOW_HAT + &
         &  ZDALPHA(I)*ZKVAL(I,IK)*ZDALPHA_HAT
            
            ZDALPHA_HAT = 0.0_JPRB

! diff erf
      
            ZERF_UP_HAT = ZERF_UP_HAT + ZDIFF_ERF_HAT
            ZERF_LOW_HAT = ZERF_LOW_HAT - ZDIFF_ERF_HAT
            ZDIFF_ERF_HAT = 0.0_JPRB
      
         IF (I == IBOT) THEN
                                               
            ZTUP_HAT = ZTUP_HAT + &
          & (0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZTU(I))*ZTU(I))*ZTU(I)*  &
          & EXP(-(ZTUP(I)*ZTUP(I)))*2.0_JPRB*ZTUP(I)*ZERF_UP_HAT
            
            ZT_HAT = ZT_HAT - &
         &  (0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*ZTU(I))*ZTU(I))*   &
         &   EXP(-(ZTUP(I)*ZTUP(I)))*ZERF_UP_HAT
            
            ZERF_UP_HAT = 0.0_JPRB
            
            ZTUP_HAT = ZTUP_HAT - ZTU(I)/(1.0_JPRB+0.47047_JPRB*ZTUP(I))*0.47047_JPRB*ZT_HAT
            ZT_HAT = 0.0_JPRB
            
            ZERF_LOW_HAT = 0.0_JPRB 
            
            
            
         ELSEIF (I > IBOT .AND. I < KLEV-1) THEN
                    
! upper            
                                               
            ZTUP_HAT = ZTUP_HAT + &
         &   (0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZTU(I))*ZTU(I))*ZTU(I)*  &
         &   EXP(-(ZTUP(I)*ZTUP(I)))*2.0_JPRB*ZTUP(I)*ZERF_UP_HAT
            
            ZT_HAT = ZT_HAT - &
         &  (0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*ZTU(I))*ZTU(I))*   &
         &   EXP(-(ZTUP(I)*ZTUP(I)))*ZERF_UP_HAT
            
            ZERF_UP_HAT = 0.0_JPRB
            
            ZTUP_HAT = ZTUP_HAT - ZTU(I)/(1.0_JPRB+0.47047_JPRB*ZTUP(I))*0.47047_JPRB*ZT_HAT
            ZT_HAT = 0.0_JPRB
           
! lower           
           
            ZTLOW_HAT = ZTLOW_HAT + &
        &    (0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZTL(I))*ZTL(I))*ZTL(I)*  &
        &    EXP(-(ZTLOW(I)*ZTLOW(I)))*2.0_JPRB*ZTLOW(I)*ZERF_LOW_HAT
            
            ZT_HAT = ZT_HAT - &
        &    (0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*ZTL(I))*ZTL(I))*  &
        &    EXP(-(ZTLOW(I)*ZTLOW(I)))*ZERF_LOW_HAT
            
            ZERF_LOW_HAT = 0.0_JPRB
            
            
            ZTLOW_HAT = ZTLOW_HAT - ZTL(I)/(1.0_JPRB+0.47047_JPRB*ZTLOW(I))*0.47047_JPRB*ZT_HAT
            ZT_HAT = 0.0_JPRB
                
           
                        
        ELSE
         
! lower           
           
            ZTLOW_HAT = ZTLOW_HAT + &
          &  (0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZTL(I))*ZTL(I))*ZTL(I)*  &
          &  EXP(-(ZTLOW(I)*ZTLOW(I)))*2.0_JPRB*ZTLOW(I)*ZERF_LOW_HAT
            
            ZT_HAT = ZT_HAT - &
          &  (0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*ZTL(I))*ZTL(I))*  &
          &  EXP(-(ZTLOW(I)*ZTLOW(I)))*ZERF_LOW_HAT
            
            ZERF_LOW_HAT = 0.0_JPRB
            
            
            ZTLOW_HAT = ZTLOW_HAT - ZTL(I)/(1.0_JPRB+0.47047_JPRB*ZTLOW(I))*0.47047_JPRB*ZT_HAT
            ZT_HAT = 0.0_JPRB
         
         
            ZERF_UP_HAT = 0.0_JPRB 
                  
                                 
         ENDIF

! tup
!!!!         tup_hat = 0.0

      
         IF (ZKVAL(I,IK)*(PNR(I+1,IK)-ZAVAL) > 1.0E-10_JPRB) THEN 
 
            ZKVAL_HAT(I,IK) = ZKVAL_HAT(I,IK) + &
         &   0.5_JPRB*(PNR(I+1,IK)-ZAVAL)/ZTUP(I)*ZTUP_HAT
            
            PNR_HAT(I+1,IK) = PNR_HAT(I+1,IK) + 0.5_JPRB*ZKVAL(I,IK)/ZTUP(I)*ZTUP_HAT
            ZAVAL_HAT = ZAVAL_HAT - 0.5_JPRB*ZKVAL(I,IK)/ZTUP(I)*ZTUP_HAT
            
            ZTUP_HAT = 0.0_JPRB            

         ELSE
            
            ZTUP_HAT = 0.0_JPRB
            
         ENDIF   

! tlow

!!!         tlow_hat = 0.0 

         IF (I > IBOT) THEN
         
            
            IF (ZKVAL(I,IK)*(PNR(I,IK) - ZAVAL) > 1.0E-10) THEN
            
               ZKVAL_HAT(I,IK) = ZKVAL_HAT(I,IK) + &
            &  0.5_JPRB*(PNR(I,IK)-ZAVAL)/ZTLOW(I)*ZTLOW_HAT
               
               PNR_HAT(I,IK) = PNR_HAT(I,IK) + &
            &  0.5_JPRB*ZKVAL(I,IK)/ZTLOW(I)*ZTLOW_HAT
               
               ZAVAL_HAT = ZAVAL_HAT - 0.5_JPRB*ZKVAL(I,IK)/ZTLOW(I)*ZTLOW_HAT
               
               ZTLOW_HAT = 0.0_JPRB
               
               
            ELSE
            
               ZTLOW_HAT = 0.0_JPRB                
                
            ENDIF                  


         ENDIF 
         
         
         ZTLOW_HAT = 0.0_JPRB
         
       ENDIF
 
 
         IF ( I == IBOT) THEN 
      
            ZNR_LOW_HAT = 0.0_JPRB
            ZAVAL_HAT = 0.0_JPRB
            
            PA_PATH_HAT(IN,ISIDE) = 0.0_JPRB
            
            PREFRAC_HAT(I,IK) = PREFRAC_HAT(I,IK) + &
         &  ZREF_LOW_1D(I)/PREFRAC(I,IK)*ZREF_LOW_HAT
            
            ZKVAL_HAT(I,IK) = ZKVAL_HAT(I,IK) - &
         &  ZREF_LOW_1D(I)*(PA(IN)-PNR(I,IK))*ZREF_LOW_HAT
            
            PNR_HAT(I,IK)=PNR_HAT(I,IK) + ZREF_LOW_1D(I)*ZKVAL(I,IK)*ZREF_LOW_HAT
            ZREF_LOW_HAT = 0.0_JPRB
            

         ELSE 
      
            PREFRAC_HAT(I,IK) = PREFRAC_HAT(I,IK) + ZREF_LOW_HAT
            ZREF_LOW_HAT = 0.0_JPRB
                         
            PNR_HAT(I,IK) = PNR_HAT(I,IK) + ZNR_LOW_HAT
            ZNR_LOW_HAT = 0.0_JPRB 
        
                  
         ENDIF
         
         IF (I == MIN(IN_2D,KLEV-1)) THEN

! impact parameter variation
         

            ZY_HAT(4) = ZY_HAT(4) + ZALPHA_HALF_HAT(ISIDE) 
            ZALPHA_HALF_HAT(ISIDE) = 0.0_JPRB

            ZAVAL_HAT = 0.0_JPRB

            PA_PATH_HAT(IN,ISIDE) = PA_PATH_HAT(IN,ISIDE) + ZAVAL_HAT
            ZAVAL_HAT = 0.0_JPRB  
            
            PREFRAC_HAT(I,IK) = PREFRAC_HAT(I,IK) + &
          &  1.0E-6_JPRB*ZA_PATH(IN,ISIDE)/(1.0_JPRB+1.0E-6_JPRB*PREFRAC(I,IK))*PA_PATH_HAT(IN,ISIDE)
            
            ZY_HAT(1) = ZY_HAT(1) + ZA_PATH(IN,ISIDE)/(ZY(1,I,1)+ZRTAN)*PA_PATH_HAT(IN,ISIDE)
            ZRTAN_HAT = ZRTAN_HAT + ZA_PATH(IN,ISIDE)/(ZY(1,I,1)+ZRTAN)*PA_PATH_HAT(IN,ISIDE)
            
            ZY_HAT(3) = ZY_HAT(3) + &
          &  ZA_PATH(IN,ISIDE)*COS(ZY(3,I,1))/SIN(ZY(3,I,1))*PA_PATH_HAT(IN,ISIDE)
            
            PA_PATH_HAT(IN,ISIDE) = 0.0_JPRB
            
 
         ENDIF 
      
      
         ELSE 

! 2d bit         
               
           DO J = ISTEP(I),1,-1
                    
                    
              IF (J < ISTEP(I)) THEN
      
                 ZH_HAT = ZH_HAT + 0.5_JPRB*ZH2_HAT
                 ZH2_HAT = 0.0_JPRB

! limiting the size of the step
               
                  ZHNEW = ZH(I,J+1) ! just for clarity
               
                 IF (ABS(ZHNEW-ZHMAX)  < 1.0E-3_JPRB*SPACING(ZHNEW)) ZH_HAT = 0.0_JPRB  
                 IF (ABS(ZHNEW-ZHMIN)  < 1.0E-3_JPRB*SPACING(ZHNEW)) ZH_HAT = 0.0_JPRB  
         
                 ZHNEW_HAT = ZHNEW_HAT + ZH_HAT
                 ZH_HAT = 0.0_JPRB
            
                 ZHNEW = ZH(I,J+1) ! just for clarity
               
               IF (ZHNEW < ZH(I,J)) THEN
            
                  
                  ZDR_HAT = ZDR_HAT + ZHNEW/ZDR(I,J)*ZHNEW_HAT
                  ZY_HAT(3) = ZY_HAT(3) + ZHNEW*TAN(ZY(3,I,J+1))*ZHNEW_HAT
                  ZHNEW_HAT = 0.0_JPRB
               
               ELSE
            
                  ZH_HAT = ZH_HAT + ZHNEW_HAT
                  ZHNEW_HAT = 0.0_JPRB   
                    
               ENDIF 
            
               ZRAD_HAT = ZRAD_HAT + ZDR_HAT/REAL(ISPLIT-J)
               ZY_HAT(1) = ZY_HAT(1) - ZDR_HAT/REAL(ISPLIT-J)
               ZRTAN_HAT = ZRTAN_HAT - ZDR_HAT/REAL(ISPLIT-J)
               ZDR_HAT = 0.0_JPRB
           
            ENDIF 
      
! updating the vector. 
          
           ZY_HAT(4) = ZY_HAT(4) + ZALPHA_HALF_HAT(ISIDE)
           ZALPHA_HALF_HAT(ISIDE) = 0.0_JPRB    
                      
!!            y_prime(:) = y_prime(:) + dydh(:)*huse_prime + dydh_prime(:)*huse

            ZDYDH_HAT(:) = ZDYDH_HAT(:) + ZY_HAT(:)*ZHUSE(I,J)            
            DO JJ = 1,4
               ZHUSE_HAT = ZHUSE_HAT + ZDYDH(JJ,I,J)*ZY_HAT(JJ)
            ENDDO   
            ZY_HAT(:) = ZY_HAT(:)


! rececalculate position before step adjustment

            ZYT(:) = ZY(:,I,J) + ZDYDH(:,I,J)*ZH(I,J)            

            IK = INT((ZYT(2) + ZTHETA_TAN)/PDSEP)+1
            IK = MIN(MAX(1,IK),KHORIZ-1)
            IKP1 = IK+1
         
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


            IF ( J == ISTEP(I)) THEN
            
               IF (ABS(ZHUSE(I,J)-ZHMAX)  < 1.0E-3_JPRB*SPACING(ZHMIN)) ZHUSE_HAT = 0.0_JPRB  
               IF (ABS(ZHUSE(I,J)-ZHMIN)  < 1.0E-3_JPRB*SPACING(ZHMIN)) ZHUSE_HAT = 0.0_JPRB  
                        
               ZH_HAT = ZH_HAT + ZHUSE_HAT
                              
               ZYT_HAT(1) = ZYT_HAT(1) - ZHUSE_HAT/(ZDYDH(1,I,J) - ZDR_DTHETA(I)*ZDYDH(2,I,J))
               
               ZRTAN_HAT = ZRTAN_HAT - ZHUSE_HAT/(ZDYDH(1,I,J) - ZDR_DTHETA(I)*ZDYDH(2,I,J))
               
               ZRAD_HAT = ZRAD_HAT + ZHUSE_HAT/(ZDYDH(1,I,J) - ZDR_DTHETA(I)*ZDYDH(2,I,J))
               
               ZDYDH_HAT(1) = ZDYDH_HAT(1) + ZHUSE_HAT* &
           &   (ZYT(1)+ZRTAN-ZRAD(I,J))/(ZDYDH(1,I,J) - ZDR_DTHETA(I)*ZDYDH(2,I,J))**2
               
               ZDR_DTHETA_HAT = ZDR_DTHETA_HAT - ZHUSE_HAT*ZDYDH(2,I,J)* &
           &   (ZYT(1)+ZRTAN-ZRAD(I,J))/(ZDYDH(1,I,J) - ZDR_DTHETA(I)*ZDYDH(2,I,J))**2
               
               ZDYDH_HAT(2) = ZDYDH_HAT(2) - ZHUSE_HAT*ZDR_DTHETA(I)* &
           &   (ZYT(1)+ZRTAN-ZRAD(I,J))/(ZDYDH(1,I,J) - ZDR_DTHETA(I)*ZDYDH(2,I,J))**2        
               ZHUSE_HAT = 0.0_JPRB
                
               
               IF (ZYT(2) < ZTHETA_MAX .AND. ZYT(2) > ZTHETA_MIN) THEN
                               
!                  dr_dtheta_prime = &
!                &  (radius_prime(i+1,kp1)-radius_prime(i+1,k))/pdsep
        
                  PRADIUS_HAT(I+1,IKP1) = PRADIUS_HAT(I+1,IKP1) + ZDR_DTHETA_HAT/PDSEP
                  PRADIUS_HAT(I+1,IK) = PRADIUS_HAT(I+1,IK) - ZDR_DTHETA_HAT/PDSEP
                  ZDR_DTHETA_HAT = 0.0_JPRB
                  
               ENDIF
               
               
               ZDR_DTHETA_HAT = 0.0_JPRB               
                       
                
            ELSE
               
               ZH_HAT = ZH_HAT + ZHUSE_HAT
               ZHUSE_HAT = 0.0_JPRB
                                   
            ENDIF 
            


! radius at current position

      
!            rad_prime = hwt1*radius_prime(i+1,k)+hwt2*radius_prime(i+1,kp1) + &
!          &  hwt1_prime*radius(i+1,k)+hwt2_prime*radius(i+1,kp1)
            
            PRADIUS_HAT(I+1,IK) = PRADIUS_HAT(I+1,IK) + ZHWT1*ZRAD_HAT
            PRADIUS_HAT(I+1,IKP1) = PRADIUS_HAT(I+1,IKP1) + ZHWT2*ZRAD_HAT
            ZHWT1_HAT = ZHWT1_HAT + PRADIUS(I+1,IK)*ZRAD_HAT
            ZHWT2_HAT = ZHWT2_HAT + PRADIUS(I+1,IKP1)*ZRAD_HAT
            ZRAD_HAT = 0.0_JPRB

            
             IF ( ZYT(2) < ZTHETA_MAX .AND. ZYT(2) > ZTHETA_MIN) THEN
                           
!               hwt1_prime = -yt_prime(2)/pdsep
!               hwt2_prime = - hwt1_prime 
               
               ZHWT1_HAT = ZHWT1_HAT - ZHWT2_HAT
               ZHWT2_HAT = 0.0_JPRB
               
               ZYT_HAT(2) = ZYT_HAT(2) - ZHWT1_HAT/PDSEP
               ZHWT1_HAT = 0.0_JPRB
               
            
            ELSEIF (ZYT(2) < ZTHETA_MIN) THEN            
                           
               ZHWT1_HAT = 0.0_JPRB
               ZHWT2_HAT = 0.0_JPRB
               
            ELSEIF (ZYT(2) > ZTHETA_MAX) THEN
            
               ZHWT1_HAT = 0.0_JPRB
               ZHWT2_HAT = 0.0_JPRB
               
            ENDIF    

!            yt_prime(:) = y_prime(:) + dydh(:)*h_prime + dydh_prime(:)*h
 
!            yt_hat = 0.0
 
 
            ZY_HAT(:) = ZY_HAT(:) +  ZYT_HAT(:)
            ZDYDH_HAT(:) = ZDYDH_HAT(:) + ZYT_HAT(:)*ZH(I,J)
            DO JJ = 1,4
               ZH_HAT = ZH_HAT + ZDYDH(JJ,I,J)*ZYT_HAT(JJ)
            ENDDO
            ZYT_HAT(:) = 0.0_JPRB   
    


            DO JJ = 2,1,-1 !  stuff 


               ZYT(:) = ZY(:,I,J)
               IF (JJ == 2) ZYT(:) = ZYT_SAVE(:,I,J)
       
        
! where are we in the plane    
                   
                IK = INT((ZYT(2) + ZTHETA_TAN)/PDSEP)+1
                IK = MIN(MAX(1,IK),KHORIZ-1)
                IKP1 = IK+1
         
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

! adjoint bit

                 
                 ZYT_HAT(3) = ZYT_HAT(3) - COS(ZYT(3))*ZDNDR2*ZDYDH_HAT(4)
                 ZDNDR2_HAT = ZDNDR2_HAT - SIN(ZYT(3))*ZDYDH_HAT(4)              
                 ZDYDH_HAT(4) = 0.0_JPRB
 
                 ZYT_HAT(3) = ZYT_HAT(3) - COS(ZYT(3))*(1.0_JPRB/(ZYT(1)+ZRTAN) + ZDNDR2)*ZDYDH_HAT(3)
                 ZDNDR2_HAT = ZDNDR2_HAT -  SIN(ZYT(3))*ZDYDH_HAT(3)
                 ZYT_HAT(1) = ZYT_HAT(1) + SIN(ZYT(3))/ (ZYT(1)+ZRTAN)**2*ZDYDH_HAT(3)
                 ZRTAN_HAT  = ZRTAN_HAT + SIN(ZYT(3))/ (ZYT(1)+ZRTAN)**2*ZDYDH_HAT(3)
                 ZDYDH_HAT(3) = 0.0_JPRB
 
 
                 IF ((ZREF_UP - ZREF_LOW) > -1.0E-10) THEN

!
!!       zdndr2_prime = 1.0E-6_JPRB*(zref_up_prime-zref_low_prime)/(zrad_up-zrad_low) - &
!!       &            zdndr2/(zrad_up-zrad_low)*(zrad_up_prime-zrad_low_prime)
!                  
     
                     ZREF_UP_HAT = ZREF_UP_HAT + 1.0E-6_JPRB*ZDNDR2_HAT/(ZRAD_UP-ZRAD_LOW)
                     ZREF_LOW_HAT = ZREF_LOW_HAT - 1.0E-6_JPRB*ZDNDR2_HAT/(ZRAD_UP-ZRAD_LOW)
                     ZRAD_UP_HAT = ZRAD_UP_HAT - ZDNDR2/(ZRAD_UP-ZRAD_LOW)*ZDNDR2_HAT
                     ZRAD_LOW_HAT = ZRAD_LOW_HAT + ZDNDR2/(ZRAD_UP-ZRAD_LOW)*ZDNDR2_HAT
                     ZDNDR2_HAT = 0.0_JPRB

                 ELSE
  
  
                     IF (ZDNDR > -0.75E-7_JPRB) THEN


                         ZDNDR_HAT = ZDNDR_HAT + ZDNDR2_HAT
                         ZDNDR2_HAT = 0.0_JPRB
 
                     ELSE
     
                         ZDNDR2_HAT = 0.0_JPRB

                     ENDIF

! gradient
                      
                     ZKVAL_THETA_HAT = ZKVAL_THETA_HAT + ZDNDR*(1.0_JPRB/ZKVAL_THETA - ZED)*ZDNDR_HAT
                     ZREF_LOW_HAT = ZREF_LOW_HAT + ZDNDR/ZREF_LOW*ZDNDR_HAT
                     ZED_HAT = ZED_HAT - ZDNDR*ZKVAL_THETA*ZDNDR_HAT
                     ZDNDR_HAT = 0.0_JPRB
     
                     IF ((ZYT(1)+ZRTAN-ZRAD_LOW) >  0.0_JPRB) THEN

!!!!                         zed_prime = zyt_prime(1) + zrtan_prime - zrad_low_prime
 
                         ZYT_HAT(1) = ZYT_HAT(1) + ZED_HAT
                         ZRTAN_HAT = ZRTAN_HAT + ZED_HAT
                         ZRAD_LOW_HAT = ZRAD_LOW_HAT - ZED_HAT
                         ZED_HAT = 0.0_JPRB 
   
                     ELSE   

                         ZED_HAT = 0.0_JPRB

                     ENDIF 
! kval

!!                       zkval_theta_prime = (zref_low_prime/zref_low - zref_up_prime/zref_up + &
!!            &          zkval_theta*(zrad_low_prime - zrad_up_prime))/(zrad_up-zrad_low)

                       
                     ZREF_LOW_HAT = ZREF_LOW_HAT + ZKVAL_THETA_HAT/(ZREF_LOW*(ZRAD_UP-ZRAD_LOW))
                     ZREF_UP_HAT  = ZREF_UP_HAT  - ZKVAL_THETA_HAT/(ZREF_UP*(ZRAD_UP-ZRAD_LOW))
                     ZRAD_LOW_HAT = ZRAD_LOW_HAT + ZKVAL_THETA/(ZRAD_UP-ZRAD_LOW)*ZKVAL_THETA_HAT
                     ZRAD_UP_HAT  = ZRAD_UP_HAT -  ZKVAL_THETA/(ZRAD_UP-ZRAD_LOW)*ZKVAL_THETA_HAT
                     ZKVAL_THETA_HAT = 0.0_JPRB
     
     
                 ENDIF
               

                 PRADIUS_HAT(I,IK)=PRADIUS_HAT(I,IK)+ZHWT1*ZRAD_LOW_HAT
                 ZHWT1_HAT = ZHWT1_HAT + PRADIUS(I,IK)* ZRAD_LOW_HAT
                 PRADIUS_HAT(I,IKP1)=PRADIUS_HAT(I,IKP1)+ZHWT2*ZRAD_LOW_HAT
                 ZHWT2_HAT = ZHWT2_HAT + PRADIUS(I,IKP1)* ZRAD_LOW_HAT  
                 ZRAD_LOW_HAT = 0.0_JPRB
   
                 PRADIUS_HAT(I+1,IK)=PRADIUS_HAT(I+1,IK)+ZHWT1*ZRAD_UP_HAT
                 ZHWT1_HAT = ZHWT1_HAT + PRADIUS(I+1,IK)* ZRAD_UP_HAT
                 PRADIUS_HAT(I+1,IKP1)=PRADIUS_HAT(I+1,IKP1)+ZHWT2*ZRAD_UP_HAT
                 ZHWT2_HAT = ZHWT2_HAT + PRADIUS(I+1,IKP1)* ZRAD_UP_HAT
                 ZRAD_UP_HAT = 0.0_JPRB

                 PREFRAC_HAT(I,IK) = PREFRAC_HAT(I,IK) + ZHWT1*ZREF_LOW_HAT
                 ZHWT1_HAT = ZHWT1_HAT + PREFRAC(I,IK)*ZREF_LOW_HAT
                 PREFRAC_HAT(I,IKP1) = PREFRAC_HAT(I,IKP1) + ZHWT2*ZREF_LOW_HAT
                 ZHWT2_HAT = ZHWT2_HAT + PREFRAC(I,IKP1)*ZREF_LOW_HAT
                 ZREF_LOW_HAT = 0.0_JPRB
 
                 PREFRAC_HAT(I+1,IK) = PREFRAC_HAT(I+1,IK) + ZHWT1*ZREF_UP_HAT
                 ZHWT1_HAT = ZHWT1_HAT + PREFRAC(I+1,IK)*ZREF_UP_HAT
                 PREFRAC_HAT(I+1,IKP1) = PREFRAC_HAT(I+1,IKP1) + ZHWT2*ZREF_UP_HAT
                 ZHWT2_HAT = ZHWT2_HAT + PREFRAC(I+1,IKP1)*ZREF_UP_HAT
                 ZREF_UP_HAT = 0.0_JPRB
 
 
                 ZDYDH_TMP = ZAMULT*SIN(ZYT(3))/(ZYT(1)+ZRTAN)
                 
                 ZYT_HAT(3)=ZYT_HAT(3)+ZAMULT*COS(ZYT(3))/(ZYT(1)+ZRTAN)*ZDYDH_HAT(2)
                 ZYT_HAT(1)=ZYT_HAT(1)-ZDYDH_TMP/(ZYT(1)+ZRTAN)*ZDYDH_HAT(2)
                 ZRTAN_HAT = ZRTAN_HAT-ZDYDH_TMP/(ZYT(1)+ZRTAN)*ZDYDH_HAT(2)
                 ZDYDH_HAT(2)=0.0_JPRB
 
    
                 IF (COS(ZYT(3)) > 1.0E-10_JPRB) THEN
   
                      ZYT_HAT(3) =ZYT_HAT(3) - SIN(ZYT(3))*ZDYDH_HAT(1)
                      ZDYDH_HAT(1)=0.0_JPRB

                 ELSE
      
                      ZDYDH_HAT(1) = 0.0_JPRB
             
                 ENDIF

           
                 IF ( ZYT(2) < ZTHETA_MAX .AND. ZYT(2) > ZTHETA_MIN) THEN
                           
                       ZHWT1_HAT = ZHWT1_HAT - ZHWT2_HAT
                       ZHWT2_HAT = 0.0_JPRB
       
                       ZYT_HAT(2) = ZYT_HAT(2) - ZHWT1_HAT/PDSEP
                       ZHWT1_HAT = 0.0_JPRB
 
   
                 ELSEIF (ZYT(2) < ZTHETA_MIN) THEN
       
                       ZHWT1_HAT = 0.0_JPRB
                       ZHWT2_HAT = 0.0_JPRB
              
                 ELSEIF (ZYT(2) > ZTHETA_MAX) THEN
                       
                       ZHWT1_HAT = 0.0_JPRB
                       ZHWT2_HAT= 0.0_JPRB
              
                 ENDIF    


                 IF (JJ == 2) THEN
     
                     ZYT_HAT(:)=ZYT_HAT(:)
     
                     ZH2 = 0.5_JPRB*ZH(I,J)
     
                     ZDYDH_HAT(:) = ZDYDH_HAT(:)+ZH2*ZYT_HAT(:)
     
                     DO JDUM=1,4
                        ZH2_HAT = ZH2_HAT+ZDYDH_SAVE(JDUM,I,J)*ZYT_HAT(JDUM)
                     ENDDO
     
                 ENDIF 

                 ZY_HAT(:) = ZY_HAT(:) + ZYT_HAT(:)
                 ZYT_HAT(:) = 0.0_JPRB
 
           
             ENDDO ! jj
                      
           
         ENDDO ! j
      
      
         ZH_HAT = ZH_HAT + 0.5_JPRB*ZH2_HAT
         ZH2_HAT = 0.0_JPRB

         
! had problems with this line of code         
         

         IF (ABS(ZH(I,1) - ZHMAX) < 1.0E3_JPRB*SPACING(ZH(I,1))) ZH_HAT = 0.0_JPRB
         IF (ABS(ZH(I,1) - ZHMIN) < 1.0E3_JPRB*SPACING(ZH(I,1))) ZH_HAT = 0.0_JPRB
                           
         IF (I == IBOT) THEN

            IK = IKCEN
            ZDR_MAX = (PRADIUS(I+1,IK)- ZRTAN)/REAL(ISPLIT)                        
         
            ZDR_MAX_HAT = ZDR_MAX_HAT + PRADIUS(IBOT,IK)/ZH(I,1)*ZH_HAT
            PRADIUS_HAT(IBOT,IK) = PRADIUS_HAT(IBOT,IK) + ZDR_MAX/ZH(I,1)*ZH_HAT            
            ZH_HAT = 0.0_JPRB
                        
            PRADIUS_HAT(I+1,IK) = PRADIUS_HAT(I+1,IK) + ZDR_MAX_HAT/REAL(ISPLIT)
            ZRTAN_HAT = ZRTAN_HAT - ZDR_MAX_HAT/REAL(ISPLIT)
            ZDR_MAX_HAT = 0.0_JPRB 
            
            
         ELSE

            IK = INT((ZY(2,I,1) + ZTHETA_TAN)/PDSEP)+1
            IK = MIN(MAX(1,IK),KHORIZ)
                 ZDR_MAX = (PRADIUS(I+1,IK)-PRADIUS(I,IK))/REAL(ISPLIT)

! physical limit of step
            
            IF (ABS(ZH(I,1) - ZH_UP(I)) < 1.0E3_JPRB*SPACING(ZH(I,1))) THEN
            
               ZH_UP_HAT = ZH_UP_HAT + ZH_HAT
               ZH_HAT = 0.0_JPRB
               
            ENDIF   
                           
           
            IF (COS(ZY(3,I,1)) < 1.0E-10_JPRB) THEN
            
!!                h_prime = 1.0E10*dr_max_prime
                
                ZDR_MAX_HAT = ZDR_MAX_HAT + 1.0E10_JPRB*ZH_HAT
                ZH_HAT = 0.0_JPRB
                
            ELSE 
            
!!               h_prime = h/dr_max*dr_max_prime + h*TAN(y(3))*y_prime(3)                          
               
               ZDR_MAX_HAT = ZDR_MAX_HAT + ZH(I,1)/ZDR_MAX*ZH_HAT
               ZY_HAT(3) = ZY_HAT(3) + ZH(I,1)*TAN(ZY(3,I,1))*ZH_HAT
               ZH_HAT = 0.0_JPRB
                                             
            ENDIF 

! new limit on step size 

            ZDR_MAX_HAT = ZDR_MAX_HAT + PRADIUS(I,IK)/ZH_UP(I)*ZH_UP_HAT
            PRADIUS_HAT(I,IK) = PRADIUS_HAT(I,IK) + ZDR_MAX/ZH_UP(I)*ZH_UP_HAT            
            ZH_UP_HAT = 0.0_JPRB
           
            PRADIUS_HAT(I+1,IK) = PRADIUS_HAT(I+1,IK) + ZDR_MAX_HAT/REAL(ISPLIT)
            PRADIUS_HAT(I,IK) = PRADIUS_HAT(I,IK) - ZDR_MAX_HAT/REAL(ISPLIT)
            ZDR_MAX_HAT = 0.0_JPRB 
             

         ENDIF
         
         
         ENDIF ! 1d or 2d
           
            
      ENDDO ! i
      
      ZY_HAT(:) = 0.0_JPRB   

      PA_PATH_HAT(IN,ISIDE) = 0.0_JPRB  


! don't do iside = 2 if its a 1d calculation

      IF (LLONE_D_CALC) EXIT

   ENDDO ! iside

   ZALPHA_HALF_HAT(:) = 0.0_JPRB
 
! might have been over-written

   ZRAD(1,1) = 0.5_JPRB*(PRADIUS(IBOT,IKCEN)+PRADIUS(IBOT+1,IKCEN))

! if zrtan was close to upper model level

   IF (IBOT_OLD /= IBOT) THEN
   
      PRADIUS_HAT(IBOT,IKCEN) = PRADIUS_HAT(IBOT,IKCEN) + ZRTAN_HAT
      
      ZRTAN_HAT = 0.0_JPRB
   
   ENDIF 
    
   IF ( ZRAD(1,1)*ZDNDR > -1.0_JPRB) THEN
  
!
! need to recalculate zdndr
!
       
       ZDNDR = 1.0E-6_JPRB*(PREFRAC(IBOT+1,IKCEN)-PREFRAC(IBOT,IKCEN))/ &
         & (PRADIUS(IBOT+1,IKCEN)-PRADIUS(IBOT,IKCEN)) 
   
    
  
!       rtan_prime = radius_prime(ibot,kcen) - &
!                  &  (nr_prime(ibot,kcen) + &
!                  &  (a(n)-nr(ibot,kcen))/(1.0 + rad(1,1)*dndr)*(rad(1,1)*dndr_prime + dndr*rad_prime))/&  
!                  &  (1.0 + rad(1,1)*dndr)   

       PRADIUS_HAT(IBOT,IKCEN) = PRADIUS_HAT(IBOT,IKCEN) + ZRTAN_HAT 
       PNR_HAT(IBOT,IKCEN) = PNR_HAT(IBOT,IKCEN) - ZRTAN_HAT/(1.0_JPRB + ZRAD(1,1)*ZDNDR)
       
       ZDNDR_HAT = ZDNDR_HAT - &
    &  (PA(IN)-PNR(IBOT,IKCEN))/(1.0_JPRB + ZRAD(1,1)*ZDNDR)**2*ZRAD(1,1)*ZRTAN_HAT        
       ZRAD_HAT = ZRAD_HAT - &
    &  (PA(IN)-PNR(IBOT,IKCEN))/(1.0_JPRB + ZRAD(1,1)*ZDNDR)**2*ZDNDR*ZRTAN_HAT
       ZRTAN_HAT = 0.0_JPRB
       
       
   ELSE
       
       ZRAD_HAT = ZRAD_HAT + ZRTAN_HAT
       ZRTAN_HAT = 0.0_JPRB       
       
   ENDIF                
  
  
!!  dndr_hat = 0.0
  
!   dndr_prime = (1.0E-6*(refrac_prime(ibot+1,kcen)-refrac_prime(ibot,kcen)) -  &
!               &  dndr*(radius_prime(ibot+1,kcen)-radius_prime(ibot,kcen))) &                 
!               &  /(radius(ibot+1,kcen)-radius(ibot,kcen))
 
   PREFRAC_HAT(IBOT+1,IKCEN) = PREFRAC_HAT(IBOT+1,IKCEN) + &
 &  1.0E-6_JPRB*ZDNDR_HAT/(PRADIUS(IBOT+1,IKCEN)-PRADIUS(IBOT,IKCEN))

   PREFRAC_HAT(IBOT,IKCEN) = PREFRAC_HAT(IBOT,IKCEN) - &
 &  1.0E-6_JPRB*ZDNDR_HAT/(PRADIUS(IBOT+1,IKCEN)-PRADIUS(IBOT,IKCEN))

   PRADIUS_HAT(IBOT+1,IKCEN) = PRADIUS_HAT(IBOT+1,IKCEN) - &
 &  ZDNDR/(PRADIUS(IBOT+1,IKCEN)-PRADIUS(IBOT,IKCEN))*ZDNDR_HAT

   PRADIUS_HAT(IBOT,IKCEN) = PRADIUS_HAT(IBOT,IKCEN) + &
 &  ZDNDR/(PRADIUS(IBOT+1,IKCEN)-PRADIUS(IBOT,IKCEN))*ZDNDR_HAT
   ZDNDR_HAT = 0.0_JPRB

   PRADIUS_HAT(IBOT,IKCEN) = PRADIUS_HAT(IBOT,IKCEN) + 0.5_JPRB*ZRAD_HAT
   PRADIUS_HAT(IBOT+1,IKCEN) = PRADIUS_HAT(IBOT+1,IKCEN) + 0.5_JPRB*ZRAD_HAT
   ZRAD_HAT = 0.0_JPRB
   

ENDDO OBLOOP ! all the observations

PALPHA_HAT(:) = 0.0_JPRB
PA_PATH_HAT(:,:) = 0.0_JPRB



! adjoint of the kvals


!!!kval_hat = 0.0

DO I = 1,KLEV-1

   DO J = 1,KHORIZ
      
    IF (PREFRAC(I,J) > 0.0_JPRB .AND. PREFRAC(I+1,J) > 0.0_JPRB) THEN
      
      IF (ZKVAL_SAVE(I,J) >= DN_DX_MAX/PREFRAC(I,J)) THEN
      
          PREFRAC_HAT(I,J)=PREFRAC_HAT(I,J)-DN_DX_MAX/PREFRAC(I,J)**2*ZKVAL_HAT(I,J)
          ZKVAL_HAT(I,J)=0.0_JPRB

      ENDIF
      
         
      IF (ZKVAL_SAVE(I,J) > 1.0E-6_JPRB) THEN
      
        PNR_HAT(I,J) = PNR_HAT(I,J) + &
      &        ZKVAL(I,J)/MAX(1.0_JPRB,(PNR(I+1,J)-PNR(I,J)))*ZKVAL_HAT(I,J)
        PNR_HAT(I+1,J) = PNR_HAT(I+1,J) - &
      &        ZKVAL(I,J)/MAX(1.0_JPRB,(PNR(I+1,J)-PNR(I,J)))*ZKVAL_HAT(I,J)
        PREFRAC_HAT(I,J) = PREFRAC_HAT(I,J) + &
      &        ZKVAL_HAT(I,J)/(PREFRAC(I,J)*MAX(1.0_JPRB,(PNR(I+1,J)-PNR(I,J))))
        PREFRAC_HAT(I+1,J) = PREFRAC_HAT(I+1,J) - &
      &        ZKVAL_HAT(I,J)/(PREFRAC(I+1,J)*MAX(1.0_JPRB,(PNR(I+1,J)-PNR(I,J))))        

        
        ZKVAL_HAT(I,J) = 0.0_JPRB                                
                    
      ELSE
      
        ZKVAL_HAT(I,J) = 0.0_JPRB
            
      ENDIF        
      
    ENDIF        
      
   ENDDO
   
ENDDO   

ZKVAL_HAT(:,:) = 0.0_JPRB

IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHARKM2AD',1,ZHOOK_HANDLE)

END SUBROUTINE GPSCALC_ALPHARKM2AD
