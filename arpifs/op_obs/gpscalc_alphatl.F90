SUBROUTINE gpscalc_alphaTL(K_NOBS,K_NLEV,P_ROC,P_A,P_REFRAC,P_REFRAC_PRIME, &
                         & P_NR,P_NR_PRIME,P_TEMP,P_TEMP_PRIME,P_ALPHA_PRIME)  
           
!**** *gpscalc_alphaTL* - part of the GPSRO observation operator.

!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.  

!     PURPOSE
!     -------
!     It evaluates the bending angle integral for each impact parameter

!**   INTERFACE
!     ---------

!     CALL gpscalc_alphaTL(K_NOBS,K_NLEV,P_A,P_REFRAC,P_REFRAC_PRIME, &
!                        & P_NR,P_NR_PRIME,P_ALPHA_PRIME)      

!     WHERE K_NOBS         =  number of observed bending angles 
!           K_NLEV         =  number of full model levels
!           P_A            =  impact parameter values
!           P_RERAC        =  refractivity on the full model levels
!           P_RERAC_PRIME  =  perturbed refractivity on the full model levels
!           P_NR           =  refractive index*radius on the full model levels
!           P_NR_PRIME     =  perturbed refractive index*radius on the full model levels
!           P_ALPHA_PRIME  =  bending angles


!     gpscalc_alphatl is called from gpsro_tl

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
!     Sean Healy      2009/03/03 : Bug-fix initialise "P_ALPHA_PRIME(:)  = RMDI" 
!     Sean Healy      2010/03/26 : Maximum kval introduced
!     -------------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMANCS  , ONLY : RMDI 

USE YOMCST   , ONLY : RPI
USE YOMLIMB  , ONLY : RINT_HEIGHT

IMPLICIT NONE

! subroutine args. 

INTEGER(KIND=JPIM),INTENT(IN)    :: K_NOBS! size of ob. vector 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_NLEV! no. of refractivity levels
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ROC 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_A(K_NOBS) ! impact parameter
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_REFRAC(K_NLEV) ! refractivity values on levels
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_REFRAC_PRIME(K_NLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_NR(K_NLEV) ! index * radius product
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_NR_PRIME(K_NLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_TEMP(K_NLEV) ! temp on model levs
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_TEMP_PRIME(K_NLEV) ! temp on model levs
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_ALPHA_PRIME(K_NOBS) ! bending angle 
! local variables

INTEGER(KIND=JPIM) :: i,I_N,ibot,jbot,I_KBOT    ! counters
REAL(KIND=JPRB) :: Z_KVAL(K_NLEV-1)             ! refractivity decay rates 
REAL(KIND=JPRB) :: Z_KVAL_PRIME(K_NLEV-1)       ! perturbed "

REAL(KIND=JPRB) :: Z_ROOT_2A, Z_ROOT_PI                       ! sqrt(2*a), sqrt(pi)
REAL(KIND=JPRB) :: Z_NR_MID(K_NLEV)
REAL(KIND=JPRB) :: Z_NR_MID_PRIME(K_NLEV)
REAL(KIND=JPRB) :: Z_TEMP_MID(K_NLEV)
REAL(KIND=JPRB) :: Z_TEMP_MID_PRIME(K_NLEV)
REAL(KIND=JPRB) :: Z_BETA(K_NLEV)
REAL(KIND=JPRB) :: Z_BETA_PRIME(K_NLEV)
REAL(KIND=JPRB) :: Z_DVAL(K_NLEV)                           !  
REAL(KIND=JPRB) :: Z_DVAL_PRIME(K_NLEV)                           !  

REAL(KIND=JPRB) :: Z_REF_LOW                    ! lower refractivity value
REAL(KIND=JPRB) :: Z_REF_LOW_PRIME              ! perturbed "
REAL(KIND=JPRB) :: Z_NR_LOW                     ! lower nr value
REAL(KIND=JPRB) :: Z_NR_LOW_PRIME               ! perturbed "
REAL(KIND=JPRB) :: Z_TUP,Z_TLOW                 ! upper/lower limits
REAL(KIND=JPRB) :: Z_TUP_PRIME,Z_TLOW_PRIME     ! perturbed "
REAL(KIND=JPRB) :: Z_DALPHA                     ! change in bending angle
REAL(KIND=JPRB) :: Z_DALPHA_PRIME               ! perturbed "
REAL(KIND=JPRB) :: ZERF_UP,ZERF_LOW,ZT          ! new variables to remove eff func.call
REAL(KIND=JPRB) :: ZERF_UP_PRIME,ZERF_LOW_PRIME,ZT_PRIME                      
REAL(KIND=JPRB) :: ZINT_UP,ZINT_LOW, ZDIFF_INT              ! 
REAL(KIND=JPRB) :: ZINT_UP_PRIME,ZINT_LOW_PRIME, ZDIFF_INT_PRIME              ! 
REAL(KIND=JPRB) :: ZP1, ZP2, ZP3
REAL(KIND=JPRB) :: ZP1_PRIME, ZP2_PRIME, ZP3_PRIME
REAL(KIND=JPRB) :: ZDN_DX,ZDN_DX_PRIME          ! used when gradient +ve
REAL(KIND=JPRB) :: ZPART1,ZPART2,ZPART3
REAL(KIND=JPRB) :: ZPART1_PRIME,ZPART2_PRIME,ZPART3_PRIME
REAL(KIND=JPRB) :: ZUVAL,ZUVAL_PRIME
REAL(KIND=JPRB) :: ZED(K_NLEV)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHATL',0,ZHOOK_HANDLE)

! set impact heights

ZED(:) = P_NR(:) - P_ROC


P_ALPHA_PRIME(:)  = RMDI  
Z_KVAL_PRIME(:)   = 0.0_JPRB 

jbot = 1

DO

  IF (P_REFRAC(jbot) > 0.0_JPRB .AND. P_NR(jbot) > 0.0_JPRB) EXIT
  
  jbot = jbot + 1

ENDDO

! cannot integrate through super refracting layer

I_KBOT = K_NLEV

DO i=K_NLEV,jbot+1,-1


  IF ((P_NR(I_KBOT) - P_NR(I_KBOT-1)) < 10.0_JPRB) EXIT 

  I_KBOT = I_KBOT - 1

ENDDO

jbot = MAX(jbot,I_KBOT)

! calculate the exponential decay rate between levels

DO i=jbot,K_NLEV-1

  Z_KVAL(i) = LOG(P_REFRAC(i)/P_REFRAC(i+1)) / &
   & MAX(1.0_JPRB,(P_NR(i+1)-P_NR(i)))  

! limit the kval   
   
  IF (Z_KVAL(i) > 1.0E-6_JPRB) THEN

    Z_KVAL_PRIME(i) = &
     & ((Z_KVAL(i)*(P_NR_PRIME(i)-P_NR_PRIME(i+1))) + &
     & (P_REFRAC_PRIME(i)/P_REFRAC(i)-              &
     & P_REFRAC_PRIME(i+1)/P_REFRAC(i+1)))/        &
     & MAX(1.0_JPRB,(P_NR(i+1)-P_NR(i)))  
            
  ELSE 

! ensure positive kval

    Z_KVAL(i) = 1.0E-6_JPRB 
   
    Z_KVAL_PRIME(i) = 0.0_JPRB         
  ENDIF

! for new refractivity terms 
   
  Z_NR_MID(i)   = 0.5_JPRB*(P_NR(i) + P_NR(i+1))

  Z_NR_MID_PRIME(i) = 0.5_JPRB*(P_NR_PRIME(i) + P_NR_PRIME(i+1))

  Z_TEMP_MID(i) = 0.5_JPRB*(P_TEMP(i) + P_TEMP(i+1))

  Z_TEMP_MID_PRIME(i)=0.5_JPRB*(P_TEMP_PRIME(i) + P_TEMP_PRIME(i+1)) 

  Z_BETA(i)     = (P_TEMP(i+1) - P_TEMP(i))/ &
  & MAX(1.0_JPRB,((P_NR(i+1) - P_NR(i))))

  IF ((P_NR(i+1) - P_NR(i)) > 1.0_JPRB) THEN
    
     Z_BETA_PRIME(i) = &
    &(P_TEMP_PRIME(i+1) - P_TEMP_PRIME(i))/(P_NR(i+1) - P_NR(i)) - &
    &(P_NR_PRIME(i+1) - P_NR_PRIME(i))*Z_BETA(i)/(P_NR(i+1) - P_NR(i))
    
  ELSE
    
     Z_BETA_PRIME(i) =P_TEMP_PRIME(i+1) - P_TEMP_PRIME(i) 
         
  ENDIF 

  Z_DVAL(i) = (P_NR(i) -Z_NR_MID(i))**2 
    
  Z_DVAL_PRIME(i) = &
   &2.0_JPRB*(P_NR(i) -Z_NR_MID(i))*(P_NR_PRIME(i) -Z_NR_MID_PRIME(i))  
              
  
!
! introduce maximum kval SBH
!  
  
  IF (Z_KVAL(i) > (0.157_JPRB/P_REFRAC(i))) THEN
       
     Z_KVAL(i) = 0.157_JPRB/P_REFRAC(i)

! tl 

     Z_KVAL_PRIME(i) = - 0.157_JPRB/P_REFRAC(i)**2*P_REFRAC_PRIME(i)
     
  ENDIF  


            
ENDDO

! now calculate the bending angle values

Z_ROOT_PI  = SQRT(RPI)

DO I_N=1,K_NOBS

  IF (P_A(I_N) < P_NR(jbot) .OR. P_A(I_N) > P_NR(K_NLEV) .OR. P_A(I_N) == RMDI) CYCLE  

  Z_ROOT_2A = SQRT(2.0_JPRB*P_A(I_N))

  ibot = jbot

  DO 

    IF ((P_NR(ibot+1) - P_A(I_N)) > 1.0_JPRB .OR. ibot == K_NLEV-1) EXIT 

    ibot=ibot+1

  ENDDO
   
!  set bending angle value  

  P_ALPHA_PRIME(I_N) = 0.0_JPRB
      
  DO i = ibot, K_NLEV-1
             
    Z_REF_LOW = P_REFRAC(i) 
     
    Z_REF_LOW_PRIME = P_REFRAC_PRIME(i)
     
    Z_NR_LOW  = P_NR(i) 
     
    Z_NR_LOW_PRIME = P_NR_PRIME(i)
     
    IF ((P_REFRAC(i+1)-P_REFRAC(i)) > -1.0E-10_JPRB) THEN  
!
! Allow the refractivity to increase with height when calculating bending angle 
! Occurs in ~ 8% of cases.

! Assume a constant gradient 
    
       ZDN_DX = (P_REFRAC(i+1)-P_REFRAC(i))/(P_NR(i+1)-P_NR(i))
       
       ZDN_DX_PRIME = &
       &(P_REFRAC_PRIME(i+1)-P_REFRAC_PRIME(i))/(P_NR(i+1)-P_NR(i)) - &
       &ZDN_DX/(P_NR(i+1)-P_NR(i))*(P_NR_PRIME(i+1)-P_NR_PRIME(i))
       
       Z_TUP = SQRT( P_NR(i+1)-P_A(I_N))       
      
       Z_TUP_PRIME = 0.5_JPRB/SQRT( P_NR(i+1)-P_A(I_N))*P_NR_PRIME(i+1)
      
       Z_TLOW = 0.0_JPRB
       
       z_TLOW_PRIME = 0.0_JPRB
              
       IF (i > ibot)  THEN
       
          Z_TLOW = SQRT( P_NR(i)-P_A(I_N))
          Z_TLOW_PRIME = 0.5_JPRB/SQRT( P_NR(i)-P_A(I_N))*P_NR_PRIME(i)
       ENDIF 
	      
       Z_DALPHA  = - 2.0E-6_JPRB*SQRT(2.0_JPRB*P_A(I_N))* ZDN_DX*(Z_TUP-Z_TLOW)

       Z_DALPHA_PRIME  = - 2.0E-6_JPRB*SQRT(2.0_JPRB*P_A(I_N))* &
       &(ZDN_DX_PRIME*(Z_TUP-Z_TLOW) + ZDN_DX*(Z_TUP_PRIME-Z_TLOW_PRIME))
       
       
       P_ALPHA_PRIME(I_N) = P_ALPHA_PRIME(I_N) + Z_DALPHA_PRIME
       		      
    ELSE
      
! normal calculation        
	 
       Z_TUP = SQRT(Z_KVAL(i)*(P_NR(i+1)-P_A(I_N)))

       Z_TUP_PRIME = 0.5_JPRB*(Z_KVAL_PRIME(i)*(P_NR(i+1)-P_A(I_N)) + &
       & Z_KVAL(i)*P_NR_PRIME(i+1))/Z_TUP  

       Z_TLOW = 0.0_JPRB                         
      
       Z_TLOW_PRIME = 0.0_JPRB

       IF (i > ibot) THEN
      
          Z_TLOW = SQRT(Z_KVAL(i)*(P_NR(i)  -P_A(I_N)))
            
          Z_TLOW_PRIME = 0.5_JPRB*(Z_KVAL_PRIME(i)*(P_NR(i)-P_A(I_N)) + &
       & Z_KVAL(i)*P_NR_PRIME(i))/Z_TLOW       
      
       ENDIF 
    
! re-written to remove error function calls. 
    
       IF (i == ibot) THEN
 
          ZERF_LOW = 0.0_JPRB
       
          ZERF_LOW_PRIME = 0.0_JPRB 
 
          zt = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*Z_TUP)
       
          zt_prime = - zt/(1.0_JPRB+0.47047_JPRB*Z_TUP)*0.47047_JPRB*Z_TUP_PRIME
    
          ZERF_UP= &
      &1.0_JPRB-(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*zt)*zt)*zt*EXP(-(Z_TUP*Z_TUP))    

          ZERF_UP_PRIME = &
      &-(0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*zt)*zt)*EXP(-(Z_TUP*Z_TUP))*zt_prime + & 
      &(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*zt)*zt)*zt*EXP(-(Z_TUP*Z_TUP))* &
      &2.0_JPRB*Z_TUP*Z_TUP_PRIME
 
       ELSEIF (i > ibot .AND. i < K_NLEV-1) THEN
    
   
! lower

          zt = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*Z_TLOW) 
          zt_prime = - zt/(1.0_JPRB+0.47047_JPRB*Z_TLOW)*0.47047_JPRB*Z_TLOW_PRIME

    
          ZERF_LOW = &
      &1.0_JPRB-(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*zt)*zt)*zt*EXP(-(Z_TLOW*Z_TLOW)) 

          ZERF_LOW_PRIME = &
      &-(0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*zt)*zt)*EXP(-(Z_TLOW*Z_TLOW))*zt_prime + &
      &(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*zt)*zt)*zt*EXP(-(Z_TLOW*Z_TLOW))* &
      &2.0_JPRB*Z_TLOW*Z_TLOW_PRIME


! upper

          zt = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*Z_TUP)
          zt_prime = - zt/(1.0_JPRB+0.47047_JPRB*Z_TUP)*0.47047_JPRB*Z_TUP_PRIME
    
          ZERF_UP  = &
      &1.0_JPRB -(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*zt)*zt)*zt*EXP(-(Z_TUP*Z_TUP))    

          ZERF_UP_PRIME = &
      &-(0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*zt)*zt)*EXP(-(Z_TUP*Z_TUP))*zt_prime + & 
      &(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*zt)*zt)*zt*EXP(-(Z_TUP*Z_TUP))* &
      &2.0_JPRB*Z_TUP*Z_TUP_PRIME
        
       ELSE

! includes extrapolation
 
          ZERF_UP = 1.0_JPRB
       
          ZERF_UP_PRIME = 0.0_JPRB
        
          zt = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*Z_TLOW) 
          zt_prime = - zt/(1.0_JPRB+0.47047_JPRB*Z_TLOW)*0.47047_JPRB*Z_TLOW_PRIME
    
          ZERF_LOW = &
       &1.0_JPRB-(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*zt)*zt)*zt*EXP(-(Z_TLOW*Z_TLOW)) 

          ZERF_LOW_PRIME = &
      &-(0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*zt)*zt)*EXP(-(Z_TLOW*Z_TLOW))*zt_prime + &
      &(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*zt)*zt)*zt*EXP(-(Z_TLOW*Z_TLOW))* &
      &2.0_JPRB*Z_TLOW*Z_TLOW_PRIME

    
       ENDIF 
       
       
! new terms. If Z_BETA = 0.0, this should produce old result. 
    
       ZP1 = Z_KVAL(i)
       ZP2 = 0.0_JPRB
       ZP3 = 0.0_JPRB
              
       ZP1_PRIME = Z_KVAL_PRIME(i)
       ZP2_PRIME = 0.0_JPRB
       ZP3_PRIME = 0.0_JPRB


       IF ( i < K_NLEV-1 .AND. ZED(i) > RINT_HEIGHT) THEN
          
          ZUVAL =  Z_BETA(i)/Z_TEMP_MID(i)          
          ZUVAL_PRIME = &
        & Z_BETA_PRIME(i)/Z_TEMP_MID(i)-ZUVAL/Z_TEMP_MID(i)*Z_TEMP_MID_PRIME(i)
              
          ZPART1 = ZUVAL

          ZPART1_PRIME =ZUVAL_PRIME
	   
          ZPART2 = 0.5_JPRB*Z_KVAL(i)*((P_A(I_N)-Z_NR_MID(i))**2 - Z_DVAL(i)) -(P_A(I_N)-Z_NR_MID(i))
	  
          ZPART2_PRIME = 0.5_JPRB*((P_A(I_N)-Z_NR_MID(i))**2 - Z_DVAL(i))*Z_KVAL_PRIME(i) - & 
         & 0.5_JPRB*Z_KVAL(i)*(2.0_JPRB*(P_A(I_N)-Z_NR_MID(i))*Z_NR_MID_PRIME(i) + Z_DVAL_PRIME(i)) + &
         & Z_NR_MID_PRIME(i)
             
       
          ZP1 = Z_KVAL(i)*(1.0_JPRB + ZPART1*ZPART2)
	  
 	
          ZP1_PRIME = Z_KVAL_PRIME(i)* ZP1/Z_KVAL(i) + Z_KVAL(i)* &
        & (ZPART1*ZPART2_PRIME +ZPART1_PRIME*ZPART2)   

! calculate ZP2
	  
          ZPART1 = Z_KVAL(i)*ZUVAL
          ZPART1_PRIME = ZUVAL*Z_KVAL_PRIME(i)+ Z_KVAL(i)*ZUVAL_PRIME
	  
          ZPART2 = Z_KVAL(i)*(P_A(I_N)-Z_NR_MID(i))-1.0_JPRB
          ZPART2_PRIME =(P_A(I_N)-Z_NR_MID(i))*Z_KVAL_PRIME(i) - &
      &   Z_KVAL(i)*Z_NR_MID_PRIME(i)

          ZP2 = ZPART1*ZPART2
	  
          ZP2_PRIME =ZPART1*ZPART2_PRIME + ZPART2*ZPART1_PRIME 
	      
!!          ZP2 = &
!!	  &Z_KVAL(i)*ZUVAL*(Z_KVAL(i)*(P_A(I_N)-Z_NR_MID(i))-1.0_JPRB)

! calculate ZP3

    
          ZP3 =  0.5_JPRB*Z_KVAL(i)**2*ZUVAL
       
          ZP3_PRIME = 0.5_JPRB*Z_KVAL(i)**2*ZUVAL_PRIME + ZUVAL*Z_KVAL(i)*Z_KVAL_PRIME(i)             
       
       ENDIF        
              
       
! again split into 3 terms to make the coding clearer
      
       ZPART1 = Z_ROOT_PI/SQRT(Z_KVAL(i))
       
       ZPART1_PRIME = - 0.5_JPRB*ZPART1/Z_KVAL(i)*Z_KVAL_PRIME(i)
              
       ZPART2 = ZP1 + 0.5_JPRB/Z_KVAL(i)*(ZP2+1.5_JPRB*ZP3/Z_KVAL(i))
       
       ZPART2_PRIME = &
      &ZP1_PRIME -0.5_JPRB/Z_KVAL(i)**2*(ZP2+1.5_JPRB*ZP3/Z_KVAL(i))*Z_KVAL_PRIME(i) + &
      &0.5_JPRB/Z_KVAL(i)*(ZP2_PRIME + 1.5_JPRB/Z_KVAL(i)*(ZP3_PRIME - ZP3/Z_KVAL(i)*Z_KVAL_PRIME(i)))   
       
       ZPART3 = ZERF_UP
       
       ZPART3_PRIME = ZERF_UP_PRIME
       
       ZINT_UP = ZPART1*ZPART2*ZPART3
       
       ZINT_UP_PRIME = ZPART2*ZPART3*ZPART1_PRIME + &
      &                ZPART1*ZPART3*ZPART2_PRIME + &
      &                ZPART1*ZPART2*ZPART3_PRIME
 
! second part of zint_up 
               
       ZPART1 = EXP(-Z_KVAL(i)*(P_NR(i+1)-P_A(I_N)))       
       
       ZPART1_PRIME = -ZPART1*(Z_KVAL_PRIME(i)*(P_NR(i+1)-P_A(I_N))+Z_KVAL(i)*P_NR_PRIME(i+1))
        
       ZPART2 = SQRT(P_NR(i+1)-P_A(I_N))/Z_KVAL(i)
       
       ZPART2_PRIME = -ZPART2/Z_KVAL(i)*Z_KVAL_PRIME(i)+0.5_JPRB*ZPART2/(P_NR(i+1)-P_A(I_N))*P_NR_PRIME(i+1)  
              
       ZPART3 = ZP2 + ZP3* (P_NR(i+1)-P_A(I_N)+1.5_JPRB/Z_KVAL(i)) 
       
       ZPART3_PRIME = ZP2_PRIME + ZP3_PRIME*(P_NR(i+1)-P_A(I_N)+1.5_JPRB/Z_KVAL(i)) + &
    &  ZP3*(P_NR_PRIME(i+1) -1.5_JPRB/Z_KVAL(i)**2*Z_KVAL_PRIME(i))    
    
       ZINT_UP = ZINT_UP - ZPART1*ZPART2*ZPART3
       
       ZINT_UP_PRIME = ZINT_UP_PRIME -ZPART2*ZPART3*ZPART1_PRIME - &
    &                                 ZPART1*ZPART3*ZPART2_PRIME - &                  
    &                                 ZPART1*ZPART2*ZPART3_PRIME   
              
    
! lower limit of integral
     
       ZINT_LOW = 0.0_JPRB
       ZINT_LOW_PRIME = 0.0_JPRB
     
       IF (i > ibot) THEN
       
          ZPART1 = Z_ROOT_PI/SQRT(Z_KVAL(i))
       
          ZPART1_PRIME = - 0.5_JPRB*ZPART1/Z_KVAL(i)*Z_KVAL_PRIME(i)
           
       
          ZPART2 = ZP1 + 0.5_JPRB/Z_KVAL(i)*(ZP2+1.5_JPRB*ZP3/Z_KVAL(i))
       
          ZPART2_PRIME = &
      &   ZP1_PRIME -0.5_JPRB/Z_KVAL(i)**2*(ZP2+1.5_JPRB*ZP3/Z_KVAL(i))*Z_KVAL_PRIME(i) + &
      &   0.5_JPRB/Z_KVAL(i)*(ZP2_PRIME + 1.5_JPRB/Z_KVAL(i)*(ZP3_PRIME - ZP3/Z_KVAL(i)*Z_KVAL_PRIME(i)))   
       
          ZPART3 = ZERF_LOW
	         
          ZPART3_PRIME = ZERF_LOW_PRIME
         
          ZINT_LOW = ZPART1*ZPART2*ZPART3
	 
          ZINT_LOW_PRIME = ZPART2*ZPART3*ZPART1_PRIME + &
      &                    ZPART1*ZPART3*ZPART2_PRIME + &
      &                    ZPART1*ZPART2*ZPART3_PRIME
	 
	 
          ZPART1 = EXP(-Z_KVAL(i)*(P_NR(i)-P_A(I_N)))       
       
          ZPART1_PRIME = -ZPART1*(Z_KVAL_PRIME(i)*(P_NR(i)-P_A(I_N))+Z_KVAL(i)*P_NR_PRIME(i))
        
          ZPART2 = SQRT(P_NR(i)-P_A(I_N))/Z_KVAL(i)
       
          ZPART2_PRIME = -ZPART2/Z_KVAL(i)*Z_KVAL_PRIME(i)+0.5_JPRB*ZPART2/(P_NR(i)-P_A(I_N))*P_NR_PRIME(i)  
              
          ZPART3 = ZP2 + ZP3* (P_NR(i)-P_A(I_N)+1.5_JPRB/Z_KVAL(i)) 
       
          ZPART3_PRIME = ZP2_PRIME + ZP3_PRIME*(P_NR(i)-P_A(I_N)+1.5_JPRB/Z_KVAL(i)) + &
    &     ZP3*(P_NR_PRIME(i) -1.5_JPRB/Z_KVAL(i)**2*Z_KVAL_PRIME(i))    
    
          ZINT_LOW = ZINT_LOW - ZPART1*ZPART2*ZPART3
       
          ZINT_LOW_PRIME = ZINT_LOW_PRIME -ZPART2*ZPART3*ZPART1_PRIME - &
    &                                      ZPART1*ZPART3*ZPART2_PRIME - &                  
    &                                      ZPART1*ZPART2*ZPART3_PRIME   
	     
       ENDIF
    
       ZDIFF_INT = ZINT_UP - ZINT_LOW

       ZDIFF_INT_PRIME = ZINT_UP_PRIME - ZINT_LOW_PRIME
        
    
       Z_DALPHA    =  &
     &   1.0E-6_JPRB * Z_ROOT_2A *  &
     &   Z_REF_LOW*EXP(Z_KVAL(i)*(Z_NR_LOW-P_A(I_N)))*ZDIFF_INT   
      
! add to total.

       Z_DALPHA_PRIME = Z_DALPHA * ( &  
     & Z_REF_LOW_PRIME/MAX(1.0E-10_JPRB,Z_REF_LOW) + &
     & ZDIFF_INT_PRIME/MAX(1.0E-10_JPRB,ZDIFF_INT) + &
     & Z_KVAL(i)*Z_NR_LOW_PRIME + &
     & (Z_NR_LOW-P_A(I_N))* Z_KVAL_PRIME(i)) 
      
       P_ALPHA_PRIME(I_N) = P_ALPHA_PRIME(I_N) + Z_DALPHA_PRIME

    
    ENDIF  
                  
  ENDDO


ENDDO

IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHATL',1,ZHOOK_HANDLE)

END SUBROUTINE gpscalc_alphaTL
