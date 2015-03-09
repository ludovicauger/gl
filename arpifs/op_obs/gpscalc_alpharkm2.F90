!**************************************************************
! calculate the bending angle "alpha" for impact parameters a

SUBROUTINE gpscalc_alphaRKm2(kobs,    & ! no.of observations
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

INTEGER(KIND=JPIM), INTENT(IN)  :: kobs                 ! size of ob. vector
INTEGER(KIND=JPIM), INTENT(IN)  :: klev                 ! no. of refractivity levels
INTEGER(KIND=JPIM), INTENT(IN)  :: khoriz               ! no. of horizontal locations
INTEGER(KIND=JPIM), INTENT(IN)  :: ksplit
REAL(KIND=JPRB),    INTENT(IN)  :: pdsep                ! angular spacing of grid
REAL(KIND=JPRB),    INTENT(IN)  :: pa(kobs)             ! impact parameter 
REAL(KIND=JPRB),    INTENT(IN)  :: prefrac(klev,khoriz) ! refractivity values on levels
REAL(KIND=JPRB),    INTENT(IN)  :: pradius(klev,khoriz) ! radius values
REAL(KIND=JPRB),    INTENT(IN)  :: pnr(klev,khoriz)
REAL(KIND=JPRB),    INTENT(IN)  :: proc                 ! radius of curvature
REAL(KIND=JPRB),    INTENT(IN)  :: pz_2d
REAL(KIND=JPRB),    INTENT(OUT) :: pa_path(kobs,2)        
REAL(KIND=JPRB),    INTENT(OUT) :: palpha(kobs)         ! path length

INTEGER(KIND=JPIM), INTENT(OUT) :: K_LEVM(kobs) ! for the EnKF                   
REAL(KIND=JPRB)   , INTENT(OUT) :: P_PWT(kobs)  ! for the EnKF

! local variables

INTEGER(KIND=JPIM) :: i,j,in,ibot,jbot,ikbot,iside,ik,ikp1,in_2d,ikcen,jj,isplit,i_below
REAL(KIND=JPRB), PARAMETER :: zhmax = 5.0E4_JPRB
REAL(KIND=JPRB), PARAMETER :: zhmin = 1.0E2_JPRB
REAL(KIND=JPRB) :: zrad,zdndr
REAL(KIND=JPRB) :: zhwt1,zhwt2
REAL(KIND=JPRB) :: zamult
REAL(KIND=JPRB) :: zh,zh2,zhuse,zh_up
REAL(KIND=JPRB) :: zy(4),zyt(4)
REAL(KIND=JPRB) :: zdydh(4)
REAL(KIND=JPRB) :: ztheta_tan,ztheta_min,ztheta_max
REAL(KIND=JPRB) :: zdr_max,zdr_dtheta,zrtan,zdr
REAL(KIND=JPRB) :: zalpha_half(2)
REAL(KIND=JPRB) :: zkval(klev-1,khoriz)
REAL(KIND=JPRB) :: ztlow,ztup,zdalpha,zRoot_halfPI
REAL(KIND=JPRB) :: zerf_up,zerf_low,zt,zdiff_erf,znr_low,zref_low,zaval
REAL(KIND=JPRB) :: zrad_up,zrad_low,zref_up,zkval_theta,zdndr2,zdn_dx,zed
LOGICAL :: llfirst_1d,lleaving,llone_d_calc,ll_intercept
REAL(KIND=JPRB) :: ZHOOK_HANDLE


IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHARKM2',0,ZHOOK_HANDLE)


! the central profile kcen


ikcen = khoriz/2 + 1
ztheta_tan = REAL(ikcen-1)*pdsep 
ztheta_min = -ztheta_tan
ztheta_max =  ztheta_tan


! set the kvals used in the 1d calculation

zkval(:,:) = 1.5E-4_JPRB ! climatological value 

DO i = 1,klev-1

   DO j = 1, khoriz
   
      IF (prefrac(i,j) > 0.0_JPRB .AND. prefrac(i+1,j) > 0.0_JPRB) THEN
   
       zkval(i,j) = LOG(prefrac(i,j)/prefrac(i+1,j))/MAX((pnr(i+1,j) - pnr(i,j)),1.0_JPRB)
       zkval(i,j) = MAX(1.0E-6_JPRB,zkval(i,j))
       zkval(i,j) = MIN(zkval(i,j),(DN_DX_MAX/prefrac(i,j)))
      
      ENDIF        
           
   ENDDO
   
ENDDO   


! set n_2d level. For levels below n_2d we do 2D ray bending calculation
! above n_2d we do the 1D calculation


in_2d = 0 

DO WHILE ((pnr(in_2d+1,ikcen)-proc < pz_2d) .AND. (in_2d < klev - 1)) 

    in_2d = in_2d + 1
    
ENDDO    

    
jbot = 1

DO

  IF (prefrac(jbot,ikcen) > 0.0_JPRB .AND. pnr(jbot,ikcen) > 0.0_JPRB) EXIT
    
  jbot = jbot + 1

ENDDO

ikbot = klev

DO i=klev,jbot+1,-1

   IF ((pnr(ikbot,ikcen) - pnr(ikbot-1,ikcen)) < 10.0_JPRB) EXIT 

   ikbot = ikbot - 1

ENDDO
 
jbot = MAX(jbot,ikbot)


! set the outputs to missing

palpha(:)=RMDI
pa_path(:,:)= RMDI
P_PWT(:)   = RMDI   !

zRoot_halfPI = SQRT(0.5_JPRB*rpi)

OBLOOP: DO in=1,kobs
      
   IF (pa(in) < pnr(jbot,ikcen) .OR. pa(in) > pnr(klev,ikcen)) CYCLE  
         
   ibot = jbot

   DO 

      IF (pnr(ibot+1,ikcen) - pa(in) > 1.0_JPRB) EXIT 

      ibot=ibot+1

   ENDDO

! calculate the radius at tangent point   

   zrad = 0.5_JPRB*(pradius(ibot,ikcen)+pradius(ibot+1,ikcen))
   zdndr = 1.0E-6_JPRB*(prefrac(ibot+1,ikcen)-prefrac(ibot,ikcen))/ &
               &  (pradius(ibot+1,ikcen)-pradius(ibot,ikcen)) 
  
   IF ( zrad*zdndr > -1.0_JPRB) THEN
  
       zrtan = pradius(ibot,ikcen) + &
             & (pa(in)-pnr(ibot,ikcen))/(1.0_JPRB + zrad*zdndr)

   ELSE
   
       zrtan = zrad   ! probably in a super-refracting layer
       
   ENDIF   
   
! if zrtan is within a 1 m of upper level set to upper level
   
   IF ((zrtan - pradius(ibot+1,ikcen)) > -1.0_JPRB) THEN

       ibot = ibot + 1
          
       zrtan = pradius(ibot,ikcen)
       
   ENDIF     

! save the tangent level number for the EnKF
 
   K_LEVM(in) = ibot
   
! for computing the pressure at the tangent point   
   
   P_PWT(in) = (pradius(ibot+1,ikcen)-zrtan)/ &
&  MAX(1.0_JPRB,(pradius(ibot+1,ikcen)-pradius(ibot,ikcen)))

   P_PWT(in) = MIN(MAX(P_PWT(in),0.0_JPRB),1.0_JPRB)

! don't calculate BA's that may hit orography 
        
   i_below = 0
   
   DO i = ikcen-1, ikcen+1
   
      IF (prefrac(ibot,i) < 0.0_JPRB .OR.prefrac(ibot,i) == RMDI) i_below = i_below + 1
      
   ENDDO
   
   IF (i_below /= 0) CYCLE    
                       

!  set bending angle value  

   zalpha_half(:) = 0.0_JPRB
   
   ll_intercept = .FALSE.

   DO iside = 1,2 
      
      pa_path(in,iside) = pa(in)
      llfirst_1d = .TRUE.
      llone_d_calc = .FALSE.
      zamult = 1.0_JPRB
      IF (iside == 2) zamult  = -1.0_JPRB
      

! initialise vector


      zy(1) = 0.0_JPRB           ! height above tangent point           
      zy(2) = 0.0_JPRB           ! theta
      zy(3) = ASIN(1.0_JPRB)     ! thi
      zy(4) = 0.0_JPRB           ! bending angle 
        
      DO i = ibot,klev-1
        
         IF ( i < MIN(in_2d,klev-1)) THEN  
       
! set the set the splitting  

            isplit = ksplit

! smaller steps near tangent point.

            IF (i - ibot < 2) isplit = 2*ksplit


            IF (i == ibot) THEN
         
               ik = ikcen         

               zdr_max = (pradius(i+1,ik)- zrtan)/REAL(isplit) 
                
               zh = SQRT(2.0_JPRB*pradius(ibot,ik)*zdr_max)
            
            ELSE 
 
               ik = INT((zy(2) + ztheta_tan)/pdsep)+1
               ik = MIN(MAX(1,ik),khoriz)
      
               IF ((prefrac(i,ik) < 0.0_JPRB)   .OR.&
               &prefrac(i,ik) == RMDI) THEN 
      
                  ll_intercept = .TRUE.
      
               ELSE
      
               zdr_max = (pradius(i+1,ik)- pradius(i,ik))/REAL(isplit)               
               zh_up = SQRT(2.0_JPRB*pradius(i,ik)*zdr_max)                                        
               zh = zdr_max/MAX(COS(zy(3)),1.0E-10_JPRB)        
               zh = MIN(zh_up,zh) 
        
            ENDIF 

            ENDIF

            IF (ll_intercept) EXIT 

! estimate the step-length        

                 
! limit to horizontal distance between grid points


            zh = MAX(MIN(zh,zhmax),zhmin)          
         
            zh2 = 0.5_JPRB*zh


! now calculate the path with a RUNGE-KUTTA

            LLEAVING = .FALSE. 
         
            DO  j = 1,isplit 
                 
                DO jj = 1, 2 
                            
                   zyt(:) = zy(:)  
            
                   IF (jj == 2) zyt(:) = zyt(:) + zdydh(:)*zh2   ! use gradients from jj=1 loop

! where are we in the plane    
                 
                   ik = INT((zyt(2) + ztheta_tan)/pdsep)+1
                   ik = MIN(MAX(1,ik),khoriz-1)
                   ikp1 = ik+1
         

! intercepted the orography

                   IF ((prefrac(i,ik) < 0.0_JPRB)   .OR.&
                   &   (prefrac(i,ikp1) < 0.0_JPRB) .OR. &
                   &    prefrac(i,ik) == RMDI       .OR. &
                   &    prefrac(i,ikp1) == RMDI ) THEN 

                  ! intercepted the orography - EXIT

                      ll_intercept = .TRUE.

                   ENDIF

                   IF (ll_intercept) EXIT

! horizontal weighting factor               
            
                   IF ( zyt(2) < ztheta_max .AND. zyt(2) > ztheta_min) THEN
                           
                       zhwt1 = (REAL(ik)*pdsep - (zyt(2)+ztheta_tan))/pdsep    
                       zhwt2 = 1.0_JPRB - zhwt1
            
                   ELSEIF (zyt(2) < ztheta_min) THEN            
            
                       zhwt1 = 1.0_JPRB
                       zhwt2 = 0.0_JPRB
               
                   ELSEIF (zyt(2) > ztheta_max) THEN
                       
                       zhwt1 = 0.0_JPRB
                       zhwt2 = 1.0_JPRB
               
                   ENDIF
!   
! calculate the gradients at that point
!

                   zdydh(1) = MAX(1.0E-10_JPRB,COS(zyt(3)))       

                   zdydh(2) = zamult*SIN(zyt(3))/(zyt(1)+zrtan)

!
! interpolate refractivity and radius to point in plane.
!
    
                   zref_up  = zhwt1*prefrac(i+1,ik)+zhwt2*prefrac(i+1,ikp1)
                   zref_low = zhwt1*prefrac(i,ik) + zhwt2*prefrac(i,ikp1)

                   zrad_up = zhwt1*pradius(i+1,ik)+zhwt2*pradius(i+1,ikp1)
                   zrad_low = zhwt1*pradius(i,ik) + zhwt2*pradius(i,ikp1)
   
! estimate radial gradient
   
                   IF ((zref_up - zref_low) > -1.0E-10_JPRB) THEN
      
                      zdndr2 = 1.0E-6_JPRB*(zref_up-zref_low)/(zrad_up-zrad_low)  ! +ve refrac gradient
   
                   ELSE
   
                      zkval_theta = LOG(zref_low/zref_up)/(zrad_up-zrad_low)

                      zed = MAX(0.0_JPRB,(zyt(1)+zrtan-zrad_low))
         
                      zdndr = - 1.0E-6_JPRB*zkval_theta*zref_low*EXP(-zkval_theta*zed)

                      zdndr2 = MAX(-0.75E-7_JPRB,zdndr)
  
                   ENDIF  
  
                   zdydh(3) = -SIN(zyt(3))*(1.0_JPRB/(zyt(1)+zrtan) + zdndr2)

                   zdydh(4) = - SIN(zyt(3))*zdndr2
  
               ENDDO  ! jj

! ray has intercepted the model surface

               IF (ll_intercept) EXIT 
        
! update with latest estimate of gradient            
   
               zyt(:) = zy(:) + zdydh(:)*zh
            
! check the radius - have we exited the level
                        
               ik = INT((zyt(2) + ztheta_tan)/pdsep)+1
               ik = MIN(MAX(1,ik),khoriz-1)
               ikp1 = ik+1
            
! next step
      
               IF ((prefrac(i,ik) < 0.0_JPRB)   .OR.&
               &   (prefrac(i,ikp1) < 0.0_JPRB) .OR. &
               &    prefrac(i,ik) == RMDI       .OR. &
               &    prefrac(i,ikp1) == RMDI ) ll_intercept = .TRUE.


! will next step hit orography
      
               IF (ll_intercept) EXIT 
                     
! horizontal weighting factor               
            
               IF ( zyt(2) < ztheta_max .AND. zyt(2) > ztheta_min) THEN
                           
                  zhwt1 = (REAL(ik)*pdsep - (zyt(2)+ztheta_tan))/pdsep    
                  zhwt2 = 1.0_JPRB - zhwt1
            
               ELSEIF (zyt(2) < ztheta_min) THEN            
            
                  zhwt1 = 1.0_JPRB
                  zhwt2 = 0.0_JPRB
               
               ELSEIF (zyt(2) > ztheta_max) THEN
            
                  zhwt1 = 0.0_JPRB
                  zhwt2 = 1.0_JPRB
               
               ENDIF    
                              
                    
! radius of pressure level             

               zrad = zhwt1*pradius(i+1,ik)+zhwt2*pradius(i+1,ikp1)   
      
            
! if gone over the boundary scale h
            
               IF ( j == isplit .OR. (zyt(1)+zrtan - zrad) > 0.0_JPRB ) THEN
            
                  LLEAVING = .TRUE.
            
                  zdr_dtheta = 0.0_JPRB
            
                  IF (zyt(2) < ztheta_max .AND. zyt(2) > ztheta_min) &            
                 & zdr_dtheta = (pradius(i+1,ikp1)-pradius(i+1,ik))/pdsep
        
                  zhuse = zh - (zyt(1)+zrtan-zrad)/(zdydh(1) - zdr_dtheta*zdydh(2))

                  zhuse = MAX(MIN(zhuse,zhmax),zhmin)
                                             
               ELSE 
            
                  zhuse = zh  
                           
               ENDIF 
         
                        
! update the position vector

               zy(:) = zy(:) + zdydh(:)*zhuse
                   
               IF (LLEAVING) EXIT  

! try to maintain roughly the same radial increment by adjusting h

               IF (j < isplit) THEN
         
               zdr = (zrad-zy(1)-zrtan)/REAL(isplit-j)
         
               zh = MIN(zh,zdr/MAX(COS(zy(3)),1.0E-10_JPRB))
            
               zh = MAX(MIN(zh,zhmax),zhmin)
            
               zh2 = 0.5_JPRB*zh
                                
               ENDIF 

            ENDDO  ! complete path thru ith layer

      ELSE 


! DO 1D calculation


         IF (llfirst_1d) THEN
         
            ik = NINT((zy(2) + ztheta_tan)/pdsep)+1
            ik = MIN(MAX(1,ik),khoriz-1)
            pa_path(in,iside) = &
           &(1.0_JPRB+1.0E-6_JPRB*prefrac(i,ik))*((zy(1)+zrtan)*SIN(zy(3)))
            zaval = pa_path(in,iside)
   
! testing.
   
            zaval = pa(in)
   
 
            zalpha_half(iside) = zy(4)
   
   
            llfirst_1d = .FALSE.
            
          ENDIF     

!
! Continue with 1D bending angle calculation
!
         IF ( i == ibot) THEN 

! we are doing a 1d calc for entire ray path
      
            llone_d_calc = .TRUE. 
            zref_low = prefrac(ibot,ik)*EXP(-zkval(ibot,ik)*(pa(in)-pnr(ibot,ik)))
            zaval = pa(in)
            pa_path(in,iside) = pa(in)  
            znr_low = pa(in)
        
         ELSE 
      
            zref_low = prefrac(i,ik) 
            znr_low  = pnr(i,ik) 
         
         ENDIF

         
         IF ((PREFRAC(i+1,ik)-PREFRAC(i,ik)) > -1.0E-10_JPRB) THEN  
!
! Allow the refractivity to increase with height when calculating bending angle 
! Occurs in ~ 8% of cases.

! Assume a constant gradient 
    
             ZDN_DX = (PREFRAC(i+1,ik)-PREFRAC(i,ik))/(PNR(i+1,ik)-PNR(i,ik))
       
             ZTUP = SQRT( PNR(i+1,ik)-PA(IN))       
      
             ZTLOW = 0.0_JPRB
       
             IF (i > ibot)  ZTLOW = SQRT( PNR(i,ik)-PA(IN))
           
             ZDALPHA  = - 1.0E-6_JPRB*SQRT(2.0_JPRB*PA(IN))* ZDN_DX*(ZTUP-ZTLOW)
      
         ELSE


            ztlow = 0.0_JPRB
            IF (i > ibot) ztlow = SQRT(MAX(zkval(i,ik)*(pnr(i,ik) - zaval),1.0E-10_JPRB))

            ztup = SQRT(MAX(zkval(i,ik)*(pnr(i+1,ik)-zaval),1.0E-10_JPRB))


! calculate the error functions within this routine rather than an external function call.


            IF (i == ibot) THEN
                                   
               zerf_low = 0.0_JPRB         
                 
               zt = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*ztup)
            
               zerf_up= &
              &1.0_JPRB-(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*zt)*zt)*zt*EXP(-(ztup*ztup))            
         
            ELSEIF (i > ibot .AND. i < klev-1) THEN
                    
! lower
               zt = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*ztlow) 
            
               zerf_low = -(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*zt)*zt)*zt*EXP(-(ztlow*ztlow)) 

! upper

               zt = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*ztup)
            
               zerf_up= -(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*zt)*zt)*zt*EXP(-(ztup*ztup))            
                        
            ELSE
         
               zerf_up = 0.0_JPRB 
         
               zt = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*ztlow) 
            
               zerf_low = -(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*zt)*zt)*zt*EXP(-(ztlow*ztlow)) 
            
            ENDIF     
          
          
            zdiff_erf = zerf_up - zerf_low 

! bending angle          
         
            zdalpha    =  &
           & 1.0E-6_JPRB * zRoot_halfPI* SQRT(zaval*zkval(i,ik)) & 
           & * zref_low*EXP(zkval(i,ik)*(znr_low-zaval))*zdiff_erf 
 
 
         ENDIF 
 
         zalpha_half(iside) = zalpha_half(iside) + zdalpha 
          

      ENDIF 
      
      IF (ll_intercept) EXIT   ! the model level loop                                
          
      ENDDO  ! i the layers
      
      IF (ll_intercept) EXIT   ! the iside loop              

! if we performed a 1d calculation don't evaluate iside = 2

     
      IF (llone_d_calc) THEN
      
         zalpha_half(2) = zalpha_half(1)
          
         EXIT  ! exiting the iside loop
     
     ENDIF      


   ENDDO ! iside

! the total bending angle adding both sides

   IF (ll_intercept) THEN

! hit the model orography along 2d path

      palpha(in) = RMDI
   
   ELSE
       
      palpha(in) = zalpha_half(1) + zalpha_half(2) 
      
   ENDIF  
     
   
ENDDO OBLOOP

IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHARKM2',1,ZHOOK_HANDLE)

END SUBROUTINE gpscalc_alphaRKm2
