!**************************************************************
! calculate the bending angle "alpha" for impact parameters a

SUBROUTINE rtlimb_calc_pathRK(nobs,   & ! no.of observations
                       nlev,   & ! no. of vertical levels
		       nhoriz, & ! no. of horizontal layers  ODD
		       msplit, & ! for splitting the layers - variable with layer
		       dsep,   & ! the angular spacing 
                       a,      & ! impact parameter values
   		       refrac, & ! refractivity
		       radius, & ! radius values
		       temp,   & ! temperature on pressure levs
		       h2o,    & ! water vapour
		       o3,     & ! ozone
		       lndn,   & ! log of density
		       ds,     & ! partial path length along rays
		       vlev,   & ! values on pressure levels along ray-path
		       TCG)      ! Curtis-Godson temps. 
		       
! Description:
!
! History:
!
! Version Date     Comment
! ------- -------- -------
! 1.0     ??/??/?? Original version. Sean Healy
!
! Code Description:
!   Language:		Fortran 90 
!   Software Standards: GTDP 8
!
!
! End of header -------------------------------------------------------		   
USE rtlimb_const, Only :     &
      pi

  Use mod_rtlimb_cparam, Only :   &
        badval

  Use parkind1, Only : jpim,    jprb
 
  Use yomhook   ,Only : lhook,   dr_hook

IMPLICIT NONE

!
! subroutine args. 
!

Integer(Kind=jpim), INTENT(IN)  :: nobs           ! size of ob. vector
Integer(Kind=jpim), INTENT(IN)  :: nlev           ! no. of refractivity levels
Integer(Kind=jpim), INTENT(IN)  :: nhoriz         ! no. of horizontal locations
Integer(Kind=jpim), INTENT(IN)  :: msplit(nlev-1) ! split a layer into "msplit" sections
Real(Kind=jprb),    INTENT(IN)  :: dsep           ! angular spacing of grid
Real(Kind=jprb),    INTENT(IN)  :: a(nobs)        ! impact parameter - NOW assumed to be on pressure levels
Real(Kind=jprb),    INTENT(IN)  :: refrac(nlev,nhoriz)   ! refractivity values on levels
Real(Kind=jprb),    INTENT(IN)  :: radius(nlev,nhoriz)   ! radius values
Real(Kind=jprb),    INTENT(IN)  :: temp(nlev,nhoriz)
Real(Kind=jprb),    INTENT(IN)  :: h2o(nlev,nhoriz)
Real(Kind=jprb),    INTENT(IN)  :: o3(nlev,nhoriz)
Real(Kind=jprb),    INTENT(IN)  :: lndn(nlev,nhoriz)
Real(Kind=jprb),    INTENT(OUT) :: ds(nobs,nlev-1,2)   ! path length
Real(Kind=jprb),    INTENT(OUT) :: vlev(nobs,nlev,4,2) ! Values on pressure levels 
Real(Kind=jprb),    INTENT(OUT) :: TCG(nobs,nlev-1,5,2) ! Curtis-Godson temps 
		       
!
! local variables
!

Integer(Kind=jpim) :: i,n,m,ibot,jbot,iside,k,kp1
Integer(Kind=jpim) :: kcen
LOGICAL            :: COMPLETE
Real(Kind=jprb)    :: rad
Real(Kind=jprb)    :: hwt1,hwt2
Real(Kind=jprb)    :: wt1,wt2
Real(Kind=jprb)    :: amult
Real(Kind=jprb)    :: h,h2
Real(Kind=jprb)    :: y(3),yt(3)
Real(Kind=jprb)    :: dydh(3),dydht(3,4)
Real(Kind=jprb)    :: theta,theta_tan,theta_min,theta_max
Real(Kind=jprb)    :: dr_max,dr_dtheta,rtan
Real(Kind=jprb)    :: rad_mid,rad_up,rad_low
Real(Kind=jprb)    :: temp_low,temp_up
Real(Kind=jprb)    :: h2o_low,h2o_up
Real(Kind=jprb)    :: o3_low,o3_up
Real(Kind=jprb)    :: lndn_low,lndn_up
Real(Kind=jprb)    :: t_val,den_val,h2o_val,o3_val,mix_val
Real(Kind=jprb)    :: deltas,Twt(5)

Real(Kind=jprb)    :: zhook_handle

!==========================================

If (lhook) Call dr_hook('RTLIMB_CALC_PATHRK',0,zhook_handle)

!
! set the outputs to missing
!

ds(:,:,:)   =badval
TCG(:,:,:,:)=badval
vlev(:,:,:,:) =badval

!
! the central profile kcen
!

kcen = nhoriz/2 + 1
theta_tan = REAL(kcen-1, KIND(theta_tan))*dsep 
theta_min = -theta_tan
theta_max =  theta_tan


DO n=1,nobs
   
   ibot = 1

   DO 

      IF (ABS(a(n) - radius(ibot,kcen)) < 1.0_jprb) EXIT   ! assuming "a" is on one of the pressure levels

      ibot=ibot+1

   ENDDO
 
!
!  set bending angle value  
!   

   DO iside = 1,2 
   

! amult is used to insure the derivs have the correct signs either side of the TP
 
      amult = 1.0_jprb
      IF (iside == 2) amult  = -1.0_jprb
      
      rtan = a(n)   ! note a(n) should now be the RADIUS of the tangent height
      y(1) = 0.0_jprb
      y(2) = 0.0_jprb
      y(3) = ASIN(1.0_jprb)
        
      DO i = ibot,nlev-1 

         Twt(:) = 0.0_jprb
         TCG(n,i,:,iside)=0.0_jprb
         ds(n,i,iside) = 0.0_jprb
	
         IF (i == ibot) THEN
	 
	    k = kcen

! values on boundary
	    
	    vlev(n,i,1,iside) = temp(i,kcen)
	    vlev(n,i,2,iside) = h2o(i,kcen)
	    vlev(n,i,3,iside) = o3(i,kcen)
	    vlev(n,i,4,iside) = radius(i,kcen)

	    	 
         ELSE

            k = INT((y(2) + theta_tan)/dsep)+1
	    k = MIN(MAX(1,k),nhoriz)

         ENDIF

     	 dr_max = (radius(i+1,k)-radius(i,k))/msplit(i) 

         h = SQRT(2.0_jprb*radius(ibot,k))* &
             (SQRT(dr_max+radius(i,k)-radius(ibot,k)) - &
             SQRT(MAX(1.0E-10_jprb,(radius(i,k)-radius(ibot,k)))))     
	    
	 h2 = 0.5_jprb*h
         COMPLETE = .FALSE.

!
! now calculate the path-length with a RUNGE-KUTTA
!
	 
	 DO	  
	  	  
	    IF (COMPLETE) EXIT  ! worked out the pathlength in this level

! RUNGE-KUTTA bit

	    yt(:) = y(:)  
	    
! first calculation of derivs

	    CALL rtlimb_pderivs(nlev,nhoriz,i,dsep,rtan,theta_tan,amult,refrac,radius,yt,dydht(:,1)) 
	 
	    yt(:) = y(:) + dydht(:,1)*h2

! second call at new yt
	    
	    CALL rtlimb_pderivs(nlev,nhoriz,i,dsep,rtan,theta_tan,amult,refrac,radius,yt,dydht(:,2)) 
 
            yt(:) = y(:) + dydht(:,2)*h2
	    
! third call at new yt
	    
	    CALL rtlimb_pderivs(nlev,nhoriz,i,dsep,rtan,theta_tan,amult,refrac,radius,yt,dydht(:,3)) 
 
            yt(:) = y(:) + dydht(:,3)*h

! fourth last call
           
	    CALL rtlimb_pderivs(nlev,nhoriz,i,dsep,rtan,theta_tan,amult,refrac,radius,yt,dydht(:,4)) 

! weighted deriv. 
	     	 
            dydh(:) = (dydht(:,1)+dydht(:,4)+2.0_jprb*(dydht(:,2)+dydht(:,3)))/6.0_jprb
	    
	    yt(:) = y(:) + dydh(:)*h
	    
!
! check the radius - have we exited the level?
!	    
	    
	    k = INT((yt(2) + theta_tan)/dsep)+1
	    k = MIN(MAX(1,k),nhoriz)
	    kp1 = MIN(nhoriz,k+1)	
	 
! horizontal weighting factor	       
	       
            hwt1 = (REAL(k, KIND(hwt1))*dsep - (yt(2)+theta_tan))/dsep
	    hwt1 = MAX(MIN(1.0_jprb,hwt1),0.0_jprb)	        
	    hwt2 = 1.0_jprb - hwt1
! radius of pressure level at current location	     
	    rad = hwt1*radius(i+1,k)+hwt2*radius(i+1,kp1)   

! if gone over the boundary scale h
	    
	    IF ( (yt(1)+rtan) > rad) THEN
	    	
	       dr_dtheta = (radius(i+1,kp1)-radius(i+1,k))/dsep

! reduce the step-length - simple linear correction
		    
	       h = h - (yt(1)+rtan-rad)/(dydh(1) - dr_dtheta*dydh(2))
	    
	       COMPLETE = .TRUE. 
	             
	    ENDIF 
!	 
! Update the path-length
!
            deltas = h	 ! used in Curtis-Godson	 
	    ds(n,i,iside) = ds(n,i,iside)+ deltas
	    
!
! update the position vector (temporary)
!	    	 
	    yt(:) = y(:) + dydh(:)*h 

!
! store the radius and theta value of the mid point of step
!	  
            rad_mid = rtan + 0.5_jprb*(y(1)+yt(1))
	    theta = 0.5_jprb*(y(2) + yt(2)) 

!
! Update y for next section of path
!	    
	    y(:) = yt(:)
	
! try to maintain roughly the same radial increment by adjusting h
	 
	    h = MIN(h,dr_max/COS(y(3)))
	    h2 = 0.5_jprb*h

!
! now perform the Curtis-Godson calculations  Probably should be in another sub-routine 
!
	       
	    k=INT((theta + theta_tan)/dsep)+1	       
	    k = MIN(MAX(1,k),nhoriz-1)	       
            kp1 = MIN(nhoriz,k+1) 

                        
! horizontal weighting factor	       
	       
            hwt1 = (REAL(k, KIND(hwt1))*dsep - (theta+theta_tan))/dsep
	    hwt1 = MAX(MIN(1.0_jprb,hwt1),0.0_jprb)	           
	    hwt2 = 1.0_jprb - hwt1

            rad_low = hwt1*radius(i,k) + hwt2*radius(i,kp1)
            rad_up  = hwt1*radius(i+1,k) + hwt2*radius(i+1,kp1)

            temp_low = hwt1*temp(i,k) + hwt2*temp(i,kp1)
	    temp_up  = hwt1*temp(i+1,k) + hwt2*temp(i+1,kp1)     	       
	       
	    h2o_low = hwt1*h2o(i,k) + hwt2*h2o(i,kp1)
	    h2o_up  = hwt1*h2o(i+1,k) + hwt2*h2o(i+1,kp1)
	       
            o3_low = hwt1*o3(i,k) + hwt2*o3(i,kp1)
	    o3_up  = hwt1*o3(i+1,k) + hwt2*o3(i+1,kp1)	                     
			     
	    lndn_low = hwt1*lndn(i,k) + hwt2*lndn(i,kp1)
	    lndn_up = hwt1*lndn(i+1,k) + hwt2*lndn(i+1,kp1)

!
! for linear vertical interpolation of density, Temp,O3,H20
!      

            wt1 = (rad_up - rad_mid)/(rad_up-rad_low)
	    wt1 = MAX(MIN(1.0_jprb,wt1),0.0_jprb)	        
	    wt2 = 1.0_jprb-wt1
	    
!
! density,temp o3,h20 value at 'xmid'
!

	    den_val =  EXP(wt1*lndn_low + wt2*lndn_up)
            T_val   =      wt1*temp_low + wt2*temp_up 
            o3_val  =  EXP(wt1*LOG(o3_low)   + wt2*LOG(o3_up))
            h2o_val =  EXP(wt1*LOG(h2o_low)  + wt2*LOG(h2o_up))
            mix_val =  EXP(wt1*LOG(h2o_low+o3_low) + wt2*LOG(h2o_up+o3_up))

!
! Curtis-Godson temps.
! 
            
	    TCG(n,i,1,iside) = TCG(n,i,1,iside) + den_val*T_val*deltas
	    TCG(n,i,2,iside) = TCG(n,i,2,iside) + den_val*T_val*deltas*h2o_val
	    TCG(n,i,3,iside) = TCG(n,i,3,iside) + den_val*T_val*deltas*o3_val
	    TCG(n,i,4,iside) = TCG(n,i,4,iside) + den_val*T_val*deltas*mix_val
! H2O
	    TCG(n,i,5,iside) = TCG(n,i,5,iside) + den_val*deltas*h2o_val
!
! for normalising the CG weighted temperatures
!
            Twt(1) = Twt(1) + den_val*deltas
	    Twt(2) = Twt(2) + den_val*deltas*h2o_val
	    Twt(3) = Twt(3) + den_val*deltas*o3_val
	    Twt(4) = Twt(4) + den_val*deltas*mix_val
            Twt(5) = Twt(5) + den_val*deltas
	   
	   
	    	 
	 ENDDO  ! complete path thru ith layer

!
! normalise the CG temps
!

         DO m=1,5
	 
	    TCG(n,i,m,iside) = TCG(n,i,m,iside)/Twt(m)
	 
	 ENDDO             

!
! Store the params on the upper boundary
!
      
         k=INT((y(2) + theta_tan)/dsep)+1	    
         k = MIN(MAX(1,k),nhoriz-1)
	 kp1 = MIN(nhoriz,kp1)
	       
! horizontal weighting factor	       
	       
         hwt1 = (REAL(k, KIND(hwt1))*dsep - (y(2)+theta_tan))/dsep
	 hwt1 = MAX(MIN(1.0_jprb,hwt1),0.0_jprb)	           
         hwt2 = 1.0_jprb - hwt1            
         vlev(n,i+1,1,iside) = hwt1*temp(i+1,k) + hwt2*temp(i+1,kp1)
         vlev(n,i+1,2,iside) = hwt1*h2o(i+1,k)  + hwt2*h2o(i+1,kp1)
         vlev(n,i+1,3,iside) = hwt1*o3(i+1,k)   + hwt2*o3(i+1,kp1)
         vlev(n,i+1,4,iside) = hwt1*radius(i+1,k) + hwt2*radius(i+1,kp1)
     
        

      ENDDO  ! i the layers


   ENDDO ! iside
    
    
ENDDO ! all the observations

If (lhook) Call dr_hook('RTLIMB_CALC_PATHRK',1,zhook_handle)

RETURN

          
END SUBROUTINE rtlimb_calc_pathRK
