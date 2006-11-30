!**************************************************************
! calculate the bending angle "alpha" for impact parameters a

SUBROUTINE rtlimb_calc_pathCG_2d(nobs,   & ! no.of observations
                       nlev,      & ! no. of vertical levels
		       nhoriz,    & ! no. of horizontal layers  ODD
		       msplit,    & ! for splitting the layers - variable with layer
		       dsep,      & ! the angular spacing 
                       kcen,      & ! index of the reference profile
                       th_tan,    & ! thetas for tangent pts (relative to kcen)
                       ia,        & ! index for impact parameter values
   		       refrac,    & ! refractivity
		       radius,    & ! radius values
		       nr,        & ! nr product
		       temp,      & ! temperature on pressure levs
		       h2o,       & ! water vapour
		       o3,        & ! ozone
		       lndn,      & ! log of density
		       ds,        & ! partial path length along rays
		       vlev,      & ! values on pressure levels along ray-path
		       TCG)         ! Curtis-Godson temps. 

! Description:
!
! History:
!
! Version Date     Comment
! ------- -------- -------
! 1.0     ??/??/?? Original version. Sean Healy
! 1.1     05/10/04 Variable tangent point theta (Niels Bormann)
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

#include "rtlimb_erf.h"

!
! subroutine args. 
!

Integer(Kind=jpim), INTENT(IN)  :: nobs           ! size of ob. vector
Integer(Kind=jpim), INTENT(IN)  :: nlev           ! no. of refractivity levels
Integer(Kind=jpim), INTENT(IN)  :: nhoriz         ! no. of horizontal locations
Integer(Kind=jpim), INTENT(IN)  :: msplit         ! split a layer into "msplit" sections
Real(Kind=jprb),    INTENT(IN)  :: dsep           ! angular spacing of grid
Integer(Kind=jpim), INTENT(IN)  :: kcen           ! index of the reference profile
Real(Kind=jprb),    INTENT(IN)  :: th_tan(nobs)   ! thetas for tangent pts (rel. to kcen)
Integer(Kind=jpim), INTENT(IN)  :: ia(nobs)       ! index of impact parameters 
Real(Kind=jprb),    INTENT(IN)  :: refrac(nlev,nhoriz)   ! refractivity values on levels
Real(Kind=jprb),    INTENT(IN)  :: radius(nlev,nhoriz)   ! radius values
Real(Kind=jprb),    INTENT(IN)  :: nr(nlev,nhoriz)       ! index * radius product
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

Integer(Kind=jpim) :: i,n,m,iside,k
Real(Kind=jprb)    :: kval
Real(Kind=jprb)    :: root_halfpi
Real(Kind=jprb)    :: tup,tlow
Real(Kind=jprb)    :: diff_erf
Real(Kind=jprb)    :: dalpha
Real(Kind=jprb)    :: dthi,thi_up,thi_low
Real(Kind=jprb)    :: rad
Real(Kind=jprb)    :: sinthi,rad_over_sinthi
Real(Kind=jprb)    :: xup,xlow,xmid,dx
Real(Kind=jprb)    :: hwt1,hwt2
Real(Kind=jprb)    :: wt1,wt2

Real(Kind=jprb)    :: temp_low,temp_up
Real(Kind=jprb)    :: h2o_low,h2o_up
Real(Kind=jprb)    :: o3_low,o3_up
Real(Kind=jprb)    :: lndn_low,lndn_up

Real(Kind=jprb)    :: nr_low,nr_up
Real(Kind=jprb)    :: ref_up,ref_low
Real(Kind=jprb)    :: rad_low,rad_up


Real(Kind=jprb)    :: t_val,den_val,h2o_val,o3_val, mix_val
Real(Kind=jprb)    :: deltas,Twt(5)
Real(Kind=jprb)    :: theta,dtheta,theta_cen,theta_tan,theta_min,theta_max 
Real(Kind=jprb)    :: xup_prv
Real(Kind=jprb)    :: avar,dn_dtheta,dz_dtheta,dn_dz

Real(Kind=jprb)    :: zhook_handle

!============================================

If (lhook) Call dr_hook('RTLIMB_CALC_PATHCG_2D',0,zhook_handle)

Root_halfPI = SQRT(0.5_jprb*pi)

!
! set the outputs to missing
!

TCG(:,:,:,:)=badval
vlev(:,:,:,:) =badval
ds(:,:,:)   =badval

!
! the reference profile kcen
!

theta_cen = REAL(kcen-1, KIND(theta_cen))*dsep 

DO n=1,nobs

   DO iside = 1,2 
    
!
!  set bending angle value  
!   

      theta_tan = th_tan(n) + theta_cen
      theta_min = -theta_tan
      theta_max = (nhoriz-1)*dsep - theta_tan
      theta = 0.0_jprb      

      k = INT((theta + theta_tan)/dsep)+1
      k = MIN(MAX(1,k),nhoriz-1)
      hwt1 = (REAL(k, KIND(hwt1))*dsep - (theta+theta_tan))/dsep    
      hwt1 = MIN(MAX(0.0_jprb,hwt1),1.0_jprb)
      hwt2 = 1.0_jprb - hwt1

      avar = hwt1*nr(ia(n),k) + hwt2*nr(ia(n),k+1)   ! this now varies

      thi_low = 0.5_jprb*pi 

      DO i = ia(n), nlev-1

         k = INT((theta + theta_tan)/dsep)+1
	 k = MIN(MAX(1,k),nhoriz)

! radius and sinthi value used for path-length calculation
	                           
         rad    = 0.5_jprb*(radius(i,k)+radius(i+1,k))
	 sinthi = 0.5_jprb*avar*(1.0_jprb/nr(i,k) + 1.0_jprb/nr(i+1,k))
	 rad_over_sinthi = rad/sinthi
	 
	 Twt(:) = 0.0_jprb
         TCG(n,i,:,iside)=0.0_jprb
	 ds(n,i,iside) = 0.0_jprb
	 
         DO m = 1,msplit  
	    
  	    k=INT((theta + theta_tan)/dsep)+1	    
	    k = MIN(MAX(1,k),nhoriz-1)
	       
! horizontal weighting factor	       
	       
            hwt1 = (REAL(k, KIND(hwt1))*dsep - (theta+theta_tan))/dsep
	    hwt1 = MAX(0.0_jprb,MIN(hwt1,1.0_jprb))
	    
	    hwt2 = 1.0_jprb - hwt1
                      
	    nr_low = hwt1*nr(i,k) + hwt2*nr(i,k+1)
	    nr_up  = hwt1*nr(i+1,k) + hwt2*nr(i+1,k+1)

	    ref_low = hwt1*refrac(i,k) + hwt2*refrac(i,k+1)
	    ref_up  = hwt1*refrac(i+1,k) + hwt2*refrac(i+1,k+1)

            temp_low = hwt1*temp(i,k) + hwt2*temp(i,k+1)
	    temp_up  = hwt1*temp(i+1,k) + hwt2*temp(i+1,k+1)     	       
	       
	    h2o_low = hwt1*h2o(i,k) + hwt2*h2o(i,k+1)
	    h2o_up  = hwt1*h2o(i+1,k) + hwt2*h2o(i+1,k+1)
	       
            o3_low = hwt1*o3(i,k) + hwt2*o3(i,k+1)
	    o3_up  = hwt1*o3(i+1,k) + hwt2*o3(i+1,k+1)	                     
			     
	    lndn_low = hwt1*lndn(i,k) + hwt2*lndn(i,k+1)
	    lndn_up = hwt1*lndn(i+1,k) + hwt2*lndn(i+1,k+1)
	       		      
             
	    IF (m == 1) THEN
              vlev(n,i,1,iside) = hwt1*temp(i,k)   + hwt2*temp(i,k+1)
              vlev(n,i,2,iside) = hwt1*h2o(i,k)    + hwt2*h2o(i,k+1)
              vlev(n,i,3,iside) = hwt1*o3(i,k)     + hwt2*o3(i,k+1)
              vlev(n,i,4,iside) = hwt1*radius(i,k) + hwt2*radius(i,k+1)
            ENDIF

! new bit for calculating the change in "a"

            dn_dtheta = 0.0_jprb	    
            IF (theta > theta_min .AND. theta < theta_max) THEN
	    
! on constant pressure levels	    
	    
              dn_dtheta = 0.5_jprb*(refrac(i,k+1)  + refrac(i+1,k+1) - &
                               refrac(i,k)    - refrac(i+1,k))/dsep	    

               
              dz_dtheta = 0.5_jprb*(radius(i,k+1) + radius(i+1,k+1) - &
                               radius(i,k)   - radius(i+1,k))/dsep 
		  
              dn_dz = 0.5_jprb*(refrac(i+1,k+1)-refrac(i,k+1))/&
         	          (radius(i+1,k+1)-radius(i,k+1))
			      
	      dn_dz = dn_dz+ &
	            0.5_jprb*(refrac(i+1,k)-refrac(i,k))/   &
	      	        (radius(i+1,k)-radius(i,k))
			   		      
! on height levels
		  
	      dn_dtheta = dn_dtheta + dn_dz*dz_dtheta

            ENDIF


            kval = MAX(1.0E-6_jprb,LOG(ref_low/ref_up)/(nr_up-nr_low))
	    
	    dx = (nr_up-nr_low)/REAL(msplit, KIND(dx))
  
            xlow   = nr_low + REAL(m-1, KIND(xlow))*dx

            xup    = nr_low + REAL(m, KIND(xup))*dx  ! better than "xup = xlow + dx" which suffers from round-off error 
	    xmid   = nr_low + (REAL(m, KIND(xmid))-0.5_jprb)*dx

	    thi_up  = ASIN(MIN(1.0_jprb,avar/xup))
	    dthi    = thi_up - thi_low  

            thi_low = MIN(thi_low,thi_up)
	
	    tlow = 0.0_jprb 
	    IF ((xlow - avar) > 0.0_jprb) tlow = SQRT(kval*(xlow-avar)) 
	 	 
	    tup = 0.0_jprb
            IF ((xup - avar) > 0.0_jprb) tup = SQRT(kval*(xup-avar))

!
! the bending over the element of path 
!
	    diff_erf = rtlimb_erf(tup) - rtlimb_erf(tlow)
	    diff_erf = MAX(1.0E-18_jprb,diff_erf)	               
   
            dalpha = Root_halfPI* &
	             SQRT(kval*avar)*ref_low*EXP(kval*(nr_low-avar))*diff_erf
	 
!
! change in angular position in plane
!        
	    dtheta = MAX(1.0E-18_jprb,dalpha - dthi)
	    
	    deltas = dtheta*rad_over_sinthi 
	
            IF (iside == 1) THEN
	    
	        theta = theta + dtheta    ! satellite side
		
		theta = MIN(theta,theta_max)
		
		avar = avar + dn_dtheta*deltas

	    ELSE
	    
	        theta = theta - dtheta	  
		
		theta = MAX(theta,theta_min)
		
		avar = avar -dn_dtheta*deltas

            ENDIF 
           
	   
!
! total path 
!

            ds(n,i,iside) = ds(n,i,iside)+deltas
          
!
! for linear vertical interpolation of density, Temp,O3,H20
!      

            wt1 = (nr_up - xmid)/(nr_up-nr_low)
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

          
         ENDDO ! m  

! now normalise the Curtis-Godson temps.

         DO m=1,5
	 
	    TCG(n,i,m,iside) = TCG(n,i,m,iside)/Twt(m)
	 
	 ENDDO             


      ENDDO  ! i the layers

!
! calculate the temps on the upper bounday
!
      
      k=INT((theta + theta_tan)/dsep)+1	    
      k = MIN(MAX(1,k),nhoriz-1)
	       
! horizontal weighting factor	       
	       
      hwt1 = (REAL(k, KIND(hwt1))*dsep - (theta+theta_tan))/dsep    
      hwt1 = MAX(0.0_jprb,MIN(hwt1,1.0_jprb))

      hwt2 = 1.0_jprb - hwt1            

      vlev(n,nlev,1,iside) = hwt1*temp(nlev,k)   + hwt2*temp(nlev,k+1)
      vlev(n,nlev,2,iside) = hwt1*h2o(nlev,k)    + hwt2*h2o(nlev,k+1)
      vlev(n,nlev,3,iside) = hwt1*o3(nlev,k)     + hwt2*o3(nlev,k+1)
      vlev(n,nlev,4,iside) = hwt1*radius(nlev,k) + hwt2*radius(nlev,k+1)
    

   ENDDO ! iside


ENDDO ! all the observations

If (lhook) Call dr_hook('RTLIMB_CALC_PATHCG_2D',1,zhook_handle)

RETURN
          
END SUBROUTINE rtlimb_calc_pathCG_2d
