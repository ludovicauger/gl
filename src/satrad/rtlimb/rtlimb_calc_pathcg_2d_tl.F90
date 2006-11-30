!**************************************************************
! calculate the bending angle "alpha" for impact parameters a

SUBROUTINE rtlimb_calc_pathCG_2d_tl(nobs,   & ! no.of observations
                       nlev,      & ! no. of vertical levels
		       nhoriz,    & ! no. of horizontal layers  ODD
		       msplit,    & ! for splitting the layers - variable with layer
		       dsep,      & ! the angular spacing 
                       kcen,      & ! index of the reference profile
                       th_tan,    & ! thetas for tangent pts (relative to kcen)
                       ia,        & ! index for impact parameter values
   		       refrac,    & ! refractivity
		       refrac_prime, &
		       radius,    & ! radius values
		       radius_prime, &
		       nr,        & ! nr product
		       nr_prime, &
		       temp,      & ! temperature on pressure levs
		       temp_prime, &
		       h2o,       & ! water vapour
		       h2o_prime, &
		       o3,        & ! ozone
		       o3_prime, &
		       lndn,      & ! log of density
		       lndn_prime, &
		       ds,        & ! partial path length along rays
		       ds_prime, &
		       vlev,      & ! values on pressure levels along ray-path
		       vlev_prime, &
		       TCG, &
		       TCG_prime)         ! Curtis-Godson temps. 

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
#include "rtlimb_erf_tl.h"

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
Real(Kind=jprb),    INTENT(IN)  :: refrac_prime(nlev,nhoriz)   ! refractivity values on levels
Real(Kind=jprb),    INTENT(IN)  :: radius(nlev,nhoriz)   ! radius values
Real(Kind=jprb),    INTENT(IN)  :: radius_prime(nlev,nhoriz)   ! radius values
Real(Kind=jprb),    INTENT(IN)  :: nr(nlev,nhoriz)       ! index * radius product
Real(Kind=jprb),    INTENT(IN)  :: nr_prime(nlev,nhoriz)       ! index * radius product
Real(Kind=jprb),    INTENT(IN)  :: temp(nlev,nhoriz)
Real(Kind=jprb),    INTENT(IN)  :: temp_prime(nlev,nhoriz)
Real(Kind=jprb),    INTENT(IN)  :: h2o(nlev,nhoriz)
Real(Kind=jprb),    INTENT(IN)  :: h2o_prime(nlev,nhoriz)
Real(Kind=jprb),    INTENT(IN)  :: o3(nlev,nhoriz)
Real(Kind=jprb),    INTENT(IN)  :: o3_prime(nlev,nhoriz)
Real(Kind=jprb),    INTENT(IN)  :: lndn(nlev,nhoriz)
Real(Kind=jprb),    INTENT(IN)  :: lndn_prime(nlev,nhoriz)
Real(Kind=jprb),    INTENT(OUT) :: ds(nobs,nlev-1,2)   ! path length
Real(Kind=jprb),    INTENT(OUT) :: ds_prime(nobs,nlev-1,2)   ! path length
Real(Kind=jprb),    INTENT(OUT) :: vlev(nobs,nlev,4,2) ! Values on pressure levels
Real(Kind=jprb),    INTENT(OUT) :: vlev_prime(nobs,nlev,4,2) ! Values on pressure levels
Real(Kind=jprb),    INTENT(OUT) :: TCG(nobs,nlev-1,5,2) ! Curtis-Godson temps 
Real(Kind=jprb),    INTENT(OUT) :: TCG_prime(nobs,nlev-1,5,2) ! Curtis-Godson temps 

		       
!
! local variables
!

Integer(Kind=jpim) :: i,n,m,iside,k
Real(Kind=jprb) :: kval
Real(Kind=jprb) :: kval_prime
Real(Kind=jprb) :: root_halfpi
Real(Kind=jprb) :: tup,tlow
Real(Kind=jprb) :: tup_prime,tlow_prime
Real(Kind=jprb) :: erf,diff_erf
Real(Kind=jprb) :: erf_up_prime,erf_low_prime,diff_erf_prime
Real(Kind=jprb) :: dalpha
Real(Kind=jprb) :: dalpha_prime
Real(Kind=jprb) :: dthi,thi_up,thi_low
Real(Kind=jprb) :: dthi_prime,thi_up_prime,thi_low_prime
Real(Kind=jprb) :: rad
Real(Kind=jprb) :: rad_prime
Real(Kind=jprb) :: sinthi,rad_over_sinthi
Real(Kind=jprb) :: sinthi_prime,rad_over_sinthi_prime

Real(Kind=jprb) :: xup,xlow,xmid,dx
Real(Kind=jprb) :: xup_prime,xlow_prime,xmid_prime,dx_prime
Real(Kind=jprb) :: hwt1,hwt2
Real(Kind=jprb) :: hwt1_prime,hwt2_prime
Real(Kind=jprb) :: wt1,wt2
Real(Kind=jprb) :: wt1_prime,wt2_prime
Real(Kind=jprb) :: temp_low,temp_up
Real(Kind=jprb) :: temp_low_prime,temp_up_prime
Real(Kind=jprb) :: h2o_low,h2o_up
Real(Kind=jprb) :: h2o_low_prime,h2o_up_prime
Real(Kind=jprb) :: o3_low,o3_up
Real(Kind=jprb) :: o3_low_prime,o3_up_prime
Real(Kind=jprb) :: lndn_low,lndn_up
Real(Kind=jprb) :: lndn_low_prime,lndn_up_prime
Real(Kind=jprb) :: nr_low,nr_up
Real(Kind=jprb) :: nr_low_prime,nr_up_prime

Real(Kind=jprb) :: ref_up,ref_low
Real(Kind=jprb) :: ref_up_prime,ref_low_prime
Real(Kind=jprb) :: rad_low,rad_up
Real(Kind=jprb) :: rad_low_prime,rad_up_prime

Real(Kind=jprb) :: t_val,den_val,h2o_val,o3_val, mix_val
Real(Kind=jprb) :: t_val_prime,den_val_prime,h2o_val_prime,o3_val_prime, mix_val_prime

Real(Kind=jprb) :: deltas,Twt(5)
Real(Kind=jprb) :: deltas_prime,Twt_prime(5)

Real(Kind=jprb) :: theta,dtheta,theta_cen,theta_tan,theta_min,theta_max
Real(Kind=jprb) :: theta_prime,dtheta_prime

 
Real(Kind=jprb) :: xup_prv
Real(Kind=jprb) :: xup_prv_prime

Real(Kind=jprb) :: avar,dn_dtheta,dz_dtheta,dn_dz
Real(Kind=jprb) :: avar_prime,dn_dtheta_prime,dz_dtheta_prime,dn_dz_prime

Real(Kind=jprb)    :: zhook_handle

!============================================

If (lhook) Call dr_hook('RTLIMB_CALC_PATHCG_2D_TL',0,zhook_handle)

Root_halfPI = SQRT(0.5_jprb*pi)

!
! set the outputs to missing
!


TCG(:,:,:,:)=badval
TCG_prime(:,:,:,:)=0.0_jprb

vlev(:,:,:,:) =badval
vlev_prime(:,:,:,:) =0.0_jprb

ds(:,:,:)   =badval
ds_prime(:,:,:)   =0.0_jprb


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
      theta_prime = 0.0_jprb      

      k = INT((theta + theta_tan)/dsep)+1
      k = MIN(MAX(1,k),nhoriz-1)
      
      hwt1 = (REAL(k, KIND(hwt1))*dsep - (theta+theta_tan))/dsep
      hwt1 = MIN(MAX(0.0_jprb,hwt1),1.0_jprb)

      IF (hwt1 > 0.0_jprb .AND. hwt1 < 1.0_jprb) THEN 
	    
        hwt1_prime = - theta_prime/dsep	    
	    
      ELSE
	    
        hwt1_prime = 0.0_jprb
	    
      ENDIF	
          
      hwt2 = 1.0_jprb - hwt1
      hwt2_prime = - hwt1_prime

      avar = hwt1*nr(ia(n),k) + hwt2*nr(ia(n),k+1)   ! this now varies
      
      avar_prime = hwt1_prime*nr(ia(n),k) + hwt1*nr_prime(ia(n),k) + &
                   hwt2_prime*nr(ia(n),k+1) + hwt2*nr_prime(ia(n),k+1)
      
      
      thi_low = 0.5_jprb*pi 
      thi_low_prime = 0.0_jprb 

      DO i = ia(n), nlev-1

         k = INT((theta + theta_tan)/dsep)+1
	 k = MIN(MAX(1,k),nhoriz)

        ! radius and sinthi value used for path-length calculation
	                           
         rad    = 0.5_jprb*(radius(i,k)+radius(i+1,k))
         rad_prime = 0.5_jprb*(radius_prime(i,k)+radius_prime(i+1,k))
	 	 
	 sinthi = 0.5_jprb*avar*(1.0_jprb/nr(i,k) + 1.0_jprb/nr(i+1,k))	 
	 sinthi_prime = sinthi/avar*avar_prime - &
	 0.5_jprb*avar*(nr_prime(i,k)/nr(i,k)**2 + nr_prime(i+1,k)/nr(i+1,k)**2)
	 	 
	 rad_over_sinthi = rad/sinthi	 
	 rad_over_sinthi_prime = rad_prime/sinthi - &
	 rad_over_sinthi/sinthi*sinthi_prime
	 
	 Twt(:) = 0.0_jprb
	 Twt_prime(:) = 0.0_jprb 
	 
         TCG(n,i,:,iside)=0.0_jprb
         TCG_prime(n,i,:,iside)=0.0_jprb
	 
	 ds(n,i,iside) = 0.0_jprb
	 ds_prime(n,i,iside) = 0.0_jprb
	 
         DO m = 1,msplit  
	    
  	    k=INT((theta + theta_tan)/dsep)+1	    
	    k = MIN(MAX(1,k),nhoriz-1)
	       
! horizontal weighting factor	       
	       
            hwt1 = (REAL(k, KIND(hwt1))*dsep - (theta+theta_tan))/dsep
	    hwt1 = MAX(0.0_jprb,MIN(hwt1,1.0_jprb))
	    
	    IF (hwt1 > 0.0_jprb .AND. hwt1 < 1.0_jprb) THEN 
	    
	        hwt1_prime = - theta_prime/dsep	    
	    
	    ELSE
	    
	        hwt1_prime = 0.0_jprb
	    
	    ENDIF	
	        
	    hwt2 = 1.0_jprb - hwt1
            hwt2_prime = - hwt1_prime	    
	              
	    nr_low = hwt1*nr(i,k) + hwt2*nr(i,k+1)
	    nr_low_prime = hwt1_prime*nr(i,k) + hwt2_prime*nr(i,k+1) + &
	                   hwt1*nr_prime(i,k) + hwt2*nr_prime(i,k+1)
	    
	    nr_up  = hwt1*nr(i+1,k) + hwt2*nr(i+1,k+1)
	    nr_up_prime  = hwt1_prime*nr(i+1,k) + hwt2_prime*nr(i+1,k+1) + &
	    	           hwt1*nr_prime(i+1,k) + hwt2*nr_prime(i+1,k+1)

	    ref_low = hwt1*refrac(i,k) + hwt2*refrac(i,k+1)
	    ref_low_prime = hwt1_prime*refrac(i,k) + hwt2_prime*refrac(i,k+1) + &
	                    hwt1*refrac_prime(i,k) + hwt2*refrac_prime(i,k+1)
	    
	    ref_up  = hwt1*refrac(i+1,k) + hwt2*refrac(i+1,k+1)
            ref_up_prime = hwt1_prime*refrac(i+1,k) + hwt2_prime*refrac(i+1,k+1) + &
	                   hwt1*refrac_prime(i+1,k) + hwt2*refrac_prime(i+1,k+1) 

            temp_low = hwt1*temp(i,k) + hwt2*temp(i,k+1)
	    temp_low_prime = hwt1_prime*temp(i,k) + hwt2_prime*temp(i,k+1) + &
	                     hwt1*temp_prime(i,k) + hwt2*temp_prime(i,k+1)
	    
	    temp_up  = hwt1*temp(i+1,k) + hwt2*temp(i+1,k+1)
	    temp_up_prime  = hwt1_prime*temp(i+1,k) + hwt2_prime*temp(i+1,k+1) + &
	    	             hwt1*temp_prime(i+1,k) + hwt2*temp_prime(i+1,k+1)
	         	       	       
	    h2o_low = hwt1*h2o(i,k) + hwt2*h2o(i,k+1)
	    h2o_low_prime = hwt1_prime*h2o(i,k) + hwt2_prime*h2o(i,k+1) + &
	                    hwt1*h2o_prime(i,k) + hwt2*h2o_prime(i,k+1)
	    	    
	    h2o_up  = hwt1*h2o(i+1,k) + hwt2*h2o(i+1,k+1)
            h2o_up_prime = hwt1_prime*h2o(i+1,k) + hwt2_prime*h2o(i+1,k+1) + & 	    
	                   hwt1*h2o_prime(i+1,k) + hwt2*h2o_prime(i+1,k+1)
	       
            o3_low = hwt1*o3(i,k) + hwt2*o3(i,k+1)
	    o3_low_prime = hwt1_prime*o3(i,k) + hwt2_prime*o3(i,k+1) + &
	                   hwt1*o3_prime(i,k) + hwt2*o3_prime(i,k+1)
			   
			     
	    o3_up  = hwt1*o3(i+1,k) + hwt2*o3(i+1,k+1)	                     
	    o3_up_prime  = hwt1_prime*o3(i+1,k) + hwt2_prime*o3(i+1,k+1) + &
	                   hwt1*o3_prime(i+1,k) + hwt2*o3_prime(i+1,k+1)	                     
	                     			     
	    lndn_low = hwt1*lndn(i,k) + hwt2*lndn(i,k+1)
	    lndn_low_prime = hwt1_prime*lndn(i,k) + hwt2_prime*lndn(i,k+1) + &
	                     hwt1*lndn_prime(i,k) + hwt2*lndn_prime(i,k+1)

	    lndn_up = hwt1*lndn(i+1,k) + hwt2*lndn(i+1,k+1)
	    lndn_up_prime = hwt1_prime*lndn(i+1,k) + hwt2_prime*lndn(i+1,k+1) + &
	                    hwt1*lndn_prime(i+1,k) + hwt2*lndn_prime(i+1,k+1)
	       		      
			                  
	    IF (m == 1) THEN
	    
              vlev(n,i,1,iside) = hwt1*temp(i,k)   + hwt2*temp(i,k+1)
	      vlev_prime(n,i,1,iside) = hwt1_prime*temp(i,k)+ hwt2_prime*temp(i,k+1) + &
	                                hwt1*temp_prime(i,k)+ hwt2*temp_prime(i,k+1)
	      	      
              vlev(n,i,2,iside) = hwt1*h2o(i,k)    + hwt2*h2o(i,k+1)
	      vlev_prime(n,i,2,iside) = hwt1_prime*h2o(i,k) + hwt2_prime*h2o(i,k+1) + &
	                                hwt1*h2o_prime(i,k) + hwt2*h2o_prime(i,k+1)
										 
              vlev(n,i,3,iside) = hwt1*o3(i,k)     + hwt2*o3(i,k+1)
	      vlev_prime(n,i,3,iside) = hwt1_prime*o3(i,k) + hwt2_prime*o3(i,k+1) + &
	                                hwt1*o3_prime(i,k) + hwt2*o3_prime(i,k+1) 
	      
              vlev(n,i,4,iside) = hwt1*radius(i,k) + hwt2*radius(i,k+1)
              vlev_prime(n,i,4,iside) = hwt1_prime*radius(i,k) + hwt2_prime*radius(i,k+1) + &
	                             hwt1*radius_prime(i,k) + hwt2*radius_prime(i,k+1)	      	      



             ENDIF

! new bit for calculating the change in "a"

            dn_dtheta = 0.0_jprb
	    dn_dtheta_prime = 0.0_jprb
	    	    	    
            IF (theta > theta_min .AND. theta < theta_max) THEN
	    
! on constant pressure levels	    
	    
	    	    
              dn_dtheta = 0.5_jprb*(refrac(i,k+1)  + refrac(i+1,k+1) - &
                               refrac(i,k)    - refrac(i+1,k))/dsep	    

               
	      dn_dtheta_prime = &
	      0.5_jprb*(refrac_prime(i,k+1)  + refrac_prime(i+1,k+1) - &
                        refrac_prime(i,k)    - refrac_prime(i+1,k))/dsep	    
 
	       
              dz_dtheta = 0.5_jprb*(radius(i,k+1) + radius(i+1,k+1) - &
                               radius(i,k)   - radius(i+1,k))/dsep 

              dz_dtheta_prime = &
	       0.5_jprb*(radius_prime(i,k+1) + radius_prime(i+1,k+1) - &
                         radius_prime(i,k)   - radius_prime(i+1,k))/dsep 

		  
              dn_dz = 0.5_jprb*(refrac(i+1,k+1)-refrac(i,k+1))/&
         	          (radius(i+1,k+1)-radius(i,k+1))
			  
	      dn_dz_prime = 0.5_jprb*(refrac_prime(i+1,k+1)-refrac_prime(i,k+1))/&     ! check
         	          (radius(i+1,k+1)-radius(i,k+1)) - &
			  0.5_jprb*(refrac(i+1,k+1)-refrac(i,k+1))/ &
			  (radius(i+1,k+1)-radius(i,k+1))**2* &
			  (radius_prime(i+1,k+1)-radius_prime(i,k+1))		  
			      
	      dn_dz = dn_dz+0.5_jprb*(refrac(i+1,k)-refrac(i,k))/   &
	      	        (radius(i+1,k)-radius(i,k))
			
              dn_dz_prime = dn_dz_prime + &                                            ! check
	              	0.5_jprb*(refrac_prime(i+1,k)-refrac_prime(i,k))/   &
	      	        (radius(i+1,k)-radius(i,k)) - &
			0.5_jprb*(refrac(i+1,k)-refrac(i,k))/   &
	      	        (radius(i+1,k)-radius(i,k))**2* &
			(radius_prime(i+1,k)-radius_prime(i,k))
								
			   		      
! on height levels
		  
	      dn_dtheta = dn_dtheta + dn_dz*dz_dtheta
	      
	      dn_dtheta_prime = dn_dtheta_prime + &
	                        dn_dz_prime*dz_dtheta + dn_dz*dz_dtheta_prime
	      

            ENDIF


            kval = MAX(1.0E-6_jprb,LOG(ref_low/ref_up)/(nr_up-nr_low))
	    	    
	    IF (kval > 1.0E-6_jprb) &
	    kval_prime = (kval*(nr_low_prime-nr_up_prime) + &
            ref_low_prime/ref_low-ref_up_prime/ref_up)/(nr_up-nr_low)
	    
	    dx = (nr_up-nr_low)/REAL(msplit, KIND(dx))  
            dx_prime = (nr_up_prime - nr_low_prime)/REAL(msplit, KIND(dx))
  
            xlow   = nr_low + REAL(m-1, KIND(xlow))*dx	    
	    xlow_prime = nr_low_prime + REAL(m-1, KIND(xlow))*dx_prime

            xup    = nr_low + REAL(m, KIND(xup))*dx  ! better than "xup = xlow + dx" which suffers from round-off error 
            xup_prime = nr_low_prime + REAL(m, KIND(xup))*dx_prime  ! better than "xup = xlow + dx" which suffers from round-off error 
	    	    
	    xmid   = nr_low + (REAL(m, KIND(xmid))-0.5_jprb)*dx
	    xmid_prime   = nr_low_prime + (REAL(m, KIND(xmid))-0.5_jprb)*dx_prime
	    
	 
	    thi_up  = ASIN(MIN(1.0_jprb,avar/xup))
	    thi_up_prime = 0.0_jprb
	    
	    IF ((avar/xup) < 1.0_jprb) &
	    thi_up_prime = &
            avar_prime/SQRT(xup**2 - avar**2) -  &        
            avar/(xup*SQRT(xup**2 - avar**2))*xup_prime
	   	    
	    dthi    = thi_up - thi_low
	    dthi_prime = thi_up_prime - thi_low_prime	    
	      
            IF (thi_low > thi_up) THEN
	    
	       thi_low = thi_up
	       thi_low_prime = thi_up_prime
	       
	    ENDIF 

	    tlow = 0.0_jprb
	    tlow_prime = 0.0_jprb
	     
	    IF ((xlow - avar) > 0.0_jprb) THEN
	    
	        tlow = SQRT(kval*(xlow-avar)) 
	        tlow_prime = 0.5_jprb*(kval_prime*(xlow-avar) + &
	        kval*(xlow_prime-avar_prime))/tlow    
	     
	    ENDIF 
	 	 
	    tup = 0.0_jprb
	    tup_prime = 0.0_jprb
	    
            IF ((xup - avar) > 0.0_jprb) THEN
	    
	       tup = SQRT(kval*(xup-avar))
               tup_prime = 0.5_jprb*(kval_prime*(xup -avar) + &
	       kval*(xup_prime-avar_prime))/tup   ! new bit
     
            ENDIF

!
! the bending over the element of path 
!
	    diff_erf = rtlimb_erf(tup) - rtlimb_erf(tlow)
	    diff_erf = MAX(1.0E-18_jprb,diff_erf) 
	   
	    IF (diff_erf > 1.0E-18_JPRB) THEN
	    	    
	       CALL rtlimb_erf_tl(tup,tup_prime,erf_up_prime) 
	       CALL rtlimb_erf_tl(tlow,tlow_prime,erf_low_prime)	     
	       diff_erf_prime = erf_up_prime - erf_low_prime
	   
	    ELSE
	    
	       diff_erf_prime = 0.0_JPRB
	       
	    ENDIF   
	   
	    	                  
            dalpha = Root_halfPI* &
	             SQRT(kval*avar)*ref_low*EXP(kval*(nr_low-avar))*diff_erf

            
	    dalpha_prime = dalpha*(ref_low_prime/ref_low  + &
			diff_erf_prime/diff_erf + &
			(0.5_jprb/avar - kval)*avar_prime + &
			(nr_low -avar + 0.5_jprb/kval)*kval_prime + &
			kval*nr_low_prime)


!
! change in angular position in plane
!        
	    dtheta = dalpha - dthi
	    	    		    
	    dtheta = MAX(1.0E-18_jprb,dtheta)
	    
	    IF (dtheta > 1.0E-18_jprb) THEN
	    
	       dtheta_prime = dalpha_prime - dthi_prime

	    ELSE
            
	       dtheta_prime = 0.0_jprb
	       
	    ENDIF    	    
	    
	    deltas = dtheta*rad_over_sinthi 

	    deltas_prime = dtheta_prime*rad_over_sinthi + &
	                   dtheta*rad_over_sinthi_prime
		
		
            IF (iside == 1) THEN
	    
	        theta = MIN((theta + dtheta),theta_max)    ! satellite side
		
		IF (theta < theta_max ) THEN
		
		   theta_prime = theta_prime + dtheta_prime
		
		ELSE
		
		   theta_prime = 0.0_jprb
		   
		ENDIF    
		
		avar = avar + dn_dtheta*deltas
		
		avar_prime = avar_prime + dn_dtheta_prime*deltas + &
		                          dn_dtheta*deltas_prime
		
	    ELSE
	    
	        theta = MAX((theta - dtheta),theta_min)	  
		
		IF (theta > theta_min) THEN
		
		   theta_prime = theta_prime - dtheta_prime
		   
		ELSE
		
		   theta_prime = 0.0_jprb
		   
		ENDIF      
		
		avar = avar -dn_dtheta*deltas

                avar_prime = avar_prime - dn_dtheta_prime*deltas - &
		                          dn_dtheta*deltas_prime

            ENDIF 	   

!
! total path 
!

            ds(n,i,iside) = ds(n,i,iside)+deltas
            ds_prime(n,i,iside) = ds_prime(n,i,iside)+deltas_prime
	    
!
! for linear vertical interpolation of density, Temp,O3,H20
!      

            wt1 = (nr_up - xmid)/(nr_up-nr_low)	    
	    wt1_prime = (nr_up_prime - xmid_prime-wt1*(nr_up_prime - nr_low_prime))/ &
	                (nr_up - nr_low) 
	    
	    wt2 = 1.0_jprb-wt1	    
	    wt2_prime = - wt1_prime 	    

!
! density,temp o3,h20 value at 'xmid'
!

	    den_val =  EXP(wt1*lndn_low + wt2*lndn_up)
	    den_val_prime = den_val* &
	    (wt1_prime*lndn_low + wt2_prime*lndn_up + & 
	    wt1*lndn_low_prime + wt2*lndn_up_prime)
	    
            T_val   =      wt1*temp_low + wt2*temp_up	    
	    T_val_prime = wt1_prime*temp_low + wt2_prime*temp_up + &
	                 wt1*temp_low_prime + wt2*temp_up_prime
	    
            o3_val  =  EXP(wt1*LOG(o3_low)   + wt2*LOG(o3_up))
	    o3_val_prime = o3_val* &
	    (wt1_prime*LOG(o3_low)   + wt2_prime*LOG(o3_up) + &
	    wt1*o3_low_prime/o3_low   + wt2*o3_up_prime/o3_up) 
	    
	    
            h2o_val =  EXP(wt1*LOG(h2o_low)  + wt2*LOG(h2o_up))
            h2o_val_prime = h2o_val* &
	    (wt1_prime*LOG(h2o_low)  + wt2_prime*LOG(h2o_up) + & 
	    wt1*h2o_low_prime/h2o_low  + wt2*h2o_up_prime/h2o_up)
	    
            mix_val =  EXP(wt1*LOG(h2o_low+o3_low) + wt2*LOG(h2o_up+o3_up))
            mix_val_prime = mix_val * &
	    (wt1_prime*LOG(h2o_low+o3_low) + wt2_prime*LOG(h2o_up+o3_up) + &
	    wt1*(h2o_low_prime+o3_low_prime)/(h2o_low+o3_low) + &
	    wt2*(h2o_up_prime+o3_up_prime)/(h2o_up+o3_up))


!
! Curtis-Godson temps.
! 

	    TCG(n,i,1,iside) = TCG(n,i,1,iside) + den_val*T_val*deltas
	    TCG_prime(n,i,1,iside) = TCG_prime(n,i,1,iside) + &
	    den_val_prime*T_val*deltas + &
	    den_val*T_val_prime*deltas + &
	    den_val*T_val*deltas_prime 

	    	    
	    TCG(n,i,2,iside) = TCG(n,i,2,iside) + den_val*T_val*deltas*h2o_val
	    TCG_prime(n,i,2,iside) = TCG_prime(n,i,2,iside) + &
	    den_val_prime*T_val*deltas*h2o_val + &
	    den_val*T_val_prime*deltas*h2o_val + &
	    den_val*T_val*deltas_prime*h2o_val + &
	    den_val*T_val*deltas*h2o_val_prime


	    TCG(n,i,3,iside) = TCG(n,i,3,iside) + den_val*T_val*deltas*o3_val
	    TCG_prime(n,i,3,iside) = TCG_prime(n,i,3,iside) + &
	    den_val_prime*T_val*deltas*o3_val + &
	    den_val*T_val_prime*deltas*o3_val + &
	    den_val*T_val*deltas_prime*o3_val + &
	    den_val*T_val*deltas*o3_val_prime



	    TCG(n,i,4,iside) = TCG(n,i,4,iside) + den_val*T_val*deltas*mix_val
	    TCG_prime(n,i,4,iside) = TCG_prime(n,i,4,iside) + &
	    den_val_prime*T_val*deltas*mix_val + &
	    den_val*T_val_prime*deltas*mix_val + &
	    den_val*T_val*deltas_prime*mix_val + &
	    den_val*T_val*deltas*mix_val_prime


! H2O
	    TCG(n,i,5,iside) = TCG(n,i,5,iside) + den_val*deltas*h2o_val
	    TCG_prime(n,i,5,iside) = TCG_prime(n,i,5,iside) + &
	    den_val_prime*deltas*h2o_val + &
	    den_val*deltas_prime*h2o_val + &
	    den_val*deltas*h2o_val_prime 
	    

!
! for normalising the CG weighted temperatures
!
            Twt(1) = Twt(1) + den_val*deltas
            Twt_prime(1) = Twt_prime(1) + &
	    den_val_prime*deltas + &
	    den_val*deltas_prime
	    	    
	    Twt(2) = Twt(2) + den_val*deltas*h2o_val
	    Twt_prime(2) = Twt_prime(2) +  &
	    den_val_prime*deltas*h2o_val + &
	    den_val*deltas_prime*h2o_val + &
	    den_val*deltas*h2o_val_prime
	    	    
	    Twt(3) = Twt(3) + den_val*deltas*o3_val
	    Twt_prime(3) = Twt_prime(3) + &
	    den_val_prime*deltas*o3_val + &
	    den_val*deltas_prime*o3_val + &
	    den_val*deltas*o3_val_prime

	    Twt(4) = Twt(4) + den_val*deltas*mix_val
	    Twt_prime(4) = Twt_prime(4) + &
	    den_val_prime*deltas*mix_val + &
            den_val*deltas_prime*mix_val + &
	    den_val*deltas*mix_val_prime

            Twt(5) = Twt(5) + den_val*deltas
            Twt_prime(5) = Twt_prime(5) + &
	    den_val_prime*deltas + &
	    den_val*deltas_prime	    
	  
         ENDDO ! m  

! now normalise the Curtis-Godson temps.

         DO m=1,5

	    TCG(n,i,m,iside) = TCG(n,i,m,iside)/Twt(m)
	    TCG_prime(n,i,m,iside) = (TCG_prime(n,i,m,iside) - &
	    TCG(n,i,m,iside)*Twt_prime(m))/Twt(m)
	    
	    
	 ENDDO 
	 
      ENDDO  ! i the layers

!
! calculate the temps on the upper bounday
!
      
      k = INT((theta + theta_tan)/dsep)+1	    
      k = MIN(MAX(1,k),nhoriz-1)
	       
! horizontal weighting factor	       
	       
      hwt1 = (REAL(k, KIND(hwt1))*dsep - (theta+theta_tan))/dsep
      hwt1 = MIN(MAX(0.0_jprb,hwt1),1.0_jprb)
	    
      IF (hwt1 > 0.0_jprb .AND. hwt1 < 1.0_jprb) THEN 
	    
	  hwt1_prime = - theta_prime/dsep	    
	    
      ELSE
	    
	  hwt1_prime = 0.0_jprb
	    
      ENDIF	
          
      hwt2 = 1.0_jprb - hwt1
      hwt2_prime = - hwt1_prime 
                  
      vlev(n,nlev,1,iside) = hwt1*temp(nlev,k)   + hwt2*temp(nlev,k+1)
      vlev_prime(n,nlev,1,iside) = &
      hwt1_prime*temp(nlev,k)   + hwt2_prime*temp(nlev,k+1) + &
      hwt1*temp_prime(nlev,k)   + hwt2*temp_prime(nlev,k+1)
       
      vlev(n,nlev,2,iside) = hwt1*h2o(nlev,k)    + hwt2*h2o(nlev,k+1)
      vlev_prime(n,nlev,2,iside) = &
      hwt1_prime*h2o(nlev,k)    + hwt2_prime*h2o(nlev,k+1) +  &
      hwt1*h2o_prime(nlev,k)    + hwt2*h2o_prime(nlev,k+1)
            
      vlev(n,nlev,3,iside) = hwt1*o3(nlev,k)     + hwt2*o3(nlev,k+1)
      vlev_prime(n,nlev,3,iside) = &
      hwt1_prime*o3(nlev,k)     + hwt2_prime*o3(nlev,k+1) + &
      hwt1*o3_prime(nlev,k)     + hwt2*o3_prime(nlev,k+1)
            
      vlev(n,nlev,4,iside) = hwt1*radius(nlev,k) + hwt2*radius(nlev,k+1)
      vlev_prime(n,nlev,4,iside) = &
      hwt1_prime*radius(nlev,k) + hwt2_prime*radius(nlev,k+1) + &
      hwt1*radius_prime(nlev,k) + hwt2*radius_prime(nlev,k+1)
    


   ENDDO ! iside
   
ENDDO ! all the observations

If (lhook) Call dr_hook('RTLIMB_CALC_PATHCG_2D_TL',1,zhook_handle)

RETURN

          
END SUBROUTINE rtlimb_calc_pathCG_2d_tl
