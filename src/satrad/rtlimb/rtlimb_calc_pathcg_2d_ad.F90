!**************************************************************
! calculate the bending angle "alpha" for impact parameters a

SUBROUTINE rtlimb_calc_pathCG_2d_ad(nobs,   & ! no.of observations
                       nlev,      & ! no. of vertical levels
		       nhoriz,    & ! no. of horizontal layers  ODD
		       msplit,    & ! for splitting the layers - variable with layer
		       dsep,      & ! the angular spacing 
                       kcen,      & ! index of the reference profile
                       th_tan,    & ! thetas for tangent pts (relative to kcen)
                       ia,        & ! index for impact parameter values
   		       refrac,    & ! refractivity
		       refrac_hat, &
		       radius,    & ! radius values
		       radius_hat, &
		       nr,        & ! nr product
		       nr_hat, &
		       temp,      & ! temperature on pressure levs
		       temp_hat, &
		       h2o,       & ! water vapour
		       h2o_hat, &
		       o3,        & ! ozone
		       o3_hat, &
		       lndn,      & ! log of density
		       lndn_hat, &
		       ds_hat, &
		       vlev_hat, &
		       TCG_norm_hat)         ! Curtis-Godson temps. 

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
#include "rtlimb_erf_ad.h"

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
Real(Kind=jprb),    INTENT(INOUT)  :: refrac_hat(nlev,nhoriz)   ! refractivity values on levels
Real(Kind=jprb),    INTENT(IN)  :: radius(nlev,nhoriz)   ! radius values
Real(Kind=jprb),    INTENT(INOUT)  :: radius_hat(nlev,nhoriz)   ! radius values
Real(Kind=jprb),    INTENT(IN)  :: nr(nlev,nhoriz)       ! index * radius product
Real(Kind=jprb),    INTENT(INOUT)  :: nr_hat(nlev,nhoriz)       ! index * radius product
Real(Kind=jprb),    INTENT(IN)  :: temp(nlev,nhoriz)
Real(Kind=jprb),    INTENT(INOUT)  :: temp_hat(nlev,nhoriz)
Real(Kind=jprb),    INTENT(IN)  :: h2o(nlev,nhoriz)
Real(Kind=jprb),    INTENT(INOUT)  :: h2o_hat(nlev,nhoriz)
Real(Kind=jprb),    INTENT(IN)  :: o3(nlev,nhoriz)
Real(Kind=jprb),    INTENT(INOUT)  :: o3_hat(nlev,nhoriz)
Real(Kind=jprb),    INTENT(IN)  :: lndn(nlev,nhoriz)
Real(Kind=jprb),    INTENT(INOUT)  :: lndn_hat(nlev,nhoriz)
Real(Kind=jprb),    INTENT(INOUT) :: ds_hat(nobs,nlev-1,2)   ! path length
Real(Kind=jprb),    INTENT(INOUT) :: vlev_hat(nobs,nlev,4,2) ! Values on pressure levels
Real(Kind=jprb),    INTENT(INOUT) :: TCG_norm_hat(nobs,nlev-1,5,2) ! Curtis-Godson temps 

		       
!
! local variables
!

Integer(Kind=jpim) :: i,n,m,iside,k
Real(Kind=jprb) :: kval(nlev-1,msplit)
Real(Kind=jprb) :: kval_hat
Real(Kind=jprb) :: root_halfpi
Real(Kind=jprb) :: tup(nlev-1,msplit),tlow(nlev-1,msplit)
Real(Kind=jprb) :: tup_hat,tlow_hat
Real(Kind=jprb) :: diff_erf(nlev-1,msplit)
Real(Kind=jprb) :: erf_up_hat,erf_low_hat,diff_erf_hat
Real(Kind=jprb) :: dalpha(nlev-1,msplit)
Real(Kind=jprb) :: dalpha_hat
Real(Kind=jprb) :: dthi,thi_up(nlev-1,msplit),thi_low(nlev-1,msplit)
Real(Kind=jprb) :: dthi_hat,thi_up_hat,thi_low_hat
Real(Kind=jprb) :: rad(nlev-1)
Real(Kind=jprb) :: rad_hat
Real(Kind=jprb) :: sinthi(nlev-1),rad_over_sinthi(nlev-1)
Real(Kind=jprb) :: sinthi_hat,rad_over_sinthi_hat

Real(Kind=jprb) :: xx
Real(Kind=jprb) :: xup(nlev-1,msplit),xlow(nlev-1,msplit),xmid(nlev-1,msplit),dx
Real(Kind=jprb) :: xup_hat,xlow_hat,xmid_hat,dx_hat
Real(Kind=jprb) :: hwt1,hwt2
Real(Kind=jprb) :: hwt1_hat,hwt2_hat
Real(Kind=jprb) :: wt1,wt2
Real(Kind=jprb) :: wt1_hat,wt2_hat
Real(Kind=jprb) :: temp_low(nlev-1,msplit),temp_up(nlev-1,msplit)
Real(Kind=jprb) :: temp_low_hat,temp_up_hat
Real(Kind=jprb) :: h2o_low(nlev-1,msplit),h2o_up(nlev-1,msplit)
Real(Kind=jprb) :: h2o_low_hat,h2o_up_hat
Real(Kind=jprb) :: o3_low(nlev-1,msplit),o3_up(nlev-1,msplit)
Real(Kind=jprb) :: o3_low_hat,o3_up_hat
Real(Kind=jprb) :: lndn_low(nlev-1,msplit),lndn_up(nlev-1,msplit)
Real(Kind=jprb) :: lndn_low_hat,lndn_up_hat
Real(Kind=jprb) :: nr_low(nlev-1,msplit),nr_up(nlev-1,msplit)
Real(Kind=jprb) :: nr_low_hat,nr_up_hat

Real(Kind=jprb) :: ref_up(nlev-1,msplit),ref_low(nlev-1,msplit)
Real(Kind=jprb) :: ref_up_hat,ref_low_hat
Real(Kind=jprb) :: rad_low(nlev-1,msplit),rad_up(nlev-1,msplit)
Real(Kind=jprb) :: rad_low_hat,rad_up_hat

Real(Kind=jprb) :: t_val(nlev-1,msplit),den_val(nlev-1,msplit),h2o_val(nlev-1,msplit)
Real(Kind=jprb) :: o3_val(nlev-1,msplit),mix_val(nlev-1,msplit)
Real(Kind=jprb) :: t_val_hat,den_val_hat,h2o_val_hat,o3_val_hat, mix_val_hat

Real(Kind=jprb) :: deltas(nlev-1,msplit),Twt(nlev-1,5)
Real(Kind=jprb) :: deltas_hat,Twt_hat(nlev-1,5)

Real(Kind=jprb) :: theta(nlev,msplit),dtheta(nlev-1,msplit)
Real(Kind=jprb) :: theta_cen,theta_tan,theta_min,theta_max
Real(Kind=jprb) :: theta_hat,dtheta_hat

 
Real(Kind=jprb) :: xup_prv
Real(Kind=jprb) :: xup_prv_hat

Real(Kind=jprb) :: avar(nlev,msplit),dn_dtheta(nlev-1,msplit),dz_dtheta(nlev-1,msplit),dn_dz(nlev-1,msplit)
Real(Kind=jprb) :: avar_hat,dn_dtheta_hat,dz_dtheta_hat,dn_dz_hat

! Might not need to recalculate

Real(Kind=jprb) :: TCG(nlev-1,5),TCG_norm(nlev-1,5) ! Curtis-Godson temps 
Real(Kind=jprb) :: TCG_hat(nlev-1,5) 
Real(Kind=jprb) :: vlev(nobs,nlev,4,2) ! Values on pressure levels
Real(Kind=jprb) :: ds(nobs,nlev-1,2)   ! path length

Real(Kind=jprb) :: zhook_handle

!============================================

If (lhook) Call dr_hook('RTLIMB_CALC_PATHCG_2D_AD',0,zhook_handle)

!
! initialise the local adjoint variables
!

avar_hat = 0.0_jprb
kval_hat = 0.0_jprb
tup_hat = 0.0_jprb
tlow_hat = 0.0_jprb
erf_up_hat = 0.0_jprb
erf_low_hat = 0.0_jprb
diff_erf_hat = 0.0_jprb
dalpha_hat = 0.0_jprb
dthi_hat = 0.0_jprb
thi_up_hat = 0.0_jprb
thi_low_hat = 0.0_jprb
rad_hat = 0.0_jprb
sinthi_hat = 0.0_jprb
rad_over_sinthi_hat = 0.0_jprb
xup_hat = 0.0_jprb
xlow_hat = 0.0_jprb
xmid_hat = 0.0_jprb
dx_hat = 0.0_jprb
hwt1_hat = 0.0_jprb
hwt2_hat = 0.0_jprb
wt1_hat = 0.0_jprb
wt2_hat = 0.0_jprb
temp_low_hat = 0.0_jprb
temp_up_hat = 0.0_jprb
h2o_low_hat = 0.0_jprb
h2o_up_hat = 0.0_jprb
o3_low_hat = 0.0_jprb
o3_up_hat = 0.0_jprb
lndn_low_hat = 0.0_jprb
lndn_up_hat = 0.0_jprb
nr_low_hat = 0.0_jprb
nr_up_hat = 0.0_jprb
ref_up_hat = 0.0_jprb
ref_low_hat = 0.0_jprb
rad_low_hat = 0.0_jprb
rad_up_hat = 0.0_jprb
t_val_hat  = 0.0_jprb
den_val_hat = 0.0_jprb
h2o_val_hat = 0.0_jprb
o3_val_hat = 0.0_jprb
mix_val_hat = 0.0_jprb
deltas_hat = 0.0_jprb
Twt_hat(:,:)= 0.0_jprb
theta_hat = 0.0_jprb
dtheta_hat = 0.0_jprb
xup_prv_hat = 0.0_jprb
dn_dtheta_hat = 0.0_jprb
dz_dtheta_hat = 0.0_jprb
dn_dz_hat = 0.0_jprb
TCG_hat(:,:)=0.0_jprb



Root_halfPI = SQRT(0.5_jprb*pi)

!
! set the outputs to missing
!

TCG(:,:)=badval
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
      theta(ia(n),1) = 0.0_jprb

      k = INT((theta(ia(n),1) + theta_tan)/dsep)+1
      k = MIN(MAX(1,k),nhoriz-1)
      
      hwt1 = (REAL(k, KIND(hwt1))*dsep - (theta(ia(n),1)+theta_tan))/dsep
      hwt1 = MIN(MAX(0.0_jprb,hwt1),1.0_jprb)
  
      hwt2 = 1.0_jprb - hwt1

      avar(ia(n),1) = hwt1*nr(ia(n),k) + hwt2*nr(ia(n),k+1)   ! this now varies
      
      thi_low(ia(n),1) = 0.5_jprb*pi 

      DO i = ia(n), nlev-1

         k = INT((theta(i,1) + theta_tan)/dsep)+1
	 k = MIN(MAX(1,k),nhoriz)

! radius and sinthi value used for path-length calculation
	                           
         rad(i)    = 0.5_jprb*(radius(i,k)+radius(i+1,k))
	 	 
	 sinthi(i) = 0.5_jprb*avar(i,1)*(1.0_jprb/nr(i,k) + 1.0_jprb/nr(i+1,k))	 
	 	 
	 rad_over_sinthi(i) = rad(i)/sinthi(i)	
	 
	 Twt(i,:) = 0.0_jprb
	 
         TCG(i,:)=0.0_jprb
	 
	 ds(n,i,iside) = 0.0_jprb
	 
         DO m = 1,msplit  
	    
  	    k = INT((theta(i,m) + theta_tan)/dsep)+1	    
	    k = MIN(MAX(1,k),nhoriz-1)
	       
! horizontal weighting factor	       
	       
            hwt1 = (REAL(k, KIND(hwt1))*dsep - (theta(i,m)+theta_tan))/dsep
	    hwt1 = MAX(0.0_jprb,MIN(hwt1,1.0_jprb))
	    
	    hwt2 = 1.0_jprb - hwt1
	    nr_low(i,m) = hwt1*nr(i,k) + hwt2*nr(i,k+1)
	    
	    nr_up(i,m)  = hwt1*nr(i+1,k) + hwt2*nr(i+1,k+1)

	    ref_low(i,m) = hwt1*refrac(i,k) + hwt2*refrac(i,k+1)
	    
	    ref_up(i,m)  = hwt1*refrac(i+1,k) + hwt2*refrac(i+1,k+1)

            temp_low(i,m) = hwt1*temp(i,k) + hwt2*temp(i,k+1)
	    
	    temp_up(i,m)  = hwt1*temp(i+1,k) + hwt2*temp(i+1,k+1)
	         	       	       
	    h2o_low(i,m) = hwt1*h2o(i,k) + hwt2*h2o(i,k+1)
	    	    
	    h2o_up(i,m)  = hwt1*h2o(i+1,k) + hwt2*h2o(i+1,k+1)
	       
            o3_low(i,m) = hwt1*o3(i,k) + hwt2*o3(i,k+1)
			     
	    o3_up(i,m)  = hwt1*o3(i+1,k) + hwt2*o3(i+1,k+1)	                     
	                     			     
	    lndn_low(i,m) = hwt1*lndn(i,k) + hwt2*lndn(i,k+1)

	    lndn_up(i,m) = hwt1*lndn(i+1,k) + hwt2*lndn(i+1,k+1)
			                  
	    IF (m == 1) THEN
	    
              vlev(n,i,1,iside) = hwt1*temp(i,k)   + hwt2*temp(i,k+1)
              vlev(n,i,2,iside) = hwt1*h2o(i,k)    + hwt2*h2o(i,k+1)
              vlev(n,i,3,iside) = hwt1*o3(i,k)     + hwt2*o3(i,k+1)
              vlev(n,i,4,iside) = hwt1*radius(i,k) + hwt2*radius(i,k+1)

            ENDIF

! new bit for calculating the change in "a"

            dn_dtheta(i,m) = 0.0_jprb
	    	    	    
            IF (theta(i,m) > theta_min .AND. theta(i,m) < theta_max) THEN
	    
! on constant pressure levels	    
	    
	    	    
              dn_dtheta(i,m) = 0.5_jprb*(refrac(i,k+1)  + refrac(i+1,k+1) - &
                               refrac(i,k)    - refrac(i+1,k))/dsep	    

              dz_dtheta(i,m) = 0.5_jprb*(radius(i,k+1) + radius(i+1,k+1) - &
                               radius(i,k)   - radius(i+1,k))/dsep 

              dn_dz(i,m) = 0.5_jprb*(refrac(i+1,k+1)-refrac(i,k+1))/&
         	          (radius(i+1,k+1)-radius(i,k+1))
			      
	      dn_dz(i,m) = dn_dz(i,m)+0.5_jprb*(refrac(i+1,k)-refrac(i,k))/   &
	      	        (radius(i+1,k)-radius(i,k))
			
			   		      
! on height levels
		  
	      dn_dtheta(i,m) = dn_dtheta(i,m) + dn_dz(i,m)*dz_dtheta(i,m)
	      

            ENDIF

            kval(i,m) = MAX(1.0E-6_jprb,LOG(ref_low(i,m)/ref_up(i,m))/(nr_up(i,m)-nr_low(i,m)))
	    	    
	    dx = (nr_up(i,m)-nr_low(i,m))/REAL(msplit, KIND(dx))  
  
            xlow(i,m)   = nr_low(i,m) + REAL(m-1, KIND(dx))*dx	    

            xup(i,m)    = nr_low(i,m) + REAL(m, KIND(dx))*dx  ! better than "xup = xlow + dx" which suffers from round-off error 
	    	    
	    xmid(i,m)   = nr_low(i,m) + (REAL(m, KIND(dx))-0.5_jprb)*dx
	 
	    thi_up(i,m)  = ASIN(MIN(1.0_jprb,avar(i,m)/xup(i,m)))
	   	    
	    dthi    = thi_up(i,m) - thi_low(i,m)
	      
            IF (thi_low(i,m) > thi_up(i,m)) THEN
	    
	       IF (m < msplit) THEN
	           
	          thi_low(i,m+1) = thi_up(i,m)
	       
	       ELSE IF (i < nlev -1) THEN
	       
	          thi_low(i+1,1) = thi_up(i,m) 
	       
	       ENDIF
	       
	    ELSE  ! use the current thi_low next time. 
	    	       
	       IF (m < msplit) THEN
	           
	          thi_low(i,m+1) = thi_low(i,m)
	       
	       ELSE IF (i < nlev -1) THEN
	       
	          thi_low(i+1,1) = thi_low(i,m) 
	       
	       ENDIF
	      	       
	          	       
	    ENDIF 

	    tlow(i,m) = 0.0_jprb
	     
	    IF ((xlow(i,m) - avar(i,m)) > 0.0_jprb) THEN
	    
	        tlow(i,m) = SQRT(kval(i,m)*(xlow(i,m)-avar(i,m))) 
	     
	    ENDIF 
	 	 
	    tup(i,m) = 0.0_jprb
	    
            IF ((xup(i,m) - avar(i,m)) > 0.0_jprb) THEN
	    
	       tup(i,m) = SQRT(kval(i,m)*(xup(i,m)-avar(i,m)))
     
            ENDIF

!
! the bending over the element of path 
!
	    diff_erf(i,m) = rtlimb_erf(tup(i,m)) - rtlimb_erf(tlow(i,m))
	    diff_erf(i,m) = MAX(1.0E-18_jprb,diff_erf(i,m)) 
	   
	   
	    	                  
            dalpha(i,m) = Root_halfPI* &
	             SQRT(kval(i,m)*avar(i,m))*ref_low(i,m)* &
		     EXP(kval(i,m)*(nr_low(i,m)-avar(i,m)))*diff_erf(i,m)

!
! change in angular position in plane
!        
	    dtheta(i,m) = dalpha(i,m) - dthi
	    	    		    
	    dtheta(i,m) = MAX(1.0E-18_jprb,dtheta(i,m))
	    	    
	    deltas(i,m) = dtheta(i,m)*rad_over_sinthi(i) 
	
            IF (iside == 1) THEN
	    	    
	        IF (m < msplit) THEN 
	    
	           theta(i,m+1) = MIN((theta(i,m) + dtheta(i,m)),theta_max)    ! satellite side
		
	           avar(i,m+1) = avar(i,m) + dn_dtheta(i,m)*deltas(i,m)

                ELSE
		
	           theta(i+1,1) = MIN((theta(i,m) + dtheta(i,m)),theta_max)    ! satellite side
		
	           avar(i+1,1) = avar(i,m) + dn_dtheta(i,m)*deltas(i,m)
		   		   		   
		ENDIF       
				
	    ELSE
	    	    
	        IF (m < msplit) THEN 
	    
	           theta(i,m+1) = MAX((theta(i,m) - dtheta(i,m)),theta_min)    ! satellite side
		
	           avar(i,m+1) = avar(i,m) - dn_dtheta(i,m)*deltas(i,m)

                ELSE
		
	           theta(i+1,1) = MAX((theta(i,m) - dtheta(i,m)),theta_min)    ! satellite side
		
	           avar(i+1,1) = avar(i,m) - dn_dtheta(i,m)*deltas(i,m)
		   		   		   
		ENDIF       
	    
            
	    ENDIF 	   

!
! total path 
!

            ds(n,i,iside) = ds(n,i,iside)+deltas(i,m)
	              
!
! for linear vertical interpolation of density, Temp,O3,H20
!      

            wt1 = (nr_up(i,m) - xmid(i,m))/(nr_up(i,m)-nr_low(i,m))	    
	    
	    wt2 = 1.0_jprb-wt1	 
	    	    
   
	    
!
! density,temp o3,h20 value at 'xmid'
!

	    den_val(i,m) =  EXP(wt1*lndn_low(i,m) + wt2*lndn_up(i,m))
	    
            T_val(i,m)   =      wt1*temp_low(i,m) + wt2*temp_up(i,m)
	    	     
            o3_val(i,m)  =  EXP(wt1*LOG(o3_low(i,m))   + wt2*LOG(o3_up(i,m)))
	    
            h2o_val(i,m) =  EXP(wt1*LOG(h2o_low(i,m))  + wt2*LOG(h2o_up(i,m)))
	    
            mix_val(i,m) =  EXP(wt1*LOG(h2o_low(i,m)+o3_low(i,m)) + wt2*LOG(h2o_up(i,m)+o3_up(i,m)))

!!            mix_val(i,m) = 1.0_jprb

!
! Curtis-Godson temps.
! 

	    TCG(i,1) = TCG(i,1) + den_val(i,m)*T_val(i,m)*deltas(i,m)
	    	    
	    TCG(i,2) = TCG(i,2) + &
	    den_val(i,m)*T_val(i,m)*deltas(i,m)*h2o_val(i,m)

!!            TCG(i,2) = 0.0_jprb


	    TCG(i,3) = TCG(i,3) + &
	    den_val(i,m)*T_val(i,m)*deltas(i,m)*o3_val(i,m)	    
	    
!!	    TCG(i,3) = 0.0_jprb

	    TCG(i,4) = TCG(i,4) + &
	    den_val(i,m)*T_val(i,m)*deltas(i,m)*mix_val(i,m)
	    
!!	    TCG(i,4) = 0.0_jprb

! H2O
	    TCG(i,5) = TCG(i,5) + den_val(i,m)*deltas(i,m)*h2o_val(i,m)

!
! for normalising the CG weighted temperatures
!
            Twt(i,1) = Twt(i,1) + den_val(i,m)*deltas(i,m)
	    	    
	    Twt(i,2) = Twt(i,2) + den_val(i,m)*deltas(i,m)*h2o_val(i,m)
	    	    
	    Twt(i,3) = Twt(i,3) + den_val(i,m)*deltas(i,m)*o3_val(i,m)

	    Twt(i,4) = Twt(i,4) + den_val(i,m)*deltas(i,m)*mix_val(i,m)

            Twt(i,5) = Twt(i,5) + den_val(i,m)*deltas(i,m)

	  
         ENDDO ! m  

! now normalise the Curtis-Godson temps.

         DO m=1,5

	    TCG_norm(i,m) = TCG(i,m)/Twt(i,m)
	    	    
	 ENDDO


      ENDDO  ! i the layers

!
! calculate the temps on the upper bounday
!
      
      k = INT((theta(nlev,1) + theta_tan)/dsep)+1	    
      k = MIN(MAX(1,k),nhoriz-1)
	       
! horizontal weighting factor	       
	       
      hwt1 = (REAL(k, KIND(hwt1))*dsep - (theta(nlev,1)+theta_tan))/dsep
      hwt1 = MIN(MAX(0.0_jprb,hwt1),1.0_jprb)
   
      hwt2 = 1.0_jprb - hwt1
                  
      vlev(n,nlev,1,iside) = hwt1*temp(nlev,k)   + hwt2*temp(nlev,k+1)
      vlev(n,nlev,2,iside) = hwt1*h2o(nlev,k)    + hwt2*h2o(nlev,k+1)            
      vlev(n,nlev,3,iside) = hwt1*o3(nlev,k)     + hwt2*o3(nlev,k+1)            
      vlev(n,nlev,4,iside) = hwt1*radius(nlev,k) + hwt2*radius(nlev,k+1)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!    
! now do the adjoint bit   
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
     
     
      hwt1_hat = hwt1_hat + radius(nlev,k)  *vlev_hat(n,nlev,4,iside)
      hwt2_hat = hwt2_hat + radius(nlev,k+1)*vlev_hat(n,nlev,4,iside)
      radius_hat(nlev,k) = radius_hat(nlev,k) + hwt1*vlev_hat(n,nlev,4,iside)
      radius_hat(nlev,k+1) = radius_hat(nlev,k+1) + hwt2*vlev_hat(n,nlev,4,iside)
      vlev_hat(n,nlev,4,iside) = 0.0_jprb
      
      hwt1_hat = hwt1_hat + o3(nlev,k)  *vlev_hat(n,nlev,3,iside)
      hwt2_hat = hwt2_hat + o3(nlev,k+1)*vlev_hat(n,nlev,3,iside)
      o3_hat(nlev,k) = o3_hat(nlev,k) + hwt1*vlev_hat(n,nlev,3,iside)
      o3_hat(nlev,k+1) = o3_hat(nlev,k+1) + hwt2*vlev_hat(n,nlev,3,iside)
      vlev_hat(n,nlev,3,iside) = 0.0_jprb
      
      hwt1_hat = hwt1_hat + h2o(nlev,k)  *vlev_hat(n,nlev,2,iside)
      hwt2_hat = hwt2_hat + h2o(nlev,k+1)*vlev_hat(n,nlev,2,iside)
      h2o_hat(nlev,k) = h2o_hat(nlev,k) + hwt1*vlev_hat(n,nlev,2,iside)
      h2o_hat(nlev,k+1) = h2o_hat(nlev,k+1) + hwt2*vlev_hat(n,nlev,2,iside)
      vlev_hat(n,nlev,2,iside) = 0.0_jprb
      
      hwt1_hat = hwt1_hat + temp(nlev,k)  *vlev_hat(n,nlev,1,iside)
      hwt2_hat = hwt2_hat + temp(nlev,k+1)*vlev_hat(n,nlev,1,iside)
      temp_hat(nlev,k) = temp_hat(nlev,k) + hwt1*vlev_hat(n,nlev,1,iside)
      temp_hat(nlev,k+1) = temp_hat(nlev,k+1) + hwt2*vlev_hat(n,nlev,1,iside)
      vlev_hat(n,nlev,1,iside) = 0.0_jprb


      hwt1_hat = hwt1_hat - hwt2_hat
      hwt2_hat = 0.0_jprb
      
      
      IF (hwt1 > 0.0_jprb .AND. hwt1 < 1.0_jprb) THEN 
	    
	  theta_hat = theta_hat - hwt1_hat/dsep
	  hwt1_hat = 0.0_jprb 	
	    
      ELSE
	    
	  hwt1_hat = 0.0_jprb
	    
      ENDIF	

! loop through levels  
      
      DO i = nlev-1,ia(n),-1
          
         DO m=5,1,-1
	    
	    TCG_hat(i,m) = TCG_hat(i,m) + TCG_norm_hat(n,i,m,iside)/Twt(i,m)
	    Twt_hat(i,m) = Twt_hat(i,m) - TCG_norm(i,m)/Twt(i,m)*TCG_norm_hat(n,i,m,iside) 
	    TCG_norm_hat(n,i,m,iside) = 0.0_jprb    	    
	    
	 ENDDO             

         
	 DO m = msplit,1,-1

! used in normalisation
	 	 
            den_val_hat = den_val_hat + deltas(i,m)*Twt_hat(i,5)
	    deltas_hat = deltas_hat + den_val(i,m)*Twt_hat(i,5) 
	    Twt_hat(i,5) = Twt_hat(i,5)
	    
            den_val_hat = den_val_hat + deltas(i,m)*mix_val(i,m)*Twt_hat(i,4)
	    deltas_hat = deltas_hat + den_val(i,m)*mix_val(i,m)*Twt_hat(i,4)
	    mix_val_hat = mix_val_hat + den_val(i,m)*deltas(i,m)*Twt_hat(i,4)
	    Twt_hat(i,4) = Twt_hat(i,4)
	    
            den_val_hat = den_val_hat + deltas(i,m)*o3_val(i,m)*Twt_hat(i,3)
	    deltas_hat = deltas_hat + den_val(i,m)*o3_val(i,m)*Twt_hat(i,3)
	    o3_val_hat = o3_val_hat + den_val(i,m)*deltas(i,m)*Twt_hat(i,3)
	    Twt_hat(i,3) = Twt_hat(i,3)
	    
            den_val_hat = den_val_hat + deltas(i,m)*h2o_val(i,m)*Twt_hat(i,2)
	    deltas_hat = deltas_hat + den_val(i,m)*h2o_val(i,m)*Twt_hat(i,2)
	    h2o_val_hat = h2o_val_hat + den_val(i,m)*deltas(i,m)*Twt_hat(i,2)
	    Twt_hat(i,2) = Twt_hat(i,2)
	         
            den_val_hat = den_val_hat + deltas(i,m)*Twt_hat(i,1)
	    deltas_hat = deltas_hat + den_val(i,m)*Twt_hat(i,1)
	    Twt_hat(i,1) = Twt_hat(i,1)
             
! curtis-godson temps

            den_val_hat = den_val_hat + deltas(i,m)*h2o_val(i,m)*TCG_hat(i,5)
	    deltas_hat = deltas_hat + den_val(i,m)*h2o_val(i,m)*TCG_hat(i,5)
	    h2o_val_hat = h2o_val_hat + den_val(i,m)*deltas(i,m)*TCG_hat(i,5)
	    TCG_hat(i,5) = TCG_hat(i,5) 
            
!!	    TCG_hat(i,4) = 0.0_jprb
	    
	    
            den_val_hat = den_val_hat + T_val(i,m)*deltas(i,m)*mix_val(i,m)*TCG_hat(i,4)
	    T_val_hat = T_val_hat + den_val(i,m)*deltas(i,m)*mix_val(i,m)*TCG_hat(i,4)
	    deltas_hat = deltas_hat + den_val(i,m)*T_val(i,m)*mix_val(i,m)*TCG_hat(i,4)
	    mix_val_hat = mix_val_hat + &
	    den_val(i,m)*T_val(i,m)*deltas(i,m)*TCG_hat(i,4)
	    TCG_hat(i,4) = TCG_hat(i,4)
	    
!!	    TCG_hat(i,3) = 0.0_jprb
	    
	    
            den_val_hat = den_val_hat + T_val(i,m)*deltas(i,m)*o3_val(i,m)*TCG_hat(i,3)
	    T_val_hat = T_val_hat + den_val(i,m)*deltas(i,m)*o3_val(i,m)*TCG_hat(i,3)
	    deltas_hat = deltas_hat + den_val(i,m)*T_val(i,m)*o3_val(i,m)*TCG_hat(i,3)
	    o3_val_hat = o3_val_hat + den_val(i,m)*T_val(i,m)*deltas(i,m)*TCG_hat(i,3)
	    TCG_hat(i,3) = TCG_hat(i,3)

!!	    TCG_hat(i,2) = 0.0_jprb


	    den_val_hat = den_val_hat + T_val(i,m)*deltas(i,m)*h2o_val(i,m)*TCG_hat(i,2)
	    T_val_hat = T_val_hat + den_val(i,m)*deltas(i,m)*h2o_val(i,m)*TCG_hat(i,2)
	    deltas_hat = deltas_hat + den_val(i,m)*T_val(i,m)*h2o_val(i,m)*TCG_hat(i,2)
	    h2o_val_hat = h2o_val_hat + den_val(i,m)*T_val(i,m)*deltas(i,m)*TCG_hat(i,2)
	    TCG_hat(i,2) = TCG_hat(i,2)
	    
	    den_val_hat = den_val_hat + T_val(i,m)*deltas(i,m)*TCG_hat(i,1)
	    T_val_hat = T_val_hat + den_val(i,m)*deltas(i,m)*TCG_hat(i,1)
	    deltas_hat = deltas_hat + den_val(i,m)*T_val(i,m)*TCG_hat(i,1)
	    TCG_hat(i,1) = TCG_hat(i,1)
	    
!
! density,temp o3,h20 value at 'xmid'
!

            wt1 = (nr_up(i,m) - xmid(i,m))/(nr_up(i,m)-nr_low(i,m))	    	    
	    wt2 = 1.0_jprb-wt1
	    
	    wt1_hat = wt1_hat + mix_val(i,m)*LOG(h2o_low(i,m)+o3_low(i,m))*mix_val_hat
	    wt2_hat = wt2_hat + mix_val(i,m)*LOG(h2o_up(i,m)+o3_up(i,m))*mix_val_hat
	    h2o_low_hat = h2o_low_hat + &
	    mix_val(i,m)*wt1*mix_val_hat/(h2o_low(i,m)+o3_low(i,m))
	    o3_low_hat = o3_low_hat + &
	    mix_val(i,m)*wt1*mix_val_hat/(h2o_low(i,m)+o3_low(i,m))
	    h2o_up_hat = h2o_up_hat + &
	    mix_val(i,m)*wt2*mix_val_hat/(h2o_up(i,m)+o3_up(i,m))
	    o3_up_hat = o3_up_hat + &
	    mix_val(i,m)*wt2*mix_val_hat/(h2o_up(i,m)+o3_up(i,m))
	    mix_val_hat = 0.0_jprb
	    
	    wt1_hat = wt1_hat + h2o_val(i,m)*LOG(h2o_low(i,m))*h2o_val_hat
	    wt2_hat = wt2_hat + h2o_val(i,m)*LOG(h2o_up(i,m))*h2o_val_hat
	    h2o_low_hat = h2o_low_hat + h2o_val(i,m)*wt1/h2o_low(i,m)*h2o_val_hat
	    h2o_up_hat = h2o_up_hat + h2o_val(i,m)*wt2/h2o_up(i,m)*h2o_val_hat	    
	    h2o_val_hat = 0.0_jprb
	    
	    
            wt1_hat = wt1_hat + o3_val(i,m)*LOG(o3_low(i,m))*o3_val_hat
	    wt2_hat = wt2_hat + o3_val(i,m)*LOG(o3_up(i,m))*o3_val_hat
	    o3_low_hat = o3_low_hat + o3_val(i,m)*wt1/o3_low(i,m)*o3_val_hat
	    o3_up_hat = o3_up_hat + o3_val(i,m)*wt2/o3_up(i,m)*o3_val_hat
	    o3_val_hat = 0.0_jprb
	    	    
	    wt1_hat = wt1_hat + temp_low(i,m)*T_val_hat
	    wt2_hat = wt2_hat + temp_up(i,m)*T_val_hat
	    temp_low_hat = temp_low_hat + wt1*T_val_hat
	    temp_up_hat = temp_up_hat + wt2*T_val_hat
	    T_val_hat = 0.0_jprb	    
	    
	    wt1_hat = wt1_hat + den_val(i,m)*lndn_low(i,m)*den_val_hat
	    wt2_hat = wt2_hat + den_val(i,m)*lndn_up(i,m)*den_val_hat
	    lndn_low_hat = lndn_low_hat + den_val(i,m)*wt1*den_val_hat
	    lndn_up_hat = lndn_up_hat + den_val(i,m)*wt2*den_val_hat
	    den_val_hat = 0.0_jprb

! interpolation

	    
	    wt1_hat = wt1_hat - wt2_hat
	    wt2_hat = 0.0_jprb
	    
	    nr_up_hat = nr_up_hat + wt2/(nr_up(i,m)-nr_low(i,m))*wt1_hat
	    xmid_hat = xmid_hat - wt1_hat/(nr_up(i,m)-nr_low(i,m))
	    nr_low_hat = nr_low_hat + wt1/(nr_up(i,m)-nr_low(i,m))*wt1_hat
	    wt1_hat = 0.0_jprb
	    
!
! total path 
!
	    
	    deltas_hat = deltas_hat + ds_hat(n,i,iside)
	    ds_hat(n,i,iside) = ds_hat(n,i,iside)

 
!
! updating theta and the avar
!

            IF (iside == 1) THEN
	    	    	
                IF (m < msplit) THEN 

		   IF (theta(i,m+1) < theta_max ) THEN
		
 		      dtheta_hat = dtheta_hat + theta_hat
		   
		      theta_hat = theta_hat 

       		   ELSE
 
	              theta_hat = 0.0_jprb
		   
		   ENDIF

                ELSE    

		   IF (theta(i+1,1) < theta_max ) THEN
		
 		      dtheta_hat = dtheta_hat + theta_hat
		   
		      theta_hat = theta_hat 

       		   ELSE
 
	              theta_hat = 0.0_jprb
		   
		   ENDIF
                   
		ENDIF
		
		dn_dtheta_hat = dn_dtheta_hat + deltas(i,m)*avar_hat
		deltas_hat = deltas_hat + dn_dtheta(i,m)*avar_hat
		avar_hat = avar_hat		
		
	    ELSE
	    	    	    
                IF (m < msplit) THEN 

		   IF (theta(i,m+1) > theta_min) THEN
		
		      dtheta_hat = dtheta_hat - theta_hat
		      theta_hat = theta_hat
		   
		   
		   ELSE
		
		      theta_hat = 0.0_jprb

		   ENDIF      
		
                ELSE

		   IF (theta(i+1,1) > theta_min) THEN
		
		      dtheta_hat = dtheta_hat - theta_hat
		      theta_hat = theta_hat
		   
		   
		   ELSE
		
		      theta_hat = 0.0_jprb

		   ENDIF      

                ENDIF
		
		dn_dtheta_hat = dn_dtheta_hat - deltas(i,m)*avar_hat
		deltas_hat = deltas_hat - dn_dtheta(i,m)*avar_hat
		avar_hat = avar_hat		


            ENDIF 	   

            dtheta_hat = dtheta_hat + rad_over_sinthi(i)*deltas_hat
	    rad_over_sinthi_hat = rad_over_sinthi_hat + dtheta(i,m)*deltas_hat
	    deltas_hat = 0.0_jprb
	    
	    IF (dtheta(i,m) > 1.0E-18_jprb) THEN
	    
               dalpha_hat = dalpha_hat + dtheta_hat
	       dthi_hat = dthi_hat - dtheta_hat
	       dtheta_hat = 0.0_jprb

	    ELSE
            
	       dtheta_hat = 0.0_jprb
	       
	    ENDIF    	    

!
! the bending angle
!

	    ref_low_hat = ref_low_hat + dalpha(i,m)/ref_low(i,m)*dalpha_hat
	    diff_erf_hat = diff_erf_hat + &
	    dalpha(i,m)/diff_erf(i,m)*dalpha_hat
	    avar_hat = avar_hat + &
	    dalpha(i,m)*(0.5_jprb/avar(i,m) - kval(i,m))*dalpha_hat
	    kval_hat = kval_hat + dalpha(i,m)* &
	    (nr_low(i,m) -avar(i,m) + 0.5_jprb/kval(i,m))*dalpha_hat
	    nr_low_hat = nr_low_hat + dalpha(i,m)*kval(i,m)*dalpha_hat
	    dalpha_hat = 0.0_jprb

! error function
	    
	    IF (diff_erf(i,m) > 1.0E-18_JPRB) THEN
	    
	       erf_up_hat = erf_up_hat + diff_erf_hat
	       erf_low_hat = erf_low_hat - diff_erf_hat
	       diff_erf_hat = 0.0_jprb
	       
	       CALL rtlimb_erf_ad(tup(i,m),tup_hat,erf_up_hat)
	       CALL rtlimb_erf_ad(tlow(i,m),tlow_hat,erf_low_hat) 
	   
	    ELSE
	    
	       diff_erf_hat = 0.0_JPRB
	       
	    ENDIF   

	    IF ((xup(i,m) - avar(i,m)) > 0.0_jprb) THEN
	    
               kval_hat = kval_hat + 0.5_jprb*(xup(i,m)-avar(i,m))/tup(i,m)*tup_hat
	       xup_hat = xup_hat + 0.5_jprb*kval(i,m)/tup(i,m)*tup_hat
	       avar_hat = avar_hat - 0.5_jprb*kval(i,m)/tup(i,m)*tup_hat
	       tup_hat = 0.0_jprb
	       
	    ENDIF 
	   
	    tup_hat = 0.0_jprb    
	       
	        
     	    IF ((xlow(i,m) - avar(i,m)) > 0.0_jprb) THEN
	    
	       kval_hat = kval_hat + 0.5_jprb*(xlow(i,m)-avar(i,m))/tlow(i,m)*tlow_hat
	       xlow_hat = xlow_hat + 0.5_jprb*kval(i,m)/tlow(i,m)*tlow_hat
	       avar_hat = avar_hat - 0.5_jprb*kval(i,m)/tlow(i,m)*tlow_hat
	       tlow_hat = 0.0_jprb	     
	     
	    ENDIF 

            tlow_hat = 0.0_jprb
            
	    IF (thi_low(i,m) > thi_up(i,m)) THEN
	    
	       thi_up_hat = thi_up_hat + thi_low_hat
	       thi_low_hat = 0.0_jprb
	       
	    ELSE
	    
	       thi_low_hat = thi_low_hat
	             	             	       
	    ENDIF 

! dthi

	    thi_up_hat = thi_up_hat + dthi_hat
	    thi_low_hat = thi_low_hat - dthi_hat
	    dthi_hat = 0.0_jprb
	    

! thi_up	    
	     
	    IF ((avar(i,m)/xup(i,m)) < 1.0_jprb) THEN
	    	    
	       avar_hat = avar_hat + thi_up_hat/SQRT(xup(i,m)**2 - avar(i,m)**2)
	       xup_hat = xup_hat - &
	       avar(i,m)/(xup(i,m)*SQRT(xup(i,m)**2 - avar(i,m)**2))*thi_up_hat
	       thi_up_hat = 0.0_jprb
	    
            ENDIF 

            thi_up_hat = 0.0_jprb

            nr_low_hat = nr_low_hat + xmid_hat
            xx = xmid(i,m) ! bugfix VPP5000
            dx_hat = dx_hat + (REAL(m,KIND(xx))-0.5_jprb)*xmid_hat
	    xmid_hat = 0.0_jprb
	    
	    nr_low_hat = nr_low_hat + xup_hat
            xx = xup(i,m) ! bugfix VPP5000
	    dx_hat = dx_hat + REAL(m,KIND(xx))*xup_hat
	    xup_hat = 0.0_jprb	    
	     
	    nr_low_hat = nr_low_hat + xlow_hat
            xx = xlow(i,m) ! bugfix VPP5000
	    dx_hat = dx_hat + REAL(m-1,KIND(xx))*xlow_hat
	    xlow_hat = 0.0_jprb 
	     
	    nr_up_hat  = nr_up_hat + dx_hat/REAL(msplit, KIND(dx))
	    nr_low_hat = nr_low_hat-dx_hat/REAL(msplit, KIND(dx))
	    dx_hat = 0.0_jprb 

            IF ( kval(i,m) > 1.0E-6_jprb) Then 
	      nr_low_hat = nr_low_hat + kval(i,m)/(nr_up(i,m)-nr_low(i,m))*kval_hat
	      nr_up_hat = nr_up_hat - kval(i,m)/(nr_up(i,m)-nr_low(i,m))*kval_hat 
              ref_low_hat = ref_low_hat + kval_hat/(ref_low(i,m)*(nr_up(i,m)-nr_low(i,m)))
	      ref_up_hat = ref_up_hat - kval_hat/(ref_up(i,m)*(nr_up(i,m)-nr_low(i,m)))
            End If
	    kval_hat = 0.0_jprb

!
! horizontal coordinate
!
	     
  	    k = INT((theta(i,m) + theta_tan)/dsep)+1	    
	    k = MIN(MAX(1,k),nhoriz-1)
	    
	    hwt1 = (REAL(k, KIND(hwt1))*dsep - (theta(i,m)+theta_tan))/dsep
	    hwt1 = MAX(0.0_jprb,MIN(hwt1,1.0_jprb))
	    hwt2 = 1.0_jprb - hwt1
	     
            IF (theta(i,m) > theta_min .AND. theta(i,m) < theta_max) THEN
	    
	      
	       dn_dz_hat = dn_dz_hat + dz_dtheta(i,m)*dn_dtheta_hat
	       dz_dtheta_hat = dz_dtheta_hat + dn_dz(i,m)*dn_dtheta_hat
	       dn_dtheta_hat = dn_dtheta_hat
	      
               refrac_hat(i+1,k) = refrac_hat(i+1,k) + &
	       0.5_JPRB/(radius(i+1,k)-radius(i,k))*dn_dz_hat
               refrac_hat(i,k) = refrac_hat(i,k) - &
	       0.5_JPRB/(radius(i+1,k)-radius(i,k))*dn_dz_hat
	       radius_hat(i,k) = radius_hat(i,k) + &
	       0.5_jprb*(refrac(i+1,k)-refrac(i,k))/&
	       (radius(i+1,k)-radius(i,k))**2*dn_dz_hat
	       
	       radius_hat(i+1,k) = radius_hat(i+1,k) - &
	       0.5_jprb*(refrac(i+1,k)-refrac(i,k))/&
	       (radius(i+1,k)-radius(i,k))**2*dn_dz_hat 
               dn_dz_hat = dn_dz_hat
	      
	       refrac_hat(i+1,k+1) = refrac_hat(i+1,k+1) + &
	       0.5_JPRB/(radius(i+1,k+1)-radius(i,k+1))*dn_dz_hat
               refrac_hat(i,k+1) = refrac_hat(i,k+1) - &
	       0.5_JPRB/(radius(i+1,k+1)-radius(i,k+1))*dn_dz_hat
	       radius_hat(i,k+1) = radius_hat(i,k+1) + &
	       0.5_jprb*(refrac(i+1,k+1)-refrac(i,k+1))/&
	       (radius(i+1,k+1)-radius(i,k+1))**2*dn_dz_hat
	       
	       radius_hat(i+1,k+1) = radius_hat(i+1,k+1) - &
	       0.5_jprb*(refrac(i+1,k+1)-refrac(i,k+1))/&
	       (radius(i+1,k+1)-radius(i,k+1))**2*dn_dz_hat 
               dn_dz_hat = 0.0_jprb
	       
	       radius_hat(i,k+1) = radius_hat(i,k+1) + 0.5_jprb/dsep*dz_dtheta_hat
	       radius_hat(i+1,k+1) = radius_hat(i+1,k+1) + 0.5_jprb/dsep*dz_dtheta_hat
	       radius_hat(i,k) = radius_hat(i,k) - 0.5_jprb/dsep*dz_dtheta_hat
	       radius_hat(i+1,k) = radius_hat(i+1,k) - 0.5_jprb/dsep*dz_dtheta_hat
	       dz_dtheta_hat = 0.0_jprb
	       
	       refrac_hat(i,k+1) = refrac_hat(i,k+1) + 0.5_jprb/dsep*dn_dtheta_hat
	       refrac_hat(i+1,k+1) = refrac_hat(i+1,k+1) + 0.5_jprb/dsep*dn_dtheta_hat
	       refrac_hat(i,k) = refrac_hat(i,k) - 0.5_jprb/dsep*dn_dtheta_hat
	       refrac_hat(i+1,k) = refrac_hat(i+1,k) - 0.5_jprb/dsep*dn_dtheta_hat
	       dn_dtheta_hat = 0.0_jprb
	      	       
	     	      
            ENDIF
     
            dn_dtheta_hat = 0.0_jprb
	    
	    IF (m == 1) THEN

! vlev
	    
               hwt1_hat = hwt1_hat + temp(i,k)*vlev_hat(n,i,1,iside)
	       hwt2_hat = hwt2_hat + temp(i,k+1)*vlev_hat(n,i,1,iside)
	       temp_hat(i,k) = temp_hat(i,k) + hwt1*vlev_hat(n,i,1,iside)
	       temp_hat(i,k+1) = temp_hat(i,k+1) + hwt2*vlev_hat(n,i,1,iside)
	       vlev_hat(n,i,1,iside) = 0.0_jprb

	       hwt1_hat = hwt1_hat + h2o(i,k)*vlev_hat(n,i,2,iside)	
	       hwt2_hat = hwt2_hat + h2o(i,k+1)*vlev_hat(n,i,2,iside)
	       h2o_hat(i,k) = h2o_hat(i,k) + hwt1*vlev_hat(n,i,2,iside)
	       h2o_hat(i,k+1) = h2o_hat(i,k+1) + hwt2*vlev_hat(n,i,2,iside)
	       vlev_hat(n,i,2,iside) = 0.0_jprb
	      
	       hwt1_hat = hwt1_hat + o3(i,k)*vlev_hat(n,i,3,iside)	
	       hwt2_hat = hwt2_hat + o3(i,k+1)*vlev_hat(n,i,3,iside)
               o3_hat(i,k) = o3_hat(i,k) + hwt1*vlev_hat(n,i,3,iside)
               o3_hat(i,k+1) = o3_hat(i,k+1) + hwt2*vlev_hat(n,i,3,iside)
	       vlev_hat(n,i,3,iside) = 0.0_jprb	

	       hwt1_hat = hwt1_hat + radius(i,k)*vlev_hat(n,i,4,iside)	
	       hwt2_hat = hwt2_hat + radius(i,k+1)*vlev_hat(n,i,4,iside)
               radius_hat(i,k) = radius_hat(i,k) + hwt1*vlev_hat(n,i,4,iside)
               radius_hat(i,k+1) = radius_hat(i,k+1) + hwt2*vlev_hat(n,i,4,iside)
	       vlev_hat(n,i,4,iside) = 0.0_jprb
                

            ENDIF

! nr_low
	    
	    hwt1_hat = hwt1_hat + nr(i,k)*nr_low_hat
	    hwt2_hat = hwt2_hat + nr(i,k+1)*nr_low_hat
	    nr_hat(i,k) = nr_hat(i,k) + hwt1*nr_low_hat
	    nr_hat(i,k+1) = nr_hat(i,k+1) + hwt2*nr_low_hat
	    nr_low_hat = 0.0_jprb
	    
! nr_up

            hwt1_hat = hwt1_hat + nr(i+1,k)*nr_up_hat
	    hwt2_hat = hwt2_hat + nr(i+1,k+1)*nr_up_hat
	    nr_hat(i+1,k) = nr_hat(i+1,k) + hwt1*nr_up_hat
	    nr_hat(i+1,k+1) = nr_hat(i+1,k+1) + hwt2*nr_up_hat
	    nr_up_hat = 0.0_jprb

! refrac_low
	    
	    hwt1_hat = hwt1_hat + refrac(i,k)*ref_low_hat
	    hwt2_hat = hwt2_hat + refrac(i,k+1)*ref_low_hat
	    refrac_hat(i,k) = refrac_hat(i,k) + hwt1*ref_low_hat
	    refrac_hat(i,k+1) = refrac_hat(i,k+1) + hwt2*ref_low_hat
	    ref_low_hat = 0.0_jprb

! refrac_up
            
	    hwt1_hat = hwt1_hat + refrac(i+1,k)*ref_up_hat
	    hwt2_hat = hwt2_hat + refrac(i+1,k+1)*ref_up_hat
	    refrac_hat(i+1,k) = refrac_hat(i+1,k) + hwt1*ref_up_hat
	    refrac_hat(i+1,k+1) = refrac_hat(i+1,k+1) + hwt2*ref_up_hat
	    ref_up_hat = 0.0_jprb
! temp_low
	    
	    
	    hwt1_hat = hwt1_hat + temp(i,k)*temp_low_hat
	    hwt2_hat = hwt2_hat + temp(i,k+1)*temp_low_hat
	    temp_hat(i,k) = temp_hat(i,k) + hwt1*temp_low_hat
	    temp_hat(i,k+1) = temp_hat(i,k+1) + hwt2*temp_low_hat
	    temp_low_hat = 0.0_jprb
	    
! temp_up	    
	    
	    hwt1_hat = hwt1_hat + temp(i+1,k)*temp_up_hat
	    hwt2_hat = hwt2_hat + temp(i+1,k+1)*temp_up_hat
	    temp_hat(i+1,k) = temp_hat(i+1,k) + hwt1*temp_up_hat
	    temp_hat(i+1,k+1) = temp_hat(i+1,k+1) + hwt2*temp_up_hat
	    temp_up_hat = 0.0_jprb
	    
! h2o_low	   
	   
            hwt1_hat = hwt1_hat + h2o(i,k)*h2o_low_hat
	    hwt2_hat = hwt2_hat + h2o(i,k+1)*h2o_low_hat
	    h2o_hat(i,k) = h2o_hat(i,k) + hwt1*h2o_low_hat
	    h2o_hat(i,k+1) = h2o_hat(i,k+1) + hwt2*h2o_low_hat
	    h2o_low_hat = 0.0_jprb 	     
	   	    	    
! h2o_up
            
	    hwt1_hat = hwt1_hat + h2o(i+1,k)*h2o_up_hat
	    hwt2_hat = hwt2_hat + h2o(i+1,k+1)*h2o_up_hat
	    h2o_hat(i+1,k) = h2o_hat(i+1,k) + hwt1*h2o_up_hat
	    h2o_hat(i+1,k+1) = h2o_hat(i+1,k+1) + hwt2*h2o_up_hat
	    h2o_up_hat = 0.0_jprb
	   
! o3_low

            hwt1_hat = hwt1_hat + o3(i,k)*o3_low_hat
	    hwt2_hat = hwt2_hat + o3(i,k+1)*o3_low_hat
	    o3_hat(i,k) = o3_hat(i,k) + hwt1*o3_low_hat
	    o3_hat(i,k+1) = o3_hat(i,k+1) + hwt2*o3_low_hat
	    o3_low_hat = 0.0_jprb 
			     
! o3_up	                     			     
	    
	    hwt1_hat = hwt1_hat + o3(i+1,k)*o3_up_hat
	    hwt2_hat = hwt2_hat + o3(i+1,k+1)*o3_up_hat
	    o3_hat(i+1,k) = o3_hat(i+1,k) + hwt1*o3_up_hat
	    o3_hat(i+1,k+1) = o3_hat(i+1,k+1) + hwt2*o3_up_hat
	    o3_up_hat = 0.0_jprb 
	    
! lndn_low

            hwt1_hat = hwt1_hat + lndn(i,k)*lndn_low_hat
	    hwt2_hat = hwt2_hat + lndn(i,k+1)*lndn_low_hat
	    lndn_hat(i,k) = lndn_hat(i,k) + hwt1*lndn_low_hat
	    lndn_hat(i,k+1) = lndn_hat(i,k+1) + hwt2*lndn_low_hat
	    lndn_low_hat = 0.0_jprb 

! lndn_up

            hwt1_hat = hwt1_hat + lndn(i+1,k)*lndn_up_hat
	    hwt2_hat = hwt2_hat + lndn(i+1,k+1)*lndn_up_hat
	    lndn_hat(i+1,k) = lndn_hat(i+1,k) + hwt1*lndn_up_hat
	    lndn_hat(i+1,k+1) = lndn_hat(i+1,k+1) + hwt2*lndn_up_hat
	    lndn_up_hat = 0.0_jprb


            hwt1_hat = hwt1_hat - hwt2_hat
	    hwt2_hat = 0.0_jprb
	    
	    IF (hwt1 > 0.0_jprb .AND. hwt1 < 1.0_jprb) THEN 
	    
	        theta_hat = theta_hat - hwt1_hat/dsep 
	        hwt1_hat = 0.0_jprb 
	    
	    ELSE
	    
	        hwt1_hat = 0.0_jprb
	    
	    ENDIF		     
	 
	 ENDDO   ! m
      
         k = INT((theta(i,1) + theta_tan)/dsep)+1
	 k = MIN(MAX(1,k),nhoriz)

         ds_hat(n,i,iside) = 0.0_jprb
	 TCG_hat(i,:)=0.0_jprb
         Twt_hat(i,:) = 0.0_jprb

! rad_over_sinthi


         rad_hat = rad_hat + rad_over_sinthi_hat/sinthi(i)
	 sinthi_hat = sinthi_hat - rad_over_sinthi(i)/sinthi(i)*rad_over_sinthi_hat
	 rad_over_sinthi_hat = 0.0_jprb
          

! sinthi

         avar_hat = avar_hat + sinthi(i)/avar(i,1)*sinthi_hat
	 nr_hat(i,k) = nr_hat(i,k) - 0.5_jprb*avar(i,1)*sinthi_hat/nr(i,k)**2
	 nr_hat(i+1,k) = nr_hat(i+1,k) - 0.5_jprb*avar(i,1)*sinthi_hat/nr(i+1,k)**2
	 sinthi_hat = 0.0_jprb   

! rad

         radius_hat(i,k) = radius_hat(i,k) + 0.5_jprb*rad_hat
	 radius_hat(i+1,k) = radius_hat(i+1,k) + 0.5_jprb*rad_hat
	 rad_hat = 0.0_jprb      
      
      ENDDO   ! i

      thi_low_hat = 0.0_jprb
      
! avar

      k = INT((theta(ia(n),1) + theta_tan)/dsep)+1
      k = MIN(MAX(1,k),nhoriz-1)
       
      hwt1 = (REAL(k, KIND(hwt1))*dsep - (theta(ia(n),1)+theta_tan))/dsep
      hwt1 = MIN(MAX(0.0_jprb,hwt1),1.0_jprb)
      hwt2 = 1.0_jprb - hwt1

      hwt1_hat = hwt1_hat +  nr(ia(n),k)*avar_hat
      hwt2_hat = hwt2_hat +  nr(ia(n),k+1)*avar_hat
      nr_hat(ia(n),k) = nr_hat(ia(n),k) + hwt1*avar_hat
      nr_hat(ia(n),k+1) = nr_hat(ia(n),k+1) + hwt2*avar_hat
      avar_hat = 0.0_jprb
      
      hwt1_hat = hwt1_hat - hwt2_hat
      hwt2_hat = 0.0_jprb
      
      IF (hwt1 > 0.0_jprb .AND. hwt1 < 1.0_jprb) THEN 
	    
	  theta_hat = theta_hat - hwt1_hat/dsep
	  hwt1_hat = 0.0_jprb 	
	    
      ELSE
	    
	  hwt1_hat = 0.0_jprb
	    
      ENDIF	
      
      theta_hat = 0.0_jprb
      

   ENDDO ! iside
   
ENDDO ! all the observations

TCG_norm_hat(:,:,:,:)=0.0_jprb
vlev_hat(:,:,:,:) =0.0_jprb
ds_hat(:,:,:)   =0.0_jprb

If (lhook) Call dr_hook('RTLIMB_CALC_PATHCG_2D_AD',1,zhook_handle)

RETURN

END SUBROUTINE rtlimb_calc_pathCG_2d_ad
