!**********************************************************
SUBROUTINE rtlimb_calc_pathCG_AD(nobs,     & ! no.of observations
                       nlev,       & ! no. of vertical levels
		       msplit,     & ! for splitting the layer 
                       a,          & ! impact parameter values
		       a_hat,      & !
   		       refrac,     & ! refractivity
		       refrac_hat, &
		       radius,     & ! radius values
		       radius_hat, &
		       nr,         & ! nr product
		       nr_hat,   &
		       temp,       & ! temperature on pressure levs
		       temp_hat, &
		       h2o,        & ! water vapour
		       h2o_hat,  &
		       o3,         & ! ozone
		       o3_hat,   &
		       lndn,       & ! log of density
		       lndn_hat, &
		       ds_hat,   & ! partial path length along rays
		       dtheta_hat, & ! 
		       TCG_norm_hat)    ! Curtis-Godson temps. 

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

#include "rtlimb_erf.h"

!
! subroutine args. 
!

Integer(Kind=jpim), INTENT(IN)    :: nobs        ! size of ob. vector
Integer(Kind=jpim), INTENT(IN)    :: nlev        ! no. of refractivity levels
Integer(Kind=jpim), INTENT(IN)    :: msplit      ! split a layer into "msplit" sections
Real(Kind=jprb),    INTENT(IN)    :: a(nobs)     ! impact parameter
Real(Kind=jprb),    INTENT(INOUT) :: a_hat(nobs)
Real(Kind=jprb),    INTENT(IN)    :: refrac(nlev)! refractivity values on levels
Real(Kind=jprb),    INTENT(INOUT) :: refrac_hat(nlev)! refractivity values on levels
Real(Kind=jprb),    INTENT(IN)    :: radius(nlev)    ! radius values
Real(Kind=jprb),    INTENT(INOUT) :: radius_hat(nlev)! radius values
Real(Kind=jprb),    INTENT(IN)    :: nr(nlev)        ! index * radius product
Real(Kind=jprb),    INTENT(INOUT) :: nr_hat(nlev)    ! index * radius product
Real(Kind=jprb),    INTENT(IN)    :: temp(nlev)
Real(Kind=jprb),    INTENT(INOUT) :: temp_hat(nlev)
Real(Kind=jprb),    INTENT(IN)    :: h2o(nlev)
Real(Kind=jprb),    INTENT(INOUT) :: h2o_hat(nlev)
Real(Kind=jprb),    INTENT(IN)    :: o3(nlev)
Real(Kind=jprb),    INTENT(INOUT) :: o3_hat(nlev)
Real(Kind=jprb),    INTENT(IN)    :: lndn(nlev)
Real(Kind=jprb),    INTENT(INOUT) :: lndn_hat(nlev)
Real(Kind=jprb),    INTENT(INOUT) :: ds_hat(nobs,nlev-1)   ! path length
Real(Kind=jprb),    INTENT(INOUT) :: dtheta_hat(nobs,nlev-1)
Real(Kind=jprb),    INTENT(INOUT) :: TCG_norm_hat(nobs,nlev-1,5) ! Curtis-Godson normalised temps 
		       
!
! local variables
!

Integer(Kind=jpim) :: i,n,m,ibot,jbot
Real(Kind=jprb)    :: kval(nlev-1)
Real(Kind=jprb)    :: kval_hat(nlev-1)
Real(Kind=jprb)    :: root_halfpia
Real(Kind=jprb)    :: root_halfpia_hat
Real(Kind=jprb)    :: ref_low
Real(Kind=jprb)    :: ref_low_hat
Real(Kind=jprb)    :: nr_low,nr_up
Real(Kind=jprb)    :: nr_low_hat,nr_up_hat
Real(Kind=jprb)    :: tup,tlow,tmid,dt
Real(Kind=jprb)    :: tup_hat,tlow_hat,tmid_hat,dt_hat
Real(Kind=jprb)    :: diff_erf
Real(Kind=jprb)    :: diff_erf_hat
Real(Kind=jprb)    :: dalpha
Real(Kind=jprb)    :: dalpha_hat
Real(Kind=jprb)    :: dthi,thi_up,thi_low
Real(Kind=jprb)    :: dthi_hat,thi_up_hat,thi_low_hat
Real(Kind=jprb)    :: rad
Real(Kind=jprb)    :: rad_hat
Real(Kind=jprb)    :: sinthi
Real(Kind=jprb)    :: sinthi_hat
Real(Kind=jprb)    :: xup,xlow,xmid,dx
Real(Kind=jprb)    :: xup_hat,xlow_hat,xmid_hat,dx_hat
Real(Kind=jprb)    :: wt1,wt2
Real(Kind=jprb)    :: wt1_hat,wt2_hat
Real(Kind=jprb)    :: t_val,den_val,h2o_val,o3_val, mix_val
Real(Kind=jprb)    :: t_val_hat,den_val_hat,h2o_val_hat,o3_val_hat,mix_val_hat
Real(Kind=jprb)    :: deltas,stot,Twt(5)
Real(Kind=jprb)    :: deltas_hat,Twt_hat(5)
Real(Kind=jprb)    :: aconst
Real(Kind=jprb)    :: aconst_hat
Real(Kind=jprb)    :: dtheta(nobs,nlev-1) ! angle 
Real(Kind=jprb)    :: TCG(nobs,nlev-1,5) ! Curtis-Godson temps
Real(Kind=jprb)    :: TCG_hat(nobs,nlev-1,5)
Real(Kind=jprb)    :: TCG_norm(nobs,nlev-1,5)
Real(Kind=jprb)    :: ds(nobs,nlev-1)

Real(Kind=jprb)    :: zhook_handle

!=============================================

If (lhook) Call dr_hook('RTLIMB_CALC_PATHCG_AD',0,zhook_handle)

!
! set the curtis-godson temps to missing
!


TCG(:,:,:)=badval

!
! initialise local adjoint variables
!

kval_hat(:) = 0.0_jprb
ref_low_hat = 0.0_jprb
nr_low_hat  = 0.0_jprb
nr_up_hat   = 0.0_jprb
tup_hat     = 0.0_jprb
tlow_hat    = 0.0_jprb
tmid_hat    = 0.0_jprb
dt_hat      = 0.0_jprb
diff_erf_hat= 0.0_jprb
dalpha_hat  = 0.0_jprb
dthi_hat    = 0.0_jprb
thi_up_hat  = 0.0_jprb
thi_low_hat = 0.0_jprb
rad_hat     = 0.0_jprb
sinthi_hat  = 0.0_jprb
xup_hat     = 0.0_jprb
xlow_hat    = 0.0_jprb
xmid_hat    = 0.0_jprb
dx_hat      = 0.0_jprb
wt1_hat     = 0.0_jprb
wt2_hat     = 0.0_jprb
t_val_hat   = 0.0_jprb
den_val_hat = 0.0_jprb
h2o_val_hat = 0.0_jprb
o3_val_hat  = 0.0_jprb
mix_val_hat = 0.0_jprb
deltas_hat  = 0.0_jprb
Twt_hat(:)  = 0.0_jprb
TCG_hat(:,:,:) = 0.0_jprb
aconst_hat  = 0.0_jprb
root_halfpia_hat = 0.0_jprb


jbot = 1

DO

  IF ((refrac(jbot) > 0.0_jprb .AND. nr(jbot) > 0.0_jprb) .Or. jbot >= nlev) EXIT
  
  jbot = jbot + 1

ENDDO


!
! calculate the exponential decay rate between levels
!

DO i=jbot,nlev-1

   kval(i) = LOG(refrac(i)/refrac(i+1)) / &
   MAX(1.0_jprb,(nr(i+1)-nr(i)))
   kval(i) = MAX(1.0E-6_jprb,kval(i))
      
   
ENDDO


!
! now calculate the path length and angle
!

ds(:,:)     = 0.0_jprb
dtheta(:,:) = 0.0_jprb


DO n=nobs,1,-1

   IF (a(n) < nr(jbot) .OR. a(n) > nr(nlev)) CYCLE  

   Root_halfPIa = SQRT(0.5_jprb*pi*a(n))

   ibot = jbot

   DO 

      IF (a(n) < nr(ibot+1)) EXIT 

      ibot=ibot+1

   ENDDO
 
!
!  set bending angle value  
!   

   DO i = nlev-1, ibot, -1
   
      IF ( i == ibot) THEN 
      
         ref_low = refrac(ibot)*EXP(-kval(ibot)*(a(n)-nr(ibot)))

	 nr_low = a(n)
	  
      ELSE 
      
         ref_low = refrac(i)
	 
	 nr_low  = nr(i) 
	 	 
      ENDIF

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! CG forward bit
!
      IF (msplit > 1) THEN

! calculate the Curtis-Godson temps -initialise variables
      
      Twt(:) = 0.0_jprb

      TCG(n,i,:)=0.0_jprb
      
      xlow= nr_low      
      
      nr_up = nr(i+1)
            
      dx = (nr_up-nr_low)/REAL(msplit, KIND(dx))      
            
      aconst = SQRT(2.0_jprb*a(n)*kval(i))*ref_low*EXP(kval(i)*(nr_low-a(n))) 
      
      stot = 0.0_jprb
!
! main calculation 
!          
      DO m=1,msplit
      
         xup    = nr_low + REAL(m, KIND(xup))*dx  	
	 
	 xlow   = nr_low + REAL(m-1, KIND(xlow))*dx
	 	 	 
	 xmid   = nr_low + (REAL(m, KIND(xmid))-0.5_jprb)*dx	 
	 	 	 	 
	 thi_up = ASIN(a(n)/xup)
	 	 
	 thi_low = ASIN(a(n)/xlow)	 
	 	 
	 dthi   = thi_up - thi_low  	 
	 	   	 
         tup = SQRT(kval(i)*(xup-a(n)))
	 
	  IF (i == ibot .AND. m ==1 ) THEN
	 
	     tlow = 0.0_jprb
	     
	 ELSE    
	 	 
	     tlow = SQRT(kval(i)*(xlow-a(n)))
	 
	 ENDIF 

	 tmid = 0.5_jprb*(tup+tlow)	 
	 
	 dt  = tup - tlow	 
	 
!
! the bending over the element of path 
!
         dalpha = aconst*EXP(-tmid*tmid)*dt
	 
!
! element of path
!        
	 deltas = dalpha - dthi		 
!
! total path
!	 	  
	 stot = stot + deltas
	 
!
! for interpolation of density, Temp,O3,H20 and mixture
!      
         wt1 = (nr_up - xmid)/(nr_up-nr_low)

	 wt2 = 1.0_jprb-wt1	 
	 	 
!
! density,temp o3,h20 value at 'xmid'
!
	 den_val = EXP(wt1*lndn(i) + wt2*lndn(i+1))
	 
         T_val   =     wt1*temp(i) + wt2*temp(i+1) 	 
	 
         o3_val  =  EXP(wt1*LOG(o3(i))   + wt2*LOG(o3(i+1)))
	 
         h2o_val =  EXP(wt1*LOG(h2o(i))  + wt2*LOG(h2o(i+1)))
	 	 
	 mix_val = EXP ( wt1*LOG(h2o(i)+o3(i)) + wt2*LOG(h2o(i+1)+o3(i+1)))
	 
!
! Curtis-Godson temps.
!         
	 TCG(n,i,1) = TCG(n,i,1) + den_val*T_val*deltas
	 	 
	 TCG(n,i,2) = TCG(n,i,2) + den_val*T_val*deltas*h2o_val	 
	 
	 TCG(n,i,3) = TCG(n,i,3) + den_val*T_val*deltas*o3_val
	 	 	 
	 TCG(n,i,4) = TCG(n,i,4) + den_val*T_val*deltas*mix_val
	 
	 TCG(n,i,5) = TCG(n,i,5) + den_val*deltas*h2o_val
	 
!
! for normalising the CG weighted temperatures
!
         Twt(1) = Twt(1) + den_val*deltas
	 	 
	 Twt(2) = Twt(2) + den_val*deltas*h2o_val
	 	 
	 Twt(3) = Twt(3) + den_val*deltas*o3_val
	 	 
	 Twt(4) = Twt(4) + den_val*deltas*mix_val

      
      ENDDO
      
      Twt(5) = Twt(1)
!
! normalise with total path in layer
!     
      DO m=1,5 
      
         TCG_norm(n,i,m) = TCG(n,i,m)/Twt(m)
	 	 
      ENDDO	    
!
! Adjoint bit


     DO m=5,1,-1
     	
	Twt_hat(m) = &
	Twt_hat(m)-TCG_norm(n,i,m)/Twt(m)*TCG_norm_hat(n,i,m)
     
        TCG_hat(n,i,m)= TCG_hat(n,i,m) + TCG_norm_hat(n,i,m)/Twt(m) 
	
        TCG_norm_hat(n,i,m) = 0.0_jprb
       	         
     ENDDO

     Twt_hat(1) = Twt_hat(1) + Twt_hat(5)
     Twt_hat(5) = 0.0_jprb
      
     DO m=msplit,1,-1

! these have to be recalculated for adjoint
     
         xup    = nr_low + REAL(m, KIND(xup))*dx  	
	  
	 xlow   = nr_low + REAL(m-1, KIND(xlow))*dx
	 	 
	 xmid   = nr_low + (REAL(m, KIND(xmid))-0.5_jprb)*dx	 
	 	 	 	 
	 thi_up = ASIN(a(n)/xup)
	 
	 thi_low = ASIN(a(n)/xlow)	 
	 	 
	 dthi   = thi_up - thi_low  	 
	 	   	 
         tup = SQRT(kval(i)*(xup-a(n)))	 

	 
	 IF (i == ibot .AND. m ==1 ) THEN
	 
	     tlow = 0.0_jprb
	     
	 ELSE    
	 	 
	     tlow = SQRT(kval(i)*(xlow-a(n)))
	 
	 ENDIF 
	 
	 
	 tmid = 0.5_jprb*(tup+tlow)	 
	 
	 dt  = tup - tlow	 
	 
!
! the bending over the element of path 
!
         dalpha = aconst*EXP(-tmid*tmid)*dt
	 
!
! element of path
!        
	 deltas = dalpha - dthi		 
!
! for interpolation of density, Temp,O3,H20 and mixture
!      
         wt1 = (nr_up - xmid)/(nr_up-nr_low)

	 wt2 = 1.0_jprb-wt1	 
!
! density,temp o3,h20 value at 'xmid'
!
	 den_val = EXP(wt1*lndn(i) + wt2*lndn(i+1))
	 
         T_val   =     wt1*temp(i) + wt2*temp(i+1) 	 
	 
         o3_val  =  EXP(wt1*LOG(o3(i))   + wt2*LOG(o3(i+1)))
	 
         h2o_val =  EXP(wt1*LOG(h2o(i))  + wt2*LOG(h2o(i+1)))
	 	 
	 mix_val = EXP ( wt1*LOG(h2o(i)+o3(i)) + wt2*LOG(h2o(i+1)+o3(i+1)))
	 
!
! for normalising the CG weighted temperatures
!

! we can now start calculating the adjoint code 

	 
! Twt(4)	 
     
         mix_val_hat = mix_val_hat + den_val*deltas*Twt_hat(4)
	 deltas_hat  = deltas_hat + den_val*mix_val*Twt_hat(4) 
	 den_val_hat = den_val_hat + mix_val*deltas*Twt_hat(4)
         Twt_hat(4)  = Twt_hat(4)  
          
! Twt(3) 

         o3_val_hat  = o3_val_hat + den_val*deltas*Twt_hat(3)
	 deltas_hat  = deltas_hat + den_val*o3_val*Twt_hat(3)
	 den_val_hat = den_val_hat + o3_val*deltas*Twt_hat(3)
	 Twt_hat(3)  = Twt_hat(3)          
         
! Twt(2)

         h2o_val_hat = h2o_val_hat + den_val*deltas*Twt_hat(2)
	 deltas_hat  = deltas_hat + den_val*h2o_val*Twt_hat(2)
	 den_val_hat = den_val_hat + h2o_val*deltas*Twt_hat(2)
	 Twt_hat(2)  = Twt_hat(2) 
	 
! Twt(1) 

         deltas_hat  = deltas_hat  + den_val*Twt_hat(1)
	 den_val_hat = den_val_hat + deltas*Twt_hat(1)
	 Twt_hat(1)  = Twt_hat(1) 	 
	 
	 
	 den_val_hat = den_val_hat + &
	               deltas*h2o_val*TCG_hat(n,i,5)
         h2o_val_hat = h2o_val_hat + &
	               den_val*deltas*TCG_hat(n,i,5)
	 deltas_hat =  deltas_hat + &
	               den_val*h2o_val*TCG_hat(n,i,5)	         		         
	 TCG_hat(n,i,5) = TCG_hat(n,i,5)
	  	 
   
         den_val_hat = den_val_hat + &
	               T_val*deltas*mix_val*TCG_hat(n,i,4)
	 T_val_hat   = T_val_hat + &
	               den_val*deltas*mix_val*TCG_hat(n,i,4)
	 mix_val_hat = mix_val_hat + &
	               den_val*T_val*deltas*TCG_hat(n,i,4)		       
         deltas_hat  = deltas_hat + &
	               den_val*T_val*mix_val*TCG_hat(n,i,4)
	 TCG_hat(n,i,4) = TCG_hat(n,i,4)               		         				 
 


	 den_val_hat = den_val_hat + &
	               T_val*deltas*o3_val*TCG_hat(n,i,3)
	 T_val_hat = T_val_hat + &
	 	    den_val*deltas*o3_val*TCG_hat(n,i,3)
	 o3_val_hat = o3_val_hat + &
	 	      den_val*T_val*deltas*TCG_hat(n,i,3)
	 deltas_hat = deltas_hat + &
	              den_val*T_val*o3_val*TCG_hat(n,i,3)
	 TCG_hat(n,i,3) = TCG_hat(n,i,3)	        	       		    
			    

	 den_val_hat = den_val_hat + &
	               T_val*deltas*h2o_val*TCG_hat(n,i,2)
	 T_val_hat = T_val_hat + &
	            den_val*deltas*h2o_val*TCG_hat(n,i,2)
         h2o_val_hat = h2o_val_hat + &
	               den_val*T_val*deltas*TCG_hat(n,i,2)		     	       
 	 deltas_hat = deltas_hat + &
	              den_val*T_val*h2o_val*TCG_hat(n,i,2)
	 TCG_hat(n,i,2) = TCG_hat(n,i,2)	       	      		    
			    

	 
	 den_val_hat = den_val_hat + &
	               T_val*deltas*TCG_hat(n,i,1)		       
	 T_val_hat = T_val_hat + &
	            den_val*deltas*TCG_hat(n,i,1)
	 deltas_hat = deltas_hat + &
	              den_val*T_val*TCG_hat(n,i,1)
	 TCG_hat(n,i,1)=TCG_hat(n,i,1) 	      


         h2o_hat(i) = h2o_hat(i) + &
	              mix_val*wt1/(h2o(i)+o3(i))*mix_val_hat
	 o3_hat(i) = o3_hat(i) + & 
	 	     mix_val*wt1/(h2o(i)+o3(i))*mix_val_hat 
	 h2o_hat(i+1) = h2o_hat(i+1) + &
	              mix_val*wt2/(h2o(i+1)+o3(i+1))*mix_val_hat   	      
         o3_hat(i+1) = o3_hat(i+1) + &
	               mix_val*wt2/(h2o(i+1)+o3(i+1))*mix_val_hat
         wt1_hat = wt1_hat + &
	           mix_val*LOG(h2o(i)+o3(i))*mix_val_hat
         wt2_hat = wt2_hat + &
	           mix_val*LOG(h2o(i+1)+o3(i+1))*mix_val_hat
	 mix_val_hat = 0.0_jprb	   		   

	 
	 h2o_hat(i) = h2o_hat(i) + &
	              h2o_val*wt1/h2o(i)*h2o_val_hat
	 h2o_hat(i+1) = h2o_hat(i+1) + &
	                h2o_val*wt2/h2o(i+1)*h2o_val_hat
	 wt1_hat = wt1_hat + &
	           h2o_val*LOG(h2o(i))*h2o_val_hat
	 wt2_hat = wt2_hat + &
	           h2o_val*LOG(h2o(i+1))*h2o_val_hat	   
	 h2o_val_hat = 0.0_jprb			      
	  	       
	 
	 o3_hat(i) = o3_hat(i) + &
	             o3_val*wt1/o3(i)*o3_val_hat
	 o3_hat(i+1) = o3_hat(i+1) + &
	               o3_val*wt2/o3(i+1)*o3_val_hat	     
	 wt1_hat = wt1_hat + &
	           o3_val*LOG(o3(i))*o3_val_hat
	 wt2_hat = wt2_hat + &
	           o3_val*LOG(o3(i+1))*o3_val_hat
	 o3_val_hat = 0.0_jprb	   	   
	 
! T_val	 
	 
	 temp_hat(i)   = temp_hat(i) + wt1*T_val_hat
	 temp_hat(i+1) = temp_hat(i+1) + wt2*T_val_hat 
	 wt1_hat = wt1_hat + temp(i)*T_val_hat
	 wt2_hat = wt2_hat + temp(i+1)*T_val_hat              
	 T_val_hat = 0.0_jprb
	 
! den_val
	
  	 lndn_hat(i) = lndn_hat(i) + &
	              den_val*wt1*den_val_hat
	 lndn_hat(i+1) = lndn_hat(i+1) + &
	                den_val*wt2*den_val_hat
	 wt1_hat = wt1_hat + &
	          den_val*lndn(i)*den_val_hat
	 wt2_hat = wt2_hat + &
	          den_val*lndn(i+1)*den_val_hat
	 den_val_hat = 0.0_jprb	  	  			      
	
!
! for interpolation of density, Temp,O3,H20 and mixture
! 

         wt1_hat = wt1_hat - wt2_hat 
         wt2_hat = 0.0_jprb
     

	 nr_up_hat  = nr_up_hat + &
	             (1.0_jprb-wt1)/(nr_up-nr_low)*wt1_hat
	 nr_low_hat = nr_low_hat + &
	             wt1/(nr_up-nr_low)*wt1_hat 
         xmid_hat = xmid_hat - wt1_hat/(nr_up-nr_low)		     
	 wt1_hat = 0.0_jprb	      		     


         dalpha_hat = dalpha_hat + deltas_hat
	 dthi_hat = dthi_hat - deltas_hat
	 deltas_hat = 0.0_jprb

	
	 aconst_hat = aconst_hat + EXP(-tmid*tmid)*dt*dalpha_hat
	 tmid_hat = tmid_hat - &
	           2.0_jprb*dt*aconst*EXP(-tmid*tmid)*tmid*dalpha_hat
	 dt_hat = dt_hat + &
	         aconst*EXP(-tmid*tmid)*dalpha_hat
         dalpha_hat = 0.0_jprb		 

		 	   
         tup_hat  = tup_hat + dt_hat
	 tlow_hat = tlow_hat - dt_hat
	 dt_hat = 0.0_jprb  
	
	
         tup_hat  = tup_hat + 0.5_jprb*tmid_hat
	 tlow_hat = tlow_hat + 0.5_jprb*tmid_hat
	 tmid_hat = 0.0_jprb 


         IF (i == ibot .AND. m==1) THEN
	 
	     tlow_hat = 0.0_jprb
	 
	 ELSE
	 
	    kval_hat(i) = kval_hat(i) + &
	               0.5_jprb*(xlow-a(n))/tlow*tlow_hat
	    xlow_hat    = xlow_hat + &
	               0.5_jprb*kval(i)/tlow*tlow_hat
		       
            a_hat(n)    = a_hat(n) - & 
	    		  0.5_jprb*kval(i)/tlow*tlow_hat  
			    			       		       
	    tlow_hat  = 0.0_jprb	       	       
	 
	 ENDIF 
	 
 	  
         kval_hat(i) = kval_hat(i) + &
	               0.5_jprb*(xup-a(n))/tup*tup_hat
	 xup_hat    = xup_hat + &
	               0.5_jprb*kval(i)/tup*tup_hat	
	 
	 a_hat(n) = a_hat(n) - &
	            0.5_jprb*kval(i)/tup*tup_hat    	       
		       		       	       
	 tup_hat  = 0.0_jprb	       	       
            
         
	 thi_up_hat = thi_up_hat + dthi_hat
	 thi_low_hat = thi_low_hat - dthi_hat
	 dthi_hat = 0.0_jprb
	  
	 
         IF (i == ibot .AND. m==1) THEN
	 
	     thi_low_hat = 0.0_jprb
	     
	 ELSE    
	 
             xlow_hat = xlow_hat - &
	     a(n)/(xlow*SQRT(xlow**2-a(n)**2))*thi_low_hat
	     
	     a_hat(n) = a_hat(n) + &
	     thi_low_hat/SQRT(xlow**2-a(n)**2)
	     
             thi_low_hat = 0.0_jprb
	    	 
	 
	 ENDIF    

	 xup_hat = xup_hat - &
	           a(n)/(xup*SQRT(xup**2-a(n)**2))*thi_up_hat
		   
	 a_hat(n) = a_hat(n) + &
	            thi_up_hat/SQRT(xup**2-a(n)**2)   	   
		   
	 thi_up_hat = 0.0_jprb



	 nr_low_hat = nr_low_hat + xmid_hat
	 dx_hat = dx_hat + (REAL(m, KIND(dx_hat))-0.5_jprb)*xmid_hat
	 xmid_hat = 0.0_jprb
	 
         nr_low_hat = nr_low_hat + xlow_hat
	 dx_hat = dx_hat + REAL(m-1, KIND(dx_hat))* xlow_hat
	 xlow_hat = 0.0_jprb


         nr_low_hat = nr_low_hat + xup_hat
         dx_hat = dx_hat + REAL(m, KIND(dx_hat))*xup_hat
	 xup_hat = 0.0_jprb 
     
      ENDDO
     
      ref_low_hat = ref_low_hat + &
                    aconst/MAX(ref_low,1.0E-10_jprb)*aconst_hat		    
      kval_hat(i) = kval_hat(i) + &
                aconst*(0.5_jprb/kval(i) + nr_Low -a(n))*aconst_hat		     
      nr_low_hat = nr_low_hat + aconst*kval(i)*aconst_hat
      
      a_hat(n) = a_hat(n) + aconst*(0.5_jprb/a(n) - kval(i))*aconst_hat
            
      aconst_hat = 0.0_jprb  

 
      nr_up_hat  = nr_up_hat + dx_hat/REAL(msplit, KIND(nr_up_hat))
      nr_low_hat = nr_low_hat - dx_hat/REAL(msplit, KIND(nr_low_hat))  
      dx_hat = 0.0_jprb

      nr_hat(i+1) = nr_hat(i+1) + nr_up_hat
      nr_up_hat = 0.0_jprb


      TCG_hat(n,i,:)=0.0_jprb
      Twt_hat(:) = 0.0_jprb
 

      ENDIF  !  Curtis-Godson bit 
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!
! forward bit of ray path calculation
!  
         
      tup = SQRT(kval(i)*(nr(i+1)-a(n)))
            
      tlow = 0.0_jprb  

      IF (i > ibot) THEN
      
          tlow = SQRT(kval(i)*(nr(i)  -a(n)))
          
      ENDIF 
	  
	       		
      diff_erf = rtlimb_erf(tup) - rtlimb_erf(tlow)  				

      dalpha   =  &
               + Root_halfPIa * SQRT(kval(i)) & 
               * ref_low*EXP(kval(i)*(nr_low-a(n)))*diff_erf 
      
      thi_up=  ASIN(a(n)/nr(i+1)) 
           
      thi_low = ASIN(a(n)/nr_low)
      
      dthi = thi_up - thi_low
      
! angle
           
      dtheta(n,i) = dalpha - dthi
      
! Average radius value    
 
 
      IF (i == ibot) THEN 
      
         rad = 0.5_jprb*(radius(i+1) + a(n)/(1.0_jprb+ref_low)) 
	 
      ELSE
       
         rad = 0.5_jprb*(radius(i) + radius(i+1))
	 	 
      ENDIF	 

! average sinthi value
      
      
      
      sinthi = 0.5_jprb*a(n)*(1.0_jprb/nr(i+1)+1.0_jprb/nr_low)
            
      rad_hat = rad_hat + dtheta(n,i)/sinthi*ds_hat(n,i)
      sinthi_hat = sinthi_hat - &
                   rad/sinthi**2 * dtheta(n,i)*ds_hat(n,i)
      dtheta_hat(n,i) = dtheta_hat(n,i) + &
                   rad/sinthi*ds_hat(n,i) 
      ds_hat(n,i) = 0.0_jprb
      
      
      
      nr_hat(i+1) = nr_hat(i+1) - &
                    0.5_jprb*a(n)/nr(i+1)**2*sinthi_hat
      nr_low_hat  = nr_low_hat - &
                    0.5_jprb*a(n)/nr_low**2*sinthi_hat
      a_hat(n) = a_hat(n) + sinthi/a(n)*sinthi_hat		   
      sinthi_hat = 0.0_jprb		    		     


! Average radius value    
 
 
      IF (i == ibot) THEN 
		     
         radius_hat(i+1)=radius_hat(i+1)+0.5_jprb*rad_hat
	 ref_low_hat = ref_low_hat - &
	               0.5_jprb*a(n)/(1.0_jprb+ref_low)**2*rad_hat
	 a_hat(n) = a_hat(n) + 0.5_jprb*rad_hat/(1.0_jprb+ref_low)	       		        
	 rad_hat = 0.0_jprb 		     
		     
      
      ELSE
         
	 radius_hat(i) = radius_hat(i) + 0.5_jprb*rad_hat
	 radius_hat(i+1) = radius_hat(i+1) + 0.5_jprb*rad_hat
	 rad_hat = 0.0_jprb
	 
	 
      ENDIF	 

      dalpha_hat = dalpha_hat + dtheta_hat(n,i)
      dthi_hat = dthi_hat - dtheta_hat(n,i)
      dtheta_hat(n,i) = 0.0_jprb    
      
      thi_up_hat = thi_up_hat + dthi_hat
      thi_low_hat = thi_low_hat - dthi_hat 
      dthi_hat = 0.0_jprb


      IF (i==ibot) THEN
      
         thi_low_hat = 0.0_jprb
	 
      ELSE
      
	 nr_low_hat = nr_low_hat - &
	 a(n)/(nr_low*SQRT(nr_low**2 - a(n)**2))*thi_low_hat

	 a_hat(n) = a_hat(n) + thi_low_hat/SQRT(nr_low**2 - a(n)**2) 
	 
	 thi_low_hat = 0.0_jprb
	
			   
      ENDIF 

      nr_hat(i+1) = nr_hat(i+1) - &
      a(n)/(nr(i+1)*SQRT(nr(i+1)**2 - a(n)**2))*thi_up_hat    
      
      a_hat(n) = a_hat(n) + thi_up_hat/SQRT(nr(i+1)**2 - a(n)**2)
      
      thi_up_hat = 0.0_jprb


! taken from the bending angle code


      ref_low_hat = &
      ref_low_hat + dalpha/MAX(1.0E-10_jprb,ref_low)*dalpha_hat
      
      diff_erf_hat = &
      diff_erf_hat + dalpha/MAX(1.0E-10_jprb,diff_erf)*dalpha_hat

      nr_low_hat = &
      nr_low_hat + dalpha*kval(i)*dalpha_hat
      
      kval_hat(i) = &
      kval_hat(i) + dalpha*(nr_low-a(n) + 0.5_jprb/kval(i))*dalpha_hat
      
      
      a_hat(n) = a_hat(n) - dalpha * kval(i)*dalpha_hat
      
      Root_halfpia_hat = root_halfpia_hat + &
                         dalpha/root_halfpia * dalpha_hat                              
      dalpha_hat = 0.0_jprb



      tup_hat = &
      tup_hat + 2.0_jprb/SQRT(pi)*EXP(-tup**2)*diff_erf_hat
      
       
      tlow_hat = &
      tlow_hat - 2.0_jprb/SQRT(pi)*EXP(-tlow**2)*diff_erf_hat
  
      diff_erf_hat = 0.0_jprb
   
      IF (i > ibot) THEN
          
          kval_hat(i) = &
	  kval_hat(i) + 0.5_jprb*(nr(i)-a(n))/tlow*tlow_hat

	  nr_hat(i) = &
	  nr_hat(i) + 0.5_jprb*kval(i)/tlow*tlow_hat	
	  
	  a_hat(n) = a_hat(n) - 0.5_jprb*kval(i)/tlow*tlow_hat 
	  	       

	  tlow_hat = 0.0_jprb 
		       		             
      ENDIF 
   
      tlow_hat = 0.0_jprb

      kval_hat(i) = &
      kval_hat(i) + 0.5_jprb*(nr(i+1)-a(n))/tup*tup_hat
      
      nr_hat(i+1) = &
      nr_hat(i+1) + 0.5_jprb*kval(i)/tup*tup_hat
      
      a_hat(n) = a_hat(n) - 0.5_jprb*kval(i)/tup*tup_hat
      tup_hat = 0.0_jprb
 
      

      IF ( i == ibot) THEN 
      
	 
	 refrac_hat(i) = &
	 refrac_hat(i) + ref_low/refrac(i) * ref_low_hat
	 
	 kval_hat(i) = &
	 kval_hat(i) - ref_low*(a(n)-nr(i))*ref_low_hat
	 	  
	 nr_hat(i) = &
	 nr_hat(i) + ref_low*kval(i)*ref_low_hat
	 	 
	 a_hat(n)= a_hat(n) - ref_low*kval(i)*ref_low_hat
	 ref_low_hat = 0.0_jprb
	 
	 
	 a_hat(n) = a_hat(n) + nr_low_hat	 
         nr_low_hat = 0.0_jprb

	  
      ELSE 
      
	 refrac_hat(i) = refrac_hat(i) + ref_low_hat
	 
	 ref_low_hat = 0.0_jprb
	 
	 nr_hat(i) = nr_hat(i) + nr_low_hat
	 
	 nr_low_hat = 0.0_jprb
	 
	 
      ENDIF


   ENDDO
    
    
   a_hat(n) = a_hat(n) + &
   0.5_jprb*root_halfpia/a(n)*root_halfpia_hat 
    
   root_halfpia_hat = 0.0_jprb 
    

ENDDO


! kval adjoint

DO i=nlev-1,jbot,-1
   
   IF (kval(i) > 1.0E-6_jprb) THEN
   
      nr_hat(i) = nr_hat(i) + &
      kval(i)/MAX(1.0_jprb,(nr(i+1)-nr(i)))*kval_hat(i) 

      nr_hat(i+1) = nr_hat(i+1) - &
      kval(i)/MAX(1.0_jprb,(nr(i+1)-nr(i)))*kval_hat(i) 

      refrac_hat(i) = refrac_hat(i) + &
      kval_hat(i)/(refrac(i)*MAX(1.0_jprb,(nr(i+1)-nr(i))))   
   
      refrac_hat(i+1) = refrac_hat(i+1) - &
      kval_hat(i)/(refrac(i+1)*MAX(1.0_jprb,(nr(i+1)-nr(i))))
   
   ENDIF 
   
   kval_hat(i) = 0.0_jprb


ENDDO

kval_hat(:)=0.0_jprb
TCG_hat(:,:,:) = 0.0_jprb

If (lhook) Call dr_hook('RTLIMB_CALC_PATHCG_AD',1,zhook_handle)

RETURN

          
END SUBROUTINE rtlimb_calc_pathCG_AD
