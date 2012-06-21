!********************************************************
SUBROUTINE rtlimb_calc_pathCG_TL(nobs,    & ! no.of observations
                       nlev,       & ! no. of vertical levels
		       msplit,     & ! for splitting the layer 
                       a,          & ! impact parameter values
                       a_prime,    & !
   		       refrac,     & ! refractivity
		       refrac_prime, &
		       radius,     & ! radius values
		       radius_prime, &
		       nr,         & ! nr product
		       nr_prime,   &
		       temp,       & ! temperature on pressure levs
		       temp_prime, &
		       h2o,        & ! water vapour
		       h2o_prime,  &
		       o3,         & ! ozone
		       o3_prime,   &
		       lndn,       & ! log of density
		       lndn_prime, &
		       ds_prime,   & ! partial path length along rays
		       dtheta_prime, & ! angle in plane tan point theta = 0.0
		       TCG_prime)    ! Curtis-Godson temps. 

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

Integer(Kind=jpim), INTENT(IN)  :: nobs          ! size of ob. vector
Integer(Kind=jpim), INTENT(IN)  :: nlev          ! no. of refractivity levels
Integer(Kind=jpim), INTENT(IN)  :: msplit        ! split a layer into "msplit" sections
Real(Kind=jprb),    INTENT(IN)  :: a(nobs)       ! impact parameter
Real(Kind=jprb),    INTENT(IN)  :: a_prime(nobs) ! 
Real(Kind=jprb),    INTENT(IN)  :: refrac(nlev)  ! refractivity values on levels
Real(Kind=jprb),    INTENT(IN)  :: refrac_prime(nlev)! refractivity values on levels
Real(Kind=jprb),    INTENT(IN)  :: radius(nlev)      ! radius values
Real(Kind=jprb),    INTENT(IN)  :: radius_prime(nlev)! radius values
Real(Kind=jprb),    INTENT(IN)  :: nr(nlev)          ! index * radius product
Real(Kind=jprb),    INTENT(IN)  :: nr_prime(nlev)    ! index * radius product
Real(Kind=jprb),    INTENT(IN)  :: temp(nlev)
Real(Kind=jprb),    INTENT(IN)  :: temp_prime(nlev)
Real(Kind=jprb),    INTENT(IN)  :: h2o(nlev)
Real(Kind=jprb),    INTENT(IN)  :: h2o_prime(nlev)
Real(Kind=jprb),    INTENT(IN)  :: o3(nlev)
Real(Kind=jprb),    INTENT(IN)  :: o3_prime(nlev)
Real(Kind=jprb),    INTENT(IN)  :: lndn(nlev)
Real(Kind=jprb),    INTENT(IN)  :: lndn_prime(nlev)
Real(Kind=jprb),    INTENT(OUT) :: ds_prime(nobs,nlev-1)    ! path length
Real(Kind=jprb),    INTENT(OUT) :: dtheta_prime(nobs,nlev-1)
Real(Kind=jprb),    INTENT(OUT) :: TCG_prime(nobs,nlev-1,5) ! Curtis-Godson temps 
		       
!
! local variables
!

Integer(Kind=jpim) :: i,n,m,ibot,jbot
Real(Kind=jprb)    :: kval(nlev-1)
Real(Kind=jprb)    :: kval_prime(nlev-1)
Real(Kind=jprb)    :: root_halfpia
Real(Kind=jprb)    :: root_halfpia_prime
Real(Kind=jprb)    :: ref_low
Real(Kind=jprb)    :: ref_low_prime
Real(Kind=jprb)    :: nr_low,nr_up
Real(Kind=jprb)    :: nr_low_prime,nr_up_prime
Real(Kind=jprb)    :: tup,tlow,tmid,dt
Real(Kind=jprb)    :: tup_prime,tlow_prime,tmid_prime,dt_prime
Real(Kind=jprb)    :: diff_erf
Real(Kind=jprb)    :: diff_erf_prime
Real(Kind=jprb)    :: dalpha
Real(Kind=jprb)    :: dalpha_prime
Real(Kind=jprb)    :: dthi,thi_up,thi_low
Real(Kind=jprb)    :: dthi_prime,thi_up_prime,thi_low_prime
Real(Kind=jprb)    :: rad
Real(Kind=jprb)    :: rad_prime
Real(Kind=jprb)    :: sinthi
Real(Kind=jprb)    :: sinthi_prime
Real(Kind=jprb)    :: xup,xlow,xmid,dx
Real(Kind=jprb)    :: xup_prime,xlow_prime,xmid_prime,dx_prime
Real(Kind=jprb)    :: wt1,wt2
Real(Kind=jprb)    :: wt1_prime,wt2_prime
Real(Kind=jprb)    :: t_val,den_val,h2o_val,o3_val, mix_val
Real(Kind=jprb)    :: t_val_prime,den_val_prime,h2o_val_prime,o3_val_prime,mix_val_prime
Real(Kind=jprb)    :: deltas,stot,Twt(5)
Real(Kind=jprb)    :: deltas_prime,stot_prime,Twt_prime(5)
Real(Kind=jprb)    :: aconst
Real(Kind=jprb)    :: aconst_prime
Real(Kind=jprb)    :: dtheta(nobs,nlev-1) ! angle 
Real(Kind=jprb)    :: TCG(nobs,nlev-1,5) ! Curtis-Godson temps 
Real(Kind=jprb)    :: ds(nobs,nlev-1)

Real(Kind=jprb)    :: zhook_handle

!========================================================

If (lhook) Call dr_hook('RTLIMB_CALC_PATHCG_TL',0,zhook_handle)

!
! set the curtis-godson temps to missing
!

TCG(:,:,:)=badval
TCG_prime(:,:,:)=0.0_jprb

jbot = 1

DO

  IF ((refrac(jbot) > 0.0_jprb .AND. nr(jbot) > 0.0_jprb) .Or. jbot >= nlev) EXIT
  
  jbot = jbot + 1

ENDDO


!
! calculate the exponential decay rate between levels
!

kval_prime(:)=0.0_jprb

DO i=jbot,nlev-1

   kval(i) = LOG(refrac(i)/refrac(i+1)) / &
   MAX(1.0_jprb,(nr(i+1)-nr(i)))
   kval(i) = MAX(1.0E-6_jprb,kval(i))
   
   IF (kval(i) > 1.0E-6_jprb) &
   kval_prime(i) = ((kval(i)*(nr_prime(i)-nr_prime(i+1))) + &
                   (refrac_prime(i)/refrac(i)-              &
		    refrac_prime(i+1)/refrac(i+1)))/        &
                    MAX(1.0_jprb,(nr(i+1)-nr(i)))

   
   
ENDDO


!
! now calculate the path length and angle
!

ds(:,:)     = 0.0_jprb
ds_prime(:,:) = 0.0_jprb

dtheta(:,:) = 0.0_jprb


DO n=1,nobs

   IF (a(n) < nr(jbot) .OR. a(n) > nr(nlev)) CYCLE  

   Root_halfPIa = SQRT(0.5_jprb*pi*a(n))

   Root_halfPIa_prime = 0.5_jprb*Root_halfPIa/a(n)*a_prime(n)

   ibot = jbot

   DO 

      IF (a(n) < nr(ibot+1)) EXIT 

      ibot=ibot+1

   ENDDO
 
!
!  set bending angle value  
!   

   DO i = ibot, nlev-1
   
      IF ( i == ibot  ) THEN 
      
         ref_low = refrac(ibot)*EXP(-kval(ibot)*(a(n)-nr(ibot)))

	 ref_low_prime = ref_low*               &
	          (refrac_prime(i)/refrac(i) -  &
		   kval_prime(i)*(a(n)-nr(i)) + &
		   kval(i)*(nr_prime(i)-a_prime(n)))     ! new bit

	 nr_low = a(n)
	  
	 nr_low_prime = a_prime(n)
	  
      ELSE 
      
         ref_low = refrac(i)
	 
	 ref_low_prime = refrac_prime(i)
	  
	 nr_low  = nr(i) 
	 
	 nr_low_prime = nr_prime(i)
	 
	 
      ENDIF

!
! limits used in the error function
!  
         
      tup = SQRT(kval(i)*(nr(i+1)-a(n)))
      
      tup_prime = 0.5_jprb*(kval_prime(i)*(nr(i+1) -a(n)) + &
	          kval(i)*(nr_prime(i+1)-a_prime(n)))/tup   ! new bit

      
      tlow = 0.0_jprb  
      
      tlow_prime = 0.0_jprb
                             

      IF (i > ibot) THEN
      
          tlow = SQRT(kval(i)*(nr(i)  -a(n)))
          
	  tlow_prime = 0.5_jprb*(kval_prime(i)*(nr(i)-a(n)) + &
	               kval(i)*(nr_prime(i)-a_prime(n)))/tlow     

      ENDIF 
	  
	       		
      diff_erf = rtlimb_erf(tup) - rtlimb_erf(tlow)  				

      diff_erf_prime = 2.0_jprb/SQRT(pi)*(EXP(-tup**2)*tup_prime - &
                                     EXP(-tlow**2)*tlow_prime )	
		 	    
      dalpha   =  &
               + Root_halfPIa * SQRT(kval(i)) & 
               * ref_low*EXP(kval(i)*(nr_low-a(n)))*diff_erf 
      
      
      dalpha_prime = dalpha * (Root_halfPIa_prime/Root_halfPIa + &  
                     ref_low_prime/MAX(1.0E-10_jprb,ref_low) + &
                     diff_erf_prime/MAX(1.0E-10_jprb,diff_erf) + &
                     kval(i)*(nr_low_prime-a_prime(n)) + &
		     (nr_low-a(n) + 0.5_jprb/kval(i))* kval_prime(i))              

      
      
      thi_up=  ASIN(a(n)/nr(i+1)) 
      
      thi_up_prime = &
      a_prime(n)/SQRT(nr(i+1)**2 - a(n)**2) -  &                ! new line
      a(n)/(nr(i+1)*SQRT(nr(i+1)**2 - a(n)**2))*nr_prime(i+1)
    
      thi_low = ASIN(a(n)/nr_low)
      
      IF (i==ibot) THEN
      
         thi_low_prime = 0.0_jprb
	 
      ELSE
      
         thi_low_prime = &
	 a_prime(n)/SQRT(nr_low**2 - a(n)**2) - &                ! new line. 
	 a(n)/(nr_low*SQRT(nr_low**2 - a(n)**2))*nr_low_prime
			   
      ENDIF 
      
      dthi = thi_up - thi_low
      
      dthi_prime = thi_up_prime - thi_low_prime
      

! angle
           
      dtheta(n,i) = dalpha - dthi
      
      dtheta_prime(n,i) = dalpha_prime - dthi_prime
      
      
! Average radius value    
 
 
      IF (i == ibot) THEN 
      
         rad = 0.5_jprb*(radius(i+1) + a(n)/(1.0_jprb+ref_low)) 
	 
	 rad_prime = 0.5_jprb*(radius_prime(i+1) - &	             
	  &           a(n)/(1.0_jprb+ref_low)**2*ref_low_prime + &
	  &	     a_prime(n)/(1.0_jprb+ref_low))                   ! new line
      
      ELSE
       
         rad = 0.5_jprb*(radius(i) + radius(i+1))
	 	 
	 rad_prime = 0.5_jprb*(radius_prime(i) + radius_prime(i+1))
	 
      ENDIF	 

! average sinthi value
      
      
      
      sinthi = 0.5_jprb*a(n)*(1.0_jprb/nr(i+1)+1.0_jprb/nr_low)
      
      sinthi_prime = -0.5_jprb*a(n)*(nr_prime(i+1)/nr(i+1)**2 + &
                                nr_low_prime/nr_low**2) +  &
				sinthi/a(n)*a_prime(n)           ! new line
      

      ds(n,i) = rad/sinthi * dtheta(n,i)
      
      ds_prime(n,i) = dtheta(n,i)/sinthi*rad_prime - &
                      rad/sinthi**2 * dtheta(n,i) * sinthi_prime + &
		      rad/sinthi*dtheta_prime(n,i)
		      
           
      IF (msplit <= 1) CYCLE

! calculate the Curtis-Godson temps -initialise variables
      
      Twt(:) = 0.0_jprb
      
      Twt_prime(:) = 0.0_jprb
      
      stot = 0.0_jprb
      stot_prime = 0.0_jprb
      TCG(n,i,:)=0.0_jprb
      TCG_prime(n,i,:)=0.0_jprb
      
      
      nr_up = nr(i+1)
      nr_up_prime = nr_prime(i+1)
      
      
      dx = (nr_up-nr_low)/REAL(msplit, KIND(dx))      
      dx_prime = (nr_up_prime - nr_low_prime)/REAL(msplit, KIND(dx_prime))
      
      
      aconst = SQRT(2.0_jprb*a(n)*kval(i)) *ref_low * EXP(kval(i)*(nr_low-a(n)))

      aconst_prime = aconst *(ref_low_prime/MAX(ref_low,1.0E-18_jprb) + &
                             (0.5_jprb/kval(i) + nr_Low -a(n))*kval_prime(i) + &
			      kval(i)*(nr_low_prime-a_prime(n)) +  &
			      0.5_jprb/a(n)*a_prime(n))     
!
! main calculation 
!          
      DO m=1,msplit
      
         xup    = nr_low + REAL(m, KIND(xup))*dx  	
	 xup_prime = nr_low_prime + REAL(m, KIND(xup_prime))*dx_prime
	 
	 xlow   = nr_low + REAL(m-1, KIND(xlow))*dx
	 xlow_prime = nr_low_prime + REAL(m-1, KIND(xlow_prime))*dx_prime 
	 
	 	 
	 xmid   = nr_low + (REAL(m, KIND(xmid))-0.5_jprb)*dx	 
	 xmid_prime = nr_low_prime + (REAL(m, KIND(xmid_prime))-0.5_jprb)*dx_prime
	 	 	 	 
	 thi_up = ASIN(a(n)/xup)
	 thi_up_prime = a_prime(n)/SQRT(xup**2-a(n)**2) - &
	                a(n)/(xup*SQRT(xup**2-a(n)**2))*xup_prime

	 
	 thi_low = ASIN(a(n)/xlow)	 
	 IF (i == ibot .AND. m==1) THEN
	 
	     thi_low_prime = 0.0_jprb
	     
	 ELSE    
	 
	     thi_low_prime = &
	     a_prime(n)/SQRT(xlow**2-a(n)**2) -     &                ! new bit
	     a(n)/(xlow*SQRT(xlow**2-a(n)**2))*xlow_prime
	 
	 ENDIF    
	 
	 	 
	 dthi   = thi_up - thi_low  	 
	 dthi_prime = thi_up_prime - thi_low_prime
	 	   	 
         tup = SQRT(kval(i)*(xup-a(n)))
	 tup_prime = 0.5_jprb*(kval_prime(i)*(xup -a(n)) + &
	          kval(i)*(xup_prime-a_prime(n)))/tup                 ! new bit
	 
         IF (i == ibot .AND. m==1 ) THEN

            tlow = 0.0_jprb
            tlow_prime = 0.0_jprb

         ELSE

            tlow = SQRT(kval(i)*(xlow-a(n)))
	    tlow_prime = 0.5_jprb*(kval_prime(i)*(xlow -a(n)) + &
	           kval(i)*(xlow_prime-a_prime(n)))/tlow              ! new bit

         END IF

	 tmid = 0.5_jprb*(tup+tlow)	 
	 tmid_prime = 0.5_jprb*(tup_prime + tlow_prime)
	 
	 
	 dt  = tup - tlow	 
	 dt_prime = tup_prime - tlow_prime
	 
!
! the bending over the element of path 
!

         dalpha = aconst*EXP(-tmid*tmid)*dt
	 
	 dalpha_prime = EXP(-tmid*tmid)*(     &
	                dt*aconst_prime     - &
	                2.0_jprb*dt*aconst*tmid*tmid_prime + &
	                aconst*dt_prime)  
!
! element of path
!        
	 deltas = dalpha - dthi		 
	 deltas_prime = dalpha_prime - dthi_prime
	 
!
! total path
!	 	  
	 stot = stot + deltas
	 stot_prime = stot_prime + deltas_prime
	 
!
! for interpolation of density, Temp,O3,H20 and mixture
!      
         wt1 = (nr_up - xmid)/(nr_up-nr_low)

         wt1_prime =((1.0_jprb-wt1)*nr_up_prime - &
		    xmid_prime + wt1*nr_low_prime)/ &
		    (nr_up-nr_low)

	 wt2 = 1.0_jprb-wt1	 
	 wt2_prime = -1._jprb* wt1_prime
	 	 
!
! density,temp o3,h20 value at 'xmid'
!
 
	 den_val = EXP((wt1*lndn(i) + wt2*lndn(i+1)))
	 
	 den_val_prime = den_val* (&
	                 wt1*lndn_prime(i) + wt2*lndn_prime(i+1) + &
			 lndn(i)*wt1_prime + lndn(i+1)*wt2_prime)
		
        
         T_val   =     wt1*temp(i) + wt2*temp(i+1) 	 
	 T_val_prime = wt1*temp_prime(i) + wt1_prime*temp(i) + &
	               wt2*temp_prime(i+1) + wt2_prime*temp(i+1)
	 
	 
         o3_val  =  EXP(wt1*LOG(o3(i))   + wt2*LOG(o3(i+1)))
	 o3_val_prime = o3_val* &
	                (wt1/o3(i)*o3_prime(i) + &
	                wt2/o3(i+1)*o3_prime(i+1) + &
			LOG(o3(i))*wt1_prime + LOG(o3(i+1))*wt2_prime)
	 
         h2o_val =  EXP(wt1*LOG(h2o(i))  + wt2*LOG(h2o(i+1)))
	 
	 h2o_val_prime = h2o_val* &
	                (wt1/h2o(i)*h2o_prime(i) + wt2/h2o(i+1)*h2o_prime(i+1) + &
			LOG(h2o(i))*wt1_prime + LOG(h2o(i+1))*wt2_prime)
	 
	 
	 mix_val = EXP ( wt1*LOG(h2o(i)+o3(i)) + wt2*LOG(h2o(i+1)+o3(i+1)))
	 
	 mix_val_prime = mix_val* &
	                 (wt1/(h2o(i)+o3(i))*(h2o_prime(i)+o3_prime(i)) + &
			  wt2/(h2o(i+1)+o3(i+1))*(h2o_prime(i+1)+o3_prime(i+1)) + &
			  LOG(h2o(i)+o3(i))*wt1_prime + &
			  LOG(h2o(i+1)+o3(i+1))*wt2_prime) 	 
	 	 
!
! Curtis-Godson temps.
!         

	 TCG(n,i,1) = TCG(n,i,1) + den_val*T_val*deltas
	 
	 TCG_prime(n,i,1) = TCG_prime(n,i,1) + &
	                    T_val*deltas*den_val_prime + &
			    den_val*deltas*T_val_prime + &
			    den_val*T_val*deltas_prime 
	 
	 
	 TCG(n,i,2) = TCG(n,i,2) + den_val*T_val*deltas*h2o_val
	 
	 TCG_prime(n,i,2) = TCG_prime(n,i,2) + &
	                    T_val*deltas*h2o_val*den_val_prime + &
			    den_val*deltas*h2o_val*T_val_prime + &
			    den_val*T_val*deltas*h2o_val_prime + &
			    den_val*T_val*h2o_val*deltas_prime

	 
	 
	 TCG(n,i,3) = TCG(n,i,3) + den_val*T_val*deltas*o3_val
	 
         TCG_prime(n,i,3) = TCG_prime(n,i,3) + &
	                    T_val*deltas*o3_val*den_val_prime + &
			    den_val*deltas*o3_val*T_val_prime + &
			    den_val*T_val*deltas*o3_val_prime + &
			    den_val*T_val*o3_val*deltas_prime
 
	 	 
	 TCG(n,i,4) = TCG(n,i,4) + den_val*T_val*deltas*mix_val
	 
	 TCG_prime(n,i,4) = TCG_prime(n,i,4) + &
	                    T_val*deltas*mix_val*den_val_prime + &
			    den_val*deltas*mix_val*T_val_prime + &
			    den_val*T_val*deltas*mix_val_prime + &
			    den_val*T_val*mix_val*deltas_prime
 
	 TCG(n,i,5) = TCG(n,i,5) + den_val*deltas*h2o_val
	 
	 TCG_prime(n,i,5) = TCG_prime(n,i,5) + &
	                    deltas*h2o_val*den_val_prime + &
			    den_val*deltas*h2o_val_prime + &
			    den_val*h2o_val*deltas_prime
		 
!
! for normalising the CG weighted temperatures
!
         Twt(1) = Twt(1) + den_val*deltas
	 
	 Twt_prime(1) = Twt_prime(1) + &
	                den_val*deltas_prime + &
			deltas*den_val_prime
	 
	 
	 Twt(2) = Twt(2) + den_val*deltas*h2o_val
	 
	 Twt_prime(2) = Twt_prime(2) + &
	                den_val*deltas*h2o_val_prime + &
			den_val*h2o_val*deltas_prime + &
			h2o_val*deltas*den_val_prime
	 
	 
	 
	 Twt(3) = Twt(3) + den_val*deltas*o3_val
	 
	 Twt_prime(3) = Twt_prime(3) + & 
	                den_val*deltas*o3_val_prime + &
			den_val*o3_val*deltas_prime + &
			o3_val*deltas*den_val_prime  
	 
	 
	 Twt(4) = Twt(4) + den_val*deltas*mix_val

         Twt_prime(4) = Twt_prime(4) + &
	                den_val*deltas*mix_val_prime + &
			den_val*mix_val*deltas_prime + &
			mix_val*deltas*den_val_prime

         Twt(5) = Twt(5) + den_val*deltas
	 
	 Twt_prime(5) = Twt_prime(5) + &
	                den_val*deltas_prime + &
			deltas*den_val_prime
      
      ENDDO
!
! normalise with total path in layer
!     
      DO m=1,5 
      
         TCG(n,i,m) = TCG(n,i,m)/Twt(m)
	 
	 TCG_prime(n,i,m) = TCG_prime(n,i,m)/Twt(m) - &
	 TCG(n,i,m)/Twt(m)*Twt_prime(m)
	 
	 
      ENDDO	    

   ENDDO
  
  

ENDDO

If (lhook) Call dr_hook('RTLIMB_CALC_PATHCG_TL',1,zhook_handle)

RETURN

          
END SUBROUTINE rtlimb_calc_pathCG_TL
