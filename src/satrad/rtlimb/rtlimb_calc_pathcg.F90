!**************************************************************
! calculate the bending angle "alpha" for impact parameters a

SUBROUTINE rtlimb_calc_pathCG(nobs,   & ! no.of observations
                       nlev,   & ! no. of vertical levels
		       msplit, & ! for splitting the layer 
                       a,      & ! impact parameter values
   		       refrac, & ! refractivity
		       radius, & ! radius values
		       nr,     & ! nr product
		       temp,   & ! temperature on pressure levs
		       h2o,    & ! water vapour
		       o3,     & ! ozone
		       lndn,   & ! log of density
		       ds,     & ! partial path length along rays
		       dtheta, & ! angle in plane tan point theta = 0.0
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

#include "rtlimb_erf.h"

!
! subroutine args. 
!

Integer(Kind=jpim), INTENT(IN)  :: nobs           ! size of ob. vector
Integer(Kind=jpim), INTENT(IN)  :: nlev           ! no. of refractivity levels
Integer(Kind=jpim), INTENT(IN)  :: msplit         ! split a layer into "msplit" sections
Real(Kind=jprb),    INTENT(IN)  :: a(nobs)        ! impact parameter
Real(Kind=jprb),    INTENT(IN)  :: refrac(nlev)   ! refractivity values on levels
Real(Kind=jprb),    INTENT(IN)  :: radius(nlev)   ! radius values
Real(Kind=jprb),    INTENT(IN)  :: nr(nlev)       ! index * radius product
Real(Kind=jprb),    INTENT(IN)  :: temp(nlev)
Real(Kind=jprb),    INTENT(IN)  :: h2o(nlev)
Real(Kind=jprb),    INTENT(IN)  :: o3(nlev)
Real(Kind=jprb),    INTENT(IN)  :: lndn(nlev)
Real(Kind=jprb),    INTENT(OUT) :: ds(nobs,nlev-1)   ! path length
Real(Kind=jprb),    INTENT(OUT) :: dtheta(nobs,nlev-1) ! angle 
Real(Kind=jprb),    INTENT(OUT) :: TCG(nobs,nlev-1,5) ! Curtis-Godson temps 
		       
!
! local variables
!

Integer(Kind=jpim) :: i,n,m,ibot,jbot
Real(Kind=jprb)    :: kval(nlev-1)
Real(Kind=jprb)    :: root_halfpia
Real(Kind=jprb)    :: ref_low
Real(Kind=jprb)    :: nr_low,nr_up
Real(Kind=jprb)    :: tup,tlow,tmid,dt
Real(Kind=jprb)    :: diff_erf
Real(Kind=jprb)    :: dalpha
Real(Kind=jprb)    :: dthi,thi_up,thi_low
Real(Kind=jprb)    :: rad
Real(Kind=jprb)    :: sinthi
Real(Kind=jprb)    :: xup,xlow,xmid,dx
Real(Kind=jprb)    :: wt1,wt2
Real(Kind=jprb)    :: t_val,den_val,h2o_val,o3_val, mix_val
Real(Kind=jprb)    :: deltas,stot,Twt(5)
Real(Kind=jprb)    :: aconst

Real(Kind=jprb)    :: zhook_handle

!==========================================

If (lhook) Call dr_hook('RTLIMB_CALC_PATHCG',0,zhook_handle)

!
! set the curtis-godson temps to missing
!

TCG(:,:,:)=badval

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


DO n=1,nobs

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

   DO i = ibot, nlev-1
   
      IF ( i == ibot) THEN 
      
         ref_low = refrac(ibot)*EXP(-kval(ibot)*(a(n)-nr(ibot)))
	 nr_low = a(n)
	  
      ELSE 
      
         ref_low = refrac(i) 
	 nr_low  = nr(i) 
	 
      ENDIF

!
! limits used in the error function
!  
         
      tup = SQRT(kval(i)*(nr(i+1)-a(n)))
      tlow = 0.0_jprb                         

      IF (i > ibot) tlow = SQRT(kval(i)*(nr(i)  -a(n)))
               		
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

      ds(n,i) = rad/sinthi * dtheta(n,i)
      
      
      IF (msplit <= 1) CYCLE

! calculate the Curtis-Godson temps -initialise variables
      
      Twt(:) = 0.0_jprb
      stot = 0.0_jprb
      TCG(n,i,:)=0.0_jprb
      xlow= nr_low
      xup = xlow
      nr_up = nr(i+1)
      dx = (nr_up-nr_low)/REAL(msplit, KIND(dx))
      aconst = SQRT(2.0_jprb*a(n)*kval(i))*ref_low*EXP(kval(i)*(nr_low-a(n))) 
!
! main calculation 
!          
      DO m=1,msplit
      
         xup    = nr_low + REAL(m, KIND(xup))*dx  ! better than "xup = xlow + dx" which suffers from round-off error 
	 xmid   = nr_low + (REAL(m, KIND(xmid))-0.5_jprb)*dx
	 	 	 
	 thi_up = ASIN(a(n)/xup)
	 dthi   = thi_up - thi_low  
	 
         tup = SQRT(kval(i)*(xup-a(n)))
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
! for linear interpolation of density, Temp,O3,H20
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
!         o3_val  =     wt1*o3(i)   + wt2*o3(i+1)
!         h2o_val =     wt1*h2o(i)  + wt2*h2o(i+1)

!
! Curtis-Godson temps.
!         
	 TCG(n,i,1) = TCG(n,i,1) + den_val*T_val*deltas
	 TCG(n,i,2) = TCG(n,i,2) + den_val*T_val*deltas*h2o_val
	 TCG(n,i,3) = TCG(n,i,3) + den_val*T_val*deltas*o3_val
	 TCG(n,i,4) = TCG(n,i,4) + den_val*T_val*deltas*mix_val
! H2O
	 TCG(n,i,5) = TCG(n,i,5) + den_val*deltas*h2o_val
!
! for normalising the CG weighted temperatures
!
         Twt(1) = Twt(1) + den_val*deltas
	 Twt(2) = Twt(2) + den_val*deltas*h2o_val
	 Twt(3) = Twt(3) + den_val*deltas*o3_val
	 Twt(4) = Twt(4) + den_val*deltas*mix_val
         Twt(5) = Twt(5) + den_val*deltas
!
! for next evaluation
!          
	 thi_low = thi_up
         xlow = xup
         tlow = tup
      
      ENDDO
!
! normalise with total path in layer
!     
      DO m=1,5 
      
         TCG(n,i,m) = TCG(n,i,m)/Twt(m)	
	 
      ENDDO	    

!   write (6,*) i,ds(n,i)-rad*stot/sinthi 
      	  	  
   ENDDO
  
  

ENDDO

If (lhook) Call dr_hook('RTLIMB_CALC_PATHCG',1,zhook_handle)

RETURN
          
END SUBROUTINE rtlimb_calc_pathCG
