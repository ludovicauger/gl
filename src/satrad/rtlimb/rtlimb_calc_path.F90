!**************************************************************
! calculate the bending angle "alpha" for impact parameters a

SUBROUTINE rtlimb_calc_path(nobs,   & ! no.of observations
                     nlev,   & ! no. of vertical levels
                     a,      & ! impact parameter values
   		     refrac, & ! refractivity
		     radius, & ! radius values
		     nr,     & ! nr product
		     ds,     & ! partial path length along rays
		     dtheta)   ! angle in plane tan point theta = 0.0
		   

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

USE rtlimb_const, Only  : &
      pi

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook


IMPLICIT NONE

#include "rtlimb_erf.h"

!
! subroutine args. 
!

Integer(Kind=jpim), INTENT(IN)  :: nobs           ! size of ob. vector
Integer(Kind=jpim), INTENT(IN)  :: nlev           ! no. of refractivity levels
Real(Kind=jprb),    INTENT(IN)  :: a(nobs)        ! impact parameter
Real(Kind=jprb),    INTENT(IN)  :: refrac(nlev)   ! refractivity values on levels
Real(Kind=jprb),    INTENT(IN)  :: radius(nlev)   ! radius values
Real(Kind=jprb),    INTENT(IN)  :: nr(nlev)       ! index * radius product
Real(Kind=jprb),    INTENT(OUT) :: ds(nobs,nlev-1)   ! path length
Real(Kind=jprb),    INTENT(OUT) :: dtheta(nobs,nlev-1) ! angle 
		       
!
! local variables
!

Integer(Kind=jpim) :: i,n,ibot,jbot
Real(Kind=jprb)    :: kval(nlev-1)
Real(Kind=jprb)    :: root_halfpia
Real(Kind=jprb)    :: ref_low
Real(Kind=jprb)    :: nr_low
Real(Kind=jprb)    :: tup,tlow
Real(Kind=jprb)    :: diff_erf
Real(Kind=jprb)    :: dalpha
Real(Kind=jprb)    :: dthi,thi_up,thi_low
Real(Kind=jprb)    :: rad
Real(Kind=jprb)    :: sinthi

Real(Kind=jprb)    :: zhook_handle

!=================================================

If (lhook) Call dr_hook('RTLIMB_CALC_PATH',0,zhook_handle)

jbot = 1

DO

  IF (refrac(jbot) > 0.0_jprb .AND. nr(jbot) > 0.0_jprb) EXIT
  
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
            
      	  	  
   ENDDO
  
   


ENDDO

If (lhook) Call dr_hook('RTLIMB_CALC_PATH',1,zhook_handle)

RETURN

          
END SUBROUTINE rtlimb_calc_path
