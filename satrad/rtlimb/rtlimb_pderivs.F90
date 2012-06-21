SUBROUTINE rtlimb_pderivs(nlev,   & ! no.of observations
		   nhoriz, & ! no. of horizontal layers  ODD
		   i, &
		   dsep, &
		   rtan, &
		   theta_tan, & 
		   amult, &
		   refrac, &
		   radius, &
		   y, &
		   dydh)
		   
  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

IMPLICIT NONE

		   
Integer(Kind=jpim), INTENT(IN)  :: nlev           ! no. of refractivity levels
Integer(Kind=jpim), INTENT(IN)  :: nhoriz         ! no. of horizontal locations
Integer(Kind=jpim), INTENT(IN)  :: i 
Real(Kind=jprb),    INTENT(IN)  :: dsep           ! angular spacing of grid
Real(Kind=jprb),    INTENT(IN)  :: rtan
Real(Kind=jprb),    INTENT(IN)  :: theta_tan
Real(Kind=jprb),    INTENT(IN)  :: amult          !
Real(Kind=jprb),    INTENT(IN)  :: refrac(nlev,nhoriz)   ! refractivity values on levels
Real(Kind=jprb),    INTENT(IN)  :: radius(nlev,nhoriz)   ! radius values
Real(Kind=jprb),    INTENT(IN)  :: y(3)   !  current location
Real(Kind=jprb),    INTENT(OUT) :: dydh(3)

! local

Integer(Kind=jpim) :: k,kp1
Real(Kind=jprb)    :: hwt1,hwt2
Real(Kind=jprb)    :: ref_up,ref_low
Real(Kind=jprb)    :: rad_up,rad_low
Real(Kind=jprb)    :: kval,dndr

Real(Kind=jprb)    :: zhook_handle

!=================================

If (lhook) Call dr_hook('RTLIMB_PDERIVS',0,zhook_handle)


! the easy bits

dydh(1) = ABS(COS(y(3)))
dydh(2) = amult*SIN(y(3))/(y(1)+rtan)

! now calculate the local radial gradient of n

k = INT((y(2) + theta_tan)/dsep)+1
k = MIN(MAX(1,k),nhoriz)

! horizontal weighting factor	       
	       
hwt1 = (REAL(k, KIND(hwt1))*dsep - (y(2)+theta_tan))/dsep   
hwt2 = 1.0_jprb - hwt1
kp1 = MIN(nhoriz,k+1)	


ref_up  = hwt1*refrac(i+1,k)+hwt2*refrac(i+1,kp1)
ref_low = hwt1*refrac(i,k) + hwt2*refrac(i,kp1)

rad_up = hwt1*radius(i+1,k)+hwt2*radius(i+1,kp1)
rad_low = hwt1*radius(i,k) + hwt2*radius(i,kp1)

kval = LOG(ref_low/ref_up)/(rad_low-rad_up)

! radial gradient of refractivity

dndr = - kval*ref_low*EXP(-kval*(y(1)+rtan-rad_low))

dydh(3) = -SIN(y(3))*(1.0_jprb/(y(1)+rtan) - dndr)

If (lhook) Call dr_hook('RTLIMB_PDERIVS',1,zhook_handle)

RETURN

END SUBROUTINE rtlimb_pderivs



