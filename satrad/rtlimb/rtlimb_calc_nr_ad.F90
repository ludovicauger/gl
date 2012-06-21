!************************************************************
! calculate the refractivity on observation heights from state vector x
SUBROUTINE rtlimb_calc_nr_AD(nlev,    &
		    roc,        &
	    	    z,          &
		    z_hat,      &
   		    refrac,     &
		    refrac_hat, &
		    radius_hat, &
		    nr_hat)
		   

! Description:
! Owner: Manager of operational observation processing and assimilation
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
! Location: ?????????????
!
!
! End of header -------------------------------------------------------

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

IMPLICIT NONE

!
! subroutine args. 
!

Integer(Kind=jpim), INTENT(IN)    :: nlev       ! no. of p levels in state vec.
Real(Kind=jprb),    INTENT(IN)    :: roc
Real(Kind=jprb),    INTENT(IN)    :: z(nlev)
Real(Kind=jprb),    INTENT(INOUT) :: z_hat(nlev)
Real(Kind=jprb),    INTENT(IN)    :: refrac(nlev)
Real(Kind=jprb),    INTENT(INOUT) :: refrac_hat(nlev)
Real(Kind=jprb),    INTENT(INOUT) :: radius_hat(nlev)
Real(Kind=jprb),    INTENT(INOUT) :: nr_hat(nlev)
		       
!
! local variables
!

Integer(Kind=jpim) :: i
Real(Kind=jprb)    :: radius(nlev)
Real(Kind=jprb)    :: zhook_handle
!============================================================

  If (lhook) Call dr_hook('RTLIMB_CALC_NR_AD',0,zhook_handle)

!
! calculate the geometric heights
!


DO i=nlev,1,-1

   IF (z(i) > 0.0_jprb .AND. refrac(i) > 0.0_jprb ) THEN

!
! calculate radius value
!
   
      radius(i) = roc + z(i) 

!
! Adjoint code.
!   

      refrac_hat(i) = refrac_hat(i) + radius(i)*nr_hat(i)
      radius_hat(i) = radius_hat(i) + (1.0_jprb+refrac(i))*nr_hat(i)
      nr_hat(i) = 0.0_jprb


      z_hat(i) = z_hat(i) + radius_hat(i)
      radius_hat(i) = 0.0_jprb
      
   ENDIF


ENDDO



nr_hat(:) = 0.0_jprb
radius_hat(:) =0.0_jprb

If (lhook) Call dr_hook('RTLIMB_CALC_NR_AD',1,zhook_handle)

RETURN
          
END SUBROUTINE rtlimb_calc_nr_AD

