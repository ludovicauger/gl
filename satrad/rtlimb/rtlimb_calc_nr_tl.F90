!**************************************************************
! calculate the refractivity on observation heights from state vector x

SUBROUTINE rtlimb_calc_nr_TL(nlev,   &     ! number of levels
		   roc,    &       ! radius of curvature
	    	   z,      &       ! geometric height
		   z_prime, &      ! 
   		   refrac, &       ! refractivity
		   refrac_prime, & ! 
		   radius_prime, & !	   
		   nr_prime)
		   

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
! End of header -------------------------------------------------------

  Use mod_rtlimb_cparam, Only :   &
        badval

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

IMPLICIT NONE

!
! subroutine args. 
!

Integer(Kind=jpim), INTENT(IN)  :: nlev       ! no. of p levels in state vec.
Real(Kind=jprb),    INTENT(IN)  :: roc
Real(Kind=jprb),    INTENT(IN)  :: z(nlev)
Real(Kind=jprb),    INTENT(IN)  :: z_prime(nlev)
Real(Kind=jprb),    INTENT(IN)  :: refrac(nlev)
Real(Kind=jprb),    INTENT(IN)  :: refrac_prime(nlev)
Real(Kind=jprb),    INTENT(OUT) :: radius_prime(nlev)
Real(Kind=jprb),    INTENT(OUT) :: nr_prime(nlev)
		       
!
! local variables
!

Integer(Kind=jpim) :: i
Real(Kind=jprb)    :: radius(nlev)

Real(Kind=jprb)    :: zhook_handle

!===================================================

If (lhook) Call dr_hook('RTLIMB_CALC_NR_TL',0,zhook_handle)


!
! calculate the geometric heights
!

radius(:) = badval

radius_prime(:) = 0.0_jprb

DO i=1,nlev

   IF (z(i) > 0.0_jprb .AND. refrac(i) > 0.0_jprb ) THEN

!
! calculate radius value
!
   
      radius(i) = roc + z(i) 
      
      radius_prime(i) = z_prime(i)

!
! calculate the radius times refractive index product.
!   

      nr_prime(i) = radius(i)*refrac_prime(i) + &
                    (1.0_jprb+refrac(i))* radius_prime(i)


   ENDIF


ENDDO

If (lhook) Call dr_hook('RTLIMB_CALC_NR_TL',1,zhook_handle)

RETURN
          
END SUBROUTINE rtlimb_calc_nr_TL

