!**************************************************************
! calculate the refractivity on observation heights from state vector x

SUBROUTINE rtlimb_calc_nr(nlev,   &   ! number of levels
		   roc,    &   ! radius of curvature
	    	   z,      &   ! geometric height
   		   refrac, &   ! refractivity
		   radius, &
		   nr)
		   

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
Real(Kind=jprb),    INTENT(IN)  :: refrac(nlev)
Real(Kind=jprb),    INTENT(OUT) :: radius(nlev)
Real(Kind=jprb),    INTENT(OUT) :: nr(nlev)
		       
!
! local variables
!

Integer(Kind=jpim) :: i

  Real(Kind=jprb) :: zhook_handle

!--------------------------------------------------

If (lhook) Call dr_hook('RTLIMB_CALC_NR',0,zhook_handle)

radius(:) = badval
nr(:)  = badval 

DO i=1,nlev

   IF (z(i) > 0.0_jprb .AND. refrac(i) > 0.0_jprb ) THEN

!
! calculate radius value
!
   
      radius(i) = roc + z(i) 

!
! calculate the radius times refractive index product.
!   

      nr(i) = radius(i) * (1.0_jprb+refrac(i))


   ENDIF


ENDDO

If (lhook) Call dr_hook('RTLIMB_CALC_NR',1,zhook_handle)

RETURN
          
END SUBROUTINE rtlimb_calc_nr
