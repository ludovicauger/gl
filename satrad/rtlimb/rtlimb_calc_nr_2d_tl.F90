! calculate the refractivity on observation heights from state vector x

SUBROUTINE rtlimb_calc_nr_2d_tl(nlev,   &   ! number of levels
                   nhoriz, &
		   roc,    &   ! radius of curvature
	    	   z,      &   ! geometric height
		   z_prime, &
   		   refrac, &   ! refractivity
		   refrac_prime, &
		   radius, &
		   radius_prime, &
		   nr, &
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
Integer(Kind=jpim), INTENT(IN)  :: nhoriz     ! no. of horizontal locations
Real(Kind=jprb),    INTENT(IN)  :: roc
Real(Kind=jprb),    INTENT(IN)  :: z(nlev,nhoriz)
Real(Kind=jprb),    INTENT(IN)  :: z_prime(nlev,nhoriz)
Real(Kind=jprb),    INTENT(IN)  :: refrac(nlev,nhoriz)
Real(Kind=jprb),    INTENT(IN)  :: refrac_prime(nlev,nhoriz)
Real(Kind=jprb),    INTENT(OUT) :: radius(nlev,nhoriz)
Real(Kind=jprb),    INTENT(OUT) :: radius_prime(nlev,nhoriz)
Real(Kind=jprb),    INTENT(OUT) :: nr(nlev,nhoriz)
Real(Kind=jprb),    INTENT(OUT) :: nr_prime(nlev,nhoriz)

		       
!
! local variables
!

Integer(Kind=jpim) :: i,j

Real(Kind=jprb) :: zhook_handle
!---------------------------------------------------

If (lhook) Call dr_hook('RTLIMB_CALC_NR_2D_TL',0,zhook_handle)

!
! calculate the geometric heights
!

radius(:,:) = badval
radius_prime(:,:) = 0.0_jprb
nr(:,:)  = badval
nr_prime = 0.0_jprb

DO i=1,nlev

   DO j =1,nhoriz 

      IF (z(i,j) > 0.0_jprb .AND. refrac(i,j) > 0.0_jprb ) THEN

!
! calculate radius value
!
   
         radius(i,j) = roc + z(i,j) 
         radius_prime(i,j) = z_prime(i,j)

!
! calculate the radius times refractive index product.
!   

         nr(i,j) = radius(i,j) * (1.0_jprb+refrac(i,j))

         nr_prime(i,j) = radius_prime(i,j)*(1.0_jprb+refrac(i,j)) + &
	                 radius(i,j)*refrac_prime(i,j)


      ENDIF

   ENDDO

ENDDO

If (lhook) Call dr_hook('RTLIMB_CALC_NR_2D_TL',1,zhook_handle)

RETURN
          
END SUBROUTINE rtlimb_calc_nr_2d_tl
