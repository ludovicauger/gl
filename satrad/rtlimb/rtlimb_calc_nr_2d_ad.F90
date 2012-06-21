! calculate the refractivity on observation heights from state vector x

SUBROUTINE rtlimb_calc_nr_2d_ad(nlev,   &   ! number of levels
                   nhoriz,     &
		   roc,        &   ! radius of curvature
	    	   z,          &   ! geometric height
		   z_hat,      &
   		   refrac,     &   ! refractivity
		   refrac_hat, &
		   radius_hat, &
		   nr_hat)
		   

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
Real(Kind=jprb),    INTENT(INOUT) :: z_hat(nlev,nhoriz)
Real(Kind=jprb),    INTENT(IN)    :: refrac(nlev,nhoriz)
Real(Kind=jprb),    INTENT(INOUT) :: refrac_hat(nlev,nhoriz)
Real(Kind=jprb),    INTENT(INOUT) :: radius_hat(nlev,nhoriz)
Real(Kind=jprb),    INTENT(INOUT) :: nr_hat(nlev,nhoriz)

		       
!
! local variables
!

Integer(Kind=jpim) :: i,j
Real(Kind=jprb) :: radius

Real(Kind=jprb) :: zhook_handle
!---------------------------------------------------

If (lhook) Call dr_hook('RTLIMB_CALC_NR_2D_AD',0,zhook_handle)

!
! calculate the geometric heights
!


DO i=1,nlev

   DO j =1,nhoriz 

      IF (z(i,j) > 0.0_jprb .AND. refrac(i,j) > 0.0_jprb ) THEN

!
! calculate radius value
!
   
         radius = roc + z(i,j) 


!
! calculate the radius times refractive index product.
!   

         
         radius_hat(i,j) = radius_hat(i,j) + (1.0_jprb+refrac(i,j))*nr_hat(i,j)
	 refrac_hat(i,j) = refrac_hat(i,j) + radius*nr_hat(i,j)
	 nr_hat(i,j) = 0.0_jprb
	 
	 z_hat(i,j) = z_hat(i,j) + radius_hat(i,j)
	 radius_hat(i,j) = 0.0_jprb
	 


      ENDIF

   ENDDO

ENDDO


radius_hat(:,:) = 0.0_jprb
nr_hat(:,:) = 0.0_jprb

If (lhook) Call dr_hook('RTLIMB_CALC_NR_2D_AD',1,zhook_handle)

RETURN
          
END SUBROUTINE rtlimb_calc_nr_2d_ad
