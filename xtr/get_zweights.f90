SUBROUTINE get_zweights(nlon,nlat,nlev,     &
                        fi,                 &
                        heights,nheights,   &
                        zweights,zindex,    &
                        order,include_topo)

 !
 ! Calculate vertical weights for linear interpolation
 ! to diffrent heights. The weights are calculated to 
 ! fit the property:
 ! 
 ! xz(k) = x(k) * w + x(k+1) * ( 1 - w ),  where  z(k) > z(k+1)
 !
 ! fi and heights is in gpm
 ! 
 ! heights is height above ground
 ! fi(:,:,nlev+1) is assumed to be the surface (ground)
 ! 
 ! Points outside the range of fi will get index = -1
 !
 ! Ulf Andrae, SMHI, 2008
 ! 

 USE glkind, ONLY: jpim,jprb
 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT( IN) :: nlon,nlat,nlev,nheights,order
 REAL(KIND=jprb),    INTENT( IN) :: fi(nlon,nlat,nlev),heights(nheights)
 LOGICAL,            INTENT( IN) :: include_topo

 ! Output
 REAL(KIND=jprb),    INTENT(OUT) :: zweights(nlon,nlat,nheights)
 INTEGER(KIND=jpim), INTENT(OUT) :: zindex(nlon,nlat,nheights)

 ! Local

 INTEGER(KIND=jpim) :: i,j,k,l

 REAL(KIND=jprb)    :: zh

 !----------------------------------------------------------------
 
 ! Init 
 zindex   = -1
 zweights = 0._jprb

 ! Loop over all points and levels
 DO j=1,nlat
 DO i=1,nlon

    HEIGHT_LOOP : DO l=1,nheights

       IF ( include_topo ) THEN
       zh =  heights(l) + fi(i,j,nlev)
       ELSE
          zh =  heights(l)
       ENDIF
       LEV_LOOP : DO k=nlev-1,1,-1

          IF ( zh <= fi(i,j,k) ) THEN 

                 zindex(i,j,l) = k
               zweights(i,j,l) = ( zh - fi(i,j,k+1) ) /  &
                                 ( fi(i,j,k) - fi(i,j,k+1) )

               ! In case of nearest level, rescale the weights

               IF ( order ==  0 ) THEN

                  IF ( zweights(i,j,l) >= 0.5_jprb ) THEN
                     zweights(i,j,l) = 1.0_jprb
                  ELSE
                     zweights(i,j,l) = 0.0_jprb
                  ENDIF

               ENDIF

               EXIT LEV_LOOP

          ENDIF
       ENDDO LEV_LOOP

    ENDDO HEIGHT_LOOP

 ENDDO
 ENDDO


 RETURN

END SUBROUTINE get_zweights
