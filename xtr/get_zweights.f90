SUBROUTINE get_zweights(nlon,nlat,nlev,     &
                        fi,                 &
                        heights,nheights,   &
                        zweights,zindex,    &
                        order)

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

 IMPLICIT NONE

 ! Input
 INTEGER, INTENT( IN) :: nlon,nlat,nlev,nheights,order
 REAL,    INTENT( IN) :: fi(nlon,nlat,nlev),heights(nheights)

 ! Output
 REAL,    INTENT(OUT) :: zweights(nlon,nlat,nheights)
 INTEGER, INTENT(OUT) :: zindex(nlon,nlat,nheights)

 ! Local

 INTEGER :: i,j,k,l

 REAL    :: zh

 !----------------------------------------------------------------
 
 ! Init 
 zindex   = -1
 zweights = 0.

 ! Loop over all points and levels
 DO j=1,nlat
 DO i=1,nlon

    HEIGHT_LOOP : DO l=1,nheights

       zh =  heights(l) + fi(i,j,nlev)
       LEV_LOOP : DO k=nlev-1,1,-1

          IF ( zh <= fi(i,j,k) ) THEN 

                 zindex(i,j,l) = k
               zweights(i,j,l) = ( zh - fi(i,j,k+1) ) /  &
                                 ( fi(i,j,k) - fi(i,j,k+1) )

               ! In case of nearest level, rescale the weigths

               IF ( order ==  0 ) THEN

                  IF ( zweights(i,j,l) >= 0.5 ) THEN
                     zweights(i,j,l) = 1.0
                  ELSE
                     zweights(i,j,l) = 0.0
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
