SUBROUTINE vinteg(ndim,nlevin,nlevout,        &
                  phin,zhin,xin,              &
                  phout,xout)

 ! 
 ! Interpolate from one set of vertical levels to another 
 ! by integration over the thicnkess.
 !
 ! Ulf Andrae, SMHI, 2006
 !
 ! Input variables :
 !
 ! nin     : Number of horizontal points in field xin,xou,phout
 ! nlevin  : Number of vertical levels in input field
 ! nlevout : Number of vertical levels in output field
 ! phin    : Input pressure on half levels
 ! phout   : Output pressure on half levels
 ! zhin    : Input geopotential on half levels
 ! xin     : Input variable to be integrated
 ! xout    : Output variable
 !

 IMPLICIT NONE

 ! Input

 INTEGER, INTENT(IN ) :: ndim,nlevin,nlevout

 REAL,    INTENT(IN ) :: phin(ndim,nlevin+1 ),      &
                         zhin(ndim,nlevin+1 ),      &
                          xin(ndim,nlevin),         &
                        phout(ndim,nlevout+1)

 REAL,    INTENT(OUT) :: xout(ndim,nlevout)


 ! Local

 INTEGER :: i,j,jj,jj_top(ndim,nlevout+1)

 REAL    :: w,dz,xdz,tdz

 INTEGER :: iprint = 0
 LOGICAL :: use_phi = .FALSE.

 ! ----------------------------------------------------

 ! Set the outermost points 

 jj_top = nlevin

 !
 ! Loop over all half output and input levels 
 ! and search for the corresponding levels
 !

 DO j=1,nlevout+1
    DO i=1,ndim

       DO jj=1,nlevin+1
          IF( phin(i,jj) > phout(i,j) ) THEN
             jj_top(i,j) = MAX(1,jj-1)
             EXIT
          ENDIF
       ENDDO
   
    ENDDO
 ENDDO


 !
 ! Integrate over all full levels
 !

 DO j=nlevout,1,-1
    DO i=1,ndim

       tdz = 0.
       xdz = 0.

       !
       ! Top point
       !

       jj = jj_top(i,j)

       IF ( use_phi ) THEN
          dz = ( zhin(i,jj) - zhin(i,jj+1) )
       ELSE
          dz = ( phin(i,jj) - phin(i,jj+1) )
       ENDIF

       IF ( phout(i,j) <= phin(i,jj  ) .OR.                 &
            phout(i,j) >= phin(i,jj+1)      ) THEN
           w = 1.0
       ELSE
           w =  ( log( phin(i,jj+1)/phout(i,j ) ) /          &
                  log( phin(i,jj+1)/phin(i,jj) ) )
       ENDIF

       tdz = dz * w
       xdz = dz * w * xin(i,jj) 

       !
       ! Intermediate points
       !
    
       DO jj=jj_top(i,j)+1,jj_top(i,j+1)-1
          IF ( use_phi ) THEN
             dz = ( zhin(i,jj) - zhin(i,jj+1) )
          ELSE
             dz = ( phin(i,jj) - phin(i,jj+1) )
          ENDIF
          tdz = tdz + dz
          xdz = xdz + dz * xin(i,jj)
       ENDDO

       !
       ! Bottom point
       !

       jj = jj_top(i,j+1)

       IF ( use_phi ) THEN
          dz = ( zhin(i,jj) - zhin(i,jj+1) )
       ELSE
          dz = ( phin(i,jj) - phin(i,jj+1) )
       ENDIF

       IF ( phout(i,j+1) <= phin(i,jj  ) .OR.               &
            phout(i,j+1) >= phin(i,jj+1)      ) THEN
          w = 1.0
       ELSE
          w = ( log( phout(i,j+1 )/phin(i,jj) ) /           &
                log(  phin(i,jj+1)/phin(i,jj) ) )
       ENDIF

       tdz = tdz + dz * w
       xdz = xdz + dz * w * xin(i,jj) 

       ! Scale by the total depth of the layer tdz
       xout(i,j) = xdz / tdz 

    ENDDO
 ENDDO

 RETURN

END SUBROUTINE vinteg
