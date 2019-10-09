SUBROUTINE defsh(u,v,geo,sh)

! Calculates deformation due to shear

  USE glkind,           ONLY : jpim,jprb
  USE typez,            ONLY : geometry

  IMPLICIT NONE
  TYPE(geometry),     INTENT(IN)  :: geo
  REAL(KIND=jprb),    INTENT(IN)  :: u(geo%nlon,geo%nlat)
  REAL(KIND=jprb),    INTENT(IN)  :: v(geo%nlon,geo%nlat)
  REAL(KIND=jprb),    INTENT(OUT) :: sh(geo%nlon,geo%nlat)

  INTEGER(KIND=jpim) :: jx,jy

  REAL (KIND=jprb) :: zidx,zidy
  REAL (KIND=jprb) :: du(geo%nlon,geo%nlat),dv(geo%nlon,geo%nlat)

!     dv/dx

  zidx = 1._jprb/geo%dlon

  DO jy = 1,geo%nlat
     DO jx = 2,geo%nlon
        dv(jx,jy) = (v(jx,jy)-v(jx-1,jy))*zidx
     ENDDO
  ENDDO

!     du/dy

  zidy = 1._jprb/geo%dlat

  DO jy = 2,geo%nlat
     DO jx = 1,geo%nlon
        du(jx,jy) = (u(jx,jy)-u(jx,jy-1))*zidy
     ENDDO
  ENDDO

!     Set dv/dx(jx=1) to dv/dx(jx=2)
!     Set du/dy(jy=1) to du/dy(jy=2)

  du(:,1) = du(:,2)
  dv(1,:) = dv(2,:)

!     Combine dv/dx & du/dy to shearing deformation

  sh = dv + du

  RETURN
END SUBROUTINE defsh
