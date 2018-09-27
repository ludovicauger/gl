SUBROUTINE defst(u,v,geo,st)

  !     Calculates deformation due to stretching

  USE glkind,           ONLY : jpim,jprb
  USE typez,            ONLY : geometry

  IMPLICIT NONE
  TYPE(geometry),     INTENT(IN)  :: geo
  REAL(KIND=jprb),    INTENT(IN)  :: u(geo%nlon,geo%nlat)
  REAL(KIND=jprb),    INTENT(IN)  :: v(geo%nlon,geo%nlat)
  REAL(KIND=jprb),    INTENT(OUT) :: st(geo%nlon,geo%nlat)

  INTEGER(KIND=jpim) :: jx,jy

  REAL (KIND=jprb) :: zidx,zidy
  REAL (KIND=jprb) :: du(geo%nlon,geo%nlat),dv(geo%nlon,geo%nlat)

! du/dx

  zidx = 1._jprb/geo%dlon

  DO jy = 1,geo%nlat
     DO jx = 2,geo%nlon
        du(jx,jy) = (u(jx,jy)-u(jx-1,jy))*zidx
     ENDDO
  ENDDO

! dv/dy

  zidy = 1._jprb/geo%dlat

  DO jy = 2,geo%nlat
     DO jx = 1,geo%nlon
        dv(jx,jy) = (v(jx,jy)-v(jx,jy-1))*zidy
     ENDDO
  ENDDO

!     Set du/dx(jx=1) to du/dx(jx=2)
!     Set dv/dy(jy=1) to dv/dy(jy=2)

  dv(:,1) = dv(:,2)
  du(1,:) = du(2,:)

!     Combine du/dx & dv/dy to stretching deformation

  st = du - dv

  RETURN
END SUBROUTINE defst
