      subroutine regpol(lfindll,lon,lat,x,y,nx,ny,                      &
     &                  dsm,lato,lono,latm,lonm)

!     Calculate gridpoint index or lat/lon in polarstereographic
!     projections.

!     lfindll     : flag for finding lat/lon
!     lon,lat     : Lon/Lat for gridpoint
!                   Input if lfindll=FALSE else output
!     lonm,latm   : Projection lon and lat
!     lono,lato   : Lon/Lat of origo (usally lower left)
!     x,y         : Gridpoint index
!                   Input if lfindll=TRUE else output
!     dsm         : Model resolution in meters
!
!     Ulf Andrae, SMHI, 2001
!

!     Modules

      use glkind, only: jpim,jprb
      use konstants, only : rearth,radi

      implicit none

!     Input

      integer(kind=jpim), intent(in   ) ::  nx,ny

      real(kind=jprb),    intent(in   ) :: lonm ,latm ,                 &
     &                       lono,lato,dsm
      real(kind=jprb),    intent(inout) :: lon(nx,ny),lat(nx,ny),       &
     &                            x(nx,ny),  y(nx,ny)

      logical lfindll,lindex

!     Local

      integer(kind=jpim) i,j

      real(kind=jprb) sinlat1,                                          &
     &     sinlatm1,                                                    &
     &     sinlato1,                                                    &
     &     sinlswlm,coslswlm,                                           &
     &     sinllm  ,cosllm,                                             &
     &     coslat  ,coslato,                                            &
     &     xmij,ymij,                                                   &
     &     xpolm,ypolm,                                                 &
     &     dxp,dyp,wrk,                                                 &
     &     r2,                                                          &
     &     c_angle

! ------------------------------------------

!     Preparations
      lindex = .true.

      sinlatm1 = sin(latm*radi) + 1._jprb
      sinlato1 = sin(lato*radi) + 1._jprb
      coslato  = cos(lato*radi)
      sinlswlm = sin(lono*radi-lonm*radi)
      coslswlm = cos(lono*radi-lonm*radi)


!     Find coordinates of Pole

      wrk   = - rearth * sinlatm1 * coslato / sinlato1
      xpolm =  wrk * sinlswlm
      ypolm = -wrk * coslswlm

!     Coordinates of any gridpoint

      if (lfindll) then

!        Find lat,lon as function of gridpoint

       do j=1,ny
       do i=1,nx

         if ( lindex ) then
            dxp =   (x(i,j)-1._jprb) * dsm - xpolm
            dyp = -((y(i,j)-1._jprb) * dsm - ypolm)
         else
            dxp =   x(i,j) - xpolm
            dyp = -(y(i,j) - ypolm)
         endif

         r2  = (dxp**2 + dyp**2)
         wrk = 1/(rearth * sinlatm1)**2 * r2

         c_angle = dyp/sqrt(r2)
         c_angle = MAX(c_angle,-1.0_jprb)
         c_angle = MIN(c_angle,1.0_jprb)

         if ( dxp > 0 ) then
            lon(i,j) = lonm + acos(c_angle)/radi
         else
            lon(i,j) = lonm - acos(c_angle)/radi
         endif
         lat(i,j) = asin((1._jprb-wrk)/(1._jprb+wrk)) / radi

       enddo
       enddo

      else

!        Find gridpoint as function of lat,lon

       do j=1,ny
       do i=1,nx

         sinlat1 = sin(lat(i,j)*radi) + 1._jprb
         coslat  = cos(lat(i,j)*radi)
         sinllm  = sin(lon(i,j)*radi-lonm*radi)
         cosllm  = cos(lon(i,j)*radi-lonm*radi)

         wrk  = rearth * sinlatm1 * coslat / sinlat1

         xmij = xpolm + wrk * sinllm
         ymij = ypolm - wrk * cosllm

         if ( lindex ) then
            x(i,j) = xmij / dsm + 1._jprb
            y(i,j) = ymij / dsm + 1._jprb
         else
            x(i,j) = xmij
            y(i,j) = ymij
         endif

       enddo
       enddo

      endif ! lfindll

      return
      end
