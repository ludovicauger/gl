!---- Comment Start --------------------------------
!
!     reglambert
!
!     @shortdescr Conversion between regular and Lambert conformal  coordinates.
!
!     @keywords
!
!     @description
!     Conversion between regular and Lambert conformal  coordinates. The indicator
!     ind should be 1 for tranform from regular to Lambert conformal, and -1 for the reverse.
!
!     <p>All coordinates given in degrees N (negative values for S)
!     and degrees E (negative values for W)
!
!     <p>kcall= 1: find Lambert conformal as functions of regular coordinates.;
!     kcall=-1: find regular as functions of Lambert conformal coordinates.
!
!     @author Created by L.Robertson (SMHI)
!     @author $Author: lroberts $
!
!     @date $Date: 2003/11/10 14:10:59 $
!
!     @version $Revision: 1.4 $
!
!     @state $State: Exp $
!
!     @since V4.0.0
!
!     @see
!
!     @param lon : in/out : Longitudes of the regular coordinates
!     @param lat : in/out : Latitudes of the regular coordinates
!     @param alon : in/out : Longitudes of the Lambert conformal coordinates
!     @param alat : in/out : Latitudes of the Lambert conformal coordinates
!     @param nx : in : X-dimension of lon, lat, alon, alat
!     @param ny : in : Y-dimension of lon, lat, alon, alat
!     @param lov : in : Longitude of oriention meridian, y increas along this longitude
!     @param lat1 : in : Latitude of first cone intersection latitude
!     @param lat2 : in : Latitude of second cone intersection latitude
!     @param kcall : in : 1 = find alon, alat from lon, lat, -1 the other way
!
!
!     RCS log comments
!
!     $Locker:  $
!     $Date: 2003/11/10 14:10:59 $
!     $Revision: 1.4 $
!     $State: Exp $
!     $Log: reglambert.F,v $
!     Revision 1.4  2003/11/10 14:10:59  lroberts
!     Updated to latest GRIB package.
!
!     Revision 1.3  2003/10/30 17:39:21  lroberts
!     Merge with BUM branch.
!
!     Revision 1.2.4.3  2003/09/01 13:09:19  lroberts
!     Bugg fix
!
!     Revision 1.2.4.2  2003/08/26 06:57:57  lroberts
!     Earth radius set to 6.37122E6.
!
!     Revision 1.2.4.1  2003/08/22 11:32:11  lroberts
!     Modified documetation.
!
!     Revision 1.2  2003/03/18 11:47:36  lroberts
!     A directive NRECORDS introduced in order to compile the GRIB package
!     with a descired number max fields in a GRIB file. Default is 600.
!     WMOEC returns input values if no fit between WMO and ECMWF parameter settings.
!     Previously -9 was returned.
!
!
!
!
!---- Comment End ---------------------------------
      subroutine reglambert2(lon,lat,alon,alat,nx,ny,                   &
     &                      lov,lat1,lat2,kcall)
!
      USE glkind, ONLY: jpim,jprb
      USE konstants, ONLY : pi,rearth

      implicit none
!
      integer(kind=jpim) nx,ny,kcall
      real(kind=jprb) lon(nx,ny),lat(nx,ny),alon(nx,ny),alat(nx,ny)
      real(kind=jprb) lov,lat1,lat2
!
!-------------------------------------------------------------------------------
!

      integer(kind=jpim) i,j
      real(kind=jprb) rad,radi,F
      real(kind=jprb) rho,rho0,n,theta,x,y

      real(kind=jprb) tang,cosd,sind,atan2d,atand,phi
!
!-------------------------------------------------------------------------------
!
      tang(phi)=tan(rad*(45._jprb+phi/2._jprb))
      sind(phi)=sin(rad*phi)
      cosd(phi)=cos(rad*phi)
      atand(rho)=radi*atan(rho)
      atan2d(rho,rho0)=radi*atan2(rho,rho0)

      rad  = pi/180._jprb
      radi = 1._jprb/rad

      if(abs(lat1-lat2).lt. 1.e-6_jprb)then
         n=sind(lat1)
      else
         n=log(cosd(lat1)/cosd(lat2))/                                  &
     &        (log(tang(lat2)/tang(lat1)))
      endif

      F=(cosd(lat1)*tang(lat1)**n)/n
      rho0=rearth*F/(tang(lat1)**n)
!
      if (kcall .eq. -1) then

      if(n.lt.0)then
         rho0=-rho0
      endif
!
      do j = 1,ny
      do i = 1,nx

      x=alon(i,j)
      y=alat(i,j)

      if(n.lt.0)then
         x=-x
         y=-y
      endif

      rho=sign(1._jprb,n)*sqrt(x*x+(rho0-y)*(rho0-y))
      theta=atan2d(x,(rho0-y))

      lon(i,j)=theta/n+lov
      lat(i,j)=(2*atand((rearth*F/rho)**(1/n)))-90._jprb

      enddo
      enddo
!
      elseif (kcall .eq. 1) then
!
      do j = 1,ny
      do i = 1,nx

      rho=rearth*F/(tang(lat(i,j))**n)
      theta=n*(lon(i,j)-lov)

      alon(i,j)=rho*sind(theta)
      alat(i,j)=rho0-rho*cosd(theta)

      enddo
      enddo
!
      else
      write(6,"(1x,""invalid kcall in reglambert"")")
      call abort
      endif
!
      return
      end
