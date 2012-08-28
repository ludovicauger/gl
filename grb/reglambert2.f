C---- Comment Start --------------------------------
C
C     reglambert
C
C     @shortdescr Conversion between regular and Lambert conformal  coordinates.
C
C     @keywords 
C
C     @description
C     Conversion between regular and Lambert conformal  coordinates. The indicator 
C     ind should be 1 for tranform from regular to Lambert conformal, and -1 for the reverse. 
C
C     <p>All coordinates given in degrees N (negative values for S)
C     and degrees E (negative values for W)
C
C     <p>kcall= 1: find Lambert conformal as functions of regular coordinates.;
C     kcall=-1: find regular as functions of Lambert conformal coordinates.
C
C     @author Created by L.Robertson (SMHI)
C     @author $Author: lroberts $
C
C     @date $Date: 2003/11/10 14:10:59 $
C
C     @version $Revision: 1.4 $
C
C     @state $State: Exp $
C
C     @since V4.0.0
C
C     @see 
C
C     @param lon : in/out : Longitudes of the regular coordinates
C     @param lat : in/out : Latitudes of the regular coordinates
C     @param alon : in/out : Longitudes of the Lambert conformal coordinates
C     @param alat : in/out : Latitudes of the Lambert conformal coordinates
C     @param nx : in : X-dimension of lon, lat, alon, alat
C     @param ny : in : Y-dimension of lon, lat, alon, alat
C     @param lov : in : Longitude of oriention meridian, y increas along this longitude
C     @param lat1 : in : Latitude of first cone intersection latitude
C     @param lat2 : in : Latitude of second cone intersection latitude 
C     @param kcall : in : 1 = find alon, alat from lon, lat, -1 the other way
C
C
C     RCS log comments
C
C     $Locker:  $
C     $Date: 2003/11/10 14:10:59 $
C     $Revision: 1.4 $
C     $State: Exp $
C     $Log: reglambert.F,v $
C     Revision 1.4  2003/11/10 14:10:59  lroberts
C     Updated to latest GRIB package.
C
C     Revision 1.3  2003/10/30 17:39:21  lroberts
C     Merge with BUM branch.
C
C     Revision 1.2.4.3  2003/09/01 13:09:19  lroberts
C     Bugg fix
C
C     Revision 1.2.4.2  2003/08/26 06:57:57  lroberts
C     Earth radius set to 6.37122E6.
C
C     Revision 1.2.4.1  2003/08/22 11:32:11  lroberts
C     Modified documetation.
C
C     Revision 1.2  2003/03/18 11:47:36  lroberts
C     A directive NRECORDS introduced in order to compile the GRIB package
C     with a descired number max fields in a GRIB file. Default is 600.
C     WMOEC returns input values if no fit between WMO and ECMWF parameter settings.
C     Previously -9 was returned.
C
C     
C     
C
C---- Comment End ---------------------------------
      subroutine reglambert2(lon,lat,alon,alat,nx,ny,
     +                      lov,lat1,lat2,kcall)
c
      USE glkind, ONLY: jpim,jprb
      USE konstants, ONLY : pi,rearth

      implicit none
c
      integer(kind=jpim) nx,ny,kcall
      real(kind=jprb) lon(nx,ny),lat(nx,ny),alon(nx,ny),alat(nx,ny)
      real(kind=jprb) lov,lat1,lat2
c
c-------------------------------------------------------------------------------
c

      integer(kind=jpim) i,j
      real(kind=jprb) rad,radi,F
      real(kind=jprb) rho,rho0,n,theta,x,y

      real(kind=jprb) tang,cosd,sind,atan2d,atand,phi
c
c-------------------------------------------------------------------------------
c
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
         n=log(cosd(lat1)/cosd(lat2))/
     +        (log(tang(lat2)/tang(lat1)))
      endif

      F=(cosd(lat1)*tang(lat1)**n)/n
      rho0=rearth*F/(tang(lat1)**n)
c
      if (kcall .eq. -1) then

      if(n.lt.0)then
         rho0=-rho0
      endif
c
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
c
      elseif (kcall .eq. 1) then
c
      do j = 1,ny
      do i = 1,nx
 
      rho=rearth*F/(tang(lat(i,j))**n)
      theta=n*(lon(i,j)-lov)

      alon(i,j)=rho*sind(theta)
      alat(i,j)=rho0-rho*cosd(theta)

      enddo
      enddo
c
      else
      write(6,"(1x,""invalid kcall in reglambert"")")
      call abort
      endif
c
      return
      end
