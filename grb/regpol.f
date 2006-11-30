      subroutine regpol(lfindll,lon,lat,x,y,nx,ny,
     x                  dsm,south,west,projlat,projlon)

C     Calculate gridpoint index or lat/lon in polarstereographic
C     projections. This is a special MM5 version

C     lfindll     : flag for finding lat/lon
C     lon,lat     : Lon/Lat for gridpoint
C                   Input if lfindll=FALSE else output
C     lonm,latm   : Projection lon and lat
C     lono,lato   : Lon/Lat of origo (usally lower left)
C     xo,yo       : Gridpoint of origo
C                   0,0 if south-west corner given
C                   other if e.g. midpoint given
C     x,y         : Gridpoint index 
C                   Input if lfindll=TRUE else output
C     dsm         : Model resolution in meters
C
C     Ulf Andrae, SMHI, 2001
C

C     Modules

      use constants

      implicit none

C     Input

      integer i,j,nx,ny

      real lon(nx,ny),lat(nx,ny),
     +     lonm ,latm ,
     +     lono,lato,
     +     x(nx,ny),y(nx,ny),xo,yo,dsm,
     +     xl,yl

      logical lfindll
      real south,west,projlat,projlon

C     Local

      real sinlat  ,sinlat1,
     +     sinlatm ,sinlatm1,
     +     sinlato,sinlato1,
     +     sinlswlm,coslswlm,
     +     sinllm  ,cosllm,
     +     coslat  ,coslato,
     +     xmij,ymij,
     +     xpolm,ypolm,
     +     dxp,dyp,wrk,
     +     zradi ,offset

C ------------------------------------------

C     Preparations
!     lato = center_latitude
!     lono = center_longitude
!     latm = true_latitude_1
!     lonm = center_longitude
      lato = south
      lono = west
      latm = projlat
      lonm = projlon
      xo   = 0.
      yo   = 0.
      zradi = radi
!     xo   = float(npx_coarse) / 2.
!     yo   = float(npy_coarse) / 2.

!     offset = 0.
!     if (grid_ratio.ne.1) offset = 1./float(grid_ratio)


      sinlatm  = sin(latm*zradi)
      sinlato  = sin(lato*zradi)
      sinlatm1 = sin(latm*zradi) + 1.
      sinlato1 = sin(lato*zradi) + 1.
      coslato  = cos(lato*zradi)
      sinlswlm = sin(lono*zradi-lonm*zradi)
      coslswlm = cos(lono*zradi-lonm*zradi)


C     Find coordinates of Pole

      wrk = - rearth * sinlatm1 * coslato / sinlato1
      xpolm = wrk * sinlswlm
      ypolm = wrk * coslswlm


C     Coordinates of any gridpoint

      if (lfindll) then

C        Find lat,lon as function of gridpoint

      do j=1,ny
      do i=1,nx

         dxp =  (x(i,j)-1.) * dsm - xpolm
         dyp = -(y(i,j)-1.) * dsm - ypolm

         wrk = 1/(rearth * sinlatm1)**2
         wrk = (dxp**2 + dyp**2) * wrk

         lon(i,j) = lonm + atan(dxp/dyp)/zradi
         lat(i,j) = asin((1.-wrk)/(1.+wrk)) / zradi

      enddo
      enddo
      
      else

C        Find gridpoint as function of lat,lon

      do j=1,ny
      do i=1,nx

         sinlat    = sin(lat(i,j)*zradi)
         sinlat1   = sin(lat(i,j)*zradi) + 1.
         coslat    = cos(lat(i,j)*zradi)
         sinllm    = sin(lon(i,j)*zradi-lonm*zradi)
         cosllm    = cos(lon(i,j)*zradi-lonm*zradi)

         wrk = rearth * sinlatm1 * coslat / sinlat1
         xmij = xpolm + wrk * sinllm
         ymij = ypolm + wrk * cosllm

         x(i,j) =   xmij / dsm + 1.
         y(i,j) = - ymij / dsm + 1.

      enddo
      enddo

      endif ! lfindll

      return 
      end
