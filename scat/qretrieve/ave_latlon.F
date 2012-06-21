      subroutine ave_LatLon
     i       (num, s0_lats,s0_lons,
     o       wvc_lat, wvc_lon, skip_wvc)

c     PURPOSE: Compute centroid of sigma-0 cell centers in WVC

c     Parameters:
c     MaxiumumSigma0s, NumberOfBeams
      parameter (ms0=4,nb=4)
      real, parameter :: MISSING = -777.77

c     Interface:
      integer num
      real s0_lats(ms0*nb), s0_lons(ms0*nb)
      real wvc_lat, wvc_lon
      logical skip_wvc

c     Local variables:
      real sumlat, sumlon, wlon1, wlon
      integer m

c     Compute centroid of sigma-0 cell centers in WVC:
!      write(*,*) 'in ave_LatLon: num=', num
      if (num.eq.0) then
         wvc_lat = 0.
         wvc_lon = 0.
         skip_wvc = .true.
         return
      endif
c
      n=0
      do m=1,ms0*nb
         if (s0_lats(m) < (MISSING+1.) ) cycle
         if (n==0) then
            sumlat = s0_lats(m)
            sumlon = s0_lons(m)
            wlon1  = sumlon
            n=n+1
            cycle
         endif
         sumlat = sumlat+s0_lats(m)
         wlon   = s0_lons(m)
         if (abs(wlon - wlon1).gt.180.) then
            if (wlon.gt.wlon1) then
               wlon = wlon - 360.
            else if (wlon.lt.wlon1) then
               wlon = wlon + 360.
            endif
         endif
         sumlon = sumlon + wlon
         n=n+1
      end do
      if (n /= num) then
         write(*,*) 'n=',n,', number expected=',num
         stop 'Expected number of sigma0_lats not found'
      endif
      wvc_lat = sumlat/num
      wvc_lon = sumlon/num

!      write(*,*) 'in ave_LatLon : wvc_lat wvc_lon =',wvc_lat,wvc_lon

      if (wvc_lon.lt.0)    wvc_lon = wvc_lon + 360.
      if (wvc_lon.ge.360.) wvc_lon = wvc_lon - 360.

      return
      end
