      subroutine rdtemplist(unit,n_dim,n_l,                             &
     &                  nam_l,stnr_l,lat_l,lon_l)
!
      use glkind, only: jpim,jprb
      implicit none
!
      integer(kind=jpim) unit,n_dim,n_l
      character*20 nam_l(n_dim)
      integer(kind=jpim) stnr_l(n_dim)
      real(kind=jprb) lat_l(n_dim),lon_l(n_dim)
!
      integer(kind=jpim) jlat,jlon
!
      open(unit,file='temp.list',form='formatted',status='old')
      n_l = 1
  100 read(unit,500,end=1000)stnr_l(n_l),                               &
     &                       jlat,                                      &
     &                       jlon,                                      &
     &                       nam_l(n_l)
  500 format(1x,i5,15x,2i7,2x,A20)
      lat_l(n_l) = 0.001_jprb*float(jlat)
      lon_l(n_l) = 0.001_jprb*float(jlon)

      if(lon_l(n_l) .gt. 180.0_jprb)lon_l(n_l)=lon_l(n_l)-360._jprb

      n_l = n_l + 1

      if ( n_l > n_dim ) then
         write(6,*)'Increase n_dim for temp.list > ',n_l
         call abort
      endif

      goto 100
 1000 n_l = n_l - 1

      call cross_check_station_id(n_l,stnr_l(1:n_l))

      close(unit)

      return
      end subroutine rdtemplist
