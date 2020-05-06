      subroutine rdsynoplist(unit,n_dim,n_l,                            &
     &                       stnr_l,lat_l,lon_l,height_l)
!
      use glkind, only: jpim,jprb
      implicit none
!
      integer(kind=jpim) unit,n_dim,n_l
      integer(kind=jpim) stnr_l(n_dim)
      real(kind=jprb) lat_l(n_dim),lon_l(n_dim),height_l(n_dim)
!
      open(unit,file='synop.list',form='formatted',status='old')
      n_l = 1
  100 read(unit,*,end=1000)stnr_l(n_l),                                 &
     & lat_l(n_l),lon_l(n_l),height_l(n_l)

      n_l = n_l + 1

      if ( n_l > n_dim ) then
         write(6,*)'Increase n_dim for synop.list > ',n_l
         call abort
      endif

      goto 100
 1000 n_l = n_l - 1

      call cross_check_station_id(n_l,stnr_l(1:n_l))

      close(unit)

      return
      end subroutine rdsynoplist
