c Library:xtr $Id$ 

      subroutine rdsynoplist(unit,n_dim,n_l,
     x                    nam_l,stnr_l,lat_l,lon_l,height_l)
c
      use glkind, only: jpim,jprb
      implicit none
c
      integer(kind=jpim) unit,n_dim,n_l
      character*40 nam_l(n_dim)
      integer(kind=jpim) stnr_l(n_dim)
      real(kind=jprb) lat_l(n_dim),lon_l(n_dim),height_l(n_dim)
c
      open(unit,file='synop.list',form='formatted',status='old')
      n_l = 1
  100 read(unit,*,end=1000)stnr_l(n_l),
     x lat_l(n_l),lon_l(n_l),height_l(n_l)

  500 format(1x,A40,1x,I5,2F10.2,F9.2)
      n_l = n_l + 1

      if ( n_l > n_dim ) then
         write(6,*)'Increase n_dim for synop.list > ',n_l
         call abort
      endif

      goto 100
 1000 n_l = n_l - 1

      call cross_check_station_id(n_l,stnr_l(1:n_l))

      return
      end
