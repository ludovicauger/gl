c Library:ver $RCSfile: rdtemp.F,v $, $Revision: 3.2 $ 
c checked in by $Author: ksm $ at $Date: 2000/02/24 09:46:42 $ 
c $State: Exp $, $Locker:  $ 
c $Log: rdtemp.F,v $
c Revision 3.2  2000/02/24 09:46:42  ksm
c ""
c
c Revision 3.1  1999/09/21 12:38:02  hirvda
c RCS introduced in hirvda.
c 

C<A NAME="header"> 
      subroutine rdtemp(unit,n_dim,n_l,
     x                  nam_l,stnr_l,lat_l,lon_l)
c
      implicit none
c
      integer unit,n_dim,n_l
      character*20 nam_l(n_dim)
      integer stnr_l(n_dim)
      real lat_l(n_dim),lon_l(n_dim)
c
      integer jlat,jlon
c
      open(unit,file='temp.list',form='formatted',status='old')
      n_l = 1
  100 read(unit,500,end=1000)stnr_l(n_l),
     x                       jlat,
     x                       jlon,
     x                       nam_l(n_l)
  500 format(1x,i5,15x,2i7,2x,A20)
      lat_l(n_l) = 0.001*float(jlat)
      lon_l(n_l) = 0.001*float(jlon)
      if(lon_l(n_l).gt.180.0)lon_l(n_l)=lon_l(n_l)-360.
      n_l = n_l + 1
      goto 100
 1000 n_l = n_l - 1
      return
      end
