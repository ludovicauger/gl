c Library:ver $RCSfile: rdewglam.F,v $, $Revision: 3.2 $ 
c checked in by $Author: ksm $ at $Date: 2000/02/24 09:46:42 $ 
c $State: Exp $, $Locker:  $ 
c $Log: rdewglam.F,v $
c Revision 3.2  2000/02/24 09:46:42  ksm
c ""
c
c Revision 3.1  1999/09/21 12:38:05  hirvda
c RCS introduced in hirvda.
c 

C<A NAME="header"> 
      subroutine rdewglam(unit,n_dim,n_l,
     x                    nam_l,stnr_l,lat_l,lon_l,height_l)
c
      implicit none
c
      integer unit,n_dim,n_l
      character*40 nam_l(n_dim)
      integer stnr_l(n_dim)
      real lat_l(n_dim),lon_l(n_dim),height_l(n_dim)
c
      open(unit,file='ewglam.list',form='formatted',status='old')
      n_l = 1
  100 read(unit,*,end=1000)stnr_l(n_l),
     x lat_l(n_l),lon_l(n_l),height_l(n_l)
c 100 read(unit,500,end=1000)nam_l(n_l),
c    x                       stnr_l(n_l),
c    x                       lat_l(n_l),
c    x                       lon_l(n_l),
c    x                       height_l(n_l)
  500 format(1x,A40,1x,I5,2F10.2,F9.2)
      n_l = n_l + 1
      goto 100
 1000 n_l = n_l - 1
      return
      end
