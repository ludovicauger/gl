c Library:ver $RCSfile: precal.F,v $, $Revision: 3.2 $ 
c checked in by $Author: ksm $ at $Date: 2000/02/24 09:46:42 $ 
c $State: Exp $, $Locker:  $ 
c $Log: precal.F,v $
c Revision 3.2  2000/02/24 09:46:42  ksm
c ""
c
c Revision 3.1  1999/09/21 12:37:59  hirvda
c RCS introduced in hirvda.
c 

C<A NAME="header"> 
      subroutine precal(nlon,nlat,nlev,fis,ps,ts,t,q,u,v,
     x                  af,bf,ah,bh,
     x                  nlev_t_max,nlev_t,pres,fip,tp,rhp,up,vp,qp)
c
      implicit none
c
c-------------------------------------------------------------------------------
c
      integer nlon,nlat,nlev
      real fis(nlon,nlat),
     x      ps(nlon,nlat),
     x      ts(nlon,nlat),
     x       t(nlon,nlat,nlev),
     x       q(nlon,nlat,nlev),
     x       u(nlon,nlat,nlev),
     x       v(nlon,nlat,nlev)
      real af(nlev),
     x     bf(nlev),
     x     ah(nlev+1),
     x     bh(nlev+1)
      integer nlev_t_max,nlev_t
      real   pres(nlev_t_max),
     x        fip(nlon,nlat,nlev_t_max),
     x         tp(nlon,nlat,nlev_t_max),
     x         qp(nlon,nlat,nlev_t_max),
     x        rhp(nlon,nlat,nlev_t_max),
     x         up(nlon,nlat,nlev_t_max),
     x         vp(nlon,nlat,nlev_t_max)
c
c-------------------------------------------------------------------------------c
c local declarations
c
      integer jlev
      real fi(nlon,nlat,nlev+1),
     x     rh(nlon,nlat,nlev)
c
c-------------------------------------------------------------------------------
c
c calculate geopotential
c
      call gpocom(fis,ps,t,q,fi,ah,bh,nlon,nlat,nlev)
c
c-------------------------------------------------------------------------------
c
c calculate relative humidity
c
      call qtorh(q,rh,t,ps,af,bf,nlon,nlat,nlev)
c
c-------------------------------------------------------------------------------
c
c vertical interpolation of wind components, relative humidity
c                           temperature and geopotential 
c
      do jlev=1,nlev_t
c
         call xpint(ps,u,nlon,nlat,nlev,
     x              100.*pres(jlev),up(1,1,jlev),1.0,
     x              af,bf)
c
         call xpint(ps,v,nlon,nlat,nlev,
     x              100.*pres(jlev),vp(1,1,jlev),1.0,
     x              af,bf)
c
         call xpint(ps,q,nlon,nlat,nlev,
     x              100.*pres(jlev),qp(1,1,jlev),1.0,
     x              af,bf)
c
         call xpint(ps,rh,nlon,nlat,nlev,
     x              100.*pres(jlev),rhp(1,1,jlev),1.0,
     x              af,bf)
c
         call tpint(t,ps,ts,fis,nlon,nlat,nlev,
     x              100.*pres(jlev),tp(1,1,jlev),af,bf)
c
         call fipint(fi,ps,fis,ts,t,nlon,nlat,nlev,
     x               100.*pres(jlev),fip(1,1,jlev),
     x               ah,bh,bf)
c
      end do
c
c-------------------------------------------------------------------------------
c
      return
c
      end
