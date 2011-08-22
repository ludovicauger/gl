#ifdef NOTYETFIXED
      subroutine precal(nlon,nlat,nlev,fis,ps,ts,t,td,q,u,v,
     x                  rh,lhave_rh,af,bf,ah,bh,
     x                  nlev_t,pres,fip,tp,tdp,rhp,up,vp,qp)
c
      use glkind, only: jpim,jprb
      implicit none
c
c-------------------------------------------------------------------------------
c
      integer(kind=jpim) nlon,nlat,nlev
      real(kind=jprb) fis(nlon,nlat),
     x      ps(nlon,nlat),
     x      ts(nlon,nlat),
     x       t(nlon,nlat,nlev),
     x       td(nlon,nlat,nlev),
     x       q(nlon,nlat,nlev),
     x       u(nlon,nlat,nlev),
     x       v(nlon,nlat,nlev)
      real(kind=jprb) af(nlev),
     x     bf(nlev),
     x     ah(nlev+1),
     x     bh(nlev+1)
      integer(kind=jpim) nlev_t
      real(kind=jprb)   pres(nlev_t),
     x        fip(nlon,nlat,nlev_t),
     x         tp(nlon,nlat,nlev_t),
     x         tdp(nlon,nlat,nlev_t),
     x         qp(nlon,nlat,nlev_t),
     x        rhp(nlon,nlat,nlev_t),
     x         up(nlon,nlat,nlev_t),
     x         vp(nlon,nlat,nlev_t)
      logical lhave_rh
c
c-------------------------------------------------------------------------------c
c local declarations
c
      integer(kind=jpim) jlev
      real(kind=jprb) fi(nlon,nlat,nlev+1),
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
      if(.not.lhave_rh)then
      call qtorh(q,rh,t,ps,af,bf,nlon,nlat,nlev)
      endif
c
c-------------------------------------------------------------------------------
c
c vertical interpolation of wind components, relative humidity
c                           temperature and geopotential 
c
      do jlev=1,nlev_t
c
         call xpint(ps,u,nlon,nlat,nlev,
     x              100._jprb*pres(jlev),up(:,:,jlev),1.0_jprb,
     x              af,bf)
c
         call xpint(ps,v,nlon,nlat,nlev,
     x              100._jprb*pres(jlev),vp(1,1,jlev),1.0_jprb,
     x              af,bf)
c
         call xpint(ps,q,nlon,nlat,nlev,
     x              100._jprb*pres(jlev),qp(1,1,jlev),1.0_jprb,
     x              af,bf)
c
         call xpint(ps,rh,nlon,nlat,nlev,
     x              100._jprb*pres(jlev),rhp(1,1,jlev),1.0_jprb,
     x              af,bf)
c
         call tpint(t,ps,ts,fis,nlon,nlat,nlev,
     x              100._jprb*pres(jlev),tp(1,1,jlev),af,bf)
c
         call tpint(td,ps,ts,fis,nlon,nlat,nlev,
     x              100._jprb*pres(jlev),tdp(1,1,jlev),af,bf)
c
         call fipint(fi,ps,fis,ts,nlon,nlat,nlev,
     x               100._jprb*pres(jlev),fip(1,1,jlev),
     x               ah,bh)
c
      end do
c
c-------------------------------------------------------------------------------
c
      return
c
      end
#endif
