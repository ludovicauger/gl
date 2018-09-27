      subroutine precal(nlon,nlat,nlev,toplev,                          &
     &                  nlev_t,                                         &
     &                  fis,ps,ts,t,td,                                 &
     &                  q,u,v,rh,                                       &
     &                  lhave_rh,af,bf,ah,bh,                           &
     &                  pres,                                           &
     &                  fip,tp,tdp,rhp,up,vp,qp)
!
      use glkind, only: jpim,jprb
      implicit none
!
!-------------------------------------------------------------------------------
!
      integer(kind=jpim) nlon,nlat,nlev,toplev
      real(kind=jprb) fis(nlon,nlat),                                   &
     &      ps(nlon,nlat),                                              &
     &      ts(nlon,nlat),                                              &
     &       t(nlon,nlat,toplev:nlev),                                  &
     &       td(nlon,nlat,toplev:nlev),                                 &
     &       q(nlon,nlat,toplev:nlev),                                  &
     &       u(nlon,nlat,toplev:nlev),                                  &
     &       v(nlon,nlat,toplev:nlev)
      real(kind=jprb) af(nlev),                                         &
     &     bf(nlev),                                                    &
     &     ah(nlev+1),                                                  &
     &     bh(nlev+1)
      integer(kind=jpim) nlev_t
      real(kind=jprb)   pres(nlev_t),                                   &
     &        fip(nlon,nlat,nlev_t),                                    &
     &         tp(nlon,nlat,nlev_t),                                    &
     &         tdp(nlon,nlat,nlev_t),                                   &
     &         qp(nlon,nlat,nlev_t),                                    &
     &        rhp(nlon,nlat,nlev_t),                                    &
     &         up(nlon,nlat,nlev_t),                                    &
     &         vp(nlon,nlat,nlev_t)
      logical lhave_rh
!
!-------------------------------------------------------------------------------c
! local declarations
!
      integer(kind=jpim) jlev
      real(kind=jprb) fi(nlon,nlat,toplev:nlev+1),                      &
     &     rh(nlon,nlat,toplev:nlev)
!
!-------------------------------------------------------------------------------
!
! calculate geopotential
!
      call gpocom(fis,ps,t,q,fi,ah,bh,                                  &
     &            nlon,nlat,nlev,toplev)

!
!-------------------------------------------------------------------------------
!
! calculate relative humidity
!
      if(.not.lhave_rh)then
        call qtorh(q,rh,t,ps,af,bf,                                     &
     &       nlon,nlat,nlev,toplev)
      endif
!
!-------------------------------------------------------------------------------
!
! vertical interpolation of wind components, relative humidity
!                           temperature and geopotential
!

      do jlev=1,nlev_t
!
         call xpint(ps,u,nlon,nlat,nlev,toplev,                         &
     &              100._jprb*pres(jlev),up(:,:,jlev),1.0_jprb,         &
     &              af,bf)
!
         call xpint(ps,v,nlon,nlat,nlev,toplev,                         &
     &              100._jprb*pres(jlev),vp(1,1,jlev),1.0_jprb,         &
     &              af,bf)
!
         call xpint(ps,q,nlon,nlat,nlev,toplev,                         &
     &              100._jprb*pres(jlev),qp(1,1,jlev),1.0_jprb,         &
     &              af,bf)
!
         call xpint(ps,rh,nlon,nlat,nlev,toplev,                        &
     &              100._jprb*pres(jlev),rhp(1,1,jlev),1.0_jprb,        &
     &              af,bf)
!
         call tpint(t,ps,ts,fis,nlon,nlat,nlev,toplev,                  &
     &              100._jprb*pres(jlev),tp(1,1,jlev),af,bf)
!
         call tpint(td,ps,ts,fis,nlon,nlat,nlev,toplev,                 &
     &              100._jprb*pres(jlev),tdp(1,1,jlev),af,bf)
!
         call fipint(fi,ps,fis,ts,nlon,nlat,nlev,toplev,                &
     &               100._jprb*pres(jlev),fip(1,1,jlev),                &
     &               ah,bh)
!
      end do
!
!-------------------------------------------------------------------------------
!
      return
!
      end subroutine precal
