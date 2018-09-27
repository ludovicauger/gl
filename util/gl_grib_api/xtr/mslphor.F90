!  HF 3/8 2004.
!  Calculation of mean sea level pressure using horizontal inter-
!  polation; a simplification of the code in fiscoflt.f.

      subroutine mslphor(nlon,nlat,nlev,toplev,                         &
     &                   fis,pf,ph,t,q,pmsl)

      use glkind, only: jpim,jprb
      implicit none

      integer(kind=jpim) nlon,nlat,nlev,toplev
      real(kind=jprb)                                                   &
     &     fis(nlon*nlat),                                              &
     &     pf(nlon*nlat,toplev:nlev),                                   &
     &     ph(nlon*nlat,toplev:nlev+1),                                 &
     &     t(nlon*nlat,toplev:nlev),                                    &
     &     q(nlon*nlat,toplev:nlev),                                    &
     &     pmsl(nlon*nlat)


      integer(kind=jpim) nhor,i,j
      real(kind=jprb)                                                   &
     &     phi(nlon*nlat,toplev:nlev),                                  &
     &     reflev,                                                      &
     &     del_pf(nlon*nlat)

      nhor=nlon*nlat
      reflev=0._jprb

!  Geopotential on model (full) levels:

      call geopot3d(nlon*nlat,nlev,toplev,ph,pf,t,q,fis,phi)

!  Nabla^2 of pf at constant geopotential corresponding to nlev-3:

      call nabla2hlev(nlon,nlat,nlev,toplev,reflev,phi,pf,del_pf)

!  Gauss-Seidel iterations to obtain a modified pmsl:

      do j=1,30
         call gausiter1d(nlon,nlat,del_pf,pmsl)
      enddo

      do j=1,20
         call gausiter2d(nlon,nlat,del_pf,pmsl)
      enddo

!  Set boundary values:

      do i=1,nlon
         pmsl(i)=1.5_jprb*pmsl(i+nlon)-0.5_jprb*pmsl(i+2*nlon)
      enddo

      do i=nhor-nlon+1,nhor
         pmsl(i)=1.5_jprb*pmsl(i-nlon)-0.5_jprb*pmsl(i-2*nlon)
      enddo

      do i=1,nhor-nlon+1,nlon
         pmsl(i)=1.5_jprb*pmsl(i+1)-0.5_jprb*pmsl(i+2)
      enddo

      do i=nlon,nhor-nlon,nlon
         pmsl(i)=1.5_jprb*pmsl(i-1)-0.5_jprb*pmsl(i-2)
      enddo

      pmsl(1)=0.5_jprb*(pmsl(2)+pmsl(nlon+1))
      pmsl(nlon)=0.5_jprb*(pmsl(2*nlon)+pmsl(nlon-1))
      pmsl(nhor)=0.5_jprb*(pmsl(nhor-nlon)+pmsl(nhor-1))
      pmsl(nhor-nlon+1)=0.5_jprb*(pmsl(nhor-nlon+2)+pmsl(nhor-2*nlon+1))

      return
      end subroutine mslphor
