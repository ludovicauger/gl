! Library:LibName $RCSfile$, $Revision: 4604 $
! checked in by $Author: towil $ at $Date: 2006-07-20 16:52:54 +0200 (Thu, 20 Jul 2006) $
! $State$, $Locker$
! $Log$
! Revision 1.1  2005/10/25 19:15:24  cats
! Henrik Feddersen: Horizontal reduction of pressure to mean sea level. See Newsletter 46. Thanks to Carl Fortelius.
!

!<A NAME="header">
!  HF 3/8 2004.
!  Nabla^2 of f at constant geopotential corresponding to specified
!  reference level or nlev-3, whichever is closer to the ground.

      subroutine nabla2hlev(nlon,nlat,nlev,reflev,reffld,f,del_f)

      use glkind, only: jpim,jprb
      implicit none

      integer(kind=jpim)                                                &
     &     nlon,nlat,nlev,nhor,i,i2,ilev,jlev,j,k

      real(kind=jprb)                                                   &
     &     reflev,zref,z1
      real(kind=jprb)                                                   &
     &     reffld(nlon*nlat,nlev),                                      &
     &     f(nlon*nlat,nlev),                                           &
     &     del_f(nlon*nlat)
      real(kind=jprb)                                                   &
     &     dfdx(nlon*nlat),                                             &
     &     dfdy(nlon*nlat),                                             &
     &     d2fdx2(nlon*nlat),                                           &
     &     d2fdy2(nlon*nlat)

!  Find vertical levels, ilev and jlev, corresponding to reflev
!  for two neighbour grid points:

      nhor=nlon*nlat
      do i=1,nhor-1
         i2=i+1

         ilev=nlev-3
         jlev=ilev
         do while ( reffld(i,ilev).lt.reflev )
            ilev=ilev-1
         enddo
         do while ( reffld(i2,jlev).lt.reflev )
            jlev=jlev-1
         enddo

!  Find ilev at same height as jlev:

         ilev=nlev-3
         zref=reffld(i2,jlev)
         do while ( reffld(i,ilev).lt.zref )
            ilev=ilev-1
         enddo
         zref=reffld(i,ilev)
         do while ( reffld(i2,jlev-1).lt.zref )
            jlev=jlev-1
         enddo

!  Interpolation weight:

         z1=(zref-reffld(i2,jlev))/(reffld(i2,jlev-1)-reffld(i2,jlev))

!  First derivative:

         dfdx(i)=z1*f(i2,jlev-1)+(1._jprb-z1)*f(i2,jlev)-f(i,ilev)
      enddo

!  Repeat in y-direction:

      do i=1,nhor-nlon
         i2=i+nlon

         ilev=nlev-3
         jlev=ilev
         do while ( reffld(i,ilev).lt.reflev )
            ilev=ilev-1
         enddo
         do while ( reffld(i2,jlev).lt.reflev )
            jlev=jlev-1
         enddo

         ilev=nlev-3
         zref=reffld(i2,jlev)
         do while ( reffld(i,ilev).lt.zref )
            ilev=ilev-1
         enddo
         zref=reffld(i,ilev)
         do while ( reffld(i2,jlev-1).lt.zref )
            jlev=jlev-1
         enddo

         z1=(zref-reffld(i2,jlev))/(reffld(i2,jlev-1)-reffld(i2,jlev))

         dfdy(i)=z1*f(i2,jlev-1)+(1._jprb-z1)*f(i2,jlev)-f(i,ilev)
      enddo

!  Set derivatives to zero at eastern and southern boundaries:

      do i=nlon,nhor,nlon
         dfdx(i)=0._jprb
      enddo
      do i=nhor-nlon+1,nhor
         dfdy(i)=0._jprb
      enddo

!  Second derivatives:

      do i=1,nhor
         d2fdx2(i)=0._jprb
         d2fdy2(i)=0._jprb
      enddo

      do j=2,nlat-1
         do i=2,nlon-1
            k=i+nlon*(j-1)
            d2fdx2(k)=dfdx(k)-dfdx(k-1)
            d2fdy2(k)=dfdy(k)-dfdy(k-nlon)
         enddo
      enddo

!  ... at boundaries:

      do i=2,nlon-1
         d2fdx2(i)=dfdx(i)-dfdx(i-1)
      enddo
      do i=nhor-nlon+2,nhor-1
         d2fdx2(i)=dfdx(i)-dfdx(i-1)
      enddo
      do i=nlon+1,nhor-2*nlon+1
         d2fdy2(i)=dfdy(i)-dfdy(i-nlon)
      enddo
      do i=2*nlon,nhor-nlon
         d2fdy2(i)=dfdy(i)-dfdy(i-nlon)
      enddo

!  Return d2fdx2+d2fdy2:

      do i=1,nhor
         del_f(i)=d2fdx2(i)+d2fdy2(i)
      enddo

      return
      end
