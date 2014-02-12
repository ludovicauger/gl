! Library:LibName $RCSfile$, $Revision: 4604 $
! checked in by $Author: towil $ at $Date: 2006-07-20 16:52:54 +0200 (Thu, 20 Jul 2006) $
! $State$, $Locker$
! $Log$
! Revision 1.1  2005/10/25 19:15:24  cats
! Henrik Feddersen: Horizontal reduction of pressure to mean sea level. See Newsletter 46. Thanks to Carl Fortelius.
!

!<A NAME="header">
!  HF 3/8 2004.
!  Gauss-Seidel iteration at boundaries (1d) and in the interior
!  of the domain (2d).

      subroutine gausiter1d(nlon,nlat,del_f,f)

      use glkind, only: jpim,jprb
      implicit none

      integer(kind=jpim) nlon,nlat

      real(kind=jprb)                                                   &
     &     del_f(nlon*nlat),                                            &
     &     f(nlon*nlat)

      integer(kind=jpim) i,nhor

      nhor=nlon*nlat
      do i=2,nlon-1
         f(i)=0.5_jprb*(f(i+1)+f(i-1)-del_f(i))
      enddo
      do i=nhor-nlon+2,nhor-1
         f(i)=0.5_jprb*(f(i+1)+f(i-1)-del_f(i))
      enddo
      do i=nlon+1,nhor-2*nlon+1,nlon
         f(i)=0.5_jprb*(f(i+nlon)+f(i-nlon)-del_f(i))
      enddo
      do i=2*nlon,nhor-nlon,nlon
         f(i)=0.5_jprb*(f(i+nlon)+f(i-nlon)-del_f(i))
      enddo

      return
      end


      subroutine gausiter2d(nlon,nlat,del_f,f)

      use glkind, only: jpim,jprb
      implicit none

      integer(kind=jpim) nlon,nlat
      real(kind=jprb)                                                   &
     &     del_f(nlon*nlat),                                            &
     &     f(nlon*nlat)

      integer(kind=jpim) nhor,i,j,k
      nhor=nlon*nlat
      do j=2,nlat-1
         do i=2,nlon-1
            k=i+nlon*(j-1)
            f(k)=0.25_jprb*(f(k+1)+f(k-1)+f(k+nlon)+f(k-nlon)-del_f(k))
         enddo
      enddo

      return
      end
