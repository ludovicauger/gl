!  HF 3/8 2004.
!  Calculation of geopotential on model (full) levels
!  (copied from JUJ's comfis3d.f)

      subroutine geopot3d(nhor,nlev,toplev,                             &
     &                    ph,pf,t,q,fis,phi)

      use glkind, only: jpim,jprb
      use konstants, only : epsilo,rair

      implicit none

      integer(kind=jpim) :: nhor,nlev,jk,i,toplev

      real(kind=jprb)                                                   &
     &     fis(nhor),                                                   &
     &     pf(nhor,toplev:nlev),                                        &
     &     ph(nhor,toplev:nlev+1),                                      &
     &     t(nhor,toplev:nlev),                                         &
     &     q(nhor,toplev:nlev),                                         &
     &     phi(nhor,toplev:nlev)

      real(kind=jprb) :: zepsm1,tlapse,tv

      zepsm1 = 1._jprb/epsilo - 1._jprb
      tlapse = 0.0065_jprb

!*    calculate 2 levels for vertical interpolation
!*    and store them in phi:

      jk=nlev
      do i=1,nhor
         tv=(1._jprb+zepsm1*q(i,jk))*t(i,jk)
         phi(i,jk)=fis(i)+log( ph(i,jk+1)/pf(i,jk) )*rair*tv
      enddo
      do jk=nlev-1,toplev,-1
         do i=1,nhor
            tv=(1._jprb+zepsm1*q(i,jk))*t(i,jk)                         &
     &           +(1._jprb+zepsm1*q(i,jk+1))*t(i,jk+1)
            phi(i,jk)=phi(i,jk+1)                                       &
     &           +log( pf(i,jk+1)/pf(i,jk) )*rair*tv*0.5_jprb
         enddo
      enddo

      return
      end subroutine geopot3d
