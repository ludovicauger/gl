      SUBROUTINE relhum2m(ts,t2m,q2m,ps,rh2m,nlon,nlat)
!
      USE glkind, ONLY: jpim,jprb
      USE konstants, ONLY : gravit,epsilo,rair

      IMPLICIT NONE
!
!-------------------------------------------------------------------
!
      integer(kind=jpim) nlon,nlat
!
      real(kind=jprb)   ts(nlon*nlat),                                  &
     &      t2m(nlon*nlat),                                             &
     &      q2m(nlon*nlat),                                             &
     &       ps(nlon*nlat),                                             &
     &     rh2m(nlon*nlat)
!
!-----------------------------------------------------------------
!
! Saturation vapour pressure tables and functions
 
#include "ESCOM.inc"
#include "ESAT.inc"
 
!
!-----------------------------------------------------------------
!
      integer(kind=jpim) nhor,khor
      real(kind=jprb) zepsm1,zes,p2m,tvirt
!
!-----------------------------------------------------------------
!
      nhor   = nlon*nlat
      zepsm1 = 1._jprb/epsilo - 1._jprb
!
      do khor=1,nhor
!
         tvirt = 0.5_jprb*(t2m(khor)+ts(khor))*                         &
     &           (1._jprb+zepsm1*q2m(khor))
         p2m = ps(khor) * exp( - gravit*2._jprb/(rair*tvirt) )
         zes = esatw( t2m(khor) )
         rh2m(khor) = p2m*q2m(khor)/(epsilo*zes)
!
      end do
!
!-------------------------------------------------------------------
!
      RETURN
      END SUBROUTINE relhum2m
