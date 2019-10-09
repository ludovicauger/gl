      SUBROUTINE rhtoq(t,q,p,rh,nlon,nlat)

      USE glkind,           ONLY : jpim,jprb
      USE konstants,        ONLY : epsilo
!
      IMPLICIT NONE

!
!-------------------------------------------------------------------
!
      integer(kind=jpim) nlon,nlat
!
      real(kind=jprb)   t(nlon*nlat),                                   &
     &       q(nlon*nlat),                                              &
     &      rh(nlon*nlat),p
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
      real(kind=jprb) zepsm1,zes
!
!-----------------------------------------------------------------
!
      nhor   = nlon*nlat
      zepsm1 = 1._jprb/epsilo - 1._jprb
!
      do khor=1,nhor
         zes = esatw( t(khor) )
         q(khor) = epsilo * rh(khor) * zes / ( p * 100._jprb )
      end do
!
!-------------------------------------------------------------------
!
      RETURN
      END SUBROUTINE rhtoq
