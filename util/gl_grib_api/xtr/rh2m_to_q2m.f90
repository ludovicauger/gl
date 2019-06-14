      SUBROUTINE rh2m_to_q2m(t2m,q2m,ps,rh2m,nlon,nlat)

      USE glkind,    ONLY : jpim,jprb
      USE konstants, ONLY : epsilo
!
      IMPLICIT NONE
!
!-------------------------------------------------------------------
!
      integer(kind=jpim) nlon,nlat
!
      real(kind=jprb)                                                   &
     &      t2m(nlon*nlat),                                             &
     &      q2m(nlon*nlat),                                             &
     &       ps(nlon*nlat),                                             &
     &     rh2m(nlon*nlat)
!
!-----------------------------------------------------------------
!
! Saturation vapour pressure tables and functions
!
 
#include "ESCOM.inc"
#include "ESAT.inc"
 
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
         zes = esatw( t2m(khor) )
         q2m(khor) = epsilo * rh2m(khor) * zes / ps(khor)
      end do
!
!-------------------------------------------------------------------
!
      RETURN
      END SUBROUTINE rh2m_to_q2m
