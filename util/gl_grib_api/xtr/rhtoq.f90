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
      real(kind=jprb) xndegr
      integer(kind=jpim) nstart,nstop
!
      parameter (xndegr=100._jprb,nstart=1316,nstop=37316)
!
      real(kind=jprb) estab,destab,estab_water
!
      common/comtab/estab(nstart:nstop),destab(nstart:nstop),           &
     &              estab_water(nstart:nstop)
!
!--------------------------------------------------------------------
!
!
      real(kind=jprb) esat,esat_water,desdt,tt
!
      esat(tt)=estab(nint(xndegr*tt))
      esat_water(tt)=estab_water(nint(xndegr*tt))
      desdt(tt)=destab(nint(xndegr*tt))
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
         zes = esat_water( t(khor) )
         q(khor) = epsilo * rh(khor) * zes / ( p * 100._jprb )
      end do
!
!-------------------------------------------------------------------
!
      RETURN
      END SUBROUTINE rhtoq
