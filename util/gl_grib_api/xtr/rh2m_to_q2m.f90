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
         zes = esat_water( t2m(khor) )
         q2m(khor) = epsilo * rh2m(khor) * zes / ps(khor)
      end do
!
!-------------------------------------------------------------------
!
      RETURN
      END SUBROUTINE rh2m_to_q2m
