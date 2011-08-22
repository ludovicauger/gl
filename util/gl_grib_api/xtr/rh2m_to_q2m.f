#ifdef NOTYETFIXED
      SUBROUTINE rh2m_to_q2m(t2m,q2m,ps,rh2m,nlon,nlat)

      USE glkind, ONLY: jpim,jprb
      USE konstants
C
      IMPLICIT NONE
C
C-------------------------------------------------------------------
C
      integer(kind=jpim) nlon,nlat
c
      real(kind=jprb)   
     x      t2m(nlon*nlat),
     x      q2m(nlon*nlat),
     x       ps(nlon*nlat),
     x     rh2m(nlon*nlat)
C
C-----------------------------------------------------------------
C
      real(kind=jprb) xndegr
      integer(kind=jpim) nstart,nstop
c
      parameter (xndegr=100._jprb,nstart=1316,nstop=37316)
c
      real(kind=jprb) estab,destab,estab_water
c
      common/comtab/estab(nstart:nstop),destab(nstart:nstop),
     x              estab_water(nstart:nstop)
c
C--------------------------------------------------------------------
C
c
      real(kind=jprb) esat,esat_water,desdt,tt
c
      esat(tt)=estab(nint(xndegr*tt))
      esat_water(tt)=estab_water(nint(xndegr*tt))
      desdt(tt)=destab(nint(xndegr*tt))
C
C-----------------------------------------------------------------
C
      integer(kind=jpim) nhor,khor
      real(kind=jprb) zepsm1,zes
c
c-----------------------------------------------------------------
c
      nhor   = nlon*nlat
      zepsm1 = 1._jprb/epsilo - 1._jprb
c
      do khor=1,nhor
         zes = esat_water( t2m(khor) )
         q2m(khor) = epsilo * rh2m(khor) * zes / ps(khor)
      end do
C
C-------------------------------------------------------------------
C
      RETURN
      END
#endif
