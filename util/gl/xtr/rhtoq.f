      SUBROUTINE rhtoq(t,q,p,rh,nlon,nlat)

      USE constants
C
      IMPLICIT NONE

C
C-------------------------------------------------------------------
C
      integer nlon,nlat
c
      real   t(nlon*nlat),
     x       q(nlon*nlat),
     x      rh(nlon*nlat),p
C
C-----------------------------------------------------------------
C
      real xndegr
      integer nstart,nstop
c
      parameter (xndegr=100.,nstart=1316,nstop=37316)
c
      real estab,destab,estab_water
c
      common/comtab/estab(nstart:nstop),destab(nstart:nstop),
     x              estab_water(nstart:nstop)
c
C--------------------------------------------------------------------
C
c
      real esat,esat_water,desdt,tt
c
      esat(tt)=estab(nint(xndegr*tt))
      esat_water(tt)=estab_water(nint(xndegr*tt))
      desdt(tt)=destab(nint(xndegr*tt))
C
C-----------------------------------------------------------------
C
      integer nhor,khor
      real zepsm1,zes,p2m,tvirt
c
c-----------------------------------------------------------------
c
      nhor   = nlon*nlat
      zepsm1 = 1./epsilo - 1.
c
      do khor=1,nhor
         zes = esat_water( t(khor) )
         q(khor) = epsilo * rh(khor) * zes / ( p * 100. )
      end do
C
C-------------------------------------------------------------------
C
      RETURN
      END
