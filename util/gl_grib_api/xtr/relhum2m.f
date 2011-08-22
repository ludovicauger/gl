#ifdef NOTYETFIXED
c Library:ver $RCSfile: relhum2m.F,v $, $Revision: 3.3 $ 
c checked in by $Author: ksm $ at $Date: 2001/03/07 07:34:00 $ 
c $State: Exp $, $Locker:  $ 
c $Log: relhum2m.F,v $
c Revision 3.3  2001/03/07 07:34:00  ksm
c NG: Inconsitancy with VAR code corrected.
c
c Revision 3.2  1999/11/03 10:44:09  ksm
c NG+LB: esat_water inserted.
c
c Revision 3.1  1999/09/21 12:38:05  hirvda
c RCS introduced in hirvda.
c 

C<A NAME="header"> 
      SUBROUTINE relhum2m(ts,t2m,q2m,ps,rh2m,nlon,nlat)
C
      USE glkind, ONLY: jpim,jprb
      IMPLICIT NONE
C
C-------------------------------------------------------------------
C
      integer(kind=jpim) nlon,nlat
c
      real(kind=jprb)   ts(nlon*nlat),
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
      real(kind=jprb) epsilo,gravit,rair,zepsm1,zes,p2m,tvirt
c
c-----------------------------------------------------------------
c
      nhor   = nlon*nlat
      epsilo = 0.622_jprb
      gravit = 9.80665_jprb
      rair   = 287.04_jprb
      zepsm1 = 1._jprb/epsilo - 1._jprb
c
      do khor=1,nhor
c
         tvirt = 0.5_jprb*(t2m(khor)+ts(khor))*
     x           (1._jprb+zepsm1*q2m(khor))
         p2m = ps(khor) * exp( - gravit*2._jprb/(rair*tvirt) )
         zes = esat_water( t2m(khor) )
         rh2m(khor) = p2m*q2m(khor)/(epsilo*zes)
c
      end do
C
C-------------------------------------------------------------------
C
      RETURN
      END
#endif
