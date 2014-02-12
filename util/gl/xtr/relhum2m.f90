! Library:ver $RCSfile: relhum2m.F,v $, $Revision: 3.3 $
! checked in by $Author: ksm $ at $Date: 2001/03/07 07:34:00 $
! $State: Exp $, $Locker:  $
! $Log: relhum2m.F,v $
! Revision 3.3  2001/03/07 07:34:00  ksm
! NG: Inconsitancy with VAR code corrected.
!
! Revision 3.2  1999/11/03 10:44:09  ksm
! NG+LB: esat_water inserted.
!
! Revision 3.1  1999/09/21 12:38:05  hirvda
! RCS introduced in hirvda.
!

!<A NAME="header">
      SUBROUTINE relhum2m(ts,t2m,q2m,ps,rh2m,nlon,nlat)
!
      USE glkind, ONLY: jpim,jprb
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
      real(kind=jprb) epsilo,gravit,rair,zepsm1,zes,p2m,tvirt
!
!-----------------------------------------------------------------
!
      nhor   = nlon*nlat
      epsilo = 0.622_jprb
      gravit = 9.80665_jprb
      rair   = 287.04_jprb
      zepsm1 = 1._jprb/epsilo - 1._jprb
!
      do khor=1,nhor
!
         tvirt = 0.5_jprb*(t2m(khor)+ts(khor))*                         &
     &           (1._jprb+zepsm1*q2m(khor))
         p2m = ps(khor) * exp( - gravit*2._jprb/(rair*tvirt) )
         zes = esat_water( t2m(khor) )
         rh2m(khor) = p2m*q2m(khor)/(epsilo*zes)
!
      end do
!
!-------------------------------------------------------------------
!
      RETURN
      END
