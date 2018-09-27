! Library:phys $RCSfile: TABDEF.f,v $, $Revision: 1.3 $
! checked in by $Author: ColinJones $ at $Date: 2004/06/28 07:'u':10 $
! $State: Exp $, $Locker:  $
! $Log: TABDEF.f,v $
! Revision 1.3  2004/06/28 07:'u':10  ColinJones
! (HIRLAM version 6.3.3)
! Transition of esat over ice/water now between 0 and -23 (was -15)
!
! Revision 1.2  2003/06/02 07:08:29  CFortelius
! (HIRLAM version 6.1.1)
! Saturation vapour pressure with respect to water and ice added
!
! Revision 1.1  1996/10/16 15:08:'u'  GCats
! Created from phys.apl, HIRLAM version 2.5.8, by Gerard Cats
!
!<A NAME="header">
      subroutine tabdef

      use glkind, only: jpim,jprb
#ifndef ESATSFUN
!
!     give values to table for saturation pressure and for d(es)/dt
!--------------------------------------------------------------------
#include "ESCOM.inc"
!
!
!--------------------------------------------------------------------
!
      integer(kind=jpim) jk
      real(kind=jprb) zdiv,ztemp
!
!-------------------------------------------------------------------
!
! define saturation pressure function to make vectorisation possible
!      Gerard Cats  KNMI    24 September 1992
!
      real(kind=jprb) esatw,desdtw,esati,desdti,esat,desdt,tt,          &
     &                zc2,zc4,zes
      real(kind=jprb) c1es,c2es,c2is,c3es,c4es,c4is

!     constants used in saturation vapour pressure calculations

      parameter (                                                       &
     &    c1es=610.78_jprb,                                             &
     &    c2es=17.269_jprb,                                             &
     &    c2is=21.875_jprb,                                             &
     &    c3es=273.16_jprb,                                             &
     &    c4es=35.86_jprb,                                              &
     &    c4is=7.66_jprb                                                &
     &)
!
!gj080304  zc2(tt)=c2is + min(1.,max(0._jprb,(tt-c3es+15)/15.))*( c2es-c2is )
!gj080304  zc4(tt)=c4is + min(1.,max(0._jprb,(tt-c3es+15)/15.))*( c4es-c4is )
      zc2(tt)=c2is +                                                    &
     & min(1._jprb,max(0._jprb,(tt-c3es+23)/23._jprb))*( c2es-c2is )
      zc4(tt)=c4is +                                                    &
     & min(1._jprb,max(0._jprb,(tt-c3es+23)/23._jprb))*( c4es-c4is )

      esatw(tt)=c1es*exp(c2es*(tt-c3es)/(tt-c4es))
      esati(tt)=c1es*exp(c2is*(tt-c3es)/(tt-c4is))

      zes(tt)=zc2(tt)*(tt-c3es)/(tt-zc4(tt))
      esat(tt)=c1es*exp(zes(tt))
      desdt(tt)=c1es*exp(zes(tt))*zc2(tt)*(c3es-zc4(tt))/(tt-zc4(tt))**2

! pure saturation pressure over water
      desdtw(tt)=                                                       &
     &c1es*exp(c2es*(tt-c3es)/(tt-c4es))*c2es*(c3es-c4es)/(tt-c4es)**2
! pure saturation pressure over ice (Has no meaning for T > 0 C)
      desdti(tt)=                                                       &
     &c1es*exp(c2is*(tt-c3es)/(tt-c4is))*c2is*(c3es-c4is)/(tt-c4is)**2
!
!-----------------------------------------------------------------------
!
      zdiv = 1._jprb/xndegr
!
      do jk=nstart,nstop
         ztemp = float(jk)*zdiv
         estab(jk) = esat(ztemp)
         destab(jk) = desdt(ztemp)

         if( ztemp .lt. 36)then
!           Avoid division by zero in tt-c4is or tt-c4es :
            estabw(jk) = 0._jprb
            destabw(jk) = 0._jprb

            estabi(jk) = 0._jprb
            destabi(jk) = 0._jprb
         else

            estabw(jk) = esatw(ztemp)
            destabw(jk) = desdtw(ztemp)

            estabi(jk) = esati(ztemp)
            destabi(jk) = desdti(ztemp)
         endif

         if (ztemp .gt. 273.15_jprb) then
!           Avoid ice calculation above freezing level:
            estabi(jk) = esatw(ztemp)
            destabi(jk) = desdtw(ztemp)
         endif

      end do
!
!-----------------------------------------------------------------------
#endif
!
      return
      end subroutine tabdef
