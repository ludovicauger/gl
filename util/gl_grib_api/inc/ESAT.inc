! Library:phys $RCSfile: ESAT.inc,v $, $Revision: 1.2 $
! checked in by $Author: CFortelius $ at $Date: 2003/06/02 07:09:01 $
! $State: Exp $, $Locker:  $
! $Log: ESAT.inc,v $
! Revision 1.2  2003/06/02 07:09:01  CFortelius
! (HIRLAM version 6.1.1)
! Saturation vapour pressure with respect to water and ice added
!
! Revision 1.2  1999/11/15 08:24:19  BentHSass
! function PECOR, used for saturation spec. hum. at low pressure
!
! Revision 1.1  1996/10/16 15:08:'u'  GCats
! Created from phys.apl, HIRLAM version 2.5.8, by Gerard Cats
!
!<A NAME="header">
!
!RJ      real(kind=jprb) zc5p,zc6e
!     real(kind=jprb) pp,pecor
!-------------------------------------------------------------------
!RJ      parameter (                                                       &
!RJ     &    zc5p=10000._jprb                                              &
!RJ     &   ,zc6e=0.378_jprb                                               &
!RJ     &)
      real(kind=jprb) esat,tt
      real(kind=jprb) esatw,desdtw,esati,desdti,desdt
!
      esat(tt)=estab(nint(xndegr*tt))
      desdt(tt)=destab(nint(xndegr*tt))
      esatw(tt)=estabw(nint(xndegr*tt))
      desdtw(tt)=destabw(nint(xndegr*tt))
      esati(tt)=estabi(nint(xndegr*tt))
      desdti(tt)=destabi(nint(xndegr*tt))
!     ------------------------------------------------------------
!     Definition of function 'pecor(pp,tt)'
!     The function is intended for handling
!     the computation of saturation specific humidity
!     at low pressures in the atmosphere.
!     The saturation specific humidity QSAT will
!     then be computed as :
!     QSAT=0.622*esat(tt)/pecor(pp,tt)
!
!     The full unapproxipated formula is
!     QSAT=0.622*esat(tt)/( pp -(1-0.622)*esat(tt) )
!
!     For very low pressures together with high temperatures
!     (physically unrealistic)
!     the formula does not behave well since the denominator
!     can in principle become zero or negative.
!     ------------------------------------------------------------
!
!     zfracp(pp)=min( pp, zc5p )/zc5p
!     pecor(pp,tt)=pp -zfracp(pp)*zc6e*esat(tt)
!
!     ------------------------------------------------------------
