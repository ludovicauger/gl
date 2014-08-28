c Library:phys $RCSfile: ESAT.inc,v $, $Revision: 1.2 $
c checked in by $Author: CFortelius $ at $Date: 2003/06/02 07:09:01 $
c $State: Exp $, $Locker:  $
c $Log: ESAT.inc,v $
c Revision 1.2  2003/06/02 07:09:01  CFortelius
c (HIRLAM version 6.1.1)
c Saturation vapour pressure with respect to water and ice added
c
c Revision 1.2  1999/11/15 08:24:19  BentHSass
c function PECOR, used for saturation spec. hum. at low pressure
c
c Revision 1.1  1996/10/16 15:08:'u'  GCats
c Created from phys.apl, HIRLAM version 2.5.8, by Gerard Cats
c
C<A NAME="header">
C
      real(kind=jprb) zc5p,zc6e
c     real(kind=jprb) pp,pecor
c-------------------------------------------------------------------
      parameter (
     +    zc5p=10000._jprb
     +   ,zc6e=0.378_jprb
     +)
      real(kind=jprb) esat,tt
      real(kind=jprb) esatw,desdtw,esati,desdti,desdt
c
      esat(tt)=estab(nint(xndegr*tt))
      desdt(tt)=destab(nint(xndegr*tt))
      esatw(tt)=estabw(nint(xndegr*tt))
      desdtw(tt)=destabw(nint(xndegr*tt))
      esati(tt)=estabi(nint(xndegr*tt))
      desdti(tt)=destabi(nint(xndegr*tt))
c     ------------------------------------------------------------
c     Definition of function 'pecor(pp,tt)'
c     The function is intended for handling
c     the computation of saturation specific humidity
c     at low pressures in the atmosphere.
c     The saturation specific humidity QSAT will
c     then be computed as :
c     QSAT=0.622*esat(tt)/pecor(pp,tt)
c
c     The full unapproxipated formula is
c     QSAT=0.622*esat(tt)/( pp -(1-0.622)*esat(tt) )
c
c     For very low pressures together with high temperatures
c     (physically unrealistic)
c     the formula does not behave well since the denominator
c     can in principle become zero or negative.
c     ------------------------------------------------------------
c
c     zfracp(pp)=min( pp, zc5p )/zc5p
c     pecor(pp,tt)=pp -zfracp(pp)*zc6e*esat(tt)
c
c     ------------------------------------------------------------
