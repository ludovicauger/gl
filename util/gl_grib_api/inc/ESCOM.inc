c Library:phys $RCSfile: ESCOM.inc,v $, $Revision: 1.2 $
c checked in by $Author: CFortelius $ at $Date: 2003/06/02 07:09:01 $
c $State: Exp $, $Locker:  $
c $Log: ESCOM.inc,v $
c Revision 1.2  2003/06/02 07:09:01  CFortelius
c (HIRLAM version 6.1.1)
c Saturation vapour pressure with respect to water and ice added
c
c Revision 1.1  1996/10/16 15:08:'u'  GCats
c Created from phys.apl, HIRLAM version 2.5.8, by Gerard Cats
c
C<A NAME="header">
#ifndef ESATSFUN
c--------------------------------------------------------------------
c
      real(kind=jprb) xndegr
      integer(kind=jpim) nstart,nstop
c
      parameter (xndegr=100._jprb,nstart=1316,nstop=37316)
c
      real(kind=jprb) estab,destab,estabw,destabw,estabi,destabi
c
      common/comtab/estab(nstart:nstop),destab(nstart:nstop)
     +,estabw(nstart:nstop),destabw(nstart:nstop),
     +estabi(nstart:nstop),destabi(nstart:nstop)
c
c--------------------------------------------------------------------
#endif
