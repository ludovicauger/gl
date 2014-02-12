! Library:phys $RCSfile: ESCOM.inc,v $, $Revision: 1.2 $
! checked in by $Author: CFortelius $ at $Date: 2003/06/02 07:09:01 $
! $State: Exp $, $Locker:  $
! $Log: ESCOM.inc,v $
! Revision 1.2  2003/06/02 07:09:01  CFortelius
! (HIRLAM version 6.1.1)
! Saturation vapour pressure with respect to water and ice added
!
! Revision 1.1  1996/10/16 15:08:33  GCats
! Created from phys.apl, HIRLAM version 2.5.8, by Gerard Cats
!
!<A NAME="header">
#ifndef ESATSFUN
!--------------------------------------------------------------------
!
      real(kind=jprb) xndegr
      integer(kind=jpim) nstart,nstop
!
      parameter (xndegr=100._jprb,nstart=1316,nstop=37316)
!
      real(kind=jprb) estab,destab,estabw,destabw,estabi,destabi
!
      common/comtab/estab(nstart:nstop),destab(nstart:nstop)            &
     &,estabw(nstart:nstop),destabw(nstart:nstop),                      &
     &estabi(nstart:nstop),destabi(nstart:nstop)
!
!--------------------------------------------------------------------
#endif
