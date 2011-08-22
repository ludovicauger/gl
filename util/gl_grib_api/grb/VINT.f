c Library:prpo $RCSfile$, $Revision: 11 $
c checked in by $Author: GCats $ at $Date: 1996-09-06 16:10:18 +0200 (Fri, 06 Sep 1996) $
c $State$, $Locker$
c $Log$
c Revision 1.1  1996/09/06 14:10:18  GCats
c Created from prpo.apl, HIRLAM version 2.6.0, by Gerard Cats
c
C<A NAME="header">
      subroutine vint(jstart,jstop,nlev,  fin,  ndfin,  jsfin,
     x                                   vcin, ndvcin, jsvcin,
     x                                   fout, ndfout, jsfout,
     x                                  vcout,ndvcout,jsvcout)
c
      use glkind, only: jpim,jprb
      implicit none
c
      integer(kind=jpim) jstart,jstop,nlev,   ndfin,   jsfin,
     x                            ndvcin,  jsvcin,
     x                            ndfout,  jsfout,
     x                           ndvcout, jsvcout
      real(kind=jprb) vcin(ndvcin,nlev),fin(ndfin,nlev),
     x    vcout(ndvcout),   fout(ndfout)
c
      integer(kind=jpim) jlev,khor
c
      do 100 khor=jstart,jstop
      if( vcout(khor-jsvcout).le.vcin(khor-jsvcin,1) ) then
         fout(khor-jsfout) = fin(khor-jsfin,1)
      else if( vcout(khor-jsvcout).gt.vcin(khor-jsvcin,nlev) ) then
         fout(khor-jsfout) = fin(khor-jsfin,nlev)
      endif
  100 continue
c
      do 500 jlev=1,nlev-1
c
      do 200 khor=jstart,jstop
c
      if( vcout(khor-jsvcout).gt.vcin(khor-jsvcin,jlev) .and.
     x    vcout(khor-jsvcout).le.vcin(khor-jsvcin,jlev+1) ) then
C<A NAME="n10">
c        fout(khor-jsfout) = fin(khor-jsfin,jlev) +
c     x      ( vcout(khor-jsvcout) - vcin(khor-jsvcin,jlev) )/
c     x    ( vcin(khor-jsvcin,jlev+1) - vcin(khor-jsvcin,jlev) )*
c     x     ( fin(khor-jsfin,jlev+1) - fin(khor-jsfin,jlev) )
c
         fout(khor-jsfout) = fin(khor-jsfin,jlev) +
     x      log(      vcout(khor-jsvcout)/vcin(khor-jsvcin,jlev) )/
     x      log( vcin(khor-jsvcin,jlev+1)/vcin(khor-jsvcin,jlev) )*
     x         ( fin(khor-jsfin,jlev+1) - fin(khor-jsfin,jlev) )
c
      endif
c
  200 continue
c
  500 continue
c
      return
      end
