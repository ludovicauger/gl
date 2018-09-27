! Library:prpo $RCSfile$, $Revision: 11 $
! checked in by $Author: GCats $ at $Date: 1996-09-06 16:10:18 +0200 (Fri, 06 Sep 1996) $
! $State$, $Locker$
! $Log$
! Revision 1.1  1996/09/06 14:10:18  GCats
! Created from prpo.apl, HIRLAM version 2.6.0, by Gerard Cats
!
!<A NAME="header">
      subroutine vint(jstart,jstop,nlev,  fin,  ndfin,  jsfin,          &
     &                                   vcin, ndvcin, jsvcin,          &
     &                                   fout, ndfout, jsfout,          &
     &                                  vcout,ndvcout,jsvcout)
!
      use glkind, only: jpim,jprb
      implicit none
!
      integer(kind=jpim) jstart,jstop,nlev,   ndfin,   jsfin,           &
     &                            ndvcin,  jsvcin,                      &
     &                            ndfout,  jsfout,                      &
     &                           ndvcout, jsvcout
      real(kind=jprb) vcin(ndvcin,nlev),fin(ndfin,nlev),                &
     &    vcout(ndvcout),   fout(ndfout)
!
      integer(kind=jpim) jlev,khor
!
      do 100 khor=jstart,jstop
      if( vcout(khor-jsvcout).le.vcin(khor-jsvcin,1) ) then
         fout(khor-jsfout) = fin(khor-jsfin,1)
      else if( vcout(khor-jsvcout).gt.vcin(khor-jsvcin,nlev) ) then
         fout(khor-jsfout) = fin(khor-jsfin,nlev)
      endif
  100 continue
!
      do 500 jlev=1,nlev-1
!
      do 200 khor=jstart,jstop
!
      if( vcout(khor-jsvcout).gt.vcin(khor-jsvcin,jlev) .and.           &
     &    vcout(khor-jsvcout).le.vcin(khor-jsvcin,jlev+1) ) then
!<A NAME="n10">
!        fout(khor-jsfout) = fin(khor-jsfin,jlev) +
!     x      ( vcout(khor-jsvcout) - vcin(khor-jsvcin,jlev) )/
!     x    ( vcin(khor-jsvcin,jlev+1) - vcin(khor-jsvcin,jlev) )*
!     x     ( fin(khor-jsfin,jlev+1) - fin(khor-jsfin,jlev) )
!
         fout(khor-jsfout) = fin(khor-jsfin,jlev) +                     &
     &      log(      vcout(khor-jsvcout)/vcin(khor-jsvcin,jlev) )/     &
     &      log( vcin(khor-jsvcin,jlev+1)/vcin(khor-jsvcin,jlev) )*     &
     &         ( fin(khor-jsfin,jlev+1) - fin(khor-jsfin,jlev) )
!
      endif
!
  200 continue
!
  500 continue
!
      return
      end subroutine vint
