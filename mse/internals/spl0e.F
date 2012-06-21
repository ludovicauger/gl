C     ###### spl f77
      subroutine spl0e(nd,nord,m,n,x,G,c,ne,xe,ze,we,iW,W,splT,splK)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension G(nd,*)
      dimension c(*)
      dimension xe(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

      external splT,splK

      call sple(nd,nord,m,n,x,G,c,ne,xe,ze,iW,we,splT,splK)

      return
      end
