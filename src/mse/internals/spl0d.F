C     ###### spl f77
      subroutine spl0d(nd,nord,m,n,x,G,c,idx,ne,xe,ze,we,iW,W
     $     ,splTdx,splKdx)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension G(nd,*)
      dimension c(*)
      dimension xe(*)
      dimension ze(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

      external splTdx,splKdx

      call spld(nd,nord,m,n,x,G,c,idx,ne,xe,ze,iW,we,splTdx,splKdx)

      return
      end
