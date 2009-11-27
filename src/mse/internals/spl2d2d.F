C     ###### spl f77
      subroutine spl2d2d(n,x,G,nord,m,c,idx,x0,x1,x2,n1,n2,ze,xe,we
     $     ,iW,W)

      parameter (nd=2)

      implicit real*8 (a-h,o-z)

      dimension x(*)
      dimension G(nd,nd)
      dimension c(*)
      dimension x0(*)
      dimension x1(*)
      dimension x2(*)
      dimension ze(*)
      dimension xe(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

c Generation de la grille
      call splg2d(nd,x0,x1,x2,n1,n2,xe)

c Evaluation de la spline
      ne=n1*n2
      call spl2d(n,x,G,nord,m,c,idx,ne,xe,ze,we,iW,W)

      return
      end
