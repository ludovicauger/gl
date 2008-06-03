C     ###### spl f77
      subroutine s2i2dds(n,x,G,Ds,nord,m,p,x0,x1,x2,n1,n2,ze,xe
     $     ,we,iW,W)

      parameter (nd=2)

      implicit real*8 (a-h,o-z)

      dimension x(*)
      dimension Ds(*)
      dimension G(nd,nd)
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
      call spl2ids(n,x,G,Ds,nord,m,p,ne,xe,ze,we,iW,W)

      return
      end
