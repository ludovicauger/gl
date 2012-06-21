C     ###### spl f77
      subroutine spb2e2d(nord,m,G,nsdi,nsdj,c,x0,x1,x2,n1,n2,ze,xe
     $ ,we,iW,W)

      parameter (nd=2)

      implicit real*8 (a-h,o-z)

      dimension G(nd,*)
      dimension c(*)
      dimension x0(*)
      dimension x1(*)
      dimension x2(*)
      dimension ze(*)
      dimension xe(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

      external splT,splK

* Generation de la grille
      call splg2d(nd,x0,x1,x2,n1,n2,xe)

* Evaluation de la spline
      ne=n1*n2
      call splb2e(nord,m,G,nsdi,nsdj,c,ne,xe,ze,we,iW,W)

      return
      end
