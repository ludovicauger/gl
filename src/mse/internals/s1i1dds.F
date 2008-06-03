C     ###### spl f77
      subroutine s1i1dds(n,x,Ds,nord,m,p,x0,x1,n1,ze,xe,we,iW,W)

      parameter (nd=1)
      
      implicit real*8 (a-h,o-z)

      dimension x(*)
      dimension Ds(*)
      dimension ze(*)
      dimension xe(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)
      dimension x01(1)
      dimension x11(1)

c Generation de la grille
      x01(1)=x0
      x11(1)=x1
      call splg1d(nd,x01,x11,n1,xe)

c Evaluation de la spline
      call spl1ids(n,x,Ds,nord,m,p,n1,xe,ze,we,iW,W)

      return
      end
