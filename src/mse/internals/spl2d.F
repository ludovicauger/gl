C     ###### spl f77
      subroutine spl2d(n,x,G,nord,m,c,idx,ne,xe,ze,we,iW,W)

      parameter (nd=2)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension G(nd,nd)
      dimension c(*)
      dimension xe(nd,*)
      dimension ze(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

      external splTdx,splKdx

c     Evaluation de la derivee
      do 10 ine=1,ne
         call spl0d(nd,nord,m,n,x,G,c,idx,1,xe(1,ine),ze(ine)
     $   ,we,iW,W,splTdx,splKdx)
10    continue

      return
      end
