C     ###### spl f77
      subroutine spl1d(n,x,nord,m,c,ne,xe,ze,we,iW,W)

      parameter (nd=1)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension G(nd)
      dimension c(*)
      dimension xe(nd,*)
      dimension ze(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

      external splTdx,splKdx

      data G/1./

c     Evaluation de la derivee
      idx=1
      do 10 ine=1,ne
         call spl0d(nd,nord,m,n,x,G,c,idx,1,xe(1,ine),ze(ine)
     $   ,we,iW,W,splTdx,splKdx)
10    continue

      return
      end
