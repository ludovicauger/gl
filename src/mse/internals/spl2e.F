C     ###### spl f77
      subroutine spl2e(n,x,G,nord,m,c,ne,xe,ze,we,iW,W)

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

      external splT,splK

c     Evaluation de la fonction
      do 10 ine=1,ne
         call spl0e(nd,nord,m,n,x,G,c,1,xe(1,ine),ze(ine),we,iW,W
     $   ,splT,splK)
10    continue

      return
      end
