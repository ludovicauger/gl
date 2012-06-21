C     ###### spl f77
      subroutine spl2ids(n,x,G,Ds,nord,m,p,ne,xe,ze,we,iW,W)

      parameter (nd=2)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension G(nd,nd)
      dimension Ds(*)
      dimension xe(nd,*)
      dimension ze(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

      external splT,splK

c Appel de spl0i
      do 10 ine=1,ne
         call spl0i(nd,nord,p,m,n,x,G,Ds,1,xe(1,ine),ze(ine),we,iW,W
     $   ,splT,splK)
10    continue

      return
      end
