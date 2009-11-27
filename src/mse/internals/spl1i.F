C     ###### spl f77
      subroutine spl1i(n,x,nord,m,p,ne,xe,ze,we,iW,W)

      parameter (nd=1)
      parameter (nmax=2000)

      implicit real*8 (a-h,o-z)

      common/splds/Ds(nmax)

      dimension x(nd,*)
      dimension G(nd)
      dimension xe(nd,*)
      dimension ze(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

      external splT,splK

      data G/1./

c Appel de spl0i
      do 10 ine=1,ne
         call spl0i(nd,nord,p,m,n,x,G,Ds,1,xe(1,ine),ze(ine)
     $	,we,iW,W,splT,splK)
10    continue

      return
      end
