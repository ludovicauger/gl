C     ###### spl f77
      subroutine spl1cds(n,x,z,Ds,lissage,s2,p,lordre,nord,m,iopt,c
     $     ,irep,iW,W)

      parameter (nd=1)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension G(nd,nd)
      dimension z(*)
      dimension Ds(*)
      dimension c(*)
      dimension W(*)
      dimension iW(*)

      external splT,splK

      data G/1./

c Appel de sp0cvQ
      call sp0cvq(nd,nord,m,n,x,G,z,Ds,s2,p,lissage,lordre,iopt
     $ ,c,irep,iW,W,splT,splK)

      return
      end
