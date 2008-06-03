C     ###### spl f77
      subroutine spl0i(nd,nord,p,m,n,x,G,Ds,ne,xe,ri
     $     ,we,iW,W,splT,splK)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension Ds(*)
      dimension G(nd,*)
      dimension xe(nd,*)
      dimension ri(*)
      dimension we(*)
      dimension iW(nd,*)
      dimension W(*)

      external splT,splK

      nm=n-m
      m1=1
      m2=m1+m*n
      m3=m2+n*nm
      m4=m3+n**2
      m5=m4+nm**2
      m6=m5+nm
      m7=m6+nm
      m8=m7+n**2
      m9=m8+n**2
      m10=m9+n

      me1=1
      me2=me1+n*ne
      me3=me2+n*ne
      me4=me3+n*ne

      call spli(nd,nord,p,m,n,x,G,Ds,ne,xe,iW
     $ ,W(m1),W(m3),W(m7),W(m8),W(m10),ri
     $ ,we(me1),we(me2),we(me3),we(me4),splT,splK)

      return
      end
