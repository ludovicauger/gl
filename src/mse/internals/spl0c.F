C     ###### spl f77
      subroutine spl0c(nd,nord,m,n,x,G,z,Ds,c,iW,W,splT,splK)

      implicit real*8 (a-h,o-z)

      dimension x(nd,n)
      dimension G(nd,nd)
      dimension z(n)
      dimension Ds(n)
      dimension c(n+m)
      dimension iW(nd,m)
      dimension W(7*n*n)

      external splT,splK

c     Calcul de c et d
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
      call splc(nd,nord,m,n,x,G,z,Ds,iW
     $     ,W(m1:m2-1),W(m3:m4-1),W(m7:m8-1),W(m9:m10-1)
     $     ,c,splT,splK)

      return
      end
