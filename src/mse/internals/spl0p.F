C     ###### spl f77
      subroutine spl0p(nd,m,n,s2,p,lissage,irep,W)

      implicit real*8 (a-h,o-z)

      dimension W(*)

      nm=n-m
      m1=1
      m2=m1+m*n
      m3=m2+n*nm
      m4=m3+n**2
      m5=m4+nm**2
      m6=m5+nm
      call splp(nd,m,n,s2,p,lissage,W(m5),W(m6),irep)

      return
      end
