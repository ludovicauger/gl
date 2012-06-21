C     ###### spl f77
      subroutine spl0R(nd,nord,m,n,x,Ds,irep,iW,W,splT)

      implicit real*8 (a-h,o-z)

      dimension x(nd,n)
      dimension Ds(n)
      dimension iW(nd,m)
      dimension W(7*n*n)

      external splT

c Calcul des vecteurs propres R
      nm=n-m
      m1=1
      m2=m1+n*m
      m3=m2+m**2
      m4=m3+n**2
      m5=m4+n**2
      m6=m5+n
      call splR(nd,nord,m,n,x,Ds,iW,
     $     W(m1:m2-1),W(m2:m3-1),W(m3:m4-1),W(m4:m5-1),W(m2:m2+nm*n-1),
     $     W(m2:m2+n-1),irep,W(m5:m6-1),splT)

      return
      end
