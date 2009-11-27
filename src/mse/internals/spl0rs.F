C     ###### spl f77
      subroutine spl0Rs(m,n,p,Rs,W)

      implicit real*8 (a-h,o-z)

      dimension W(7*n*n)

      nm=n-m
      m1=1
      m2=m1+m*n
      m3=m2+n*nm
      m4=m3+n**2
      m5=m4+nm**2
      m6=m5+nm
      m7=m6+nm
      call splRs(m,n,W(m5:m6-1),W(m6:m7-1),p,Rs)

      return
      end
