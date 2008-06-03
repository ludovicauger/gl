C     ###### spl f77
      subroutine spl0w(m,n,z,W)

      implicit real*8 (a-h,o-z)

      dimension z(n)
      dimension W(7*n*n)

      nm=n-m
      m1=1
      m2=m1+m*n
      m3=m2+n*nm
      m4=m3+n**2
      m5=m4+nm**2
      m6=m5+nm
      m7=m6+nm
      m8=m7+nm
      call splw(m,n,z,W(m2:m3-1),W(m4:m5-1),W(m6:m7-1),W(m7:m8-1))

      return
      end
