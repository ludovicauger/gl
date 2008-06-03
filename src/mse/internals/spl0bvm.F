C     ###### spl f77
      subroutine spl0bvm(m,n,p,bn,W)

      implicit real*8 (a-h,o-z)

      dimension W(*)

      nm=n-m
      m1=1
      m2=m1+m*n
      m3=m2+n*nm
      m4=m3+n**2
      m5=m4+nm**2
      m6=m5+nm
      call splbvm(m,n,W(m5),W(m6),p,bn)

      return
      end
