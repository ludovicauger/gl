C     ###### spl f77
      subroutine spl0V(m,n,p,Vm,W)

      implicit real*8 (a-h,o-z)

      dimension W(*)

      nm=n-m
      m1=1
      m2=m1+m*n
      m3=m2+n*nm
      m4=m3+n**2
      m5=m4+nm**2
      m6=m5+nm
      call splV(m,n,W(m5),W(m6),p,Vm)

      return
      end
