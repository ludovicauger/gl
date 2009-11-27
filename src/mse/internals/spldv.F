C     ###### spl f77
      subroutine spldV(m,n,b,w,p,dVm)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      s1=0.
      s2=0.
      sb2=0.
      sb3=0.

      nm=n-m
      do 1 inm=1,nm
         a=1./(b(inm)+n*p)
         a2=a**2
         b2=w(inm)*w(inm)*a2
         s1=s1+a
         s2=s2+a2
         sb2=sb2+b2
         sb3=sb3+b2*a
1     continue
      dVm=s2*sb2-s1*sb3
      dVm=2.*n**2*dVm/(s1**3)

      return
      end
