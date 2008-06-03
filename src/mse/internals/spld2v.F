C     ###### spl f77
      subroutine spld2V(m,n,b,w,p,d2Vm)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      s1=0.
      s2=0.
      s3=0.
      sb2=0.
      sb3=0.
      sb4=0.

      nm=n-m
      do 1 inm=1,nm
         a=1./(b(inm)+n*p)
         a2=a**2
         b2=w(inm)**2*a2
         s1=s1+a
         s2=s2+a2
         s3=s3+a2*a
         sb2=sb2+b2
         sb3=sb3+b2*a
         sb4=sb4+b2*a2
1     continue

      d2Vm=3.*s2**2*sb2-4.*s2*s1*sb3+3.*s1**2*sb4-2.*s3*s1*sb2
      d2Vm=d2Vm/(s1**4)
      d2Vm=d2Vm*2.*n**3

      return
      end
