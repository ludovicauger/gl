C     ###### spl f77
      subroutine splrs(m,n,b,w,p,rs)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      nm=n-m
      rs=0.
      do 1 inm=1,nm
         rs=rs+(w(inm)/(b(inm)+n*p))**2
1     continue
      rs=n*rs*p**2

      return
      end
