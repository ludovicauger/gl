C     ###### spl f77
      subroutine splpr0(m,n,b,w,s2,p)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      nm=n-m
      rs=0.
      do 1 inm=1,nm
         rs=rs+(w(inm)/b(inm))**2
1     continue
      p=sqrt(s2/(rs*n))

      return
      end
