C     ###### spl f77
      subroutine splri(m,n,w,rs)

      implicit real*8 (a-h,o-z)

      dimension w(*)

      nm=n-m
      rs=0.
      do 1 inm=1,nm
         rs=rs+w(inm)**2
1     continue
      rs=rs/n

      return
      end
