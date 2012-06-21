C     ###### spl f77
      subroutine spls2vi(m,n,w,s2vi)

      implicit real*8 (a-h,o-z)

      dimension w(*)

      nm=n-m
      s2vi=0.
      do 1 inm=1,nm
         s2vi=s2vi+w(inm)**2
1     continue
      s2vi=s2vi/nm

      return
      end
