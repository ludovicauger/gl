C     ###### spl f77
      subroutine splbvm(m,n,bi,wi,p,bn)

      implicit real*8 (a-h,o-z)

      dimension bi(*),wi(*)

      bn=0.
      dn=0.
      do 05 inm=1,n-m
         bn=bn+(wi(inm)**2)/(bi(inm)+n*p)**2
         dn=dn+1./(bi(inm)+n*p)
05    continue
      bn=bn/dn

      return
      end
