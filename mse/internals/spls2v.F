C     ###### spl f77
      subroutine spls2v(m,n,bi,wi,p,s2)

      implicit real*8 (a-h,o-z)

      dimension bi(*)
      dimension wi(*)

      call splbvm(m,n,bi,wi,p,bn)

      s2=n*p*bn

      return
      end
