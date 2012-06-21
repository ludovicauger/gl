C     ###### spl f77
      subroutine mtxm(a,m,b,n,r,ip)

      implicit real*8 (a-h,o-z)

      dimension r(m,ip)
      dimension a(n,m)
      dimension b(n,ip)

      do 10 jip=1,ip
        do 10 jm=1,m
          r(jm,jip) = 0.
          do 10 jn=1,n
  10        r(jm,jip) = r(jm,jip) + a(jn,jm) * b(jn,jip)

c     call mxma(a,n,1,b,1,n,r,1,m,m,n,ip)

      return
      end
