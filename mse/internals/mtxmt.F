C     ###### spl f77
      subroutine mtxmt(a,m,b,n,r,ip)

      implicit real*8 (a-h,o-z)

      dimension r(m,ip)
      dimension a(n,m)
      dimension b(ip,n)

      do 10 jip=1,ip
        do 10 jm=1,m
          r(jm,jip) = 0.
          do 10 jn=1,n
  10        r(jm,jip) = r(jm,jip) + a(jn,jm) * b(jip,jn)

c     call mxma(a,n,1,b,ip,1,r,1,m,m,n,ip)

      return
      end
