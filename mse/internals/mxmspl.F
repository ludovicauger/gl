C     ###### spl f77
      subroutine mxmspl(a,nar,b,nac,c,nbc)

      implicit real*8 (a-h,o-z)

      dimension a(nar,nac)
      dimension b(nac,nbc)
      dimension c(nar,nbc)

      sx=0.
      call sset(nar*nbc,sx,c,1)

      do100 i=1,nar
        do100 j=1,nbc
          do100 k=1,nac
100   c(i,j) = c(i,j) + a(i,k)*b(k,j)

      return
      end
