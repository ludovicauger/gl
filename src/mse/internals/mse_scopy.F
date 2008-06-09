C     ###### spl f77
      subroutine mse_scopy(n,a,ia,b,ib)

      implicit real*8 (a-h,o-z)

      dimension a(0:(n-1)*ia)
      dimension b(0:(n-1)*ib)

      j = 0
      k = 0

      do 100 i=1,n
         b(j) = a(k)
         j = j+ib
         k = k + ia
100   continue

      return
      end
