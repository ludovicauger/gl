      subroutine sgemv(trans,m,n,alpha,a,lda,x,incx,beta,y,incy)
      character*1        trans
      integer            n, m, lda, incx, incy
      real   alpha, beta
      real   a( lda,*), x(*), y(*)
      call dgemv(trans,m,n,alpha,a,lda,x,incx,beta,y,incy)
      return
      end
