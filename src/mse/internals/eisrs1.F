C     ###### spl f77
      subroutine eisrs1(n,ar,wr,zr,ierr,work)

c     all eigenvalues and corresponding eigenvectors of a real
c     symmetric matrix
c
      implicit real*8 (a-h,o-z)

      dimension ar(n,n)
      dimension wr(n)
      dimension zr(n,n)
      dimension work(n)

      call tred2(n,ar,wr,work,zr)
      call tql2_bis(n,wr,work,zr,ierr)

      return

      end
