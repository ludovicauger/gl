C     ###### spl f77
      subroutine mxntr(A,C,n)

      implicit real*8 (a-h,o-z)

      dimension A(n,n)
      dimension C(n,n)

      do 10 j=1,n
       do 10 i=1,n
         C(i,j)=-A(i,j)
10    continue

      return
      end
