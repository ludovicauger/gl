C     ###### spl f77
      subroutine mxsub(A,B,C,n,m)

      implicit real*8 (a-h,o-z)

      dimension A(n*m)
      dimension B(n*m)
      dimension C(n*m)

      do 10 i=1,n*m
         C(i)=A(i)-B(i)
10    continue

      return
      end
