C     ###### spl f77
      subroutine mxadd(A,B,C,n,m)

      implicit real*8 (a-h,o-z)

      dimension A(*)
      dimension B(*)
      dimension C(*)

      do 10 i=1,n*m
         C(i)=A(i)+B(i)
10    continue

      return
      end
