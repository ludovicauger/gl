C     ###### spl f77
      subroutine mtxaxm(a,m,b,n,r)

      implicit real*8 (a-h,o-z)

      dimension a(n,m)
      dimension b(n,n)
      dimension r(m,m)

      sx=0.
      call sset(m**2,sx,r,1)

      do 40 i=1,m
         do 30 j=1,n
            rij=0.
            do 10 k=1,n
               rij=rij+b(j,k)*a(k,i)
 10         continue
            do 20 l=1,i
               r(l,i)=r(l,i)+rij*a(j,l)
               r(i,l)=r(l,i)
 20         continue
 30      continue
 40   continue

      return
      end
