C     ###### spl f77
      subroutine mxidml (a,b,r,i,j)
     
      implicit real*8 (a-h,o-z)

      dimension a(i)
      dimension b(i*j)
      dimension r(i*j)

      if((i.eq.0).or.(j.eq.0)) return

      ib=1
      do 10 k=1,j
         do 10 l=1,i
            r(ib)= b(ib)/a(l)
            ib=ib+1
 10      continue

      return
      end
