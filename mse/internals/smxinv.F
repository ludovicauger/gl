C     ###### spl f77
      subroutine smxinv (a,ndim,ifail)

      parameter (nmax=2000)

      implicit real*8 (a-h,o-z)

      dimension a(*)
      dimension index(nmax)
      dimension ri(nmax)

c Controle du nombre de points
      if(ndim.gt.nmax)then
         print 1000,nmax
         return
      endif

      ifail=0
      n=ndim
      np1=n+1
         do 10 i=1,n
   10 index(i)=1
c
         do 80 i=1,n
c
c--                find pivot
      pivot=0.
      jj=1
         do 20 j=1,n
      if (index(j).eq.0) go to 19
      elm=abs (a(jj))
      if (elm.le.pivot) go to 19
      pivot=elm
      k=j
      kk=jj
   19 jj=jj+np1
   20 continue
      index(k)=0
      if(pivot.eq.0.) go to 100
      pivot=-a(kk)
c
c--                elimination
      kj=k
      np=n
c
         do 70 j=1,n
      if (j-k) 34,30,34
c
   30 a(kj)=1./pivot
      ri(j)=0.
      np=1
      go to 70
c
   34 elm=-a(kj)
   40 ri(j)=elm/pivot
      if (elm.eq.0.) go to 50
c
      jl=j
         do 45 l=1,j
      a(jl)=a(jl)+elm*ri(l)
   45 jl=jl+n
c
   50 a(kj)=ri(j)
c
   70 kj=kj+np
c
   80 continue
c
c--                change the sign and provisional fill-up
      ij0=1
      ji0=1
         do 95 i=1,n
      ij=ij0
      ji=ji0
c
         do 90 j=1,i
      a(ij)=-a(ij)
      a(ji)=a(ij)
      ij=ij+n
      ji=ji+1
   90 continue
c
      ij0=ij0+1
      ji0=ji0+n
   95 continue
      return
c
c--                failure return
  100 ifail=1

      return

 1000 format(' *** smxinv *** : nombre de points > ',i5)

      end
