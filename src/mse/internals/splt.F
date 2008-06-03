C     ###### spl f77
      subroutine splT(nd,m,n,x,iE,T)

      implicit real*8 (a-h,o-z)

      dimension x(nd,n)
      dimension iE(nd,m)
      dimension T(n,m)

c  Calcul de T
      do 10 im=1,m
         do 10 in=1,n
            T(in,im)=1.
            do 05 id=1,nd
               if(iE(id,im).ne.0)then
                  if(x(id,in).ne.0.)then
                     T(in,im)=T(in,im)*x(id,in)**iE(id,im)
                  else
                     T(in,im)=0.
                  endif
               endif
05          continue
10    continue

      return
      end
