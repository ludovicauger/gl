C     ###### spl f77
      subroutine splTdx(nd,m,n,x,iE,idx,T)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension iE(nd,*)
      dimension T(n,*)

c  Calcul de T
      do 10 im=1,m
         do 10 in=1,n
            T(in,im)=1.
            do 05 id=1,nd
               if(id.eq.idx)then
                  if(iE(id,im).gt.1)then
                    T(in,im)=T(in,im)*iE(id,im)*x(id,in)**(iE(id,im)-1)
                  else if(iE(id,im).lt.1)then
                    T(in,im)=0.
                  endif
               else
                  if(iE(id,im).ne.0)then
                     if(x(id,in).ne.0.)then
                        T(in,im)=T(in,im)*x(id,in)**iE(id,im)
                     else
                        T(in,im)=0.
                     endif
                  endif
               endif
05          continue
10    continue

      return
      end
