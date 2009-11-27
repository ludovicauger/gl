C     ###### spl f77
      subroutine splg2d(nd,x0,x1,x2,n1,n2,xe)

      implicit real*8 (a-h,o-z)

      dimension x0(*)
      dimension x1(*)
      dimension x2(*)
      dimension dx1(4)
      dimension dx2(4)
      dimension x01(4)
      dimension xe(nd,n1,n2)

c Generation de la grille

      do 10 id=1,nd
         if(n1.ne.1)then
            dx1(id)=(x1(id)-x0(id))/(n1-1)
         else
            dx1(id)=0.
         endif
         if(n2.ne.1)then
            dx2(id)=(x2(id)-x0(id))/(n2-1)
         else
            dx2(id)=0.
         endif
10    continue

      do 100 i1=1,n1
         do 50 id=1,nd
            x01(id)=x0(id)+(i1-1)*dx1(id)
50       continue
         do 70 i2=1,n2
            do 60 id=1,nd
               xe(id,i1,i2)=x01(id)+(i2-1)*dx2(id)
60          continue
70       continue
100   continue

      return
      end
