C     ###### spl f77
      subroutine splg1d(nd,x0,x1,ne,xe)

      implicit real*8 (a-h,o-z)

      dimension x0(*)
      dimension x1(*)
      dimension xe(nd,*)
      dimension dx1(4)

* Generation de la grille

      do 10 id=1,nd
      if(ne.ne.1)then
         dx1(id)=(x1(id)-x0(id))/(ne-1)
      else
         dx1(id)=0.
      endif
10    continue

      do 100 ie=1,ne
      do 100 id=1,nd
         xe(id,ie)=x0(id)+(ie-1)*dx1(id)
100   continue

      return
      end
