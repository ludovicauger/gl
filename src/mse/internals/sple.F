C     ###### spl f77
      subroutine sple(nd,nord,m,n,x,G,c,ne,xe,ze,iE,we,splT,splK)

      parameter (nmax=2000)
      parameter (nordmax=2)
      parameter (mmax=nordmax*(nordmax+1)/2)

      implicit real*8 (a-h,o-z)

      dimension x(nd,n)
      dimension G(nd,nd)
      dimension c(n+m)
      dimension xe(nd)
      dimension iE(nd,m)
      dimension we(nmax+3*mmax)

      dimension zout(1)

      external splT,splK

      m1=1
      m2=m1+n*ne
      m3=m2+m*ne

c Calcul de la matrice Kxe
      call splK(nd,nord,ne,xe,n,x,G,we(m1:m2-1))

c Calcul de Kxe.c
      call mxmspl(we(m1:m2-1),ne,c(1:n),n,zout,1)

      if(m.ne.0)then

c Generation des exposants des monomes
      call spliE(nd,nord-1,m,iE)

c Calcul de la matrice Txe
      call splT(nd,m,ne,xe,iE,we(m2:m3-1))

c Calcul Txe.d
      call mxmspl(we(m2:m3-1),ne,c(n+1:n+m),m,we(m1),1)

c Calcul de Txe.d + Kxe.c
c modif VM
c     call mxadd(we(m1:m2-1),ze,ze,ne,1)
      ze = zout(1) + we(m1)

      endif

      return
      end
