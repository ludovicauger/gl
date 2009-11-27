C     ###### spl f77
      subroutine spld(nd,nord,m,n,x,G,c,idx,ne,xe,ze,iE,we
     $     ,splTdx,splKdx)

      implicit real*8 (a-h,o-z)

      dimension iE(nd,*)
      dimension x(nd,*)
      dimension G(nd,*)
      dimension c(*)
      dimension xe(nd,*)
      dimension ze(*)
      dimension we(*)

      external splTdx,splKdx

      m1=1
      m2=m1+n*ne

c Calcul de la matrice dKxe
      call splKdx(nd,nord,ne,xe,n,x,G,idx,we(m1))

c Calcul de dKxe.c
      call mxmspl(we(m1),ne,c,n,ze,1)

      if(m.ne.0)then

c Generation des exposants des monomes
      call spliE(nd,nord-1,m,iE)

c Calcul de la matrice dTxe
      call splTdx(nd,m,ne,xe,iE,idx,we(m2))

c Calcul dTxe.d
      call mxmspl(we(m2),ne,c(n+1),m,we(m1),1)

c Calcul de dTxe.d + dKxe.c
      call mxadd(we(m1),ze,ze,ne,1)

      endif

      return
      end
