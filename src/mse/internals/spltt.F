C     ###### spl f77
      subroutine splTT(nd,m,n,x,Ds,iE,Tm,TT,irep,splT)

      implicit real*8 (a-h,o-z)

      common/splimp/imprim

      dimension Ds(n)
      dimension iE(nd,m)
      dimension Tm(n,m)
      dimension TT(m,m)
      dimension x(nd,n)

      external splT

c Calcul de la matrice T des monomes
      call splT(nd,m,n,x,iE,Tm)
      if (imprim.eq.1) write(6,*) ' *** spltt *** : fin de splt '

c Calcul de Tm=(Ds-1)*T
      call mxidml(Ds,Tm,Tm,n,m)
      if (imprim.eq.1) write(6,*) ' *** spltt *** : fin de mxidml '

c Calcul de Tm'*Tm
      call mtxm(Tm,m,Tm,n,TT,m)
      if (imprim.eq.1) write(6,*) ' *** spltt *** : fin de mtxm '

c Calcul de (Tm'*Tm)-1
      call smxinv(TT,m,irep)
      if (imprim.eq.1) write(6,*) ' *** spltt *** : fin de smxinv '

c Test du compte-rendu de smxinv
      if(irep.ne.0)then
        irep=-1
        write(6,1000)
      endif

      return

1000  format(' *** splTT *** : matrice TmtTm non inversible ')

      end
