C     ###### spl f77
      subroutine splc(nd,nord,m,n,x,G,z,Ds,iE,TTT,rK,Q,RKc
     $     ,c,splT,splK)

      implicit real*8 (a-h,o-z)

      common/splimp/imprim
      common/splimc/impc

      dimension x(nd,n)
      dimension G(nd,nd)
      dimension z(n)
      dimension Ds(n)
      dimension iE(nd,m)
      dimension Q(n,n)
      dimension TTT(m,n)
      dimension rK(n,n)
      dimension rKc(n)
      dimension c(n+m)

      external splT,splK

c     Calcul de c
c     -----------

c     Calcul de c = Qz = R((R'KR+n*p*I)-1)R'z
      call mxmspl(Q,n,z,n,c,1)
      if(imprim.eq.1) print *,' *** splc *** : fin de mxmspl '

c     Calcul de d
c     -----------

      if(m.ne.0)then

c     Calcul de K*c
         call mxmspl(rK,n,c,n,rKc,1)
         if(imprim.eq.1) write(6,*) ' *** splc *** : fin de mxmspl '
         
c     Calcul de z - K*c
         call mxsub(z,rKc,rKc,n,1)
         if(imprim.eq.1) write(6,*) ' *** splc *** : fin de mxsub '
         
c     Calcul de (Ds-1) * (z-K*c)
         call mxidml(Ds,rKc,rKc,n,1)
         if(imprim.eq.1) write(6,*) ' *** splc *** : fin de mxidml '

c     Calcul de d = (Tm'*Tm)-1 * Tm' * (Ds-1) * (z-K*c)
         call mxmspl(TTT,m,rKc,n,c(n+1),1)
         if(imprim.eq.1) write(6,*) ' *** splc *** : fin de mxmspl '

      endif

      if(impc.eq.1)then
         call impmat(c,n+m,1,1,n+m,1,1,' c ')
      endif

      return
      end
