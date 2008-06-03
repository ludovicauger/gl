C     ###### spl f77
      subroutine spli(nd,nord,p,m,n,x,G,Ds,ne,xe,iE
     $     ,TTT,rK,Q,QK,rn,ri
     $     ,ck,rKxe,wn,Txe,splT,splK)

      implicit real*8 (a-h,o-z)

      common/splime/imprie
      common/splimck/impck

      dimension x(nd,*)
      dimension G(nd,*)
      dimension Ds(*)
      dimension xe(nd,*)
      dimension iE(nd,*)
      dimension TTT(m,*)
      dimension rK(n,*)
      dimension Q(n,*)
      dimension QK(n,*)
      dimension ri(*)
      dimension ck(n,*)
      dimension rKxe(n,*)
      dimension wn(*)
      dimension Txe(ne,*)

      external splT,splK

c Calcul de ck
c-------------

c Calcul de la matrice Txe
      call splT(nd,m,ne,xe,iE,Txe)
      if(imprie.eq.1) write(6,*)' *** spli *** : fin de splt '

c Calcul de la matrice Kxe'
      call splK(nd,nord,n,x,ne,xe,G,rKxe)
      if(imprie.eq.1) write(6,*)' *** spli *** : fin de splk '

c Calcul de T(T'T)-1 Txe'
      call mtxmt(TTT,n,Txe,m,wn,ne)
      if(imprie.eq.1) write(6,*)' *** spli *** : fin de mtxmt '

c Calcul de (Ds-1) T(T'T)-1 Txe'
      call mxidml(Ds,wn,wn,n,m)

c Calcul de (Id-QK)T(T'T)-1 Txe'
      call mxmspl(QK,n,wn,n,ck,ne)
      if(imprie.eq.1) write(6,*)' *** spli *** : fin de mxmspl '

c Calcul de QKxe'
      call mxmspl(Q,n,rKxe,n,wn,ne)
      if(imprie.eq.1) write(6,*)' *** spli *** : fin de mxmspl '

c Calcul de ck = QKxe' + (Id-QK)T(T'T)-1 Txe'
      call mxadd(wn,ck,ck,n,ne)
      if(imprie.eq.1) write(6,*)' *** spli *** : fin de mxadd '
      if(impck.eq.1)then
         call impmat(ck,n,ne,1,n,1,ne,' ck ')
      endif

c Calcul de l'ecart-type d'erreur d'estimation
c --------------------------------------------

      rnp=n*p
      zero=0.

      do 50 ine=1,ne
         ri(ine)=0.
         do 40 in=1,n
            ri(ine)=ri(ine) - 2*rKxe(in,ine)*ck(in,ine)
     $           + (ck(in,ine) * Ds(in) )**2 * rnp
            do 30 jn=1,n
               ri(ine)=ri(ine) + rK(in,jn)*ck(in,ine)*ck(jn,ine)
 30         continue
 40      continue
         ri(ine)=rn*ri(ine)
         if(ri(ine).lt.zero)then
            ri(ine)=0.
         else
            ri(ine)=sqrt(ri(ine))
         endif
 50   continue

      return
      end
