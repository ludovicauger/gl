C     ###### spl f77
      subroutine splR(nd,nord,m,n,x,Ds,iE,TTT,TT,C,R1,R,Vp,irep
     $     ,Work,splT)

      implicit real*8 (a-h,o-z)

      common/splimp/imprim
      common/splimt/impTT
      common/splimv/impVp
      common/splimr/impR

      dimension iE(nd,m)
      dimension x(nd,n)
      dimension Ds(n)
      dimension TTT(n,m)
      dimension TT(m,m)
      dimension C(n,n)
      dimension R1(n,n)
      dimension R(n-m,n)
      dimension Vp(n)
      dimension Work(n)

      external splT

      if(m.ne.0)then

         nm=n-m

c     Recherche des monomes de degre inferieur ou egal a nord-1
         call spliE(nd,nord-1,m,iE)
         if(imprim.eq.1) write(6,*) ' *** splr *** : fin de splie '

c     Calcul de la matrice (Tm'*Tm)-1
         call splTT(nd,m,n,x,Ds,iE,TTT,TT,irep,splT)
         if(imprim.eq.1) write(6,*) ' *** splr *** : fin de spltt '

c     Calcul de (T'm*Tm)-1 Tm'
         call mxmt(TT,m,TTT,m,R1,n)
         if(imprim.eq.1) write(6,*) ' *** splr *** : fin de mxmt '

c     Calcul de Tm ((Tm'*Tm)-1) Tm'
         call mxaxmt(TTT,n,TT,m,C)
         if(imprim.eq.1) write(6,*) ' *** splr *** : fin de mxaxmt '

c     Calcul de Tm ((Tm'*Tm)-1) Tm' - I
         do 10 in=1,n
            C(in,in)=C(in,in)-1.
 10      continue

c     Calcul de Proj = I - Tm ((Tm'*Tm)-1) Tm'
         call mxntr(C,C,n)
         if(imprim.eq.1) write(6,*) ' *** splr *** : fin de mxntr '

         if(impTT.eq.1)then
            call impmat(TTT,n,m,1,n,1,m,' T ')
            call impmat(TT,m,m,1,m,1,m,' TT ')
         endif

c     Transfert de (Tm'Tm)-1 Tm' dans TTT
         call mse_scopy(m*n,R1,1,TTT,1)
         if(imprim.eq.1) write(6,*) ' *** splr *** : fin de scopy '

c     Calcul des vecteurs propres de I - Tm c ((Tm'*Tm)-1) c Tm'
         call eisrs1(n,C,Vp,R1,irep,Work)
         if(imprim.eq.1) write(6,*) ' *** splr *** : fin de eisrs1 '

c     Impressions eventuelles
         if(impVp.eq.1)then
            call impmat(Vp,n,1,1,n,1,1,' Vp ')
         endif

c     Test du signe des valeurs propres de C
         imin=ismin(nm,Vp(m+1),1)
         if(imprim.eq.1) write(6,*) ' *** splr *** : fin de ismin '
         if(Vp(m+imin).le.0.)then
            irep=-1
            write(6,1000)
            return
         endif

c     Rangement des vecteurs propres associes a des valeurs propres non nulles
c     dans R
         call mse_scopy(n*nm,R1(1,m+1),1,R,1)
         if(imprim.eq.1) write(6,*) ' *** splr *** : fin de scopy '

c     Compte-rendu OK
         irep=0

      else

c     R = I
         do 20 in=1,n
            do 20 jn=1,n
               if(in.eq.jn)then
                  R(in,in)=1.
               else
                  R(in,jn)=0.
               endif
 20      continue
            
         irep=0
            
      endif

c  Calcul de (Ds-1)*R
      call mxidml(Ds,R,R,n,nm)
      if(imprim.eq.1) write(6,*) ' *** splr *** : fin de mxidml '

c  Impression de R
      if(impR.eq.1)then
         call impmat(R,n,nm,1,n,1,nm,' R ')
      endif

      return
1000  format(' *** splR *** : valeur propre < 0 de Proj ')
      end
