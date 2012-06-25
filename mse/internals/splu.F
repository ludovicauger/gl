C     ###### spl f77
      subroutine splU(nd,nord,m,n,x,G,R,RK,RKR,U,DB,Work,splK)

      implicit real*8 (a-h,o-z)

      common/splimp/imprim
      common/splimk/impK
      common/splimu/impU
      common/splimd/impDB

      dimension x(nd,n)
      dimension G(nd,nd)
      dimension R(n,n-m)
      dimension RK(n,n)
      dimension RKR(n-m,n-m)
      dimension U(n-m,n-m)
      dimension DB(n-m)
      dimension Work(n-m)

      external splK

      nm=n-m

c Calcul de la matrice K des noyaux
      call splK(nd,nord,n,x,n,x,G,RK)
      if(imprim.eq.1) write(6,*) ' *** splu *** : fin de splk '
      if(impK.eq.1)then
         call impmat(RK,n,n,1,n,1,n,' K ')
      endif

c Calcul de R'*K*R
      call mtxaxm(R,nm,RK,n,RKR)
      if(imprim.eq.1) write(6,*) ' *** splu *** : fin de mtxaxm '

c Calcul de la matrice U des vecteurs propres de R'*K*R
      call eisrs1(nm,RKR,DB,U,irep,Work)
      if(imprim.eq.1) write(6,*) ' *** splu *** : fin de eisrs1 '

c Test du signe des valeurs propres de R'KR
      imin=is_min(nm,DB,1)
      if(imprim.eq.1) write(6,*) ' *** splu *** : fin de is_min '
      if(DB(imin).le.0.)then
         write(6,1000)
      endif

c Impressions eventuelles
      if(impU.eq.1)then
         call impmat(U,nm,nm,1,nm,1,nm,' U ')
      endif
      if(impDB.eq.1)then
         call impmat(DB,nm,1,1,nm,1,1,' DB ')
      endif

1000  format(' *** splU *** : valeur propre < 0 de R''KR ')

      return
      end
