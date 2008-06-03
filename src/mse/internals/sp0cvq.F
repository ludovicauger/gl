C     ###### spl f77
      subroutine sp0cvQ(nd,nord,m,n,x,G,z,Ds,s2,p,lissage,lordre,iopt
     $     ,c,irep,iW,W,splT,splK)

      parameter (ndmax=4)

      implicit real*8 (a-h,o-z)

      common/splimp/imprim

      dimension x(nd,n)
      dimension G(nd,nd)
      dimension z(n)
      dimension Ds(n)
      dimension c(n+m)
      dimension iW(nd,m)
      dimension W(7*n*n)

      external splT,splK

c Test des differents parametres
      if(nord.lt.1)then
         write(6,1000)
         goto 10
      else if(m.lt.0)then
         write(6,2000)
         goto 10
      else if(n.lt.m)then
         write(6,3000)
         goto 10
      else if(s2.lt.0.)then
         write(6,4000)
         goto 10
      else if(p.lt.0.)then
         write(6,5000)
c         goto 10
      else if((lissage.lt.0.or.lissage.gt.3).and.lissage.ne.10)then
         write(6,6000)
         goto 10
      else if(lordre.lt.0.or.lordre.gt.1)then
         write(6,7000)
         goto 10
      else if(iopt.lt.0.or.iopt.gt.1)then
         write(6,8000)
         goto 10
      endif
      goto 20

 10   continue
      irep=-1
      return

c Determination de nord opt ou de p pot
 20   continue
      if(      lordre.eq.1
     $     .or.lissage.eq.1.or.lissage.eq.10
     $     .or.lissage.eq.2)then
         call sp0nop(nord,nd,m,n,x,G,z,Ds,s2,p,lissage,lordre,iopt
     $        ,irep,iW,W,splT,splK)
      else if(lissage.eq.0)then
         p=0.
      endif

      if(lissage.eq.0.or.lissage.eq.3.or.lordre.eq.1)then

         if(iopt.eq.0)then

c       Calcul de la matrice R des vecteurs propres de I-Tm*((Tm'*Tm)-1)*Tm'
            call spl0R(nd,nord,m,n,x,Ds,irep,iW,W,splT)
            if(imprim.eq.1) print *,' *** sp0cvq *** : fin de spl0R'
            if(irep.ne.0) return

c       Calcul de la matrice U des vecteurs propres de R'*K*R
            call spl0U(nd,nord,m,n,x,G,W,splK)
            if(imprim.eq.1) print *,' *** sp0cvq *** : fin de spl0U'

         endif

c     Calcul de w
         call spl0w(m,n,z,W)
         if(imprim.eq.1) print *,' *** sp0cvq *** : fin de spl0w'

c     Calcul de s2 pour lissage=3
         if(lissage.eq.3)then
            call spl0rs(m,n,p,s2,W)
         endif

      endif

c Calcul de Q
      call sp0vpQ(m,n,p,W)
      if(imprim.eq.1) print *,' *** sp0cvq *** : fin de sp0vpQ'

c Calcul des coefficients c et d
      call spl0c(nd,nord,m,n,x,G,z,Ds,c,iW,W,splT,splK)
      if(imprim.eq.1) print *,' *** sp0cvq *** : fin de spl0c'

      return

 1000 format(' *** sp0cvq *** : nord < 1')
 2000 format(' *** sp0cvq *** : m < 0 ')
 3000 format(' *** sp0cvq *** : n < m ')
 4000 format(' *** sp0cvq *** : s2 < 0')
 5000 format(' *** sp0cvq *** : p < 0 ')
 6000 format(' *** sp0cvq *** : lissage < 0 ou > 3')
 7000 format(' *** sp0cvq *** : lordre < 0 ou > 1')
 8000 format(' *** sp0cvq *** : iopt <0 ou > 1')

      end
