C     ###### spl f77
      subroutine sp0nop(nordopt,nd,m,n,x,G,z,Ds,s2,p,lissage,lordre
     $     ,iopt,irep,iW,W,splT,splK)

      parameter (nordmax=2)

      implicit real*8 (a-h,o-z)

      dimension x(nd,n)
      dimension G(nd,nd)
      dimension z(n)
      dimension Ds(n)
      dimension iW(nd,m)
      dimension W(7*n*n)
      dimension Vm(nordmax)
      dimension s2save(nordmax)
      dimension psave(nordmax)
      dimension msave(nordmax)

      external splT,splK

      if(lordre.eq.0)then

c        Recherche de p seulement avec nord fixe
c        ---------------------------------------

         if(iopt.eq.0)then

            call spl0R(nd,nordopt,m,n,x,Ds,irep,iW,W,splT)
            call spl0U(nd,nordopt,m,n,x,G,W,splK)

         endif

         call spl0w(m,n,z,W)
         call spl0p(nd,m,n,s2,p,lissage,irep,W)

      else

c        Recherche de nordopt et popt
c        ----------------------------

         nordmi=nd/2 + 1
         nordma=nordmax

c        Calcul de l'ordre maximal pour le nombre de points n
10       continue
         call splm(nd,nord,m)
         if(n.gt.m)then
            nord=nord+1
            goto 10
         endif
         if(nord.lt.nordmax)nordma=nord

c        Calcul de Vm pour les differents ordre
         do 100 nord=nordmi,nordma
            call splm(nd,nord,m)
            call spl0R(nd,nord,m,n,x,Ds,irep,iW,W,splT)
            call spl0U(nd,nord,m,n,x,G,W,splK)
            call spl0w(m,n,z,W)
            call spl0p(nd,m,n,s2,p,lissage,irep,W)
            s2save(nord)=s2
            psave(nord)=p
            if(irep.eq.0)then
               call spl0V(m,n,p,Vm(nord),W)
               write(6,1000)nord,p,Vm(nord)
            else
               if(nord.eq.nordmi)then
                  nordopt=nord
                  return
               else
                  nordm=nord-1
                  irep=0
                  goto 200
               endif
            endif
100      continue
         nordm=nordma

c        Recherche de l'ordre optimal
200      Vmmin=1.e200
         do 300 nord=nordmi,nordm
            if(Vm(nord).lt.Vmmin)then
               Vmmin=Vm(nord)
               nordopt=nord
               m=msave(nord)
               s2=s2save(nord)
               p=psave(nord)
            endif
300      continue
         write(6,2000)nordopt
      endif

1000  format(' *** cnord *** : nord = ',i5,' p = ',g15.5,' Vm = ',g15.5)
2000  format(' *** cnord *** : ordre optimal = ',i5)

      return

      end
