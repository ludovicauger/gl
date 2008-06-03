C     ###### spl f77
      subroutine splp(nd,m,n,s2,p,lissage,b,w,irep)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      nm=n-m

      if(lissage.eq.1)then
c        Recherche de la valeur de P pour S2 connu, par la methode de Wahba
         p0=0.
         call splps2v(m,n,b,w,s2,p0,p,irep)
         if(irep.ne.0)then
            irep=-2
            return
         endif

      else if(lissage.eq.10)then
c        Recherche de la valeur de P pour S2 connu, par la methode de Reinsch
         p0=0.
         call splpr(m,n,b,w,s2,p0,p,irep)
         if(irep.ne.0)then
            irep=-2
            return
         endif

      else if(lissage.eq.2)then
c        Recherche de la valeur de P par la methode de G.C.V
         p0=0.
         call splpv(m,n,b,w,p0,p,irep)
         if(irep.ne.0)then
            irep=-3
         endif

c        Calcul de la variance d'erreur de mesure correspondante
         call spls2v(m,n,b,w,p,s2)

      else if(lissage.eq.3)then
c        Calcul de l'ajustement correspondant a une valeur de P donnee
         call splrs(m,n,b,w,p,s2)

      endif

      return
      end
