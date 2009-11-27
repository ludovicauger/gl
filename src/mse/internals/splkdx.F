C     ###### spl f77
      subroutine splKdx(nd,nord,n1,x1,n2,x2,G,idx,RK)

      implicit real*8 (a-h,o-z)

      dimension x1(nd,*)
      dimension x2(nd,*)
      dimension G(nd,nd)
      dimension RK(n1,*)

c  Exposant du noyau
      exp=(2*nord-nd)/2.

      if(mod(nd,2).eq.0)then

c     Calcul de K dans le cas d'un espace de dimension paire

         isigne=(-1)**(1+nord+nd/2)
         do 110 i1=1,n1
            do 110 i2=1,n2
               d2=0.
               dd2=0.
               do 100 id=1,nd
               do 100 jd=1,nd
                  di=x1(id,i1)-x2(id,i2)
                  dj=x1(jd,i1)-x2(jd,i2)
                  d2=d2 + G(id,jd)*di*dj
                  if(id.eq.idx)then
                     dd2=dd2 + G(id,jd)*dj
                  endif
                  if(jd.eq.idx)then
                     dd2=dd2 + G(id,jd)*di
                  endif
100            continue
               if(d2.ne.0.)then
                  if(exp.gt.1.)then
                    RK(i1,i2) = isigne * .5
     $              * ( d2**(exp-1.) + log(d2) * exp*d2**(exp-1.) )*dd2
                  else
                    RK(i1,i2) = isigne * .5 * ( 1. + log(d2) )*dd2
                  endif
               else
                  RK(i1,i2)=0.
               endif
110      continue

      else

c     Calcul de K dans le cas d'un espace de dimension impaire

         isigne=(-1)**(nord+nd/2)
         do 210 i1=1,n1
            do 210 i2=1,n2
               d2=0.
               dd2=0.
               do 200 id=1,nd
               do 200 jd=1,nd
                  di=x1(id,i1)-x2(id,i2)
                  dj=x1(jd,i1)-x2(jd,i2)
                  d2=d2 + G(id,jd)*di*dj
                  if(id.eq.idx)then
                     dd2=dd2 + G(id,jd)*dj
                  endif
                  if(jd.eq.idx)then
                     dd2=dd2 + G(id,jd)*di
                  endif
200            continue
               if(d2.ne.0.)then
                  RK(i1,i2) = isigne * exp * (d2**(exp-1.)) * dd2
               else
                  RK(i1,i2)=0.
               endif
210      continue

      endif

      return
      end
