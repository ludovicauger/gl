C     ###### spl f77
      subroutine splb2c(n,x,G,z,lissage,s2,p,nord,m,iopt,nsdi,nsdj,
     $ inter,xd,c,irep,iW,W)

      parameter (nd=2)
      parameter (nsdmax=20)
      parameter (nmax=2000)
      parameter (nordmax=2)   
      parameter (mmax=nordmax*(nordmax+1)/2)

      implicit real*8 (a-h,o-z)

      common/splimp/imprim
      common/spl2bl/ai(nd,2,nsdmax),ns(nsdmax,nsdmax),
     $              xs(nd,nmax,nsdmax,nsdmax),zs(nmax,nsdmax,nsdmax)

      dimension x(nd,n)
      dimension G(nd,nd)
      dimension z(n)
      dimension Ds(nmax)
      dimension nsd(nd)
      dimension xd(nd,nd)
      dimension c(nmax+mmax,nsdi,nsdj)
      dimension iW(nd,m)
      dimension W(5*nmax*nmax)

      dimension ci(nd,2)

      external splT
      external splK

c Initialisation de Ds
      do 10 in=1,nmax
         Ds(in)=1.
10    continue

c Generation des sous-domaines
      nsd(1)=nsdi
      nsd(2)=nsdj
      call splbsd(nd,nsd,inter,xd,ai)

      lordre=0

c Calcul des splines par sous-domaines
      do 100 insd=1,nsdi
      do 100 jnsd=1,nsdj
         ci(1,1)=ai(1,1,insd)
         ci(1,2)=ai(1,2,insd)
         ci(2,1)=ai(2,1,jnsd)
         ci(2,2)=ai(2,2,jnsd)
c       Selection des points
         call splbsel(nd,n,x,z,ci(:,1),ci(:,2),nmax,ns(insd,jnsd),
     $   xs(:,:,insd,jnsd),zs(:,insd,jnsd),irep)

      if(imprim.ge.1) then
         write(6,1000)insd,jnsd
         write(6,1001)ai(1,1,insd),ai(1,2,insd),ai(2,1,jnsd)
     $   ,ai(2,2,jnsd)
         write(6,1002)ns(insd,jnsd)
      end if

         if(irep.ne.0)then
            write(6,2000)
            irep=-4
            CALL ABOR1_SFX('SPLINES: ABORT')
         else if(ns(insd,jnsd).le.m)then
            write(6,3000)
         endif

c       Calcul de la spline
         if(ns(insd,jnsd).gt.m)then
           nn = ns(insd,jnsd)
           call sp0cvq(nd,nord,m,nn,xs(:,1:nn,insd,jnsd)
     $     ,G,zs(1:nn,insd,jnsd),Ds,s2,p,lissage,lordre,iopt
     $     ,c(1:nn+m,insd,jnsd),irep,iW,W(1:7*nn**2),splT,splK)
         endif
100   continue

1000  format(' *** splb2c *** :',/,'sd : i = ',i5,' j = ',i5)              
1001  format(' limites: x :',2f11.1,' y :',2f11.1)
1002  format(' nombre de points :',i5)
2000  format(' *** splb2c *** : nombre de points trop grand')
3000  format(' *** splb2c *** : nb de pts <= m : coef non calcules')

      return
      end
