C     ###### spl f77
      subroutine spl2c(n,x,G,z,lissage,s2,p,lordre,nord,m,iopt,c,irep
     $     ,iW,W)

      parameter (nd=2)
      parameter (nmax=2000)

      implicit real*8 (a-h,o-z)

      common/splds/Ds(nmax)

      dimension x(nd,*)
      dimension G(nd,nd)
      dimension z(*)
      dimension c(*)
      dimension W(*)
      dimension iW(*)

      external splT,splK

c Test sur le nb de points
      if(n.gt.nmax)then
         print 1000,nmax
         return
      endif

c Constitution de la matrice de ponderations Ds
      do 10 in=1,n
         Ds(in)=1.
10    continue

c Appel de sp0cvQ
      call sp0cvq(nd,nord,m,n,x,G,z,Ds,s2,p,lissage,lordre,iopt
     $ ,c,irep,iW,W,splT,splK)

      return

 1000 format(' *** spl2c *** : nombre de points >',i5)

      end
