C     ###### spl f77
      subroutine splb2e(nord,m,G,nsdi,nsdj,c,ne,xe,ze,we,iW,W)

      parameter (nd=2)
      parameter (nsdmax=20)
      parameter (nmax=2000)
      parameter (nordmax=2)  
      parameter (mmax=nordmax*(nordmax+1)/2)

      implicit real*8 (a-h,o-z)

      common/spl2bl/ai(nd,2,nsdmax),ns(nsdmax,nsdmax),
     $              xs(nd,nmax,nsdmax,nsdmax),zs(nmax,nsdmax,nsdmax)

      dimension G(nd,nd)
      dimension nsd(nd)
      dimension c(nmax+mmax,nsdi,nsdj)
      dimension xe(nd,ne)
      dimension ze(ne)
      dimension we(nmax+3*mmax)
      dimension iW(nd,m)
      dimension W(5*nmax*nmax)

      external splT,splK

      nsd(1)=nsdi
      nsd(2)=nsdj

      do 10 ine=1,ne
         id=1
         call splbfin(nd,xe(:,ine),nsd,ai,id,idx,idx1)
         id=2
         call splbfin(nd,xe(:,ine),nsd,ai,id,idy,idy1)
         call splb2e1(nord,m,G,nsdi,nsdj,c
     $   ,xe(:,ine),idx,idx1,idy,idy1,ze(ine),iW,we,splT,splK)
10    continue

      return
      end
