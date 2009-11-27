C     ###### spl f77
      subroutine splb2e1(nord,m,G,nsdi,nsdj,c,xe
     $ ,idx,idx1,idy,idy1,ze,iW,we,splT,splK)

      parameter (nd=2)
      parameter (nmax=2000)
      parameter (nordmax=2)
      parameter (mmax=nordmax*(nordmax+1)/2)
      parameter (nsdmax=20)

      implicit real*8 (a-h,o-z)

      common/spl2bl/ai(nd,2,nsdmax),n(nsdmax,nsdmax),
     $              x(nd,nmax,nsdmax,nsdmax),z(nmax,nsdmax,nsdmax)

      dimension G(nd,nd)
      dimension c(nmax+mmax,nsdi,nsdj)
      dimension xe(nd)
      dimension iW(nd,m)
      dimension we(nmax+3*mmax)

      external splT,splK

      ne=1

c Calcul de la spline pour le sd idx*idy
      if(idx1.eq.0.and.idy1.eq.0)then
         if(n(idx,idy).ge.m)then
            nn=n(idx,idy)
            call sple(nd,nord,m,nn,x(:,1:nn,idx,idy),G,
     $      c(1:nn+m,idx,idy),ne,xe,ze,iW,we,splT,splK)
         endif
         return

c Calcul de la spline pour le sd idx*idx1
      else if(idx1.ne.0.and.idy1.eq.0)then
         if(n(idx,idy).ge.m.or.n(idx1,idy).ge.m)then
            r=(xe(1)-ai(1,1,idx1))/(ai(1,2,idx)-ai(1,1,idx1))
            alpha=(r-1.)*(r-1.)*(2*r+1.)
            ax=0.
            ax1=0.
            sum_a=0.
            if(n(idx,idy).ge.m)then
               ax=alpha
               sum_a=sum_a+ax
               nn=n(idx,idy)
               call sple(nd,nord,m,nn,x(:,1:nn,idx,idy),G,
     $         c(1:nn+m,idx,idy),ne,xe,zxy,iW,we,splT,splK)
            endif
            if(n(idx1,idy).ge.m)then
               ax1=1.-alpha
               sum_a=sum_a+ax1
               nn=n(idx1,idy)
               call sple(nd,nord,m,nn,x(:,1:nn,idx1,idy),G,
     $         c(1:nn+m,idx1,idy),ne,xe,zx1y,iW,we,splT,splK)
            endif
            ax=ax  /sum_a
            ax1=ax1/sum_a
            ze=ax*zxy+ax1*zx1y
         endif
         return

c Calcul de la spline pour le sd idx*idy1
      else if(idx1.eq.0.and.idy1.ne.0)then
         if(n(idx,idy).ge.m.or.n(idx,idy1).ge.m)then
            r=(xe(2)-ai(2,1,idy1))/(ai(2,2,idy)-ai(2,1,idy1))
            alpha=(r-1.)*(r-1.)*(2*r+1.)
            ay=0.
            ay1=0.
            sum_a=0.
            if(n(idx,idy).ge.m)then
               ay=alpha
               sum_a=sum_a+ay
               nn=n(idx,idy)
               call sple(nd,nord,m,nn,x(:,1:nn,idx,idy),G,
     $         c(1:nn+m,idx,idy),ne,xe,zxy,iW,we,splT,splK)
            endif
            if(n(idx,idy1).ge.m)then
               ay1=1.-alpha
               sum_a=sum_a+ay1
               nn=n(idx,idy1)
               call sple(nd,nord,m,nn,x(:,1:nn,idx,idy1),G,
     $         c(1:nn+m,idx,idy1),ne,xe,zxy1,iW,we,splT,splK)
            endif
            ay=ay  /sum_a
            ay1=ay1/sum_a
            ze=ay*zxy+ay1*zxy1
         endif
         return

c Calcul de la spline idx*idy, idx1*idy, idx*idy1, idx1*idy1
      else if(idx1.ne.0.and.idy1.ne.0)then
         if(n(idx,idy).ge.m.or.n(idx1,idy1).ge.m
     $   .or.n(idx,idy1).ge.m.or.n(idx1,idy1).ge.m)then
            rx=(xe(1)-ai(1,1,idx1))/(ai(1,2,idx)-ai(1,1,idx1))
            alphax=(rx-1.)*(rx-1.)*(2*rx+1.)
            ry=(xe(2)-ai(2,1,idy1))/(ai(2,2,idy)-ai(2,1,idy1))
            alphay=(ry-1.)*(ry-1.)*(2*ry+1.)
            axy=0.
            ax1y=0.
            axy1=0.
            ax1y1=0.
            sum_a=0.
            if(n(idx,idy).ge.m)then
               axy=alphax*alphay
               sum_a=sum_a+axy
               nn=n(idx,idy)
               call sple(nd,nord,m,nn,x(:,1:nn,idx,idy),G,
     $         c(1:nn+m,idx,idy),ne,xe,zxy,iW,we,splT,splK)
            endif
            if(n(idx1,idy).ge.m)then
               ax1y=(1-alphax)*alphay
               sum_a=sum_a+ax1y
               nn=n(idx1,idy)
               call sple(nd,nord,m,nn,x(:,1:nn,idx1,idy),G,
     $         c(1:nn+m,idx1,idy),ne,xe,zx1y,iW,we,splT,splK)
            endif
            if(n(idx,idy1).ge.m)then
               axy1=alphax*(1-alphay)
               sum_a=sum_a+axy1
               nn=n(idx,idy1)
               call sple(nd,nord,m,nn,x(:,1:nn,idx,idy1),G,
     S         c(1:nn+m,idx,idy1),ne,xe,zxy1,iW,we,splT,splK)
            endif
            if(n(idx1,idy1).ge.m)then
               ax1y1=(1-alphax)*(1-alphay)
               sum_a=sum_a+ax1y1
               nn=n(idx1,idy1)
               call sple(nd,nord,m,nn,x(:,1:nn,idx1,idy1),G,
     $         c(1:nn+m,idx1,idy1),ne,xe,zx1y1,iW,we,splT,splK)
            endif
            axy=axy    /sum_a
            ax1y=ax1y  /sum_a
            axy1=axy1  /sum_a
            ax1y1=ax1y1/sum_a
            ze=axy*zxy+axy1*zxy1+ax1y*zx1y+ax1y1*zx1y1
         endif
         return
      endif

      return
      end
