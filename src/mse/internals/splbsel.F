C     ###### spl f77
      subroutine splbsel(nd,n,x,z,ai,bi,nmax,ns,xs,zs,irep)

      parameter (nsdmax=20)

      implicit real*8 (a-h,o-z)

      dimension x(nd,n)
      dimension z(n)
      dimension ai(nd)
      dimension bi(nd)
      dimension xs(nd,nmax)
      dimension zs(nmax)

      irep=0

      ns=0
      do 10 in=1,n
         do 05 id=1,nd
            if(x(id,in).lt.ai(id).or.x(id,in).gt.bi(id))goto 10
05       continue
         ns=ns+1
         if(ns.gt.nmax)then
            irep=-1
            return
         endif
         do 06 id=1,nd
            xs(id,ns)=x(id,in)
06       continue
         zs(ns)=z(in)
10    continue

      return
      end
