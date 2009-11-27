C     ###### spl f77
      subroutine splbsd(nd,nsd,inter,xd,ai)

      parameter (nsdmax=20)
      parameter (ndmax=4)

      implicit real*8 (a-h,o-z)

      dimension nsd(nd)
      dimension xd(nd,nd)
      dimension ai(nd,nd,nsdmax)
      dimension dxi(ndmax)
      dimension dxr(ndmax)

      do 01 id=1,nd
         dxi(id)=xd(2,id)-xd(1,id)
         dxi(id)=dxi(id)/nsd(id)
         dxr(id)=dxi(id)/(2*inter-2)
01    continue

      do 10 id=1,nd
         ai(id,1,1)=xd(1,id)
         do 05 insd=2,nsd(id)
            ai(id,1,insd)=xd(1,id)+(insd-1)*dxi(id)-dxr(id)
05       continue
         ai(id,2,nsd(id))=xd(2,id)
         do 06 insd=1,nsd(id)-1
            ai(id,2,insd)=xd(2,id)-(nsd(id)-insd)*dxi(id)+dxr(id)
06       continue
10    continue

      return
      end
