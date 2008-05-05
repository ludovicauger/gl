      subroutine centerofgravity_common(nx,ny,n,iobj,jobj,sobj,rr,
     &     sumrr,locx,locy,maxobj,maxgp)
      
c-----------------------------------------------------------------------
c     computation of the L (=location) part II from the SAL: idea from 
c     H.Wernli, 
c     co-workers are M.Paulat and C.Frei 
c     
c     Author: M.Paulat                               Date: February 2007
c-----------------------------------------------------------------------
      
      implicit none
      
      integer   nx,ny
      real      rr(nx,ny),sumrr
      integer	i,n,maxobj,maxgp
      integer	iobj(maxobj,maxgp),jobj(maxobj,maxgp),sobj(maxobj)
!!!   ------------->(nobj,sobj)--->(nobj,sobj)--->(nobj)             

      real rat(nx,ny)
      real locx,locy
      
      locx=0.
      locy=0.
      do i=1,sobj(n)
         rat(iobj(n,i),jobj(n,i))=0.
      enddo
      
      do i=1,sobj(n)
         rat(iobj(n,i),jobj(n,i))=rr(iobj(n,i),jobj(n,i))/sumrr
      enddo
      
      do i=1,sobj(n)
         locx=locx+rat(iobj(n,i),jobj(n,i))*iobj(n,i)
         locy=locy+rat(iobj(n,i),jobj(n,i))*jobj(n,i)
      enddo                

      return
      end
