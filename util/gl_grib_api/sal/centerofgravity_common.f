      subroutine centerofgravity_common(nx,ny,n,iobj,jobj,sobj,rr,
     &     sumrr,locx,locy,maxobj,maxgp)
      
c-----------------------------------------------------------------------
c     computation of the L (=location) part II from the SAL: idea from 
c     H.Wernli, 
c     co-workers are M.Paulat and C.Frei 
c     
c     Author: M.Paulat                               Date: February 2007
c-----------------------------------------------------------------------
      
      use glkind, only: jpim,jprb
      implicit none
      
      integer(kind=jpim)   nx,ny
      real(kind=jprb)      rr(nx,ny),sumrr
      integer(kind=jpim)   i,n,maxobj,maxgp
      integer(kind=jpim)   iobj(maxobj,maxgp),
     &                     jobj(maxobj,maxgp),sobj(maxobj)
!!!   ------------->(nobj,sobj)--->(nobj,sobj)--->(nobj)             

      real(kind=jprb) rat(nx,ny)
      real(kind=jprb) locx,locy
      
      locx=0._jprb
      locy=0._jprb
      do i=1,sobj(n)
         rat(iobj(n,i),jobj(n,i))=0._jprb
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
