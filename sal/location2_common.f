      subroutine location2_common(nx,ny,rr,delta,nobj,sobj,iobj,jobj,
     &     cgx,cgy,maxobj,maxgp,dmom,sumrr)
      
c--------------------------------------------------------------------------
c     computation of L (=location part II) from the SAL: idea from H.Wernli
c     co-workers: M.Paulat and C.Frei
c     
c     Author: M.Paulat                                Date: February 2007
c--------------------------------------------------------------------------
      
      use glkind, only: jpim,jprb
      implicit none
      
      integer(kind=jpim)   nx,ny
      real(kind=jprb)      rr(nx,ny),delta

      integer(kind=jpim)   nobj,i,n,maxobj,maxgp
      integer(kind=jpim)   iobj(maxobj,maxgp),
     &                     jobj(maxobj,maxgp),
     &                     sobj(maxobj)
!!!   ------------->(nobj,sobj)--->(nobj,sobj)--->(nobj)             
      
      real(kind=jprb) cglon(nobj),cglat(nobj),cgx,cgy
      real(kind=jprb) distobj(nobj),distx,disty
      real(kind=jprb) sumobj(nobj),sumrr,dmom
      
ccc   Initialize counters
      sumrr = 0._jprb
      dmom  = 0._jprb

      do n=1,nobj
         sumobj(n)=0
      enddo
      
ccc   calculation of precipitation sum of every object
      do n=1,nobj
         do i=1,sobj(n)
            sumobj(n)=sumobj(n)+rr(iobj(n,i),jobj(n,i))
         enddo
      enddo
      
ccc   calculation of distance CG(OBJ)<-->CG(AREA)
      do n=1,nobj
         call centerofgravity_common(nx,ny,n,iobj,jobj,sobj,rr,
     &        sumobj(n),cglon(n),cglat(n),maxobj,maxgp)
c     calculate distance (in km)
         distx=((cgx-cglon(n))*delta)**2
         disty=((cgy-cglat(n))*delta)**2
         distobj(n)=sqrt(distx+disty)
      enddo
      
      do n=1,nobj
         dmom=dmom+distobj(n)*sumobj(n)
         sumrr=sumrr+sumobj(n)
      enddo
      
      dmom=dmom/sumrr
      
      return
      end
