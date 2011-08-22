      subroutine structure_common(nx,ny,rr,nobj,sobj,iobj,jobj,vol,
     &     thresh,maxobj,maxgp)
      
c------------------------------------------------------------------------
c     computation of the S (=structure) from the SAL: idea from H.Wernli,
c     co-workers are M.Paulat and C.Frei
c     
c     Author: M.Paulat                                 Date: January 2006
c------------------------------------------------------------------------
      
      use glkind, only: jpim,jprb
      implicit none
      
      integer(kind=jpim)   nx,ny
      real(kind=jprb)      rr(nx,ny)

      integer(kind=jpim)   nobj,i,n,maxobj,maxgp
      integer(kind=jpim)   iobj(maxobj,maxgp),jobj(maxobj,maxgp),
     &                     sobj(maxobj)
!!!   ------------->(nobj,sobj)--->(nobj,sobj)--->(nobj)             
      real(kind=jprb) thresh,sumab,sumbe
      real(kind=jprb) vol                  ! scaled and object-averaged prec.volume
      real(kind=jprb) maxrr(nobj),volrr(nobj),sumrobj(nobj)
      real(kind=jprb) scalerr(nx,ny) 
      
      vol=0._jprb
      do n=1,nobj
         maxrr(n)=0._jprb
         volrr(n)=0._jprb
         sumrobj(n)=0
      enddo
      
      do n=1,nobj
ccc   calculate the maximum precipitation of every object
         do i=1,sobj(n)
            if (rr(iobj(n,i),jobj(n,i)) .gt. maxrr(n)) then
               maxrr(n)=rr(iobj(n,i),jobj(n,i))
            endif
         enddo
         
         do i=1,sobj(n)
ccc   precipitation sum of every object (dependent on a threshold)        
            if (rr(iobj(n,i),jobj(n,i)) .ge. thresh) then
               sumrobj(n)=sumrobj(n)+rr(iobj(n,i),jobj(n,i))
ccc   scaling at every gp of the object with the max.prec.
               scalerr(iobj(n,i),jobj(n,i))=
     &              rr(iobj(n,i),jobj(n,i))/maxrr(n)
            endif
         enddo
ccc   calculate the (scaled) prec.volume of every object
         do i=1,sobj(n)
            volrr(n)=volrr(n)+scalerr(iobj(n,i),jobj(n,i))
         enddo
      enddo   
      
      sumab=0._jprb
      sumbe=0._jprb
      do n=1,nobj
         sumab=sumab+sumrobj(n)*volrr(n)
         sumbe=sumbe+sumrobj(n)
      enddo
      vol=sumab/sumbe
      
      return
      end
