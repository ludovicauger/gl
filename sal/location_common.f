      subroutine location_common(nx,ny,pmod,pobs,delta,summod,sumobs,
     &     dist,locmodx,locmody,locobsx,locobsy,maxdist,mdv)
      
c-----------------------------------------------------------------------
c     computation of the L (=location) from the SAL: idea from H.Wernli, 
c     co-workers: M.Paulat and C.Frei 
c     
c     Author: M.Paulat                               Date: December 2005
c-----------------------------------------------------------------------

      use glkind, only: jpim,jprb
      implicit none
      
      integer(kind=jpim) i,j,ii,nn
      integer(kind=jpim) nx,ny
      real(kind=jprb) pmod(nx,ny),pobs(nx,ny)
      real(kind=jprb) delta

      real(kind=jprb) x(nx*ny),y(nx*ny)
      real(kind=jprb) distx,disty,distxy
      real(kind=jprb) summod,sumobs
      real(kind=jprb) ratmod(nx,ny),ratobs(nx,ny)    
      real(kind=jprb) locmodx,locmody,locobsx,locobsy
      real(kind=jprb) modcoord,obscoord
      real(kind=jprb) dist,maxdist,mdv
      
!!!   calculate maximum distance in the chosen area
      ii=0
      do i=1, nx
         do j=1, ny
            if (abs(pmod(i,j)-mdv) > 1.e-6) then
               ii=ii+1
               x(ii)=i
               y(ii)=j
            endif
         enddo
      enddo
      nn=ii
      
      maxdist=0.                ! in kilometer
      do i=1,nn
         do j=1,nn
            distx=((x(j)-x(i))*delta)**2
            disty=((y(j)-y(i))*delta)**2
            distxy=sqrt(distx+disty)
            if (distxy .gt. maxdist) then
               maxdist=distxy
            endif            
         enddo
      enddo
      print *,'maximum distance in the chosen area (km): ',maxdist
      
!!!   calculation of the center of gravity and the resulting cg-distance
!!!   between model and observations
      
      locmodx=0.
      locmody=0.
      locobsx=0.
      locobsy=0.
      dist=0.
      
      do i=1, nx
         do j=1, ny
            ratmod(i,j)=0.
            ratobs(i,j)=0.
         enddo
      enddo
         
      do i=1, nx
         do j=1, ny
            if (summod .gt. 0.) then
               if (pmod(i,j) .gt. 0.) then
                  ratmod(i,j)=pmod(i,j)/summod
               endif
            elseif (summod .lt. 0.) then
               ratmod(i,j)=-999.
            endif
            if (sumobs .gt. 0.) then                    
               if (pobs(i,j) .gt. 0.) then
                  ratobs(i,j)=pobs(i,j)/sumobs
               endif
            elseif (sumobs .lt. 0.) then                    
               ratobs(i,j)=-999.
            endif
         enddo
      enddo
      
      do i=1, nx
         do j=1, ny
            if (ratmod(i,j) .gt. 0.) then   
               locmodx=locmodx+ratmod(i,j)*i
               locmody=locmody+ratmod(i,j)*j                            
            elseif (ratmod(i,j) .lt. 0.) then
               locmodx=-99.9
               locmody=-99.9
            endif    
            if (ratobs(i,j) .gt. 0.) then   
               locobsx=locobsx+ratobs(i,j)*i
               locobsy=locobsy+ratobs(i,j)*j                            
            elseif (ratobs(i,j) .lt. 0.) then
               locobsx=-99.9
               locobsy=-99.9
            endif    
         enddo
      enddo                
      
      if (locmodx .gt. 0. .and. locmody .gt. 0.) then
         modcoord=1.
      else
         modcoord=0.
      endif      
      if (locobsx .gt. 0. .and. locobsy .gt. 0.) then         
         obscoord=1.
      else   
         obscoord=0.
      endif      
      if (modcoord .eq. 1. .and. obscoord .eq. 1.) then
c     calculate distance (in km)
         distx=((locobsx-locmodx)*delta)**2
         disty=((locobsy-locmody)*delta)**2
         dist=sqrt(distx+disty)
         dist=dist/maxdist
      elseif (modcoord .eq. 0. .and. obscoord .eq. 0.) then
         dist=0.
      else
         dist=-9.999            
      endif    
      
      return
      end
