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
            if (abs(pmod(i,j)-mdv) > 1.e-6_jprb) then
               ii=ii+1
               x(ii)=i
               y(ii)=j
            endif
         enddo
      enddo
      nn=ii
      
      maxdist=0._jprb                ! in kilometer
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
      
      locmodx=0._jprb
      locmody=0._jprb
      locobsx=0._jprb
      locobsy=0._jprb
      dist=0._jprb
      
      do i=1, nx
         do j=1, ny
            ratmod(i,j)=0._jprb
            ratobs(i,j)=0._jprb
         enddo
      enddo
         
      do i=1, nx
         do j=1, ny
            if (summod .gt. 0._jprb) then
               if (pmod(i,j) .gt. 0._jprb) then
                  ratmod(i,j)=pmod(i,j)/summod
               endif
            elseif (summod .lt. 0._jprb) then
               ratmod(i,j)=-999._jprb
            endif
            if (sumobs .gt. 0._jprb) then                    
               if (pobs(i,j) .gt. 0._jprb) then
                  ratobs(i,j)=pobs(i,j)/sumobs
               endif
            elseif (sumobs .lt. 0._jprb) then                    
               ratobs(i,j)=-999._jprb
            endif
         enddo
      enddo
      
      do i=1, nx
         do j=1, ny
            if (ratmod(i,j) .gt. 0._jprb) then   
               locmodx=locmodx+ratmod(i,j)*i
               locmody=locmody+ratmod(i,j)*j                            
            elseif (ratmod(i,j) .lt. 0._jprb) then
               locmodx=-99.9_jprb
               locmody=-99.9_jprb
            endif    
            if (ratobs(i,j) .gt. 0._jprb) then   
               locobsx=locobsx+ratobs(i,j)*i
               locobsy=locobsy+ratobs(i,j)*j                            
            elseif (ratobs(i,j) .lt. 0._jprb) then
               locobsx=-99.9_jprb
               locobsy=-99.9_jprb
            endif    
         enddo
      enddo                
      
      if (locmodx .gt. 0._jprb .and. locmody .gt. 0._jprb) then
         modcoord=1._jprb
      else
         modcoord=0._jprb
      endif      
      if (locobsx .gt. 0._jprb .and. locobsy .gt. 0._jprb) then         
         obscoord=1._jprb
      else   
         obscoord=0._jprb
      endif      
      if (modcoord .eq. 1._jprb .and. obscoord .eq. 1._jprb) then
c     calculate distance (in km)
         distx=((locobsx-locmodx)*delta)**2
         disty=((locobsy-locmody)*delta)**2
         dist=sqrt(distx+disty)
         dist=dist/maxdist
      elseif (modcoord .eq. 0._jprb .and. obscoord .eq. 0._jprb) then
         dist=0._jprb
      else
         dist=-9.999_jprb            
      endif    
      
      return
      end
