      subroutine amplitude_common(nx,ny,pmod,pobs,cmod,cobs,amp,summod,
     &     sumobs,threshmod,threshobs,thresh_scale,A,B,C,D)
      
c------------------------------------------------------------------------
c     computation of the A (=amplitude) from the SAL: idea from H.Wernli,
c     co-workers: M.Paulat and C.Frei
c     
c     Author: M.Paulat                                Date: December 2005
c------------------------------------------------------------------------
      
      implicit none
      
      integer i,j
      integer nx,ny,cmod,cobs
      real pmod(nx,ny),pobs(nx,ny)
      real summod,sumobs
      real amp,model,beob  
      real threshmod,threshobs,thresh_scale
      integer A,B,C,D
      
      summod=0.
      sumobs=0.
      threshmod=0.
      threshobs=0.
      
      do i=1, nx
         do j=1, ny
            if (pmod(i,j) .gt. 0.) then
               summod=summod+pmod(i,j)
            endif   
            if (pobs(i,j) .gt. 0.) then
               sumobs=sumobs+pobs(i,j)
            endif   
         enddo
      enddo        
      if (thresh_scale .gt. 0 ) then 
        if (maxval(pmod) .ge. 0.1) then
           threshmod=maxval(pmod)/thresh_scale
        else
           threshmod=-9.999
           summod=0.
        endif
        if (maxval(pobs) .ge. 0.1) then
           threshobs=maxval(pobs)/thresh_scale
        else
           threshobs=-9.999
           sumobs=0.
        endif
      else
        if (maxval(pmod) .ge. 0.1) then
           threshmod=abs(thresh_scale)
        else
           threshmod=-9.999
           summod=0.
        endif
        if (maxval(pobs) .ge. 0.1) then
           threshobs=abs(thresh_scale)
        else
           threshobs=-9.999
           sumobs=0.
        endif
      endif

C     calculation of the amount per gp within a chosen area (catchment)
      if (cmod .eq. 0 .or. cobs .eq. 0) then
         amp=-9.999
         if (cmod .eq. 0) then
            summod=-999.
         endif
         if (cobs .eq. 0) then
            sumobs=-999.
         endif
      else          
         model=summod/real(cmod)
         beob=sumobs/real(cobs)
         if (model .ne. 0. .and. beob .ne. 0.) then
            A=A+1
!!!   scaling
            amp=(model-beob)/(0.5*(model+beob))
         elseif (model .ne. 0. .and. beob .eq. 0.) then
            B=B+1
            amp=(model-beob)/(0.5*(model+beob))
         elseif (model .eq. 0. .and. beob .ne. 0.) then
            C=C+1
            amp=(model-beob)/(0.5*(model+beob))
         elseif (model .eq. 0. .and. beob .eq. 0.) then
            D=D+1
            amp=0.
         endif
      endif
      
      return
      end
