      subroutine amplitude_common(nx,ny,pmod,pobs,cmod,cobs,amp,summod,
     &     sumobs,threshmod,threshobs,thresh_scale,rvalue,A,B,C,D)
      
c     -------------------------------------------------------------------
c     computation of the A (=amplitude) from the SAL: idea from H.Wernli,
c     co-workers are M.Paulat and C.Frei
c     
c     Author: M.Paulat                                Date: December 2005
c     
c     UPDATE August 2008 (Matthias Zimmer)
c 
c     Determination of Contour Threshold with the 95 Percentile instead of 
c     the maximum precipitation value. 
c     new variable: rvalue (given in namelist, 95 percentile default)     
c     -------------------------------------------------------------------
      
      use glkind, only: jpim,jprb
      implicit none
      
      integer(kind=jpim) i,j
      integer(kind=jpim) nx,ny,cmod,cobs,iobs,imod,nmod,nobs
      real(kind=jprb) pmod(nx,ny),pobs(nx,ny)
      real(kind=jprb) summod,sumobs,sobs(nx*ny),smod(nx*ny)
      real(kind=jprb) amp,model,beob  
      real(kind=jprb) threshmod,threshobs,thresh_scale
      integer(kind=jpim) A,B,C,D
      real(kind=jprb) rvalue
      
      summod=0._jprb
      sumobs=0._jprb
      threshmod=0._jprb
      threshobs=0._jprb
      iobs      = 0
      imod      = 0
      
      do i=1, nx
         do j=1, ny
            if (pmod(i,j) .gt. 0._jprb) then
               summod=summod+pmod(i,j)
            endif   
            if (pobs(i,j) .gt. 0._jprb) then
               sumobs=sumobs+pobs(i,j)
            endif   
            if (pmod(i,j) .ge. 0.1_jprb)then 
               imod=imod+1
               smod(imod)=pmod(i,j)
            endif
             if (pobs(i,j) .ge. 0.1_jprb)then 
                iobs=iobs+1
                sobs(iobs)=pobs(i,j)
            endif
         enddo
      enddo        

c     Fixed (thresh_scale<=0) or changing (thresh_scale>0) threshold
      if (thresh_scale .gt. 0 ) then 

c       model
        if (imod .gt. 0) then
           call sort(imod,smod(1:imod))
           nmod = nint(rvalue*imod)
           threshmod = smod(nmod)/thresh_scale
        else
           threshmod=-9.999_jprb
           summod=0._jprb
        endif

c       observation
        if (iobs .gt. 0) then
           call sort(iobs,sobs(1:iobs))
           nobs = nint(rvalue*iobs)
           threshobs=sobs(nobs)/thresh_scale
        else
           threshobs=-9.999_jprb
           sumobs=0._jprb
        endif

      else

c       model
        if (maxval(pmod) .ge. 0.1_jprb) then
           threshmod=abs(thresh_scale)
        else
           threshmod=-9.999_jprb
           summod=0._jprb
        endif

c       observation
        if (maxval(pobs) .ge. 0.1_jprb) then
           threshobs=abs(thresh_scale)
        else
           threshobs=-9.999_jprb
           sumobs=0._jprb
        endif

      endif

C     calculation of the amount per gp within a chosen area (catchment)
      if (cmod .eq. 0 .or. cobs .eq. 0) then
         amp=-9.999_jprb
         if (cmod .eq. 0) then
            summod=-999._jprb
         endif
         if (cobs .eq. 0) then
            sumobs=-999._jprb
         endif
      else          
         model=summod/real(cmod)
         beob=sumobs/real(cobs)
         if (model .ne. 0._jprb .and. beob .ne. 0._jprb) then
            A=A+1
!!!   scaling
            amp=(model-beob)/(0.5_jprb*(model+beob))
         elseif (model .ne. 0._jprb .and. beob .eq. 0._jprb) then
            B=B+1
            amp=(model-beob)/(0.5_jprb*(model+beob))
         elseif (model .eq. 0._jprb .and. beob .ne. 0._jprb) then
            C=C+1
            amp=(model-beob)/(0.5_jprb*(model+beob))
         elseif (model .eq. 0._jprb .and. beob .eq. 0._jprb) then
            D=D+1
            amp=0._jprb
         endif
      endif
      
      return
      end

c     -------------------------------------------------------------------
      SUBROUTINE sort(n,arr)
c     -------------------------------------------------------------------
      use glkind, only: jpim,jprb
      implicit none

      INTEGER(KIND=jpim) n,M,NSTACK
      REAL(KIND=jprb)  arr(n)
      PARAMETER (M=7,NSTACK=50)
      INTEGER(KIND=jpim) i,ir,j,jstack,k,l,istack(NSTACK)
      REAL(KIND=jprb) a,temp

      jstack=0
      l=1
      ir=n
 1    if(ir-l.lt.M)then
         do  j=l+1,ir
           a=arr(j)
           do i=j-1,l,-1
              if(arr(i).le.a)goto 2
              arr(i+1)=arr(i)
           enddo
           i=l-1
 2         arr(i+1)=a
         enddo
         if(jstack .eq. 0)return
         ir=istack(jstack)
         l=istack(jstack-1)
         jstack=jstack-2
      else
         k=(l+ir)/2
         temp=arr(k)
         arr(k)=arr(l+1)
         arr(l+1)=temp
         if (arr(l).gt.arr(ir))then
            temp=arr(l)
            arr(l)=arr(ir)
            arr(ir)=temp
         endif
         if(arr(l+1).gt.arr(ir))then
            temp=arr(l+1)
            arr(l+1)=arr(ir)
            arr(ir)=temp
         endif
         if(arr(l).gt.arr(l+1))then
            temp=arr(l)
            arr(l)=arr(l+1)
            arr(l+1)=temp
         endif
         i=l+1
         j=ir
         a=arr(l+1)
 3       continue
         i=i+1
         if(arr(i).lt.a)goto 3
 4       continue
         j=j-1
         if(arr(j).gt.a)goto 4
         if(j.lt.i)goto 5
         temp=arr(i)
         arr(i)=arr(j)
         arr(j)=temp
         goto 3
 5       arr(l+1)=arr(j)
         arr(j)=a
         jstack=jstack+2
         if(jstack.gt.NSTACK) then
           write(*,*) 'NSTACK too small in sort'
           CALL abort
         endif
         if(ir-i+1.ge.j-l)then
            istack(jstack)=ir
            istack(jstack-1)=i
            ir=j-1
         else
            istack(jstack)=j-1
            istack(jstack-1)=l
            l=i
         endif
      endif
      goto 1
      
      END
