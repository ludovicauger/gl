C     ###### spl f77
      subroutine splbfin(nd,xe,nsd,ai,id,idx,idx1)

      parameter (nsdmax=20)
      implicit real*8 (a-h,o-z)

      dimension xe(nd)
      dimension nsd(nd)
      dimension ai(nd,nd,nsdmax)

      idx1=0
      do 10 insd=1,nsd(id)-1        
         if(xe(id).le.ai(id,2,insd))then
            idx=insd
            insd1=insd+1
            if(xe(id).gt.ai(id,1,insd1))idx1=insd1
            return 
         endif
10    continue
      idx=nsd(id)

      return
      end
