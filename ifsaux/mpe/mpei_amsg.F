      subroutine mpei_amsg(cdtrmsg)
c
c**** *mpei_amsg* - Add message to message buffer
C      
      implicit none
#include "mpepar.h"   
#include "yommpe.h"   
#include "yommped.h"  
      character*(jpmsglen-12) cdtrmsg
      integer itstamp
      integer iusrcl
c
c     -----------------------------------------------------------
c 
c*       1.   Add message to message buffer
c             -----------------------------
c
      nmsgpnt = nmsgpnt+1
c
c*       1.1   Write out if buffer full
      if(nmsgpnt.gt.jpmsgblen) then
         call mpei_wrmsg(.false.)
         nmsgpnt = 1
      endif
c
c*       1.2    Add message
      itstamp = iusrcl() - ninitim
      write(ctrmsg(nmsgpnt),'(i12,a)') itstamp, cdtrmsg
c
c     -----------------------------------------------------------
c 
      return
      end                      
