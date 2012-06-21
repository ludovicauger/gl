      subroutine mpei_wrmsg(ldclose)
c
c**** *mpei_wrmsg * - Write out mpe message buffer
c
c     Purpose.  Write out mpe message buffer  
c     --------
c
c
c**   Interface.
c     ----------
c        *call* *mpei_wrmsg*
c
c        Explicit arguments :
c        --------------------
c
c        input arguments:
c        ldclose - true if closing the file after writes
c
c        Implicit arguments :
c        --------------------
c
c     Method.
c     -------
c        see documentation
c
c     Externals.
c     ----------
c
c     Reference.
c     ----------
c        none yet
c
c     Author.
c     -------
c        M.Hamrud   *ECMWF*
c
c     Modifications.
c     --------------
c        Original : 1994-11-11
c        S.Saarinen 1995-05-18 ldclose argument was added
c
c     -----------------------------------------------------------------
c
      implicit none
#include "mpepar.h"   
#include "yommpe.h"
#include "yommped.h" 
      logical ldclose
      integer imaxm,j
c
c     -----------------------------------------------------------------
c
c
c*       1.   Write out message buffer.
c             -------------------------
c
      if (.not. ltracmsg) return

      imaxm = min(nmsgpnt,jpmsgblen)
      do 100 j=1,imaxm
         write(ntrunit,'(a)') ctrmsg(j)
 100  continue     
#ifdef DEBUG
#ifdef SGI
      call flush(ntrunit)
#endif      
#endif
      if (ldclose) then
         close(ntrunit)
         ltracmsg = .false.
      endif
c
c     -----------------------------------------------------------------
c
      return
      end      
             
         
      
