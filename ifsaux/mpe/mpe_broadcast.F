      subroutine mpe_broadcast(kbuf,kcount,ktype,kroot,ktag,kcomm,
     s ksync,kblock,
     s kerror)
c
c**** *mpe_broadcast * - Broadcast message
c
c     Purpose.  Broadcast message within group (communicator)
c     --------
c
c
c**   Interface.
c     ----------
c        *call* *mpe_broadcast(...)*
c
c        Explicit arguments :
c        --------------------
c
c        kbuf    - message buffer
c        input arguments:
c        kcount  - length of message buffer (in items)
c        ktype   - type of data
c        kroot   - process id of the broadcaster
c        ktag    - message tag 
c        kcomm   - communicator (mpi only)
c        ksync   - ksync=0->asynchronous,ksync=1->synchronous 
c        kblock  - kblock=0->blocking,kblock=1->non-blocking
c        output arguments:
c        kerror  - error code
c
c        Implicit arguments :
c        --------------------
c
c     Method.
c     -------
c        See documentation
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
c        S.Saarinen   *ECMWF*
c
c     Modifications.
c     --------------
c        Original : 1995-06-06
c
c     -----------------------------------------------------------------
c
      implicit none
      integer kcount,ktype,ktag,kcomm,ksync,kblock,kroot
      integer kerror
      integer kbuf(kcount)
#include "mpepar.h"      
#include "yommpe.h"      
      integer ibytes,ilsend,imyrank
      integer mpe_myrank, mpe_nproc
      character*80 cltrmsg
      integer iproc, nproc
      integer ircount,irfrom,irtag
      integer icomm
c
c     -----------------------------------------------------------------
c
#ifdef PM5
      ENVNODE
#endif
c      
c      
c*       1.   Preamble
c             --------
c
      ibytes = mpe_sizeof(ktype)
      ilsend = kcount*ibytes
c
c     -----------------------------------------------------------------
c
c*       2.   Broadcast
c             ---------
c
      imyrank = mpe_myrank()
      nproc = mpe_nproc()
      icomm = kcomm
#ifdef MPI
      if (icomm .eq. 0) then
         icomm = MPI_COMM_WORLD
      endif
#endif
      if (imyrank .eq. kroot) then
         do iproc = 1,nproc
            if (iproc .ne. imyrank) then
               call mpe_send(
     $              kbuf,kcount,
     $              ktype,iproc,ktag,
     $              icomm, ksync, kblock,
     $              kerror)
            endif
         enddo
      else
         call mpe_recv(
     $        kbuf,kcount,
     $        ktype,kroot,ktag,
     $        icomm, ksync, kblock,
     $        ircount,irfrom,irtag,
     $        kerror)
      endif
c
c*       2.4  Tracing
c
      if(ltracmsg) then
         imyrank = mpe_myrank()
         write(cltrmsg,'(1x,a12,2(1x,i4),1x,i7,1x,i1,1x,i6)') 
     s        'mpe_bcast : ',imyrank,-(nproc-1),kcount,ktype,ktag
         call mpei_amsg(cltrmsg)
      endif    
      
c
c     -----------------------------------------------------------------
c
c*       3.   Return values
c             -------------
c
#ifdef PM5
      kerror = ERROR
#endif
c
c     -----------------------------------------------------------------
c
      return
      end      
