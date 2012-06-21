      subroutine mpe_send(kbuf,kcount,ktype,kdest,ktag,kcomm,
     s ksync,kblock,
     s kerror)
c
c**** *mpe_send * - Send message
c
c     Purpose.  Send message
c     --------
c
c
c**   Interface.
c     ----------
c        *call* *mpe_send(...)*
c
c        Explicit arguments :
c        --------------------
c
c        kbuf    - message buffer
c        input arguments:
c        kcount  - length of message buffer (in items)
c        ktype   - type of data
c        kdest   - process id of receiver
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
c        M.Hamrud   *ECMWF*
c
c     Modifications.
c     --------------
c        Original : 1994-11-11
c        S.Saarinen 1995-05-16 PM5 #ifdef
c        S.Saarinen 1995-05-17 MPI_send() added
c                                Async & sync sends treated same way
c                              Reference to mpei_chtyp removed
c        G.Mozdzynski 1997-10-21 change to using MPI_BSEND
c
c     -----------------------------------------------------------------
c
      implicit none
      integer kcount,ktype,ktag,kcomm,ksync,kblock,kdest
      integer kerror
      integer kbuf(kcount)
#include "mpepar.h"      
#include "yommpe.h"      
      integer ibytes,ilsend,imyrank
      integer mpe_myrank
      character*80 cltrmsg
#ifdef MPI
      integer icomm
#endif
c
c     -----------------------------------------------------------------
c
c      
c      
c*       1.   Preamble
c             --------
c
      ibytes = mpe_sizeof(ktype)
      ilsend = kcount*ibytes
#ifdef MPI
      if (kcomm .eq. 0) then
         icomm = MPI_COMM_WORLD
      else
         icomm=kcomm
      endif
#endif
c
c     -----------------------------------------------------------------
c
c*       2.   Send
c             ----
c
c*       2.1  Asynchronous
c
      if(ksync.eq.0) then
#ifdef MPI
         if(lbsend) then
           call MPI_bsend(kbuf, ilsend, MPI_BYTE, kdest-1, ktag,
     $                 icomm, kerror)
         else
           call MPI_send(kbuf, ilsend, MPI_BYTE, kdest-1, ktag,
     $                 icomm, kerror)
         endif
#endif
c
c*       2.2  Synchronous
c
      elseif(ksync.eq.1) then
#ifdef MPI
         if(lbsend) then
           call MPI_bsend(kbuf, ilsend, MPI_BYTE, kdest-1, ktag,
     $                 icomm, kerror)
         else
           call MPI_send(kbuf, ilsend, MPI_BYTE, kdest-1, ktag,
     $                 icomm, kerror)
         endif
#endif
c
c*       2.3  Error
c
      else
         write(*,'(a,i5)')' mpe_send:illegal ksync value=',ksync
         call mpei_abort('mpe_send')    
      endif   
c
c*       2.4  Tracing
c
      if(ltracmsg) then
         imyrank = mpe_myrank()
         write(cltrmsg,'(1x,a12,2(1x,i4),1x,i7,1x,i1,1x,i6)') 
     s        'mpe_send  : ',imyrank,kdest,kcount,ktype,ktag
         call mpei_amsg(cltrmsg)
      endif    
      
c
c     -----------------------------------------------------------------
c
c*       3.   Return values
c             -------------
c
c
c     -----------------------------------------------------------------
c
      return
      end      
