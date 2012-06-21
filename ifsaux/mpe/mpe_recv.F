      subroutine mpe_recv(kbuf,kcount,ktype,ksource,ktag,kcomm,
     s ksync,kblock, 
     s krcount,krfrom,krtag,kerror)
c
c**** *mpe_recv * - receive message
c
c     Purpose.  receive message
c     --------
c
c
c**   Interface.
c     ----------
c        *call* *mpe_recv(...)*
c
c        Explicit arguments :
c        --------------------
c
c        kbuf    - message buffer
c        Input arguments:
c        kcount  - length of message buffer (in items)
c        ktype   - type of data
c        ksource - process id of sender (negative if any sender)
c        ktag    - message tag (negative if any tag)
c        kcomm   - communicator (mpi only)
c        ksync   - ksync=0->asynchronous,ksync=1->synchronous 
c        kblock  - kblock=0->blocking,kblock=1->non-blocking
c        Output arguments:
c        krcount - length of message recieved (in items)
c        krfrom  - process id of sender 
c        krtag   - message tag 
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
c        None yet
c
c     Author.
c     -------
c        M.Hamrud   *ECMWF*
c
c     Modifications.
c     --------------
c        Original : 1994-11-11
c        S.Saarinen 1995-05-16 PM5 #ifdef
c        S.Saarinen 1995-05-17 MPI_recv() added
c                              sizeof()-array for bytelen of items
c
c     -----------------------------------------------------------------
c
      implicit none
      integer kcount,ktype,ksource,ktag,kcomm
      integer krcount,krfrom,krtag,kerror,ksync,kblock
      integer kbuf(kcount)
#include "mpepar.h"      
#include "yommpe.h"      
      integer ibytes, iblen,ilen
      character cltrmsg*80
      integer mpe_myrank, imyrank
#ifdef MPI
      integer irecv_status(MPI_STATUS_SIZE)
      integer isource, itag, icomm
#endif
c
c     -----------------------------------------------------------------
c
#ifdef PM5
      ENVNODE
#endif
c      
c*       1.   Preamble
c             --------
c
      ibytes = mpe_sizeof(ktype)
      iblen  = kcount*ibytes
c
c     -----------------------------------------------------------------
c
c*       2.   Receive
c             -------
c
#ifdef PM5
      if(ktag.ge.0.and.ksource.ge.0) then
         RECV(kbuf,iblen,ilen,krfrom,krtag,MATCH_ID_AND_TYPE(ksource,ktag))
      elseif(ktag.ge.0) then
         RECV(kbuf,iblen,ilen,krfrom,krtag,MATCH_TYPE(ktag))
      elseif(ksource.ge.0) then
         RECV(kbuf,iblen,ilen,krfrom,krtag,MATCH_ID(ksource))
      else
         RECV(kbuf,iblen,ilen,krfrom,krtag,MATCH_ANY)
      endif
#endif
#ifdef MPI
      if (kcomm .eq. 0) then
         icomm = MPI_COMM_WORLD
      else
         icomm = kcomm
      endif

      if (ksource .gt. 0) then
         isource = ksource-1
      else
         isource = MPI_ANY_SOURCE
      endif

      if (ktag .ne. -1) then
         itag = ktag
      else
         itag = MPI_ANY_TAG
      endif

      call MPI_recv(kbuf, iblen, MPI_BYTE,
     $     isource, itag, icomm, 
     $     irecv_status,
     $     kerror)
#endif
c
c     -----------------------------------------------------------------
c
c*       3.   Return values
c             -------------
c         
#ifdef PM5
c--      krcount = ilen/jpreabyt   
      krcount = ilen/ibytes
      kerror=ERROR
#endif
#ifdef MPI
c      ilen = irecv_status(3)    ! the recv'd message size in bytes
      call MPI_get_count(irecv_status,MPI_BYTE,ilen,kerror)
      krcount = ilen/ibytes
      krfrom  = irecv_status(MPI_SOURCE) + 1 ! MPI_SOURCE = 1
      krtag   = irecv_status(MPI_TAG)        ! MPI_TAG    = 2
#endif      
c
c*       3.2  tracing
c
      if(ltracmsg) then
         imyrank = mpe_myrank()
         write(cltrmsg,'(1x,a12,2(1x,i4),1x,i7,1x,i1,1x,i6)') 
     s    'mpe_recv  : ',imyrank,krfrom,krcount,ktype,krtag
         call mpei_amsg(cltrmsg)
      endif    
c
c     -----------------------------------------------------------------
c
      return
      end      
