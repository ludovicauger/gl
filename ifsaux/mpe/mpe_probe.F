      subroutine mpe_probe(ksource,ktag,kcomm,ldwait,
     s ldflag,kerror)
c
c**** *mpe_probe * - probe for message
c
c     Purpose.  Check if message has arrived
c     --------
c
c
c**   Interface.
c     ----------
c        *call* *mpe_probe(...)*
c
c        Explicit arguments :
c        --------------------
c
c        Input arguments:
c        ksource - originator of message (negative if any source)
c        ktag    - message tag (negative if any tag)
c        kcomm   - communicator (mpi only)
c        ldwait  - .true. -> wait for message to arrive
c        Output arguments:
c        ldflag   - .true. -> message has arrived
C        kerror   - error status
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
c        S.Saarinen 1995-05-18 PM5 #ifdef
c                              MPI_iprobe() added
c
c     -----------------------------------------------------------------
c
      implicit none
      integer ksource,ktag,kcomm
      integer kerror
      logical ldwait,ldflag
#include "mpepar.h"
#include "yommpe.h"      
      integer iflag, itag
#ifdef MPI
      integer irecv_status(MPI_STATUS_SIZE)
      integer icomm
      integer isource
#endif
c
c     -----------------------------------------------------------------
c
#ifdef PM5
      ENVNODE
#endif
c      
c*       1.   Check if message is there.
c             --------------------------
c
#ifdef PM5
      if(ktag.ge.0.and.ksource.gt.0) then
         PROBE(iflag,MATCH_ID_AND_TYPE(ksource,ktag))
      elseif(ktag.ge.0) then
         PROBE(iflag,MATCH_TYPE(ktag))
      elseif(ksource.ge.0) then
         PROBE(iflag,MATCH_ID(ksource))
      else
         PROBE(iflag,MATCH_ANY)
      endif
      if(iflag.eq.0) then
        ldflag = .false.
      elseif(iflag.eq.1) then
        ldflag =.true.  
      endif  
#endif
#ifdef MPI
      if (ksource.ge.1) then
        isource = ksource-1
      else
        isource = MPI_ANY_SOURCE
      endif
      if (ktag.ge.0) then
         itag = ktag
      else
         itag = MPI_ANY_TAG
      endif
      if (kcomm.eq.0) then
         icomm = MPI_COMM_WORLD
      else
         icomm = kcomm
      endif
      if (ldwait) then
        call MPI_probe(
     $       isource, itag, icomm, 
     $       irecv_status,
     $       kerror)
      else
        call MPI_iprobe(
     $       isource, itag, icomm, 
     $       ldflag,
     $       irecv_status,
     $       kerror)
      endif
#endif
c      
c     -----------------------------------------------------------------
c
c*       2.   Return values
c             -------------
c         
#ifdef PM5
      kerror  = ERROR
#endif
c
c     -----------------------------------------------------------------
c
      return
      end      
