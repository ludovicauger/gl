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
c        ksource - originator of message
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
 100  continue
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
      if (ktag .eq. MPI_ANY_TAG .or. ktag .ge. 0) then
         itag = ktag
      else
         itag = -ktag
      endif
      if (kcomm .eq. 0) then
         icomm = MPI_COMM_WORLD
      else
         icomm=kcomm
      endif
      call MPI_iprobe(
     $     ksource-1, itag, icomm, 
     $     ldflag,
     $     irecv_status,
     $     kerror)
#endif
      if(.not.ldflag.and.ldwait) go to 100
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
