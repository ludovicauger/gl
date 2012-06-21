      subroutine mpe_barrier(kerror)
c
c**** *mpe_barrier * - Activate global software barrier
c
c     purpose. 
c     --------
c
c
c**   Interface.
c     ----------
c        *call* *mpe_barrier(...)*
c
c        Explicit arguments :
c        --------------------
c
c        input arguments:
c        output arguments:
c        kerror  - error code
c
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
c        L.Isaksen  *ECMWF*
c
c     Modifications.
c     --------------
c        Original : 1995-03-20
c                   1995-07-14 : MPI-version by Sami Saarinen
c
c     -----------------------------------------------------------------
c
      implicit none
#include "mpepar.h"
#include "yommpe.h"
#include "yommped.h"
      integer kerror, icomm
c
c     -----------------------------------------------------------------
c
#ifdef PM5
      ENVNODE
#endif
c
c*       1.   Activate barrier 
c             ----------------
#ifdef PM5
      BARRIER
#endif
#ifdef MPI
      icomm = MPI_COMM_WORLD
      call MPI_BARRIER(icomm, kerror)
#endif
c
c     -----------------------------------------------------------------
c
c*       3.   return values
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
             
         
      

