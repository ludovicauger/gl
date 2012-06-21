      function mpe_myrank()
C
C**** *mpe_myrank * - Return rank of process
C
C     Purpose.  Return rank of procass
C     --------
C
C
C**   Interface.
C     ----------
C        irank = mpe_myrank()
C
C        Explicit arguments :
C        --------------------
C
C        Input arguments:
C        Output arguments:
C
C
C        Implicit arguments :
C        --------------------
C
C     Method.
C     -------
C        See documentation
C
C     Externals.
C     ----------
C
C     Reference.
C     ----------
C        None yet
C
C     Author.
C     -------
C        M.Hamrud   *ECMWF*
C
C     Modifications.
C     --------------
C        Original : 1994-11-11
c        S.Saarinen 1995-05-16 PM5 #ifdef
c        S.Saarinen 1995-05-17 MPI_comm_rank() added
C
C     -----------------------------------------------------------------
C
      implicit none
#include "mpepar.h"
      integer mpe_myrank,irank
c
c     -----------------------------------------------------------------
c
#ifdef PM5
      ENVNODE
#endif
c
c*       1.   Obtain rank of this process
C             ---------------------------      
#ifdef PM5
      irank      = MYPROC
#endif
#ifdef MPI
      irank = mpe_me
#endif
      mpe_myrank = irank
c
c     -----------------------------------------------------------------
c
      return
      end
