      function mpe_nproc()
C
C**** *mpe_nproc * - Return number of processes
C
C     Purpose.  Return number of processes
C     --------
C
C
C**   Interface.
C     ----------
C        nproc = mpe_nproc()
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
C        S.Saarinen   *ECMWF*
C
C     Modifications.
C     --------------
C        Original : 1995-05-18
C
C     -----------------------------------------------------------------
C
      implicit none
#include "mpepar.h"
      integer mpe_nproc, nproc
#ifdef PM5
      integer isize(3), ipos(3)
#endif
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
      LOOK_UP_POS_IN_TORUS(isize, ipos)
      nproc = isize(1) * isize(2) * isize(3)
#endif
#ifdef MPI
      nproc = mpe_numproc
#endif
      mpe_nproc = nproc
c
c     -----------------------------------------------------------------
c
      return
      end
