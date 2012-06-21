      subroutine mpe_close(kfptr,kerror)
c
c     Purpose.  open a file 
c     --------
c
c
c     Interface.
c     ----------
c        call mpe_close(...)
c
c        Explicit arguments :
c        --------------------
c
c        input arguments:
c        kfptr   - handle for file pointer
c        output arguments:
c        kerror  - error code
c
c        Implicit arguments :
c        --------------------
c
c     Method.
c     -------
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
c
c     Modifications.
c     --------------
c        Original : 1997-10-16
c
c     -----------------------------------------------------------------
c
      implicit none
      integer kfptr,kerror
#include "mpepar.h"      
#include "yommpe.h"
c
c     -----------------------------------------------------------------
c
c     1.    Preamble
c           --------
      if(mpe_me.gt.mpe_numio) then
        kerror = -1
        return
      endif
c
c     -----------------------------------------------------------------
c
c     1.    Close the File
c           --------------
      call MPI_FILE_CLOSE(kfptr,kerror)
c
c     -----------------------------------------------------------------
c
      return
      end      
