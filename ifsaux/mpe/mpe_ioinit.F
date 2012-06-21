      subroutine mpe_ioinit(kop,kstrout,kerror)
c
c     Purpose.  initialise parallel IO environment
c     --------
c
c
c     Interface.
c     ----------
c        call mpe_ioinit(...)
c
c        Explicit arguments :
c        --------------------
c
c        input arguments:
c        kop     -  Style of parallel IO
c        kstrout - Number of output processors
c        output arguments:
c        kerror  - error code
c
c        Implicit arguments :
c        --------------------
c
c     Method.
c     -------
c     MPE supports 4 styles of MPIIO
c
c     kop = 1    -  Blocking, non collective, shared file pointer
c                   using MPI_FILE_WRITE_SHARED
c     kop = 2    -  Blocking, collective, ordered, shared file pointer
c                   using MPI_FILE_WRITE_ORDERED
c     kop = 3    -  Non Blocking, non collective, shared file pointer
c                   using MPI_FILE_IWRITE_SHARED and MPI_WAIT
c     kop = 4    -  Non Blocking, collective, ordered, shared file pointer 
c                   using MPI_FILE_WRITE_ORDERED_BEGIN/END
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
      integer kop,kstrout,kerror
#include "mpepar.h"      
#include "yommpe.h"
      integer color,key
c
c     -----------------------------------------------------------------
c
c     1.    Preamble
c           --------
      if(kop.LT.1.OR.kop.GT.4) then

       kerror = -1
       return

      endif
c
c     -----------------------------------------------------------------
c
c     2. Check Style of Operation and take appropriate action
c     -------------------------------------------------------

      mpe_numio = kstrout

      mpe_iop = kop

      if(mpe_me.LE.kstrout) then
         
        color = 1

      else

       color = MPI_UNDEFINED

      endif

      key = 0

      call MPI_COMM_SPLIT(MPI_COMM_WORLD,color,key, mpe_comm, kerror)

c
c
c     -----------------------------------------------------------------
      return
      end      
