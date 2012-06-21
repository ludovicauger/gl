      subroutine mpe_open(kfptr,ktype,kname,kerror)
c
c     Purpose.  open a file 
c     --------
c
c
c     Interface.
c     ----------
c        call mpe_open(...)
c
c        Explicit arguments :
c        --------------------
c
c        input arguments:
c        ktype   - 1 = open for reading , 2 = writing
c        kname   - Name of the file
c        output arguments:
c        kfptr   - handle for file pointer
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
c    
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
      integer kfptr,ktype,kerror
      character*(*) kname
#include "mpepar.h"      
#include "yommpe.h"
      integer mode,info
      integer MPI_INFO_NULL
c
c     -----------------------------------------------------------------
c
c     1.    Preamble
c           --------
c
      if(mpe_me.gt.mpe_numio) then
        kerror = -1
        return
      endif

      if(ktype.eq.1) then
         mode = MPI_MODE_RDONLY
      elseif(ktype.eq.2) then
         mode = MPI_MODE_WRONLY + MPI_MODE_CREATE
      else
         kerror = -1
         return
      endif

      info = MPI_INFO_NULL
    
c     -----------------------------------------------------------------
c
c     2.    open the file
c           ----------------------

      call MPI_FILE_OPEN(mpe_comm,kname,mode,info,kfptr,kerror)
c
c
c     -----------------------------------------------------------------
      return
      end
