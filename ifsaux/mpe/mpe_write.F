      subroutine mpe_write(kfptr,kop,kbuf,klen,kreq,ktype,kerror)
c
c     Purpose.  open a file 
c     --------
c
c
c     Interface.
c     ----------
c        call mpe_write(...)
c
c        Explicit arguments :
c        --------------------
c
c        input arguments:
c        kfptr   - handle for file
c        kop     - requested operation 
c        kbuf    - buffer containing data to be written
c        klen    - length of buffer in words
c        ktype   - type of data
c        input/output arguements:
c        kreq    - request handle for non-blocking operations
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
c                   using MPI_FILE_IWRITE_SHARED and MPI_WAIT ( kop = 5 )
c     kop = 4    -  Non Blocking, collective, ordered, shared file pointer 
c                   using MPI_FILE_WRITE_ORDERED_BEGIN/END( kop = 6 )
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
      integer kfptr,kop,klen,kreq,ktype,kerror
      integer kbuf(*)
#include "mpepar.h"      
#include "yommpe.h"
      integer status(MPI_STATUS_SIZE)
      integer bytes
c
c     -----------------------------------------------------------------
c
c     1.    Preamble 
c           --------

      if(mpe_me.gt.mpe_numio) then
        kerror = -1
        return
      endif

      if(kop.GE.1.AND.kop.LE.4) then

        if(kop.NE.mpe_iop) then
           kerror = -1
           return
        endif

        bytes = klen * mpe_sizeof(ktype)

      endif
c     -----------------------------------------------------------------
c
c     2.    Check style and take appropriate action 
c           ---------------------------------------


      if(kop.eq.1) then

c blocking write, non collective, shared file pointer
        
         call MPI_FILE_WRITE_SHARED(kfptr,
     :                              kbuf,
     :                              bytes,
     :                              MPI_BYTE,
     :                              status,
     :                              kerror)

      elseif(kop.eq.2) then

c blocking write, collective, ordered with shared file pointer

         call MPI_FILE_WRITE_ORDERED(kfptr,
     :                               kbuf,
     :                               bytes,
     :                               MPI_BYTE,
     :                               status,
     :                               kerror)

      elseif(kop.eq.3) then

c non blocking write, non collective, shared file pointer

         call MPI_FILE_IWRITE_SHARED(kfptr,
     :                               kbuf,
     :                               bytes,
     :                               MPI_BYTE,
     :                               kreq,
     :                               kerror)

      elseif(kop.eq.4) then

c non blocking write, collective, ordered with shared file pointer

         call MPI_FILE_WRITE_ORDERED_BEGIN(kfptr,
     :                                     kbuf,
     :                                     bytes,
     :                                     MPI_BYTE,
     :                                     kerror)

      elseif(kop.eq.5) then

#ifdef MPIIOSIM
         call MPI_FILE_WAIT(kreq,
#else
         call MPI_WAIT(kreq,
#endif
     :                 status,
     :                 kerror )

      elseif(kop.eq.6) then

         call MPI_FILE_WRITE_ORDERED_END(kfptr,
     :                                   kbuf,
     :                                   status,
     :                                   kerror)

      else

         kerror =-1
         return

      endif

c
c     -----------------------------------------------------------------
      return
      end      
