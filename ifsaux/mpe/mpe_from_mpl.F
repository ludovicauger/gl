      subroutine mpe_from_mpl(buffer,kbuflen,kmpl_rank,kmpl_numproc)

      real,target :: buffer(kbuflen)

#include "yommpe.h"
#include "mpepar.h"

c
c     -----------------------------------------------------------------
c      
      mpe_sizeof(jpe_byte)    = 1
      mpe_sizeof(jpe_integer) = jpintbyt
      mpe_sizeof(jpe_real)    = jpreabyt
      mpe_sizeof(jpe_double)  = jpdoubyt
      mpe_sizeof(jpe_logical) = jplogbyt
      mpe_sizeof(jpe_int4)    = jpint4byt
      mpe_me = kmpl_rank
      mpe_numproc=kmpl_numproc
c
      NBUFFMPI=kbuflen
      
      buffmpi => buffer

      return
      end
