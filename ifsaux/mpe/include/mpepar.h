#include "mpif.h"
#ifdef MPIIOSIM

c  temporary until MPI2 is available while using simulator

      integer MPI_MODE_RDONLY,MPI_MODE_WRONLY
      integer MPI_MODE_CREATE 
      integer MPI_INFO_NULL
      parameter (MPI_MODE_RDONLY = 1)
      parameter (MPI_MODE_WRONLY = 2)
      parameter (MPI_MODE_CREATE = 0)
      parameter (MPI_INFO_NULL = -32766)

#endif

      integer jpe_byte
      integer jpe_integer,jpe_real
      integer jpe_double,jpe_logical, jpe_int4
      integer jpintbyt,jpreabyt,jpint4byt
      integer jpdoubyt,jplogbyt
      integer jpmsgblen,jpmsglen
      parameter(jpe_byte=0)
      parameter(jpe_integer=1,jpe_real=2)
      parameter(jpe_double =3,jpe_logical=4)
      parameter(jpe_int4 = 5)
#ifdef CRAY
#ifdef T3D
      parameter(jpint4byt=4,jpreabyt=8)
#else
      parameter(jpint4byt=8,jpreabyt=8)
#endif
      parameter(jpintbyt=8)
      parameter(jpdoubyt=16,jplogbyt=8)
#else /* typically workstations or other 32-bit machines */
      parameter(jpint4byt=4,jpreabyt=8)
      parameter(jpintbyt=4)
      parameter(jpdoubyt=16,jplogbyt=8)
#endif
#ifdef DEBUG
      parameter(jpmsgblen=1,jpmsglen=80)
#else
      parameter(jpmsgblen=1000,jpmsglen=80)
#endif
      integer mpe_sizeof(0:5)
      common /mpe_datasize/ mpe_sizeof
      integer mpe_numproc, mpe_me
      integer mpe_time_out(2)
      integer mpe_comm,mpe_numio,mpe_iop
      common /mpe_proc/ mpe_numproc, mpe_me, mpe_time_out,
     :                  mpe_comm, mpe_numio, mpe_iop
#ifdef T3D
      character*8 mpe_comm_group
      common /mpe_group/ mpe_comm_group
      integer PVM_DATA_MAX, PVM_MAX_PACK, PVM_DATA_BUFFERS
      common /mpe_maxdata/ PVM_DATA_MAX, PVM_MAX_PACK,
     $     PVM_DATA_BUFFERS
#endif

