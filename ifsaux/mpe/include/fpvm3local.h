#ifdef T3D 
#define pvm3_taskid(x) x
#else
      integer pvm3_maxproc
      parameter (pvm3_maxproc = 1024)
      integer pvm3_taskid(0:pvm3_maxproc-1) ! Maps node# to pvm taskid#
      common /mpe_pvm3stuff/ pvm3_taskid
#endif
