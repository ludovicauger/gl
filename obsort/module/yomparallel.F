      MODULE yomparallel

      implicit none

c..   Belongs to OBSORT
c     (Sami Saarinen 22/9/1997)

      logical :: init_parproc = .FALSE.

      integer myproc
      integer myprocA
      integer myprocB
      integer nproc
      integer communicator
      integer COLLECT_NODE
      integer NPROCA
      integer NPROCB
      integer MAX_MSGLEN
      integer MAX_MSGLAG
      integer ntree

      logical lbarrier
      logical lmerge

      END MODULE yomparallel
