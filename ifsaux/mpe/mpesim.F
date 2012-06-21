#ifdef DUMMY
c
c--   Dummy MPE-lib to resolve unsatisfied externals in 1-proc simulations
c

      subroutine mpe_init(ltrace, rc)
      implicit none
      logical ltrace
      integer rc
      rc = 0
      end subroutine mpe_init

      subroutine mpe_send(v, len_v, datatype,
     $           to, msgtag,
     $           comm, sync, block,
     $           rc)
      implicit none
      integer len_v, v(len_v), datatype, to, msgtag
      integer comm, sync, block
      integer rc
      rc = 0
      end subroutine mpe_send

      subroutine mpe_broadcast(v, len_v, datatype,
     $           root, msgtag,
     $           comm, sync, block,
     $           rc)
      implicit none
      integer len_v, v(len_v), datatype, root, msgtag
      integer comm, sync, block
      integer rc
      rc = 0
      end subroutine mpe_broadcast

      subroutine mpe_recv(v, len_v, datatype,
     $           from, msgtag,
     $           comm, sync, block,
     $           recv_count, recv_from, recv_tag,
     $           rc)
      implicit none
      integer len_v, v(len_v), datatype, from, msgtag
      integer comm, sync, block
      integer recv_count, recv_from, recv_tag
      integer rc
      recv_count = len_v
      recv_from = from
      recv_tag = msgtag
      rc = 0
      end subroutine mpe_recv

      function mpe_nproc()
      implicit none
      integer mpe_nproc
      mpe_nproc = 1
      end function mpe_nproc

      function mpe_myrank()
      implicit none
      integer mpe_myrank
      mpe_myrank = 1
      end function mpe_myrank

      subroutine mpe_barrier(rc)
      implicit none
      integer rc
      rc = 0
      end subroutine mpe_barrier

      subroutine mpe_end(rc)
      implicit none
      integer rc
      rc = 0
      end subroutine mpe_end

      subroutine mpei_abort(str)
      implicit none
      character(len=*) str
      write(0,*) 'Simulated MPEI_ABORT called'
      call exit(1)
      end subroutine mpei_abort

      subroutine mpe_lock(id,rc)
      implicit none
      integer id, rc
      rc = 0
      end subroutine mpe_lock

      subroutine mpe_unlock(id,rc)
      implicit none
      integer id, rc
      rc = 0
      end subroutine mpe_unlock
      subroutine mpe_probe(ksource,ktag,kcomm,ldwait,
     s ldflag,kerror)
      implicit none
      integer ksource,ktag,kcomm
      integer kerror
      logical ldwait,ldflag
      kerror=0
      ldflag=.false.
      end subroutine mpe_probe
      subroutine mpe_write(kfptr,kop,kbuf,klen,kreq,ktype,kerror)
      implicit none
      integer kfptr,kop,klen,kreq,ktype,kerror
      integer kbuf(*)
      kerror=0
      end subroutine mpe_write
      subroutine mpe_close(kfptr,kerror)
      implicit none
      integer kfptr,kerror
      kerror=0
      end subroutine mpe_close
      subroutine mpe_open(kfptr,ktype,kname,kerror)
      implicit none
      integer kfptr,ktype,kerror
      character*(*) kname
      kfptr=-99999
      kerror=0
      end subroutine mpe_open
      subroutine mpe_ioinit(kop,kstrout,kerror)
      implicit none
      integer kop,kstrout,kerror
      kerror=0
      end subroutine mpe_ioinit
#endif
