      SUBROUTINE trace_obsmap
      USE yomobsmap
      USE yomvirt, only : vnproc, vnprocA, vnprocB
      USE yomparallel, only : myproc, nproc
      USE ecsort, only : keysort
      USE parconst, only : ten_thousand
      USE yomstdin, only : obsmap_read, obsmap_input, NULOUT
      USE yomkeys, only : jp_key_seqno, jp_key_dest_proc,
     &                    jp_key_ptr  , jp_key_len,
     &                    jp_key_obstype

      implicit none
      
      integer, parameter   :: ncols = 5
      integer rc, nobs, mkey(3), log_io, j
      integer ref_obstype, ref_codetype, itrace_obsmap

      integer, allocatable :: obs(:,:)

      log_io = 6
      call util_igetenv('TRACE_OBSMAP',0,itrace_obsmap)

      if (itrace_obsmap /= 1) then
         write(log_io,*)'TRACE_OBSMAP: No OBSMAP-tracing requested'
         return
      endif

      NULOUT = 0

      jp_key_seqno      = 1
      jp_key_ptr        = 2
      jp_key_len        = 3
      jp_key_dest_proc  = 4
      jp_key_obstype    = 5

      obsmap_read = .TRUE.
      obsmap_input = 'OBSMAP'

      vnproc = 1
      vnprocA = 1
      vnprocB = 1
      bypass_vproc_checking = .TRUE.

      myproc = 1
      nproc = 1

      CALL read_obsmap(log_io, rc)
      nobs = rc

      ALLOCATE(obs(ncols, nobs))

      obs(:,:) = 0
      CALL read_obsmap(log_io, rc, obs)

      mkey(1) = jp_key_obstype
      mkey(2) = jp_key_dest_proc
      mkey(3) = jp_key_seqno

      CALL keysort(rc, obs, nobs,
     $     multikey=mkey(1:3), transposed=.TRUE.)

      ref_obstype  = 0
      ref_codetype = 0

      write(log_io,'((6i12))') (j,obs(:,j),j=1,nobs)

      END SUBROUTINE trace_obsmap
