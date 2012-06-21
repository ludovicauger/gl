cdefine MULTICAST 1
#undef MULTICAST

#ifdef DOC
c
c--   MPI emulator library with PVM3
c     S. Saarinen        CSC      1994-Jul-1
c     Modified version for ECMWF  1995-May-17
c
c     -----------------------------------------------------------------
#endif
      subroutine MPI_BARRIER(comm, rc)
      implicit none
c     S. Saarinen        ECMWF    1995-Jul-14
      integer comm, rc
      integer bufid, dummy, i
      integer msgtag
      save msgtag
      data msgtag /-2/
#include "mpepar.h"
#include "fpvm3local.h"
#ifdef T3D
      call PVMFbarrier(mpe_comm_group,mpe_numproc,rc)
#else
      if (mpe_numproc <= 1) return
      msgtag = 1 000 000 000 + mod(msgtag + 2, 1000)
      if (mpe_me .eq. 1) then
#ifdef MULTICAST
c%%         call PVMFinitsend(PvmDataInPlace, bufid)
         call PVMFinitsend(PvmDataRaw, bufid)
         call PVMFpack(INTEGER4, dummy, 1, 1, rc)
         call PVMFmcast(mpe_numproc-1, pvm3_taskid(1), msgtag, rc)
#else
         call PVMFinitsend(PvmDataRaw, bufid)
         call PVMFpack(INTEGER4, dummy, 1, 1, rc)
         do i=1,mpe_numproc-1
            call PVMFsend(pvm3_taskid(i), msgtag, rc)
         enddo
#endif
         do i=1,mpe_numproc-1
            call PVMFrecv(-1, msgtag+1, rc)
            call PVMFunpack(INTEGER4, dummy, 1, 1, rc)
         enddo
      else
         call PVMFrecv(pvm3_taskid(0), msgtag, rc)
         call PVMFunpack(INTEGER4, dummy, 1, 1, rc)

c%%         call PVMFinitsend(PvmDataInPlace, bufid)
         call PVMFinitsend(PvmDataRaw, bufid)
         call PVMFpack(INTEGER4, dummy, 1, 1, rc)
         call PVMFsend(pvm3_taskid(0), msgtag+1, rc)
      endif
#endif

      end

      subroutine MPI_INIT(RETURN_CODE)
c--   Initialize MPI session
c     S. Saarinen        CSC      1994-Jul-1
      implicit none
#include "mpepar.h"
      integer RETURN_CODE

      MPI_SUCCESS = PvmOk
      MPI_PROC_NULL = -1995
      MPI_ANY_SOURCE = -1
      MPI_ANY_TAG = -1
      MPI_SOURCE = 1
      MPI_TAG = 2
      MPI_INTEGER = jpe_integer
      MPI_INTEGER4 = jpe_int4
      MPI_REAL = jpe_real
      MPI_DOUBLE_PRECISION = jpe_double
      MPI_LOGICAL = jpe_logical
      MPI_BYTE = jpe_byte
#ifdef T3D
      mpe_comm_group = 'PvmGroup'
      call PVMFgetopt(PvmDataMax,PVM_DATA_MAX)
      call PVMFgetopt(PvmMaxPack,PVM_MAX_PACK)
#endif

      call Create_Proc(RETURN_CODE)

#ifdef T3D
      call T3D_breakdown(0)
#endif

      call util_igetenv('MPE_TIMEOUT',-1,mpe_time_out(1))
      mpe_time_out(1) = max(-1,mpe_time_out(1))
      mpe_time_out(2) = 0
#ifdef DEBUG
      if (mpe_me .eq. 1 .and. mpe_time_out(1) .ge. 0) 
     $     write(0,*)'Timeout value for PVMFtrecv=',
     $     mpe_time_out(1),' seconds'
#endif

      end
c     -----------------------------------------------------------------
#ifdef T3D
      subroutine T3D_breakdown(option)
      implicit none
      integer option, value
      integer i, rc
      integer pvm_trace_var
      logical named
      character*80 filename
#define MISSING_FROM_FPVM3_H
#ifdef  MISSING_FROM_FPVM3_H
      integer PvmTotalPackLeft, PvmRetryCount
      parameter (PvmTotalPackLeft = 111)
      parameter (PvmRetryCount = 112)
#endif
#undef  MISSING_FROM_FPVM3_H
#include "mpepar.h"
      if (option .eq. 1) then
         call util_igetenv('PVM_TRACE',-1,pvm_trace_var)
         if (pvm_trace_var .gt. 0 .and. pvm_trace_var .le. 7) then
            inquire(unit=6,named=named,name=filename)
            if (named) then
               write(6,*)
     $              '==== Message statistics for PE#',mpe_me-1,
     $              ' (applic. proc#',mpe_me,') ===='
               close(6)
               call mpei_disptrace(filename)
            else
               write(0,*)
     $              '==== Message statistics for PE#',mpe_me-1,
     $              ' (applic. proc#',mpe_me,') ===='
               call PVMFdisptrace(rc)
            endif
         endif
      else
         if (mpe_me .eq. 1) then
            write(0,*)'----------------------------'
            call PVMFgetopt(PvmSMPool,value)
            write(0,*)'PvmSMPool=',value
            call PVMFgetopt(PvmDataMax,value)
            write(0,*)'PvmDataMax=',value
            call PVMFgetopt(PvmDataBuffers,value)
            write(0,*)'PvmDataBuffers=',value
            call PVMFgetopt(PvmMaxPack,value)
            write(0,*)'PvmMaxPack=',value
            call PVMFgetopt(PvmChecking,value)
            write(0,*)'PvmChecking=',value
            call PVMFgetopt(PvmRetryCount,value)
            write(0,*)'PvmRetryCount=',value
            write(0,*)'----------------------------'
         endif
      endif
      end
#endif /* T3D */
c     -----------------------------------------------------------------
      subroutine MPI_COMM_SIZE(comm, nproc_out, RETURN_CODE)
c--   Get number of processes involved in SPMD
c     S. Saarinen        CSC      1994-Jul-1
      implicit none
      integer comm, nproc_out, RETURN_CODE
#include "mpepar.h"
      nproc_out = mpe_numproc
      RETURN_CODE = MPI_SUCCESS
      end
c     -----------------------------------------------------------------
      subroutine MPI_COMM_RANK(comm, me_out, RETURN_CODE)
c--   Get my process's rank index [0..mpe_numproc-1]
c     S. Saarinen        CSC      1994-Jul-1
      implicit none
      integer comm, me_out, RETURN_CODE
#include "mpepar.h"
      me_out = mpe_me - 1
      RETURN_CODE = MPI_SUCCESS
      end
c     -----------------------------------------------------------------
      subroutine MPI_FINALIZE(RETURN_CODE)
c--   Finish MPI session, but do not exit the program
c     S. Saarinen        CSC      1994-Jul-1
      implicit none
      integer RETURN_CODE, rc
#include "mpepar.h"
      if (mpe_numproc .gt. 1) then
#ifdef T3D
         call T3D_breakdown(1)
c---         call PVMFlvgroup(mpe_comm_group, rc)
#endif
         call PVMFexit(RETURN_CODE)
      endif
      end
c     -----------------------------------------------------------------
      subroutine MPI_SEND(
     I     kbuf,
     I     kbytes, 
     I     datatype, destination, msgtag, comm,
     I     RETURN_CODE)
c--   Send
c     S. Saarinen        CSC      1994-Jul-1

      implicit none
#include "mpepar.h"
#include "fpvm3local.h"
      integer kbuf(*), kbytes
      integer datatype, destination, msgtag, comm
      integer RETURN_CODE
      integer bufid, rc
#ifdef T3D
c      integer maxlag, maxmsglen, maxbytes
c      parameter (maxlag = 20)
c      parameter (maxmsglen = 65536) ! In integer words
c      parameter (maxbytes = maxmsglen * jpintbyt)
c      integer buf(maxmsglen + 1, maxlag), currbuf, i
c      common /PvmSharedBuf/ buf
c      save currbuf
c      data currbuf/0/
#endif

#ifdef T3D
      if (kbytes .le. PVM_DATA_MAX) then
         call PVMFfastsend(pvm3_taskid(destination),
     $        msgtag, kbuf, kbytes, RETURN_CODE)
         bufid = 0
c      else if  (kbytes .le. maxbytes) then
c         currbuf = mod(currbuf, maxlag) + 1
c         do i=1,kbytes/jpintbyt
c            buf(i,currbuf) = kbuf(i)
c         enddo
c         call PVMFinitsend(PvmDataInPlace, bufid)
c         call PVMFpack(BYTE1, buf, kbytes, 1, rc)
c         call PVMFsend(pvm3_taskid(destination), msgtag, RETURN_CODE)
      else
         if (kbytes .gt. PVM_MAX_PACK) then
            write(0,*) 
     $           'MPI_send : Attempt to send() more bytes (',
     $           kbytes,') than the value of PVM_MAX_PACK (',
     $           PVM_MAX_PACK,')'
            call mpei_abort('MPI_send')
         endif
         call PVMFinitsend(PvmDataRaw, bufid) ! Buffer reuse problem
         call PVMFpack(BYTE1, kbuf, kbytes, 1, rc)
         call PVMFsend(pvm3_taskid(destination), msgtag, RETURN_CODE)
      endif
#else
c%%      call PVMFinitsend(PvmDataInPlace, bufid)  ! Should be safe now
      call PVMFinitsend(PvmDataRaw, bufid)  ! Should be safe now
      call PVMFpack(INTEGER4, mpe_me-1, 1, 1, rc) ! Sender's rank
      call PVMFpack(BYTE1, kbuf, kbytes, 1, rc)
      call PVMFsend(pvm3_taskid(destination), msgtag, RETURN_CODE)
#endif

c--      if (bufid .gt. 0) call PVMFfreebuf(bufid, rc)
      end
c     -----------------------------------------------------------------
      subroutine MPI_RECV(
     I     kbuf,
     I     kbytes, 
     I     datatype, source, msgtag, comm,
     I     RECV_STATUS,
     I     RETURN_CODE)
c--   Blocking receive
c     S. Saarinen        CSC      1994-Jul-1

      implicit none
#include "mpepar.h"
#include "fpvm3local.h"
      integer RECV_STATUS(MPI_STATUS_SIZE)
      integer kbuf(*), kbytes
      integer ibytes
      integer datatype, source, msgtag, comm
      integer rc, bufid
      integer actual_source, actual_msgtag
      integer pvmtid
      integer RETURN_CODE

      if (source .lt. 0) then
         actual_source = -1
      else
         actual_source = pvm3_taskid(source)
      endif

      if (msgtag .lt. 0) then
         actual_msgtag = -1
      else
         actual_msgtag =  msgtag
      endif

      call PVMFtrecv(actual_source, actual_msgtag, 
     $     mpe_time_out(1), mpe_time_out(2),
     $     bufid)

      if (bufid .le. 0) then
         if (bufid.eq.0) write(0,'(1x,a,g12.6,a)')
     $        'PVMFtrecv timed out after',
     $        mpe_time_out(1) + 0.000001D0 * mpe_time_out(2),
     $        ' secs'
         write(0,'(1x,a,z12,a,i12)')
     $        'PVMFtrecv: src=',actual_source,
     $        '; tag=',actual_msgtag
         call mpei_abort('MPI_recv')
      endif

      call PVMFbufinfo(bufid, 
     $     RECV_STATUS(3),          ! Total # of bytes received
     $     RECV_STATUS(MPI_TAG),    ! msgtag
     $     pvmtid,                  ! PVM-tid
     $     rc)

#ifdef T3D
      call PVMFgetpe(pvmtid, RECV_STATUS(MPI_SOURCE))
#else
      call PVMFunpack(INTEGER4, RECV_STATUS(MPI_SOURCE), 1, 1, rc)
      RECV_STATUS(3) = RECV_STATUS(3) - mpe_sizeof(jpe_integer)
#endif
c--      RECV_STATUS(4) = BYTE1
c--      ibytes = RECV_STATUS(3) / mpe_sizeof(datatype)  ! # of items
      ibytes = RECV_STATUS(3)

      if (ibytes .gt. kbytes) then
         write(0,*)
     $        'MPI_recv : Attempt to recv() more bytes '//
     $        ' than the available buffer space'
         write(0,*)'Attempted to recv = ',ibytes,' bytes'
         write(0,*)'Buffer space max. = ',kbytes,' bytes'
         write(0,'(1x,a,z12,a,i12)')
     $        'PVMFtrecv: src=',actual_source,
     $        '; tag=',actual_msgtag
         call mpei_abort('MPI_recv')
      endif

c--      write(0,*)'from, ibytes=',RECV_STATUS(MPI_SOURCE)+1,ibytes
      call PVMFunpack(BYTE1, kbuf, ibytes, 1, RETURN_CODE)

c--      if (bufid .gt. 0) call PVMFfreebuf(bufid, rc)
      end
c     -----------------------------------------------------------------
      subroutine MPI_get_count(RECV_STATUS,datatype,kbytes,RETURN_CODE)
      implicit none
c--   Get number of elements in a message (Here: # of bytes)
c     S. Saarinen        ECMWF      1996-April-22
#include "mpepar.h"
      integer RECV_STATUS(MPI_STATUS_SIZE)
      integer datatype,kbytes,RETURN_CODE
      kbytes = RECV_STATUS(3)
      RETURN_CODE = 0
      end
c     -----------------------------------------------------------------
      subroutine MPI_IPROBE(
     I     source, msgtag, comm,
     L     flag, 
     I     RECV_STATUS,
     I     RETURN_CODE)
c--   Non-blocking probe
c     S. Saarinen        ECMWF      1995-May-18

      implicit none
#include "mpepar.h"
#include "fpvm3local.h"
      integer source, msgtag, comm
      logical flag
      integer RECV_STATUS(MPI_STATUS_SIZE)
      integer RETURN_CODE, rc
      integer actual_source, actual_msgtag, bufid
      
      if (source .lt. 0) then
         actual_source = -1
      else
         actual_source = pvm3_taskid(source)
      endif

      if (msgtag .lt. 0) then
         actual_msgtag = -1
      else
         actual_msgtag = msgtag
      endif

      call PVMFprobe(actual_source, actual_msgtag, bufid)

      flag = bufid .gt. 0

#ifdef T3D
      if (bufid .gt. 0) call PVMFfreebuf(bufid, rc)
#endif

      RETURN_CODE = MPI_SUCCESS
      end
c     -----------------------------------------------------------------
      subroutine Create_Proc(kerror)
c--   Create PVM-processes
      implicit none
#include "mpepar.h"
#include "fpvm3local.h"
      integer kerror
      integer my_taskid, my_parent
      integer msgtag, rc, i, debugging
      integer nproc_spawned, iflags
      character*50 a_out
      character*2  debug_flag
      character*3  mcast
      integer catch_out
      integer route_direct
      integer iargc, multiproc, idebug
#ifdef T3D
      integer mpe_me_in_group, nproc_group
      logical die
c--F77-only      intrinsic my_pe
c--F77-only      integer my_pe
#endif
      
      CALL util_igetenv('MPE_MULTIPROC',1,multiproc)
#ifdef T3D
      call PVMFmytid(my_taskid)
      if (my_taskid .lt. 0) then
         call PVMFperror('PVMFmytid', rc)
         call mpei_abort(
     $        'Create_Proc: Unable to enroll into the PVM-system')
      endif

      call PVMFgetpe(my_taskid, mpe_me)
c--F77-only     mpe_me = my_pe()
      call PVMFjoingroup(mpe_comm_group, mpe_me_in_group)

#ifdef DEBUG
c      if (mpe_me_in_group .ne. mpe_me) 
c     $     write(0,*)'=== Warning: PE#',mpe_me,
c     $     ' differs from group-PE#',mpe_me_in_group
#endif
      
      call util_igetenv('MPP_NPES', -1, nproc_spawned)
c--F77-only      nproc_spawned = N$PES

c      if (nproc_spawned .lt. 1) then
c         call PVMFgsize(PvmAll, nproc_spawned) ! Always power of two
c      endif

      call PVMFbarrier(PvmAll,nproc_spawned,rc)
c      call PVMFbarrier(PvmAll,-1,rc)

      call PVMFgsize(mpe_comm_group, nproc_group)

      if (nproc_group .ne. nproc_spawned) then
         write(0,*)mpe_me,': # of procs spawned & '//
     $        'in group do not agree'
         write(0,*)mpe_me,': nproc_spawned/group=',
     $       nproc_spawned, nproc_group
         call mpei_abort('Create_Proc: nproc spawned/group')
      endif

      call util_igetenv('MPE_NPROC', nproc_spawned, mpe_numproc) ! C-routine

      if (mpe_numproc .gt. nproc_spawned) 
     $     mpe_numproc = nproc_spawned

      die =(mpe_me .ge. mpe_numproc) .or.
     $     (multiproc .eq. 0 .and. mpe_me .gt. 0) 

      call PVMFbarrier(PvmAll,nproc_spawned,rc)

      if (die) then
         call PVMFlvgroup(mpe_comm_group, rc)
         call PVMFbarrier(PvmAll,nproc_spawned,rc)
         call PVMFexit(rc)
         call exit(0)
      else
         call PVMFbarrier(PvmAll,nproc_spawned,rc)
      endif
#else /* not T3D */
      mpe_me = 0
      call util_igetenv('MPE_NPROC',1,mpe_numproc) ! C-routine
      if (mpe_numproc > pvm3_maxproc) then
         write(0,*)'Create_Proc: Too many procs : MPE_NPROC=',
     $        mpe_numproc
         write(0,*)'  Increase internal limit from pvm3_maxproc=',
     $        pvm3_maxproc
         call exit(1)
      endif
      if (mpe_numproc .eq. 1) goto 100 ! Only one proc
      if (multiproc .eq. 0) goto 100

      call PVMFmytid(my_taskid)
      if (my_taskid .lt. 0) then
         call PVMFperror('PVMFmytid', rc)
         call mpei_abort(
     $        'Create_Proc: Unable to enroll into the PVM-system')
      endif

      call PVMFparent(my_parent)

      if (my_parent .lt. 0) then

c--   Node#0 does this

         pvm3_taskid(0) = my_taskid

         call getarg(0,a_out)                ! F77-extension

         debugging = 0
         if (iargc() .gt. 0) then
            call getarg(1,debug_flag)
            if (debug_flag .eq. '-d') debugging = PvmTaskDebug
         endif
         if (debugging .eq. 0) then
            call util_igetenv('MPE_DEBUG',0,debugging)
            if (debugging .ne. 0) debugging = PvmTaskDebug
         endif

         call util_igetenv('MPE_CATCHOUT',0,catch_out)
         if (catch_out == 1) then
            write(0,*)
     $           'Create_Proc: Output from remote PEs will be caught'
            call PVMFcatchout(1, rc)
         endif

         iflags = PvmTaskDefault + debugging

         write(0,*)'Create_Proc: Spawning ',mpe_numproc-1,
     $        ' processes of executable "'//
     $        trim(adjustl(a_out))//'" with flags=',
     $        iflags

         call PVMFspawn(trim(adjustl(a_out)), iflags, '*',
     $                  mpe_numproc-1, pvm3_taskid(1),
     $                  nproc_spawned)

         if (nproc_spawned .ne. mpe_numproc-1) then
            write(0,*)'Create_Proc: Only ',nproc_spawned,' spawned'
            call PVMFperror('PVMFspawn', rc)
            call mpei_abort(
     $           'Create_Proc: Unable to spawn all the nodes')
         endif

         msgtag = 0
         call PVMFinitsend(PvmDataDefault, rc)
         call PVMFpack(INTEGER4, mpe_numproc, 1, 1, rc)
         call PVMFpack(INTEGER4, pvm3_taskid(0), mpe_numproc, 1, rc)
#ifdef MULTICAST
         call PVMFmcast(mpe_numproc-1, pvm3_taskid(1), msgtag, rc)
         mcast = 'ON '
#else
         do i=1,mpe_numproc-1
            call PVMFsend(pvm3_taskid(i), msgtag, rc)
         enddo
         mcast = 'OFF'
#endif

         write(0,*)
     $        '*** ECMWF/IFS proc-id# to PVM-taskid# mapping: '//
     $        ' with multicasting '//mcast
         do i=0,mpe_numproc-1
            write(0,'(1x,i5,'':'',i12,'' (dec) '',z12,'' (hex)'')')
     $           i+1, pvm3_taskid(i), pvm3_taskid(i)
         enddo
         write(0,*)'For "any_source = -1":'
         write(0,'(1x,i5,'':'',i12,'' (dec) '',z12,'' (hex)'')')
     $        -1, -1, -1

      else

c--   Node#'s > 0 do this

         msgtag = 0
         call PVMFrecv(my_parent, msgtag, rc)
         call PVMFunpack(INTEGER4, mpe_numproc, 1, 1, rc)
         call PVMFunpack(INTEGER4, pvm3_taskid(0), mpe_numproc, 1, rc)

         LOOP: do i=0,mpe_numproc-1
            if (my_taskid .eq. pvm3_taskid(i)) then
               mpe_me = i
               exit LOOP
            endif
         enddo LOOP

      endif

c--   Enable TCP/IP (and possibility of deadlocking ... :-) 
      call util_igetenv('PVM_ROUTE_DIRECT',0,route_direct)
      if (route_direct .gt. 0) then
         call PVMFsetopt(PvmRoute, PvmRouteDirect, rc)
         if (my_parent .lt. 0) then
            write(0,*)
     $           'PVM_ROUTE_DIRECT was set ==> '//
     $           'using direct TCP/IP-channels'
         endif
      endif
#endif

 100  continue
      mpe_me = mpe_me + 1
#ifdef T3D
c      if (mpe_numproc .gt. 1) then
c         call PVMFbarrier(mpe_comm_group,mpe_numproc,rc)
c         call PVMFsetopt(PvmFastBarr,1,rc)
c      endif
#endif

#ifdef SGI
      CALL MPE_sigset(0, mpe_me)
#endif

      kerror = MPI_SUCCESS
      end

