#if defined(INT_VERSION)
#define GENERIC_TYPE     INTEGER
#define GENERIC_DTYPE    1
#define GENERIC_SUBNAME  int_global
#define GENERIC_SUBNAME2 int_global2
#endif

#if defined(REAL_VERSION)
#define GENERIC_TYPE     REAL
#define GENERIC_DTYPE    2
#define GENERIC_SUBNAME  real_global
#define GENERIC_SUBNAME2 real_global2
#endif

#if defined(DP_VERSION)
#define GENERIC_TYPE     DOUBLE PRECISION
#define GENERIC_DTYPE    3
#define GENERIC_SUBNAME  dp_global
#define GENERIC_SUBNAME2 dp_global2
#endif

      SUBROUTINE GENERIC_SUBNAME(
     $     operation, log_io, 
     $     v, len_v,
     $     pseudo_root)

      implicit none

      integer,       intent(in)     :: log_io, len_v
      character*(*), intent(in)     :: operation
      GENERIC_TYPE,  intent(inout)  :: v(len_v)
      integer,       intent(in)     :: pseudo_root

! === END OF INTERFACE BLOCK ===

      INTERFACE
         SUBROUTINE GENERIC_SUBNAME2(
     $        operation, log_io, 
     $        v, len_v,
     $        pseudo_root)
         integer,       intent(in)     :: log_io, len_v
         character*(*), intent(in)     :: operation
         GENERIC_TYPE,  intent(inout)  :: v(len_v)
         integer,       intent(in)     :: pseudo_root
         END SUBROUTINE GENERIC_SUBNAME2
#include "init_common.h"
      END INTERFACE

      integer error_code

c--   Initialize important parts of OBSORT's  "yomparallel"
c     if SETUP_OBSORT() haven't been (accidentally?) taken place
c     However, MPE_INIT() will not be repeated there!
      call INIT_COMMON(-1,'PARPROC')

c--   To get more accurate timings from the actual worker routine
c     call barrier first. 
c     It will eliminate all spin wait times that would otherwise
c     become part of the worker routine time.
      call MPE_BARRIER(error_code)

      call GENERIC_SUBNAME2(
     $     operation, log_io, 
     $     v, len_v,
     $     pseudo_root)

      END SUBROUTINE GENERIC_SUBNAME

c--   Worker routine

      SUBROUTINE GENERIC_SUBNAME2(
     $     operation, log_io, 
     $     v, len_v,
     $     pseudo_root)

      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,NTREE

      implicit none

      integer,       intent(in)     :: log_io, len_v
      character*(*), intent(in)     :: operation
      GENERIC_TYPE,  intent(inout)  :: v(len_v)
      integer,       intent(in)     :: pseudo_root

! === END OF INTERFACE BLOCK ===

      integer, parameter :: datatype = GENERIC_DTYPE
      GENERIC_TYPE tmp(len_v)
      integer ichild(ntree), nchilds, rootproc, parent_proc
      integer recv_count, recv_from, recv_tag, error_code
      integer i, to, from
      integer, save :: msgtag = -2
      logical oper_SUM, oper_MIN, oper_MAX
      logical LLdist

      if (nproc <= 1) return

      oper_SUM  = (operation == 'SUM'  .or. operation == 'sum')
      oper_MIN  = (operation == 'MIN'  .or. operation == 'min')
      oper_MAX  = (operation == 'MAX'  .or. operation == 'max')

      LLdist = (pseudo_root == -1)

      msgtag = GENERIC_DTYPE * 1000 + mod(msgtag + 2,1000)

      if (LLdist) then
         rootproc = 1
      else
         rootproc = max(1,min(pseudo_root,nproc))
      endif

c--   Currently works only for rootproc = 1

      if (rootproc /= 1) then
         write(log_io,*)
     $        'GLOBAL_OPER: Currently works only '//
     $        'for rootproc = -1 or 1'
         call endrun
      endif

      rootproc = 1

      parent_proc = (myproc + (ntree - 2))/ntree

      do i=1,ntree
         ichild(i) = myproc * ntree + (i+1-ntree)
      enddo
      nchilds = count(ichild(:) <= nproc)

#ifdef DEBUG
      write(log_io,'(1x,a,i3,a,i12,a,i8)') 
     $     'GLOBAL_OPER: "'//operation//'" for datatype#',
     $     datatype,', tag_start=',msgtag,
     $     ', length=',len_v
      write(log_io,'(1x,a,4i10)')
     $     'myproc, nproc, rootproc, parent_proc=',
     $      myproc, nproc, rootproc, parent_proc
      write(log_io,'(1x,a,(6i10))')
     $     'ntree, nchilds, ichild(1:nchilds)=',
     $     ntree, nchilds, ichild(1:nchilds)

      call flush(log_io)
#endif

      do i=1,nchilds
         from = -1
c--         from = ichild(i)
         call mpe_recv(tmp, len_v, datatype,
     $        from, msgtag, ! source=child#i, tag=msgtag            
     $        0, 0, 0,           ! comm, sync, block
     $        recv_count, recv_from, recv_tag,
     $        error_code) 

#ifdef DEBUG
         write(log_io,*) 'i, from, msgtag=',
     $                    i, from, msgtag
         write(log_io,*) 'recv_count, recv_from, recv_tag=',
     $                    recv_count, recv_from, recv_tag
         write(log_io,*) 'len_v, error_code=',
     $                    len_v, error_code
         call flush(log_io)
#endif
         if (recv_count /= len_v) goto 9999

         if (oper_SUM)  v = v + tmp
         if (oper_MIN)  v = min(v,tmp)
         if (oper_MAX)  v = max(v,tmp)
      enddo

      if (myproc /= rootproc) then
         call mpe_send(v, len_v, datatype,
     $        parent_proc, msgtag, ! source=child#i, tag=msgtag            
     $        0, 0, 0,             ! comm, sync, block
     $        error_code)

         if (LLdist) then
            call mpe_recv(v, len_v, datatype,
     $           parent_proc, msgtag+1, ! source=child#i, tag=msgtag+1
     $           0, 0, 0,               ! comm, sync, block
     $           recv_count, recv_from, recv_tag,
     $           error_code) 

            if (recv_count /= len_v) goto 9999
         endif
      endif

      if (LLdist) then
         do i=1,nchilds
            to = ichild(i)
            call mpe_send(v, len_v, datatype,
     $           to, msgtag+1,    ! source=child#i, tag=msgtag            
     $           0, 0, 0,         ! comm, sync, block
     $           error_code) 

         enddo
      endif

      return

 9999 continue
      write(log_io,*)'*** Error in GLOBAL_OPER '//operation//
     $     ' failed for datatype#',datatype
      call endrun

      END SUBROUTINE GENERIC_SUBNAME2
