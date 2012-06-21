#if defined(INT_VERSION)
#define GENERIC_TYPE     INTEGER
#define GENERIC_DTYPE    1
#define GENERIC_SUBNAME  int_collect
#define GENERIC_SUBNAME2 int_collect2
#define GENERIC_SIZE     sizeof_int
#endif

#if defined(REAL_VERSION)
#define GENERIC_TYPE     REAL
#define GENERIC_DTYPE    2
#define GENERIC_SUBNAME  real_collect
#define GENERIC_SUBNAME2 real_collect2
#define GENERIC_SIZE     sizeof_real
#endif

#if defined(DP_VERSION)
#define GENERIC_TYPE    DOUBLE PRECISION
#define GENERIC_DTYPE   3
#define GENERIC_SUBNAME  dp_collect
#define GENERIC_SUBNAME2 dp_collect2
#define GENERIC_SIZE    sizeof_dp
#endif

      SUBROUTINE GENERIC_SUBNAME(log_io,
     $     v, dim1_v, len_v, 
     $     k_vstart, local_len_v,
     $     pseudo_root)

      implicit none
      integer, intent(in)    :: log_io, pseudo_root
      integer, intent(in)    :: dim1_v, len_v, k_vstart
      integer, intent(inout) :: local_len_v
      GENERIC_TYPE, intent(inout) :: v(dim1_v, len_v)
! === END OF INTERFACE BLOCK ===

      INTERFACE
         SUBROUTINE GENERIC_SUBNAME2(log_io,
     $        v, dim1_v, len_v, 
     $        k_vstart, local_len_v,
     $        pseudo_root)
         
         integer, intent(in)    :: log_io, pseudo_root
         integer, intent(in)    :: dim1_v, len_v, k_vstart
         integer, intent(inout) :: local_len_v
         GENERIC_TYPE, intent(inout) :: v(dim1_v, len_v)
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

      call GENERIC_SUBNAME2(log_io,
     $        v, dim1_v, len_v, 
     $        k_vstart, local_len_v,
     $        pseudo_root)

      END SUBROUTINE GENERIC_SUBNAME

c--   Worker routine

      SUBROUTINE GENERIC_SUBNAME2(log_io,
     $     v, dim1_v, len_v, 
     $     k_vstart, local_len_v,
     $     pseudo_root)

      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,MAX_MSGLEN
      USE yomsizeof, ONLY   : GENERIC_SIZE

      implicit none
      integer, intent(in)    :: log_io, pseudo_root
      integer, intent(in)    :: dim1_v, len_v, k_vstart
      integer, intent(inout) :: local_len_v
      GENERIC_TYPE, intent(inout) :: v(dim1_v, len_v)
! === END OF INTERFACE BLOCK ===

      INTERFACE
#include "optimal_msglen.h"
      END INTERFACE

      integer datatype
      parameter (datatype = GENERIC_DTYPE)

      integer nsend_blocks, nrecv_blocks
      integer nsend_len, nrecv_len
      integer recv_count, recv_from, recv_tag, error_code
      integer sb, rb, i, k
      integer rootproc
      integer, save :: msgtag = -2
      integer msglen, kmax_msglen
      logical LLdist
      integer proposed_len, old_len

c
c-----------------------------------------------------------------------
c23456789012345678901234567890123456789012345678901234567890123456789012
c        1         2         3         4         5         6         7
c-----------------------------------------------------------------------
c

      if (nproc <= 1) return

      LLdist = (pseudo_root == -1)

      msgtag = GENERIC_DTYPE * 1500 + mod(msgtag + 2,1000)

      if (LLdist) then
         rootproc = 1
      else
         rootproc = max(1,min(pseudo_root,nproc))
      endif

      proposed_len = size(v) * GENERIC_SIZE

      CALL optimal_msglen(log_io, 
     $     MAX_MSGLEN, proposed_len,
     $     old_len)

      write(log_io,*)'GLOBAL_COLLECT: MAX_MSGLEN=',
     $     MAX_MSGLEN,' bytes'

      kmax_msglen = MAX_MSGLEN/GENERIC_SIZE
      kmax_msglen = (kmax_msglen/dim1_v) * dim1_v

      if (kmax_msglen < dim1_v) then
         write(log_io,'(1x,a,i12,a)')
     $        '*** Error in GLOBAL_COLLECT: '//
     $        'Message buffer space too small (',
     $        kmax_msglen,' words )'
         write(log_io,*)'    Increase it to >= ',dim1_v,' words'
         call endrun
      endif

c-----------------------------------------------------------------------

      if (myproc == rootproc) then

         nrecv_len    = (len_v - local_len_v) * dim1_v
         write(log_io,*)'&&&    Receiving ',nrecv_len,' words'

         do while ( local_len_v < len_v )

            k = local_len_v + 1

            CALL mpe_recv(
     $           v(1,k), (len_v - local_len_v)*dim1_v,
     $           datatype,
     $           -1, msgtag,
     $           0, 0, 0,
     $           recv_count, recv_from, recv_tag,
     $           error_code)

            msglen = recv_count
            nrecv_len = nrecv_len - msglen
            local_len_v = local_len_v + msglen/dim1_v

         enddo

         if (local_len_v /= len_v) goto 9999

         if (.not. LLdist) goto 100

         nsend_len    = len_v * dim1_v
         nsend_blocks = (nsend_len + kmax_msglen - 1) / kmax_msglen

         write(log_io,*)'&&& Broadcasting ',nsend_len,' words in ',
     $        nsend_blocks,' blocks' 

         k = 1

         do sb=1,nsend_blocks
            msglen = min(kmax_msglen, nsend_len)

            CALL mpe_broadcast(
     $           v(1,k), msglen,
     $           datatype,
     $           rootproc, msgtag + sb,
     $           0, 0, 0,
     $           error_code)

            nsend_len = nsend_len - msglen
            k = k + msglen/dim1_v
         enddo

c-----------------------------------------------------------------------
      else                      ! Not the rootproc
c-----------------------------------------------------------------------
         
         nsend_len    =  local_len_v * dim1_v
         nsend_blocks = (nsend_len + kmax_msglen - 1) / kmax_msglen

         write(log_io,*)'&&&      Sending ',nsend_len,' words in ',
     $        nsend_blocks,' blocks' 

         k = k_vstart + 1
         do sb=1,nsend_blocks
            msglen = min(kmax_msglen, nsend_len)

            CALL mpe_send(
     $           v(1,k), msglen,
     $           datatype,
     $           rootproc, msgtag,
     $           0, 0, 0,
     $           error_code)

            nsend_len = nsend_len - msglen
            k = k + msglen/dim1_v
         enddo

         if (.not. LLdist) goto 100

         nrecv_len    = len_v * dim1_v
         nrecv_blocks = (nrecv_len + kmax_msglen - 1) / kmax_msglen

         write(log_io,*)'&&&    Receiving ',nrecv_len,' words in ',
     $        nrecv_blocks,' blocks' 

         local_len_v = 0
         do rb=1,nrecv_blocks

            k = local_len_v + 1

            CALL mpe_recv(
     $           v(1,k), (len_v - local_len_v)*dim1_v,
     $           datatype,
     $           rootproc, msgtag + rb,
     $           0, 0, 0,
     $           recv_count, recv_from, recv_tag,
     $           error_code)

            msglen = recv_count
            nrecv_len = nrecv_len - msglen
            local_len_v = local_len_v + msglen/dim1_v

         enddo

         if (local_len_v /= len_v) goto 9999

      endif

 100  continue

      MAX_MSGLEN = old_len

      return

 9999 continue
      
      write(log_io,*)'*** Error in GLOBAL_COLLECT: '//
     $     'Wrong length of vector 2nd dim.=',
     $     local_len_v,'; Expected=',
     $     len_v
      call endrun

      END SUBROUTINE GENERIC_SUBNAME2
