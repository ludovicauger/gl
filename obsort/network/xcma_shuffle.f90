      SUBROUTINE xcma_shuffle(
     $        log_io,
     $        kmax_msglen,
     $        bufmax,
     $        obs_vcma, obs_cma, dim1_obs, max_number_of_obs,
     $        sendset, recvset,
     $        cmalength, cmanobs,
     $        CMA_INPUT_ARRAY,
     $        SEND_TRAFFIC, RECV_TRAFFIC,
     $        new_cmalength, new_cmanobs,
     $        CMA_OUTPUT_ARRAY)
      
c***  Date: 25/3/98

      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,MAX_MSGLAG,LBARRIER
      USE YOMSTDIN , ONLY : NULOUT
      USE YOMSIZEOF, ONLY : SIZEOF_REAL
      USE yomkeys, only : jp_key_ptr, jp_key_len, jp_key_proc

      implicit none

      integer, intent(in)  :: log_io
      integer, intent(in)  :: kmax_msglen, bufmax
      integer, intent(in)  :: dim1_obs, max_number_of_obs

      integer, intent(in)  :: obs_vcma(dim1_obs, max_number_of_obs)
      integer, intent(in)  :: obs_cma(dim1_obs, max_number_of_obs)
      integer, intent(in)  :: sendset(2,nproc), recvset(2,nproc)

      integer, intent(in)  :: cmalength, cmanobs
      real, intent(in)     :: CMA_INPUT_ARRAY(:)

      integer, intent(in)  :: SEND_TRAFFIC(2,nproc)
      integer, intent(in)  :: RECV_TRAFFIC(2,nproc)

      integer, intent(in)  :: new_cmalength, new_cmanobs
      real, intent(out)    :: CMA_OUTPUT_ARRAY(:)
! === END OF INTERFACE BLOCK ===

      INTERFACE
#include "setup_comm_data.h"
      END INTERFACE

      integer, parameter :: real_datatype = 2  ! REAL in the MPE-lib

      integer kmax_msglag
      integer msgtag, mypair, offset, sb, rb, klag, msglen
      integer total_to_send, total_to_recv
      integer nsend_len, nsend_nobs, nsend_blocks
      integer nrecv_len, nrecv_nobs, nrecv_blocks
      integer error_code, nproc_even
      integer recv_count, recv_from, recv_tag
      integer j, k, i_ptrcma, number_of_obs
      integer is, ir, icnt, replen, tmpsend
      logical LL_break
      double precision grand_total

c-----------------------------------------------------------------------
c**   Automatic arrays
      integer opponent(nproc+1)
      real buf(bufmax)
      
#include "timerdefs.h"

      t1 = iusrcl()
      grand_total = 0

      if (myproc == 1) write(NULOUT,*)'=== XCMA_SHUFFLE ==='

!      CMA_OUTPUT_ARRAY(:) = huge(grand_total)

c-----------------------------------------------------------------------
c**   Setup tournament table

      nproc_even  = ((nproc+1)/2) * 2
      CALL setup_comm_data(log_io, myproc, nproc, opponent)

c-----------------------------------------------------------------------
c**   Set maximum message size (in real words) and lag
      
      kmax_msglag = MAX_MSGLAG

      write(log_io,*)'XCMA_SHUFFLE: kmax_msglen = ',kmax_msglen,
     $     ' real words'
      write(log_io,*)'                   bufmax = ',bufmax
      write(log_io,*)'                   msglag = ',kmax_msglag

c-----------------------------------------------------------------------
c**   Loop over OBS-tables
c     Tables are assumed to be sorted in (owner/dest_proc,ptr) order.
c     Therefore we can use send/recvsets to limit our effective
c     access range into the OBS-tables


      tmpsend = sum(SEND_TRAFFIC(1,:))
      total_to_send = sum(SEND_TRAFFIC(1,:))
      total_to_recv = sum(RECV_TRAFFIC(1,:))
      grand_total = grand_total + total_to_send + total_to_recv

      number_of_obs = max_number_of_obs

      write(log_io,'(/,1x,a,/,10x,a,i10,a,2i12)')
     $     'XCMA_SHUFFLE: BEGIN eXact CMA-shuffle',
     $     '# of obs. =',number_of_obs,
     $     ', total CMA-words to send/recv =',
     $     total_to_send, total_to_recv

c-----------------------------------------------------------------------
c***  Send/recv the CMA-messages
c     Use the tournament table approach to select the opponent-pairs

      do k=1,nproc_even
#ifdef DEBUG
         write(log_io,'(1x,a,i5)') '--> Next k=',k
         call flush(log_io)
#endif
         if (LBARRIER) call MPE_BARRIER(error_code)

         mypair = opponent(k)

#if !defined(FUJITSU) || defined(DEBUG)
         write(log_io,'(i5,a,i4)')
     $        k,': Talking to PE#',mypair
#endif

#ifdef DEBUG
         call flush(log_io)
#endif

         if (mypair > nproc) cycle ! do k=1,nproc_even

c--   Copy outgoing data 
         
         nsend_len    = SEND_TRAFFIC(1,mypair)
         nsend_nobs   = SEND_TRAFFIC(2,mypair)

         is = 0
         icnt = 0
         LL_break = .FALSE.

         LOOP_SENDSET: do j=sendset(1,mypair),sendset(2,mypair)
            if (obs_vcma(jp_key_proc,j) == mypair) then
               i_ptrcma = obs_vcma(jp_key_ptr,j)
               replen = obs_vcma(jp_key_len,j)
               buf(is+1:is+replen) =
     $         CMA_INPUT_ARRAY(i_ptrcma+1:i_ptrcma+replen)
               is = is + replen
               icnt = icnt + 1
               LL_break = .TRUE.
            else if (LL_break) then
               exit LOOP_SENDSET
            endif
         enddo LOOP_SENDSET

         if (is /= nsend_len .or. icnt /= nsend_nobs) then
            write(log_io,*)'*** Error in XCMA_SHUFFLE:'
            write(log_io,*)
     $           '  is /= nsend_len .or. icnt /= nsend_nobs'
            write(log_io,*)
     $           '  is=',is,', nsend_len=',nsend_len
            write(log_io,*)
     $           '  icnt=',icnt,', nsend_nobs=',nsend_nobs
            call endrun
         endif

         if (mypair == myproc) then
            nsend_blocks = 1
         else
            nsend_blocks = 
     $           (nsend_len + kmax_msglen - 1)/kmax_msglen
         endif

         nrecv_len    = RECV_TRAFFIC(1,mypair)
         nrecv_nobs   = RECV_TRAFFIC(2,mypair)

         if (mypair == myproc) then
            nrecv_blocks = 1
         else
            nrecv_blocks = 
     $           (nrecv_len + kmax_msglen - 1)/kmax_msglen
         endif

#if !defined(FUJITSU) || defined(DEBUG)
         if (mypair == myproc) then
            write(log_io,
     $           '(i5,a,i4,:,/,(7x,a,3i9))')
     $           k,': Target PE#',mypair,
     $           'copy(len,nobs,blocks)=',
     $           nsend_len, nsend_nobs, nsend_blocks,
     $           '                      ',
     $           nrecv_len, nrecv_nobs, nrecv_blocks
         else
            write(log_io,
     $           '(i5,a,i4,:,/,(7x,a,3i9))')
     $           k,': Target PE#',mypair,
     $           'send(len,nobs,blocks)=',
     $           nsend_len, nsend_nobs, nsend_blocks,
     $           'recv(len,nobs,blocks)=',
     $           nrecv_len, nrecv_nobs, nrecv_blocks
         endif
         call flush(log_io)
#endif

         if (mypair == myproc) then
c
c**   The local contribution :
c     buf contains the send & the recv buffers at the same time
c     ==> do nothing
c
            total_to_send = total_to_send - nsend_len
            nsend_len = 0
            nrecv_len = 0
         else
c
c**   Remote sends and/or recv's
c
            offset = 0
            sb = 0
            rb = 0
            kmax_msglag = MAX_MSGLAG

            is = 0
            ir = 0

            do while (sb < nsend_blocks .or. rb < nrecv_blocks)
c
c**   While there's anything to send or receive, stay in this loop
c

c
c**   Send at maximum "kmax_msglag + 1" blocks to "mypair"
c     before receiving anything
c
               do klag=0,kmax_msglag
                  if (sb < nsend_blocks) then
                     sb = sb + 1
                     msglen = min(kmax_msglen, nsend_len)
                     
                     nsend_len = nsend_len - msglen
                     total_to_send = total_to_send - msglen

                     CALL mpe_send(buf(is+1), msglen,
     $                    real_datatype,
     $                    mypair, msgtag + sb,
     $                    0, 0, 0,
     $                    error_code)
                     
                     is = is + msglen
                  else
                     kmax_msglag = -1
                     exit       ! do klag=0,kmax_msglag
                  endif         ! if (sb < nsend_blocks) 
               enddo            ! do klag=0,kmax_msglag
 
c
c**   Recv one (if any) block from "mypair"
c
              
               if (rb < nrecv_blocks) then
                  rb = rb + 1
                  msglen = min(kmax_msglen,nrecv_len)

                  CALL mpe_recv(
     $                 buf(ir+1), msglen,
     $                 real_datatype,
     $                 mypair, msgtag + rb,
     $                 0, 0, 0,
     $                 recv_count, recv_from, recv_tag,
     $                 error_code)

                  ir = ir + recv_count
                  nrecv_len = nrecv_len - recv_count
               endif            ! if (rb < nrecv_blocks)

            enddo               ! do while (sb < nsend_blocks .or. rb < nrecv_blocks)
         endif                  ! if (mypair == myproc) then

         if (nsend_len /= 0 .or. nrecv_len /= 0) then
            write(log_io,*)'*** Error in XCMA_SHUFFLE: '//
     $           'Unable to send/receive all data to/from PE#',mypair
            write(log_io,*)'Remaining: nsend_len, nrecv_len=',
     $              nsend_len, nrecv_len
            CALL endrun
         endif

c
c**   Unpack receive buffer to the CMA_OUTPUT_ARRAY
c         

         nrecv_len    = RECV_TRAFFIC(1,mypair)
         nrecv_nobs   = RECV_TRAFFIC(2,mypair)

         ir = 0
         icnt = 0
         LL_break = .FALSE.
         LOOP_RECVSET: do j=recvset(1,mypair),recvset(2,mypair)
            if (obs_cma(jp_key_proc,j) == mypair) then
               i_ptrcma = obs_cma(jp_key_ptr,j)
               replen = obs_cma(jp_key_len,j)
               CMA_OUTPUT_ARRAY(i_ptrcma+1:i_ptrcma+replen) =
     $         buf(ir+1:ir+replen)
               ir = ir + replen
               icnt = icnt + 1
               LL_break = .TRUE.
            else if (LL_break) then
               exit LOOP_RECVSET
            endif
         enddo LOOP_RECVSET

         if (ir /= nrecv_len .or. icnt /= nrecv_nobs) then
            write(log_io,*)'*** Error in XCMA_SHUFFLE:'
            write(log_io,*)
     $           '  ir /= nrecv_len .or. icnt /= nrecv_nobs'
            write(log_io,*)
     $           '  ir=',ir,', nrecv_len=',nrecv_len
            write(log_io,*)
     $           '  icnt=',icnt,', nrecv_nobs=',nrecv_nobs
            call endrun
         endif

      enddo                     ! do k=1,nproc_even

c
c**   End of loop
c

      write(log_io,'(1x,a,i4,/)')
     $     'XCMA_SHUFFLE: END eXact CMA-shuffle'

!      if (any(CMA_OUTPUT_ARRAY(:)==huge(grand_total))) then
!         write(log_io,*)'*** Error in XCMA_SHUFFLE: '//
!     $   'Possibly some untouched elements in CMA_OUTPUT_ARRAY'
!         write(log_io,*)'  Count of such elements = ',
!     $        count(CMA_OUTPUT_ARRAY(:)==huge(grand_total)),
!     $        ' out of ',size(CMA_OUTPUT_ARRAY)
!         call endrun
!      endif

      if (total_to_send /= 0) then
         write(log_io,*)'*** Error in XCMA_SHUFFLE: '//
     $        'Incorrect number of CMA-words sent'
         write(log_io,*)'Supposed to be sent=',tmpsend,
     $        ', but actually sent=',tmpsend-total_to_send
         call endrun
      endif

      t2 = iusrcl()
      write(log_io,9100) 'XCMA_SHUFFLE'    , timediff(t1,t2),
     $     MBsecs(grand_total * sizeof_real, t1, t2)

      if (myproc == 1) 
     $write(NULOUT,9100) '=== XCMA_SHUFFLE', timediff(t1,t2),
     $     MBsecs(grand_total * sizeof_real, t1, t2)

      END SUBROUTINE xcma_shuffle


