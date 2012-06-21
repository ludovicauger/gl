      SUBROUTINE bufr_shuffle(
     $     log_io,
     $     kmax_msglen, 
     $     tslot1, tslot2,
     $     obs, dim1_obs, max_number_of_obs,
     $     bufrlength, bufrnobs,
     $     BUFR_INPUT_ARRAY, BUFR_INPUT_LEN,
     $     SEND_TRAFFIC, RECV_TRAFFIC,
     $     new_bufrlength, new_bufrnobs,
     $     BUFR_OUTPUT_ARRAY, BUFR_OUTPUT_LEN,
     $     num_items)
      
c***  Date: 10/7/95; Rewritten 23/10/95


      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,MAX_MSGLAG,LBARRIER
      USE YOMSTDIN , ONLY : NULOUT   ,NUM_TIME_SLOTS
      USE YOMSIZEOF, ONLY : SIZEOF_INT
      USE YOMPER   , ONLY : PER_TSLOT

      implicit none
      

      integer, intent(in)  :: log_io
      integer, intent(in)  :: kmax_msglen
      integer, intent(in)  :: tslot1, tslot2
      integer, intent(in)  :: dim1_obs, max_number_of_obs
      integer, intent(in)  :: obs(dim1_obs, max_number_of_obs)

      integer, intent(in)  :: num_items
      integer, intent(in)  :: bufrlength, bufrnobs
      integer, intent(in), TARGET  :: BUFR_INPUT_ARRAY(:)
      integer, intent(in), TARGET  :: 
     $     BUFR_INPUT_LEN(num_items * bufrnobs) 

      integer, intent(in)  :: SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
      integer, intent(in)  :: RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)

      integer, intent(in)  :: new_bufrlength, new_bufrnobs
      integer, intent(out), TARGET :: BUFR_OUTPUT_ARRAY(:)
      integer, intent(out), TARGET :: 
     $     BUFR_OUTPUT_LEN(num_items * new_bufrnobs)
! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "setup_comm_data.h"
#include "bufr_copy_buffer.h"
#include "endrun.h"
      END INTERFACE

      integer, parameter :: int_datatype = 1 ! INTEGER in the MPE-lib

      integer nproc_even
      integer kmax_msglag
      integer msgtag, mypair, offset, sb, rb, klag, msglen
      integer actual_len, total_to_send, total_to_recv
      integer nsend_len, nsend_nobs, nsend_blocks
      integer nrecv_len, nrecv_nobs, nrecv_blocks
      integer error_code
      integer recv_count, recv_from, recv_tag
      integer k, i_ptrbufr, t, k_obs, k_obsptr, number_of_obs
      integer stage, length, new_length
      integer j, k_items
      double precision grand_total

      integer, POINTER :: BUFR_IN(:)
      integer, POINTER :: BUFR_OUT(:)

c-----------------------------------------------------------------------
c**   Automatic arrays
      integer opponent(nproc)
      integer send_buffer(kmax_msglen)
      
#include "timerdefs.h"

      t1 = iusrcl()
      grand_total = 0

      if (myproc == 1) write(NULOUT,*)'=== BUFR_SHUFFLE ==='

c-----------------------------------------------------------------------
c**   Setup tournament table

      nproc_even = ((nproc+1)/2) * 2
      CALL setup_comm_data(log_io, nproc_even, myproc, nproc, opponent)

c-----------------------------------------------------------------------
c**   Set maximum message size (in integer words) and lag
      
c--      kmax_msglen = size(send_buffer)
      kmax_msglag = MAX_MSGLAG

      write(log_io,*)'BUFR_SHUFFLE: kmax_msglen = ',kmax_msglen,
     $     ' integer words'
      write(log_io,*)'                   msglag = ',kmax_msglag

      BUFR_OUTPUT_LEN(:) = 0

c-----------------------------------------------------------------------
c**   Two stage shuffle to keep the code simpler
c
c     1st stage: BUFR-data is re-shuffled
c     2nd stage: BUFR-length is re-shuffled
c
c-----------------------------------------------------------------------

c--      write(log_io,*)'BUFR_INPUT_LEN(1:9)=',BUFR_INPUT_LEN(1:9)

      do stage=1,2

      if (stage == 1) then   
         write(log_io,*)'BUFR_SHUFFLE: >>> Stage#1 <<< : BUFR-data'
         BUFR_IN  => BUFR_INPUT_ARRAY
         BUFR_OUT => BUFR_OUTPUT_ARRAY
         length     = bufrlength
         new_length = new_bufrlength
         k_items    = 1
      else
         write(log_io,*)'BUFR_SHUFFLE: >>> Stage#2 <<< : BUFR-lengths'
         BUFR_IN  => BUFR_INPUT_LEN
         BUFR_OUT => BUFR_OUTPUT_LEN
         length     = bufrnobs * num_items
         new_length = new_bufrnobs * num_items
         k_items    = num_items
      endif

c--      call flush(log_io)

c-----------------------------------------------------------------------
c**   Loop over all time slots
c     Note BTW that the OBS-table was left in TIME-order
c     This means we don't have to scan it everytime thoroughly 
c     to get all data pointers for particular time slot.
c     Instead we can work within OBS-table subset found between k-index
c     k_obs + 1 ... k_obs + PER_TSLOT(2,t), where
c     k_obs is effectively sum(PER_TSLOT(2,1:t-1))
c

      i_ptrbufr = 0
     
      do t=max(1,tslot1),min(NUM_TIME_SLOTS,tslot2)

         if (myproc == 1) 
     $        write(NULOUT,*)'  Timeslot#',t,', Stage#',stage

c--         total_to_send = PER_TSLOT(stage,t)
         total_to_send = sum(SEND_TRAFFIC(stage,:,t)) * k_items
         total_to_recv = sum(RECV_TRAFFIC(stage,:,t)) * k_items
         grand_total = grand_total + total_to_send + total_to_recv
         number_of_obs = PER_TSLOT(2,t)
         k_obsptr = sum(PER_TSLOT(2,1:t)) - number_of_obs

         write(log_io,'(/,1x,a,i4,/,10x,a,i10,a,2i12)')
     $        'BUFR_SHUFFLE: BEGIN timeslot#',t,
     $        '# of obs. =',number_of_obs,
     $        ', total BUFR-words to send/recv =',
     $        total_to_send, total_to_recv

c-----------------------------------------------------------------------
c***  Send/recv the BUFR-messages
c     Use the tournament table approach to select the opponent-pairs

         do k=1,nproc_even-1

            if (LBARRIER) call MPE_BARRIER(error_code)

            k_obs  = k_obsptr
            mypair = opponent(k)

            if (mypair > nproc) cycle ! do k=1,nproc_even-1
            msgtag = t*100000*stage

            nsend_len    = SEND_TRAFFIC(stage,mypair,t) * k_items
            nsend_nobs   = SEND_TRAFFIC(2,mypair,t)
            nsend_blocks = (nsend_len + kmax_msglen - 1)/kmax_msglen

            nrecv_len    = RECV_TRAFFIC(stage,mypair,t) * k_items
            nrecv_nobs   = RECV_TRAFFIC(2,mypair,t)
            nrecv_blocks = (nrecv_len + kmax_msglen - 1)/kmax_msglen

            write(log_io,
     $           '(i5,a,i5,i8,2(/,7x,a,3i9))')
     $           k,': mypair, k_obs = ',mypair,k_obs,
     $           'send(len,nobs,blocks)=',
     $           nsend_len, nsend_nobs, nsend_blocks,
     $           'recv(len,nobs,blocks)=',
     $           nrecv_len, nrecv_nobs, nrecv_blocks

            offset = 0
            sb = 0
            rb = 0
            kmax_msglag = MAX_MSGLAG

c
c**   While there's anything to send or receive, stay in this loop
c

            do while (sb < nsend_blocks .or. rb < nrecv_blocks)

c
c**   Send at maximum "kmax_msglag + 1" blocks to mypair
c     before receiving anything
c

               do klag=0,kmax_msglag
                  if (sb < nsend_blocks) then
                     sb = sb + 1
                     msglen = min(kmax_msglen, nsend_len)

#ifdef DEBUG
                     write(log_io,'(1x,a,i5,a,i5,a,i12,a,i12)')
     $                    'Send-block#',sb,' of ',nsend_blocks,
     $                    '; msglen=',msglen,', msgtag=',msgtag+sb
#endif

                     CALL bufr_copy_buffer(log_io,
     $                    stage,
     $                    mypair, myproc,
     $                    obs, dim1_obs, k_obs,
     $                                   k_obsptr + number_of_obs,
     $                    length,
     $                    BUFR_IN,
     $                    send_buffer(1:msglen),
     $                    actual_len, offset,
     $                    num_items)

                     nsend_len = nsend_len - actual_len
                     total_to_send = total_to_send - actual_len

#ifdef DEBUG
                     write(log_io,'(7x,a,4i9)')
     $                    'actual_len, offset, nsend_len, k_obs=',
     $                    actual_len, offset, nsend_len, k_obs
c--                     call flush(log_io)
#endif

                     CALL mpe_send(send_buffer, actual_len,
     $                    int_datatype,
     $                    mypair, msgtag + sb,
     $                    0, 0, 0,
     $                    error_code)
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
                  msglen = min(kmax_msglen,new_length-i_ptrbufr)

#ifdef DEBUG
                  write(log_io,'(1x,a,i5,a,i5,a,i12,a)')
     $                 'Recv-block#',rb,' of ',nrecv_blocks,
     $                 '; msglen=',msglen,' (max)'
c--                  call flush(log_io)
#endif

                  CALL mpe_recv(
     $                 BUFR_OUT(i_ptrbufr+1), msglen,
     $                 int_datatype,
     $                 mypair, msgtag + rb,
     $                 0, 0, 0,
     $                 recv_count, recv_from, recv_tag,
     $                 error_code)

                  i_ptrbufr = i_ptrbufr + recv_count
                  nrecv_len = nrecv_len - recv_count

#ifdef DEBUG
                  write(log_io,'(7x,a,5i9)')
     $                 'recv_{count,from,tag}, '//
     $                 'nrecv_len, i_ptrbufr=',
     $                 recv_count, recv_from, recv_tag, 
     $                 nrecv_len, i_ptrbufr
c--                  call flush(log_io)
#endif
               endif ! if (rb < nrecv_blocks)

            enddo    ! do while (sb < nsend_blocks .or. rb < nrecv_blocks)

            if (nsend_len /= 0 .or. nrecv_len /= 0) then
               write(log_io,*)'*** Error in BUFR_SHUFFLE: '//
     $         'Unable to send and/or receive all data to/from proc#',
     $              mypair
               write(log_io,*)'Remaining: nsend_len, nrecv_len=',
     $              nsend_len, nrecv_len
               CALL endrun
            endif

         enddo                  ! do k=1,nproc_even-1

c
c**   Get the local contribution from BUFR_IN directly
c

         mypair = myproc
         k_obs  = k_obsptr
         msglen = SEND_TRAFFIC(stage,myproc,t) * k_items 
       ! Same as  RECV_TRAFFIC(stage,myproc,t) * k_items
         total_to_send = total_to_send - msglen
         offset = 0

#ifdef DEBUG
         write(log_io,*)'Local copy: msglen=',msglen
c--         call flush(log_io)
#endif

         if (total_to_send /= 0) then
            write(log_io,'(1x,a,i1)')'*** Error in BUFR_SHUFFLE: '//
     $           'Incorrect number of BUFR-words sent; Stage#',stage
            write(log_io,*)
     $           'Supposed to be sent=',
     $           PER_TSLOT(stage,t) * k_items,
     $           ', but actually sent=',
     $           (PER_TSLOT(stage,t)-total_to_send) * k_items
            call endrun
         endif

         CALL bufr_copy_buffer(log_io,
     $        stage,
     $        mypair, myproc,
     $        obs, dim1_obs, k_obs,
     $                       k_obsptr + number_of_obs,
     $        length,
     $        BUFR_IN,
     $        BUFR_OUT(i_ptrbufr+1 : i_ptrbufr+msglen),
     $        actual_len, offset,
     $        num_items)
         
         recv_count = actual_len
         recv_from  = myproc
         recv_tag   = -1
         nrecv_len  = msglen - actual_len
         i_ptrbufr = i_ptrbufr + actual_len

#ifdef DEBUG
         write(log_io,'(7x,a,5i9)')
     $        'recv_{count,from,tag}, '//
     $        'nrecv_len, i_ptrbufr=',
     $        recv_count, recv_from, recv_tag, 
     $        nrecv_len, i_ptrbufr
#endif
         
         if (actual_len /= msglen) then
            write(log_io,*)
     $      "*** Error in BUFR_SHUFFLE: "//
     $      "Local copy failed: msglens don't agree"
            write(log_io,*) 
     $           '  msglen, actual_len, offset=',
     $           msglen, actual_len, offset
            call endrun
         endif

c
c**   End of timeslot loop
c

         write(log_io,'(1x,a,i4,/)')'BUFR_SHUFFLE: END of timeslot#',t
      enddo                     ! do t=1,NUM_TIME_SLOTS

      if (i_ptrbufr /= new_length) then
         write(log_io,*)'*** Error in BUFR_SHUFFLE: '//
     $        'Unable to receive all data'
         call endrun
      endif

      enddo                     ! do stage=1,2

      nullify(BUFR_IN)
      nullify(BUFR_OUT)

      length = 0
      do j=1,size(BUFR_OUTPUT_LEN),num_items
         length = length + BUFR_OUTPUT_LEN(j)
      enddo

c--      write(log_io,*)'BUFR_OUTPUT_LEN(1:9)=',BUFR_OUTPUT_LEN(1:9)

      if (length /= new_bufrlength) then
         write(log_io,*)'*** Error in BUFR_SHUFFLE: '//
     $        'Received BUFR-lengths are rubbish'
         write(log_io,*)'sum(BUFR_OUTPUT_LEN(:)) =',length
         write(log_io,*)'         new_bufrlength =',new_bufrlength
         call endrun
      endif

      t2 = iusrcl()
      write(log_io,9100) 'BUFR_SHUFFLE'    , timediff(t1,t2),
     $     MBsecs(grand_total * sizeof_int, t1, t2)

      if (myproc == 1) 
     $write(NULOUT,9100) '=== BUFR_SHUFFLE', timediff(t1,t2),
     $     MBsecs(grand_total * sizeof_int, t1, t2)

      END SUBROUTINE bufr_shuffle


