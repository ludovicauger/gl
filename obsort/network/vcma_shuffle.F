      SUBROUTINE vcma_shuffle(
     $     log_io,
     $     kmax_msglen,
     $     tslot1, tslot2,
     $     obs, dim1_obs, max_number_of_obs,
     $     cmalength, cmanobs,
     $     CMA_INPUT_ARRAY,
     $     SEND_TRAFFIC, RECV_TRAFFIC,
     $     new_cmalength, new_cmanobs,
     $     CMA_OUTPUT_ARRAY,
     $     cmaptr, cmalen)
      
c***  Date: 20/3/98


      USE PARCONST , ONLY : JP_BIGNUM
      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,MAX_MSGLAG,LBARRIER
      USE YOMSTDIN , ONLY : NULOUT   ,NUM_TIME_SLOTS
      USE YOMSIZEOF, ONLY : SIZEOF_REAL
      USE YOMPER   , ONLY : PER_TSLOT
      USE yomvirt  , only : myrrpe, nrrpes, vnproc, nrridx, is_myrrpe

      implicit none

      integer, intent(in)  :: log_io
      integer, intent(in)  :: kmax_msglen
      integer, intent(in)  :: tslot1, tslot2
      integer, intent(in)  :: dim1_obs, max_number_of_obs
      integer, intent(in)  :: obs(dim1_obs, max_number_of_obs)

      integer, intent(in)  :: cmalength, cmanobs
      real, intent(in)     :: CMA_INPUT_ARRAY(:)

      integer, intent(in)  :: 
     $     SEND_TRAFFIC(2,vnproc,NUM_TIME_SLOTS)
      integer, intent(in)  :: 
     $     RECV_TRAFFIC(2, nproc,nrrpes,NUM_TIME_SLOTS)

      integer, intent(in)  :: new_cmalength, new_cmanobs
      real, intent(out)    :: CMA_OUTPUT_ARRAY(:)
      integer, intent(in)  :: cmaptr(nrrpes)
      integer, intent(in)  :: cmalen(nrrpes)
! === END OF INTERFACE BLOCK ===

      INTERFACE
#include "setup_comm_data.h"
#include "cma_copy_buffer.h"
      END INTERFACE

      integer, parameter :: real_datatype = 2  ! REAL in the MPE-lib

      integer kmax_msglag
      integer msgtag, mypair, offset, sb, rb, klag, msglen
      integer actual_len, total_to_send, total_to_recv
      integer nsend_len, nsend_nobs, nsend_blocks
      integer nrecv_len, nrecv_nobs, nrecv_blocks
      integer error_code, nproc_even, vnproc_even
      integer vpe_my, vpe_to, idx, ncom1, ncom2, ncom
      integer recv_count, recv_from, recv_tag
      integer i, j, k, t, i_ptrcma, k_obs, k_obsptr, number_of_obs
      integer j_ptrcma(nrrpes)
      integer casclen(nrrpes)
      double precision grand_total
      logical len_okay, valid_vpe_my

c-----------------------------------------------------------------------
c**   Automatic arrays
      integer opponent(nproc+1)
      integer mypetable(vnproc+1,nproc)
      integer vpe_my_cache(vnproc+1)
      integer vpe_to_cache(vnproc+1)
      real    send_buffer(kmax_msglen)
      
#include "timerdefs.h"
#include "physproc.h"

      t1 = iusrcl()
      grand_total = 0

      if (myproc == 1) write(NULOUT,*)'=== VCMA_SHUFFLE ==='

!      CMA_OUTPUT_ARRAY(:) = huge(grand_total)

c-----------------------------------------------------------------------
c**   Setup tournament table

      nproc_even  = ((nproc+1)/2) * 2
      CALL setup_comm_data(log_io, myproc, nproc, opponent)

      vnproc_even = ((vnproc+1)/2) * 2
      do i=1,nproc
         CALL setup_comm_data(log_io, i, vnproc, mypetable(:,i))
      enddo

c-----------------------------------------------------------------------
c**   Set maximum message size (in real words) and lag
      
      kmax_msglag = MAX_MSGLAG

      write(log_io,*)'VCMA_SHUFFLE: kmax_msglen = ',kmax_msglen,
     $     ' real words'
      write(log_io,*)'                   msglag = ',kmax_msglag

c-----------------------------------------------------------------------
c**   Loop over all time slots
c     Note BTW that the OBS-table was left in TIME-order
c     This means we don't have to scan it everytime thoroughly 
c     to get all data pointers for particular time slot.
c     Instead we can work within OBS-table subset found between k-index
c     k_obs + 1 ... k_obs + PER_TSLOT(2,t), where
c     k_obs is effectively sum(PER_TSLOT(2,1:t-1))
c

      casclen(1) = cmalen(1)
      do i=2,nrrpes
         casclen(i) = casclen(i-1) + cmalen(i)
      enddo

      do i=1,nrrpes
         j_ptrcma(i) = cmaptr(i)
      enddo

      CALL DUMP_INFO()

      do t=max(1,tslot1),min(NUM_TIME_SLOTS,tslot2)

         if (myproc == 1) write(NULOUT,*)'  Timeslot#',t

         total_to_send = sum(SEND_TRAFFIC(1,:,t))
         total_to_recv = sum(RECV_TRAFFIC(1,:,:,t))
         grand_total = grand_total + total_to_send + total_to_recv
         number_of_obs = PER_TSLOT(2,t)
         k_obsptr = sum(PER_TSLOT(2,1:t)) - number_of_obs

         write(log_io,'(/,1x,a,i4,/,10x,a,i10,a,2i12)')
     $        'VCMA_SHUFFLE: BEGIN timeslot#',t,
     $        '# of obs. =',number_of_obs,
     $        ', total CMA-words to send/recv =',
     $        total_to_send, total_to_recv

c-----------------------------------------------------------------------
c***  Send/recv the CMA-messages
c     Use the tournament table approach to select the opponent-pairs

         do k=1,nproc_even
#ifdef DEBUG
            write(log_io,'(1x,a,i5)') '--> Next k=',k
            call flush(log_io)
#endif
            if (LBARRIER) call MPE_BARRIER(error_code)

            i = opponent(k)

#if !defined(FUJITSU) || defined(DEBUG)
            write(log_io,'(i5,a,i4)')
     $           k,': Talking to physical-PE#',i
#endif

#ifdef DEBUG
            call flush(log_io)
#endif

            if (i > nproc) cycle ! do k=1,nproc_even

c--   Figure out how many communication patterns needed

            vpe_to_cache(:) = jp_bignum
            ncom1 = 0
            do j=1,vnproc_even
               vpe_to = mypetable(j,i)
               mypair = physproc(vpe_to)
               if (mypair /= i) cycle
               ncom1 = ncom1 + 1
               vpe_to_cache(ncom1) = vpe_to
            enddo

            vpe_my_cache(:) = jp_bignum
            ncom2 = 0
            do j=1,vnproc_even
               vpe_my = mypetable(j,myproc)
               if (physproc(vpe_my) /= myproc) cycle
               ncom2 = ncom2 + 1
               vpe_my_cache(ncom2) = vpe_my
            enddo

#ifdef DEBUG
            write(log_io,*)': ncom1, ncom2, vnproc=',
     $                        ncom1, ncom2,vnproc
            write(log_io,'(a,:,/,(10x,16i5))')
     $           '  vpe_to_cache(1:ncom1)=',
     $              vpe_to_cache(1:ncom1)
            write(log_io,'(a,:,/,(10x,16i5))')
     $           '  vpe_my_cache(1:ncom2)=',
     $              vpe_my_cache(1:ncom2)
            call flush(log_io)
#endif

!            if (ncom1 /= ncom2) then
!               write(log_io,*)'VCMA_SHUFFLE: ncom1 /= ncom2'
!               call endrun
!            endif

            ncom = max(ncom1, ncom2)

            VIRT_LOOP: do j=1,ncom

            vpe_to = vpe_to_cache(j)
            vpe_my = vpe_my_cache(j)

#ifdef DEBUG
            write(log_io,'(1x,a,3i12,L5)') 
     $           'j, vpe_my, vpe_to, is_myrrpe(vpe_my)=',
     $            j, vpe_my, vpe_to, is_myrrpe(vpe_my)
            call flush(log_io)
#endif

            k_obs  = k_obsptr

            msgtag = t*300000 + j

            valid_vpe_my = (vpe_my <= vnproc)
            if (valid_vpe_my) valid_vpe_my = is_myrrpe(vpe_my)

            if (valid_vpe_my) then
               idx = nrridx(vpe_my)
            else
               idx = -jp_bignum
            endif

#ifdef DEBUG
            write(log_io,'(1x,a,i5)',advance='no')'idx = ',idx
            if (valid_vpe_my) then
               write(log_io,*)' ... j_ptrcma(idx)=',j_ptrcma(idx)
            else
               write(log_io,*)' ... j_ptrcma(idx) undefined'
            endif
            call flush(log_io)
#endif

            if (vpe_to <= vnproc) then
               nsend_len    = SEND_TRAFFIC(1,vpe_to,t)
               nsend_nobs   = SEND_TRAFFIC(2,vpe_to,t)
            else
               nsend_len    = 0
               nsend_nobs   = 0
               vpe_to = jp_bignum
            endif

            if (i == myproc) then
               nsend_blocks = 1
            else
               nsend_blocks = 
     $              (nsend_len + kmax_msglen - 1)/kmax_msglen
            endif

            if (valid_vpe_my) then
               nrecv_len    = RECV_TRAFFIC(1,i,idx,t)
               nrecv_nobs   = RECV_TRAFFIC(2,i,idx,t)
            else
               nrecv_len    = 0
               nrecv_nobs   = 0
               vpe_my = jp_bignum
            endif

            if (i == myproc) then
               nrecv_blocks = 1
            else
               nrecv_blocks = 
     $              (nrecv_len + kmax_msglen - 1)/kmax_msglen
            endif

#if !defined(FUJITSU) || defined(DEBUG)
            if (i == myproc) then
               write(log_io,
     $              '(i5,2(a,i4),1(/,7x,a,3i9))')
     $              j,': Destination virt-PE#',vpe_to,
     $              ', My virt-PE#',vpe_my,
     $              'copy(len,nobs,blocks)=',
     $              nsend_len, nsend_nobs, nsend_blocks
            else
               write(log_io,
     $              '(i5,2(a,i4),2(/,7x,a,3i9))')
     $              j,': Destination virt-PE#',vpe_to,
     $              ', My virt-PE#',vpe_my,
     $              'send(len,nobs,blocks)=',
     $              nsend_len, nsend_nobs, nsend_blocks,
     $              'recv(len,nobs,blocks)=',
     $              nrecv_len, nrecv_nobs, nrecv_blocks
            endif
            call flush(log_io)
#endif

            offset = 0
            sb = 0
            rb = 0
            kmax_msglag = MAX_MSGLAG

            if (valid_vpe_my) then
               i_ptrcma = j_ptrcma(idx)
            else
c--  i_ptrcma not to be used
               i_ptrcma = -jp_bignum
            endif

#ifdef DEBUG
            write(log_io,*) 'i_ptrcma=',i_ptrcma,size(CMA_OUTPUT_ARRAY)
            call flush(log_io)
#endif

            if (valid_vpe_my) then
               if ( i_ptrcma < 0 .or. 
     $              i_ptrcma > size(CMA_OUTPUT_ARRAY)) then
                  write(log_io,*) '*** Error in VCMA_SHUFFLE: '//
     $                 ' Wrong i_ptrcma = ',i_ptrcma
                  write(log_io,*)
     $                 '  while talked to virt-PE#',vpe_to,
     $                 ', phys-PE#',i,', I was virt-PE#',vpe_my
                  CALL DUMP_INFO()
                  call endrun
               endif
            endif

            if (i == myproc) then

c
c**   Get the local contribution from the CMA_INPUT_ARRAY directly
c

               msglen = nsend_len ! Must of course be equal to "nrecv_len"

               CALL cma_copy_buffer(log_io,
     $              vpe_to, myproc,
     $              obs, dim1_obs, k_obs,
     $                             k_obsptr + number_of_obs,
     $              cmalength,
     $              CMA_INPUT_ARRAY,
     $              CMA_OUTPUT_ARRAY(i_ptrcma+1:i_ptrcma+msglen),
     $              actual_len, offset)

               nsend_len  = nsend_len - actual_len
               nrecv_len  = msglen - actual_len
               i_ptrcma = i_ptrcma + actual_len

               if (actual_len /= msglen) then
                  write(log_io,*)
     $                 '*** Error in VCMA_SHUFFLE: '//
     $                 'Local copy failed: msglength mismatch'
                  write(log_io,*)
     $                 '  while talked to virt-PE#',vpe_to,
     $                 ', phys-PE#',i,', I was virt-PE#',vpe_my
                  write(log_io,*) 
     $                 '  msglen, actual_len, offset=',
     $                 msglen, actual_len, offset
                  CALL DUMP_INFO()
                  call endrun
               endif

            else

c
c**   While there's anything to send or receive, stay in this loop
c

            do while (sb < nsend_blocks .or. rb < nrecv_blocks)

c
c**   Send at maximum "kmax_msglag + 1" blocks to "i"
c     before receiving anything
c

               do klag=0,kmax_msglag
                  if (sb < nsend_blocks) then
                     sb = sb + 1
                     msglen = min(kmax_msglen, nsend_len)

                     CALL cma_copy_buffer(log_io,
     $                    vpe_to, myproc,
     $                    obs, dim1_obs, k_obs, 
     $                                   k_obsptr + number_of_obs,
     $                    cmalength,
     $                    CMA_INPUT_ARRAY,
     $                    send_buffer(1:msglen),
     $                    actual_len, offset)

                     nsend_len = nsend_len - actual_len
                     total_to_send = total_to_send - actual_len

#ifdef DEBUG
                  write(log_io,*)
     $                    'sb, msglen, actual_len, nsend_len=',
     $                     sb, msglen, actual_len, nsend_len
#endif
                     CALL mpe_send(send_buffer, actual_len,
     $                    real_datatype,
     $                    i, msgtag + sb,
     $                    0, 0, 0,
     $                    error_code)
                  else
                     kmax_msglag = -1
                     exit       ! do klag=0,kmax_msglag
                  endif         ! if (sb < nsend_blocks) 
               enddo            ! do klag=0,kmax_msglag
 
c
c**   Recv one (if any) block from "i"
c
              
               if (rb < nrecv_blocks) then
                  rb = rb + 1
                  msglen = min(kmax_msglen,
     $                         casclen(idx) - i_ptrcma)

                  CALL mpe_recv(
     $                 CMA_OUTPUT_ARRAY(i_ptrcma+1), msglen,
     $                 real_datatype,
     $                 i, msgtag + rb,
     $                 0, 0, 0,
     $                 recv_count, recv_from, recv_tag,
     $                 error_code)

                  i_ptrcma = i_ptrcma + recv_count
                  nrecv_len = nrecv_len - recv_count
#ifdef DEBUG
                  write(log_io,*)
     $                 'rb, msglen, recv_count, nrecv_len=',
     $                  rb, msglen, recv_count, nrecv_len
#endif
               endif ! if (rb < nrecv_blocks)

            enddo    ! do while (sb < nsend_blocks .or. rb < nrecv_blocks)
            endif

            if (nsend_len /= 0 .or. nrecv_len /= 0) then
               write(log_io,*)'*** Error in VCMA_SHUFFLE: '//
     $              'Unable to send/receive all data to/from virt-PE#',
     $              vpe_to,', phys-PE#',i,', I was virt-PE#',vpe_my
               write(log_io,*)'Remaining: nsend_len, nrecv_len=',
     $              nsend_len, nrecv_len
               CALL DUMP_INFO()
               CALL endrun
            endif

            if (valid_vpe_my) j_ptrcma(idx) = i_ptrcma

            enddo VIRT_LOOP     ! do j=1,ncom
         enddo                  ! do k=1,nproc_even

c
c**   End of timeslot loop
c

         write(log_io,'(1x,a,i4,/)')
     $        'VCMA_SHUFFLE: END of timeslot#',t
      enddo                     ! do t=1,NUM_TIME_SLOTS

      i_ptrcma = j_ptrcma(1)
      do i=2,nrrpes
         i_ptrcma = i_ptrcma + (j_ptrcma(i) - j_ptrcma(i-1))
      enddo
      
      len_okay = (i_ptrcma == new_cmalength)
      if (len_okay) then
         do i=1,nrrpes
            len_okay = len_okay .and. (j_ptrcma(i) == casclen(i))
         enddo
      endif

!      if (any(CMA_OUTPUT_ARRAY(:)==huge(grand_total))) then
!         write(log_io,*)'*** Warning in VCMA_SHUFFLE: '//
!     $   'Possibly some untouched elements in CMA_OUTPUT_ARRAY'
!         write(log_io,*)'  Count of such elements = ',
!     $        count(CMA_OUTPUT_ARRAY(:)==huge(grand_total)),
!     $        ' out of ',size(CMA_OUTPUT_ARRAY)
!      endif

      if (.not. len_okay) then
         write(log_io,*)'*** Error in VCMA_SHUFFLE: '//
     $        'Unable to receive all data'
         CALL DUMP_INFO()
         call endrun
      endif

#ifdef DEBUG
      CALL DUMP_INFO()
#endif

      t2 = iusrcl()
      write(log_io,9100) 'VCMA_SHUFFLE'    , timediff(t1,t2),
     $     MBsecs(grand_total * sizeof_real, t1, t2)

      if (myproc == 1) 
     $write(NULOUT,9100) '=== VCMA_SHUFFLE', timediff(t1,t2),
     $     MBsecs(grand_total * sizeof_real, t1, t2)

      CONTAINS

      SUBROUTINE DUMP_INFO
      integer ii, missing, mype
      write(log_io,*)'nrrpes=',nrrpes
      do ii=1,nrrpes
         mype = myrrpe(ii)
         missing = casclen(ii) - j_ptrcma(ii)
         write(log_io,
     $        '(1x,i5,1x,i5,1x,L5,1x,i5,1x,i8," : ",
     $          i8," + ",i8," = ",i8,1x,i8)')
     $        ii, mype, is_myrrpe(mype),
     $        nrridx(mype), j_ptrcma(ii),
     $        cmaptr(ii), cmalen(ii),
     $        casclen(ii), missing
      enddo
      call flush(log_io)
      END SUBROUTINE DUMP_INFO

      END SUBROUTINE vcma_shuffle


