SUBROUTINE cma_shuffle(&
     &log_io,&
     &kmax_msglen,&
     &tslot1, tslot2,&
     &obs, dim1_obs, max_number_of_obs,&
     &cmalength, cmanobs,&
     &CMA_INPUT_ARRAY,&
     &SEND_TRAFFIC, RECV_TRAFFIC,&
     &new_cmalength, new_cmanobs,&
     &CMA_OUTPUT_ARRAY)

!***  Date: 10/7/95; Rewritten 23/10/95


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE PARKIND2  ,ONLY : JPRH

USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,MAX_MSGLAG,LBARRIER
USE YOMSTDIN , ONLY : NULOUT   ,NUM_TIME_SLOTS
USE YOMSIZEOF, ONLY : SIZEOF_REAL
USE YOMPER   , ONLY : PER_TSLOT
USE MPL_MODULE


IMPLICIT NONE



INTEGER(KIND=JPIM), intent(in)  :: log_io
INTEGER(KIND=JPIM), intent(in)  :: kmax_msglen
INTEGER(KIND=JPIM), intent(in)  :: tslot1, tslot2
INTEGER(KIND=JPIM), intent(in)  :: dim1_obs, max_number_of_obs
INTEGER(KIND=JPIM), intent(in)  :: obs(dim1_obs, max_number_of_obs)

INTEGER(KIND=JPIM), intent(in)  :: cmalength, cmanobs
REAL(KIND=JPRB), intent(in)     :: CMA_INPUT_ARRAY(:)

INTEGER(KIND=JPIM), intent(in)  :: SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM), intent(in)  :: RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)

INTEGER(KIND=JPIM), intent(in)  :: new_cmalength, new_cmanobs
REAL(KIND=JPRB), intent(out)    :: CMA_OUTPUT_ARRAY(:)


! === END OF INTERFACE BLOCK ===
INTERFACE
#include "setup_comm_data.h"
#include "cma_copy_buffer.h"
END INTERFACE

INTEGER(KIND=JPIM), parameter :: real_datatype = 2  ! REAL in the MPL-lib

INTEGER(KIND=JPIM) :: kmax_msglag
INTEGER(KIND=JPIM) :: msgtag, mypair, offset, sb, rb, klag, msglen
INTEGER(KIND=JPIM) :: actual_len, total_to_send, total_to_recv
INTEGER(KIND=JPIM) :: nsend_len, nsend_nobs, nsend_blocks
INTEGER(KIND=JPIM) :: nrecv_len, nrecv_nobs, nrecv_blocks
INTEGER(KIND=JPIM) :: error_code
INTEGER(KIND=JPIM) :: recv_count, recv_from, recv_tag
INTEGER(KIND=JPIM) :: k, i_ptrcma, t, k_obs, k_obsptr, number_of_obs
REAL(KIND=JPRH) :: grand_total

!-----------------------------------------------------------------------
!**   Automatic arrays
INTEGER(KIND=JPIM) :: opponent(nproc+1)
REAL(KIND=JPRB) ::    send_buffer(kmax_msglen)

#include "timerdefs.h"

t1 = iusrcl()
grand_total = 0

if (myproc == 1) write(NULOUT,*)'=== CMA_SHUFFLE ==='

!-----------------------------------------------------------------------
!**   Setup tournament table

CALL setup_comm_data(log_io, myproc, nproc, opponent)

!-----------------------------------------------------------------------
!**   Set maximum message size (in real words) and lag

!--      kmax_msglen = size(send_buffer)
kmax_msglag = MAX_MSGLAG

write(log_io,*)'CMA_SHUFFLE: kmax_msglen = ',kmax_msglen,' real words'
write(log_io,*)'                  msglag = ',kmax_msglag

!-----------------------------------------------------------------------
!**   Loop over all time slots
!     Note BTW that the OBS-table was left in TIME-order
!     This means we don't have to scan it everytime thoroughly 
!     to get all data pointers for particular time slot.
!     Instead we can work within OBS-table subset found between k-index
!     k_obs + 1 ... k_obs + PER_TSLOT(2,t), where
!     k_obs is effectively sum(PER_TSLOT(2,1:t-1))


i_ptrcma = 0

do t=max(1,tslot1),min(NUM_TIME_SLOTS,tslot2)

  if (myproc == 1) write(NULOUT,*)'  Timeslot#',t

!--         total_to_send = PER_TSLOT(1,t)
  total_to_send = sum(SEND_TRAFFIC(1,:,t))
  total_to_recv = sum(RECV_TRAFFIC(1,:,t))
  grand_total = grand_total + total_to_send + total_to_recv
  number_of_obs = PER_TSLOT(2,t)
  k_obsptr = sum(PER_TSLOT(2,1:t)) - number_of_obs

  write(log_io,'(/,1x,a,i4,/,10x,a,i10,a,2i12)')&
   &'CMA_SHUFFLE: BEGIN timeslot#',t,&
   &'# of obs. =',number_of_obs,&
   &', total CMA-words to send/recv =',&
   &total_to_send, total_to_recv

!-----------------------------------------------------------------------
!***  Send/recv the CMA-messages
!     Use the tournament table approach to select the opponent-pairs

  do k=1,nproc

    if (LBARRIER) call MPL_BARRIER

    mypair = opponent(k)
    if (mypair == myproc .or. mypair > nproc) cycle ! do k=1,nproc

    k_obs  = k_obsptr

    msgtag = t*300000

    nsend_len    = SEND_TRAFFIC(1,mypair,t)
    nsend_nobs   = SEND_TRAFFIC(2,mypair,t)
    nsend_blocks = (nsend_len + kmax_msglen - 1)/kmax_msglen

    nrecv_len    = RECV_TRAFFIC(1,mypair,t)
    nrecv_nobs   = RECV_TRAFFIC(2,mypair,t)
    nrecv_blocks = (nrecv_len + kmax_msglen - 1)/kmax_msglen

#ifndef VPP
    write(log_io,&
     &'(i5,a,i5,2(/,7x,a,3i9))')&
     &k,': Communicating with PE# ',mypair,&
     &'send(len,nobs,blocks)=',&
     &nsend_len, nsend_nobs, nsend_blocks,&
     &'recv(len,nobs,blocks)=',&
     &nrecv_len, nrecv_nobs, nrecv_blocks
#endif

    offset = 0
    sb = 0
    rb = 0
    kmax_msglag = MAX_MSGLAG


!**   While there's anything to send or receive, stay in this loop


    do while (sb < nsend_blocks .or. rb < nrecv_blocks)


!**   Send at maximum "kmax_msglag + 1" blocks to mypair
!     before receiving anything


      do klag=0,kmax_msglag
        if (sb < nsend_blocks) then
          sb = sb + 1
          msglen = min(kmax_msglen, nsend_len)

          CALL cma_copy_buffer(log_io,&
           &mypair, myproc,&
           &obs, dim1_obs, k_obs, &
           &k_obsptr + number_of_obs,&
           &cmalength,&
           &CMA_INPUT_ARRAY,&
           &send_buffer(1:msglen),&
           &actual_len, offset)

          nsend_len = nsend_len - actual_len
          total_to_send = total_to_send - actual_len

          CALL MPL_SEND(send_buffer(1:actual_len),KDEST=mypair, &
           & KTAG=msgtag+sb,KERROR=error_code)
        else
          kmax_msglag = -1
          exit       ! do klag=0,kmax_msglag
        endif         ! if (sb < nsend_blocks)
      enddo            ! do klag=0,kmax_msglag


!**   Recv one (if any) block from "mypair"


      if (rb < nrecv_blocks) then
        rb = rb + 1
        msglen = min(kmax_msglen,new_cmalength - i_ptrcma)

        CALL MPL_RECV(CMA_OUTPUT_ARRAY(i_ptrcma+1:i_ptrcma+msglen), &
         & KSOURCE=mypair,KTAG=msgtag+rb,KOUNT=recv_count,KERROR=error_code)

        i_ptrcma = i_ptrcma + recv_count
        nrecv_len = nrecv_len - recv_count

      endif ! if (rb < nrecv_blocks)

    enddo    ! do while (sb < nsend_blocks .or. rb < nrecv_blocks)

    if (nsend_len /= 0.or. nrecv_len /= 0) then
      write(log_io,*)'*** Error in CMA_SHUFFLE: '//&
       &'Unable to send and/or receive all data to/from proc#',&
       &mypair
      write(log_io,*)'Remaining: nsend_len, nrecv_len=',&
       &nsend_len, nrecv_len
      CALL endrun
    endif

  enddo                  ! do k=1,nproc


!**   Get the local contribution from CMA_INPUT_ARRAY directly


  mypair = myproc
  k_obs  = k_obsptr
  msglen = SEND_TRAFFIC(1,myproc,t) ! == RECV_TRAFFIC(1,myproc,t)
  total_to_send = total_to_send - msglen
  offset = 0

  if (total_to_send /= 0) then
    write(log_io,*)'*** Error in CMA_SHUFFLE: '//&
     &'Incorrect number of CMA-words sent'
    write(log_io,*)'Supposed to be sent=',PER_TSLOT(1,t),&
     &', but actually sent=',PER_TSLOT(1,t)-total_to_send
    call endrun
  endif

  CALL cma_copy_buffer(log_io,&
   &mypair, myproc,&
   &obs, dim1_obs, k_obs,&
   &k_obsptr + number_of_obs,&
   &cmalength,&
   &CMA_INPUT_ARRAY,&
   &CMA_OUTPUT_ARRAY(i_ptrcma+1:i_ptrcma+msglen),&
   &actual_len, offset)

  recv_count = actual_len
  recv_from  = myproc
  recv_tag   = -1
  nrecv_len  = msglen - actual_len
  i_ptrcma = i_ptrcma + actual_len

#ifdef DEBUG
  write(log_io,'(7x,a,5i9)')&
   &'recv_{count,from,tag}, '//&
   &'nrecv_len, i_ptrcma=',&
   &recv_count, recv_from, recv_tag, &
   &nrecv_len, i_ptrcma
#endif

  if (actual_len /= msglen) then
    write(log_io,*)&
     &"*** Error in CMA_SHUFFLE: "//&
     &"Local copy failed: msglens don't agree"
    write(log_io,*)&
     &'  msglen, actual_len, offset=',&
     &msglen, actual_len, offset
    call endrun
  endif


!**   End of timeslot loop


  write(log_io,'(1x,a,i4,/)')'CMA_SHUFFLE: END of timeslot#',t
enddo                     ! do t=1,NUM_TIME_SLOTS

if (i_ptrcma /= new_cmalength) then
  write(log_io,*)'*** Error in CMA_SHUFFLE: '//'Unable to receive all data'
  call endrun
endif

t2 = iusrcl()
write(log_io,9100) 'CMA_SHUFFLE'    , timediff(t1,t2),&
     &MBsecs(grand_total * sizeof_real, t1, t2)

if (myproc == 1)&
&write(NULOUT,9100) '=== CMA_SHUFFLE', timediff(t1,t2),&
     &MBsecs(grand_total * sizeof_real, t1, t2)

END SUBROUTINE cma_shuffle



