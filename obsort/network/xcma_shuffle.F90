!#ifdef RS6K
! for now on IBM ...
!#define DEBUG 1
!#endif
SUBROUTINE xcma_shuffle(&
        &log_io,&
        &kmax_msglen,&
        &bufmax,&
        &obs_vcma, obs_cma, dim1_obs, max_number_of_obs,&
        &sendset, recvset,&
        &cmalength, cmanobs,&
        &CMA_INPUT_ARRAY,&
        &SEND_TRAFFIC, RECV_TRAFFIC,&
        &new_cmalength, new_cmanobs,&
        &CMA_OUTPUT_ARRAY)

!***  Date: 25/3/98

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE PARKIND2  ,ONLY : JPRH

USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,MAX_MSGLAG,LBARRIER
USE YOMSTDIN , ONLY : NULOUT
USE YOMSIZEOF, ONLY : SIZEOF_REAL
USE yomkeys, only : jp_key_ptr, jp_key_len, jp_key_proc
USE MPL_MODULE


IMPLICIT NONE


INTEGER(KIND=JPIM), intent(in)  :: log_io
INTEGER(KIND=JPIM), intent(in)  :: kmax_msglen, bufmax
INTEGER(KIND=JPIM), intent(in)  :: dim1_obs, max_number_of_obs

INTEGER(KIND=JPIM), intent(in)  :: obs_vcma(dim1_obs, max_number_of_obs)
INTEGER(KIND=JPIM), intent(in)  :: obs_cma(dim1_obs, max_number_of_obs)
INTEGER(KIND=JPIM), intent(in)  :: sendset(2,nproc), recvset(2,nproc)

INTEGER(KIND=JPIM), intent(in)  :: cmalength, cmanobs
REAL(KIND=JPRB), intent(in)     :: CMA_INPUT_ARRAY(:)

INTEGER(KIND=JPIM), intent(in)  :: SEND_TRAFFIC(2,nproc)
INTEGER(KIND=JPIM), intent(in)  :: RECV_TRAFFIC(2,nproc)

INTEGER(KIND=JPIM), intent(in)  :: new_cmalength, new_cmanobs
REAL(KIND=JPRB), intent(out)    :: CMA_OUTPUT_ARRAY(:)

! === END OF INTERFACE BLOCK ===
INTERFACE
#include "setup_comm_data.h"
END INTERFACE

INTEGER(KIND=JPIM), parameter :: real_datatype = 2  ! REAL in the MPL-lib

INTEGER(KIND=JPIM) :: kmax_msglag
INTEGER(KIND=JPIM) :: msgtag, mypair, offset, sb, rb, klag, msglen
INTEGER(KIND=JPIM) :: total_to_send, total_to_recv
INTEGER(KIND=JPIM) :: nsend_len, nsend_nobs, nsend_blocks
INTEGER(KIND=JPIM) :: nrecv_len, nrecv_nobs, nrecv_blocks
INTEGER(KIND=JPIM) :: error_code, nproc_even
INTEGER(KIND=JPIM) :: recv_count
INTEGER(KIND=JPIM) :: j, k, i_ptrcma, number_of_obs
INTEGER(KIND=JPIM) :: is, ir, icnt, replen, tmpsend
logical LL_break
REAL(KIND=JPRH) :: grand_total

!-----------------------------------------------------------------------
!**   Automatic arrays
INTEGER(KIND=JPIM) :: opponent(nproc+1)
REAL(KIND=JPRB) :: buf(bufmax)

#include "timerdefs.h"

t1 = iusrcl()
grand_total = 0

if (myproc == 1) write(NULOUT,*)'=== XCMA_SHUFFLE ==='

!      CMA_OUTPUT_ARRAY(:) = huge(grand_total)

!-----------------------------------------------------------------------
!**   Setup tournament table

nproc_even  = ((nproc+1)/2) * 2
CALL setup_comm_data(log_io, myproc, nproc, opponent)

!-----------------------------------------------------------------------
!**   Set maximum message size (in real words) and lag

kmax_msglag = MAX_MSGLAG

write(log_io,*)'XCMA_SHUFFLE: kmax_msglen = ',kmax_msglen,' real words'
write(log_io,*)'                   bufmax = ',bufmax
write(log_io,*)'                   msglag = ',kmax_msglag

!-----------------------------------------------------------------------
!**   Loop over OBS-tables
!     Tables are assumed to be sorted in (owner/dest_proc,ptr) order.
!     Therefore we can use send/recvsets to limit our effective
!     access range into the OBS-tables


tmpsend = sum(SEND_TRAFFIC(1,:))
total_to_send = sum(SEND_TRAFFIC(1,:))
total_to_recv = sum(RECV_TRAFFIC(1,:))
grand_total = grand_total + total_to_send + total_to_recv

number_of_obs = max_number_of_obs

write(log_io,'(/,1x,a,/,10x,a,i10,a,2i12)')&
     &'XCMA_SHUFFLE: BEGIN eXact CMA-shuffle',&
     &'# of obs. =',number_of_obs,&
     &', total CMA-words to send/recv =',&
     &total_to_send, total_to_recv

!-----------------------------------------------------------------------
!***  Send/recv the CMA-messages
!     Use the tournament table approach to select the opponent-pairs

do k=1,nproc_even
  msgtag = k*10000

#ifdef DEBUG
  write(log_io,'(1x,a,i5,a,i10)') '--> Next k=',k,', msgtag[offset]=',msgtag
  call flush(log_io)
#endif
  if (LBARRIER) call MPL_BARRIER

  mypair = opponent(k)

#if !defined(VPP) || defined(DEBUG)
  write(log_io,'(i5,a,i4)')k,': Talking to PE#',mypair
#endif

#ifdef DEBUG
  call flush(log_io)
#endif

  if (mypair > nproc) cycle ! do k=1,nproc_even

!--   Copy outgoing data 

  nsend_len    = SEND_TRAFFIC(1,mypair)
  nsend_nobs   = SEND_TRAFFIC(2,mypair)

  is = 0
  icnt = 0
  LL_break = .FALSE.

  LOOP_SENDSET: do j=sendset(1,mypair),sendset(2,mypair)
    if (obs_vcma(jp_key_proc,j) == mypair) then
      i_ptrcma = obs_vcma(jp_key_ptr,j)
      replen = obs_vcma(jp_key_len,j)
      buf(is+1:is+replen) =CMA_INPUT_ARRAY(i_ptrcma+1:i_ptrcma+replen)
      is = is + replen
      icnt = icnt + 1
      LL_break = .TRUE.
    else if (LL_break) then
      exit LOOP_SENDSET
    endif
  enddo LOOP_SENDSET

  if (is /= nsend_len .or. icnt /= nsend_nobs) then
    write(log_io,*)'*** Error in XCMA_SHUFFLE:'
    write(log_io,*)'  is /= nsend_len .or. icnt /= nsend_nobs'
    write(log_io,*)'  is=',is,', nsend_len=',nsend_len
    write(log_io,*)'  icnt=',icnt,', nsend_nobs=',nsend_nobs
    call endrun
  endif

  if (mypair == myproc) then
    nsend_blocks = 1
  else
    nsend_blocks = (nsend_len + kmax_msglen - 1)/kmax_msglen
  endif

  nrecv_len    = RECV_TRAFFIC(1,mypair)
  nrecv_nobs   = RECV_TRAFFIC(2,mypair)

  if (mypair == myproc) then
    nrecv_blocks = 1
  else
    nrecv_blocks = (nrecv_len + kmax_msglen - 1)/kmax_msglen
  endif

#if !defined(VPP) || defined(DEBUG)
  if (mypair == myproc) then
    write(log_io,&
     &'(i5,a,i4,:,/,(7x,a,3i9))')&
     &k,': Target PE#',mypair,&
     &'copy(len,nobs,blocks)=',&
     &nsend_len, nsend_nobs, nsend_blocks,&
     &'                      ',&
     &nrecv_len, nrecv_nobs, nrecv_blocks
  else
    write(log_io,&
     &'(i5,a,i4,:,/,(7x,a,3i9))')&
     &k,': Target PE#',mypair,&
     &'send(len,nobs,blocks)=',&
     &nsend_len, nsend_nobs, nsend_blocks,&
     &'recv(len,nobs,blocks)=',&
     &nrecv_len, nrecv_nobs, nrecv_blocks
  endif
  call flush(log_io)
#endif

  if (mypair == myproc) then

!**   The local contribution :
!     buf contains the send & the recv buffers at the same time
!     ==> do nothing

    total_to_send = total_to_send - nsend_len
    nsend_len = 0
    nrecv_len = 0
  else

!**   Remote sends and/or recv's

    offset = 0
    sb = 0
    rb = 0
    kmax_msglag = MAX_MSGLAG

    is = 0
    ir = 0

    do while (sb < nsend_blocks .or. rb < nrecv_blocks)

!**   While there's anything to send or receive, stay in this loop



!**   Send at maximum "kmax_msglag + 1" blocks to "mypair"
!     before receiving anything

      do klag=0,kmax_msglag
        if (sb < nsend_blocks) then
          sb = sb + 1
          msglen = min(kmax_msglen, nsend_len)

          nsend_len = nsend_len - msglen
          total_to_send = total_to_send - msglen

          CALL MPL_SEND(buf(is+1:is+msglen),KDEST=mypair,KTAG=msgtag + sb, &
           & KERROR=error_code)

          is = is + msglen
        else
          kmax_msglag = -1
          exit       ! do klag=0,kmax_msglag
        endif         ! if (sb < nsend_blocks)
      enddo            ! do klag=0,kmax_msglag


!**   Recv one (if any) block from "mypair"


      if (rb < nrecv_blocks) then
        rb = rb + 1
        msglen = min(kmax_msglen,nrecv_len)

        CALL MPL_RECV(buf(ir+1:ir+msglen),KSOURCE=mypair,KTAG=msgtag + rb, &
         & KOUNT=recv_count,KERROR=error_code)

        ir = ir + recv_count
        nrecv_len = nrecv_len - recv_count
      endif            ! if (rb < nrecv_blocks)

    enddo               ! do while (sb < nsend_blocks .or. rb < nrecv_blocks)
  endif                  ! if (mypair == myproc) then

  if (nsend_len /= 0.or. nrecv_len /= 0) then
    write(log_io,*)'*** Error in XCMA_SHUFFLE: '//&
     &'Unable to send/receive all data to/from PE#',mypair
    write(log_io,*)'Remaining: nsend_len, nrecv_len=',nsend_len, nrecv_len
    CALL endrun
  endif


!**   Unpack receive buffer to the CMA_OUTPUT_ARRAY


  nrecv_len    = RECV_TRAFFIC(1,mypair)
  nrecv_nobs   = RECV_TRAFFIC(2,mypair)

  ir = 0
  icnt = 0
  LL_break = .FALSE.
  LOOP_RECVSET: do j=recvset(1,mypair),recvset(2,mypair)
    if (obs_cma(jp_key_proc,j) == mypair) then
      i_ptrcma = obs_cma(jp_key_ptr,j)
      replen = obs_cma(jp_key_len,j)
      CMA_OUTPUT_ARRAY(i_ptrcma+1:i_ptrcma+replen) =buf(ir+1:ir+replen)
      ir = ir + replen
      icnt = icnt + 1
      LL_break = .TRUE.
    else if (LL_break) then
      exit LOOP_RECVSET
    endif
  enddo LOOP_RECVSET

  if (ir /= nrecv_len .or. icnt /= nrecv_nobs) then
    write(log_io,*)'*** Error in XCMA_SHUFFLE:'
    write(log_io,*)'  ir /= nrecv_len .or. icnt /= nrecv_nobs'
    write(log_io,*)'  ir=',ir,', nrecv_len=',nrecv_len
    write(log_io,*)'  icnt=',icnt,', nrecv_nobs=',nrecv_nobs
    call endrun
  endif

enddo                     ! do k=1,nproc_even


!**   End of loop


write(log_io,'(1x,a,i4,/)')'XCMA_SHUFFLE: END eXact CMA-shuffle'

!      if (any(CMA_OUTPUT_ARRAY(:)==huge(grand_total))) then
!         write(log_io,*)'*** Error in XCMA_SHUFFLE: '//
!     $   'Possibly some untouched elements in CMA_OUTPUT_ARRAY'
!         write(log_io,*)'  Count of such elements = ',
!     $        count(CMA_OUTPUT_ARRAY(:)==huge(grand_total)),
!     $        ' out of ',size(CMA_OUTPUT_ARRAY)
!         call endrun
!      endif

if (total_to_send /= 0) then
  write(log_io,*)'*** Error in XCMA_SHUFFLE: '//&
   &'Incorrect number of CMA-words sent'
  write(log_io,*)'Supposed to be sent=',tmpsend,&
   &', but actually sent=',tmpsend-total_to_send
  call endrun
endif

t2 = iusrcl()
write(log_io,9100) 'XCMA_SHUFFLE'    , timediff(t1,t2),&
     &MBsecs(grand_total * sizeof_real, t1, t2)

if (myproc == 1)&
&write(NULOUT,9100) '=== XCMA_SHUFFLE', timediff(t1,t2),&
     &MBsecs(grand_total * sizeof_real, t1, t2)

END SUBROUTINE xcma_shuffle



