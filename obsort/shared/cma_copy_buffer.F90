SUBROUTINE cma_copy_buffer(log_io,&
     &mypair, myproc,&
     &obs, dim1_obs, k_obs, number_of_obs,&
     &cmalength,&
     &CMA_INPUT_ARRAY,&
     &send_buffer,&
     &actual_len, offset)


#include "tsmbkind.h"

USE YOMKEYS  , ONLY : JP_KEY_PTR,JP_KEY_LEN,JP_KEY_OWNER_PROC,&
            &JP_KEY_DEST_PROC


IMPLICIT NONE


INTEGER_M, intent(in)    :: log_io
INTEGER_M, intent(in)    :: mypair, myproc
INTEGER_M, intent(in)    :: dim1_obs, number_of_obs
INTEGER_M, intent(in)    :: obs(:,:)
INTEGER_M, intent(inout) :: k_obs

INTEGER_M, intent(in)    :: cmalength
REAL_B, intent(in)       :: CMA_INPUT_ARRAY(:)

REAL_B, intent(out)      :: send_buffer(:)
INTEGER_M, intent(out)   :: actual_len
INTEGER_M, intent(inout) :: offset


! === END OF INTERFACE BLOCK ===
INTEGER_M :: msglen
INTEGER_M :: k, owner_proc, dest_proc, i_ptrcma, report_len, limit

msglen = size(send_buffer)
actual_len = 0

if (msglen <= 0) return

LOOP: do k=k_obs+1,number_of_obs
  owner_proc = obs(jp_key_owner_proc,k)
  if (owner_proc /= myproc) goto 100

  dest_proc = obs(jp_key_dest_proc,k)
  if (dest_proc /= mypair)  goto 100

  i_ptrcma   = obs(jp_key_ptr, k)
  report_len = obs(jp_key_len, k)

  limit = min(report_len - offset, msglen - actual_len)

  send_buffer(    actual_len        + 1:&
   &actual_len        + limit) = &
   &CMA_INPUT_ARRAY(i_ptrcma + offset + 1:&
   &i_ptrcma + offset + limit)

  if (actual_len + report_len - offset > msglen) then
    actual_len = msglen
    offset     = limit
    k_obs      = k-1
    return
  endif

  actual_len = actual_len + limit

  100 continue
  offset = 0
enddo LOOP

offset = 0
k_obs  = number_of_obs - 1

END SUBROUTINE cma_copy_buffer



