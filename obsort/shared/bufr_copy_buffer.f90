      SUBROUTINE bufr_copy_buffer(log_io,
     $     stage,
     $     mypair, myproc,
     $     obs, dim1_obs, k_obs, number_of_obs,
     $     length,
     $     BUFR_IN,
     $     send_buffer, 
     $     actual_len, offset,
     $     num_items)


      USE YOMKEYS  , ONLY : JP_KEY_PTR,JP_KEY_LEN,JP_KEY_OWNER_PROC,
     &            JP_KEY_DEST_PROC,JP_KEY_J

      implicit none

      integer, intent(in)    :: log_io, stage
      integer, intent(in)    :: mypair, myproc
      integer, intent(in)    :: dim1_obs, number_of_obs
      integer, intent(in)    :: obs(:,:)
      integer, intent(inout) :: k_obs

      integer, intent(in)    :: length
      integer, intent(in)    :: BUFR_IN(:)

      integer, intent(out)   :: send_buffer(:)
      integer, intent(out)   :: actual_len
      integer, intent(inout) :: offset
      integer, intent(in)    :: num_items
! === END OF INTERFACE BLOCK ===


      integer msglen, kk
      integer k, owner_proc, dest_proc, i_ptrbufr, report_len, limit

      msglen = size(send_buffer)
      actual_len = 0

      if (msglen <= 0) return

      if (stage == 1) then

         LOOP_1: do k=k_obs+1,number_of_obs
            owner_proc = obs(jp_key_owner_proc,k)
            if (owner_proc /= myproc) goto 100
            
            dest_proc = obs(jp_key_dest_proc,k)
            if (dest_proc /= mypair)  goto 100
            
            i_ptrbufr  = obs(jp_key_ptr, k)
            report_len = obs(jp_key_len, k)
            
            limit = min(report_len - offset, msglen - actual_len)
            
            send_buffer(actual_len        + 1:
     $                  actual_len        + limit) = 
     $         BUFR_IN(i_ptrbufr + offset + 1:
     $                 i_ptrbufr + offset + limit)

            if (actual_len + report_len - offset > msglen) then
               actual_len = msglen
               offset     = limit
               k_obs      = k-1
               return
            endif

            actual_len = actual_len + limit
         
 100        continue
            offset = 0
         enddo LOOP_1

      elseif (stage == 2) then

         offset = 0

         LOOP_2 : do k=k_obs+1,number_of_obs
            owner_proc = obs(jp_key_owner_proc,k)
            if (owner_proc /= myproc) cycle LOOP_2
            
            dest_proc = obs(jp_key_dest_proc,k)
            if (dest_proc /= mypair)  cycle LOOP_2

            if (actual_len + num_items > msglen) then
               actual_len = msglen
               k_obs      = k-1
               return
            endif

            limit = num_items
            kk = obs(jp_key_j, k) - 1

            send_buffer(actual_len      + 1:
     $                  actual_len      + limit) = 
     $          BUFR_IN(num_items*kk    + 1:
     $                  num_items*kk    + limit)

            actual_len = actual_len + limit
         enddo LOOP_2

      endif
         
      offset = 0
      k_obs  = number_of_obs - 1

      END SUBROUTINE bufr_copy_buffer


