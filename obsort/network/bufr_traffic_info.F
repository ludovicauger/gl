      SUBROUTINE bufr_traffic_info(
     $     log_io,
     $     obs, dim1_obs, max_number_of_obs,
     $     bufrlength, bufrnobs,
     $     BUFR_INPUT_PTR, BUFR_INPUT_LEN,
     $     SEND_TRAFFIC, RECV_TRAFFIC,
     $     new_bufrlength, new_bufrnobs)


      USE PARCONST , ONLY : TEN_THOUSAND,JP_BIGNUM
      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,COLLECT_NODE,LBARRIER
      USE YOMSTDIN , ONLY : NULOUT   ,RUN_TYPE ,NUM_TIME_SLOTS,
     &            BUFR_TOTAL_LEN,BUFR_TOTAL_NOBS,TSCALE
      USE YOMKEYS  , ONLY : JP_KEY_PTR,JP_KEY_LEN,JP_KEY_SEQNO,
     &            JP_KEY_PROC,JP_KEY_OWNER_PROC,JP_KEY_TIME,
     &            JP_KEY_DEST_PROC,JP_KEY_J
      USE YOMPER   , ONLY : PER_TSLOT

      implicit none


      integer, intent(in)    :: log_io
      integer, intent(in)    ::     dim1_obs, max_number_of_obs
      integer, intent(inout) :: obs(dim1_obs, max_number_of_obs)
      integer, intent(in)    :: bufrlength, bufrnobs

      INTEGER, intent(in)    :: BUFR_INPUT_PTR(bufrnobs)
      INTEGER, intent(in)    :: BUFR_INPUT_LEN(bufrnobs)

      integer, intent(out)   :: SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
      integer, intent(out)   :: RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)

      integer, intent(out)   :: new_bufrlength, new_bufrnobs
! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "setup_comm_data.h"
#include "endrun.h"
      END INTERFACE

      integer i, j, k, t
      integer owner_proc, dest_proc, i_ptrbufr
      integer msgtag, error_code, report_len
      integer recv_count, recv_from, recv_tag
      integer sum1s, sum2s
      integer sum1r, sum2r

      integer nproc_even, mypair
      integer datatype
      parameter (datatype = 1)

c**   Automatic arrays
      integer opponent(nproc)
      integer msg(2 * NUM_TIME_SLOTS)
      character*1 marker(nproc)

c-----------------------------------------------------------------------

      if (myproc == 1) write(NULOUT,*)'=== BUFR_TRAFFIC_INFO ==='

      SEND_TRAFFIC(:,:,:) = 0

      if (COLLECT_NODE > 0) then
         write(log_io,*)
     $        'BUFR_TRAFFIC_INFO: All data is collected into the node#',
     $        COLLECT_NODE
         LBARRIER = .TRUE.
      endif

      if (RUN_TYPE == 0) then
c--   Other RUN_TYPEs do this in CMA_TRAFFIC_INFO() which is now not called

         do k=1,max_number_of_obs
            owner_proc = obs(jp_key_proc,k)/ten_thousand
            dest_proc  = mod(obs(jp_key_proc,k),ten_thousand)
            t          = mod(obs(jp_key_time,k),TSCALE)

            if (COLLECT_NODE > 0) dest_proc = COLLECT_NODE
            
c**   Store TIMESLOT-info effectively in "jp_key_seqno" by shifting
c     the sequence number by TSCALE

            obs(jp_key_seqno, k) = obs(jp_key_seqno, k) * TSCALE + t

c**   Overwrite effectively the locations at "jp_key_proc" & "jp_key_time"
c     (aliased to "jp_key_owner_proc" & "jp_key_dest_proc" in init_common())
c     by "owner_proc" & "dest_proc" to improve the cache performance
c     in routine "bufr_copy_buffer"

            obs(jp_key_owner_proc,k) = owner_proc
            obs(jp_key_dest_proc ,k) = dest_proc
         enddo

c**   Don't forget to re-assign a new value for "jp_key_time" since it now
c     refers to "jp_key_seqno"

         jp_key_time = jp_key_seqno
      endif

      do k=1,max_number_of_obs
         owner_proc = obs(jp_key_owner_proc,k)
         dest_proc  = obs(jp_key_dest_proc,k)
            
         if (owner_proc == myproc) then
            j = obs(jp_key_j, k)
            t = mod(obs(jp_key_time,k),TSCALE)
            i_ptrbufr  = BUFR_INPUT_PTR(j)
            report_len = BUFR_INPUT_LEN(j)
            SEND_TRAFFIC(1,dest_proc,t) = 
     $           SEND_TRAFFIC(1,dest_proc,t) + report_len
            SEND_TRAFFIC(2,dest_proc,t) = 
     $           SEND_TRAFFIC(2,dest_proc,t) + 1

c**   Overwrite effectively the locations at "jp_key_lat" & "jp_key_lon"
c     by "i_ptrbufr" & "report_len" to improve the cache performance
c     in routine "bufr_copy_buffer"
               
            obs(jp_key_ptr,k) = i_ptrbufr
            obs(jp_key_len,k) = report_len
         else
            obs(jp_key_ptr,k) = -1
            obs(jp_key_len,k) = -1
         endif
      enddo

      RECV_TRAFFIC(:,:,:)      = 0
      RECV_TRAFFIC(:,myproc,:) = SEND_TRAFFIC(:,myproc,:)

c-----------------------------------------------------------------------
c**   Setup tournament table

      nproc_even = ((nproc+1)/2) * 2
      CALL setup_comm_data(log_io, 
     $     nproc_even, myproc, nproc, opponent)

c-----------------------------------------------------------------------
c***  Send/recv the TRAFFIC-messages
c     Use the tournament table approach to select the opponent-pairs

      msgtag   = 20 000
      
      do k=1,nproc_even-1
         mypair = opponent(k)
         if (mypair > nproc) cycle ! do k=1,nproc_even-1
            
         i = mypair
         msg = reshape(SEND_TRAFFIC(:,i,:),shape(msg))
         CALL mpe_send(msg, 2 * NUM_TIME_SLOTS,
     $        datatype,
     $        i, msgtag,
     $        0, 0, 0,
     $        error_code)
         
         CALL mpe_recv(msg, 2 * NUM_TIME_SLOTS,
     $        datatype,
     $        i, msgtag,
     $        0, 0, 0,
     $        recv_count, recv_from, recv_tag,
     $        error_code)
         RECV_TRAFFIC(:,i,:) = 
     $        reshape(msg, shape(RECV_TRAFFIC(:,i,:)))
      enddo

      PER_TSLOT(1,:) = 0

c-----------------------------------------------------------------------

      marker(:)=' '
      marker(myproc) = '*'
      do t=1,NUM_TIME_SLOTS
         write(log_io,'(/,1x,a,i4)') 'BUFR_TRAFFIC_INFO: Timeslot#',t
         write(log_io,9000) 'Proc#',myproc,'sends',myproc,'receives'
         write(log_io,9002) 'Length','# of obs','Length','# of msgs'
         write(log_io,9002) '------','--------','------','---------'
         write(log_io,9001) 
     $   (i,marker(i),SEND_TRAFFIC(:,i,t),RECV_TRAFFIC(:,i,t),i=1,nproc)
         write(log_io,9002) '------','--------','------','---------'
         sum1s = sum(SEND_TRAFFIC(1,:,t))
         sum2s = sum(SEND_TRAFFIC(2,:,t))
         sum1r = sum(RECV_TRAFFIC(1,:,t))
         sum2r = sum(RECV_TRAFFIC(2,:,t))
         write(log_io,9001) jp_bignum,'>', sum1s, sum2s, sum1r, sum2r

         PER_TSLOT(1,t) = sum1s
      enddo

      BUFR_TOTAL_LEN(2)  = sum(RECV_TRAFFIC(1,:,:))
      BUFR_TOTAL_NOBS(2) = sum(RECV_TRAFFIC(2,:,:))

      write(log_io,*)
      write(log_io,*) 
     $     'BUFR_TRAFFIC_INFO: Length of the new BUFR-array = ',
     $     BUFR_TOTAL_LEN(2)
      write(log_io,*) 
     $     '                   New number of BUFR-messages = ',
     $     BUFR_TOTAL_NOBS(2)

c9000 format(1x,a7,1x,     10x,a7,7x,     10x,a)
 9000 format(1x,a7,1x,7x,i4,1x,a5,7x,5x,i4,1x,a)
 9002 format(1x,7x,1x,2(a12,a12))
 9001 format((1x,i7,a1,2(i12,i12)))

      new_bufrlength = BUFR_TOTAL_LEN(2)
      new_bufrnobs   = BUFR_TOTAL_NOBS(2)

      END SUBROUTINE bufr_traffic_info


