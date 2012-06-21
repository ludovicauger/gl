      SUBROUTINE bufr_traffic_info(
     $     log_io,
     $     obs, dim1_obs, max_number_of_obs,
     $     bufrlength, bufrnobs,
     $     SEND_TRAFFIC, RECV_TRAFFIC,
     $     new_bufrlength, new_bufrnobs)


      USE PARCONST , ONLY : TEN_THOUSAND,JP_BIGNUM
      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,COLLECT_NODE
      USE YOMSTDIN , ONLY : NULOUT   ,RUN_TYPE ,NUM_TIME_SLOTS,
     &            BUFR_TOTAL_LEN,BUFR_TOTAL_NOBS,TSCALE
      USE YOMKEYS  , ONLY : JP_KEY_LEN,JP_KEY_SEQNO,
     &            JP_KEY_PROC,JP_KEY_OWNER_PROC,JP_KEY_TIME,
     &            JP_KEY_DEST_PROC
      USE YOMPER   , ONLY : PER_TSLOT

      implicit none

      integer, intent(in)    :: log_io
      integer, intent(in)    ::     dim1_obs, max_number_of_obs
      integer, intent(inout) :: obs(dim1_obs, max_number_of_obs)
      integer, intent(in)    :: bufrlength, bufrnobs

      integer, intent(out)   :: SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
      integer, intent(out)   :: RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)

      integer, intent(out)   :: new_bufrlength, new_bufrnobs
! === END OF INTERFACE BLOCK ===

      INTERFACE SETPARAM_OBSORT
#include "bool_setparam_obsort.h"
      END INTERFACE

      integer i, k, t, iret
      integer owner_proc, dest_proc
      integer msgtag, error_code, report_len
      integer recv_count, recv_from, recv_tag
      integer sum1s, sum2s
      integer sum1r, sum2r

c**   Automatic arrays
      character(len=1) marker(nproc)

c-----------------------------------------------------------------------

      if (myproc == 1) write(NULOUT,*)'=== BUFR_TRAFFIC_INFO ==='

      SEND_TRAFFIC(:,:,:) = 0
      RECV_TRAFFIC(:,:,:) = 0

      if (COLLECT_NODE > 0) then
         write(log_io,*)
     $        'BUFR_TRAFFIC_INFO: All data is collected into the node#',
     $        COLLECT_NODE
         CALL setparam_obsort(log_io,'LBARRIER',.TRUE.,iret)
       endif

      do k=1,max_number_of_obs
         owner_proc = obs(jp_key_owner_proc,k)
         dest_proc  = obs(jp_key_dest_proc,k)
         t = mod(obs(jp_key_time,k),TSCALE)
         report_len = obs(jp_key_len,k)

         if (owner_proc == myproc) then
            SEND_TRAFFIC(1,dest_proc,t) = 
     $      SEND_TRAFFIC(1,dest_proc,t) + report_len
            SEND_TRAFFIC(2,dest_proc,t) = 
     $      SEND_TRAFFIC(2,dest_proc,t) + 1
         endif

         if (dest_proc == myproc) then
            RECV_TRAFFIC(1,owner_proc,t) = 
     $      RECV_TRAFFIC(1,owner_proc,t) + report_len
            RECV_TRAFFIC(2,owner_proc,t) = 
     $      RECV_TRAFFIC(2,owner_proc,t) + 1
         endif
      enddo

c-----------------------------------------------------------------------

      if (any(RECV_TRAFFIC(:,myproc,:) /= 
     $        SEND_TRAFFIC(:,myproc,:))) then
         write(log_io,*)'*** Error in BUFR_TRAFFIC_INFO: myproc=',myproc
         write(log_io,*)'  RECV_TRAFFIC(:,myproc,:)=',
     $                     RECV_TRAFFIC(:,myproc,:)
         write(log_io,*)'  does not agree elementwise with'
         write(log_io,*)'  SEND_TRAFFIC(:,myproc,:)=',
     $                     SEND_TRAFFIC(:,myproc,:)
         call endrun
      endif

c-----------------------------------------------------------------------

      PER_TSLOT(1,:) = 0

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
     $     '                    New number of BUFR-messages = ',
     $     BUFR_TOTAL_NOBS(2)

 9000 format(1x,a7,1x,7x,i4,1x,a5,7x,5x,i4,1x,a)
 9002 format(1x,7x,1x,2(a12,a12))
 9001 format((1x,i7,a1,2(i12,i12)))

      new_bufrlength = BUFR_TOTAL_LEN(2)
      new_bufrnobs   = BUFR_TOTAL_NOBS(2)

      END SUBROUTINE bufr_traffic_info


