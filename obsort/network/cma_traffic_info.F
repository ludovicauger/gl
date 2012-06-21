      SUBROUTINE cma_traffic_info(
     $     log_io,
     $     LD_SORT,
     $     obs, dim1_obs, max_number_of_obs,
     $     cmalength, cmanobs,
     $     SEND_TRAFFIC, RECV_TRAFFIC,
     $     new_cmalength, new_cmanobs)

      USE PARCONST , ONLY : TEN_THOUSAND,JP_BIGNUM
      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,COLLECT_NODE
      USE YOMSTDIN , ONLY : NULOUT   ,RUN_TYPE ,NUM_TIME_SLOTS,
     &            CMA_TOTAL_LEN,CMA_TOTAL_NOBS,TSCALE   ,UPDATE_COUNT
      USE YOMKEYS  , ONLY : JP_KEY_LEN,JP_KEY_SEQNO,
     &            JP_KEY_OWNER_PROC,JP_KEY_TIME,
     &            JP_KEY_DEST_PROC
      USE YOMPER   , ONLY : PER_TSLOT,TIME_SLOT_DATALEN,TIME_SLOT_NOBS
      USE YOMCMHDR , ONLY : NCMRLN

      implicit none

      integer, intent(in)    :: log_io
      logical, intent(in)    :: LD_SORT
      integer, intent(in)    ::     dim1_obs, max_number_of_obs
      integer, intent(inout) :: obs(dim1_obs, max_number_of_obs)
      integer, intent(in)    :: cmalength, cmanobs

      integer, intent(out)   :: SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
      integer, intent(out)   :: RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)

      integer, intent(out)   :: new_cmalength, new_cmanobs
! === END OF INTERFACE BLOCK ===

      INTERFACE SETPARAM_OBSORT
#include "bool_setparam_obsort.h"
      END INTERFACE
    
      INTERFACE GLOBAL
#include "int_global.h"
      END INTERFACE

      integer i, k, t, iret
      integer owner_proc, dest_proc
      integer error_code, report_len
      integer sum1s, sum2s
      integer sum1r, sum2r

      logical error

c**   Automatic arrays
      character*1 marker(nproc)
      integer cross_check(4)

c-----------------------------------------------------------------------

      if (myproc == 1) write(NULOUT,*)'=== CMA_TRAFFIC_INFO ==='

      SEND_TRAFFIC(:,:,:) = 0
      RECV_TRAFFIC(:,:,:) = 0

      if (LD_SORT) then
         if (COLLECT_NODE > 0) then
            write(log_io,*)
     $      'CMA_TRAFFIC_INFO: All data is collected into the node#',
     $           COLLECT_NODE
            CALL setparam_obsort(log_io,'LBARRIER',.TRUE.,iret)
         endif

         do k=1,max_number_of_obs
            owner_proc = obs(jp_key_owner_proc,k)
            dest_proc  = obs(jp_key_dest_proc,k)
            t          = mod(obs(jp_key_time,k),TSCALE)
            report_len = obs(jp_key_len,k)
            
            if (owner_proc == myproc) then
               SEND_TRAFFIC(1,dest_proc,t) = 
     $         SEND_TRAFFIC(1,dest_proc,t) + report_len
               SEND_TRAFFIC(2,dest_proc,t) = 
     $         SEND_TRAFFIC(2,dest_proc,t) + 1
            endif

            if (dest_proc == myproc) then
               RECV_TRAFFIC(1,owner_proc,t) =
     $         RECV_TRAFFIC(1,owner_proc,t) + report_len
               RECV_TRAFFIC(2,owner_proc,t) = 
     $         RECV_TRAFFIC(2,owner_proc,t) + 1
            endif
         enddo

c-----------------------------------------------------------------------

      else     ! LD_SORT == .FALSE. i.e. this is a "matchup"-run

         t = 1
         do k=1,max_number_of_obs
            owner_proc = obs(jp_key_owner_proc,k)
            dest_proc  = obs(jp_key_dest_proc,k)
            report_len = obs(jp_key_len,k)

            if (owner_proc == myproc) then
               SEND_TRAFFIC(1,dest_proc,t) = 
     $         SEND_TRAFFIC(1,dest_proc,t) + report_len
               SEND_TRAFFIC(2,dest_proc,t) = 
     $         SEND_TRAFFIC(2,dest_proc,t) + 1
            endif

            if (dest_proc == myproc) then
               RECV_TRAFFIC(1,owner_proc,t) =
     $         RECV_TRAFFIC(1,owner_proc,t) + report_len
               RECV_TRAFFIC(2,owner_proc,t) = 
     $         RECV_TRAFFIC(2,owner_proc,t) + 1
            endif
         enddo

         PER_TSLOT(2,t) = max_number_of_obs
      endif

c-----------------------------------------------------------------------

      if (any(RECV_TRAFFIC(:,myproc,:) /= 
     $        SEND_TRAFFIC(:,myproc,:))) then
         write(log_io,*)'*** Error in CMA_TRAFFIC_INFO: myproc=',myproc
         write(log_io,*)'  RECV_TRAFFIC(:,myproc,:)=',
     $                     RECV_TRAFFIC(:,myproc,:)
         write(log_io,*)'  does not agree elementwise with'
         write(log_io,*)'  SEND_TRAFFIC(:,myproc,:)=',
     $                     SEND_TRAFFIC(:,myproc,:)
         call endrun
      endif

c-----------------------------------------------------------------------

      marker(:)=' '
      marker(myproc) = '*'
      do t=1,NUM_TIME_SLOTS
         write(log_io,'(/,1x,a,i4)') 'CMA_TRAFFIC_INFO: Timeslot#',t
         write(log_io,9000) 'Proc#',myproc,'sends',myproc,'receives'
         write(log_io,9002) 'Length','# of obs','Length','# of obs'
         write(log_io,9002) '------','--------','------','--------'
         write(log_io,9001) 
     $   (i,marker(i),SEND_TRAFFIC(:,i,t),RECV_TRAFFIC(:,i,t),i=1,nproc)
         write(log_io,9002) '------','--------','------','--------'
         sum1s = sum(SEND_TRAFFIC(1,:,t))
         sum2s = sum(SEND_TRAFFIC(2,:,t))
         sum1r = sum(RECV_TRAFFIC(1,:,t))
         sum2r = sum(RECV_TRAFFIC(2,:,t))
         write(log_io,9001) jp_bignum,'>', sum1s, sum2s, sum1r, sum2r

         PER_TSLOT(1,t) = sum1s

         if (LD_SORT) then
            TIME_SLOT_DATALEN(myproc,t) = sum1r
            TIME_SLOT_NOBS(myproc,t)    = sum2r
         endif
      enddo

      CMA_TOTAL_LEN(2)  = sum(RECV_TRAFFIC(1,:,:))
      CMA_TOTAL_NOBS(2) = sum(RECV_TRAFFIC(2,:,:))

      write(log_io,*)
      write(log_io,*) 
     $     'CMA_TRAFFIC_INFO: Length of the new CMA-array = ',
     $     CMA_TOTAL_LEN(2)
      write(log_io,*) 
     $     '                   New number of observations = ',
     $     CMA_TOTAL_NOBS(2)

c9000 format(1x,a7,1x,     10x,a7,7x,     10x,a)
 9000 format(1x,a7,1x,7x,i4,1x,a5,7x,5x,i4,1x,a)
 9002 format(1x,7x,1x,2(a12,a12))
 9001 format((1x,i7,a1,2(i12,i12)))

      new_cmalength = CMA_TOTAL_LEN(2)
      new_cmanobs   = CMA_TOTAL_NOBS(2)

c-----------------------------------------------------------------------

      error = .FALSE.

c-----------------------------------------------------------------------
c**   Check that the total length before and after agree
c     Check that the total # of obs. before and after agree

      cross_check(1) = cmalength
      cross_check(2) = new_cmalength
      cross_check(3) = cmanobs
      cross_check(4) = new_cmanobs

      CALL global('SUM',log_io, cross_check, size(cross_check), -1)

      if (cross_check(1) /= cross_check(2)) then
         write(log_io,*)
     $        '*** Error in CMA_TRAFFIC_INFO: '//
     $        'Old & new total CMA-lengths disagree'
         write(log_io,*)
     $        'Old (global/local)=',cross_check(1),cmalength
         write(log_io,*)
     $        'New (global/local)=',cross_check(2),new_cmalength
         error = .TRUE.
      endif

      if (cross_check(3) /= cross_check(4)) then
         write(log_io,*)
     $        '*** Error in CMA_TRAFFIC_INFO: '//
     $        'Old & new total # of observations disagree'
         write(log_io,*)
     $        'Old (global/local)=',cross_check(3),cmanobs
         write(log_io,*)
     $        'New (global/local)=',cross_check(4),new_cmanobs
         error = .TRUE.
      endif

c-----------------------------------------------------------------------
c**   Matchup specific cross-check
c     "update_count" has been calculated previously at "obs_matchup"
c     by searching certain entries from "obs_Ecma"-table.
c     This count must agree with the "new_cmanobs" or otherwise
c     things will go wrong later on

      if (RUN_TYPE == 3) then
         if (new_cmanobs /= update_count) then
            write(log_io,*)'*** Error in CMA_TRAFFIC_INFO: '//
     $           'Cross-check failed'
            write(log_io,*)'# of obs. after shuffle not equal to the '//
     $           'value calculated elsewhere'
            write(log_io,*)'new_cmanobs  = ',new_cmanobs
            write(log_io,*)'update_count = ',update_count
            error = .TRUE.
         endif
      endif

c-----------------------------------------------------------------------

      if (error) CALL endrun

      END SUBROUTINE cma_traffic_info
