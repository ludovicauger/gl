      SUBROUTINE cma_traffic_info(
     $     log_io,
     $     LD_SORT,
     $     obs, dim1_obs, max_number_of_obs,
     $     cmalength, cmanobs,
     $     CMA_INPUT_ARRAY, CMA_INPUT_PTR,
     $     SEND_TRAFFIC, RECV_TRAFFIC,
     $     new_cmalength, new_cmanobs,
     $     no_external_traffic)



      USE PARCONST , ONLY : TEN_THOUSAND,JP_BIGNUM
      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,COLLECT_NODE,LBARRIER
      USE YOMSTDIN , ONLY : NULOUT   ,RUN_TYPE ,NUM_TIME_SLOTS,
     &            CMA_TOTAL_LEN,CMA_TOTAL_NOBS,TSCALE   ,UPDATE_COUNT
      USE YOMKEYS  , ONLY : JP_KEY_PTR,JP_KEY_LEN,JP_KEY_SEQNO,
     &            JP_KEY_PROC,JP_KEY_OWNER_PROC,JP_KEY_TIME,
     &            JP_KEY_DEST_PROC,JP_KEY_J
      USE YOMPER   , ONLY : PER_TSLOT,TIME_SLOT_DATALEN,TIME_SLOT_NOBS
      USE YOMCMHDR , ONLY : NCMRLN


      implicit none


      integer, intent(in)    :: log_io
      logical, intent(in)    :: LD_SORT
      integer, intent(in)    ::     dim1_obs, max_number_of_obs
      integer, intent(inout) :: obs(dim1_obs, max_number_of_obs)
      integer, intent(in)    :: cmalength, cmanobs

      REAL, intent(in)       :: CMA_INPUT_ARRAY(:)
      INTEGER, intent(in)    :: CMA_INPUT_PTR(cmanobs)

      integer, intent(out)   :: SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
      integer, intent(out)   :: RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)

      integer, intent(out)   :: new_cmalength, new_cmanobs
      logical, intent(out)   :: no_external_traffic
! === END OF INTERFACE BLOCK ===



      INTERFACE
#include "setup_comm_data.h"
#include "endrun.h"
      END INTERFACE
      
      INTERFACE GLOBAL
#include "int_global.h"
      END INTERFACE

      integer i, j, k, t
      integer owner_proc, dest_proc, i_ptrcma
      integer msgtag, error_code, report_len
      integer recv_count, recv_from, recv_tag
      integer sum1s, sum2s
      integer sum1r, sum2r

      integer nproc_even, mypair
      integer datatype
      parameter (datatype = 1)

      logical error

c**   Automatic arrays
      integer opponent(nproc)
      integer msg(2 * NUM_TIME_SLOTS)
      character*1 marker(nproc)
      integer cross_check(4)

c-----------------------------------------------------------------------

      if (myproc == 1) write(NULOUT,*)'=== CMA_TRAFFIC_INFO ==='

      if (LD_SORT) then

         SEND_TRAFFIC(:,:,:) = 0

         if (COLLECT_NODE > 0) then
            write(log_io,*)
     $      'CMA_TRAFFIC_INFO: All data is collected into the node#',
     $           COLLECT_NODE
            LBARRIER = .TRUE.
         endif

         do k=1,max_number_of_obs
            owner_proc = obs(jp_key_proc,k)/ten_thousand
            dest_proc  = mod(obs(jp_key_proc,k),ten_thousand)
            t          = mod(obs(jp_key_time,k),TSCALE)

            if (COLLECT_NODE > 0) dest_proc = COLLECT_NODE
            
            if (owner_proc == myproc) then
               j = obs(jp_key_j, k)
               i_ptrcma = CMA_INPUT_PTR(j)
               report_len = CMA_INPUT_ARRAY(i_ptrcma + NCMRLN)
               SEND_TRAFFIC(1,dest_proc,t) = 
     $              SEND_TRAFFIC(1,dest_proc,t) + report_len
               SEND_TRAFFIC(2,dest_proc,t) = 
     $              SEND_TRAFFIC(2,dest_proc,t) + 1

c**   Overwrite effectively the locations at "jp_key_lat" & "jp_key_lon"
c     by "i_ptrcma" & "report_len" to improve the cache performance
c     in routine "cma_copy_buffer"
               
               obs(jp_key_ptr,k) = i_ptrcma
               obs(jp_key_len,k) = report_len
            else
               obs(jp_key_ptr,k) = -1
               obs(jp_key_len,k) = -1
            endif

c**   Store TIMESLOT-info effectively in "jp_key_seqno" by shifting
c     the sequence number by TSCALE

            obs(jp_key_seqno, k) = obs(jp_key_seqno, k) * TSCALE + t

c**   Overwrite effectively the locations at "jp_key_proc" & "jp_key_time"
c     (aliased to "jp_key_owner_proc" & "jp_key_dest_proc" in init_common())
c     by "owner_proc" & "dest_proc" to improve the cache performance
c     in routine "cma_copy_buffer"

            obs(jp_key_owner_proc,k) = owner_proc
            obs(jp_key_dest_proc ,k) = dest_proc
         enddo

c**   Don't forget to re-assign a new value for "jp_key_time" since it now
c     refers to "jp_key_seqno"

         jp_key_time = jp_key_seqno

         RECV_TRAFFIC(:,:,:)      = 0
         RECV_TRAFFIC(:,myproc,:) = SEND_TRAFFIC(:,myproc,:)

c-----------------------------------------------------------------------
c**   Setup tournament table

         nproc_even = ((nproc+1)/2) * 2
         CALL setup_comm_data(log_io, 
     $        nproc_even, myproc, nproc, opponent)

c-----------------------------------------------------------------------
c***  Send/recv the TRAFFIC-messages
c     Use the tournament table approach to select the opponent-pairs

         msgtag   = 10 000

         do k=1,nproc_even-1
            mypair = opponent(k)
            if (mypair > nproc) cycle ! do k=1,nproc_even-1
            
            i = mypair
            msg = reshape(SEND_TRAFFIC(:,i,:),shape(msg))
            CALL mpe_send(msg, 2 * NUM_TIME_SLOTS,
     $           datatype,
     $           i, msgtag,
     $           0, 0, 0,
     $           error_code)
            
            CALL mpe_recv(msg, 2 * NUM_TIME_SLOTS,
     $           datatype,
     $           i, msgtag,
     $           0, 0, 0,
     $           recv_count, recv_from, recv_tag,
     $           error_code)
            RECV_TRAFFIC(:,i,:) = 
     $           reshape(msg, shape(RECV_TRAFFIC(:,i,:)))
         enddo

         PER_TSLOT(1,:) = 0

c-----------------------------------------------------------------------

      else ! LD_SORT == .FALSE. i.e. this is a "matchup"-run

         SEND_TRAFFIC(:,:,:) = 0
         RECV_TRAFFIC(:,:,:) = 0

         t = 1
         write(log_io,*)'CMA_TRAFFIC_INFO: max_number_of_obs=',
     $        max_number_of_obs
         do k=1,max_number_of_obs
            owner_proc = obs(jp_key_owner_proc,k)
            dest_proc  = obs(jp_key_dest_proc,k)
            report_len = obs(jp_key_len,k)

            if (owner_proc == myproc) then
               SEND_TRAFFIC(1,dest_proc,t) = 
     $              SEND_TRAFFIC(1,dest_proc,t) + report_len
               SEND_TRAFFIC(2,dest_proc,t) = 
     $              SEND_TRAFFIC(2,dest_proc,t) + 1
            endif

            if (dest_proc == myproc) then
               RECV_TRAFFIC(1,owner_proc,t) =
     $              RECV_TRAFFIC(1,owner_proc,t) + report_len
               RECV_TRAFFIC(2,owner_proc,t) = 
     $              RECV_TRAFFIC(2,owner_proc,t) + 1
            endif
         enddo

         PER_TSLOT(2,t) = max_number_of_obs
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
         TIME_SLOT_DATALEN(t) = sum1r
         TIME_SLOT_NOBS(t)    = sum2r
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
c**   Check for external traffic

      no_external_traffic = (
     $     (cmalength == new_cmalength) .and.
     $     (cmanobs   == new_cmanobs))

      if (no_external_traffic) then
c...  Now there's at least chance for no traffic !

         TIME_LOOP: do t=1,NUM_TIME_SLOTS
            PROC_LOOP: do k=1,nproc
               if (k == myproc) cycle PROC_LOOP
               if ( SEND_TRAFFIC(1,k,t) > 0 .or. 
     $              RECV_TRAFFIC(1,k,t) > 0 ) then
                  no_external_traffic = .FALSE.
                  exit TIME_LOOP
               endif
            enddo PROC_LOOP
         enddo TIME_LOOP

      endif

      if (no_external_traffic) then
         write(log_io,'(1x,a)')
     $   'CMA_TRAFFIC_INFO: There is no traffic between processors '//
     $   'since all data is local'
      endif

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
