      SUBROUTINE vcma_traffic_info(
     $     log_io,
     $     obs, dim1_obs, max_number_of_obs,
     $     cmalength, cmanobs,
     $     SEND_TRAFFIC, RECV_TRAFFIC,
     $     new_cmalength, new_cmanobs)

      USE PARCONST , ONLY : JP_BIGNUM
      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,COLLECT_NODE
      USE YOMSTDIN , ONLY : NULOUT   ,NUM_TIME_SLOTS,
     &            CMA_TOTAL_LEN,CMA_TOTAL_NOBS,TSCALE
      USE YOMKEYS  , ONLY : JP_KEY_LEN,JP_KEY_SEQNO,
     &            JP_KEY_OWNER_PROC,JP_KEY_TIME,
     &            JP_KEY_DEST_PROC
      USE YOMPER   , ONLY : PER_TSLOT,TIME_SLOT_DATALEN,TIME_SLOT_NOBS
      USE YOMCMHDR , ONLY : NCMRLN
      USE yomvirt  , ONLY : myrrpe, nrrpes, vnproc, nrridx

      implicit none

      integer, intent(in)    :: log_io
      integer, intent(in)    ::     dim1_obs, max_number_of_obs
      integer, intent(inout) :: obs(dim1_obs, max_number_of_obs)
      integer, intent(in)    :: cmalength, cmanobs

      integer, intent(out)   :: 
     $     SEND_TRAFFIC(2,vnproc,NUM_TIME_SLOTS)
      integer, intent(out)   :: 
     $     RECV_TRAFFIC(2, nproc,nrrpes,NUM_TIME_SLOTS)

      integer, intent(out)   :: new_cmalength, new_cmanobs
! === END OF INTERFACE BLOCK ===

      INTERFACE SETPARAM_OBSORT
#include "bool_setparam_obsort.h"
      END INTERFACE

      INTERFACE GLOBAL
#include "int_global.h"
      END INTERFACE

      integer i, j, k, t, mype, idx, iret
      integer owner_proc, dest_proc
      integer msgtag, error_code, report_len
      integer recv_count, recv_from, recv_tag
      integer sum1s, sum2s
      integer sum1r, sum2r

      integer zeros(2)

      logical error

c**   Automatic arrays
      character(len=1) marker(vnproc)
      integer cross_check(4)

#include "physproc.h"

c-----------------------------------------------------------------------

      if (myproc == 1) write(NULOUT,*)'=== VCMA_TRAFFIC_INFO ==='

      SEND_TRAFFIC(:,:,:) = 0
      RECV_TRAFFIC(:,:,:,:) = 0

      if (COLLECT_NODE > 0) then
         write(log_io,*)
     $        'VCMA_TRAFFIC_INFO: All data is collected into the node#',
     $        COLLECT_NODE
         CALL setparam_obsort(log_io,'LBARRIER',.TRUE.,iret)
      endif

      do k=1,max_number_of_obs
         owner_proc = obs(jp_key_owner_proc,k)
         dest_proc  = obs(jp_key_dest_proc ,k)
         t          = mod(obs(jp_key_time,k),TSCALE)

         if (COLLECT_NODE > 0) dest_proc = COLLECT_NODE
            
         if (owner_proc == myproc) then
            report_len = obs(jp_key_len,k)
            SEND_TRAFFIC(1,dest_proc,t) = 
     $      SEND_TRAFFIC(1,dest_proc,t) + report_len
            SEND_TRAFFIC(2,dest_proc,t) = 
     $      SEND_TRAFFIC(2,dest_proc,t) + 1
         endif

         if (physproc(dest_proc) == myproc) then
            report_len = obs(jp_key_len,k)
            idx = nrridx(dest_proc)
            RECV_TRAFFIC(1,owner_proc,idx,t) = 
     $      RECV_TRAFFIC(1,owner_proc,idx,t) + report_len
            RECV_TRAFFIC(2,owner_proc,idx,t) = 
     $      RECV_TRAFFIC(2,owner_proc,idx,t) + 1
         endif
      enddo

c-----------------------------------------------------------------------

      marker(:)=' '
      do j=1,nrrpes
         mype = myrrpe(j)
         marker(mype) = '*'
      enddo

      zeros(:) = 0

      do t=1,NUM_TIME_SLOTS
         write(log_io,'(/,1x,a,i4,a,i5)') 
     $        'VCMA_TRAFFIC_INFO: Timeslot#',t,' : Physical-PE#',myproc

         PER_TSLOT(1,t) = 0
         TIME_SLOT_DATALEN(:,t) = 0
         TIME_SLOT_NOBS(:,t)    = 0

         do j=1,nrrpes
            mype = myrrpe(j)
            idx = nrridx(mype)

            if (mype <= nproc) then
              write(log_io,9000) ' Proc#',mype,'sends',mype,'receives'
            else
              write(log_io,9000) 'vProc#',jp_bignum,' ',mype,'receives'
            endif
            write(log_io,9002) 'Length','# of obs','Length','# of obs'
            write(log_io,9002) '------','--------','------','--------'

            if (mype <= nproc) then
               write(log_io,9001) 
     $              (i,marker(i),SEND_TRAFFIC(:,i,t),
     $                           RECV_TRAFFIC(:,i,idx,t),
     $               i=1,nproc)
               if (vnproc > nproc) then
                  write(log_io,9001) 
     $              (i,marker(i),SEND_TRAFFIC(:,i,t),
     $                           ZEROS(:),
     $               i=nproc+1,vnproc)
               endif
               write(log_io,9002) 
     $                         '------','--------','------','--------'
               sum1s = sum(SEND_TRAFFIC(1,:,t))
               sum2s = sum(SEND_TRAFFIC(2,:,t))
               sum1r = sum(RECV_TRAFFIC(1,:,idx,t))
               sum2r = sum(RECV_TRAFFIC(2,:,idx,t))
            else
               write(log_io,9001) 
     $              (i,marker(i),ZEROS(:),
     $                           RECV_TRAFFIC(:,i,idx,t),i=1,nproc)
               write(log_io,9002) 
     $                         '------','--------','------','--------'
               sum1s = 0
               sum2s = 0
               sum1r = sum(RECV_TRAFFIC(1,:,idx,t))
               sum2r = sum(RECV_TRAFFIC(2,:,idx,t))
            endif
            write(log_io,9001) jp_bignum,'>', sum1s, sum2s, sum1r, sum2r

            PER_TSLOT(1,t) = PER_TSLOT(1,t) + sum1s

            TIME_SLOT_DATALEN(mype,t) = sum1r
            TIME_SLOT_NOBS   (mype,t) = sum2r
         enddo
      enddo

c      write(log_io,*)'SEND_TRAFFIC(1,:,:)=',
c     $     SEND_TRAFFIC(1,:,:)

      CMA_TOTAL_LEN(2)  = sum(RECV_TRAFFIC(1,:,:,:))
      CMA_TOTAL_NOBS(2) = sum(RECV_TRAFFIC(2,:,:,:))

      write(log_io,*)
      write(log_io,*) 
     $     'VCMA_TRAFFIC_INFO: Length of the new CMA-array = ',
     $     CMA_TOTAL_LEN(2)
      write(log_io,*) 
     $     '                    New number of observations = ',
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
     $        '*** Error in VCMA_TRAFFIC_INFO: '//
     $        'Old & new total CMA-lengths disagree'
         write(log_io,*)
     $        'Old (global/local)=',cross_check(1),cmalength
         write(log_io,*)
     $        'New (global/local)=',cross_check(2),new_cmalength
         error = .TRUE.
      endif

      if (cross_check(3) /= cross_check(4)) then
         write(log_io,*)
     $        '*** Error in VCMA_TRAFFIC_INFO: '//
     $        'Old & new total # of observations disagree'
         write(log_io,*)
     $        'Old (global/local)=',cross_check(3),cmanobs
         write(log_io,*)
     $        'New (global/local)=',cross_check(4),new_cmanobs
         error = .TRUE.
      endif

c-----------------------------------------------------------------------

      if (error) CALL endrun

      END SUBROUTINE vcma_traffic_info
