      SUBROUTINE vmatchup_traffic_info(
     $     log_io,
     $     obs_vcma, obs_cma,
     $     dim1_obs, max_number_of_obs,
     $     cmalength, cmanobs,
     $     SEND_TRAFFIC, RECV_TRAFFIC,
     $     new_cmalength, new_cmanobs)

      USE PARCONST , ONLY : JP_BIGNUM
      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,COLLECT_NODE
      USE YOMSTDIN , ONLY : NULOUT, CMA_TOTAL_LEN,CMA_TOTAL_NOBS
      USE YOMKEYS  , ONLY : JP_KEY_LEN,JP_KEY_SEQNO,
     &            JP_KEY_OWNER_PROC, JP_KEY_DEST_PROC

      implicit none

      integer, intent(in)    :: log_io
      integer, intent(in)    ::     dim1_obs, max_number_of_obs
      integer, intent(in)    :: obs_vcma(dim1_obs, max_number_of_obs)
      integer, intent(in)    :: obs_cma (dim1_obs, max_number_of_obs)
      integer, intent(in)    :: cmalength, cmanobs

      integer, intent(out)   :: SEND_TRAFFIC(2,nproc)
      integer, intent(out)   :: RECV_TRAFFIC(2,nproc)

      integer, intent(out)   :: new_cmalength, new_cmanobs
! === END OF INTERFACE BLOCK ===

      INTERFACE SETPARAM_OBSORT
#include "bool_setparam_obsort.h"
      END INTERFACE

      INTERFACE GLOBAL
#include "int_global.h"
      END INTERFACE

      integer i, j, k, iret
      integer owner_proc, dest_proc
      integer error_code, report_len
      integer sum1s, sum2s
      integer sum1r, sum2r

      logical error

c**   Automatic arrays
      character(len=1) marker(nproc)
      integer cross_check(4)

c-----------------------------------------------------------------------

      if (myproc == 1) write(NULOUT,*)'=== VMATCHUP_TRAFFIC_INFO ==='

      SEND_TRAFFIC(:,:) = 0
      RECV_TRAFFIC(:,:) = 0

      if (COLLECT_NODE > 0) then
         write(log_io,*)
     $   'VMATCHUP_TRAFFIC_INFO: All data is collected into the node#',
     $   COLLECT_NODE
         CALL setparam_obsort(log_io,'LBARRIER',.TRUE.,iret)
      endif

      do k=1,max_number_of_obs
         owner_proc = obs_vcma(jp_key_owner_proc,k)
         dest_proc  = obs_cma (jp_key_dest_proc ,k)

         if (COLLECT_NODE > 0) dest_proc = COLLECT_NODE
            
         if (owner_proc == myproc) then
            report_len = obs_vcma(jp_key_len,k)
            SEND_TRAFFIC(1,dest_proc) = 
     $      SEND_TRAFFIC(1,dest_proc) + report_len
            SEND_TRAFFIC(2,dest_proc) = 
     $      SEND_TRAFFIC(2,dest_proc) + 1
         endif

         if (dest_proc == myproc) then
            report_len = obs_cma(jp_key_len,k)
            RECV_TRAFFIC(1,owner_proc) = 
     $      RECV_TRAFFIC(1,owner_proc) + report_len
            RECV_TRAFFIC(2,owner_proc) = 
     $      RECV_TRAFFIC(2,owner_proc) + 1
         endif
      enddo

c-----------------------------------------------------------------------

      marker(:)=' '
      marker(myproc) = '*'

      write(log_io,'(/,1x,a,i5)') 'VMATCHUP_TRAFFIC_INFO: PE#',myproc

      write(log_io,9000) 'Proc#',myproc,'sends',myproc,'receives'
      write(log_io,9002) 'Length','# of obs','Length','# of obs'
      write(log_io,9002) '------','--------','------','--------'
      write(log_io,9001) 
     $     (i,marker(i),SEND_TRAFFIC(:,i),RECV_TRAFFIC(:,i),i=1,nproc)
      write(log_io,9002) '------','--------','------','--------'
      sum1s = sum(SEND_TRAFFIC(1,:))
      sum2s = sum(SEND_TRAFFIC(2,:))
      sum1r = sum(RECV_TRAFFIC(1,:))
      sum2r = sum(RECV_TRAFFIC(2,:))
      write(log_io,9001) jp_bignum,'>', sum1s, sum2s, sum1r, sum2r

      CMA_TOTAL_LEN(2)  = sum(RECV_TRAFFIC(1,:))
      CMA_TOTAL_NOBS(2) = sum(RECV_TRAFFIC(2,:))

      write(log_io,*)
      write(log_io,*) 
     $     'VMATCHUP_TRAFFIC_INFO: Length of the new CMA-array = ',
     $     CMA_TOTAL_LEN(2)
      write(log_io,*) 
     $     '                        New number of observations = ',
     $     CMA_TOTAL_NOBS(2)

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
     $        '*** Error in VMATCHUP_TRAFFIC_INFO: '//
     $        'Old & new total CMA-lengths disagree'
         write(log_io,*)
     $        'Old (global/local)=',cross_check(1),cmalength
         write(log_io,*)
     $        'New (global/local)=',cross_check(2),new_cmalength
         error = .TRUE.
      endif

      if (cross_check(3) /= cross_check(4)) then
         write(log_io,*)
     $        '*** Error in VMATCHUP_TRAFFIC_INFO: '//
     $        'Old & new total # of observations disagree'
         write(log_io,*)
     $        'Old (global/local)=',cross_check(3),cmanobs
         write(log_io,*)
     $        'New (global/local)=',cross_check(4),new_cmanobs
         error = .TRUE.
      endif

c-----------------------------------------------------------------------

      if (error) CALL endrun

      END SUBROUTINE vmatchup_traffic_info
