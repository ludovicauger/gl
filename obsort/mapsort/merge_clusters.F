      SUBROUTINE merge_clusters(
     $     along_what,
     $     log_io, key, np, proc_pos,
     $     obs, break_even, 
     $     nobs)


      USE PARCONST , ONLY : TEN_THOUSAND
      USE YOMSTDIN , ONLY : PRINT_NFIRST_OBS, CLUSTER_TOL
      USE YOMKEYS  , ONLY : JP_KEY_LAT,JP_KEY_LON,JP_KEY_SEQNO

      implicit none

      character*(*), intent(in) :: along_what
      integer, intent(in)       :: log_io, key, np, proc_pos
      integer, intent(inout)    :: obs(:,:)
      integer, intent(inout)    :: break_even(np)
      integer, intent(inout)    :: nobs(np)
! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "print_obs.h"
      END INTERFACE

      integer tolerance
      integer i, k, k1, k2, refval, nobs_moved
      integer owner_proc, dest_proc, proc_info

      integer dim1_obs, number_of_obs, to_print
      integer kk1
      character*11 title(size(obs, dim=1))

      title(:) = ' '
      title(jp_key_lat)   = '   Latitude'
      title(jp_key_lon)   = '  Longitude'
      title(jp_key_seqno) = ' Sequence #'
      if (proc_pos > 0) then
         title(proc_pos)  = 'Owner+Dest.'
      endif
      dim1_obs = size(obs, dim=1)

      tolerance = CLUSTER_TOL

#ifndef FUJITSU
      write(log_io,'(1x,a,i2,a,i4)')
     $     'MERGE_CLUSTERS: Key=',key,
     $     '; along the '//along_what//'s; NPROCs=',np
      write(log_io,*)'  Cluster tolerance (CLUSTER_TOL) : ',tolerance
      write(log_io,*)'  Length of the internal OBS-table=',
     $     size(obs,dim=2)
#endif

      if (size(obs,dim=2) <= 1) return

#ifndef FUJITSU
      write(log_io,*)'  Input  break_even -pointers to the OBS-table:'
      do i=1,np
         write(log_io,*) 
     $        '  Box#',i,' : ',break_even(i),'. No. of obs: ',nobs(i)
      enddo
#endif

      OUTER_LOOP: do i=1,np-1
         k1 = break_even(i)
         k2 = break_even(i+1)

         if (k2 == k1) cycle OUTER_LOOP

#ifdef DEBUG
         number_of_obs = k2 - k1 + 1
         to_print      = max(1,min(5,number_of_obs))
         if (PRINT_NFIRST_OBS >= 0) then
            to_print   = min(PRINT_NFIRST_OBS,to_print)
         endif
         CALL print_obs(
     $        log_io, to_print,
     $        'MERGE_CLUSTERS(debug): Before move (a sample only)',
     $        obs(:,k1:k2), dim1_obs, number_of_obs,
     $        title)
#endif

         refval = obs(key, k1)
#ifndef FUJITSU
         write(log_io,'(1x,a,i4,a,i12,a)')
     $        '  Reference position ('//along_what//') for box#',
     $        i,' is ',refval,' microdegrees'
#endif

         LOOP: do k=k1+1,k2
            if (abs(obs(key, k) - refval) >= tolerance) exit LOOP
            k1 = k
         enddo LOOP

         nobs_moved = max(0,min(k1 - break_even(i),nobs(i+1)))

         if (nobs_moved > 0) then

#ifndef FUJITSU
            write(log_io,*) 
     $           nobs_moved,' obs. moved from the box#',i+1,
     $           ' back to box#',i
#endif

            if (proc_pos > 0) then
               proc_info  = obs(proc_pos, break_even(i))
               dest_proc  = mod(proc_info, ten_thousand)
               write(log_io,*) 
     $              'Destination processor id enforced to be ',
     $              dest_proc
               do k=break_even(i) + 1,k1
                  proc_info  = obs(proc_pos, k)
                  owner_proc = proc_info/ten_thousand
                  proc_info  = owner_proc * ten_thousand + dest_proc
                  obs(proc_pos, k) = proc_info
               enddo
            endif

            kk1 = min(k1 + 1,break_even(i+1))
            number_of_obs = kk1 - break_even(i) + 1
            to_print      = number_of_obs
            if (PRINT_NFIRST_OBS >= 0) then
               to_print   = min(PRINT_NFIRST_OBS,to_print)
            endif
            CALL print_obs(
     $          log_io, to_print,
     $          'MERGE_CLUSTERS: After move (pivot + moved obs. + 1)',
     $          obs(:,break_even(i):kk1), dim1_obs, number_of_obs,
     $          title)

            break_even(i) = k1
            nobs(i)   = nobs(i)   + nobs_moved
            nobs(i+1) = nobs(i+1) - nobs_moved

         endif

      enddo OUTER_LOOP

#ifndef FUJITSU
c     write(log_io,*)'  ---------------------------------------------'
      write(log_io,*)'  Output break_even -pointers to the OBS-table:'
      do i=1,np
         write(log_io,*) 
     $        '  Box#',i,' : ',break_even(i),'. No. of obs: ',nobs(i)
      enddo
      write(log_io,*)
#endif

      END SUBROUTINE merge_clusters


