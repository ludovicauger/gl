      SUBROUTINE obs_matchup(
     $     log_io,
     $     cmanobs,
     $     obs, dim1_obs, k_obs, max_number_of_obs,
     $     obs_Ecma, dim1_obs_Ecma, Ecmanobs)


      USE YOMSTDIN , ONLY : DUPLICATE_CHECK,PRINT_NFIRST_OBS,
     &            UPDATE_COUNT
      USE YOMKEYS  , ONLY : JP_KEY_PTR,JP_KEY_LEN,JP_KEY_SEQNO,
     &            JP_KEY_OWNER_PROC,JP_KEY_DEST_PROC
      USE YOMPARALLEL, ONLY : MYPROC

      implicit none

      integer, intent(in)    :: log_io, cmanobs
      integer, intent(in)    :: dim1_obs, k_obs, max_number_of_obs
      integer, intent(inout) :: obs(dim1_obs,max_number_of_obs)
      integer, intent(in)    ::          dim1_obs_Ecma, Ecmanobs
      integer, intent(inout) :: obs_Ecma(dim1_obs_Ecma, Ecmanobs)
      
! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "endrun.h"
#include "print_obs.h"
#include "check_duplicates.h"
      END INTERFACE

      INTERFACE GLOBAL
#include "int_global.h"
      END INTERFACE

      INTERFACE KEYSORT
#include "int_keysort.h"
      END INTERFACE

      INTERFACE KEYSEARCH
#include "int_keysearch.h"
      END INTERFACE

      INTERFACE COLLECT
#include "int_collect.h"
      END INTERFACE

      integer k, kk, location, obs_seqno, number_of_obs, key
      integer k_obs_local
c      integer global_update_count(1)
      logical CCMA_duplicates, ECMA_duplicates
      character(len=11) title(dim1_obs)

c-----------------------------------------------------------------------
c**   Fill title bars

      title(jp_key_seqno)      = ' Sequence #'
      title(jp_key_ptr)        = 'CMA-pointer'
      title(jp_key_len)        = 'Report len.'
      title(jp_key_owner_proc) = '  Owner PE#'
      title(jp_key_dest_proc)  = 'Destin. PE#'

c-----------------------------------------------------------------------
c**   The message passing phase#1: Combine the local OBS-tables (CCMA)

      number_of_obs = cmanobs
      write(log_io,*)'OBS_MATCHUP: number_of_obs[in]=',number_of_obs
c--      CALL FLUSH(log_io)

c--   Obsolete since 3-May-1996
c      CALL comm_obs_table(log_io,
c     $     obs, dim1_obs, k_obs, max_number_of_obs,
c     $     number_of_obs)

      CALL collect(log_io, 
     $     obs, dim1_obs, max_number_of_obs,
     $     k_obs, number_of_obs,
     $     -1)

      write(log_io,*)'OBS_MATCHUP: number_of_obs[out]=',number_of_obs
      CALL print_obs(log_io, PRINT_NFIRST_OBS,
     $     'Global CCMA after the 1st GLOBAL COLLECT',
     $     obs, dim1_obs, number_of_obs,
     $     title)
c--      CALL FLUSH(log_io)

      if (number_of_obs /= max_number_of_obs) then
         write(log_io,*)
     $"*** Error in OBS_MATCHUP: # of obs. & max. # of obs. don't agree"
         write(log_io,*)"     # of obs. =",number_of_obs
         write(log_io,*)"max. # of obs. =",max_number_of_obs
         call endrun
      endif

c-----------------------------------------------------------------------
c**   Sort OBS-table (ECMA) with respect to obs. sequence number

      write(log_io,*)'OBS_MATCHUP: Start ECMA-sort(key=jp_key_seqno)'
c--      CALL FLUSH(log_io)

      key = jp_key_seqno
      CALL keysort(log_io, key, obs_Ecma, dim1_obs_Ecma, Ecmanobs)

      write(log_io,*)'OBS_MATCHUP: End ECMA-sort(key=jp_key_seqno)'
      CALL print_obs(log_io, PRINT_NFIRST_OBS,
     $     'Local ECMA-table after sort',
     $     obs_Ecma, dim1_obs_Ecma, Ecmanobs,
     $     title(1:dim1_obs_Ecma))
c--      CALL FLUSH(log_io)

c-----------------------------------------------------------------------
c**   Check duplicates if requested
c
      
      if (DUPLICATE_CHECK) then
c--   Check over the GLOBAL CCMA
         key = jp_key_seqno
         CALL check_duplicates(log_io,
     $        'OBS_MATCHUP/CCMA', key,
     $        obs, dim1_obs, max_number_of_obs,
     $        CCMA_duplicates)

c--   Check over the LOCAL ECMA (a weak test, but gives some advice ...)
         key = jp_key_seqno
         CALL check_duplicates(log_io,
     $        'OBS_MATCHUP/ECMA [local]', key,
     $        obs_Ecma, dim1_obs_Ecma, Ecmanobs,
     $        ECMA_duplicates)

         if (CCMA_duplicates .or. ECMA_duplicates) CALL endrun
      endif

c-----------------------------------------------------------------------
c**   Find out which and how many local ECMA-observations need to be
c     updated

      write(log_io,*)'OBS_MATCHUP: Start location search ...'
c--      CALL FLUSH(log_io)

      kk = 0
      do k=1,max_number_of_obs
         obs_seqno = obs(jp_key_seqno, k)

         CALL keysearch(log_io, obs_seqno, jp_key_seqno,
     $        obs_Ecma, dim1_obs_Ecma, Ecmanobs,
     $        location)

         if (location > 0) then
            kk = kk + 1
            obs(:,kk) = obs(:,k)
            obs(jp_key_dest_proc, kk) = myproc
         endif
      enddo

      update_count = kk 

      write(log_io,*)
     $     'OBS_MATCHUP: End of location search: update_count =',
     $     update_count
c     $     ,COUNT(obs(jp_key_dest_proc, :) == myproc)
c      CALL FLUSH(log_io)

c-----------------------------------------------------------------------
c**   [Tracing an error] Check that sum of local 'update_count':s 
c     equals to max_number_of_obs

c      global_update_count(1) = update_count
c      CALL global('SUM',log_io, global_update_count, -1)
c      if (global_update_count(1) /= max_number_of_obs) then
c         write(log_io,*)'*** Error in OBS_MATCHUP: Global update count'
c         write(log_io,*)'Should be = ',max_number_of_obs
c         write(log_io,*)'       is = ',global_update_count(1)
c         CALL print_obs(log_io, -1,
c     $        'Local ECMA-table after an error',
c     $        obs_Ecma, dim1_obs_Ecma, Ecmanobs)
c         CALL print_obs(log_io, -1,
c     $        'Global CCMA after an error',
c     $        obs, dim1_obs, max_number_of_obs)
c         CALL endrun
c      endif

c-----------------------------------------------------------------------
c**   The message passing phase#2: Combine the updated OBS-tables (CCMA)

      k_obs_local = 0
      number_of_obs = update_count
      write(log_io,*)'OBS_MATCHUP: number_of_obs[in]=',number_of_obs
c--      CALL FLUSH(log_io)

c--   Obsolete since 3-May-1996
c      CALL comm_obs_table(log_io,
c     $     obs, dim1_obs, k_obs_local, max_number_of_obs,
c     $     number_of_obs)

      CALL collect(log_io, 
     $     obs, dim1_obs, max_number_of_obs,
     $     k_obs_local, number_of_obs,
     $     -1)

      write(log_io,*)'OBS_MATCHUP: number_of_obs[out]=',number_of_obs
      CALL print_obs(log_io, PRINT_NFIRST_OBS,
     $     'Global CCMA after the 2nd GLOBAL COLLECT',
     $     obs, dim1_obs, number_of_obs,
     $     title)
c--      CALL FLUSH(log_io)

      if (number_of_obs /= max_number_of_obs) then
         write(log_io,*)
     $"*** Error in OBS_MATCHUP: # of obs. & max. # of obs. don't agree"
         write(log_io,*)"     # of obs. =",number_of_obs
         write(log_io,*)"max. # of obs. =",max_number_of_obs
         call endrun
      endif

c-----------------------------------------------------------------------
c**   Sort OBS-table (CCMA) with respect to "jp_key_seqno" to get
c     consistent results from run to run with the same "nproc"
c

      write(log_io,*)
     $     'OBS_MATCHUP: Start CCMA-sort(key=jp_key_seqno)'
c--      CALL FLUSH(log_io)

      key = jp_key_seqno
      CALL keysort(log_io, key, obs, dim1_obs, max_number_of_obs)

      write(log_io,*)
     $     'OBS_MATCHUP: End CCMA-sort(key=jp_key_seqno)'
      CALL print_obs(log_io, PRINT_NFIRST_OBS,
     $     'Global CCMA after seqno sort',
     $     obs, dim1_obs, number_of_obs,
     $     title)
c--      CALL FLUSH(log_io)

      END SUBROUTINE obs_matchup


