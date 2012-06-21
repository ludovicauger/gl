SUBROUTINE obs_matchup(&
     &log_io,&
     &cmanobs,&
     &obs, dim1_obs, k_obs, max_number_of_obs,&
     &obs_Ecma, dim1_obs_Ecma, Ecmanobs)


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMSTDIN , ONLY : DUPLICATE_CHECK,PRINT_NFIRST_OBS,UPDATE_COUNT
USE YOMKEYS  , ONLY : JP_KEY_PTR,JP_KEY_LEN,JP_KEY_SEQNO,&
            &JP_KEY_OWNER_PROC,JP_KEY_DEST_PROC
USE YOMPARALLEL, ONLY : MYPROC
USE ecsort   , ONLY : keysort
!USE MPL_MODULE

IMPLICIT NONE


INTEGER(KIND=JPIM), intent(in)    :: log_io, cmanobs
INTEGER(KIND=JPIM), intent(in)    :: dim1_obs, k_obs, max_number_of_obs
INTEGER(KIND=JPIM), intent(inout) :: obs(dim1_obs,max_number_of_obs)
INTEGER(KIND=JPIM), intent(in)    ::          dim1_obs_Ecma, Ecmanobs
INTEGER(KIND=JPIM), intent(inout) :: obs_Ecma(dim1_obs_Ecma, Ecmanobs)



! === END OF INTERFACE BLOCK ===
INTERFACE
#include "print_obs.h"
#include "check_duplicates.h"
END INTERFACE


INTERFACE KEYSEARCH
#include "int_keysearch.h"
END INTERFACE

INTEGER(KIND=JPIM) :: error_code
INTEGER(KIND=JPIM) :: k, kk, location, obs_seqno, number_of_obs, key
INTEGER(KIND=JPIM) :: k_obs_local
!      integer global_update_count(1)
logical CCMA_duplicates, ECMA_duplicates
character(len=11) title(dim1_obs)

!-----------------------------------------------------------------------
!**   Fill title bars

title(jp_key_seqno)      = ' Sequence #'
title(jp_key_ptr)        = 'CMA-pointer'
title(jp_key_len)        = 'Report len.'
title(jp_key_owner_proc) = '  Owner PE#'
title(jp_key_dest_proc)  = 'Destin. PE#'

!-----------------------------------------------------------------------
!**   The message passing phase#1: Combine the local OBS-tables (CCMA)

number_of_obs = cmanobs
write(log_io,*)'OBS_MATCHUP: number_of_obs[in]=',number_of_obs

!--   Obsolete since 3-May-1996
!      CALL comm_obs_table(log_io,
!     $     obs, dim1_obs, k_obs, max_number_of_obs,
!     $     number_of_obs)

if (size(obs) > 0) then
  CALL int_collect(obs(1,k_obs+1), dim1_obs * number_of_obs, &
                   obs(1,1), dim1_obs * max_number_of_obs)
  number_of_obs = max_number_of_obs
endif

write(log_io,*)'OBS_MATCHUP: number_of_obs[out]=',number_of_obs
CALL print_obs(log_io, PRINT_NFIRST_OBS,&
     &'Global CCMA after the 1st GLOBAL COLLECT',&
     &obs, dim1_obs, number_of_obs,&
     &title)

if (number_of_obs /= max_number_of_obs) then
  write(log_io,*)&
   &"*** Error in OBS_MATCHUP: # of obs. & max. # of obs. don't agree"
  write(log_io,*)"     # of obs. =",number_of_obs
  write(log_io,*)"max. # of obs. =",max_number_of_obs
  call endrun
endif

!-----------------------------------------------------------------------
!**   Sort OBS-table (ECMA) with respect to obs. sequence number

write(log_io,*)'OBS_MATCHUP: Start ECMA-sort(key=jp_key_seqno)'

key = jp_key_seqno
CALL keysort(error_code, obs_Ecma, Ecmanobs,key=key, transposed=.TRUE.)

write(log_io,*)'OBS_MATCHUP: End ECMA-sort(key=jp_key_seqno)'
CALL print_obs(log_io, PRINT_NFIRST_OBS,&
     &'Local ECMA-table after sort',&
     &obs_Ecma, dim1_obs_Ecma, Ecmanobs,&
     &title(1:dim1_obs_Ecma))

!-----------------------------------------------------------------------
!**   Check duplicates if requested


if (DUPLICATE_CHECK) then
!--   Check over the GLOBAL CCMA
  key = jp_key_seqno
  CALL check_duplicates(log_io,&
   &'OBS_MATCHUP/CCMA', key,&
   &obs, dim1_obs, max_number_of_obs,&
   &CCMA_duplicates)

!--   Check over the LOCAL ECMA (a weak test, but gives some advice ...)
  key = jp_key_seqno
  CALL check_duplicates(log_io,&
   &'OBS_MATCHUP/ECMA [local]', key,&
   &obs_Ecma, dim1_obs_Ecma, Ecmanobs,&
   &ECMA_duplicates)

  if (CCMA_duplicates .or. ECMA_duplicates) CALL endrun
endif

!-----------------------------------------------------------------------
!**   Find out which and how many local ECMA-observations need to be
!     updated

write(log_io,*)'OBS_MATCHUP: Start location search ...'

kk = 0
do k=1,max_number_of_obs
  obs_seqno = obs(jp_key_seqno, k)

  CALL keysearch(log_io, obs_seqno, jp_key_seqno,&
   &obs_Ecma, dim1_obs_Ecma, Ecmanobs,&
   &location)

  if (location > 0) then
    kk = kk + 1
    obs(:,kk) = obs(:,k)
    obs(jp_key_dest_proc, kk) = myproc
  endif
enddo

update_count = kk

write(log_io,*)&
     &'OBS_MATCHUP: End of location search: update_count =',&
     &update_count
!     $     ,COUNT(obs(jp_key_dest_proc, :) == myproc)

!-----------------------------------------------------------------------
!**   [Tracing an error] Check that sum of local 'update_count':s 
!     equals to max_number_of_obs

!      global_update_count(1) = update_count
!      CALL MPL_ALLREDUCE(global_update_count, 'SUM')
!      if (global_update_count(1) /= max_number_of_obs) then
!         write(log_io,*)'*** Error in OBS_MATCHUP: Global update count'
!         write(log_io,*)'Should be = ',max_number_of_obs
!         write(log_io,*)'       is = ',global_update_count(1)
!         CALL print_obs(log_io, -1,
!     $        'Local ECMA-table after an error',
!     $        obs_Ecma, dim1_obs_Ecma, Ecmanobs)
!         CALL print_obs(log_io, -1,
!     $        'Global CCMA after an error',
!     $        obs, dim1_obs, max_number_of_obs)
!         CALL endrun
!      endif

!-----------------------------------------------------------------------
!**   The message passing phase#2: Combine the updated OBS-tables (CCMA)

k_obs_local = 0
number_of_obs = update_count
write(log_io,*)'OBS_MATCHUP: number_of_obs[in]=',number_of_obs

if (size(obs) > 0) then
  CALL int_collect(obs(1,k_obs_local+1), dim1_obs * number_of_obs,&
                   obs(1,1), dim1_obs * max_number_of_obs)
  number_of_obs = max_number_of_obs
endif

write(log_io,*)'OBS_MATCHUP: number_of_obs[out]=',number_of_obs
CALL print_obs(log_io, PRINT_NFIRST_OBS,&
     &'Global CCMA after the 2nd GLOBAL COLLECT',&
     &obs, dim1_obs, number_of_obs,&
     &title)

if (number_of_obs /= max_number_of_obs) then
  write(log_io,*)&
   &"*** Error in OBS_MATCHUP: # of obs. & max. # of obs. don't agree"
  write(log_io,*)"     # of obs. =",number_of_obs
  write(log_io,*)"max. # of obs. =",max_number_of_obs
  call endrun
endif

!-----------------------------------------------------------------------
!**   Sort OBS-table (CCMA) with respect to "jp_key_seqno" to get
!     consistent results from run to run with the same "nproc"


write(log_io,*)'OBS_MATCHUP: Start CCMA-sort(key=jp_key_seqno)'

key = jp_key_seqno
CALL keysort(error_code, obs, max_number_of_obs,key=key, transposed=.TRUE.)

write(log_io,*)'OBS_MATCHUP: End CCMA-sort(key=jp_key_seqno)'
CALL print_obs(log_io, PRINT_NFIRST_OBS,&
     &'Global CCMA after seqno sort',&
     &obs, dim1_obs, number_of_obs,&
     &title)

END SUBROUTINE obs_matchup



