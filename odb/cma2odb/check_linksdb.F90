SUBROUTINE check_linksdb(khandle, kpoolno, kmxupd)

#ifdef NAG
use f90_unix_proc, only: sleep
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

use yomdb
use odb_module

implicit none
#include "append_num.h"
#include "getdb.h"
#include "putdb.h"
#include "storedb.h"
#include "abortdb.h"

INTEGER(KIND=JPIM), intent(in) :: khandle, kpoolno, kmxupd

logical :: LLokay

INTEGER(KIND=JPIM) :: rc, icols, jup, j
INTEGER(KIND=JPIM) :: irows_body, irows_errstat, irows_update(kmxupd)
INTEGER(KIND=JPIM) :: sum_body_len, sum_errstat_len, sum_update_len(kmxupd)
INTEGER(KIND=JPIM) :: jump, ioff_col, ilen_col
character(len=64) :: CLtblname
INTEGER(KIND=JPIM) :: info(0)
REAL(KIND=JPRB) :: zinfo(0)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

!-- Begin

IF (LHOOK) CALL DR_HOOK('CHECK_LINKSDB',0,ZHOOK_HANDLE)
rc = ODB_getsize(khandle, '@body', irows_body, icols, poolno=kpoolno)
rc = ODB_getsize(khandle, '@errstat', irows_errstat, icols, poolno=kpoolno)
do jup=1,kmxupd
  CALL append_num(CLtblname, '@update_', jup)
  rc = ODB_getsize(khandle, CLtblname, irows_update(jup), icols, poolno=kpoolno)
enddo

LLokay = .TRUE.

!-- Test#1: Have these bastards the same no. of rows ?

LLokay = LLokay .and. (irows_errstat == irows_body)
LLokay = LLokay .and. (ALL(irows_update(:) == irows_body))

if (.not.LLokay) then
  write(0,*)'***Error in CHECK_LINKSDB#1: Different irows_body, irows_errstat, irows_update(:)=',&
   & irows_body, irows_errstat, irows_update(:) 
endif

!-- Test#2: Check that the sum of 'body.len@hdr', 'errstat.len@hdr' & 'update[*].len@hdr'-vectors 
!           equal to irows_body

CALL GETDB('CHECK_LINKSDB', 0, rc, info, 0, ZINFO, 0, &
 & MDIDB, MDIDB, kpoolno, MDIDB, MDIDB, MDIDB)  ! -- Obtains data to ROBSU 

if(rc >0)then

  sum_body_len = sum(ROBSU(1:NROWS_ROBSU,MLNK_HDR2BODY(2)))
  sum_errstat_len = sum(ROBSU(1:NROWS_ROBSU,MLNK_HDR2ERRSTAT(2)))
  do jup=1,kmxupd
    sum_update_len(jup) = sum(ROBSU(1:NROWS_ROBSU,MLNK_HDR2UPDATE(2,jup)))
  enddo
  
  LLokay = LLokay .and. (sum_body_len == irows_body)
  LLokay = LLokay .and. (sum_errstat_len == irows_errstat)
  LLokay = LLokay .and. (ALL(sum_update_len(:) == irows_update(:)))
  
  if (.not.LLokay) then
    write(0,*)'***Error in CHECK_LINKSDB#2: Checksum error in sum(body_len,errstat_len,update_len(:)) vs.'//&
     & 'irows_body, irows_errstat, irows_update(:)=',&
     & sum_body_len, sum_errstat_len, sum_update_len(:), ' vs. ',&
     & irows_body, irows_errstat, irows_update(:) 
  endif
  
  !-- Test#3: Check that the consecutive offsets to {body,errstat,update[*]} are 
  !           {body.len,errstat.len,update[*].len} apart from each other
  !          (** generally this is NOT a requirement, but when this routine is called
  !              they MUST be like this)
  
  ioff_col = MLNK_HDR2BODY(1)
  ilen_col = MLNK_HDR2BODY(2)
  jump = 0
  do j=2,NROWS_ROBSU
    jump = jump + ROBSU(j,ioff_col) - ROBSU(j-1,ioff_col) - ROBSU(j-1,ilen_col)
  !!  LLokay = LLokay .and. (ROBSU(j-1,ilen_col) == jump)
  enddo
  LLokay = LLokay .and. (jump == 0)
  
  ioff_col = MLNK_HDR2ERRSTAT(1)
  ilen_col = MLNK_HDR2ERRSTAT(2)
  jump = 0
  do j=2,NROWS_ROBSU
    jump = jump + ROBSU(j,ioff_col) - ROBSU(j-1,ioff_col) - ROBSU(j-1,ilen_col)
  !!  LLokay = LLokay .and. (ROBSU(j-1,ilen_col) == jump)
  enddo
  LLokay = LLokay .and. (jump == 0)
  
  do jup=1,kmxupd
    ioff_col = MLNK_HDR2UPDATE(1,jup)
    ilen_col = MLNK_HDR2UPDATE(2,jup)
    jump = 0
    do j=2,NROWS_ROBSU
      jump = jump + ROBSU(j,ioff_col) - ROBSU(j-1,ioff_col) - ROBSU(j-1,ilen_col)
  !!    LLokay = LLokay .and. (ROBSU(j-1,ilen_col) == jump)
    enddo
    LLokay = LLokay .and. (jump == 0)
  enddo

endif

CALL PUTDB('CHECK_LINKSDB', 0, rc, info, 0, ZINFO, 0)

if (.not.LLokay) then
  write(0,*)'***Error in CHECK_LINKSDB#3: Integrity problem in {body,errstat,update[*]}@hdr-offsets'
endif

!-- Abort if necessary

if (.not.LLokay) then
  CALL storedb(kpoolno) ! Flush-out for possible database debugging
  call sleep(5)
  CALL abortdb('CHECK_LINKSDB','Something dodgy in the LINKs {body,errstat,update[*]}@hdr',kpoolno)
endif
IF (LHOOK) CALL DR_HOOK('CHECK_LINKSDB',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE check_linksdb
