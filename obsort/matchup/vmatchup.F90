SUBROUTINE vmatchup(log_io, info, retcode,CMAFILE_IN, CMAFILE_OUT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE yomparallel, only : myproc, nproc, MAX_MSGLEN
USE yomvirt, only : vnproc, nrrpes
USE yomkeys, only : jp_key_seqno, jp_key_maxkey,&
                    &jp_key_dest_proc, jp_key_owner_proc,&
                    &jp_key_ptr, jp_key_len, jp_key_proc
USE ecsort, only  : keysort
USE yomstdin, only : RUN_TYPE,SHUFFLE_CMA,&
     &NUM_INPUT_FILES, NUM_OUTPUT_FILES, NULOUT,&
     &CMA_INPUT, CMA_OUTPUT, CMA_DATALEN, CMA_NOBS,&
     &CMA_TOTAL_LEN,CMA_TOTAL_NOBS,PRINT_NFIRST_OBS,&
     &MAXREPLEN
USE parconst, only : MAXFILENAME_LEN, MAXFILES
USE strhandler, only: expand_string
USE yomsizeof, only : sizeof_int, sizeof_real
USE YOMCMDDR , ONLY : NLENCD1  ,NLENCD2
USE YOMNUMC  , ONLY : NMDI
USE YOMCMA   , ONLY : NMXDDRS


IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: log_io
INTEGER(KIND=JPIM), intent(out) :: info(:), retcode
character(len=*), intent(in)   , optional :: cmafile_in(:)
character(len=*), intent(inout), optional :: cmafile_out

! === END OF INTERFACE BLOCK ===
INTERFACE
#include "precheck.h"
#include "read_obsmap.h"
#include "vmatchup_prepare.h"
#include "read_cma.h"
#include "vmatchup_traffic_info.h"
#include "allocate_msg.h"
#include "write_cma.h"
#include "update_ddr.h"
#include "memory_usage.h"
#include "print_obs.h"
#include "dump_namelist.h"
#include "xcma_shuffle.h"
#include "optimal_msglen.h"
END INTERFACE

REAL(KIND=JPRB) :: CMA_DDRS(NLENCD1+NLENCD2, 0:MAXFILES)
INTEGER(KIND=JPIM), allocatable :: obs_vcma(:,:)
INTEGER(KIND=JPIM), allocatable :: obs_cma (:,:)
INTEGER(KIND=JPIM) :: SEND_TRAFFIC(2,nproc)
INTEGER(KIND=JPIM) :: RECV_TRAFFIC(2,nproc)
INTEGER(KIND=JPIM) :: dim1_obs, rc, global_nobs
REAL(KIND=JPRB), allocatable    :: CMA_INPUT_ARRAY(:), CMA_OUTPUT_ARRAY(:)
INTEGER(KIND=JPIM), allocatable :: CMA_INPUT_PTR(:)
INTEGER(KIND=JPIM) ::     cmalength,     cmanobs
INTEGER(KIND=JPIM) :: new_cmalength, new_cmanobs
INTEGER(KIND=JPIM) :: max_ddrs, max_report_len
INTEGER(KIND=JPIM) :: j, k, idx, ddrlength, iflag
INTEGER(KIND=JPIM) :: js_start, js_end, js
INTEGER(KIND=JPIM) :: jr_start, jr_end, jr
INTEGER(KIND=JPIM) :: idummy, proposed_len, old_len
INTEGER(KIND=JPIM) :: sendmax, recvmax, kmax_msglen
INTEGER(KIND=JPIM) :: sendset(2,nproc), recvset(2,nproc)
INTEGER(KIND=JPIM) :: mkey(3), nprint
logical LL_INPUT_PTR, LL_PER_PROC, LL_PRINT_REFTIMES
logical LL_error
character(len=MAXFILENAME_LEN) outfile(1)
character(len=MAXFILENAME_LEN) infile(vnproc)
character(len=MAXFILENAME_LEN) myinfile(nrrpes)
character(len=11) title(5)

#include "physproc.h"

!-----------------------------------------------------------------------
!**   

if (myproc == 1) write(NULOUT,*)'=== VMATCHUP ==='

retcode = 0
NUM_INPUT_FILES  = 0
NUM_OUTPUT_FILES = 0
new_cmalength = 0
new_cmanobs   = 0
ddrlength = size(CMA_DDRS, dim=1)
max_report_len = 0
max_ddrs = NMXDDRS

if (RUN_TYPE /= 4.or.&
     &.not. present(cmafile_in) .or.&
     &.not. present(cmafile_out)) then
  retcode = -1
  goto 1998
endif

!-----------------------------------------------------------------------
!**   Expand input CMA-filenames in a round-robin fashion to get rid 
!     of '%':s etc.

if (present(cmafile_in)) then
  NUM_INPUT_FILES = min(1,size(cmafile_in))
else
  NUM_INPUT_FILES = 0
endif

if (NUM_INPUT_FILES > 0) then
  idx = index(cmafile_in(1),'.')
  if (idx > 0) then
    infile(:) = trim(adjustl(cmafile_in(1)(1:idx)))//'%s'
  else
    infile(:) = trim(adjustl(cmafile_in(1)))//'.%s'
  endif
  NUM_INPUT_FILES = min(nrrpes, MAXFILES)
endif

j = 0
if (NUM_INPUT_FILES > 0) then
  CALL expand_string(myproc, vnproc,0, 0, infile)

  do pe=1,vnproc
    if (myproc == physproc(pe)) then
      j = j + 1
      myinfile(j) = infile(pe)
    endif
  enddo
endif

if (j /= nrrpes) then
  write(log_io,*)'*error*TOO_MANY/FEW_INPUT_FILES'
  write(log_io,*)' j=',j,', nrrpes=',nrrpes
  call endrun
endif

CMA_INPUT(1:NUM_INPUT_FILES) = myinfile(1:NUM_INPUT_FILES)

!-----------------------------------------------------------------------
!**   Expand output CMA-filenames in a round-robin fashion to get rid 
!     of '%':s etc.

if (present(cmafile_out)) then
  NUM_OUTPUT_FILES = 1
else
  NUM_OUTPUT_FILES = 0
endif

if (NUM_OUTPUT_FILES == 1) then
  idx = index(cmafile_out,'.')
  if (idx > 0) then
    outfile(1) = trim(adjustl(cmafile_out(1:idx)))//'%p'
  else
    outfile(1) = trim(adjustl(cmafile_out))//'.%p'
  endif

  CALL expand_string(myproc, nproc,0, 0, outfile)

  CMA_OUTPUT(1) = outfile(1)
endif

!-----------------------------------------------------------------------
!**   Dump some NAMELISTs

CALL dump_namelist(log_io,'NAM_STDIN')

!-----------------------------------------------------------------------
!**   Allocate memory for OBS_CMA (read from OBSMAP)

CALL read_obsmap(log_io, rc)

dim1_obs = jp_key_maxkey
global_nobs = rc

ALLOCATE(OBS_CMA(dim1_obs, global_nobs))
call ALLOCATE_MSG(log_io,'OBS_CMA',sizeof_int,size(OBS_CMA), shape(OBS_CMA))

obs_cma(:,:) = 0
CALL read_obsmap(log_io, rc, obs_cma)
obs_cma(jp_key_proc,:) = NMDI

!-----------------------------------------------------------------------
!**   Determine size of the CMA-input data arrays

CALL precheck(log_io)

CMA_TOTAL_LEN(1)   = sum(CMA_DATALEN(1:NUM_INPUT_FILES,1))
CMA_TOTAL_NOBS(1)  = sum(CMA_NOBS(1:NUM_INPUT_FILES,1))

cmalength  = CMA_TOTAL_LEN(1)
cmanobs    = CMA_TOTAL_NOBS(1)

!-----------------------------------------------------------------------
!**   Allocate memory

ALLOCATE(CMA_INPUT_ARRAY(cmalength))
call ALLOCATE_MSG(log_io,&
     &'CMA_INPUT_ARRAY',sizeof_real,&
     &size(CMA_INPUT_ARRAY),shape(CMA_INPUT_ARRAY))

ALLOCATE(CMA_INPUT_PTR(cmanobs))
call ALLOCATE_MSG(log_io,&
     &'CMA_INPUT_PTR',sizeof_int,&
     &size(CMA_INPUT_PTR),shape(CMA_INPUT_PTR))

!-----------------------------------------------------------------------
!**   Read CMA-file(s) and calculate global number of observations

LL_INPUT_PTR      = .TRUE.
LL_PER_PROC       = .FALSE.
LL_PRINT_REFTIMES = .TRUE.

CALL read_cma(&
     &log_io,&
     &LL_INPUT_PTR, LL_PER_PROC, LL_PRINT_REFTIMES,&
     &1, NUM_INPUT_FILES,&
     &ddrlength,&
     &cmalength, cmanobs,&
     &CMA_DDRS, CMA_INPUT_ARRAY, CMA_INPUT_PTR,&
     &idummy, idummy)

!-----------------------------------------------------------------------
!**   Allocate memory for OBS_VCMA (determined by the incoming CMAs)

ALLOCATE(OBS_VCMA(dim1_obs, global_nobs))
call ALLOCATE_MSG(log_io,&
     &'OBS_VCMA',sizeof_int,&
     &size(OBS_VCMA), shape(OBS_VCMA))

!-----------------------------------------------------------------------
!**   Fill OBS_VCMA with data from input CMA-file(s)

CALL vmatchup_prepare(log_io,&
     &cmanobs,&
     &CMA_INPUT_ARRAY, CMA_INPUT_PTR,&
     &obs_vcma, dim1_obs, global_nobs)

if (allocated(CMA_INPUT_PTR))    then
  call memory_usage(log_io,'CMA_INPUT_PTR',-size(CMA_INPUT_PTR),sizeof_int)
  DEALLOCATE(CMA_INPUT_PTR)
endif

!-----------------------------------------------------------------------
!**   Sort both tables according to "seqno" order and check consistency

CALL keysort(rc, obs_vcma, global_nobs,key=jp_key_seqno, transposed=.TRUE.)

CALL keysort(rc, obs_cma, global_nobs,key=jp_key_seqno, transposed=.TRUE.)

title(:) = ' '

title(1) = '      Seqno'
title(2) = 'CMA-pointer'
title(3) = 'Report len.'
title(5) = '<undefined>'

LL_error = .FALSE.

if (ANY(obs_vcma(jp_key_seqno,:) /= obs_cma(jp_key_seqno,:))) then
  write(log_io,*)'*error*ANY_seqno'
  write(log_io,*)'***Error: Sequence numbers in screwed up'
  LL_error = .TRUE.
endif

if (ANY(obs_vcma(jp_key_len,:) /= obs_cma(jp_key_len,:))) then
  write(log_io,*)'*error*ANY_report_length'
  LL_error = .TRUE.
endif

if (LL_error) then
  nprint = min(global_nobs,10)
  title(4) = '      Owner'
  CALL print_obs(log_io, -1,&
   &'*** OBS_VCMA after keysort(seqno) ***',&
   &obs_vcma, dim1_obs, nprint,&
   &title)

  title(4) = '       Dest'
  CALL print_obs(log_io, -1,&
   &'*** OBS_CMA after keysort(seqno) ***',&
   &obs_cma, dim1_obs, nprint,&
   &title)

  call endrun
endif
!-----------------------------------------------------------------------
!**   Now that OBS-tables are both in-line with each other w.r.t.
!     (seqno,len) i.e. they match, we can fill the jp_key_proc

do j=1,global_nobs
  obs_vcma(jp_key_proc,j) = obs_cma(jp_key_dest_proc,j)
enddo

do j=1,global_nobs
  obs_cma(jp_key_proc,j)  = obs_vcma(jp_key_owner_proc,j)
enddo

!-----------------------------------------------------------------------
!**   

CALL vmatchup_traffic_info(&
     &log_io,&
     &obs_vcma, obs_cma,&
     &dim1_obs, global_nobs, &
     &cmalength, cmanobs,&
     &SEND_TRAFFIC, RECV_TRAFFIC,&
     &new_cmalength, new_cmanobs)

!-----------------------------------------------------------------------
!**   Sort OBS_VCMA w.r.t. owner, to_proc AND CMA-ptr   &
!          OBS_CMA  w.r.t. dest , from_proc AND CMA-ptr.
!     Calculate send & recv set pointers

mkey(1) = jp_key_owner_proc
mkey(2) = jp_key_proc
mkey(3) = jp_key_seqno

CALL keysort(rc, obs_vcma, global_nobs,multikey=mkey(1:3), transposed=.TRUE.)

mkey(1) = jp_key_dest_proc
mkey(2) = jp_key_proc
mkey(3) = jp_key_seqno

CALL keysort(rc, obs_cma, global_nobs,multikey=mkey(1:3), transposed=.TRUE.)


#ifdef DEBUG
title(4) = '      Owner'
title(5) = '     "Dest"'

!      CALL print_obs(log_io, PRINT_NFIRST_OBS,
CALL print_obs(log_io, -1,&
     &'*** OBS_VCMA after keysort(owner,"dest",seqno) ***',&
     &obs_vcma, dim1_obs, global_nobs,&
     &title)

title(4) = '       Dest'
title(5) = '    "Owner"'

!-      CALL print_obs(log_io, PRINT_NFIRST_OBS,
CALL print_obs(log_io, -1,&
     &'*** OBS_CMA after keysort(dest,"owner",seqno) ***',&
     &obs_cma, dim1_obs, global_nobs,&
     &title)
#endif

!-----------------------------------------------------------------------
!**   Calculate send & recv set pointers


!--   Find my send set's start & end
js_start = 1
do j=1,global_nobs
  if (obs_vcma(jp_key_owner_proc,j) == myproc) then
    js_start = j
    exit
  endif
enddo
js_end   = js_start + sum(SEND_TRAFFIC(2,:)) - 1

!--   Find my recv set's start & end
jr_start = 1
do j=1,global_nobs
  if (obs_cma(jp_key_dest_proc,j) == myproc) then
    jr_start = j
    exit
  endif
enddo
jr_end   = jr_start + sum(RECV_TRAFFIC(2,:)) - 1

sendset(:,:) = 0
recvset(:,:) = 0

js = js_start
jr = jr_start

do k=1,nproc
  do j=js,js_end
    if (obs_vcma(jp_key_proc,j) == k) then
      js = j
      exit
    endif
  enddo

  sendset(1,k) = js
  sendset(2,k) = js + SEND_TRAFFIC(2,k) - 1

  do j=jr,jr_end
    if (obs_cma(jp_key_proc,j) == k) then
      jr = j
      exit
    endif
  enddo

  recvset(1,k) = jr
  recvset(2,k) = jr + RECV_TRAFFIC(2,k) - 1
enddo


write(log_io,*)'VMATCHUP: SENDSET for PE#',myproc
write(log_io,'((1x,i5," : ",2i12))') (j, sendset(:,j),j=1,nproc)

write(log_io,*)'VMATCHUP: RECVSET for PE#',myproc
write(log_io,'((1x,i5," : ",2i12))') (j, recvset(:,j),j=1,nproc)

!-----------------------------------------------------------------------
!**   Shuffle CMA-data

if (SHUFFLE_CMA) then
  ALLOCATE(CMA_OUTPUT_ARRAY(new_cmalength))
  call ALLOCATE_MSG(log_io,&
   &'CMA_OUTPUT_ARRAY',sizeof_real,&
   &size(CMA_OUTPUT_ARRAY),shape(CMA_OUTPUT_ARRAY))

  sendmax = maxval(SEND_TRAFFIC(1,:))
  recvmax = maxval(RECV_TRAFFIC(1,:))

  write(log_io,*)'VMATCHUP: sendmax=',sendmax,', recvmax=',recvmax

  proposed_len = ((new_cmalength + nproc - 1) / nproc ) * sizeof_real

  CALL optimal_msglen(log_io,MAX_MSGLEN, proposed_len,old_len)

  kmax_msglen = MAX_MSGLEN/sizeof_real

  CALL xcma_shuffle(&
   &log_io,&
   &kmax_msglen,&
   &max(sendmax, recvmax),&
   &obs_vcma, obs_cma, dim1_obs, global_nobs,&
   &sendset, recvset,&
   &cmalength, cmanobs,&
   &CMA_INPUT_ARRAY,&
   &SEND_TRAFFIC, RECV_TRAFFIC,&
   &new_cmalength, new_cmanobs,&
   &CMA_OUTPUT_ARRAY)

  MAX_MSGLEN = old_len
else
  write(log_io,*)&
   &'*** Warning in VMATCHUP: Shuffling of CMA-data '//&
   &'is bypassed, since SHUFFLE_CMA was set to FALSE.'
endif

!-----------------------------------------------------------------------
!**   Deallocate some memory before output

1998 continue

if (allocated(OBS_CMA)) then
  call memory_usage(log_io,'OBS_CMA',-size(OBS_CMA),sizeof_int)
  DEALLOCATE(OBS_CMA)
endif

if (allocated(OBS_VCMA)) then
  call memory_usage(log_io,'OBS_VCMA',-size(OBS_VCMA),sizeof_int)
  DEALLOCATE(OBS_VCMA)
endif

if (ALLOCATED(CMA_INPUT_ARRAY))  then
  call memory_usage(log_io,'CMA_INPUT_ARRAY',&
   &-size(CMA_INPUT_ARRAY),sizeof_real)
  DEALLOCATE(CMA_INPUT_ARRAY)
endif

!-----------------------------------------------------------------------
!**   Write out macthup_shuffled CMA-data

if (SHUFFLE_CMA .and. NUM_OUTPUT_FILES > 0) then
  CALL update_ddr(&
   &log_io, &
   &.FALSE.,           &! Do not touch the existing timeslot data
   &ddrlength,&
   &new_cmalength, new_cmanobs,&
   &CMA_DDRS, CMA_OUTPUT_ARRAY,&
   &myproc)

  max_report_len = maxreplen

  CALL write_cma(log_io,ddrlength,new_cmalength,CMA_DDRS, CMA_OUTPUT_ARRAY)

  cmafile_out = CMA_OUTPUT(1)
else
  NUM_OUTPUT_FILES = 0
endif

!-----------------------------------------------------------------------
!**   Deallocate memory

if (ALLOCATED(CMA_OUTPUT_ARRAY))  then
  call memory_usage(log_io,'CMA_OUTPUT_ARRAY',&
   &-size(CMA_OUTPUT_ARRAY),sizeof_real)
  DEALLOCATE(CMA_OUTPUT_ARRAY)
endif

!-----------------------------------------------------------------------
!**   Fill the info vector

iflag = 0

if (retcode == 0) then
  if ( present(cmafile_out) .and. NUM_OUTPUT_FILES > 0)&
   &iflag = IOR(iflag,16)
endif

info(1) = iflag
info(2) = 0
info(3) = 0
info(4) = new_cmanobs
info(5) = new_cmalength
info(6) = max_ddrs
info(7) = ddrlength
info(8) = max_report_len

END SUBROUTINE vmatchup
