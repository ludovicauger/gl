SUBROUTINE bufrsort(log_io, info, retcode,&
     &bufr_in,  bufrfile_in,&
     &bufr_out, bufrfile_out)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARCONST , ONLY : MAXFILENAME_LEN,MAXFILES ,MIN_OBSTYPE_BUFR,&
            &MAX_OBSTYPE_BUFR
USE YOMKEYS  , ONLY : JP_KEY_MAXKEY
USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,COLLECT_NODE,MAX_MSGLEN
USE YOMSIZEOF, ONLY : SIZEOF_INT
USE YOMSTDIN , ONLY : NULOUT   ,RUN_TYPE ,SHUFFLE_BUFR,SORT_DATA,&
            &NUM_INPUT_FILES,NUM_OUTPUT_FILES,NUM_TIME_SLOTS,&
            &PRINT_NFIRST_OBS,BUFR_DATALEN,BUFR_NOBS,&
            &BUFR_TOTAL_LEN,BUFR_TOTAL_NOBS,NOBS_FROM_BUFR,&
            &BUFR_INPUT,BUFR_OUTPUT,WRITE_ZERO_BUFR
USE YOMSEQNO , ONLY : L_CMP_SEQNO_LIST,NUM_CMP_SEQNO_LIST,CMP_SEQNO_LIST
USE strhandler, only : expand_string
USE yomvirt, only : vnprocA, vnprocB
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: log_io
INTEGER(KIND=JPIM), intent(out) :: info(:), retcode
INTEGER(KIND=JPIM),       intent(inout), optional, TARGET  :: bufr_in(:)
character*(*), intent(in),    optional  :: bufrfile_in(:)

INTEGER(KIND=JPIM),       intent(out),    optional, TARGET :: bufr_out(:)
character*(*), intent(inout),  optional :: bufrfile_out

!**   NOTES
!     -----

!     This is coded in Fortran-90

!-----------------------------------------------------------------------
!23456789012345678901234567890123456789012345678901234567890123456789012
!        1         2         3         4         5         6         7
!-----------------------------------------------------------------------


! === END OF INTERFACE BLOCK ===
INTERFACE
#include "precheck.h"
#include "allocate_msg.h"
#include "bufrsort_prepare.h"
#include "obs_sort.h"
#include "memory_usage.h"
#include "read_bufr.h"
#include "write_bufr.h"
#include "bufr_traffic_info.h"
#include "bufr_shuffle.h"
#include "ifs_write.h"
#include "print_obs.h"
#include "dump_namelist.h"
#include "bufr_form_explist.h"
#include "makeseqno_obsort.h"
END INTERFACE

!-----------------------------------------------------------------------
!**   Variable declarations

character(len=MAXFILENAME_LEN) filename(1)
character(len=11) title(9)

logical alloc_input_bufr
logical alloc_output_bufr

logical LL_CMP_done_locally

INTEGER(KIND=JPIM) :: j1, j2
INTEGER(KIND=JPIM) :: bufrlength, new_bufrlength, seqno_offset
INTEGER(KIND=JPIM) :: i, j
INTEGER(KIND=JPIM) :: bufrnobs, new_bufrnobs
INTEGER(KIND=JPIM) :: dim1_obs, k_obs, global_nobs_bufr
INTEGER(KIND=JPIM) :: kmax_msglen, size_per_item, iflag
INTEGER(KIND=JPIM) :: num_cmplist

!-----------------------------------------------------------------------
!**   Allocatable arrays

INTEGER(KIND=JPIM), allocatable :: BUFR_INPUT_PTR(:)
INTEGER(KIND=JPIM), allocatable :: BUFR_INPUT_LEN(:)
!--      integer, allocatable :: BUFR_INPUT_ARRAY(:)
INTEGER(KIND=JPIM), POINTER :: BUFR_INPUT_ARRAY(:)

!      integer, allocatable :: BUFR_OUTPUT_LEN(:)
!--      integer, allocatable :: BUFR_OUTPUT_ARRAY(:)
INTEGER(KIND=JPIM), POINTER :: BUFR_OUTPUT_ARRAY(:)

INTEGER(KIND=JPIM), allocatable :: OBS(:,:)

logical, save :: first_time = .TRUE.

INTEGER(KIND=JPIM), allocatable :: BUFR_INPUT_CMPLIST(:,:)
INTEGER(KIND=JPIM), allocatable :: BUFR_OUTPUT_CMPLIST(:,:)

!-----------------------------------------------------------------------
!**   Automatic arrays

INTEGER(KIND=JPIM) ::  tmp_table(nproc), no_global_msgs(1)
INTEGER(KIND=JPIM) ::  SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM) ::  RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM) ::  split_box(4,vnprocA,vnprocB,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM) ::  number_of_obs_per_box(vnprocA,vnprocB,NUM_TIME_SLOTS)
REAL(KIND=JPRB) ::     box_weight(vnprocA,vnprocB,NUM_TIME_SLOTS)

if (myproc == 1) write(NULOUT,*)'=== BUFRSORT ==='

if (first_time) then
  nullify(BUFR_INPUT_ARRAY)
  nullify(BUFR_OUTPUT_ARRAY)
  first_time = .FALSE.
endif

!-----------------------------------------------------------------------
!**   Initialize some variables

info(:) = 0
retcode = 0
new_bufrlength = 0
new_bufrnobs   = 0
nobs_from_bufr = 0        ! A global; to be updated AFTER shuffle
LL_CMP_done_locally = .TRUE.

if (RUN_TYPE /= 0) then
  retcode = -1
  goto 1996
endif

!-----------------------------------------------------------------------
!**   Print information about optional arguments

write(log_io,*) 'BUFRSORT: Information about optional arguments'
if (present(BUFR_IN)) then
  write(log_io,*) 'BUFR_IN present; size=',size(BUFR_IN)
else
  write(log_io,*) 'BUFR_IN not present'
endif

if (present(BUFRFILE_IN)) then
  write(log_io,*) 'BUFRFILE_IN present; size=',size(BUFRFILE_IN)
else
  write(log_io,*) 'BUFRFILE_IN not present'
endif

if (present(BUFR_OUT)) then
  write(log_io,*) 'BUFR_OUT present; size=',size(BUFR_OUT)
else
  write(log_io,*) 'BUFR_OUT not present'
endif

if (present(BUFRFILE_OUT)) then
  write(log_io,*) 'BUFRFILE_OUT present'
else
  write(log_io,*) 'BUFRFILE_OUT not present'
endif

write(log_io,*)

!-----------------------------------------------------------------------
!**   Set number of input and output files

if (present(bufrfile_in)) then
  NUM_INPUT_FILES = size(bufrfile_in)
  if (NUM_INPUT_FILES > MAXFILES) then
    write(log_io,*)&
     &'BUFRSORT: Number of input files exceeds precompiled maximum =',&
     &MAXFILES
    call endrun
  endif
else
  NUM_INPUT_FILES = 0
endif

if (present(bufrfile_out)) then
  NUM_OUTPUT_FILES = 1
else
  NUM_OUTPUT_FILES = 0
endif

!-----------------------------------------------------------------------
!**   Expand input BUFR-filenames to get rid of '%':s

if (NUM_INPUT_FILES > 0) then
  if (present(bufrfile_in)) then
    BUFR_INPUT(1:NUM_INPUT_FILES) = bufrfile_in(:)
  else if (NUM_INPUT_FILES == 1) then
    BUFR_INPUT(1) = 'BUFR_in.%p'
  else
    BUFR_INPUT(1) = 'BUFR_in#%s.%p'
  endif

  CALL expand_string(myproc, nproc,0, 0, BUFR_INPUT(1:NUM_INPUT_FILES))

endif

!-----------------------------------------------------------------------
!**   Expand output BUFR-filenames to get rid of '%':s

if (NUM_OUTPUT_FILES > 0) then
  if (present(bufrfile_out)) then
    BUFR_OUTPUT(1:NUM_OUTPUT_FILES) = bufrfile_out
  else if (NUM_OUTPUT_FILES == 1) then
    BUFR_OUTPUT(1) = 'BUFR_out.%p'
  else
    BUFR_OUTPUT(1) = 'BUFR_out#%s.%p'
  endif

  CALL expand_string(myproc, nproc,0, 0, BUFR_OUTPUT(1:NUM_OUTPUT_FILES))

  if (present(bufrfile_out)) then
    bufrfile_out = BUFR_OUTPUT(1)
  endif
endif

!-----------------------------------------------------------------------
!**   Dump some NAMELISTs

CALL dump_namelist(log_io,'NAM_SORT')
CALL dump_namelist(log_io,'NAM_STDIN')

!-----------------------------------------------------------------------
!**   Precheck the BUFR-file(s)

CALL precheck(log_io, BUFR_IN=bufr_in)

!-----------------------------------------------------------------------
!**   Sort BUFR-data

BUFR_TOTAL_LEN(1)  = sum(BUFR_DATALEN(0:NUM_INPUT_FILES,1))
BUFR_TOTAL_NOBS(1) = sum(BUFR_NOBS(0:NUM_INPUT_FILES,1))
BUFR_TOTAL_LEN(1)  = BUFR_TOTAL_LEN(1) + BUFR_TOTAL_NOBS(1)

bufrlength = BUFR_TOTAL_LEN(1)
bufrnobs   = BUFR_TOTAL_NOBS(1)

!-----------------------------------------------------------------------
!**   Print information

write(log_io,*)'BUFRSORT: Memory needed for BUFR-input processing:'
write(log_io,*)'          BUFR-array       =',bufrlength
write(log_io,*)'          # of local msgs. =',bufrnobs

!-----------------------------------------------------------------------
!**   Goto to finish if flobal no. of messages is zero

no_global_msgs(1) = bufrnobs
CALL MPL_ALLREDUCE(no_global_msgs,'SUM')
global_nobs_bufr = no_global_msgs(1)

if (global_nobs_bufr == 0) then
  write(log_io,*) 'BUFRSORT: No global BUFR-messages found'
  if (.not. WRITE_ZERO_BUFR) then
    write(log_io,*) '          ===> finishing BUFRSORT'
    NUM_OUTPUT_FILES = 0
    goto 1996
  endif
endif

!-----------------------------------------------------------------------
!**   Allocate memory for BUFR-processing

alloc_input_bufr = (.not. present(bufr_in) .or. NUM_INPUT_FILES > 0)

if (alloc_input_bufr) then
  ALLOCATE(BUFR_INPUT_ARRAY(bufrlength))
  size_per_item = sizeof_int
else
  BUFR_INPUT_ARRAY => bufr_in
  size_per_item = 0
endif

call ALLOCATE_MSG(log_io,&
     &'BUFR_INPUT_ARRAY',size_per_item,&
     &size(BUFR_INPUT_ARRAY),shape(BUFR_INPUT_ARRAY))

if (present(bufr_in) .and. alloc_input_bufr) then
  BUFR_INPUT_ARRAY(1:size(bufr_in)) = bufr_in(:)
endif

ALLOCATE(BUFR_INPUT_PTR(bufrnobs))
call ALLOCATE_MSG(log_io,&
     &'BUFR_INPUT_PTR',sizeof_int,&
     &size(BUFR_INPUT_PTR),shape(BUFR_INPUT_PTR))

ALLOCATE(BUFR_INPUT_LEN(bufrnobs))
call ALLOCATE_MSG(log_io,&
     &'BUFR_INPUT_LEN',sizeof_int,&
     &size(BUFR_INPUT_LEN),shape(BUFR_INPUT_LEN))

!-----------------------------------------------------------------------
!**   Read BUFR and calculate global number of observations
!     (Actually, number of buffer messages here)

global_nobs_bufr = 0

CALL read_bufr(&
     &log_io,&
     &bufrlength, bufrnobs,&
     &BUFR_INPUT_ARRAY, BUFR_INPUT_PTR, BUFR_INPUT_LEN,&
     &global_nobs_bufr, k_obs)

write(log_io,*)'BUFRSORT: Memory used for BUFR-input processing:'
write(log_io,*)'          BUFR-array       =',bufrlength
write(log_io,*)'          # of local msgs. =',bufrnobs
write(log_io,*)'          global_nobs_bufr =',global_nobs_bufr
write(log_io,*)'          k_obs            =',k_obs

!-----------------------------------------------------------------------
!**   Generate CMA-sequence numbers if not done already elsewhere

num_cmplist = 3

if ( L_CMP_SEQNO_LIST .and. COLLECT_NODE == -1 ) then
  LL_CMP_done_locally = .FALSE.

  if ( NUM_CMP_SEQNO_LIST == 0.or. .not. ALLOCATED(CMP_SEQNO_LIST) ) then

    seqno_offset = 0
    CALL makeseqno_obsort(log_io, seqno_offset)

  endif

else if (COLLECT_NODE > 0) then

  NUM_CMP_SEQNO_LIST = 0
  num_cmplist = 1
  LL_CMP_done_locally = .TRUE.

else
  NUM_CMP_SEQNO_LIST = 0 ! Enforces to make a fresh start

  seqno_offset = 0
  CALL makeseqno_obsort(log_io, seqno_offset,&
   &BUFR_IN=BUFR_INPUT_ARRAY(1:bufrlength))

  tmp_table(:) = 0
  CALL MPL_ALLGATHERV(seqno_offset, tmp_table)

  seqno_offset = 0
  do j=1,myproc-1
    seqno_offset = seqno_offset + tmp_table(j)
  enddo

  do i=1,NUM_CMP_SEQNO_LIST
    CMP_SEQNO_LIST(i,1) = CMP_SEQNO_LIST(i,1) + seqno_offset
  enddo

  LL_CMP_done_locally = .TRUE.
endif

!-----------------------------------------------------------------------
!**   Allocate memory for OBS-table

dim1_obs = jp_key_maxkey
ALLOCATE(OBS(dim1_obs, global_nobs_bufr))
call ALLOCATE_MSG(log_io,'OBS',sizeof_int,size(OBS), shape(OBS))

!-----------------------------------------------------------------------
!**   Prepare for sort

ALLOCATE(BUFR_INPUT_CMPLIST(num_cmplist, bufrnobs))
call ALLOCATE_MSG(log_io,&
     &'BUFR_INPUT_CMPLIST',sizeof_int,&
     &size(BUFR_INPUT_CMPLIST),shape(BUFR_INPUT_CMPLIST))

CALL bufrsort_prepare(&
     &log_io,&
     &bufrlength, bufrnobs,&
     &BUFR_INPUT_ARRAY, BUFR_INPUT_PTR, BUFR_INPUT_LEN,&
     &num_cmplist, BUFR_INPUT_CMPLIST,&
     &obs, dim1_obs, k_obs, global_nobs_bufr)

!-----------------------------------------------------------------------
!**   Check whether sorting is bypassed completely

if (.not. SORT_DATA) then
  write(log_io,*)&
   &'*** Warning in BUFRSORT: Shuffling will be completely bypassed'
  SHUFFLE_BUFR = .FALSE.
endif

!-----------------------------------------------------------------------
!**   Sort OBS-table

CALL obs_sort(&
     &log_io,&
     &min_obstype_bufr, max_obstype_bufr,&
     &bufrnobs, &
     &obs, dim1_obs, k_obs, global_nobs_bufr,&
     &split_box, number_of_obs_per_box,&
     &box_weight)

k_obs = 0

!-----------------------------------------------------------------------
!**   Calculate size of the new local BUFR and number of obs.
!     Get also information how many messages are to be sent between
!     each processor pair in turn

CALL bufr_traffic_info(&
     &log_io,&
     &obs, dim1_obs, global_nobs_bufr,&
     &bufrlength, bufrnobs,&
     &SEND_TRAFFIC, RECV_TRAFFIC,&
     &new_bufrlength, new_bufrnobs)

!-----------------------------------------------------------------------
!**   Print some obs to stdout after BUFR_TRAFFIC_INFO

title(:) = ' '

title(1) = 'Simul. lat.'
title(2) = 'Simul. lon.'
title(3) = 'Seqno+TSLOT'
title(4) = 'Owner proc.'
title(5) = 'Dest. proc.'
title(6) = 'BUFR-pointr'
title(7) = 'Msg. length'
title(8) = 'Sub+obstype'
title(9) = '  J-pointer'

CALL print_obs(log_io, PRINT_NFIRST_OBS,&
     &'*** After mods made in BUFR_TRAFFIC_INFO ***',&
     &obs, dim1_obs, global_nobs_bufr,&
     &title)

!-----------------------------------------------------------------------
!**   Write information for IFS purposes to aid its obs. memory alloc

CALL ifs_write(&
     &log_io,&
     &min_obstype_bufr, max_obstype_bufr,&
     &obs, dim1_obs, global_nobs_bufr,&
     &split_box, number_of_obs_per_box,&
     &box_weight)

!-----------------------------------------------------------------------
!**   Allocate memory for BUFR-data to be received

if (present(bufr_out)) then
  if (new_bufrlength > size(bufr_out)) then
    alloc_output_bufr = .TRUE.
  else
    alloc_output_bufr = .FALSE.
  endif
else
  alloc_output_bufr = .TRUE.
endif

if (alloc_output_bufr) then
  size_per_item = sizeof_int
  if (SHUFFLE_BUFR) then
    if ( NPROC == 1.and. NUM_TIME_SLOTS == 1 ) then
      BUFR_OUTPUT_ARRAY => BUFR_INPUT_ARRAY
      size_per_item = 0
      alloc_output_bufr = .FALSE.
    else
      ALLOCATE(BUFR_OUTPUT_ARRAY(new_bufrlength))
    endif
  else
    ALLOCATE(BUFR_OUTPUT_ARRAY(0))
  endif
else
  BUFR_OUTPUT_ARRAY => bufr_out
  size_per_item = 0
endif

call ALLOCATE_MSG(log_io,&
     &'BUFR_OUTPUT_ARRAY',size_per_item,&
     &size(BUFR_OUTPUT_ARRAY),shape(BUFR_OUTPUT_ARRAY))

!      ALLOCATE(BUFR_OUTPUT_LEN(new_bufrnobs))
!      call ALLOCATE_MSG(log_io,
!     $     'BUFR_OUTPUT_LEN',sizeof_int,
!     $     size(BUFR_OUTPUT_LEN),shape(BUFR_OUTPUT_LEN))

ALLOCATE(BUFR_OUTPUT_CMPLIST(num_cmplist, new_bufrnobs))
call ALLOCATE_MSG(log_io,&
     &'BUFR_OUTPUT_CMPLIST',sizeof_int,&
     &size(BUFR_OUTPUT_CMPLIST),shape(BUFR_OUTPUT_CMPLIST))

!-----------------------------------------------------------------------
!**   Shuffle BUFR-data

if (SHUFFLE_BUFR) then
  if (  (bufrlength == 0.and. new_bufrlength == 0) .or.&
   &.not. ASSOCIATED(BUFR_INPUT_ARRAY, BUFR_OUTPUT_ARRAY)) &
   &then
    kmax_msglen = MAX_MSGLEN/sizeof_int

    CALL bufr_shuffle(&
     &log_io,&
     &kmax_msglen,&
     &1, NUM_TIME_SLOTS,&
     &obs, dim1_obs, global_nobs_bufr,&
     &bufrlength, bufrnobs,&
!--   $        BUFR_INPUT_ARRAY, BUFR_INPUT_LEN,
     &BUFR_INPUT_ARRAY, BUFR_INPUT_CMPLIST,&
     &SEND_TRAFFIC, RECV_TRAFFIC,&
     &new_bufrlength, new_bufrnobs,&
!--   $        BUFR_OUTPUT_ARRAY, BUFR_OUTPUT_LEN,
     &BUFR_OUTPUT_ARRAY, BUFR_OUTPUT_CMPLIST,&
     &num_cmplist)
  else
    write(log_io,*)&
     &'*** Warning in BUFRSORT: Shuffling of BUFR-data is bypassed,',&
     &' although SHUFFLE_BUFR was TRUE.'
    write(log_io,*)&
     &'    Reason: INPUT and OUTPUT BUFR-buffers were the same'
    do j1 = 1, num_cmplist
      do j2 = 1, size(BUFR_OUTPUT_CMPLIST,dim=2)
        BUFR_OUTPUT_CMPLIST(j1,j2) = BUFR_INPUT_CMPLIST(j1,j2)
      enddo
    enddo
  endif
else
  write(log_io,*)&
   &'*** Warning in BUFRSORT: Shuffling of BUFR-data is bypassed,',&
   &' since SHUFFLE_BUFR was set to FALSE.'
endif

!-----------------------------------------------------------------------
!**   Write out BUFR-data

if ( SHUFFLE_BUFR .and. NUM_OUTPUT_FILES > 0 ) then

  CALL write_bufr(log_io, new_bufrlength,BUFR_OUTPUT_ARRAY)

else

  NUM_OUTPUT_FILES = 0

endif

!-----------------------------------------------------------------------
!**   Release memory allocated by the BUFR data structures

if (alloc_input_bufr) then
  if (ASSOCIATED(BUFR_INPUT_ARRAY))  then
    call memory_usage(log_io,'BUFR_INPUT_ARRAY',&
     &-size(BUFR_INPUT_ARRAY),sizeof_int)
    DEALLOCATE(BUFR_INPUT_ARRAY)
    nullify(BUFR_INPUT_ARRAY)
  endif
endif

if (allocated(BUFR_INPUT_LEN))    then
  call memory_usage(log_io,'BUFR_INPUT_LEN',&
   &-size(BUFR_INPUT_LEN),sizeof_int)
  DEALLOCATE(BUFR_INPUT_LEN)
endif

if (allocated(BUFR_INPUT_CMPLIST))    then
  call memory_usage(log_io,'BUFR_INPUT_CMPLIST',&
   &-size(BUFR_INPUT_CMPLIST),sizeof_int)
  DEALLOCATE(BUFR_INPUT_CMPLIST)
endif

if (allocated(BUFR_INPUT_PTR))    then
  call memory_usage(log_io,'BUFR_INPUT_PTR',&
   &-size(BUFR_INPUT_PTR),sizeof_int)
  DEALLOCATE(BUFR_INPUT_PTR)
endif

if (alloc_output_bufr) then
  if (ASSOCIATED(BUFR_OUTPUT_ARRAY))  then
    call memory_usage(log_io,'BUFR_OUTPUT_ARRAY',&
     &-size(BUFR_OUTPUT_ARRAY),sizeof_int)
    DEALLOCATE(BUFR_OUTPUT_ARRAY)
    nullify(BUFR_OUTPUT_ARRAY)
  endif
endif

!      if (allocated(BUFR_OUTPUT_LEN))    then
!         call memory_usage(log_io,'BUFR_OUTPUT_LEN',
!     $        -size(BUFR_OUTPUT_LEN),sizeof_int)
!         DEALLOCATE(BUFR_OUTPUT_LEN)
!      endif

if (allocated(BUFR_OUTPUT_CMPLIST))    then

  if (SHUFFLE_BUFR .and. .not. LL_CMP_done_locally) then
    CALL bufr_form_explist(log_io,&
     &num_cmplist, new_bufrnobs,&
     &BUFR_OUTPUT_CMPLIST,&
     &nobs_from_bufr)
  endif

  call memory_usage(log_io,'BUFR_OUTPUT_CMPLIST',&
   &-size(BUFR_OUTPUT_CMPLIST),sizeof_int)
  DEALLOCATE(BUFR_OUTPUT_CMPLIST)
endif

if (LL_CMP_done_locally) NUM_CMP_SEQNO_LIST = 0

!-----------------------------------------------------------------------
!**   Deallocate the rest of the allocated memory and finish up

if (allocated(OBS)) then
  call memory_usage(log_io,'OBS',-size(OBS),sizeof_int)
  DEALLOCATE(OBS)
endif

1996 continue

!-----------------------------------------------------------------------
!**   Fill the info vector

iflag = 0

if (retcode == 0) then
  if (present(bufr_out)) then
    if (new_bufrlength <= size(bufr_out)) iflag = IOR(iflag,1)
  endif

  if ( present(bufrfile_out) .and. NUM_OUTPUT_FILES > 0 )&
   &iflag = IOR(iflag,2)
endif

info(1) = iflag
info(2) = new_bufrlength
info(3) = new_bufrnobs
info(4) = nobs_from_bufr  ! Equivalent no. of CMA-obs.
info(5) = 0
info(6) = 0
info(7) = 0
info(8) = 0

END SUBROUTINE bufrsort



