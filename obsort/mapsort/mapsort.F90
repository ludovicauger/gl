SUBROUTINE mapsort(log_io, info, retcode,&
     &bufr_in,  bufrfile_in,&
     &bufr_out, bufrfile_out,&
     &ddr_in,  cma_in,  cmafile_in,&
     &ddr_out, cma_out, cmafile_out)



USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARCONST , ONLY : MAXFILENAME_LEN,MAXFILES ,MIN_OBSTYPE
USE YOMKEYS  , ONLY : JP_KEY_MAXKEY,&
            &JP_KEY_J, JP_KEY_STATID_PART1, JP_KEY_STATID_PART2
USE YOMPARALLEL, ONLY : MYPROC   ,NPROC, MAX_MSGLEN
USE YOMSIZEOF, ONLY : SIZEOF_INT,SIZEOF_REAL
USE YOMSTDIN , ONLY : NULOUT   ,RUN_TYPE ,VERIFY_RUN,SHUFFLE_CMA,&
            &SHUFFLE_BUFR,SORT_DATA,NUM_INPUT_FILES,&
            &NUM_OUTPUT_FILES,NUM_TIME_SLOTS,PRINT_NFIRST_OBS,&
            &CMA_DATALEN,CMA_NOBS ,CMA_TOTAL_LEN,CMA_TOTAL_NOBS,&
            &BUFR_DATALEN,BUFR_NOBS,BUFR_TOTAL_LEN,BUFR_TOTAL_NOBS,&
            &MAXREPLEN,CMA_INPUT,BUFR_INPUT,CMA_OUTPUT,BUFR_OUTPUT,&
            &USE_NEWCMAIO, USE_NEWBUFRIO, obsmap_write,&
            &obsmap_output
USE PARCMA   , ONLY : JPMXOTP
USE YOMCMA   , ONLY : NMXDDRS
USE YOMCMDDR , ONLY : NLENCD1  ,NLENCD2
USE strhandler, only : expand_string
USE yomvirt  , ONLY : vnprocA, vnprocB, is_virtual



IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: log_io
INTEGER(KIND=JPIM), intent(out) :: info(:), retcode
INTEGER(KIND=JPIM),       intent(inout), optional, TARGET  :: bufr_in(:)
character*(*), intent(in),    optional  :: bufrfile_in(:)

INTEGER(KIND=JPIM),       intent(out),    optional, TARGET :: bufr_out(:)
character*(*), intent(inout),  optional :: bufrfile_out

REAL(KIND=JPRB),          intent(in), optional    :: ddr_in(:)
REAL(KIND=JPRB),          intent(inout), optional, TARGET :: cma_in(:)
character*(*), intent(in), optional    :: cmafile_in(:)

REAL(KIND=JPRB),          intent(out), optional   :: ddr_out(:)
REAL(KIND=JPRB),          intent(out), optional, TARGET   :: cma_out(:)
character*(*), intent(inout), optional :: cmafile_out

!**** PROGRAM mapsort

!     Sami Saarinen, ECMWF,  14/6/95 (1st revision)
!                           17/10/95 (2nd, partially rewritten revision)

!**   PURPOSE
!     -------

!     Acts as a main driver program for the observation sorting.

!     Reads and writes several observation handling related files like:

!     - NAMELIST (r/o)
!     - CMAFILE
!     - BUFRFILE

!     After input phase ECMA+BUFR or CCMA-only data is reshuffled
!     between processors to get such a geographical distribution
!     of observation data which well load balanced in the subsequent
!     IFS/Screening or IFS/Minimization steps.

!     Observation type derives (mainly) the amount of work to do in the
!     subsequent steps.

!**   METHOD
!     ------

!     A NAMELIST -file is read which contains the control flow of
!     reading/writing as well as sorting the files/data.

!     Then, for each CMA to be read, the first DDR-block is extracted
!     to get information about such things like # of obs, and
!     CMA-length.
!     After that CMA-files are read into the memory (CMA-array).

!     The program can handle only in-core situations ie. there must
!     be enough memory to store all per processors CMA- and BUFR-data.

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
#include "read_cma.h"
#include "write_cma.h"
#include "update_ddr.h"
#include "sort_prepare.h"
#include "obs_sort.h"
#include "cma_traffic_info.h"
#include "cma_shuffle.h"
#include "memory_usage.h"
#include "read_bufr.h"
#include "write_bufr.h"
#include "bufr_traffic_info.h"
#include "bufr_shuffle.h"
#include "ifs_write.h"
#include "print_obs.h"
#include "dump_namelist.h"
#include "optimal_msglen.h"
#include "vmapsort.h"
#include "bufr_ptrlen_update.h"
END INTERFACE

!-----------------------------------------------------------------------
!**   Variable declarations

character(len=MAXFILENAME_LEN) filename(1)
character(len=11) title(11)
logical is_hollerith(11)

logical LL_INPUT_PTR, LL_PER_PROC, LL_PRINT_REFTIMES
logical LL_SORT_BRANCH

logical alloc_input_cma
logical alloc_output_cma
logical alloc_input_bufr
logical alloc_output_bufr

INTEGER(KIND=JPIM) :: ddrlength
INTEGER(KIND=JPIM) :: cmalength, bufrlength
INTEGER(KIND=JPIM) :: new_cmalength, new_bufrlength
INTEGER(KIND=JPIM) :: cmanobs, bufrnobs
INTEGER(KIND=JPIM) :: new_cmanobs, new_bufrnobs
INTEGER(KIND=JPIM) :: dim1_obs, k_obs, global_nobs, global_nobs_bufr
INTEGER(KIND=JPIM) :: kmax_msglen, size_per_item, iflag
INTEGER(KIND=JPIM) :: max_report_len
INTEGER(KIND=JPIM) :: proposed_len, old_len

INTEGER(KIND=JPIM), parameter :: max_obstype    = JPMXOTP
INTEGER(KIND=JPIM) :: max_ddrs

INTEGER(KIND=JPIM) :: concat_PE_cma, concat_PE_bufr

!-----------------------------------------------------------------------
!**   Allocatable arrays

REAL(KIND=JPRB) :: CMA_DDRS(NLENCD1+NLENCD2, 0:MAXFILES)

INTEGER(KIND=JPIM), allocatable :: CMA_INPUT_PTR(:)
!--      real   , allocatable :: CMA_INPUT_ARRAY(:)
REAL(KIND=JPRB)   , POINTER :: CMA_INPUT_ARRAY(:)

!--      real   , allocatable :: CMA_OUTPUT_ARRAY(:)
REAL(KIND=JPRB)   , POINTER :: CMA_OUTPUT_ARRAY(:)

INTEGER(KIND=JPIM), allocatable :: BUFR_INPUT_PTR(:)
INTEGER(KIND=JPIM), allocatable :: BUFR_INPUT_LEN(:)
!--      integer, allocatable :: BUFR_INPUT_ARRAY(:)
INTEGER(KIND=JPIM), POINTER :: BUFR_INPUT_ARRAY(:)

INTEGER(KIND=JPIM), allocatable :: BUFR_OUTPUT_LEN(:)
!--      integer, allocatable :: BUFR_OUTPUT_ARRAY(:)
INTEGER(KIND=JPIM), POINTER :: BUFR_OUTPUT_ARRAY(:)

INTEGER(KIND=JPIM), allocatable :: OBS(:,:)

logical, save :: first_time = .TRUE.

!-----------------------------------------------------------------------
!**   Automatic arrays

INTEGER(KIND=JPIM) ::  SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM) ::  RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM) ::  split_box(4,vnprocA,vnprocB,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM) ::  number_of_obs_per_box(vnprocA,vnprocB,NUM_TIME_SLOTS)
REAL(KIND=JPRB) ::     box_weight(vnprocA,vnprocB,NUM_TIME_SLOTS)


if (myproc == 1) write(NULOUT,*)'=== MAPSORT ==='

if (first_time) then
  nullify(CMA_INPUT_ARRAY)
  nullify(CMA_OUTPUT_ARRAY)
  nullify(BUFR_INPUT_ARRAY)
  nullify(BUFR_OUTPUT_ARRAY)
  first_time = .FALSE.
endif

!-----------------------------------------------------------------------
!**   Initialize some variables

info(:) = 0
retcode = 0
new_cmalength = 0
new_cmanobs   = 0
new_bufrlength = 0
new_bufrnobs   = 0
ddrlength      = 0
max_report_len = 0
CMA_DDRS(:,:) = 0
max_ddrs = NMXDDRS

concat_PE_cma  = 0
concat_PE_bufr = 0

if (RUN_TYPE /= 1.and. RUN_TYPE /= 2) then
  retcode = -1
  goto 1996
endif

!-----------------------------------------------------------------------
!**   Print information about optional arguments

write(log_io,*) 'MAPSORT: Information about optional arguments'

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

if (present(DDR_IN)) then
  write(log_io,*) 'DDR_IN present; size=',size(DDR_IN)
else
  write(log_io,*) 'DDR_IN not present'
endif

if (present(CMA_IN)) then
  write(log_io,*) 'CMA_IN present; size=',size(CMA_IN)
else
  write(log_io,*) 'CMA_IN not present'
endif

if (present(CMAFILE_IN)) then
  write(log_io,*) 'CMAFILE_IN present; size=',size(CMAFILE_IN)
else
  write(log_io,*) 'CMAFILE_IN not present'
endif

if (present(DDR_OUT)) then
  write(log_io,*) 'DDR_OUT present; size=',size(DDR_OUT)
else
  write(log_io,*) 'DDR_OUT not present'
endif

if (present(CMA_OUT)) then
  write(log_io,*) 'CMA_OUT present; size=',size(CMA_OUT)
else
  write(log_io,*) 'CMA_OUT not present'
endif

if (present(CMAFILE_OUT)) then
  write(log_io,*) 'CMAFILE_OUT present'
else
  write(log_io,*) 'CMAFILE_OUT not present'
endif

write(log_io,*)

!-----------------------------------------------------------------------
!**   Set number of input and output files

if (present(cmafile_in)) then
  NUM_INPUT_FILES = size(cmafile_in)
  if (NUM_INPUT_FILES > MAXFILES) then
    write(log_io,*)&
     &'MAPSORT: Number of input files exceeds precompiled maximum =',&
     &MAXFILES
    call endrun
  endif
else
  NUM_INPUT_FILES = 0
endif

if (RUN_TYPE == 1) then
  if (present(cmafile_in) .and. present(bufrfile_in)) then
    if (size(cmafile_in) /= size(bufrfile_in)) then
      write(log_io,*)&
       &'MAPSORT: Number of CMA- and BUFR-input files disagree'
      call endrun
    endif
    NUM_INPUT_FILES = size(cmafile_in)
    if (NUM_INPUT_FILES > MAXFILES) then
      write(log_io,*)&
       &'MAPSORT: Number of input files exceeds precompiled maximum =',&
       &MAXFILES
      call endrun
    endif
  else
    NUM_INPUT_FILES = 0
  endif
endif

if (present(cmafile_out)) then
  NUM_OUTPUT_FILES = 1
else
  NUM_OUTPUT_FILES = 0
endif

if (RUN_TYPE == 1) then
  if (present(bufrfile_out)) then
    NUM_OUTPUT_FILES = 1
  else
    NUM_OUTPUT_FILES = 0
  endif
endif

!-----------------------------------------------------------------------
!**   Expand input CMA- and BUFR-filenames to get rid of '%':s

if (NUM_INPUT_FILES > 0) then
  if (present(cmafile_in)) then
    CMA_INPUT(1:NUM_INPUT_FILES) = cmafile_in(:)
  else if (NUM_INPUT_FILES == 1) then
    CMA_INPUT(1) = 'CMA_in.%p'
  else
    CMA_INPUT(1) = 'CMA_in#%s.%p'
  endif

  CALL expand_string(myproc, nproc,0, 0, CMA_INPUT(1:NUM_INPUT_FILES))

  if (RUN_TYPE == 1) then
    if (present(bufrfile_in)) then
      BUFR_INPUT(1:NUM_INPUT_FILES) = bufrfile_in(:)
    else if (NUM_INPUT_FILES == 1) then
      BUFR_INPUT(1) = 'BUFR_in.%p'
    else
      BUFR_INPUT(1) = 'BUFR_in#%s.%p'
    endif

    CALL expand_string(myproc, nproc,0, 0, BUFR_INPUT(1:NUM_INPUT_FILES))

  endif

endif

!-----------------------------------------------------------------------
!**   Expand output CMA- and BUFR-filenames to get rid of '%':s

if (NUM_OUTPUT_FILES > 0) then
  if (present(cmafile_out)) then
    CMA_OUTPUT(1:NUM_OUTPUT_FILES) = cmafile_out
  else if (NUM_OUTPUT_FILES == 1) then
    CMA_OUTPUT(1) = 'CMA_out.%p'
  else
    CMA_OUTPUT(1) = 'CMA_out#%s.%p'
  endif

  CALL expand_string(myproc, nproc,0, 0, CMA_OUTPUT(1:NUM_OUTPUT_FILES))

  if (present(cmafile_out)) then
    cmafile_out = CMA_OUTPUT(1)
  endif

  if (RUN_TYPE == 1) then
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

endif

!-----------------------------------------------------------------------
!**   Check if the virtual PE handling is eventually turned ON

if (is_virtual) then
  write(log_io,*)'*** Warning in MAPSORT: Virtual PEs have been activated'
  write(log_io,*)'    Therefore  (1) Only CMA-data re-distribution needed;'
  write(log_io,*)'               (2) No BUFR-files will be shuffled;'
  write(log_io,*)&
   &'               (3) OBS-table dump to "'//trim(OBSMAP_OUTPUT)//&
   &'"-file is activated.'
endif

!-----------------------------------------------------------------------
!**   Dump some NAMELISTs

CALL dump_namelist(log_io,'NAM_SORT')
CALL dump_namelist(log_io,'NAM_STDIN')

!-----------------------------------------------------------------------
!**   Precheck the CMA and (possible) BUFR-file(s)

if (VERIFY_RUN) then
  write(log_io,*)'*** Warning in MAPSORT: This a verification run'
endif

if (RUN_TYPE == 1) then
  CALL precheck(log_io, DDR_IN=ddr_in, BUFR_IN=bufr_in)
else
  CALL precheck(log_io, DDR_IN=ddr_in)
endif

!-----------------------------------------------------------------------
!**   Determine size of the CMA-input data arrays

CMA_TOTAL_LEN(1)   = sum(CMA_DATALEN(0:NUM_INPUT_FILES,1))
CMA_TOTAL_NOBS(1)  = sum(CMA_NOBS(0:NUM_INPUT_FILES,1))

ddrlength = size(CMA_DDRS,dim=1)
if (present(ddr_in) .and. present(cma_in)) then
  ddrlength  = size(ddr_in)
endif
cmalength  = CMA_TOTAL_LEN(1)
cmanobs    = CMA_TOTAL_NOBS(1)

!-----------------------------------------------------------------------
!**   Print information

write(log_io,*)'MAPSORT: Memory needed for CMA-input processing:'
write(log_io,*)'         Total DDR-length =',ddrlength
write(log_io,*)'         CMA-array length =',cmalength
write(log_io,*)'         # of local obs.  =',cmanobs

!-----------------------------------------------------------------------
!**   Allocate memory for CMA-processing

if (present(ddr_in)) then
  if (size(CMA_DDRS,dim=1) == size(ddr_in)) then
    CMA_DDRS(:,0) = ddr_in(:)
  else
    write(log_io,*) '*** Error in MAPSORT: CMA input DDR-length mismatch'
    write(log_io,*) 'Input DDR-length (total) = ',size(ddr_in)
    write(log_io,*) '         Predefined size = ',size(CMA_DDRS,dim=1)
    call endrun
  endif
endif

alloc_input_cma = (.not. present(cma_in) .or. NUM_INPUT_FILES > 0)

if (alloc_input_cma) then
  ALLOCATE(CMA_INPUT_ARRAY(cmalength))
  size_per_item = sizeof_real
else
  CMA_INPUT_ARRAY => cma_in
  size_per_item = 0
endif

call ALLOCATE_MSG(log_io,&
     &'CMA_INPUT_ARRAY',size_per_item,&
     &size(CMA_INPUT_ARRAY),shape(CMA_INPUT_ARRAY))

if (present(cma_in) .and. alloc_input_cma) then
  CMA_INPUT_ARRAY(1:size(cma_in)) = cma_in(:)
endif

ALLOCATE(CMA_INPUT_PTR(cmanobs))
call ALLOCATE_MSG(log_io,&
     &'CMA_INPUT_PTR',sizeof_int,&
     &size(CMA_INPUT_PTR),shape(CMA_INPUT_PTR))


!-----------------------------------------------------------------------
!**   Read CMA and calculate global number of observations

global_nobs = 0
k_obs = 0

LL_INPUT_PTR      = .TRUE.
LL_PER_PROC       = .TRUE.
LL_PRINT_REFTIMES = .TRUE.

CALL read_cma(&
     &log_io,&
     &LL_INPUT_PTR, LL_PER_PROC, LL_PRINT_REFTIMES,&
     &1, NUM_INPUT_FILES,&
     &ddrlength,&
     &cmalength, cmanobs,&
     &CMA_DDRS, CMA_INPUT_ARRAY, CMA_INPUT_PTR,&
     &global_nobs, k_obs)

write(log_io,*)'         k_obs            =',k_obs

!-----------------------------------------------------------------------
!**   Allocate memory for OBS-table

dim1_obs = jp_key_maxkey
ALLOCATE(OBS(dim1_obs, global_nobs))
call ALLOCATE_MSG(log_io,'OBS',sizeof_int,size(OBS), shape(OBS))

!-----------------------------------------------------------------------
!**   Prepare for sort

CALL sort_prepare(&
     &log_io,&
     &cmalength, CMA_INPUT_ARRAY, CMA_INPUT_PTR,&
     &cmanobs,&
     &obs, dim1_obs, k_obs, global_nobs)

!-----------------------------------------------------------------------
!**   Sort OBS-table

CALL obs_sort(&
     &log_io,&
     &min_obstype, max_obstype,&
     &cmanobs,&
     &obs, dim1_obs, k_obs, global_nobs,&
     &split_box, number_of_obs_per_box,&
     &box_weight)

k_obs = 0

!-----------------------------------------------------------------------
!**   Finish at this stage if run is the "virtual PE" -type one

if (is_virtual) then
  write(log_io,*) 'MAPSORT: Virtual PE-processing requested'

  call vmapsort(log_io, info, retcode,&
   &obs, &
   &CMA_INPUT_ARRAY, CMA_INPUT_PTR,&
   &split_box, number_of_obs_per_box, box_weight,&
   &CMA_DDRS, cmafile_out)

  goto 8888
endif

!-----------------------------------------------------------------------
!**   Calculate size of the new local CMA and number of obs.
!     Get also information how many messages are to be sent between
!     each processor pair in turn

LL_SORT_BRANCH = .TRUE.

CALL cma_traffic_info(&
     &log_io,&
     &LL_SORT_BRANCH,&
     &obs, dim1_obs, global_nobs,&
     &cmalength, cmanobs,&
     &SEND_TRAFFIC, RECV_TRAFFIC,&
     &new_cmalength, new_cmanobs)

!-----------------------------------------------------------------------
!**   Print some obs to stdout after CMA_TRAFFIC_INFO

title(:) = ' '
is_hollerith(:) = .FALSE.

title(1) = '   Latitude'
title(2) = '  Longitude'
title(3) = 'Seqno+TSLOT'
title(4) = 'Owner proc.'
title(5) = 'Dest. proc.'
title(6) = 'CMA-pointer'
title(7) = 'Report len.'
title(8) = '    Obstype'

if (jp_key_j > 0) title(jp_key_j) = '  J-pointer'

if (jp_key_statid_part1 > 0) then
  title(jp_key_statid_part1) = '  SID-part1'
  is_hollerith(jp_key_statid_part1:jp_key_statid_part1) = .TRUE.
endif

if (jp_key_statid_part2 > 0) then
  title(jp_key_statid_part2) = '  SID-part2'
  is_hollerith(jp_key_statid_part2:jp_key_statid_part2) = .TRUE.
endif

CALL print_obs(log_io, PRINT_NFIRST_OBS,&
     &'*** After mods made in CMA_TRAFFIC_INFO ***',&
     &obs, dim1_obs, global_nobs,&
     &title, is_hollerith)

!-----------------------------------------------------------------------
!**   Write information for IFS purposes to aid its obs. memory alloc

CALL ifs_write(&
     &log_io,&
     &min_obstype, max_obstype,&
     &obs, dim1_obs, global_nobs,&
     &split_box, number_of_obs_per_box,&
     &box_weight)

!-----------------------------------------------------------------------
!**   Check whether sorting is bypassed completely

if (.not. SORT_DATA) then
  write(log_io,*)&
   &'*** Warning in MAPSORT: Shuffling will be completely bypassed'
  SHUFFLE_CMA  = .FALSE.
  SHUFFLE_BUFR = .FALSE.
endif

!-----------------------------------------------------------------------
!**   Allocate memory for CMA-data to be received

if (present(cma_out)) then
  if (new_cmalength > size(cma_out)) then
    alloc_output_cma = .TRUE.
  else
    alloc_output_cma = .FALSE.
  endif
else
  alloc_output_cma = .TRUE.
endif

if (alloc_output_cma) then
  size_per_item = sizeof_real
  if (SHUFFLE_CMA) then
    if ( NPROC == 1.and. NUM_TIME_SLOTS == 1 ) then
      CMA_OUTPUT_ARRAY => CMA_INPUT_ARRAY
      size_per_item = 0
      alloc_output_cma = .FALSE.
    else
      ALLOCATE(CMA_OUTPUT_ARRAY(new_cmalength))
    endif
  else
    ALLOCATE(CMA_OUTPUT_ARRAY(0))
  endif
else
  CMA_OUTPUT_ARRAY => cma_out
  size_per_item = 0
endif

call ALLOCATE_MSG(log_io,&
     &'CMA_OUTPUT_ARRAY',size_per_item,&
     &size(CMA_OUTPUT_ARRAY),shape(CMA_OUTPUT_ARRAY))

!-----------------------------------------------------------------------
!**   Shuffle CMA-data

if (SHUFFLE_CMA) then
  if (  (cmalength == 0.and. new_cmalength == 0) .or.&
   &.not. ASSOCIATED(CMA_INPUT_ARRAY, CMA_OUTPUT_ARRAY)) then
    proposed_len = ((new_cmalength + nproc - 1) / nproc ) * sizeof_real

    CALL optimal_msglen(log_io,MAX_MSGLEN, proposed_len,old_len)

    kmax_msglen = MAX_MSGLEN/sizeof_real

    CALL cma_shuffle(&
     &log_io,&
     &kmax_msglen,&
     &1, NUM_TIME_SLOTS,&
     &obs, dim1_obs, global_nobs,&
     &cmalength, cmanobs,&
     &CMA_INPUT_ARRAY,&
     &SEND_TRAFFIC, RECV_TRAFFIC,&
     &new_cmalength, new_cmanobs,&
     &CMA_OUTPUT_ARRAY)

    MAX_MSGLEN = old_len
  else
    write(log_io,*)&
     &'*** Warning in MAPSORT: Shuffling of CMA-data is bypassed,',&
     &' although SHUFFLE_CMA was TRUE.'
    write(log_io,*)'    Reason: INPUT and OUTPUT CMA-buffers were the same'
  endif
else
  write(log_io,*)&
   &'*** Warning in MAPSORT: Shuffling of CMA-data is bypassed,',&
   &' since SHUFFLE_CMA was set to FALSE.'
endif

!-----------------------------------------------------------------------
!**   Write out CMA-data

if (SHUFFLE_CMA) then

  if (present(ddr_in)) CMA_DDRS(:,1) = ddr_in(:)
  CALL update_ddr(&
   &log_io,&
   &.TRUE.,            &! The existing timeslot data has to be altered
   &ddrlength,&
   &new_cmalength, new_cmanobs,&
   &CMA_DDRS, CMA_OUTPUT_ARRAY,&
   &myproc)

  max_report_len = maxreplen

endif

if (SHUFFLE_CMA .and. NUM_OUTPUT_FILES > 0) then

  CALL write_cma(log_io, ddrlength,new_cmalength,CMA_DDRS, CMA_OUTPUT_ARRAY)

else

  NUM_OUTPUT_FILES = 0

endif

!-----------------------------------------------------------------------
!**   Release memory allocated by the CMA data structures

8888 continue

if (present(ddr_out)) then
  ddr_out(:) = CMA_DDRS(:,1)
endif

if (alloc_input_cma) then
  if (ASSOCIATED(CMA_INPUT_ARRAY))  then
    call memory_usage(log_io,'CMA_INPUT_ARRAY',&
     &-size(CMA_INPUT_ARRAY),sizeof_real)
    DEALLOCATE(CMA_INPUT_ARRAY)
    nullify(CMA_INPUT_ARRAY)
  endif
endif

if (allocated(CMA_INPUT_PTR))    then
  call memory_usage(log_io,'CMA_INPUT_PTR',-size(CMA_INPUT_PTR),sizeof_int)
  DEALLOCATE(CMA_INPUT_PTR)
endif

if (alloc_output_cma) then
  if (ASSOCIATED(CMA_OUTPUT_ARRAY))  then
    call memory_usage(log_io,'CMA_OUTPUT_ARRAY',&
     &-size(CMA_OUTPUT_ARRAY),sizeof_real)
    DEALLOCATE(CMA_OUTPUT_ARRAY)
    nullify(CMA_OUTPUT_ARRAY)
  endif
endif

!-----------------------------------------------------------------------
!**   Do (almost) the same for the BUFR-data if requested

if (RUN_TYPE == 2) goto 9999

BUFR_TOTAL_LEN(1)  = sum(BUFR_DATALEN(0:NUM_INPUT_FILES,1))
BUFR_TOTAL_NOBS(1) = sum(BUFR_NOBS(0:NUM_INPUT_FILES,1))
BUFR_TOTAL_LEN(1)  = BUFR_TOTAL_LEN(1) + BUFR_TOTAL_NOBS(1)

bufrlength = BUFR_TOTAL_LEN(1)
bufrnobs   = BUFR_TOTAL_NOBS(1)

!-----------------------------------------------------------------------
!**   Print information

write(log_io,*)'MAPSORT: Memory needed for BUFR-input processing:'
write(log_io,*)'         BUFR-array      =',bufrlength
write(log_io,*)'         # of local obs. =',bufrnobs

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

global_nobs_bufr = 0

CALL read_bufr(&
     &log_io,&
     &bufrlength, bufrnobs,&
     &BUFR_INPUT_ARRAY, BUFR_INPUT_PTR, BUFR_INPUT_LEN,&
     &global_nobs_bufr)

if (global_nobs_bufr /= global_nobs) then
  write(log_io,*)'*** Error in MAPSORT: Global # of BUFR-obs. '//&
   &'different from global # of CMA-obs.'
  write(log_io,*)'global_nobs_bufr=',global_nobs_bufr
  write(log_io,*)'global_nobs     =',global_nobs
  CALL endrun
endif

write(log_io,*)'MAPSORT: Memory used for BUFR-input processing:'
write(log_io,*)'         BUFR-array      =',bufrlength
write(log_io,*)'         # of local obs. =',bufrnobs

!-----------------------------------------------------------------------
!**   Update OBS-table with the latest (ptr,len)-pair on every PE
!     and then communicate it over to get a global view

CALL bufr_ptrlen_update(&
     &log_io,&
     &bufrnobs,&
     &BUFR_INPUT_PTR, BUFR_INPUT_LEN,&
     &obs, dim1_obs, global_nobs)

!-----------------------------------------------------------------------
!**   Calculate size of the new local BUFR and number of obs.
!     Get also information how many messages are to be sent between
!     each processor pair in turn

CALL bufr_traffic_info(&
     &log_io,&
     &obs, dim1_obs, global_nobs,&
     &bufrlength, bufrnobs,&
     &SEND_TRAFFIC, RECV_TRAFFIC,&
     &new_bufrlength, new_bufrnobs)

if (new_bufrnobs /= new_cmanobs) then
  write(log_io,*)'*** Error in MAPSORT: New # of BUFR-obs. '//&
   &'different from new # of CMA-obs.'
  write(log_io,*)'new_bufrnobs=',new_bufrnobs
  write(log_io,*)'new_cmanobs =',new_cmanobs
  CALL endrun
endif

!-----------------------------------------------------------------------
!**   Print some obs to stdout after BUFR_TRAFFIC_INFO

title(6) = 'BUFR-pointr'
title(7) = 'Msg. length'

CALL print_obs(log_io, PRINT_NFIRST_OBS,&
     &'*** After mods made in BUFR_TRAFFIC_INFO ***',&
     &obs, dim1_obs, global_nobs,&
     &title, is_hollerith)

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

ALLOCATE(BUFR_OUTPUT_LEN(new_bufrnobs))
call ALLOCATE_MSG(log_io,&
     &'BUFR_OUTPUT_LEN',sizeof_int,&
     &size(BUFR_OUTPUT_LEN),shape(BUFR_OUTPUT_LEN))

!-----------------------------------------------------------------------
!**   Shuffle BUFR-data

if (SHUFFLE_BUFR) then
  if (  (bufrlength == 0.and. new_bufrlength == 0) .or.&
   &.not. ASSOCIATED(BUFR_INPUT_ARRAY, BUFR_OUTPUT_ARRAY)) &
   &then
    proposed_len = ((new_bufrlength + nproc - 1) / nproc ) * sizeof_int

    CALL optimal_msglen(log_io,MAX_MSGLEN, proposed_len,old_len)

    kmax_msglen = MAX_MSGLEN/sizeof_int

    CALL bufr_shuffle(&
     &log_io,&
     &kmax_msglen,&
     &1, NUM_TIME_SLOTS,&
     &obs, dim1_obs, global_nobs_bufr,&
     &bufrlength, bufrnobs,&
     &BUFR_INPUT_ARRAY, BUFR_INPUT_LEN,&
     &SEND_TRAFFIC, RECV_TRAFFIC,&
     &new_bufrlength, new_bufrnobs,&
     &BUFR_OUTPUT_ARRAY, BUFR_OUTPUT_LEN,&
     &1)

    MAX_MSGLEN = old_len
  else
    write(log_io,*)&
     &'*** Warning in MAPSORT: Shuffling of BUFR-data is bypassed,',&
     &' although SHUFFLE_BUFR was TRUE.'
    write(log_io,*)&
     &'    Reason: INPUT and OUTPUT BUFR-buffers were the same'
    BUFR_OUTPUT_LEN(:) = BUFR_INPUT_LEN(:)
  endif
else
  write(log_io,*)&
   &'*** Warning in MAPSORT: Shuffling of BUFR-data is bypassed,',&
   &' since SHUFFLE_BUFR was set to FALSE.'
endif

!-----------------------------------------------------------------------
!**   Write out BUFR-data

if (SHUFFLE_BUFR .and. NUM_OUTPUT_FILES > 0) then

  CALL write_bufr(log_io, new_bufrlength,BUFR_OUTPUT_ARRAY)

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

if (allocated(BUFR_OUTPUT_LEN))    then
  call memory_usage(log_io,'BUFR_OUTPUT_LEN',&
   &-size(BUFR_OUTPUT_LEN),sizeof_int)
  DEALLOCATE(BUFR_OUTPUT_LEN)
endif

!-----------------------------------------------------------------------
!**   Deallocate the rest of the allocated memory and finish up

9999 continue

if (allocated(OBS)) then
  call memory_usage(log_io,'OBS',-size(OBS),sizeof_int)
  DEALLOCATE(OBS)
endif

if (is_virtual) return

1996 continue

!-----------------------------------------------------------------------
!**   Fill the info vector

iflag = 0

if (retcode == 0) then
  if (RUN_TYPE == 1) then
    if (present(bufr_out)) then
      if (new_bufrlength <= size(bufr_out)) iflag = IOR(iflag,1)
    endif

    if ( present(bufrfile_out) .and. NUM_OUTPUT_FILES > 0 ) then
!--To be activated--
!               concat_PE_bufr = 0
!               if (USE_NEWBUFRIO) then
!                  call bufr_get_concat_byname(
!     $                 bufrfile_out, concat_PE_bufr)
!               if ( concat_PE_bufr < 0 .or. 
!     $              concat_PE_bufr > nproc ) concat_PE_bufr = 0
!               endif
!---
      if ( concat_PE_bufr == 0.or. concat_PE_bufr == myproc ) then
        iflag = IOR(iflag,2)
      endif
    endif
  endif

  if (present(cma_out)) then
    if (present(ddr_out)) then
      if (ddrlength <= size(ddr_out)) iflag = IOR(iflag,4)
    endif
    if (new_cmalength <= size(cma_out)) iflag = IOR(iflag,8)
  endif

  if ( present(cmafile_out) .and. NUM_OUTPUT_FILES > 0 ) then
    concat_PE_cma = 0
    if (USE_NEWCMAIO) then
      call cma_get_concat_byname(cmafile_out, concat_PE_cma)
      if ( concat_PE_cma < 0.or.&
       &concat_PE_cma > nproc ) concat_PE_cma = 0
    endif
    if ( concat_PE_cma == 0.or. concat_PE_cma == myproc ) then
      iflag = IOR(iflag,16)
    endif
  endif
endif

info(1) = iflag
info(2) = new_bufrlength
info(3) = new_bufrnobs
info(4) = new_cmanobs
info(5) = new_cmalength
info(6) = max_ddrs
info(7) = ddrlength
info(8) = max_report_len

END SUBROUTINE mapsort
