      SUBROUTINE matchup(log_io, info, retcode,
     $     ccmafile_in,
     $     ecmafile_in,
     $     ccma_ddr, ccma,
     $     ecma_ddr, ecma,
     $     cmafile_out)



      USE PARCONST , ONLY : MAXFILES
      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,MAX_MSGLEN
      USE YOMSIZEOF, ONLY : SIZEOF_INT,SIZEOF_REAL
      USE YOMSTDIN , ONLY : NULOUT   ,RUN_TYPE ,OUT_OF_CORE_ECMA,
     &            SHUFFLE_CMA,MATCHUP_DATA,MAX_IOBUFLEN,NUM_INPUT_FILES,
     &            NUM_OUTPUT_FILES,NUM_TIME_SLOTS,CMA_DATALEN,CMA_NOBS ,
     &            CMA_TOTAL_LEN,CMA_TOTAL_NOBS,MAXREPLEN,CMA_INPUT,
     &            CMA_OUTPUT
      USE PARCMA   , ONLY : JPMXOTP
      USE YOMCMA   , ONLY : NMXDDRS
      USE YOMCMDDR , ONLY : NLENCD1  ,NLENCD2
      USE strhandler, only : expand_string


      implicit none
      integer, intent(in)  :: log_io
      integer, intent(out) :: info(:), retcode
      character(len=*), intent(in)           :: ccmafile_in(:)
      character(len=*), intent(in)           :: ecmafile_in(:)

      real,          intent(in),    optional :: ccma_ddr(:)
      real,          intent(in),    optional, TARGET :: ccma(:)

      real,          intent(inout), optional :: ecma_ddr(:)
      real,          intent(inout), optional, TARGET :: ecma(:)

      character*(*), intent(inout), optional :: cmafile_out
! === END OF INTERFACE BLOCK ===
c
c**   NOTES
c     -----
c
c     This is coded in Fortran-90
c
c-----------------------------------------------------------------------
c23456789012345678901234567890123456789012345678901234567890123456789012
c        1         2         3         4         5         6         7
c-----------------------------------------------------------------------



      INTERFACE
#include "precheck.h"
#include "allocate_msg.h"
#include "read_cma.h"
#include "write_cma.h"
#include "matchup_prepare.h"
#include "obs_matchup.h"
#include "cma_traffic_info.h"
#include "cma_shuffle.h"
#include "memory_usage.h"
#include "matchup_perform.h"
#include "cma2cma.h"
#include "update_ddr.h"
#include "dump_namelist.h"
#include "optimal_msglen.h"
      END INTERFACE

      INTERFACE SETPARAM_OBSORT
#include "int_setparam_obsort.h"
      END INTERFACE

c-----------------------------------------------------------------------
c**   Variable declarations

      logical LL_INPUT_PTR, LL_PER_PROC, LL_PRINT_REFTIMES
      logical LL_SORT_BRANCH
      logical CCMA_FLAG

      logical alloc_input_ccma, alloc_input_ecma
      logical alloc_output_ccma
      
      integer ddrlength, ecma_case
      integer Ccmalength, Ccmanobs
      integer Ecmalength, Ecmanobs
      integer new_Ccmalength, new_Ccmanobs
      integer dim1_obs_Ccma, k_obs_Ccma, global_nobs_Ccma
      integer dim1_obs_Ecma, k_obs_Ecma,  local_nobs_Ecma
      integer kmax_msglen, size_per_item, iflag
      integer max_report_len, iret
      integer j, input, output, i_info(0), error_code
      integer proposed_len, old_len

      integer nCcma_files, nEcma_files

      integer, parameter :: max_obstype    = JPMXOTP
      integer max_ddrs

c-----------------------------------------------------------------------
c**   Allocatable arrays

      real CMA_DDRS(NLENCD1+NLENCD2, 0:MAXFILES)

      integer, allocatable :: CCMA_INPUT_PTR(:)

c--      real   , allocatable :: CCMA_INPUT_ARRAY(:)
      real   , POINTER :: CCMA_INPUT_ARRAY(:)
c--      real   , allocatable :: CCMA_OUTPUT_ARRAY(:)
      real   , POINTER :: CCMA_OUTPUT_ARRAY(:)

      integer, allocatable :: ECMA_INPUT_PTR(:)
c--      real   , allocatable :: ECMA_INPUT_ARRAY(:)
      real   , POINTER :: ECMA_INPUT_ARRAY(:)

      integer, allocatable :: OBS_CCMA(:,:)
      integer, allocatable :: OBS_ECMA(:,:)

c-----------------------------------------------------------------------
c**   Automatic arrays

      integer  SEND_TRAFFIC(2,nproc,1) ! NUM_TIME_SLOTS eventually --> 1
      integer  RECV_TRAFFIC(2,nproc,1) ! NUM_TIME_SLOTS eventually --> 1

      
      if (myproc == 1) write(NULOUT,*)'=== MATCHUP ==='

c-----------------------------------------------------------------------
c**   Initialize some variables

      info(:) = 0
      retcode = 0
      Ecmalength = 0
      Ecmanobs   = 0
      ddrlength      = 0
      max_report_len = 0
      CMA_DDRS(:,:) = 0
      max_ddrs = NMXDDRS

      if (RUN_TYPE /= 3) then
         retcode = -1
         goto 1996
      endif

c-----------------------------------------------------------------------
c**   Print information about optional arguments

      write(log_io,*) 'MATCHUP: Information about optional arguments'

      if (present(CCMA_DDR)) then
         write(log_io,*) 'CCMA_DDR present; size=',size(CCMA_DDR)
      else
         write(log_io,*) 'CCMA_DDR not present'
      endif

      if (present(CCMA)) then
         write(log_io,*) 'CCMA present; size=',size(CCMA)
      else
         write(log_io,*) 'CCMA not present'
      endif

      if (present(ECMA_DDR)) then
         write(log_io,*) 'ECMA_DDR present; size=',size(ECMA_DDR)
      else
         write(log_io,*) 'ECMA_DDR not present'
      endif

      if (present(ECMA)) then
         write(log_io,*) 'ECMA present; size=',size(ECMA)
      else
         write(log_io,*) 'ECMA not present'
      endif

      write(log_io,*) 'CCMAFILE_IN : size=',size(CCMAFILE_IN)
      write(log_io,*) 'ECMAFILE_IN : size=',size(ECMAFILE_IN)

      if (present(CMAFILE_OUT)) then
         write(log_io,*) 'CMAFILE_OUT present'
      else
         write(log_io,*) 'CMAFILE_OUT not present'
      endif

      write(log_io,*)

c-----------------------------------------------------------------------
c**   Set number of input and output files

      nCcma_files = size(Ccmafile_in)
      nEcma_files = size(Ecmafile_in)

      NUM_INPUT_FILES = nCcma_files + nEcma_files
      
      if (NUM_INPUT_FILES > MAXFILES) then
         write(log_io,*)
     $   'MATCHUP: Number of input files exceeds precompiled maximum =',
     $        MAXFILES
         call endrun
      endif

      if (present(cmafile_out)) then
         NUM_OUTPUT_FILES = 1
      else
         NUM_OUTPUT_FILES = 0
      endif

c-----------------------------------------------------------------------
c**   Expand input CMA-filenames to get rid of '%':s

      if (NUM_INPUT_FILES > 0) then
         j = nCcma_files
         CMA_INPUT(1:j)               = Ccmafile_in(:)
         CMA_INPUT(j+1:j+nEcma_files) = Ecmafile_in(:)

         CALL expand_string(
     $        myproc, nproc,
     $        0, 0, 
     $        CMA_INPUT(1:NUM_INPUT_FILES))
      endif

c-----------------------------------------------------------------------
c**   Expand output CMA- and BUFR-filenames to get rid of '%':s

      if (NUM_OUTPUT_FILES > 0) then
         if (present(cmafile_out)) then
            CMA_OUTPUT(1:NUM_OUTPUT_FILES) = cmafile_out
         else if (NUM_OUTPUT_FILES == 1) then
            CMA_OUTPUT(1) = 'CMA_out.%p'
         else
            CMA_OUTPUT(1) = 'CMA_out#%s.%p'
         endif

         CALL expand_string(
     $        myproc, nproc,
     $        0, 0, 
     $        CMA_OUTPUT(1:NUM_OUTPUT_FILES))

         if (present(cmafile_out)) then
            cmafile_out = CMA_OUTPUT(1)
         endif
      endif

c-----------------------------------------------------------------------
c**   Dump some NAMELISTs

      CALL dump_namelist(log_io,'NAM_MATCHUP')
      CALL dump_namelist(log_io,'NAM_STDIN')

c-----------------------------------------------------------------------
c**   Precheck the CMA-files

      CALL precheck(log_io, DDR_IN=ccma_ddr)

c-----------------------------------------------------------------------
c**   Determine size of the CCMA-input data arrays
      
      CMA_TOTAL_LEN(1)   = sum(CMA_DATALEN(0:nCcma_files,1))
      CMA_TOTAL_NOBS(1)  = sum(CMA_NOBS(0:nCcma_files,1))

      ddrlength = size(CMA_DDRS,dim=1)
      if (present(ccma_ddr) .and. present(ccma)) then
         ddrlength  = size(ccma_ddr)
      endif
      Ccmalength  = CMA_TOTAL_LEN(1)
      Ccmanobs    = CMA_TOTAL_NOBS(1)

c-----------------------------------------------------------------------
c**   Print information

      write(log_io,*)'MATCHUP: Memory needed for CCMA-input processing:'
      write(log_io,*)'         Total DDR-length =',ddrlength
      write(log_io,*)'        CCMA-array length =',Ccmalength
      write(log_io,*)'    # of local CCMA-obs.  =',Ccmanobs

c-----------------------------------------------------------------------
c**   Allocate memory for CCMA-processing

      if (present(ccma_ddr)) then
         if (size(CMA_DDRS,dim=1) == size(ccma_ddr)) then
            CMA_DDRS(:,0) = ccma_ddr(:)
         else
            write(log_io,*) 
     $           '*** Error in MATCHUP: CCMA input DDR-length mismatch'
            write(log_io,*) 
     $           'Input DDR-length (total) = ',size(ccma_ddr)
            write(log_io,*) 
     $           '         Predefined size = ',size(CMA_DDRS,dim=1)
            call endrun
         endif
      endif

      alloc_input_ccma = 
     $     (.not. present(ccma) .or. nCcma_files > 0)

      if (alloc_input_ccma) then
         ALLOCATE(CCMA_INPUT_ARRAY(Ccmalength))
         size_per_item = sizeof_real
      else
         CCMA_INPUT_ARRAY => ccma
         size_per_item = 0
      endif

      call ALLOCATE_MSG(log_io,
     $     'CCMA_INPUT_ARRAY',size_per_item,
     $     size(CCMA_INPUT_ARRAY),shape(CCMA_INPUT_ARRAY))

      if (present(ccma) .and. alloc_input_ccma) then
         CCMA_INPUT_ARRAY(1:size(ccma)) = ccma(:)
      endif

      ALLOCATE(CCMA_INPUT_PTR(0)) ! Note: zero length
      call ALLOCATE_MSG(log_io,
     $     'CCMA_INPUT_PTR',sizeof_int,
     $     size(CCMA_INPUT_PTR),shape(CCMA_INPUT_PTR))

c-----------------------------------------------------------------------
c**   Program will automatically revert back to in-core scheme if 
c     ECMA and its DDR was specified in the input argument list
c

      if ( OUT_OF_CORE_ECMA .and. 
     $     present(ecma)    .and. 
     $     present(ecma_ddr) ) then
            write(log_io,*)
     $  'MATCHUP: Program will switch back to in-core scheme since, '//
     $  'ECMA-array was (also) provided as an array'
         OUT_OF_CORE_ECMA = .FALSE.
      endif

c-----------------------------------------------------------------------
c**   Handle the ECMA-file (a bit tricky)
c
c     We have 3 different cases:
c
c     (1) All ECMA-data is read from file(s) and updated to another.
c         No input ARRAY is provided.
c
c     - space for data is allocated
c     - data is read in
c     - matchup is performed
c     - updated data is written back to file (if output file name is provided)
c     - allocated space is released
c
c     (2) ECMA-data passed in only via input ARRAY in the argument list
c
c     - no space is allocated
c     - no data is read in since it is already in the array
c     - matchup is performed
c     - updated data is written back to file (if output file name is provided)
c     - ARRAY contains updated result upon return
c
c     (3) "Input" array is present, but so is a list of ECMA-files.
c
c     - data is read from files, NOTHING is taken from an array
c     - space is allocated ONLY if the input file(s) do not
c       fit into the input array
c     - matchup is performed
c     - updated data is written back to file (if output file name is provided)
c     - input array contains updated result upon return if
c       there was enough space in the input array
c     - allocated space (if any) is released
c

                                  ecma_case = 1

      if ( present(ecma) .and. present(ecma_ddr) .and.
     $     nEcma_files <  1 ) ecma_case = 2

      if ( present(ecma) .and. present(ecma_ddr) .and.
     $     nEcma_files >= 1 )  ecma_case = 3


c-----------------------------------------------------------------------
c**   Precheck the ECMA-file & 
c**   Determine size of the ECMA-input data arrays (a bit tricky, too)

      write(log_io,*)'MATCHUP: This run has the ECMA-input case = ',
     $     ecma_case

      alloc_input_ecma = .FALSE.
      j = nCcma_files
      select case (ecma_case)
      case (1)
         CALL precheck(log_io)
         CMA_TOTAL_LEN(1)   = sum(CMA_DATALEN(j+1:j+nEcma_files,1))
         CMA_TOTAL_NOBS(1)  = sum(CMA_NOBS(j+1:j+nEcma_files,1))
         alloc_input_ecma   = .TRUE.
      case (2)
         CALL precheck(log_io, DDR_IN=ecma_ddr)
         CMA_TOTAL_LEN(1)   = CMA_DATALEN(0,1)
         CMA_TOTAL_NOBS(1)  = CMA_NOBS(0,1)
         alloc_input_ecma   = .FALSE.
      case (3)
         CALL precheck(log_io)
         CMA_TOTAL_LEN(1)   = sum(CMA_DATALEN(j+1:j+nEcma_files,1))
         CMA_TOTAL_NOBS(1)  = sum(CMA_NOBS(j+1:j+nEcma_files,1))
         alloc_input_ecma   = (CMA_TOTAL_LEN(1) > size(ecma))
      end select
         
      ddrlength = size(CMA_DDRS,dim=1)
      if (present(ecma_ddr) .and. present(ecma)) then
         ddrlength  = size(ecma_ddr)
      endif
      Ecmalength  = CMA_TOTAL_LEN(1)
      Ecmanobs    = CMA_TOTAL_NOBS(1)

c-----------------------------------------------------------------------
c**   Print information

      write(log_io,*)'MATCHUP: Memory needed for ECMA-input processing:'
      write(log_io,*)'         Total DDR-length =',ddrlength
      write(log_io,*)'        ECMA-array length =',Ecmalength
      write(log_io,*)'    # of local ECMA-obs.  =',Ecmanobs

c-----------------------------------------------------------------------
c**   Program will automatically revert back to in-core scheme if it 
c     recognizes that the requested MAX_IOBUFLEN (in bytes) is equal or 
c     greater than the actual size of the ECMA-file.
c
c     This is possible, since the same amount of IOBUF-space would
c     have been allocated anyway in the CMA2CMA-routine.
c

      if ( OUT_OF_CORE_ECMA .and. 
     $     present(ecma)    .and. 
     $     present(ecma_ddr) ) then
            write(log_io,*)
     $  'MATCHUP: Program will switch back to in-core scheme since, '//
     $  'ECMA-array was provided (also) as an array'
         OUT_OF_CORE_ECMA = .FALSE.
      endif

      if (OUT_OF_CORE_ECMA) then
         if (MAX_IOBUFLEN >= Ecmalength * sizeof_real) then
            write(log_io,*)
     $  'MATCHUP: Program will switch back to in-core scheme since, '//
     $  'the size of MAX_IOBUFLEN was set >= Ecmalength * 8'
            write(log_io,*)'MAX_IOBUFLEN   = ',MAX_IOBUFLEN
            write(log_io,*)'Ecmalength * 8 = ',
     $           Ecmalength * sizeof_real
            OUT_OF_CORE_ECMA = .FALSE.
         endif
      endif

c-----------------------------------------------------------------------
c**   Allocate memory for ECMA-processing

      if (present(ecma_ddr)) then
         if (size(CMA_DDRS,dim=1) == size(ecma_ddr)) then
            CMA_DDRS(:,0) = ecma_ddr(:)
         else
            write(log_io,*) 
     $           '*** Error in MATCHUP: ECMA input DDR-length mismatch'
            write(log_io,*) 
     $           'Input DDR-length (total) = ',size(ecma_ddr)
            write(log_io,*) 
     $           '         Predefined size = ',size(CMA_DDRS,dim=1)
            call endrun
         endif
      endif

c      alloc_input_ecma = 
c     $     (.not. present(ecma) .or. NUM_INPUT_FILES > 1 .or.
c     $      OUT_OF_CORE_ECMA    .or. alloc_input_ecma)

      alloc_input_ecma = 
     $     (.not. present(ecma) .or. 
     $      OUT_OF_CORE_ECMA    .or. alloc_input_ecma)

      if (OUT_OF_CORE_ECMA) then
         write(log_io,*)
     $        '*** Warning in MATCHUP: ECMA will be file resident'
         write(log_io,*)
     $        '==>   Space will be allocated only for one report =',
     $        maxreplen,' real words'
         ALLOCATE(ECMA_INPUT_ARRAY(maxreplen))
         max_report_len = maxreplen
         size_per_item = sizeof_real
      else
         if (alloc_input_ecma) then
            ALLOCATE(ECMA_INPUT_ARRAY(Ecmalength))
            size_per_item = sizeof_real
         else
            ECMA_INPUT_ARRAY => ecma
            size_per_item = 0
         endif
      endif
      call ALLOCATE_MSG(log_io,
     $     'ECMA_INPUT_ARRAY',size_per_item,
     $     size(ECMA_INPUT_ARRAY),shape(ECMA_INPUT_ARRAY))

c      if (present(ecma) .and. alloc_input_ecma) then
c         ECMA_INPUT_ARRAY(1:size(ecma)) = ecma(:)
c      endif

      ALLOCATE(ECMA_INPUT_PTR(0)) ! Note: zero length
      call ALLOCATE_MSG(log_io,
     $     'ECMA_INPUT_PTR',sizeof_int,
     $     size(ECMA_INPUT_PTR),shape(ECMA_INPUT_PTR))

c-----------------------------------------------------------------------
c**   Read C(ompressed)CMA and calculate global number of observations

      global_nobs_Ccma = 0
      k_obs_Ccma = 0

      LL_INPUT_PTR      = .FALSE.
      LL_PER_PROC       = .TRUE.
      LL_PRINT_REFTIMES = .TRUE.

      j = nCcma_files
      if (.not. alloc_input_ccma) j = 0

      CALL read_cma(
     $     log_io,
     $     LL_INPUT_PTR, LL_PER_PROC, LL_PRINT_REFTIMES,
     $     1, j,
     $     ddrlength,
     $     Ccmalength, Ccmanobs,
     $     CMA_DDRS, CCMA_INPUT_ARRAY, CCMA_INPUT_PTR,
     $     global_nobs_Ccma, k_obs_Ccma)

      write(log_io,*)'         k_obs_Ccma       =',k_obs_Ccma

c-----------------------------------------------------------------------
c**   Read E(xtended)CMA and calculate local number of observations

      if (OUT_OF_CORE_ECMA) then
         local_nobs_Ecma = Ecmanobs
         k_obs_Ecma = 0
      else
         local_nobs_Ecma = 0
         k_obs_Ecma = 0

         LL_INPUT_PTR      = .FALSE.
         LL_PER_PROC       = .FALSE.
         LL_PRINT_REFTIMES = .TRUE.
         
         CALL read_cma(
     $        log_io,
     $        LL_INPUT_PTR, LL_PER_PROC, LL_PRINT_REFTIMES,
     $        j+1, j+nEcma_files,
     $        ddrlength,
     $        Ecmalength, Ecmanobs,
     $        CMA_DDRS, ECMA_INPUT_ARRAY, ECMA_INPUT_PTR,
     $        local_nobs_Ecma, k_obs_Ecma)
      endif

      write(log_io,*)'         k_obs_Ecma       =',k_obs_Ecma

c-----------------------------------------------------------------------
c**   Allocate memory for OBS-tables

      dim1_obs_Ccma = 5
      ALLOCATE(OBS_CCMA(dim1_obs_Ccma, global_nobs_Ccma))
      call ALLOCATE_MSG(log_io,
     $     'OBS_CCMA',sizeof_int,
     $     size(OBS_CCMA), shape(OBS_CCMA))

      dim1_obs_Ecma = 2
      local_nobs_Ecma = Ecmanobs
      ALLOCATE(OBS_ECMA(dim1_obs_Ecma, local_nobs_Ecma))
      call ALLOCATE_MSG(log_io,
     $     'OBS_ECMA',sizeof_int,
     $     size(OBS_ECMA), shape(OBS_ECMA))

c-----------------------------------------------------------------------
c**   Prepare for matchup

      CCMA_FLAG = .TRUE.
      CALL matchup_prepare(
     $     log_io,
     $     CCMA_FLAG,
     $     Ccmalength, CCMA_INPUT_ARRAY,
     $     Ccmanobs,
     $     obs_Ccma, dim1_obs_Ccma, k_obs_Ccma, global_nobs_Ccma)

      if (OUT_OF_CORE_ECMA) then
         j = nCcma_files + 1
         CALL oldcma_open(
     $        input, CMA_INPUT(j), 'r', i_info, size(i_info),
     $        error_code)
         CALL oldcma_read(input, CMA_DDRS(1,j), ddrlength, 0, 
     $        error_code)
      endif
      
      CCMA_FLAG = .FALSE.
      CALL matchup_prepare(
     $     log_io,
     $     CCMA_FLAG,
     $     Ecmalength, ECMA_INPUT_ARRAY,
     $     Ecmanobs,
     $     obs_Ecma, dim1_obs_Ecma, k_obs_Ecma, local_nobs_Ecma,
     $     input)

      if (OUT_OF_CORE_ECMA) then
         CALL oldcma_close(input, error_code)
      endif

c-----------------------------------------------------------------------
c**   Fill "jp_key_dest_proc" -entry in OBS_CCMA-table

      CALL obs_matchup(
     $     log_io,
     $     Ccmanobs,
     $     obs_Ccma, dim1_obs_Ccma, k_obs_Ccma, global_nobs_Ccma,
     $     obs_Ecma, dim1_obs_Ecma, Ecmanobs)
      
      k_obs_Ccma = 0

c-----------------------------------------------------------------------
c**   Calculate size of the new local CMA and number of obs.
c     Get also information how many messages are to be sent between
c     each processor pair in turn

      LL_SORT_BRANCH = .FALSE.

      CALL setparam_obsort(log_io, 'NUM_TIME_SLOTS', 1, iret)

      CALL cma_traffic_info(
     $     log_io,
     $     LL_SORT_BRANCH,
     $     obs_Ccma, dim1_obs_Ccma, global_nobs_Ccma,
     $     Ccmalength, Ccmanobs,
     $     SEND_TRAFFIC, RECV_TRAFFIC,
     $     new_Ccmalength, new_Ccmanobs)

c-----------------------------------------------------------------------
c**   Allocate memory for CCMA-data to be received

      alloc_output_ccma = .TRUE.
      size_per_item = sizeof_real

      if (SHUFFLE_CMA) then
         if ( NPROC == 1 .and. NUM_TIME_SLOTS == 1 ) then
            CCMA_OUTPUT_ARRAY => CCMA_INPUT_ARRAY
            size_per_item = 0
            alloc_output_ccma = .FALSE.
         else
            ALLOCATE(CCMA_OUTPUT_ARRAY(new_Ccmalength))
         endif
      else
         ALLOCATE(CCMA_OUTPUT_ARRAY(0))
      endif

      call ALLOCATE_MSG(log_io,
     $     'CCMA_OUTPUT_ARRAY',size_per_item,
     $     size(CCMA_OUTPUT_ARRAY),shape(CCMA_OUTPUT_ARRAY))

c--- An old version that allocated space in everycase
c
c      ALLOCATE(CCMA_OUTPUT_ARRAY(new_Ccmalength))
c      call ALLOCATE_MSG(log_io,
c     $     'CCMA_OUTPUT_ARRAY',sizeof_real,
c     $     size(CCMA_OUTPUT_ARRAY),shape(CCMA_OUTPUT_ARRAY))

c-----------------------------------------------------------------------
c**   Shuffle CCMA-data

      if (SHUFFLE_CMA) then
         
         if ( (Ccmalength == 0 .and. new_Ccmalength == 0) .or.
     $        .not. ASSOCIATED(CCMA_INPUT_ARRAY, CCMA_OUTPUT_ARRAY)) 
     $        then
            proposed_len = 
     $           ((new_Ccmalength + nproc - 1) / nproc ) * sizeof_real

            CALL optimal_msglen(log_io,
     $           MAX_MSGLEN, proposed_len,
     $           old_len)

            kmax_msglen = MAX_MSGLEN/sizeof_real

            CALL cma_shuffle(
     $           log_io,
     $           kmax_msglen,
     $           1, NUM_TIME_SLOTS,
     $           obs_Ccma, dim1_obs_Ccma, global_nobs_Ccma,
     $           Ccmalength, Ccmanobs,
     $           CCMA_INPUT_ARRAY,
     $           SEND_TRAFFIC, RECV_TRAFFIC,
     $           new_Ccmalength, new_Ccmanobs,
     $           CCMA_OUTPUT_ARRAY)

            MAX_MSGLEN = old_len
         else
            write(log_io,*)
     $ '*** Warning in MATCHUP: Shuffling of CCMA-data is bypassed,',
     $ ' although SHUFFLE_CMA was TRUE.'
            write(log_io,*)
     $ '    Reason: INPUT and OUTPUT CCMA-buffers were the same'
         endif

      else
         write(log_io,*)
     $   '*** Warning in MATCHUP: Shuffling of CCMA-data is bypassed'
      endif

c-----------------------------------------------------------------------
c**   Perform the matchup

      if (MATCHUP_DATA) then

         if (OUT_OF_CORE_ECMA) then
            j = nCcma_files + 1
            CALL oldcma_open(
     $           input, CMA_INPUT(j), 'r', i_info,size(i_info),
     $           error_code)

            if (NUM_OUTPUT_FILES > 0) then
               j = 1
               CALL oldcma_open(
     $              output, CMA_OUTPUT(j), 'w', i_info, 0,
     $              error_code)

               CALL cma2cma(log_io,
     $              input, output, 
     $              ddrlength,
     $              error_code)

               CALL oldcma_rewind(input, error_code)
               CALL oldcma_rewind(output, error_code)
            else
               output = 0
               NUM_OUTPUT_FILES = 0
            endif

            CALL matchup_perform(
     $           log_io, ddrlength,
     $           new_Ccmalength, new_Ccmanobs,
     $           CCMA_OUTPUT_ARRAY,
     $           Ecmalength,  Ecmanobs,
     $           ECMA_INPUT_ARRAY,
     $           obs_Ecma, dim1_obs_Ecma,
     $           input, output)

            CALL oldcma_close(input, error_code)
            if (NUM_OUTPUT_FILES > 0) 
     $           CALL oldcma_close(output, error_code)

         else

            CALL matchup_perform(
     $           log_io, ddrlength,
     $           new_Ccmalength, new_Ccmanobs,
     $           CCMA_OUTPUT_ARRAY,
     $           Ecmalength,  Ecmanobs,
     $           ECMA_INPUT_ARRAY,
     $           obs_Ecma, dim1_obs_Ecma)

         endif

      else
         write(log_io,*)
     $        '*** Warning in MATCHUP: The actual matchup is skipped'
      endif

c-----------------------------------------------------------------------
c**   Write out updated ECMA-data

      if (.not. OUT_OF_CORE_ECMA) then
         if (ecma_case == 2) then
            CMA_DDRS(:,1) = ecma_ddr(:)
         else
            CMA_DDRS(:,1) = CMA_DDRS(:,2)
         endif
               
         CALL update_ddr(
     $        log_io, 
     $        .FALSE.,          ! Do not touch the existing timeslot data
     $        ddrlength,
     $        Ecmalength, Ecmanobs,
     $        CMA_DDRS, ECMA_INPUT_ARRAY,
     $        myproc)

         max_report_len = maxreplen

         if (NUM_OUTPUT_FILES > 0) then

            CALL write_cma(
     $           log_io,
     $           ddrlength,
     $           Ecmalength,
     $           CMA_DDRS, ECMA_INPUT_ARRAY)

         else

            NUM_OUTPUT_FILES = 0

         endif
      endif

c-----------------------------------------------------------------------
c**   Deallocate the rest of the allocated memory and finish up

      if (present(ecma_ddr)) then
         ecma_ddr(:) = CMA_DDRS(:,1)
      endif

      if (alloc_input_ccma) then
         if (ASSOCIATED(CCMA_INPUT_ARRAY))  then
            call memory_usage(log_io,'CCMA_INPUT_ARRAY',
     $           -size(CCMA_INPUT_ARRAY),sizeof_real)
            DEALLOCATE(CCMA_INPUT_ARRAY)
         endif
      endif

      if (allocated(CCMA_INPUT_PTR))    then
         call memory_usage(log_io,'CCMA_INPUT_PTR',
     $        -size(CCMA_INPUT_PTR),sizeof_int)
         DEALLOCATE(CCMA_INPUT_PTR)
      endif

      if (alloc_input_ecma) then
         if (ASSOCIATED(ECMA_INPUT_ARRAY))  then
            call memory_usage(log_io,'ECMA_INPUT_ARRAY',
     $           -size(ECMA_INPUT_ARRAY),sizeof_real)
            DEALLOCATE(ECMA_INPUT_ARRAY)
         endif
      endif

      if (allocated(ECMA_INPUT_PTR))    then
         call memory_usage(log_io,'ECMA_INPUT_PTR',
     $        -size(ECMA_INPUT_PTR),sizeof_int)
         DEALLOCATE(ECMA_INPUT_PTR)
      endif

      if (alloc_output_ccma) then
         if (ASSOCIATED(CCMA_OUTPUT_ARRAY)) then
            call memory_usage(log_io,'CCMA_OUTPUT_ARRAY',
     $           -size(CCMA_OUTPUT_ARRAY),sizeof_real)
            DEALLOCATE(CCMA_OUTPUT_ARRAY)
         endif
      endif

      if (allocated(OBS_CCMA)) then
         call memory_usage(log_io,'OBS_CCMA',
     $        -size(OBS_CCMA),sizeof_int)
         DEALLOCATE(OBS_CCMA)
      endif

      if (allocated(OBS_ECMA)) then
         call memory_usage(log_io,'OBS_ECMA',
     $        -size(OBS_ECMA),sizeof_int)
         DEALLOCATE(OBS_ECMA)
      endif

 1996 continue

c-----------------------------------------------------------------------
c**   Fill the info vector

      iflag = 0

      if (retcode == 0) then
         if (present(ecma)) then
            if (present(ecma_ddr)) then
               if (ddrlength <= size(ecma_ddr)) iflag = IOR(iflag,4)
            endif
            if (Ecmalength <= size(ecma)) iflag = IOR(iflag,8)
         endif
         
         if ( present(cmafile_out) .and. NUM_OUTPUT_FILES > 0) 
     $        iflag = IOR(iflag,16)
      endif

      info(1) = iflag
      info(2) = 0
      info(3) = 0
      info(4) = Ecmanobs
      info(5) = Ecmalength
      info(6) = max_ddrs
      info(7) = ddrlength
      info(8) = max_report_len

      END SUBROUTINE matchup
