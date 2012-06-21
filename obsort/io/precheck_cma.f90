      SUBROUTINE precheck_cma(log_io)
      USE PARCONST , ONLY : MAXFILENAME_LEN,MIN_OBSTYPE
      USE YOMSTDIN , ONLY : NUM_INPUT_FILES,CMA_DDRLEN,CMA_DATALEN,
     &            CMA_NOBS ,MAXREPLEN,CMA_INPUT,USE_NEWCMAIO,
     &            SYNC_READ
      USE YOMPARALLEL, ONLY : MYPROC
      USE PARCMA   , ONLY : JPMXOTP
      USE YOMCMA   , ONLY : NMXDDRS
      USE YOMCMDDR , ONLY : NLENCD1  ,NLENCD2

      implicit none
      integer, intent(in) :: log_io
! === END OF INTERFACE BLOCK ===

      INTERFACE
#include "sync_timeslot_data.h"
      END INTERFACE

      character(len=MAXFILENAME_LEN) inputfile
      integer info(6)
      integer max_obstype_found, max_report_len, num_ddrs
      integer input, error_code, j, ddrlength
      integer sum_lencds
      logical, parameter :: from_file = .TRUE.
      logical io_error, next_file_please
      integer, parameter :: max_obstype    = JPMXOTP
      integer max_ddrs, ilen, iret, iretlock, numbins
      real ddr_1(NLENCD1)

      io_error = .FALSE.
      max_obstype_found = 0
      max_report_len = 0
      sum_lencds = NLENCD1 + NLENCD2
      max_ddrs = NMXDDRS

c-----------------------------------------------------------------------
c**   Open CMA and read some crucial information for memory allocation

      do j=1,NUM_INPUT_FILES
         next_file_please = .FALSE.
         inputfile = CMA_INPUT(j)

         write(log_io,*)'PRECHECK_CMA: Opening CMA-file "'//
     $        trim(adjustl(inputfile))//'" ...'

         info(:) = 0

         if (SYNC_READ) call mpe_lock(0, iretlock)
         if (USE_NEWCMAIO) then
            CALL cma_attach(input, inputfile, 'r', 
     $           error_code)
            numbins = error_code
         else
            CALL oldcma_open(input, inputfile, 'r', 
     $           info, size(info), error_code)
            numbins = 0
         endif
         if (SYNC_READ) call mpe_unlock(0, iretlock)

         if (error_code == -1) then
            write(log_io,*)'*** Warning: File not found'
            CMA_DDRLEN(j,1)  = 0
            CMA_NOBS(j,1)    = 0
            CMA_DATALEN(j,1) = 0
            next_file_please = .TRUE.
         endif

         ddr_1(:) = 0

         if (USE_NEWCMAIO .and. numbins >= 1) then
c--   Grab the DDR#1 (the new CMA I/O)
            if (SYNC_READ) call mpe_lock(0, iretlock)
            CALL cma_info(input, info, size(info), iret)
            ilen = max(0,min(info(2), size(ddr_1)))
            CALL cma_get_ddrs(input, ddr_1, ilen, iret)
            if (SYNC_READ) call mpe_unlock(0, iretlock)
         else if (.not. USE_NEWCMAIO .and. error_code == 0) then
c--   Grab the DDR#1
            ilen = max(0,min(info(2), size(ddr_1)))
            CALL oldcma_read(input, ddr_1, ilen, -1, iret)
            CALL oldcma_rewind(input, iret)
         else
c--   Note, that at the present time it is an error
c     if proc#1 does NOT have the DDR#1 at all
            if (myproc == 1) then
               write(log_io,*)
     $              '*** Error in processor#1: '//
     $              "Can't find DDR#1 and thus timeslot-data"//
     $              " will be lost"
               CALL endrun
            endif
         endif

c--   Synchronize timeslot info in DDR#1 across the proc boundaries
         CALL sync_timeslot_data(log_io, ddr_1)

         if (next_file_please) cycle ! do j=1,NUM_INPUT_FILES

         if (USE_NEWCMAIO) then
            if (numbins < 1) then
               write(log_io,*)
     $              '*** Error in opening CMA-file "'//
     $              trim(adjustl(inputfile))//'" for read : numbins=',
     $              numbins
               io_error = .TRUE.
            else
c--   In a successful run we will come back to this file later ...
               CALL cma_detach(input, error_code)
            endif
         else
            if (error_code /= 0) then
               write(log_io,*)
     $              '*** Error in opening CMA-file "'//
     $              trim(adjustl(inputfile))//'" for read : rc=',
     $              error_code
               io_error = .TRUE.
            else
               CALL oldcma_close(input, error_code)
            endif
         endif

         num_ddrs         = info(1)
         CMA_DDRLEN(j,1)  = info(2)
         CMA_NOBS(j,1)    = info(3)
         CMA_DATALEN(j,1) = info(4)
         max_report_len   = max(max_report_len, info(5))
         max_obstype_found= max(max_obstype_found, info(6))

         if ( CMA_DDRLEN(j,1) /= sum_lencds ) then
            write(log_io,*)
     $           '*** Error in PRECHECK_CMA: Funny DDR in file "'//
     $           trim(adjustl(inputfile))//'"'
            write(log_io,'(1x,a,i12,a,i1,a,i12)')
     $           '              Total length   =',
     $           CMA_DDRLEN(j,1),
     $           ' not equal to sum of NLENCD(1:',max_ddrs,')=',
     $           sum_lencds
            io_error=.TRUE.
         endif

         if ( num_ddrs /= max_ddrs ) then
            write(log_io,*)
     $           '*** Error in PRECHECK_CMA: Funny DDR in file "'//
     $           trim(adjustl(inputfile))//'"'
            write(log_io,*)'# of DDR-blocks=',num_ddrs,
     $           ' not equal to ',max_ddrs
            io_error=.TRUE.
         endif

         if (CMA_NOBS(j,1) > 0) then
            if ( max_obstype_found < min_obstype .or. 
     $           max_obstype_found > max_obstype) then
               write(log_io,*)
     $         '*** Error in PRECHECK_CMA: Invalid max. obstype=',
     $              max_obstype_found,' in file "'//
     $              trim(adjustl(inputfile))//'"'
               write(log_io,*)'Must be between ',
     $              min_obstype,' and ',max_obstype
            endif
         endif

      enddo

      write(log_io,*) 'Max report length =',max_report_len
      write(log_io,*) 'Max obstype found =',max_obstype_found

      maxreplen = max(maxreplen, max_report_len)

c-----------------------------------------------------------------------
c**   Check that all DDR's exist by reading them and that they all
c     have equal length

      ddrlength = CMA_DDRLEN(1,1)

      do j=2,NUM_INPUT_FILES
         inputfile = CMA_INPUT(j)
         if (CMA_DDRLEN(j,1) > 0 .and. ddrlength /= CMA_DDRLEN(j,1))then
            write(log_io,*) 
     $           '*** Error in PRECHECK_CMA: DDR-length inconsistent'
            write(log_io,*)'Length=',CMA_DDRLEN(j,1),
     $           ' in CMA-file "'//trim(adjustl(inputfile))//'"'
            write(log_io,*)'Should be=',ddrlength
            io_error = .TRUE.
         endif
      enddo

      if (io_error) call ENDRUN

      END SUBROUTINE precheck_cma
