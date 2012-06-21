      SUBROUTINE precheck_bufr(log_io)

      USE PARCONST , ONLY : MAXFILENAME_LEN
      USE YOMSTDIN , ONLY : RUN_TYPE ,NUM_INPUT_FILES,CMA_NOBS ,
     &            BUFR_DATALEN,BUFR_NOBS,BUFR_INPUT,
     &            SYNC_READ
      USE YOMSIZEOF, ONLY : SIZEOF_INT

      implicit none
      integer, intent(in) :: log_io
! === END OF INTERFACE BLOCK ===
c-----------------------------------------------------------------------
c**   Open BUFR and read some crucial information for memory allocation

      character(len=MAXFILENAME_LEN) inputfile
      integer info(1), filesize, nobs
      integer input, error_code, j, iretlock
      logical io_error

      io_error = .FALSE.

c      if (RUN_TYPE == 0) then
cc--   BUFR-sort
c         if (NUM_INPUT_FILES > nproc) then
cc--   Special case: Processor#1 reads them all
c            if (myproc > 1) NUM_INPUT_FILES = 0
c            write(log_io,'(1x,a)')
c     $           'PRECHECK_BUFR: Since # of BUFR-files > NPROC, '//
c     $           'proc#1 reads all the BUFR-files'
c         endif
c      endif

      do j=1,NUM_INPUT_FILES

         inputfile = BUFR_INPUT(j)

         write(log_io,*)'PRECHECK_BUFR: Opening BUFR-file "'//
     $        trim(adjustl(inputfile))//'" ...'

         info(:) = 0
         CALL oldbufr_open(input, inputfile, 'r',
     $        info, size(info), error_code)

         if (error_code == -1) then
            write(log_io,*)'*** Warning: File not found'
            BUFR_NOBS(j,1)    = 0
            BUFR_DATALEN(j,1) = 0
            cycle               ! do j=1,NUM_INPUT_FILES
         endif

         if (error_code /= 0) then
            write(log_io,'(1x,a,i10)')
     $           '*** Error in opening BUFR-file "'//
     $           trim(adjustl(inputfile))//'" for read : rc=',
     $           error_code
            io_error = .TRUE.
         else
            filesize = info(1)
            write(log_io,*)'File size in bytes = ',filesize

            BUFR_DATALEN(j,1) = info(1)/sizeof_int + 1

            if (RUN_TYPE == 0) then
               nobs = 0
               if (SYNC_READ) call mpe_lock(0, iretlock)
               CALL util_numprod(input, 'BUFR', error_code)
               if (SYNC_READ) call mpe_unlock(0, iretlock)
               if (error_code < 0) then
                  write(log_io,'(1x,a,i10)')
     $                 '*** Error in trying to calculate'//
     $                 ' # of products in BUFR-file "'//
     $                 trim(adjustl(inputfile))//'" : rc=',
     $                 error_code
                  io_error = .TRUE.
               else
                  nobs = error_code
               endif
               BUFR_NOBS(j,1)    = nobs
            else
               BUFR_NOBS(j,1)    = CMA_NOBS(j,1)
            endif

            CALL oldbufr_close(input, error_code)
         endif

      enddo

      if (io_error) call ENDRUN

      END SUBROUTINE precheck_bufr
      


