SUBROUTINE precheck_bufr(log_io)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARCONST , ONLY : MAXFILENAME_LEN
USE YOMSTDIN , ONLY : RUN_TYPE ,NUM_INPUT_FILES,CMA_NOBS ,&
            &BUFR_DATALEN,BUFR_NOBS,BUFR_INPUT,&
            &SYNC_READ
USE YOMSIZEOF, ONLY : SIZEOF_INT


IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io
!-----------------------------------------------------------------------
!**   Open BUFR and read some crucial information for memory allocation

! === END OF INTERFACE BLOCK ===
character(len=MAXFILENAME_LEN) inputfile
INTEGER(KIND=JPIM) :: info(1), filesize, nobs
INTEGER(KIND=JPIM) :: input, error_code, j, iretlock
logical io_error

io_error = .FALSE.

!      if (RUN_TYPE == 0) then
!c--   BUFR-sort
!         if (NUM_INPUT_FILES > nproc) then
!c--   Special case: Processor#1 reads them all
!            if (myproc > 1) NUM_INPUT_FILES = 0
!            write(log_io,'(1x,a)')
!     $           'PRECHECK_BUFR: Since # of BUFR-files > NPROC, '//
!     $           'proc#1 reads all the BUFR-files'
!         endif
!      endif

do j=1,NUM_INPUT_FILES

  inputfile = BUFR_INPUT(j)

  write(log_io,*)'PRECHECK_BUFR: Opening BUFR-file "'//&
   &trim(adjustl(inputfile))//'" ...'

  info(:) = 0
  CALL oldbufr_open(input, inputfile, 'r',info, size(info), error_code)

  if (error_code == -1) then
    write(log_io,*)'*** Warning: File not found'
    BUFR_NOBS(j,1)    = 0
    BUFR_DATALEN(j,1) = 0
    cycle               ! do j=1,NUM_INPUT_FILES
  endif

  if (error_code /= 0) then
    write(log_io,'(1x,a,i10)')&
     &'*** Error in opening BUFR-file "'//&
     &trim(adjustl(inputfile))//'" for read : rc=',&
     &error_code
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
        write(log_io,'(1x,a,i10)')&
         &'*** Error in trying to calculate'//&
         &' # of products in BUFR-file "'//&
         &trim(adjustl(inputfile))//'" : rc=',&
         &error_code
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




