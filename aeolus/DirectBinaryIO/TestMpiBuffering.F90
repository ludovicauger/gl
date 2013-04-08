program TestMpiBuffering
  !  #[ Documentation
  !     a testprogram for the Buffering module, to allow 
  !     testing in case mpi is to be used for doing IO on a master
  !     process, and communicating the data to all slaves.
  !     Since mpi will not be available on all platforms,
  !     this test program is intended for manual use, and is not
  !     called by our test suite.
  !
  !     written by: J. de Kloe
  !
  !     Modifications:
  !     11-Mar-2008  J. de Kloe initial version
  !     17-Mar-2008  J. de Kloe removed MPI_Init call and replaced by using
  !                             standalone switch in Init/CloseBuffering
  !     17-Jul-2008  J. de Kloe remove a no longer used variable
  !     14-Oct-2008  D. Tan     remove Use MPI/mpi_init, no longer used
  !     02-Nov-2012  J. de Kloe remove unused use imports
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Buffering
  USE DirectBinaryIO, only: OpenDirectBinaryFile, CloseDirectBinaryFile, &
                            Init_DirectBinaryIO_module, & !LittleEndian, &
                            read_int4_from_bin_file, read_int1_from_bin_file,&
                            write_int4_to_bin_file,  write_int1_to_bin_file
  USE ErrorHandler, only: no_error
  USE Logging, only: program_abort
  USE DateTimeMod, only: get_current_date_time, time2string_sep_ms, &
                         date2string_sep,date_type, time_type, &
                         convert_time_to_real
  USE numerics, only: r8_, i4_ ! , i1_
  !use mpi, only: MPI_Init
  !  #]
  !  #[ variables and parameters
  implicit none

  TYPE(BufferedFile_type), pointer :: BufferedFile 
  character(len=50) :: testfilename
  character(len=1), dimension(:), pointer :: data
  integer           :: error_flag, AllocStatus, filesize
  integer           :: startpos, endpos, word
  integer           :: BufferSize !, mpi_err
!  integer(i1_)      :: int1_val
!  integer(i4_)      :: int4_val
  !  #]

  nullify(BufferedFile)

  ! this call is done inside InitBuffering if you set
  ! standalone_version=.true.!
  ! Initialize MPI.
!  call MPI_Init(mpi_err)
!  if (mpi_err .ne. MPI_SUCCESS) then
!     call Handle_MPI_Error(mpi_err,"TestMpiBuffering",&
!                            "MPI_Init",error_flag)
!     call program_abort(error_flag,"MPI_Init")
!  end if

  testfilename = "Makefile.aeolus"
  filesize = get_filesize(testfilename)
  BufferSize = filesize
  allocate(data(filesize),stat=AllocStatus)
  IF (AllocStatus .ne. 0) call program_abort(error_flag,"TestMpiBuffering")

  call InitBuffering(standalone_version=.true.,error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitBuffering")

  allocate(BufferedFile,stat=AllocStatus)
  IF (AllocStatus .ne. 0) &
       call program_abort(error_flag,"TestMpiBuffering")

  call OpenBufferedFile(BufferedFile,testfilename,"read",error_flag, &
                        BufferSize=BufferSize,use_mpi_common_io=.true.)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"OpenBufferedFile")

  DO word=1,BufferedFile%filesize/4
     startpos = (word-1)*4+1
     endpos   = (word-1)*4+4
     call ReadBytesBuffered(BufferedFile,startpos,endpos,&
                            data(startpos:endpos),error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"ReadBytesBuffered")
  END DO

  IF (endpos .ne. BufferedFile%filesize) THEN
     startpos = endpos+1
     endpos   = BufferedFile%filesize
     call ReadBytesBuffered(BufferedFile,startpos,endpos,&
                            data(startpos:endpos),error_flag)
  END IF

  print *,"First 10 bytes: [",data(1:10),"]"
  print *,"Bytes 50-59:    [",data(50:59),"]"
  print *,"Last  10 bytes: [",data(endpos-9:endpos),"]"

  print *,"Done with buffered data test"
  print *,"BufferedFile%count_reads   = ",BufferedFile%count_reads

  call CloseBufferedFile(BufferedFile, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"CloseBufferedFile")
  deallocate(BufferedFile)
  deallocate(data)

  ! this call is done inside CloseBuffering if you set
  ! standalone_version=.true.!
  !call MPI_Finalize(mpi_error)
!  if (mpi_err .ne. MPI_SUCCESS) then
!     call Handle_MPI_Error(mpi_err,"TestMpiBuffering",&
!                            "MPI_Finalize",error_flag)
!     call program_abort(error_flag,"MPI_Init")
!  end if

  call CloseBuffering(standalone_version=.true.,error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"CloseBuffering")

end program TestMpiBuffering
