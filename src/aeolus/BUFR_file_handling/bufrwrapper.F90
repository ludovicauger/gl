module BufrWrapper
  !  #[ Documentation
  ! 
  ! a wrapper module around the ECMWF BUFR library
  ! Main reasons to use it are:
  ! -to simplify its use
  ! -to enforce its interface (and protect ourself from programming
  !  mistakes and typos. ECMWF's BUFR library is notorious for this
  !  kind of errors, since the F77 en c code have no way at all to
  !  do interface checking during the linking step.
  ! -to enable a user to switch relatively easy to another BUFR 
  !  decoding software should he prefer to use something else.
  !
  ! Note that this is inspired on the BufrMod module used at KNMI
  ! (written by H. Bonekamp en J. de Kloe) for scatterometer processing,
  ! but somewhat simpler and completely rewritten
  !
  ! Written by: J. de Kloe (KNMI)
  !
  ! Modifications:
  !   31-May-2007  original version
  !
  !
  !  #]
  !  #[ modules used
  use ErrorHandler, only: no_error, error_programming, error_opening_file,&
                          error_closing_file, error_writing_file, &
                          error_reading_file, end_of_file_reached
  use c_support, only: get_filesize
  !  #]
  !  #[ types, variables and parameters
  implicit none

  ! constant parameters
  integer, parameter :: MaxLenBufrFilename = 256
  integer, parameter :: MaxBufrMsgSizeWords = 1600000 ! old name jbufl
  integer, parameter :: MaxBufrMsgSizeBytes = &
                                MaxBufrMsgSizeWords*4 ! old name jbyte

  ! note that Michael Rohn used:
  !jbufl = 1600000 ! max length bufr message (words) in L1B_BufrUtil.F90
  !jbyte = 2048000 ! max length bufr message (bytes) in TestL1B_ee2bufr.F90
  ! and in L1B_bufr2ee.F90. Defining 3 parameters that describe essentially
  ! the same thing, and putting them in 3 different locations in the code
  ! is not something I would recommend... 
  ! That way its too easy to introduce inconsistencies

  ! define a type to enable handling BUFR files in an object oriented way
  ! This allows nice little features like printing the filename when
  ! an error is reported inside the reading/writing code, etc.
  TYPE BufrFileType
     ! the contents of this structure are private to this module,
     ! so any acces from the main program should be done by little
     ! functions/subroutines like: function GetNrBufrMsgs()
     !
     private
     !
     character(len=MaxLenBufrFilename) :: BufrFilename
     integer                           :: cFileUnit
     ! note that this is the fileunit used in the underlying c-code
     ! and it is impossible to do any filehandling with it directly from 
     ! the fortran code. Therefore there is no use at all to make it
     ! available to the calling program.
     logical                           :: FileOpen
     character(len=1)                  :: BufrFileMode
     integer                           :: NrBufrMsgs
  END TYPE BufrFileType

  ! define a Type to hold the binary data of the encoded BUFR Message
  TYPE BufrMessageType
     ! An array to hold an encoded BUFR Message, all sections
     integer,dimension(MaxBufrMsgSizeWords) :: Buffer
     integer :: SizeBytes   ! size in bytes of encoded BUFR message 
     ! old name: kbufr_size
     integer :: SizeWords   ! size in words of encoded BUFR message
  END TYPE BufrMessageType


  ! allowed modes to open a bufr file
  character, parameter :: mode_write = 'W' ! for writing a file
  character, parameter :: mode_read  = 'R' ! for reading a file
  character, parameter :: mode_undef = 'U' ! undefined (for initialising only)
  !  #]
  !  #[ interface specifications for pbio and bufrdc routines
  interface
     subroutine pbopen(cFileUnit,BufrFileName,mode,bufr_error_flag)
       integer,          intent(out) :: cFileUnit
       character(len=*), intent(in)  :: BufrFileName
       character(len=1), intent(in)  :: mode
       integer,          intent(out) :: bufr_error_flag 
     end subroutine pbopen
     subroutine pbclose(cFileUnit,bufr_error_flag)
       integer,          intent(in)  :: cFileUnit
       integer,          intent(out) :: bufr_error_flag 
     end subroutine pbclose
     subroutine pbbufr(cFileUnit,Buffer,BufferSizeBytes,MsgSizeBytes,&
                       bufr_error_flag)
       integer,              intent(in)  :: cFileUnit
       integer,dimension(*), intent(out) :: Buffer
       integer,              intent(in)  :: BufferSizeBytes
       integer,              intent(out) :: MsgSizeBytes
       integer,              intent(out) :: bufr_error_flag 
     end subroutine pbbufr
     subroutine pbwrite(cFileUnit,Buffer,MsgSizeBytes,bufr_return_value)
       integer,              intent(in)  :: cFileUnit
       integer,dimension(*), intent(in)  :: Buffer
       integer,              intent(in)  :: MsgSizeBytes
       integer,              intent(out) :: bufr_return_value
     end subroutine pbwrite
  end interface
  !  #]
contains
  !-----------------------------------------------------
  ! wrappers around the PBIO functions for byte handling
  !-----------------------------------------------------
  subroutine InitBufrFile(BufrFile,error_flag,filename,mode)
    !  #[
    type(BufrFileType),         intent(out) :: BufrFile
    integer,                    intent(out) :: error_flag
    character(len=*), optional, intent(in)  :: filename
    character(len=1), optional, intent(in)  :: mode

    error_flag = no_error

    BufrFile%BufrFilename = "[undefined]"
    BufrFile%cFileUnit    = -1
    BufrFile%FileOpen     = .false.
    BufrFile%BufrFileMode = mode_undef
    BufrFile%NrBufrMsgs   = -1

    if (present(filename)) then
       call SetBufrFileName(BufrFile,filename,error_flag)
       if (error_flag .ne. no_error) return
    end if

    if (present(mode)) then
       call SetBufrFileMode(BufrFile,mode,error_flag)
       if (error_flag .ne. no_error) return
    end if
    
  end subroutine InitBufrFile
    !  #]
  subroutine PrintBufrFileProperties(BufrFile,prefix)
    !  #[
    type(BufrFileType), intent(in) :: BufrFile
    character(len=*),   intent(in) :: prefix
    
    print *,trim(prefix)//"%BufrFilename = ",trim(BufrFile%BufrFilename)
    print *,trim(prefix)//"%cFileUnit    = ",BufrFile%cFileUnit
    print *,trim(prefix)//"%FileOpen     = ",BufrFile%FileOpen
    print *,trim(prefix)//"%BufrFileMode = ",BufrFile%BufrFileMode
    print *,trim(prefix)//"%NrBufrMsgs   = ",BufrFile%NrBufrMsgs

  end subroutine PrintBufrFileProperties
    !  #]
  subroutine SetBufrFileName(BufrFile,filename,error_flag)
    !  #[
    type(BufrFileType), intent(inout) :: BufrFile
    character(len=*),   intent(in)    :: filename
    integer,            intent(out)   :: error_flag

    ! init 
    error_flag = no_error

    ! sanity checks
    if (BufrFile%FileOpen) then
       print *,"ERROR in SetBufrFileName: "
       print *,"The filename of a BufrFile should not be changed"
       print *,"when the file is still open !"
       print *,"Current name: ",trim(BufrFile%BufrFilename)
       print *,"Refused name: ",trim(filename)
       error_flag = error_programming
       return
    end if

    if (len_trim(filename) .gt. MaxLenBufrFilename) then
       print *,"ERROR in SetBufrFileName: "
       print *,"The filename has size: ",len_trim(filename)
       print *,"This is too long to be stored in the BufrFile type!"
       print *,"Max. allowed size is: ",MaxLenBufrFilename
       print *,"Change the MaxLenBufrFilename parameter in the BufrWrapper"
       print *,"module if you need longer names...."
       error_flag = error_programming
       return
    end if

    ! store the filename
    BufrFile%BufrFilename = filename

  end subroutine SetBufrFileName
    !  #]
  function GetBufrFileName(BufrFile) result(filename)
    !  #[
    type(BufrFileType), intent(in)  :: BufrFile
    character(len=MaxLenBufrFilename) :: filename   ! result

    ! return the stored filename
    filename = BufrFile%BufrFilename

  end function GetBufrFileName
    !  #]
  subroutine SetBufrFileMode(BufrFile,mode,error_flag)
    !  #[
    type(BufrFileType), intent(inout) :: BufrFile
    character(len=1),   intent(in)    :: mode
    integer,            intent(out)   :: error_flag

    ! init
    error_flag = no_error

    ! sanity checks
    if (BufrFile%FileOpen) then
       print *,"ERROR in SetBufrFileMode: "
       print *,"The mode of a BufrFile should not be changed"
       print *,"when the file is still open !"
       print *,"Current name: ",trim(BufrFile%BufrFilename)
       print *,"Current mode: ",BufrFile%BufrFileMode
       print *,"Refused mode: ",mode
       error_flag = error_programming
       return
    end if

    select case (mode)
    case(mode_read,mode_write)
       ! ok, these are known modes
    case default
       print *,"ERROR in SetBufrFileMode:"
       print *,"Unknown mode for opening a BUFR file: ",mode
       print *,"Allowed modes are: ",mode_read," for reading from"
       print *," and ",mode_write," for writing to a BUFR file"
       error_flag = error_programming
       return
    end select

    ! store the file mode
    BufrFile%BufrFileMode = mode

  end subroutine SetBufrFileMode
    !  #]
  function GetBufrFileMode(BufrFile) result(mode)
    !  #[
    type(BufrFileType), intent(in) :: BufrFile
    character(len=1)               :: mode        ! result

    ! return the stored file mode
    mode = BufrFile%BufrFileMode

  end function GetBufrFileMode
    !  #]
  subroutine OpenBufrFile(BufrFile,error_flag)
    !  #[
    ! Purpose: Open a BUFR file for reading or writing
    ! all needed inputs should be available in the BufrFile structure

    type(BufrFileType), intent(inout) :: BufrFile
    integer,            intent(out)   :: error_flag

    ! local variables
    integer :: bufr_error_flag
    integer :: size

    ! NOTE that this is the error reported by the BUFR library
    ! which uses totally different numbering then the error_flags
    ! usually used in the L2BP (except for no_error=0)

    ! init
    error_flag = no_error

    ! check whether the file exists or not. This allows us to define our own
    ! error print in case the file is missing or empty, and to warn in
    ! case an existing file gets overwritten.

    size = get_filesize(BufrFile%BufrFileName)
    if (BufrFile%BufrFileMode .eq. mode_read) then
       if (size .lt. 0) then
          print *,"ERROR in OpenBufrFile: "
          print *,"BUFR file not found: ",trim(BufrFile%BufrFileName)
          error_flag = error_opening_file
          return
       end if
       if (size .eq. 0) then
          print *,"WARNING in OpenBufrFile:"
          print *,"BUFR file seems empty: ",trim(BufrFile%BufrFileName)
       end if
    end if
    if (BufrFile%BufrFileMode .eq. mode_write) then
       if (size .ge. 0) then
          print *,"WARNING in OpenBufrFile: "
          print *,"BUFR file already exists: ",trim(BufrFile%BufrFileName)
          print *,"It will be overwritten ..."
       end if
    end if

    call pbopen(BufrFile%cFileUnit,   &
                BufrFile%BufrFileName,&
                BufrFile%BufrFileMode,&
                bufr_error_flag)
    if(bufr_error_flag.ne.0) then
       if (BufrFile%BufrFileMode .eq. mode_read) then
          print*,'Could not open input BUFR file: ',&
               trim(BufrFile%BufrFileName)
       else
          print*,'Could not open output BUFR file: ',&
               trim(BufrFile%BufrFileName)
       end if

       print *,"properties are:"
       call PrintBufrFileProperties(BufrFile,"BufrFile")
       print *,"c-return code is: bufr_error_flag=",bufr_error_flag
       error_flag = error_opening_file
       return
    end if

    BufrFile%FileOpen = .true.

  end subroutine OpenBufrFile
    !  #]
  subroutine CloseBufrFile(BufrFile,error_flag)
    !  #[ 
    ! Purpose: Close a BUFR file after reading or writing
    ! all needed inputs are available in the BufrFile structure

    type(BufrFileType), intent(inout) :: BufrFile
    integer,            intent(out)   :: error_flag

    ! local variables
    integer :: bufr_error_flag
    ! NOTE that this is the error reported by the BUFR library
    ! which uses totally different numbering then the error_flags
    ! usually used in the L2BP (except for no_error=0)

    ! init 
    error_flag = no_error

    ! sanity check
    ! (without this check the code aborts with a segmentation
    !  fault if you close an unopened file!)
    if (.not. BufrFile%FileOpen) then
       print *,"ERROR in CloseBufrMsg():"
       print *,"the current file seems not open!"
       print *,"could not close file: ",trim(BufrFile%BufrFileName)
       error_flag = error_closing_file
       return
    end if

    call pbclose(BufrFile%cFileUnit,&
                 bufr_error_flag)
    if(bufr_error_flag.ne.0) then
       print *,'Could not close input BUFR file: ',&
            trim(BufrFile%BufrFileName)
       error_flag = error_closing_file
       return
    end if

    BufrFile%FileOpen = .false.

  end subroutine CloseBufrFile
    !  #]
  subroutine ReadNextBufrMsg(BufrFile,BufrMsg,error_flag,Silent)
    !  #[
    type(BufrFileType),    intent(in)  :: BufrFile
    Type(BufrMessageType), intent(out) :: BufrMsg
    integer,               intent(out) :: error_flag
    logical, optional,     intent(in)  :: Silent

    ! local variables
    integer :: bufr_error_flag
    ! NOTE that this is the error reported by the BUFR library
    ! which uses totally different numbering then the error_flags
    ! usually used in the L2BP (except for no_error=0)
    logical :: be_Silent

    be_Silent = .false.
    if (present(Silent)) be_Silent = Silent

    ! some sanity checks
    if (.not. BufrFile%FileOpen) then
       print *,"ERROR in ReadNextBufrMsg():"
       print *,"a file must be open before a msg can be read!"
       print *,"could not read next BUFR msg from file: ",&       
            trim(BufrFile%BufrFileName)
       error_flag = error_reading_file
       return
    end if

    if (BufrFile%BufrFileMode .ne. mode_read) then
       print *,"ERROR in ReadNextBufrMsg():"
       print *,"a file must be opened in read mode before a msg can be read!"
       print *,"current mode seems te be: ",BufrFile%BufrFileMode
       print *,"could not read next BUFR msg from file: ",&       
            trim(BufrFile%BufrFileName)
       error_flag = error_reading_file
       return
    end if

    call pbbufr(BufrFile%cFileUnit, & ! input:  fileunit
                BufrMsg%buffer,     & ! output: the actual data
                MaxBufrMsgSizeBytes,& ! input:  size in bytes of the buffer
                BufrMsg%SizeBytes,  & ! output: size in bytes of the read msg
                bufr_error_flag)      ! output: error flag

    ! bufr_error_flag meaning: (copied from pbbufr.F)
    !   0  if a BUFR product has been successfully read
    !  -1  if end-of-file is hit before a BUFR product is read
    !  -3  if the size of KARRAY is not sufficient for the
    !      BUFR product

    select case (bufr_error_flag)
    case(0)
       ! all seems ok
    case(-1)
       if (.not. be_Silent) then
          print *,"ERROR in ReadNextBufrMsg():"
          print *,"could not read next BUFR msg from file: ",&
               trim(BufrFile%BufrFileName)
          print *,"End-of-File reached ..."
       end if
       error_flag = end_of_file_reached
       return
    case(-3)
       print *,"ERROR in ReadNextBufrMsg():"
       print *,"could not read next BUFR msg from file: ",&
            trim(BufrFile%BufrFileName)
       print *,"The array to store the binary encoded BUFR message is"
       print *,"too small. Current size is: ",MaxBufrMsgSizeBytes," bytes"
       print *,"If you are sure this is a valid BUFR message that you are"
       print *,"reading, then you should increase the value of"
       print *,"MaxBufrMsgSizeWords in module bufrwrapper."
       error_flag = error_reading_file
       return
    case default
       print *,"ERROR in ReadNextBufrMsg():"
       print *,"could not read next BUFR msg from file: ",&
            trim(BufrFile%BufrFileName)
       print *,"unimplemented BUFR library error code ..."
       error_flag = error_reading_file
       return
    end select

    ! if the reading was successfull, fill the nr of words as well
    BufrMsg%SizeWords = BufrMsg%SizeBytes/4+1

    !print *,"Read: ",BufrMsg%SizeWords," words"
    !print *,"Read: ",BufrMsg%SizeBytes," bytes"

  end subroutine ReadNextBufrMsg
    !  #]
  subroutine WriteBufrMsg(BufrFile,BufrMsg,error_flag)
    !  #[
    type(BufrFileType),    intent(in)  :: BufrFile
    Type(BufrMessageType), intent(in)  :: BufrMsg
    integer,               intent(out) :: error_flag

    ! local variables
    integer :: bufr_return_value, NrBytesToWrite
    ! NOTE that pbwrite returns -1 if the writing failed
    ! and it returns the nr of bytes written to file if successfull

    ! some sanity checks
    if (.not. BufrFile%FileOpen) then
       print *,"ERROR in WriteBufrMsg():"
       print *,"a file must be open before a msg can be written!"
       print *,"could not write BUFR msg to file: ",&       
            trim(BufrFile%BufrFileName)
       error_flag = error_writing_file
       return
    end if

    if (BufrFile%BufrFileMode .ne. mode_write) then
       print *,"ERROR inWrite BufrMsg():"
       print *,"a file must be opened in write mode "//&
            "before a msg can be written!"
       print *,"current mode seems te be: ",BufrFile%BufrFileMode
       print *,"could not write BUFR msg to file: ",&       
            trim(BufrFile%BufrFileName)
       error_flag = error_writing_file
       return
    end if

    ! note that the amount of bytes to be written must be a multiple of 4 ! 
    ! the pbwrite routine does not take this into account
    ! so we have to do it ourselves
    NrBytesToWrite = BufrMsg%SizeWords * 4

    call pbwrite(BufrFile%cFileUnit, & ! input: fileunit
                 BufrMsg%buffer,     & ! input: the actual date
                 NrBytesToWrite,     & ! input: size in bytes of the msg
                 bufr_return_value)    ! output: error flag or nr_of_bytes

    if (bufr_return_value .lt. 0) then
       print *,"ERROR in WriteBufrMsg():"
       print *,"could not read write BUFR msg to file: ",&
            trim(BufrFile%BufrFileName)
       error_flag = error_writing_file
       return
    end if

    !print *,"Written: ",bufr_return_value," bytes"

  end subroutine WriteBufrMsg
    !  #]
  function GetNrBufrMsgs(BufrFile) result(NrMsgs)
    !  #[
    ! retrieve the nr of valid BUFR messages in the current file
    ! -note that the file should not be open when this routine
    !  is called because inside this routine it is opened and closed again
    ! -if the file could not be opened, or if no valid msgs where
    !  found in the file, the function returns 0
    ! -note that errors will be printed, inside OpenBufrFile()
    !  CloseBufrFile() and ReadNextBufrMsg() so this function should never
    !  appear directly in a print or write statement
    !  (that will cause recursive IO, which some compilers dont like)

    ! Note: yes I know, reading all data, and then throwing it away again,
    ! is not the most efficient solution probably. But it works.
    ! What I am trying to do in this module is to define an interface 
    ! that I would like to use. 
    ! Performance improvements may then be implemented later
    ! behind the same interface, without the code that uses it
    ! being bothered.

    type(BufrFileType), intent(inout)  :: BufrFile ! input
    integer                            :: NrMsgs   ! result

    ! local variables
    integer               :: error_flag
    Type(BufrMessageType) :: BufrMsg

    ! init
    error_flag = no_error
    NrMsgs     = 0

    ! sanity check
    ! -file should not be open
    ! -file should have mode_read

    ! some sanity checks
    if (BufrFile%FileOpen) then
       print *,"ERROR in GetNrBufrMsgs():"
       print *,"a file should not be open when GetNrBufrMsgs is used on it!"
       print *,"could not determine NrBufrMsgs from file: ",&
            trim(BufrFile%BufrFileName)       
       return
    end if

    if (BufrFile%BufrFileMode .ne. mode_read) then
       print *,"ERROR in ReadNextBufrMsg():"
       print *,"a file must have read mode before GetNrBufrMsgs is used on it!"
       print *,"current mode seems te be: ",BufrFile%BufrFileMode
       print *,"could not determine NrBufrMsgs from file: ",&       
            trim(BufrFile%BufrFileName)       
       return
    end if

    call OpenBufrFile(BufrFile,error_flag)
    if (error_flag .ne. no_error) return

    msgloop: do
       call ReadNextBufrMsg(BufrFile,BufrMsg,error_flag,Silent=.true.)
       if (error_flag .eq. end_of_file_reached) then
          ! this is the expected thing to happen at the end
          ! of the file, so it is NOT an error
          error_flag = no_error
          exit msgloop
       else
          ! an error occurred, so abort           
          if (error_flag .ne. no_error) return
       end if

       ! a msg was read successfully, and EOF not yet reached
       ! so increment the counter and try again
       NrMsgs = NrMsgs + 1
    end do msgloop

    call CloseBufrFile(BufrFile,error_flag)
    if (error_flag .ne. no_error) return

  end function GetNrBufrMsgs
    !  #]
  !-----------------------------------------------------
  ! wrappers around the BUFRDC functions for de/encoding
  !-----------------------------------------------------
  !-----------------------------------------------------
end module BufrWrapper
