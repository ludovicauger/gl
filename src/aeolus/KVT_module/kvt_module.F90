module kvt_module
  !  #[ Description:
  ! KVT stands for key-value-terminator
  ! and is one of the formats used for writing Aeolus data
  ! to a binary file
  !
  ! created:     23-06-2005 by J. de Kloe, KNMI
  !
  ! Modifications:
  !  01-Mar-2006 J. de Kloe added a generic Compare_XML_to_KVT_item routine
  !                         that can be used in the several read*from_KVT
  !                         routines that we have now.
  !  13-Mar-3006 J. de Kloe added CompareAsReal option to the 
  !                         Compare_XML_to_KVT_item routine
  !  12-May-2006 D. Tan     Null use of ParKind1 module
  !  31-Jul-2006 J. de Kloe added buffered versions of the write routines
  !  26-Jun-2007 J. de Kloe activated actual comparing of integer and real
  !                         items in Compare_XML_to_KVT_item_Repl()
  !  16-Jan-2008 J. de Kloe phase out integer kind i_ 
  !  21-Jan-2008 J. de Kloe correct a typo in an error message
  !  10-Jun-2008 J. de Kloe added generic read/write routines
  !  26-Jan-2009 J. de Kloe fix typo in Compare_XML_to_KVT_item_Repl
  !  27-Feb-2012 J. de Kloe remove 2 unused parameters
  !  30-Oct-2012 J. de Kloe add case_insensitive_name and WarnOnly switches
  !  27-Nov-2012 J. de Kloe add check to enforce upper case tagnames during
  !                         KVT write and change all prints into logmsg calls
  !  21-Jan-2014 J. de Kloe remove workaround for lowercase tag names
  !  14-Mar-2014 J. de Kloe add a little equal_reals function
  !
  !  #]
  !  #[ Modules used:
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type
  USE Buffering, only: BufferedFile_type, &
                       WriteNextBytesBuffered, ReadNextBytesBuffered
  ! define the default integer and real to be used by the module
  USE Numerics, only: i8_, r8_
  USE ErrorHandler, only: no_error, error_programming, &
                          error_opening_file, error_reading_file,&
                          error_writing_file
  USE LunManager, only: get_lun, free_lun
  USE Compiler_Features, only: newline, backslash=>bs
  USE StringTools, only: contains_spaces, string2chararray, to_uppercase
  USE logging, only: logmsg, log_error, log_warn
  !  #]
  !  #[ Parameter/Variable/Type declarations
  
  implicit none

  ! make all module contents private, unless explicitely stated otherwise
  private


  ! the list of characters allowed in a numerical KVT item
  character(len=*), parameter :: allowed_char_string = "0123456789+-."

  integer,          parameter :: max_str_len = 256
  character(len=1), parameter :: space   = ' '
  character(len=1), parameter :: equals  = '='
  character(len=1), parameter :: quote   = '"'
  character(len=1), parameter :: unit_bracket_open  = '<'
  character(len=1), parameter :: unit_bracket_close = '>'
  !  #]
  !  #[ interfaces for overloading functions
  INTERFACE write_kvt_string
     module procedure write_kvt_string_unbuff, & ! old direct type
                      write_kvt_string_buff,   & ! old buffered type
                      write_kvt_string_gen       ! new generic type
  END INTERFACE
  INTERFACE write_spare_kvt_string
     module procedure write_spare_kvt_string_unbuff, & ! old direct type
                      write_spare_kvt_string_buff,   & ! old buffered type
                      write_spare_kvt_string_gen       ! new generic type
  END INTERFACE
  INTERFACE read_kvt_string
     module procedure read_kvt_string_unbuff, & ! old direct type
                      read_kvt_string_buff,   & ! old buffered type
                      read_kvt_string_gen       ! new generic type
  END INTERFACE
  INTERFACE read_spare_kvt_string
     module procedure read_spare_kvt_string_unbuff, & ! old direct type
                      read_spare_kvt_string_buff,   & ! old buffered type
                      read_spare_kvt_string_gen       ! new generic type
  END INTERFACE
  !  #]
  !  #[ Module interface
  ! parameters
  public :: max_str_len
  ! subroutines
  public :: write_kvt_string, write_spare_kvt_string, &
            read_kvt_string, read_spare_kvt_string, &
            Compare_XML_to_KVT_item_Repl, equal_reals
  !  #]
contains
  !----------------------------------------------------
  subroutine write_kvt_string_unbuff(fileunit,name,value,max_value_length,&
                                     error_flag,phys_unit,use_quotes)
    !  #[

    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: name
    character(len=*), intent(in)  :: value
    integer,          intent(in)  :: max_value_length
    integer,          intent(out) :: error_flag
    character(len=*), optional, intent(in) :: phys_unit
    logical    ,      optional, intent(in) :: use_quotes

    ! local variables
    character(len=max_str_len) :: kvt_str
    integer                    :: i, kvt_len, filepos

    ! init
    error_flag = no_error

    call construct_kvt_string(kvt_str,kvt_len,name,value,max_value_length,&
                              error_flag,phys_unit,use_quotes)
    IF (error_flag .ne. no_error) return

    ! write the string char by char to the output file
    inquire(unit=fileunit,nextrec=filepos)
    DO i=1,kvt_len
       write(fileunit,rec=filepos+i-1) kvt_str(i:i)
    END DO

  end subroutine write_kvt_string_unbuff
    !  #]
  subroutine write_kvt_string_buff(fileunit,name,value,max_value_length,&
                                   error_flag,phys_unit,use_quotes)
    !  #[
    TYPE(BufferedFile_type),    pointer     :: fileunit
    character(len=*),           intent(in)  :: name
    character(len=*),           intent(in)  :: value
    integer,                    intent(in)  :: max_value_length
    integer,                    intent(out) :: error_flag
    character(len=*), optional, intent(in)  :: phys_unit
    logical,          optional, intent(in)  :: use_quotes

    ! local variables
    character(len=max_str_len) :: kvt_str
    integer                    :: kvt_len

    ! init
    error_flag = no_error

    call construct_kvt_string(kvt_str,kvt_len,name,value,max_value_length,&
                              error_flag,phys_unit,use_quotes)
    IF (error_flag .ne. no_error) return

    ! write the string char by char to the buffered output file
    call WriteNextBytesBuffered(fileunit,kvt_len,&
                         string2chararray(kvt_str(1:kvt_len)),error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine write_kvt_string_buff
    !  #]
  subroutine write_kvt_string_gen(fileunit,name,value,max_value_length,&
                                  error_flag,phys_unit,use_quotes)
    !  #[
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit
    character(len=*), intent(in)  :: name
    character(len=*), intent(in)  :: value
    integer,          intent(in)  :: max_value_length
    integer,          intent(out) :: error_flag
    character(len=*), optional, intent(in) :: phys_unit
    logical,          optional, intent(in) :: use_quotes

    IF (fileunit%use_buffering) THEN
       call write_kvt_string_buff(fileunit%buffered_fileunit,&
                                  name,value,max_value_length,&
                                  error_flag,phys_unit,use_quotes)
    ELSE
       call write_kvt_string_unbuff(fileunit%fileunit,&
                                    name,value,max_value_length,&
                                    error_flag,phys_unit,use_quotes)
    END IF

  end subroutine write_kvt_string_gen
    !  #]
  subroutine construct_kvt_string(kvt_str,kvt_len,name,value,max_value_length,&
                                  error_flag,phys_unit,use_quotes)
    !  #[
    character(len=max_str_len), intent(out) :: kvt_str
    integer,                    intent(out) :: kvt_len
    character(len=*),           intent(in)  :: name
    character(len=*),           intent(in)  :: value
    integer,                    intent(in)  :: max_value_length
    integer,                    intent(out) :: error_flag
    character(len=*), optional, intent(in) :: phys_unit
    logical,          optional, intent(in) :: use_quotes

    ! local variables
    logical :: do_use_quotes
    character(len=max_str_len) :: tmp_value
    character(len=35) :: max_str_len_text
    character(len=35) :: max_value_length_text
    character(len=35) :: n_text
    integer :: value_length
    integer :: n  ! nr of characters in kvt_str

    ! init
    error_flag = no_error

    do_use_quotes = .false.
    IF (present(use_quotes)) do_use_quotes = use_quotes    

    ! check for proper use of the optional arguments
    IF (do_use_quotes .and. present(phys_unit)) THEN
       call logmsg(log_error,"ERROR in construct_kvt_string: "//&
            "adding a physics unit is only allowed for numerical values "//&
            "in which case the use_quotes switch should not be used !!!")
       error_flag = error_programming
       return
    END IF

    ! test to see if spaces are present inside the tag-name
    ! (this is not allowed!)
    IF (contains_spaces(name)) THEN
       call logmsg(log_error,"ERROR in construct_kvt_string:"//&
            "The tag name to be written in KVT format seems to hold spaces "//&
            "this is not allowed. You could add some underscores to the "//&
            "tag name to fix this...")
       error_flag = error_programming
       return
    END IF

    ! test to see if spaces are present inside the value string
    ! in which case the "use_quotes" option SHOULD be used !!!
    IF (.not. do_use_quotes) THEN
       IF (contains_spaces(value)) THEN
          call logmsg(log_error,"ERROR in construct_kvt_string: "//&
               "The value to be written in KVT format seems to hold spaces "//&
               "so the use_quotes option MUST be set, but this seems "//&
               "not to be the case ...")
          error_flag = error_programming
          return
       END IF
    END IF

    ! ensure that tag names use upper case only
    ! as was agreed by Fabio Buscaglione in his email of 15-Nov-2012
    IF ( trim(to_uppercase(name)) .ne. trim(name) ) THEN
       call logmsg(log_error,"ERROR in construct_kvt_string: "//&
            "tagnames in KVT format should be UPPER CASE ONLY! "//&
            "However, currently you are trying to use this tagname: "//&
            trim(name))
       error_flag = error_programming
       return
    END IF

    ! test if the size of the value fits in our tmp strings
    IF (max_value_length .gt. max_str_len) THEN
       write(max_str_len_text,*,err=998) max_str_len
       write(max_value_length_text,*,err=999) max_value_length
       call logmsg(log_error,"ERROR in construct_kvt_string:"//&
            " max_str_len is too small to hold this kvt value string !!!"//&
            " max_str_len = "//trim(adjustl(max_str_len_text))//&
            " max_value_length = "//trim(adjustl(max_value_length_text))//&
            " If this value is correct then increase the max_str_len"//&
            " parameter in the KVT_module...")
       error_flag = error_programming
       return
    END IF

    ! check the total string to be constructed ...
    n = len_trim(name)+1+max_value_length+1
    IF (do_use_quotes) n=n+2
    IF (present(phys_unit)) n=n+2+len_trim(phys_unit)
    IF (n .gt. max_str_len) THEN
       write(max_str_len_text,*,err=998) max_str_len
       write(n_text,*,err=997) n
       call logmsg(log_error,"ERROR in construct_kvt_string:"//&
            " max_str_len is too small to hold this kvt line !!!"//&
            " max_str_len = "//trim(adjustl(max_str_len_text))//&
            " length of kvt line to be written = "//trim(adjustl(n_text))//&
            " If this value is correct then increase the max_str_len"//&
            " parameter in the KVT_module...")
       error_flag = error_programming
       return
    END IF

    ! first add the name for this item
    n = len_trim(name)
    kvt_str(1:n) = name(1:n)

    ! then add the equals ('=') character
    n=n+1
    kvt_str(n:n) = equals

    IF (do_use_quotes) THEN
       ! then add a quote character if needed
       n=n+1
       kvt_str(n:n) = quote
    END IF

    ! then add the value with the requested amount of characters
    ! padded with spaces to fill the string if needed
    value_length = len_trim(value)
    IF (value_length .gt. max_value_length) THEN
       write(max_value_length_text,*,err=999) max_value_length
       call logmsg(log_warn,"WARNING: truncating this KVT item since"//&
            " it is to long !!! Max length specified is: "//&
            trim(adjustl(max_value_length_text))//&
            " value specified is: "//trim(value(1:value_length)))
       call logmsg(log_warn,"truncated value is: "//&
            value(1:max_value_length))
       value_length = max_value_length
    END IF
    ! copy the characters for value
    tmp_value(1:value_length) = value(1:value_length)
    ! padd the string with spaces if not already filled
    IF (value_length .lt. max_value_length) &
         tmp_value(value_length+1:max_value_length) = ' '

    ! now add the padded or truncated value to the kvt_str
    kvt_str(n+1:n+max_value_length) = tmp_value(1:max_value_length)
    n=n+max_value_length

    IF (do_use_quotes) THEN
       ! then add a second quote character if needed
       n=n+1
       kvt_str(n:n) = quote
    END IF

    IF (present(phys_unit)) THEN
       n=n+1
       kvt_str(n:n) = unit_bracket_open

       kvt_str(n+1:n+len_trim(phys_unit)) = trim(phys_unit)
       n=n+len_trim(phys_unit)

       n=n+1
       kvt_str(n:n) = unit_bracket_close
    END IF

    ! finally end with a newline character
    n=n+1
    kvt_str(n:n) = newline

    ! report nr of characters in the constructed string
    kvt_len = n

    return

    ! error handlers
997 call logmsg(log_error,"ERROR in construct_kvt_string: "//&
         "could not convert integer n to string")
    error_flag = error_programming
    return

998 call logmsg(log_error,"ERROR in construct_kvt_string: "//&
         "could not convert integer max_str_len to string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in construct_kvt_string: "//&
         "could not convert integer max_value_length to string")
    error_flag = error_programming
    return

  end subroutine construct_kvt_string
    !  #]
  !----------------------------------------------------
  subroutine write_spare_kvt_string_unbuff(fileunit,spare_length,error_flag)
    !  #[

    integer, intent(in)  :: fileunit
    integer, intent(in)  :: spare_length
    integer, intent(out) :: error_flag

    ! local variables
    integer :: i, filepos

    ! init
    error_flag = no_error

    ! write the string char by char to the output file
    inquire(unit=fileunit,nextrec=filepos)
    DO i=1,spare_length
       write(fileunit,rec=filepos+i-1) space
    END DO
    inquire(unit=fileunit,nextrec=filepos)
    write(fileunit,rec=filepos) newline

  end subroutine write_spare_kvt_string_unbuff
    !  #]
  subroutine write_spare_kvt_string_buff(fileunit,spare_length,error_flag)
    !  #[
    TYPE(BufferedFile_type), pointer :: fileunit
    integer, intent(in)  :: spare_length
    integer, intent(out) :: error_flag

    ! local variable
    character(len=1),dimension(max_str_len) :: tmp_str

    ! init
    error_flag = no_error

    tmp_str(:) = ' '
    tmp_str(spare_length+1:spare_length+1) = newline

    ! write the string char by char to the buffered output file
    call WriteNextBytesBuffered(fileunit,spare_length+1,tmp_str,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine write_spare_kvt_string_buff
    !  #]
  subroutine write_spare_kvt_string_gen(fileunit,spare_length,error_flag)
    !  #[
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit
    integer, intent(in)  :: spare_length
    integer, intent(out) :: error_flag


    IF (fileunit%use_buffering) THEN
       call write_spare_kvt_string_buff(fileunit%buffered_fileunit,&
                                        spare_length,error_flag)
    ELSE
       call write_spare_kvt_string_unbuff(fileunit%fileunit,&
                                          spare_length,error_flag)
    END IF

  end subroutine write_spare_kvt_string_gen
    !  #]
  !----------------------------------------------------
  subroutine read_kvt_string_unbuff(fileunit,expected_name,value,&
       error_flag,expected_value_length,expected_phys_unit,is_numerical,&
       expect_quotes)!,case_insensitive_name)
    !  #[
    integer,                    intent(in)  :: fileunit
    character(len=*),           intent(in)  :: expected_name
    character(len=*),           intent(out) :: value
    integer,                    intent(out) :: error_flag
    integer,                    intent(in)  :: expected_value_length
    character(len=*), optional, intent(in)  :: expected_phys_unit
    logical,          optional, intent(in)  :: is_numerical
    logical,          optional, intent(in)  :: expect_quotes
    !logical,          optional, intent(in)  :: case_insensitive_name

    ! local variables
    character(len=max_str_len) :: kvt_str
    character(len=1) :: tmp_char
    character(len=35) :: max_str_len_text
    integer :: i, filepos, str_length, ios

    ! init
    error_flag   = no_error
    value(:)     = ' '

    ! read the string char by char from the input file
    ! untill a newline is found, and give an error if the
    ! max_str_len is exceeded
    inquire(unit=fileunit,nextrec=filepos)
    i=1
    readloop: DO 
       read(fileunit,rec=filepos+i-1,iostat=ios) tmp_char
       IF (ios .ne. 0) goto 999
       IF (tmp_char .eq. newline) exit readloop
       kvt_str(i:i) = tmp_char
       i=i+1
       IF (i .gt. max_str_len) THEN 
          write(max_str_len_text,*,err=998) max_str_len
          call logmsg(log_error,"ERROR in subroutine read_kvt_string():"//&
               " no newline character was found or this item"//&
               " is too long to be stored in a string of size"//&
               " max_str_len = "//trim(adjustl(max_str_len_text))//&
               " expected name: ["//trim(expected_name)//"]"//&
               " current  item: ["//trim(kvt_str)//"]"//&
               " If this datafile is correct please increase the value"//&
               " of max_str_len in the file KVT_module.F90")
          error_flag = error_reading_file
          return
       END IF
    END DO readloop
    str_length = i-1 ! since pos i contains the newline character !

    call analyse_kvt_string(kvt_str,str_length,expected_name,value,&
       error_flag,expected_value_length,expected_phys_unit,is_numerical,&
       expect_quotes)!,case_insensitive_name)
    if (error_flag .ne. no_error) return

    return

998 call logmsg(log_error,"ERROR in read_kvt_string_unbuff: "//&
         "could not convert integer max_str_len to string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in subroutine read_kvt_string(): "//&
         "could not read any more characters for this item")
    error_flag = error_reading_file
    return

  end subroutine read_kvt_string_unbuff
    !  #]
  subroutine read_kvt_string_buff(fileunit,expected_name,value,&
       error_flag,expected_value_length,expected_phys_unit,is_numerical,&
       expect_quotes)!,case_insensitive_name)
    !  #[
    TYPE(BufferedFile_type),    pointer     :: fileunit
    character(len=*),           intent(in)  :: expected_name
    character(len=*),           intent(out) :: value
    integer,                    intent(out) :: error_flag
    integer,                    intent(in)  :: expected_value_length
    character(len=*), optional, intent(in)  :: expected_phys_unit
    logical,          optional, intent(in)  :: is_numerical
    logical,          optional, intent(in)  :: expect_quotes
    !logical,          optional, intent(in)  :: case_insensitive_name

    ! local variables
    character(len=max_str_len) :: kvt_str
    character(len=1), dimension(1) :: tmp_char
    character(len=35) :: max_str_len_text
    integer :: i, str_length

    ! init
    error_flag   = no_error
    value(:)     = ' '

    ! read the string char by char from the input file
    ! untill a newline is found, and give an error if the
    ! max_str_len is exceeded
    i=1
    readloop: DO 
       call ReadNextBytesBuffered(fileunit,1,tmp_char,error_flag)
       if (error_flag .ne. no_error) return

       IF (tmp_char(1) .eq. newline) exit readloop
       kvt_str(i:i) = tmp_char(1)
       i=i+1
       IF (i .gt. max_str_len) THEN
          write(max_str_len_text,*,err=998) max_str_len
           call logmsg(log_error,"ERROR in subroutine read_kvt_string():"//&
               " no newline character was found or this item"//&
               " is too long to be stored in a string of size"//&
               " max_str_len = "//trim(adjustl(max_str_len_text))//&
               " expected name: ["//trim(expected_name)//"]"//&
               " current  item: ["//trim(kvt_str)//"]"//&
               " If this datafile is correct please increase the value"//&
               " of max_str_len in the file KVT_module.F90")
          error_flag = error_reading_file
          return
       END IF
    END DO readloop
    str_length = i-1 ! since pos i contains the newline character !

    call analyse_kvt_string(kvt_str,str_length,expected_name,value,&
       error_flag,expected_value_length,expected_phys_unit,is_numerical,&
       expect_quotes)!,case_insensitive_name)
    if (error_flag .ne. no_error) return

    return

998 call logmsg(log_error,"ERROR in read_kvt_string_buff: "//&
         "could not convert integer max_str_len to string")
    error_flag = error_programming
    return

  end subroutine read_kvt_string_buff
    !  #]
  subroutine read_kvt_string_gen(fileunit,expected_name,value,&
       error_flag,expected_value_length,expected_phys_unit,is_numerical,&
       expect_quotes)!, case_insensitive_name)
    !  #[
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit
    character(len=*),           intent(in)  :: expected_name
    character(len=*),           intent(out) :: value
    integer,                    intent(out) :: error_flag
    integer,                    intent(in)  :: expected_value_length
    character(len=*), optional, intent(in)  :: expected_phys_unit
    logical,          optional, intent(in)  :: is_numerical
    logical,          optional, intent(in)  :: expect_quotes    
    !logical,          optional, intent(in)  :: case_insensitive_name

    IF (fileunit%use_buffering) THEN
       call read_kvt_string_buff(fileunit%buffered_fileunit,&
            expected_name,value,error_flag,expected_value_length,&
            expected_phys_unit,is_numerical,expect_quotes)!,&
            !case_insensitive_name)
    ELSE
       call read_kvt_string_unbuff(fileunit%fileunit,&
            expected_name,value,error_flag,expected_value_length,&
            expected_phys_unit,is_numerical,expect_quotes)!,&
            !case_insensitive_name)
    END IF

  end subroutine read_kvt_string_gen
    !  #]
  subroutine analyse_kvt_string(kvt_str,str_length,expected_name,value,&
       error_flag,expected_value_length,expected_phys_unit,is_numerical,&
       expect_quotes)!,case_insensitive_name)
    !  #[
    character(len=max_str_len), intent(in)  :: kvt_str
    integer,                    intent(in)  :: str_length
    character(len=*),           intent(in)  :: expected_name
    character(len=*),           intent(out) :: value
    integer,                    intent(out) :: error_flag
    integer,                    intent(in)  :: expected_value_length
    character(len=*), optional, intent(in)  :: expected_phys_unit
    logical,          optional, intent(in)  :: is_numerical
    logical,          optional, intent(in)  :: expect_quotes
    !logical,          optional, intent(in)  :: case_insensitive_name

    ! local variables
    character(len=max_str_len) :: name
    character(len=max_str_len) :: phys_unit
    character(len=35) :: expected_value_length_text
    character(len=35) :: value_length_text
    character(len=35) :: pos_text
    integer :: i, pos
    integer :: pos_of_equals_char
    integer :: value_length
    integer :: pos_of_opening_bracket 
    logical :: do_expect_phys_unit
    logical :: do_expect_quotes
    !logical :: do_case_insensitive_name
    logical :: expect_numerical_value
    logical :: wrong_name

    ! init
    error_flag   = no_error
    name(:)      = ' '
    value(:)     = ' '
    phys_unit(:) = ' '

    ! check the presence of the optional inputs
    do_expect_phys_unit = .false.
    IF (present(expected_phys_unit)) do_expect_phys_unit = .true.

    expect_numerical_value = .false.
    IF (present(is_numerical)) expect_numerical_value = is_numerical

    do_expect_quotes = .false.
    IF (present(expect_quotes)) do_expect_quotes = expect_quotes

    !do_case_insensitive_name = .false.
    !IF (present(case_insensitive_name)) &
    !     do_case_insensitive_name = case_insensitive_name

    ! sanity check on the optional inputs
    IF (do_expect_phys_unit) THEN
       IF (present(is_numerical)) THEN
          IF (.not. is_numerical) THEN
             call logmsg(log_error,"ERROR in read_kvt_string: "//&
                  "the optional switches expected_phys_unit and "//&
                  "is_numerical are conflicting !!! "//&
                  "phys_units may only be used for numerical fields !!!")
             error_flag = error_programming
             return
          END IF
       ELSE
          ! default is numerical in case of presence of phys_unit
          expect_numerical_value = .true.
       END IF
    END IF

    ! sanity check on the optional inputs
    IF (do_expect_quotes .and. do_expect_phys_unit) THEN
       call logmsg(log_error,"ERROR in read_kvt_string: "//&
            "the optional switches expect_quotes and expected_phys_unit "//&
            "should never be true together. For text values quotes "//&
            "should be used. For numerical strings a phys_unit may "//&
            "or may not be used, but quotes should not be used.")
       error_flag = error_programming
       return
    END IF

    ! searching for the location of the equals character
    pos_of_equals_char = -1
    DO i=1,str_length
       IF (kvt_str(i:i) .eq. equals) THEN
          pos_of_equals_char = i
          exit
       END IF
    END DO

    IF (pos_of_equals_char .eq. -1) THEN
       call logmsg(log_error,"ERROR in subroutine read_kvt_string(): "//&
            "no equals (=) character was found or this item "//&
            "A kvt item should always have the form: "//&
            "name=value"//backslash//"n "//&
            "expected name: ["//trim(expected_name)//"]"//&
            "current  item: ["//kvt_str(1:str_length)//"]")
       IF (len_trim(kvt_str(1:str_length)) .eq. 0) THEN
          call logmsg(log_error,&
               "==>Since this item consists of only spaces this might be "//&
               "a spare item. You should use the subroutine "//&
               "read_spare_kvt_string() to read such items !!!")
       END IF
       error_flag = error_reading_file
       return
    END IF

    ! init with spaces
    name(:) = ' ' 
    value(:) = ' '

    ! copy the result to the output strings
    name(1:pos_of_equals_char-1) = kvt_str(1:pos_of_equals_char-1)
    value_length = str_length-pos_of_equals_char
    value(1:value_length) = &
         kvt_str(pos_of_equals_char+1:str_length)

    ! debug prints
    !print *,"name  = [",trim(name),"]"
    !print *,"value = [",trim(value),"]"

    ! see if the name equals the expected name
    wrong_name = .false.
    !if (do_case_insensitive_name) then
    !   IF ( trim(to_uppercase(name)) .ne. &
    !        trim(to_uppercase(expected_name)) ) wrong_name = .true.
    !else
       ! check to verify that the TAG name is uppercase only
       ! as was agreed by Fabio Buscaglione in his email of 15-Nov-2012
       IF (trim(name) .ne. trim(to_uppercase(name))) wrong_name = .true.
       ! check that we have the expected name
       IF (trim(name) .ne. trim(expected_name)) wrong_name = .true.
    !end if

    IF (wrong_name) THEN
       IF (trim(name) .ne. trim(to_uppercase(name))) THEN
          call logmsg(log_error,"ERROR in subroutine read_kvt_string(): "//&
               "expected an item with uppercase name: "//&
               trim(to_uppercase(name))//&
               " but found an item with name: "//trim(name))
       ELSE
          call logmsg(log_error,"ERROR in subroutine read_kvt_string(): "//&
               "expected an item with name: "//trim(expected_name)//&
               " but found an item with name: "//trim(name))
       END IF
       error_flag = error_reading_file
       return
    END IF

    ! see if we have quotes, and if this was expected
    IF (do_expect_quotes) THEN
       IF (value(1:1) .eq. quote) THEN ! check on the start quote
          ! see if the closing quote is present
          IF (value(value_length:value_length) .eq. quote) THEN
             ! remove the quotes from the string value
             value(1:value_length-2) = value(2:value_length-1)
             value(value_length-1:value_length) = ' '
             value_length = value_length-2
          ELSE
             call logmsg(log_error,"ERROR in subroutine read_kvt_string(): "//&
                  "this item was expected to be a quoted string, but "//&
                  "an end quote seems not present "//&
                  "expected name: ["//trim(expected_name)//"]" //&
                  "item value = ["//trim(value)//"]")
             error_flag = error_reading_file
             return
          END IF
       ELSE
          ! no start quote found
          call logmsg(log_error,"ERROR in subroutine read_kvt_string(): "//&
               "this item was expected to be a quoted string, but no "//&
               "starting quote seems present "//&
               "expected name: ["//trim(expected_name)//"]" //&
               "item value = ["//trim(value)//"]")
          error_flag = error_reading_file
          return
       END IF
    ELSE
       ! check if there is no unexpected start quote
       IF (value(1:1) .eq. quote) THEN
          call logmsg(log_error,"ERROR in subroutine read_kvt_string(): "//&
               "this item was NOT expected to be a quoted string, but "//&
               "a start quote seems present "//&
               "expected name: ["//trim(expected_name)//"]"//&
               "item value = ["//trim(value)//"]")
          error_flag = error_reading_file
          return
       END IF
       ! check if there is no unexpected end quote
       IF (value(value_length:value_length) .eq. quote) THEN
          call logmsg(log_error,"ERROR in subroutine read_kvt_string(): "//&
               "this item was NOT expected to be a quoted string, but "//&
               "an end quote seems present "//&
               "expected name: ["//trim(expected_name)//"] "//&
               "item value = ["//trim(value)//"]")
          error_flag = error_reading_file
          return
       END IF
    END IF
    
    IF (do_expect_phys_unit) THEN
       ! remark: within a quotes string the <> characters are perfectly
       ! legal, so a physical unit might be added there, but this routine
       ! will not attempt to extract that unit, since quotes strings
       ! are not supposed to be numerical values. 
       
       ! searching for the location of the opening bracket
       pos_of_opening_bracket = -1
       DO i=1,value_length
          IF (value(i:i) .eq. unit_bracket_open) THEN
             pos_of_opening_bracket = i
             exit
          END IF
       END DO

       IF (pos_of_opening_bracket .eq. -1) THEN
          call logmsg(log_error,"ERROR in subroutine read_kvt_string(): "//&
               "this item was expected to be have a physical unit, but "//&
               "an opening bracket seems NOT present "//&
               "expected name: ["//trim(expected_name)//"] "//&
               "item value = ["//trim(value)//"]")
          error_flag = error_reading_file
          return
       END IF

       ! check for the presence of the closing bracket
       IF (value(value_length:value_length) .ne. unit_bracket_close) THEN
          call logmsg(log_error,"ERROR in subroutine read_kvt_string(): "//&
               "this item was expected to be have a physical unit, but "//&
               "a closing bracket seems NOT present "//&
               "expected name: ["//trim(expected_name)//"] "//&
               "item value = ["//trim(value)//"]")
          error_flag = error_reading_file
          return
       END IF

       ! extract the unit string
       phys_unit = value(pos_of_opening_bracket+1:value_length-1)

       ! check if this unit is what whas expected
       IF (trim(phys_unit) .ne. trim(expected_phys_unit)) THEN
          call logmsg(log_error,"ERROR in subroutine read_kvt_string(): "//&
               "expected phys_unit with name: <"//&
               trim(expected_phys_unit)//"> "//&
               "but found a phys_unit with name: <"//trim(phys_unit)//"> "//&
               "expected name: ["//trim(expected_name)//"] "//&
               "current item: ["//trim(value)//"]")
          error_flag = error_reading_file
          return
       END IF

       ! remove the phys_unit and the brackets from the value string
       value(pos_of_opening_bracket:value_length) = ' '
       value_length = pos_of_opening_bracket-1
    END IF

    ! check the length of the found string
    IF (expected_value_length .ne. value_length) THEN
       write(expected_value_length_text,*,err=997) expected_value_length
       write(value_length_text,*,err=998) value_length
       call logmsg(log_error,"ERROR in subroutine read_kvt_string(): "//&
            "the length of the value of this item "//&
            "does not match the expected length "//&
            "expected value length = "//&
            trim(adjustl(expected_value_length_text))//&
            " found value_length = "//trim(adjustl(value_length_text))//&
            " expected name: ["//trim(expected_name)//"]"//&
            " current item:  ["//trim(value)//"]")
       error_flag = error_reading_file
       return
    END IF

    IF (.not. do_expect_quotes) THEN
       IF (expect_numerical_value) THEN
          ! in case of no_quotes there should be a numerical value in
          ! the string, so check for invaluid characters
          pos = verify(trim(value),trim(allowed_char_string))
          IF (pos .ne. 0) THEN
             ! some illegal character appears to be present !!!
             write(pos_text,*,err=999) pos
             call logmsg(log_error,"ERROR in read_kvt_string: "//&
                  "an illegal character seems to "//&
                  "be present in this numerical item: "//&
                  "item name = ["//trim(name)//"] "//&
                  "item value = ["//trim(value)//"] "//&
                  "pos = "//trim(adjustl(pos_text))//&
                  " value(pos:pos) = "//value(pos:pos)//&
                  " allowed_char_string = ["//trim(allowed_char_string)//"]")
             error_flag = error_reading_file
             return
          END IF
       END IF
    END IF

    return

997 call logmsg(log_error,"ERROR in analyse_kvt_string: "//&
         "could not convert integer expected_value_length to string")
    error_flag = error_programming
    return

998 call logmsg(log_error,"ERROR in analyse_kvt_string: "//&
         "could not convert integer value_length to string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in analyse_kvt_string: "//&
         "could not convert integer pos to string")
    error_flag = error_programming
    return

  end subroutine analyse_kvt_string
    !  #]
  !----------------------------------------------------
  subroutine read_spare_kvt_string_unbuff(fileunit,spare_length,error_flag)
    !  #[

    integer, intent(in)  :: fileunit
    integer, intent(in)  :: spare_length
    integer, intent(out) :: error_flag
    
    ! local variables
    integer :: i, filepos, str_length, ios
    character(len=1) :: tmp_char
    character(len=max_str_len) :: tmp_string
    character(len=35) :: int_text, int_text2

    ! init
    error_flag = no_error

    ! read the string char by char from the input file
    ! untill a newline is found, and give an error if the
    ! max_str_len is exceeded
    inquire(unit=fileunit,nextrec=filepos)
    i=1
    readloop: DO 
       read(fileunit,rec=filepos+i-1,iostat=ios) tmp_char
       IF (ios .ne. 0) goto 996

       IF (tmp_char .eq. newline) exit readloop
       tmp_string(i:i) = tmp_char
       i=i+1
       IF (i .gt. max_str_len) THEN 
          write(int_text,*,err=997) max_str_len
          call logmsg(log_error,"ERROR in subroutine "//&
               "read_spare_kvt_string_unbuff():"//&
               "no newline character was found or this item "//&
               "is too long to be stored in a string of size "//&
               "max_str_len = "//trim(adjustl(int_text))//&
               " If this datafile is correct please increase the value"//&
               " of max_str_len in the file KVT_module.F90")
          error_flag = error_reading_file
          return
       END IF
    END DO readloop
    str_length = i-1 ! since pos i contains the newline character !

    ! check if the string contains only spaces
    IF (len_trim(tmp_string(1:str_length)) .ne. 0) THEN
       write(int_text,*,err=998) str_length
       call logmsg(log_error,&
            "ERROR in subroutine read_spare_kvt_string_unbuff(): "//&
            "This item should consiste of only spaces, but some other "//&
            "characters seem present !!! "//&
            "str_length="//trim(adjustl(int_text))//&
            " tmp_string = ["//tmp_string(1:str_length)//"]")
       error_flag = error_reading_file
       return
    END IF

    ! check the length of the found string of spaces
    IF (spare_length .ne. str_length) THEN
       write(int_text,*,err=998) str_length
       write(int_text2,*,err=999) spare_length
       call logmsg(log_error,&
            "ERROR in subroutine read_spare_kvt_string_unbuff(): "//&
            "the length of this spare item "//&
            "does not match the expected length "//&
            "expected spare_length = "//trim(adjustl(int_text2))//&
            " found str_length   = "//trim(adjustl(int_text))//&
            " current item: ["//tmp_string(1:str_length)//"]")
       error_flag = error_reading_file
       return
    END IF

    return

996 call logmsg(log_error,&
         "ERROR in subroutine read_spare_kvt_string_unbuff(): "//&
         "could not read any more characters for this item")
    error_flag = error_reading_file
    return

997 call logmsg(log_error,"ERROR in read_spare_kvt_string_unbuff: "//&
         "could not convert integer max_str_len to string")
    error_flag = error_programming
    return

998 call logmsg(log_error,"ERROR in read_spare_kvt_string_unbuff: "//&
         "could not convert integer str_length to string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in read_spare_kvt_string_unbuff: "//&
         "could not convert integer spare_length to string")
    error_flag = error_programming
    return

  end subroutine read_spare_kvt_string_unbuff
    !  #]
  subroutine read_spare_kvt_string_buff(fileunit,spare_length,error_flag)
    !  #[
    TYPE(BufferedFile_type), pointer :: fileunit
    integer, intent(in)  :: spare_length
    integer, intent(out) :: error_flag
    
    ! local variables
    integer :: i, str_length
    character(len=1), dimension(1) :: tmp_char
    character(len=max_str_len)     :: tmp_string
    character(len=35) :: int_text, int_text2

    ! init
    error_flag = no_error

    ! read the string char by char from the input file
    ! untill a newline is found, and give an error if the
    ! max_str_len is exceeded
    i=1
    readloop: DO 
       call ReadNextBytesBuffered(fileunit,1,tmp_char,error_flag)
       if (error_flag .ne. no_error) return

       IF (tmp_char(1) .eq. newline) exit readloop
       tmp_string(i:i) = tmp_char(1)
       i=i+1
       IF (i .gt. max_str_len) THEN 
            write(int_text,*,err=997) max_str_len
          call logmsg(log_error,"ERROR in subroutine "//&
               "read_spare_kvt_string_buff():"//&
               "no newline character was found or this item "//&
               "is too long to be stored in a string of size "//&
               "max_str_len = "//trim(adjustl(int_text))//&
               " If this datafile is correct please increase the value"//&
               " of max_str_len in the file KVT_module.F90")
          error_flag = error_reading_file
          return
       END IF
    END DO readloop
    str_length = i-1 ! since pos i contains the newline character !

    ! check if the string contains only spaces
    IF (len_trim(tmp_string(1:str_length)) .ne. 0) THEN
        write(int_text,*,err=998) str_length
       call logmsg(log_error,&
            "ERROR in subroutine read_spare_kvt_string_buff(): "//&
            "This item should consiste of only spaces, but some other "//&
            "characters seem present !!! "//&
            "str_length="//trim(adjustl(int_text))//&
            " tmp_string = ["//tmp_string(1:str_length)//"]")
       error_flag = error_reading_file
       return
    END IF

    ! check the length of the found string of spaces
    IF (spare_length .ne. str_length) THEN
       write(int_text,*,err=998) str_length
       write(int_text2,*,err=999) spare_length
       call logmsg(log_error,&
            "ERROR in subroutine read_spare_kvt_string_buff(): "//&
            "the length of this spare item "//&
            "does not match the expected length "//&
            "expected spare_length = "//trim(adjustl(int_text2))//&
            " found str_length   = "//trim(adjustl(int_text))//&
            " current item: ["//tmp_string(1:str_length)//"]")
       error_flag = error_reading_file
       return
    END IF

    return

997 call logmsg(log_error,"ERROR in read_spare_kvt_string_buff: "//&
         "could not convert integer max_str_len to string")
    error_flag = error_programming
    return

998 call logmsg(log_error,"ERROR in read_spare_kvt_string_buff: "//&
         "could not convert integer str_length to string")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in read_spare_kvt_string_buff: "//&
         "could not convert integer spare_length to string")
    error_flag = error_programming
    return

  end subroutine read_spare_kvt_string_buff
    !  #]
  subroutine read_spare_kvt_string_gen(fileunit,spare_length,error_flag)
    !  #[
    TYPE(DirectBinaryIO_fileunit_type), intent(in) :: fileunit
    integer, intent(in)  :: spare_length
    integer, intent(out) :: error_flag


    IF (fileunit%use_buffering) THEN
       call read_spare_kvt_string_buff(fileunit%buffered_fileunit,&
                                       spare_length,error_flag)
    ELSE
       call read_spare_kvt_string_unbuff(fileunit%fileunit,&
                                         spare_length,error_flag)
    END IF

  end subroutine read_spare_kvt_string_gen
    !  #]
  !----------------------------------------------------
  subroutine Compare_XML_to_KVT_item_Repl(XML_value,KVT_value,Item,error_flag,&
       CompareAsInteger,CompareAsReal,CompareAsDate,WarnOnly)
    !  #[ compare with a value in memory (usually XML), and replace 
    character(len=*), intent(inout) :: XML_value  ! filled or compared
    character(len=*), intent(in)    :: KVT_value  ! input
    character(len=*), intent(in)    :: Item       ! input
    integer,          intent(out)   :: error_flag ! output
    logical,optional, intent(in)    :: CompareAsInteger  ! switch
    logical,optional, intent(in)    :: CompareAsReal     ! switch
    logical,optional, intent(in)    :: CompareAsDate     ! switch
    logical,optional, intent(in)    :: WarnOnly          ! switch

    ! local variables
    logical :: do_CompareAsInteger
    logical :: do_CompareAsReal
    logical :: do_CompareAsDate
    logical :: do_WarnOnly

    logical :: ValuesDiffer
    integer :: ios
    integer(i8_) :: Temp_KVT_Int   ! temporary int*8
    integer(i8_) :: Temp_MPH_Int   ! temporary int*8
    real(r8_)    :: Temp_KVT_Real8 ! temporary real*8
    real(r8_)    :: Temp_MPH_Real8 ! temporary real*8

    ! initialise, to prevent the from being uninitialised
    ! when a read statement fails without reporting an error.
    ! (seems to happen with g95)
    Temp_KVT_Int = 0
    Temp_MPH_Int = 0
    Temp_KVT_Real8 = 0.
    Temp_MPH_Real8 = 0.

    error_flag = no_error

    do_CompareAsInteger = .false.
    IF (present(CompareAsInteger)) do_CompareAsInteger = CompareAsInteger

    do_CompareAsReal = .false.
    IF (present(CompareAsReal)) do_CompareAsReal = CompareAsReal

    do_CompareAsDate = .false.
    IF (present(CompareAsDate)) do_CompareAsDate = CompareAsDate

    do_WarnOnly = .false.
    IF (present(WarnOnly)) do_WarnOnly = WarnOnly

    ! compare the values
    ValuesDiffer = .false.

    ! TODO: remove this temporary exception
    !       when all filehandling has been implemented
    IF ( (trim(KVT_value) .eq. "") .and. &
         (trim(XML_value) .eq. "")       ) THEN
       ! store the result
       XML_value = KVT_value
       return
       ! this is an exception at the moment that occurs when
       ! an attempt is made to read a value from an empty XML (MPH/SPH) item
    END IF

    IF (do_CompareAsInteger) THEN
       ! convert to a numerical (integer) value
       read(KVT_value,*,iostat=ios) Temp_KVT_Int
       IF (ios .ne. 0) goto 990
       read(XML_value,*,iostat=ios) Temp_MPH_Int
       IF (ios .ne. 0) goto 991
       ! compare the integers to see if they are identical
       IF (Temp_KVT_Int .ne. Temp_MPH_Int) ValuesDiffer = .true.
    ELSE IF (do_CompareAsReal) THEN
       ! convert to a numerical (real) value
       ! should I add a delta here ?
       read(KVT_value,*,iostat=ios) Temp_KVT_Real8
       IF (ios .ne. 0) goto 992
       read(XML_value,*,iostat=ios) Temp_MPH_Real8
       IF (ios .ne. 0) goto 993
       ! compare the reals to see if they are identical
       ! the string values should be identical, except for the number of
       ! leading or trailing zeros. Therefore the numbers should be identical
       ! upto machine precision. 
       ! Nevertheless, allow a relative delta of 1:1.e-12,
       ValuesDiffer = equal_reals(Temp_KVT_Real8,Temp_MPH_Real8,1.e-12_r8_)
    ELSE IF (do_CompareAsDate) THEN
       ! real KVT dates have the precision for seconds upto the microsecond
       ! XML-converted to-KVT dates have just integer seconds, 
       ! so when comparing just throw away the last 6 digits of the second
       IF (KVT_value(1:21) .ne. XML_value(1:21)) THEN
          ValuesDiffer = .true.
       ELSE
          ! replace XML_Value by KVT_Value becase time is more accurate
          ! in KVT than in XML
          XML_value = KVT_value
       ENDIF
    ELSE
       ! just do a text compare
       if (trim(KVT_value) .ne. trim(XML_value)) ValuesDiffer = .true.
    END IF
    
    IF (ValuesDiffer) THEN
       ! TODO: make this an error once all fileformats are stable!
       call logmsg(log_warn,"WARNING in Compare_XML_to_KVT_item: "//&
            "XML and KVT values for the same item differ !!! "//&
            "XML: "//trim(Item)//": "//trim(XML_value)//&
            " KVT: "//trim(Item)//": "//trim(KVT_value)//&
            " keeping value from XML file for now")
       if (.not. do_WarnOnly) error_flag = error_reading_file
       return
    ELSE
       ! store the result
       XML_value = KVT_value
    END IF
 
    return

    ! error handlers
990 call logmsg(log_warn,"WARNING in Compare_XML_to_KVT_item(): "//&
         "Item name: "//trim(Item)//&
         " Could not convert KVT value: "//trim(KVT_value)//&
         " into an integer number ....")
    error_flag = error_reading_file
    return

991 call logmsg(log_warn,"WARNING in Compare_XML_to_KVT_item(): "//&
         "Item name: "//trim(Item)//&
         " Could not convert XML value: "//trim(XML_value)//&
         " into an integer number ....")
    error_flag = error_reading_file
    return

992 call logmsg(log_warn,"WARNING in Compare_XML_to_KVT_item(): "//&
         "Item name: "//trim(Item)//&
         " Could not convert KVT value: "//trim(KVT_value)//&
         " into a real number ....")
    error_flag = error_reading_file
    return

993 call logmsg(log_warn,"WARNING in Compare_XML_to_KVT_item(): "//&
         "Item name: "//trim(Item)//&
         " Could not convert XML value: "//trim(XML_value)//&
         " into a real number ....")
    error_flag = error_reading_file
    return

  END subroutine Compare_XML_to_KVT_item_Repl
  !  #]
  function equal_reals(x,y,eps) result(ValuesDiffer)
    !  #[ compare 2 reals using an eps value
    real(r8_), intent(in) :: x,y,eps ! input
    logical               :: ValuesDiffer ! result
    ! local variable
    real(r8_) :: delta

    ValuesDiffer = .false.
    delta = max(eps, eps * max(abs(x),abs(y)))
    if (abs(x-y) .gt. delta) &
         ValuesDiffer = .true.

  end function equal_reals
    !  #]
  !---------------------------------
end module kvt_module
