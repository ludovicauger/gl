module diff_module
  !  #[ documentation
  ! a collection of routines used by the difftool command
  !  
  ! written by: J. de Kloe, KNMI
  !
  ! Modifications:
  !  18-Jul-2006 J. de Kloe  added reporting of linenumbers
  !  11-Aug-2006 J. de Kloe  repaired a memory leak
  !  17-Aug-2006 P. Poli     changed linenumbers* from pointers to arrays
  !  15-Sep-2006 J. de Kloe  change text in error in case file cannot
  !                          bee opened.
  !  11-Dec-2006 J. de Kloe  added -i1/--ifort1  -i2/--ifort2 switches
  !  12-Dec-2006 J. de Kloe  implemented exception for empty files
  !  19-Feb-2007 J. de Kloe  using error_diff_tool_syntax_error imported
  !                          from the errorhandler now.
  !  19-Feb-2007 J. de Kloe  added a note on a newly found known problem
  !  18-Apr-2007 J. de Kloe  added use of Compiler_Features
  !  01-Jun-2007 J. de Kloe  fixed a small bug in the linenumber print
  !  03-Aug-2007 J. de Kloe  fixed a bug due to the double call to 
  !                          compare_words, which failed when one of the
  !                          words was a REALACC/ENDREALACC command
  !                          and the other was not.
  !  19-Oct-2007 J. de Kloe  added several nullify statements to
  !                          suppress g95 warnings
  !  16-Jan-2008 J. de Kloe  phase out integer kind i_ 
  !  26-Feb-2008 P. Poli     add --necsx1 switch
  !  03-Oct-2008 J. de Kloe  removed -i1/--ifort1  -i2/--ifort2 switches
  !                          and replaced by more generic code
  !  08-Oct-2008 J. de Kloe  Added reading of a second longlines testfile
  !                          needed to catch linebreaking on SUNOS
  !  12-Dec-2008 J. de Kloe  remove an unused variable
  !  13-Feb-2009 J. de Kloe  fix the bug that reals where not recognised
  !                          when they ended at the line breaking pos 
  !                          (typically the 80th char on a line for the SUN)
  !                          also make the determine_is_real() function a 
  !                          bit more generic.
  !  13-Feb-2009 J. de Kloe  removed the NECSX exception, since the output
  !                          of reals with missing exponent indicater 'E' 
  !                          or 'D' occurs for more compilers (at least 
  !                          also g95, see also the remarks in the 
  !                          normalise_real() subroutine.
  !  22-Jul-2009 J. de Kloe  added the REALABSACC/ENDREALABSACC
  !                          pair of commands
  !  04-Aug-2009 J. de Kloe  add a safetycheck on some special characters
  !  14-Aug-2009 J. de Kloe  fix typos in 2 error messages
  !  05-Aug-2010 J. de Kloe  added DIFFTOOLIGNORE/DIFFTOOLENDIGNORE commands
  !  06-Aug-2010 J. de Kloe  added a check to make sure the DIFFTOOLIGNORE
  !                          command to start an ignore block is present
  !                          in both files.
  !  06-Dec-2010 J. de Kloe  implemented the escape_commands() function
  !                          to prevent commands like REALACC to appear
  !                          in error messages (needed to be able to test
  !                          our testoutputs with this same difftool!)
  !  06-Dec-2010 J. de Kloe  implemented a fix for a bug that only occurred
  !                          at very special occasions when 
  !                          handle_broken_lines was active, and when a
  !                          line ended exactly at character 80 AND the
  !                          next line had no leading space (so the 1st line
  !                          used a default write and ended at column 80,
  !                          and the 2nd line used a formatted write....).
  !  02-May-2011 J. de Kloe  fix a subtle problem during reconstruction of
  !                          broken words that surfaced on the sun machine
  !  21-Jan-2014 J. de Kloe  add tests on all allocate statements
  !                          (but still the code may crash if stacksize is
  !                           too small, combined with the ifort compiler)
  !  15-Apr-2014 J. de Kloe  clean-ups to prevent real comparison warnings
  !  17-Aug-2017 J. de Kloe  adapt to handle cray fortran
  !                          and phase out the verbosity module
  !
  !  #]
  !  #[ known problems:
  !
  !     -Comparing of complex numbers may fail if the complex number
  !      contains any spaces. (this happens for example for the
  !      gfortran compiler). JK. 17-01-2006
  !      Example:
  !      most compilers print a complex number as follows:
  !           (1.00000000000000,0.500000000000000)
  !      however, gfortran currently prints it as:
  !           (  1.00000000000000     , 0.500000000000000     )
  !      (actually this example is not that dramatic: as long as the
  !      brackets and comma are not glued to the real number, they will
  !      just be compared as reals, which is OK I guess. The real trouble
  !      starts if some of the spaces are there and some are not ...)
  !      ==>proposed solution:
  !         use the write_complex_number() function available
  !         in the support/stringtools.F90 module, which prints
  !         complex numbers in a uniform way on all platforms
  !
  !     -Loading a file will fail in case the stack limit is smaller
  !      than the size of the file to be read (at least when compiling
  !      with ifort this gives trouble)
  !  #]
  !  #[ modules used
  USE ErrorHandler, only: no_error, error_cmdline_options, &
                          error_reading_file, error_opening_file, &
                          error_writing_file, &
                          error_programming, error_allocate, &
                          error_diff_tool_syntax_error
  USE LunManager,  only: get_lun, free_lun
  USE numerics,    only: r8_
  USE c_support,   only: get_filesize
  USE StringTools, only: Split_path_and_filename, Join_path_and_filename
  USE Compiler_Features, only: tabchar, retchar, newline, bs, getarg_aeolus
  !  #]
  !  #[ variables and parameters
  implicit none

  ! parameters
  character(len=*), parameter :: realacc_command_start    = "REALACC"
  character(len=*), parameter :: realacc_command_end      = "ENDREALACC"
  character(len=*), parameter :: realabsacc_command_start = "REALABSACC"
  character(len=*), parameter :: realabsacc_command_end   = "ENDREALABSACC"
  character(len=*), parameter :: ignore_command_start     = "DIFFTOOLIGNORE"
  character(len=*), parameter :: ignore_command_end       = "DIFFTOOLENDIGNORE"
    
  character, parameter :: space   = ' '

  ! a value to remember the module status
  logical, save :: module_is_initialised = .false.

  ! save some properties for this specific fortran compiler
  integer, private, save :: save_breakpoint_longline
  logical, private, save :: save_breakpoint_adds_space

  logical, parameter :: cray_ftn = .true.
  logical, save :: debug = .false.
  
  !  #]
contains
  !-----------------------------------------------------
  subroutine Init_diff_module(error_flag, debug_switch)
    !  #[
    integer, intent(out) :: error_flag
    logical, optional, intent(in) :: debug_switch
    
    ! local variables
    character(len=256) :: command, path
    character(len=256) :: filename, test_file, test_file2
    character(len=256) :: lb_properties_file
    character(len=*), parameter :: &
         test_filename          = "testfile_longlines.txt"
    character(len=*), parameter :: &
         test_filename2         = "testfile_longlines2.txt"
    character(len=*), parameter :: &
         lb_properties_filename = "linebreaking_properties.txt"
    integer :: breakpoint_longline, size
    logical :: breakpoint_adds_space

    ! init
    error_flag = no_error
    
    breakpoint_longline   = -1
    breakpoint_adds_space = .false.

    if (present(debug_switch)) then
       debug = debug_switch
       if (debug) &
            print *,"debug prints are activated."
    end if
    
    ! safety check
    if ( (tabchar .eq. retchar) .or. &
         (tabchar .eq. newline) .or. &
         (tabchar .eq. bs)      .or. &
         (retchar .eq. newline) .or. &
         (retchar .eq. bs)      .or. &
         (newline .eq. bs)           ) then
       print *,"There is a serious problem in the definition of some special"
       print *,"characters, like return, newline, backspace and tab."
       print *,"Probably you have used the wrong version of the "
       print *,"support/compiler_features.F90 module ..."
       print *,"Please fix this first before trying to use this difftool."
       error_flag = error_programming
       return
    end if

    ! get the full path of this tool
    call getarg_aeolus(0,command)
    !print *,"command=["//trim(command)//"]"
    ! note that the getarg function makes sure that the command holds no spaces

    call Split_path_and_filename(command,path,filename)
    !print *,"path=["//trim(path)//"]"
    !print *,"filename=["//trim(filename)//"]"

    test_file          = Join_path_and_filename(path,test_filename)
    test_file2         = Join_path_and_filename(path,test_filename2)
    lb_properties_file = Join_path_and_filename(path,lb_properties_filename)
    !print *,"testing for presence of line breaking properties_file=["//&
    !     trim(lb_properties_file)//"]"

    size = get_filesize(lb_properties_file)
    !print *,"size = ",size
    if (size .lt. 0) then
       !print *,"file not found !"
       call get_line_breaking_properties(test_file,test_file2,&
                                         breakpoint_longline,&
                                         breakpoint_adds_space,error_flag)
       if(error_flag .ne. no_error) return
       call save_line_breaking_properties(lb_properties_file,&
                                          breakpoint_longline,&
                                          breakpoint_adds_space,error_flag)
       if(error_flag .ne. no_error) return
    else
       !print *,"file found !"
       call read_line_breaking_properties(lb_properties_file,&
                                          breakpoint_longline,&
                                          breakpoint_adds_space,error_flag)
       if(error_flag .ne. no_error) return
    end if
    !print *,"breakpoint_longline,breakpoint_adds_space=",&
    !     breakpoint_longline,breakpoint_adds_space

    ! save these results in global variables for later use
    save_breakpoint_longline   = breakpoint_longline
    save_breakpoint_adds_space = breakpoint_adds_space

    IF (debug) THEN
       print *,"diff_module module has been initialised"
       if (save_breakpoint_longline .lt. -1) then
          ! these 2 lines are never executed, and just serve to suppress
          ! a warning about unused variables
          print *,"save_breakpoint_longline   = ",save_breakpoint_longline
          print *,"save_breakpoint_adds_space = ",save_breakpoint_adds_space
       end if
    END IF

    module_is_initialised = .true.

  end subroutine Init_diff_module
    !  #]
  subroutine get_line_breaking_properties(test_file,test_file2,&
                  breakpoint_longline,breakpoint_adds_space,error_flag)
    !  #[ a routine to get the line breaking properties for this compiler
    !  #[ interface
    character(len=*), intent(in)  :: test_file
    character(len=*), intent(in)  :: test_file2
    integer,          intent(out) :: breakpoint_longline
    logical,          intent(out) :: breakpoint_adds_space
    integer,          intent(out) :: error_flag
    !  #]
    !  #[ local variables and parameters
    integer :: fileunit, length1 !, length2 
    character(len=*), parameter :: longline = & ! length 150 chars
         "0123456789012345678901234567890123456789"//&
         "0123456789012345678901234567890123456789"//&
         "0123456789012345678901234567890123456789"//&
         "012345678901234567890123456789"
    integer, parameter :: expected_length_longline = 150
    ! note that 160 chars (as I tried first) might not be such
    ! a good idea, since it is a multiple of 80 (at which some compilers
    ! break the line), so that might end up in 3 lines of output ...

    character(len=256) :: testline1, testline2
    logical :: starts_with_space
    !  #]
    !  #[ init
    error_flag = no_error
    breakpoint_longline   = -1
    breakpoint_adds_space = .false.
    !  #]
    !  #[ create a test file
    ! by writing 2 very long lines,
    ! one formatted as ascii, the other using the default write
    fileunit = get_lun()
    open(unit=fileunit,file=test_file,status="replace",action="write",err=994)
    write(fileunit,"(a)",err=995) longline
    write(fileunit,*,    err=995) longline
    close(unit=fileunit)
    call free_lun(fileunit)
    !  #]
    !  #[ read the test file
    ! now read the same file, and analyse its contents
    ! to see if/how the lines are broken.
    fileunit = get_lun()
    open(unit=fileunit,file=test_file,status="old",action="read",err=996)

    ! read the 1st line
    testline1(:) = ' '
    read(fileunit,"(a)",err=997) testline1
    length1 = len_trim(testline1)
    starts_with_space = (testline1(1:1) .eq. ' ')

    !print *,"length1 = ",length1
    !print *,"starts_with_space = ",starts_with_space

    if (length1 .lt. expected_length_longline) then
       ! the line was broken ! so read the second part
       testline2(:) = ' '
       read(fileunit,"(a)",err=997) testline2
       !length2 = len_trim(testline2)
       starts_with_space = (testline2(1:1) .eq. ' ')

       !print *,"length2 = ",length2
       !print *,"starts_with_space = ",starts_with_space

       ! save the detected properties for testline 1 (1st part of 1st line)
       breakpoint_longline   = length1
       breakpoint_adds_space = starts_with_space
    end if

    ! read the 2nd line
    testline1(:) = ' '
    read(fileunit,"(a)",err=997) testline1
    length1 = len_trim(testline1)
    starts_with_space = (testline1(1:1) .eq. ' ')

    !print *,"length1 = ",length1
    !print *,"starts_with_space = ",starts_with_space

    if (length1 .lt. expected_length_longline) then
       ! the line was broken ! so read the second part
       testline2(:) = ' '
       read(fileunit,"(a)",err=997) testline2
       !length2 = len_trim(testline2)
       starts_with_space = (testline2(1:1) .eq. ' ')

       if (breakpoint_longline .ne. -1) then
          if (breakpoint_longline .ne. length1) then
             print *,"---"
             print *,"ERROR: it seems the current compiler uses an"
             print *,"inconsistent way of breaking long lines in the output!!"
             print *,"The difftool cannot yet handle this, so please use this"
             print *,"test case to implement this...."
             print *,"Ascii formatted write result:"
             print *,"   ==>breakpoint_longline   = ",breakpoint_longline
             print *,"   ==>breakpoint_adds_space = ",breakpoint_adds_space
             print *,"Default write result:"
             print *,"   ==>breakpoint_longline   = ",length1
             print *,"   ==>breakpoint_adds_space = ",starts_with_space
             print *,"---"
             error_flag = error_reading_file
             return
          end if
       end if

       ! save the detected properties for testline 1 (1st part of 2nd line)
       breakpoint_longline   = length1
       breakpoint_adds_space = starts_with_space

       !print *,"length2 = ",length2
       !print *,"starts_with_space = ",starts_with_space
    end if

    close(unit=fileunit)
    call free_lun(fileunit)
    !  #]
    !  #[ read the 2nd test file
    ! now try to read the file "testfile_longlines2.txt"
    ! which should have been generated before starting the diff_tool
    ! by running the script: "RunTestLongLines.sc"

    ! read the file, and analyse its contents
    ! to see if/how the lines are broken.
    fileunit = get_lun()
    open(unit=fileunit,file=test_file2,status="old",action="read",err=998)

    ! read the 1st line
    testline1(:) = ' '
    read(fileunit,"(a)",err=999) testline1
    length1 = len_trim(testline1)
    starts_with_space = (testline1(1:1) .eq. ' ')

    if (length1 .lt. expected_length_longline) then
       ! the line was broken ! so read the second part
       testline2(:) = ' '
       read(fileunit,"(a)",err=999) testline2
       !length2 = len_trim(testline2)
       starts_with_space = (testline2(1:1) .eq. ' ')

       !print *,"length2 = ",length2
       !print *,"starts_with_space = ",starts_with_space

       ! compare with the previous result
       if (breakpoint_longline .ne. -1) then
          if (breakpoint_longline .ne. length1) then
             print *,"---"
             print *,"ERROR: it seems the current compiler uses an"
             print *,"inconsistent way of breaking long lines in the output!!"
             print *,"Line breaking during file writing seems to differ"
             print *,"from line breaking during stoud writing !!!!"
             print *,""
             print *,"The difftool cannot yet handle this, so please use this"
             print *,"test case to implement this...."
             print *,"File writing result:"
             print *,"   ==>breakpoint_longline   = ",breakpoint_longline
             print *,"   ==>breakpoint_adds_space = ",breakpoint_adds_space
             print *,"stdout writing result:"
             print *,"   ==>breakpoint_longline   = ",length1
             print *,"   ==>breakpoint_adds_space = ",starts_with_space
             print *,"---"
             error_flag = error_reading_file
             return
          end if
       end if

       ! save the detected properties for testline 1 (1st part of 1st line)
       breakpoint_longline   = length1
       breakpoint_adds_space = starts_with_space
    end if

    close(unit=fileunit)
    call free_lun(fileunit)
    !  #]
    return
    !  #[ error handlers
994 print *,"ERROR: could not open test_file: "//trim(test_file)//&
         " for writing"
    error_flag = error_opening_file
    return

995 print *,"ERROR: could not write to test_file: "//trim(test_file)
    error_flag = error_writing_file
    return

996 print *,"ERROR: could not open test_file: "//trim(test_file)//&
         " for reading"
    error_flag = error_opening_file
    return

997 print *,"ERROR: could not read from test_file: "//trim(test_file)
    error_flag = error_reading_file
    return

998 print *,"ERROR: could not open test_file: "//trim(test_file2)//&
         " for reading"
    print *,"The script RunTestLongLines.sc should be run first"
    print *,"before using the difftool and Test_difftool programs !!!"
    error_flag = error_opening_file
    return

999 print *,"ERROR: could not read from test_file: "//trim(test_file2)
    error_flag = error_reading_file
    return

    !  #]
  end subroutine get_line_breaking_properties
    !  #]
  subroutine save_line_breaking_properties(lb_properties_file,&
                  breakpoint_longline,breakpoint_adds_space,error_flag)
    !  #[
    character(len=*), intent(in)  :: lb_properties_file
    integer,          intent(in)  :: breakpoint_longline
    logical,          intent(in)  :: breakpoint_adds_space
    integer,          intent(out) :: error_flag

    ! local variables and parameters
    integer :: fileunit

    ! init
    error_flag = no_error

    ! safe the detected line breaking properties to a small text file
    fileunit = get_lun()
    open(unit=fileunit,file=lb_properties_file,&
         status="replace",action="write",err=999)

    write(fileunit,"(i5,1x,a)") breakpoint_longline,"breakpoint_longline"
    if (breakpoint_adds_space) then
       write(fileunit,"(a)") "TRUE breakpoint_adds_space"
    else
       write(fileunit,"(a)") "FALSE breakpoint_adds_space"
    end if

    close(unit=fileunit)
    call free_lun(fileunit)

    return

999 print *,"ERROR: could not open file: "//trim(lb_properties_file)//&
         " for writing"
    error_flag = error_opening_file
    return

  end subroutine save_line_breaking_properties
    !  #]
  subroutine read_line_breaking_properties(lb_properties_file,&
                  breakpoint_longline,breakpoint_adds_space,error_flag)
    !  #[
    character(len=*), intent(in)  :: lb_properties_file
    integer,          intent(out) :: breakpoint_longline
    logical,          intent(out) :: breakpoint_adds_space
    integer,          intent(out) :: error_flag

    ! local variables and parameters
    integer :: fileunit
    character(len=256) :: text

    ! init
    error_flag = no_error

    ! load the detected line breaking properties from the small text file
    fileunit = get_lun()
    open(unit=fileunit,file=lb_properties_file,&
         status="old",action="read",err=997)

    read(fileunit,"(i5,1x,a)",err=998) breakpoint_longline,text
    read(fileunit,"(a)",err=998) text
    if (text(1:1) .eq. "T") then
       breakpoint_adds_space = .true.
    else
       breakpoint_adds_space = .false.
    end if

    close(unit=fileunit)
    call free_lun(fileunit)

    return

997 print *,"ERROR: could not open file: "//trim(lb_properties_file)//&
         " for reading"
    error_flag = error_opening_file
    return
998 print *,"ERROR: could not read data from file: "//&
         trim(lb_properties_file)
    error_flag = error_reading_file
    return

  end subroutine read_line_breaking_properties
    !  #]
  subroutine load_file(buffer,filename,error_flag)
    !  #[

    character(len=1), dimension(:), pointer :: buffer
    character(len=*), intent(in)  :: filename
    integer,      intent(out) :: error_flag

    ! local variables
    integer :: filesize, fileunit
    integer :: status, ios

    error_flag = no_error
    
    IF (associated(buffer)) THEN
       print *,"Error in load_file():"
       print *,"the pointer buffer should be nullified when entering"
       print *,"this subroutine, but it isn't"
       error_flag = error_programming
       return
    END IF

    filesize = get_filesize(filename)
    IF (filesize .lt. 0) THEN
       print *,"could not open file: ",trim(filename)
       error_flag = error_reading_file
       return
    END IF

    IF (filesize .eq. 0) THEN
       ! exception for zero length files
       nullify(buffer)
       return
    END IF

    allocate(buffer(filesize),STAT=status)
    IF (status .ne. 0) THEN
       print *,"allocating problem in load_file():"
       print *,"could not get memory to store the complete file"
       print *,"if this file is very big, increase the limit settings ..."
       error_flag = error_allocate
       return
    END IF

    fileunit = get_lun()
    open(unit=fileunit,file=filename,status="old",&
         action="read",access="direct",form="unformatted",&
         recl=filesize,ERR=999)

    ! NOTE: this next read statement will fail with the ifort compiler
    !       in case the buffer is larger than the stacksize limit 
    !       environment setting! Even if the same code runs just fine
    !       with all our other compilers for the same limit settings !
    !       Probably ifort creates a temporary array first to store all
    !       data, even though we already allocated the buffer above.
    !       This caused test106c in Test/main to fail on my machine
    !       since that one uses a file of size 8859364 bytes, while my 
    !       machine had only a stacksize limit of 8192 kbytes (8388608 bytes)
    !       After unlimiting the stacksize all just runs fine ....
    !
    read(fileunit,rec=1,iostat=ios) buffer
    IF (ios .ne. 0) goto 998

    close(unit=fileunit)
    call free_lun(fileunit)

!    IF (debug) &
!         print *,"buffer1 contains ",linecount1," lines"
!    END IF

    return

    ! Error handlers
998 print *,"ERROR could not read from inputfile: ",trim(filename)
    deallocate(buffer)
    error_flag = error_reading_file
    return
999 print *,"ERROR could not open inputfile: ",trim(filename)
    deallocate(buffer)
    error_flag = error_opening_file
    return

  end subroutine load_file

    !  #]
  subroutine compare_buffers_binary(buffer1,buffer2,buffers_differ,error_flag)
    !  #[

    character(len=1), dimension(:), pointer :: buffer1
    character(len=1), dimension(:), pointer :: buffer2
    logical,          intent(out) :: buffers_differ
    integer,          intent(out) :: error_flag

    ! local variables
    integer :: i

    error_flag = no_error
    buffers_differ = .false.
    IF (debug) &
         print *,"starting binary compare"

    ! this exception happens if both files have zero bytes
    IF ( .not. associated(buffer1) .and. &
         .not. associated(buffer2)       ) return

    ! this exception happens if file1 has zero bytes
    IF (.not. associated(buffer1)) THEN
       buffers_differ = .true.       
       return
    END IF

    ! this exception happens if file2 has zero bytes
    IF (.not. associated(buffer2)) THEN
       buffers_differ = .true.
       return
    END IF

    IF (size(buffer1) .ne. size(buffer2)) THEN
       buffers_differ = .true.
       return
    END IF

    DO i=1,size(buffer1)
       IF (buffer1(i) .ne. buffer2(i)) THEN
          buffers_differ = .true.
          return
       END IF
    END DO

  end subroutine compare_buffers_binary

    !  #]
  subroutine compare_buffers_word_by_word(buffer1, buffer2,&
                                          buffers_differ, error_flag)
    !  #[ main entry point for text comparisons
    character(len=1), dimension(:), pointer :: buffer1
    character(len=1), dimension(:), pointer :: buffer2
    logical,          intent(out) :: buffers_differ
    integer,          intent(out) :: error_flag

    ! local variables
    integer :: i,AllocStatus
    integer :: linecount1, linecount2
    integer :: size_buffer1, size_buffer2
    integer :: current_pos_buffer1, current_pos_buffer2
    integer :: line_start, line_end, len_w, len_r
    logical :: words_differ
    character(len=1), dimension(:), pointer :: word1
    character(len=1), dimension(:), pointer :: word2
    ! the next 4 are only used when handle_broken_lines is set
    character(len=1), dimension(:), pointer :: word1_remainder
    character(len=1), dimension(:), pointer :: word1_reconstructed
    character(len=1), dimension(:), pointer :: word2_remainder
    character(len=1), dimension(:), pointer :: word2_reconstructed
    integer,          dimension(:), allocatable :: linenumbers1
    integer,          dimension(:), allocatable :: linenumbers2
    logical :: msg_already_printed
    logical :: handle_broken_lines
    logical :: keep_word1, keep_word2
    logical :: cray_ftn_keep_word1, cray_ftn_keep_word2

    integer :: cray_ftn_repeats, cray_ftn_exp_repeats
    character(len=256) tmp_text
    
    ! init
    error_flag = no_error
    buffers_differ = .false.
    nullify(word1,word2)
    nullify(word1_remainder,word1_reconstructed)
    nullify(word2_remainder,word2_reconstructed)

    ! this replaces the former --ifort1/2 flags
    handle_broken_lines = .false.
    if (save_breakpoint_longline .gt. 0) &
         handle_broken_lines = .true.

    IF (debug) &
         print *,"starting ascii word-by-word compare"

    ! this exception happens if both files have zero bytes
     ! (still they should compare to be identical of course)
    IF ( .not. associated(buffer1) .and. &
         .not. associated(buffer2)       ) return

    ! this exception happens if file1 has zero bytes
    IF (.not. associated(buffer1)) THEN
       buffers_differ = .true. 
       return
    END IF

    ! this exception happens if file2 has zero bytes
    IF (.not. associated(buffer2)) THEN
       buffers_differ = .true.
       return
    END IF

    size_buffer1 = size(buffer1)
    size_buffer2 = size(buffer2)
    ! remark: it is not obvious that the 2 buffers are of equal size !
    ! they may differ due to differences in whitespace, etc.

    allocate(linenumbers1(size_buffer1),&
             linenumbers2(size_buffer2),stat=AllocStatus)
    if (AllocStatus .ne. 0) then
       print *,"Allocation problem in compare_buffers_word_by_word()"
       error_flag = error_allocate
       return
    end if

    linecount1 =  1
    line_start =  1 ! only used when handle_broken_lines is set
    line_end   = -1 ! only used when handle_broken_lines is set
    DO i=1,size_buffer1
       !  #[

       ! assign a linenumber to each byte in the buffer
       ! (not very efficient, but simplest way to implement it for 
       !  the moment)
       linenumbers1(i) = linecount1
       IF (buffer1(i) .eq. newline) linecount1 = linecount1 + 1

       IF (handle_broken_lines) THEN
          ! exception for lines broken at for example the 80th character
          ! by ifort compiled executables. Leave the newline in for this case
          ! to enable glueing the words together later
          !
          ! use the property that default formatted text output always
          ! starts with a space, and is truncated at for example the 80th
          ! character when compiling with ifort.....

          IF (buffer1(i) .eq. newline) THEN
             line_end =i
             IF (buffer1(line_start) .eq. ' ') THEN
                ! test print
                !print *,"line length = ",line_end-line_start+1
                IF (line_end-line_start .eq. save_breakpoint_longline) THEN
                   !print *,"leaving unwanted newline for now ..."
                   continue
                ELSE
                   ! for lines not equal to the value of
                   ! save_breakpoint_longline (typically 80 chars )
                   ! remove the newline
                   IF (buffer1(i) .eq. newline) buffer1(i) = space
                END IF
             ELSE
                ! for lines not starting with a space remove the newline
                IF (buffer1(i) .eq. newline) buffer1(i) = space
             END IF
             ! reset counters for next line
             line_start =  i+1
             line_end   = -1
          END IF
       ELSE
          IF (buffer1(i) .eq. newline) buffer1(i) = space
       END IF

       ! convert all other whitespaces (tabs, newlines etc) to real spaces
       IF (buffer1(i) .eq. tabchar) buffer1(i) = space
       IF (buffer1(i) .eq. retchar) buffer1(i) = space

       !  #]
    END DO
    IF (debug) &
         print *,"buffer1 contains ",linecount1," lines"

    ! dito for buffer2
    linecount2 =  1
    line_start =  1 ! only used when handle_broken_lines is set
    line_end   = -1 ! only used when handle_broken_lines is set
    DO i=1,size_buffer2
       !  #[

       ! assign a linenumber to each byte in the buffer
       linenumbers2(i) = linecount2
       IF (buffer2(i) .eq. newline) linecount2 = linecount2 + 1

       IF (handle_broken_lines) THEN
          ! exception for broken lines for buffer 2
          ! (see explanation above for buffer 1)

          IF (buffer2(i) .eq. newline) THEN
             line_end =i
             IF (buffer2(line_start) .eq. ' ') THEN
                ! test print
                !print *,"line length = ",line_end-line_start+1
                IF (line_end-line_start .eq. save_breakpoint_longline) THEN
                   !print *,"leaving unwanted newline for now ..."
                   continue
                ELSE
                   ! for lines not equal to the value of
                   ! save_breakpoint_longline (typically 80 chars )
                   ! remove the newline
                   IF (buffer2(i) .eq. newline) buffer2(i) = space
                END IF
             ELSE
                ! for lines not starting with a space remove the newline
                IF (buffer2(i) .eq. newline) buffer2(i) = space
             END IF
             ! reset counters for next line
             line_start =  i+1
             line_end   = -1
          END IF
       ELSE
          IF (buffer2(i) .eq. newline) buffer2(i) = space
       END IF

       ! convert all other whitespaces (tabs and ret chars) to real spaces
       IF (buffer2(i) .eq. tabchar) buffer2(i) = space
       IF (buffer2(i) .eq. retchar) buffer2(i) = space

       !  #]
    END DO
    IF (debug) &
         print *,"buffer2 contains ",linecount2," lines"

    ! walk through the buffers, word by word, and compare the words
    current_pos_buffer1 = 1
    current_pos_buffer2 = 1
    msg_already_printed = .false.
    keep_word1 = .false.
    keep_word2 = .false.
    cray_ftn_repeats = 0
    cray_ftn_exp_repeats = 0
    word_loop: DO
       if (keep_word1) then
          IF (debug) &
               print *,"buffer1, keeping word: ",trim(chararray2string(word1))
       else
          call get_next_word(buffer1,current_pos_buffer1,word1,error_flag)
          if (error_flag .ne. no_error) return
       end if
       if (keep_word2) then
          IF (debug) &
               print *,"buffer2, keeping word: ",trim(chararray2string(word2))
       else
          call get_next_word(buffer2,current_pos_buffer2,word2,error_flag)
          if (error_flag .ne. no_error) return
       end if

       IF (debug) THEN
          print *,"buffer1, word: ",trim(chararray2string(word1))
          print *,"buffer2, word: ",trim(chararray2string(word2))
       END IF

       call compare_words(chararray2string(word1),&
                          chararray2string(word2),&
                          words_differ, keep_word1, keep_word2, &
                          error_flag,silent=.true.)
       IF (error_flag .ne. no_error) THEN
          print *,'the problem occurred at:'
          print *,'buffer 1, line:',linenumbers1(current_pos_buffer1)
          print *,'buffer 2, line:',linenumbers2(current_pos_buffer2)
          return
       END IF

       !IF (words_differ) THEN
       !   print *,words_differ,handle_broken_lines,&
       !        (word1(size(word1)) .eq. newline) 
       !   print *,"ichar(word1(size(word1)-2)) = ",&
       !        ichar(word1(size(word1)-2)),word1(size(word1)-2)
       !   print *,"ichar(word1(size(word1)-1)) = ",&
       !        ichar(word1(size(word1)-2)),word1(size(word1)-1)
       !   print *,"ichar(word1(size(word1)  )) = ",&
       !        ichar(word1(size(word1)  )),word1(size(word1)  )
       !END IF

       
       IF ( words_differ .and. handle_broken_lines .and. &
            (word1(size(word1)) .eq. newline)      ) THEN
          !  #[ exception when handle_broken_lines is set:
          ! the output might be broken at for example the 80th 
          ! character, so glue 2 words from buffer1 together and try again

          call get_next_word(buffer1,current_pos_buffer1,word1_remainder,&
                             error_flag)
          if (error_flag .ne. no_error) return
          len_w = size(word1)-1 ! -1 to skip the newline character!
          len_r = size(word1_remainder)
          allocate(word1_reconstructed(len_w+len_r),STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             print *,"allocating problem in compare_buffers_word_by_word():"
             print *,"could not get memory to store the next word"
             print *,"if this file is very big, increase the limit settings ..."
             error_flag = error_allocate
             return
          END IF
          word1_reconstructed(1      :len_w      ) = word1(1:len_w)
          word1_reconstructed(len_w+1:len_w+len_r) = word1_remainder(1:len_r)
          IF (debug) THEN
             print *,"word1               = ["//&
                  chararray2string(word1)//"]"
             print *,"word1_remainder     = ["//&
                  chararray2string(word1_remainder)//"]"
             print *,"word1_reconstructed = ["//&
                  chararray2string(word1_reconstructed)//"]"
          END IF

          call compare_words(chararray2string(word1_reconstructed),&
                             chararray2string(word2),&
                             words_differ, keep_word1, keep_word2,error_flag)
          IF (error_flag .ne. no_error) return
          
          IF (words_differ) THEN
             msg_already_printed = .false.
          ELSE
             IF (debug) THEN
                print *,"handle_broken_lines: "//&
                     "word reconstruction seems succesfull !!!"
             END IF
          END IF
          deallocate(word1_remainder)
          deallocate(word1_reconstructed)

          !  #]
       END IF

       IF ( words_differ .and. handle_broken_lines .and. &
            (word2(size(word2)) .eq. newline)      ) THEN
          !  #[ exception when handle_broken_lines is set:
          ! the output might be broken at for example the 80th 
          ! character, so glue 2 words from buffer2 together and try again
          call get_next_word(buffer2,current_pos_buffer2,word2_remainder,&
                             error_flag)
          if (error_flag .ne. no_error) return

          len_w = size(word2)-1 ! -1 to skip the newline character!
          len_r = size(word2_remainder)
          allocate(word2_reconstructed(len_w+len_r),STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             print *,"allocating problem in compare_buffers_word_by_word():"
             print *,"could not get memory to store the next word"
             print *,"if this file is very big, increase the limit settings ..."
             error_flag = error_allocate
             return
          END IF
          word2_reconstructed(1      :len_w      ) = word2(1:len_w)
          word2_reconstructed(len_w+1:len_w+len_r) = word2_remainder(1:len_r)
          IF (debug) THEN
             print *,"word2               = ["//&
                  chararray2string(word2)//"]"
             print *,"word2_remainder     = ["//&
                  chararray2string(word2_remainder)//"]"
             print *,"word2_reconstructed = ["//&
                  chararray2string(word2_reconstructed)//"]"
          END IF

          call compare_words(chararray2string(word1),&
                             chararray2string(word2_reconstructed),&
                             words_differ, keep_word1, keep_word2, error_flag)
          IF (error_flag .ne. no_error) return
          
          IF (words_differ) THEN
             msg_already_printed = .false.
          ELSE
             IF (debug) THEN
                print *,"handle_broken_lines: "//&
                     "word reconstruction seems succesfull !!!"
             END IF
          END IF
          deallocate(word2_remainder)
          deallocate(word2_reconstructed)
          !  #]
       END IF

       IF (words_differ .and. cray_ftn) THEN
          !  #[ handle cray fortran, which sometimes adds commas
          !     when printing a list of numbers
          !     so try to remove any commas and compare again
          if (debug) then
             print *,"entering cray comma check"
             print *,'word1 = ', word1
             print *,'word2 = ', word2
          end if
          allocate(word1_reconstructed(size(word1)), &
                   word2_reconstructed(size(word2)),STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             print *,"allocating problem in compare_buffers_word_by_word():"
             print *,"could not get memory to store the next word"
             print *,"if this file is very big, increase the limit settings ..."
             error_flag = error_allocate
             return
          END IF
          word1_reconstructed(:) = word1(:)
          word2_reconstructed(:) = word2(:)
          do i=1, size(word1_reconstructed)
             if (word1_reconstructed(i) .eq. ',') &
                  word1_reconstructed(i) = ' '
          end do
          do i=1, size(word2_reconstructed)
             if (word2_reconstructed(i) .eq. ',') &
                  word2_reconstructed(i) = ' '
          end do

          if (debug) then
             print *,'word1_reconstructed = ', word1_reconstructed
             print *,'word2_reconstructed = ', word2_reconstructed
          end if
          call compare_words(chararray2string(word1_reconstructed),&
                             chararray2string(word2_reconstructed),&
                             words_differ, keep_word1, keep_word2, &
                             error_flag, silent=.true.)
          IF (error_flag .ne. no_error) return
          
          IF (words_differ) THEN
             msg_already_printed = .false.
          ELSE
             IF (debug) THEN
                print *,"word comparison, cray comma case, seems succesfull !!!"
             END IF
          END IF

          ! make sure removed comma is applied in multi check below as well
          word1(:) = word1_reconstructed(:)
          word2(:) = word2_reconstructed(:)
          
          deallocate(word1_reconstructed, word2_reconstructed)
          if (debug) &
               print *,"finished cray comma check"
          !  #]
       END IF

       IF (words_differ .and. cray_ftn) THEN
          !  #[ handle cray fortran, multiple number check
          !     when printing a multiple identical numbers
          !     cry fortran prints n*i in stead of i, i, i, i
          !     so try to adapt and compare again
          if (debug) then
             print *,"entering cray multi check"
             print *,'word1 = ', word1
             print *,'word2 = ', word2
          end if
          allocate(word1_reconstructed(size(word1)), &
                   word2_reconstructed(size(word2)),STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             print *,"allocating problem in compare_buffers_word_by_word():"
             print *,"could not get memory to store the next word"
             print *,"if this file is very big, increase the limit settings ..."
             error_flag = error_allocate
             return
          END IF

          word1_reconstructed(:) = word1(:)
          cray_ftn_keep_word1 = .false.
          multiloop1: do i=1, size(word1)
             if (word1(i) .eq. '*') then
                ! split word on '*' character
                word1_reconstructed(:) = ' '
                word1_reconstructed(1:size(word1)-i) = word1(i+1:size(word1))
                cray_ftn_keep_word1 = .true.
                cray_ftn_repeats = cray_ftn_repeats + 1

                IF (debug) &
                   print *,"word1(1:i-1) = ", word1(1:i-1)
                tmp_text = chararray2string(word1(1:i-1))
                read(tmp_text, *) cray_ftn_exp_repeats
                IF (debug) &
                     print *,"cray_ftn_exp_repeats = ", cray_ftn_exp_repeats
                exit multiloop1
             end if
          end do multiloop1

          word2_reconstructed(:) = word2(:)
          cray_ftn_keep_word2 = .false.
          multiloop2: do i=1, size(word2)
             if (word2(i) .eq. '*') then
                 ! split word on '*' character
                word2_reconstructed(:) = ' '
                word2_reconstructed(1:size(word2)-i) = word2(i+1:size(word2))
                cray_ftn_keep_word2 = .true.
                cray_ftn_repeats = cray_ftn_repeats + 1

                IF (debug) &
                     print *,"word2(1:i-1) = ", word2(1:i-1)
                tmp_text = chararray2string(word2(1:i-1))
                read(tmp_text, *) cray_ftn_exp_repeats
                IF (debug) &
                     print *,"cray_ftn_exp_repeats = ", cray_ftn_exp_repeats
                exit multiloop2
             end if
          end do multiloop2

          if (debug) then
             print *,'word1_reconstructed = ', word1_reconstructed
             print *,'word2_reconstructed = ', word2_reconstructed
             print *,'cray_ftn_keep_word1 = ', cray_ftn_keep_word1
             print *,'cray_ftn_keep_word2 = ', cray_ftn_keep_word2
             print *,"cray_ftn_repeats = ", cray_ftn_repeats
          end if
          call compare_words(chararray2string(word1_reconstructed),&
                             chararray2string(word2_reconstructed),&
                             words_differ, keep_word1, keep_word2, &
                             error_flag, silent=.true.)
          IF (error_flag .ne. no_error) return
          
          if (cray_ftn_repeats .ne. cray_ftn_exp_repeats) then
             keep_word1 = cray_ftn_keep_word1 .or. keep_word1
             keep_word2 = cray_ftn_keep_word2 .or. keep_word2
          end if
          if (cray_ftn_repeats .eq. cray_ftn_exp_repeats) then
             cray_ftn_repeats = 0
          end if
          
          IF (words_differ) THEN
             msg_already_printed = .false.
          ELSE
             IF (debug) THEN
                print *,"handle_broken_lines: "//&
                     "word comparison, cray multi case, seems succesfull !!!"
             END IF
          END IF
          
          deallocate(word1_reconstructed, word2_reconstructed)

          if (debug) then
             print *,'keep_word1 = ', keep_word1
             print *,'keep_word2 = ', keep_word2
             print *,"finished cray multi check"
          end if
          !  #]
       END IF
       
       IF (words_differ) THEN
          !  #[ display the details and quit
          IF (.not. msg_already_printed) THEN

             ! compare again, but now allow to print the message
             call compare_words(chararray2string(word1),&
                          chararray2string(word2),&
                          words_differ, keep_word1, keep_word2,error_flag,&
                          dont_switch_mode=.true.)
             IF (error_flag .ne. no_error) return
          END IF

          print *,"words differ !!!"

          ! print linenumbers of found difference
          print *,"this difference is located at:"
          IF (current_pos_buffer1 .le. size_buffer1) THEN
             print *,"line ",linenumbers1(current_pos_buffer1)," of buffer 1"
          ELSE
             print *,"beyond the end of buffer 1"
          END IF
          IF (current_pos_buffer2 .le. size_buffer2) THEN
             print *,"line ",linenumbers2(current_pos_buffer2)," of buffer 2"
          ELSE
             print *,"beyond the end of buffer 2"
          END IF

          ! print context of found difference
          print *,"context buffer 1:"
          call print_context(buffer1, current_pos_buffer1, error_flag)
          if (error_flag .ne. no_error) return

          print *,"context buffer 2:"
          call print_context(buffer2, current_pos_buffer2, error_flag)
          if (error_flag .ne. no_error) return

          buffers_differ = .true.

          deallocate(word1)
          deallocate(word2)
          deallocate(linenumbers1)
          deallocate(linenumbers2)

          return
          !  #]
       END IF

       if (.not. keep_word1) deallocate(word1)
       if (.not. keep_word2) deallocate(word2)

       IF (current_pos_buffer1 .gt. size_buffer1) exit word_loop
       IF (current_pos_buffer2 .gt. size_buffer2) exit word_loop
    END DO word_loop

    deallocate(linenumbers1)
    deallocate(linenumbers2)

  end subroutine compare_buffers_word_by_word
    !  #]
  subroutine get_next_word(buffer,current_pos,word,error_flag)
    !  #[
    character(len=1), dimension(:), pointer :: buffer ! input
    character(len=1), dimension(:), pointer :: word   ! result
    integer, intent(inout)  :: current_pos ! to be updated
    integer, intent(out) :: error_flag
    
    ! local variables
    integer :: i, status
    integer :: word_start, word_end, word_size
    integer :: size_buffer

    error_flag = no_error
    size_buffer = size(buffer)

    ! scan, start at current_pos, untill a non-space character is found
    i = current_pos

    ! safety catches
    IF (i .gt. size(buffer)) i = size(buffer)
    IF (i .lt. 1) i = 1

    search_word_begin: DO
       ! see if we are at a first character of a word
       ! Note that 2 words might be separated by a newline as well, in
       ! case handle_broken_lines is active, and a line is by accident
       ! exactly 80 characters long!
       IF ( (buffer(i) .ne. space) .and. &
            (buffer(i) .ne. newline)     ) exit search_word_begin 
       IF (i .ge. size_buffer)   exit search_word_begin ! safety catch
       i=i+1
    END DO search_word_begin
    word_start = i

    ! scan, start at current_pos, untill a space character is found
    search_word_end: DO
       ! see if we are at the first whitespace character after this word
       ! Note that 2 words might be separated by a newline as well, in
       ! case handle_broken_lines is active, and a line is by accident
       ! exactly 80 characters long!
       IF ( (buffer(i) .eq. space)  .or. &
            (buffer(i) .eq. newline)      ) exit search_word_end
       IF (i .ge. size_buffer)   exit search_word_end ! safety catch
       i=i+1
    END DO search_word_end
    if (buffer(i) .eq. newline) then
       ! keep the newline character when handle_broken_lines is active
       ! since this signals that an attempt should be made to glue 2
       ! pieces back together!
       word_end = i
    else
       word_end = i-1
    end if

    ! safety catch 
    IF (word_end .lt. word_start) word_end=word_start

    word_size = word_end-word_start+1
    allocate(word(word_size),STAT=status)
    IF (status .ne. 0) THEN
       print *,"allocating problem in get_next_word():"
       print *,"could not get memory to store the next word"
       print *,"if this file is very big, increase the limit settings ..."
       error_flag = error_allocate
       return
    END IF
    word(1:word_size) = buffer(word_start:word_end)

    !print *,"inside get_next_word: word = ",chararray2string(word)

    current_pos = word_end+1

  end subroutine get_next_word
    !  #]
  subroutine get_prev_word(buffer,current_pos,word,error_flag)
    !  #[
    character(len=1), dimension(:), pointer :: buffer ! input
    character(len=1), dimension(:), pointer :: word   ! result
    integer, intent(inout)  :: current_pos ! to be updated
    integer, intent(out) :: error_flag
    
    ! local variables
    integer :: i, status
    integer :: word_start, word_end, word_size

    error_flag = no_error

    ! scan, start at current_pos, untill a non-space character is found
    i = current_pos

    ! safety catches
    IF (i .gt. size(buffer)) i = size(buffer)
    IF (i .lt. 1) i = 1

    ! scan, start at current_pos, untill a non-space character is found
    search_word_end: DO
       IF (buffer(i) .ne. space) exit search_word_end ! word_end found
       IF (i .le. 1) exit search_word_end ! safety catch
       i=i-1
    END DO search_word_end
    word_end = i

    search_word_begin: DO
       IF (buffer(i) .eq. space) exit search_word_begin ! word_start found
       IF (i .le. 1)   exit search_word_begin ! safety catch
       i=i-1
    END DO search_word_begin
    word_start = i+1

    ! safety catch 
    IF (word_end .lt. word_start) word_end=word_start

    word_size = word_end-word_start+1
    allocate(word(word_size),STAT=status)
    IF (status .ne. 0) THEN
       print *,"allocating problem in get_prev_word():"
       print *,"could not get memory to store the next word"
       print *,"if this file is very big, increase the limit settings ..."
       error_flag = error_allocate
       return
    END IF
    word(1:word_size) = buffer(word_start:word_end)

    !print *,"inside get_prev_word: word = ",chararray2string(word)

    current_pos = word_start-1

  end subroutine get_prev_word
    !  #]
  subroutine compare_words(word1_input,word2_input,words_differ,&
                           keep_word1, keep_word2, &
                           error_flag,silent,dont_switch_mode)
    !  #[
    character(len=*),  intent(in)  :: word1_input  ! input
    character(len=*),  intent(in)  :: word2_input  ! input
    logical,           intent(out) :: words_differ ! result
    logical,           intent(out) :: keep_word1   ! result
    logical,           intent(out) :: keep_word2   ! result
    integer,           intent(out) :: error_flag   ! result
    logical, optional, intent(in)  :: silent              ! optional input
    logical, optional, intent(in)  :: dont_switch_mode    ! optional input

    ! local variables and parameters
    integer, parameter :: comparing_reals_rel    = 1
    integer, parameter :: comparing_reals_abs    = 2
    integer, parameter :: comparing_text         = 3
    integer, parameter :: comparing_switched_off = 4
    integer, save      :: comparing_mode = comparing_text

    integer,   save   :: acc
    real(r8_), save   :: allowed_rel_diff
    real(r8_), save   :: allowed_abs_diff

    integer           :: n, n1, n2, nc
    integer           :: n1_corrected, n2_corrected
    character(len=20) :: command
    logical           :: do_not_switch_mode
    logical           :: is_real_word1, is_real_word2
    logical           :: is_complex_word1, is_complex_word2
    logical           :: file1_at_ignore_end
    logical           :: file2_at_ignore_end
    logical           :: second_file_ok

    character(len=len(word1_input)+1) :: word1_local
    character(len=len(word1_input)+1) :: word1_local_part1
    character(len=len(word1_input)+1) :: word1_local_part2
    character(len=len(word2_input)+1) :: word2_local
    character(len=len(word2_input)+1) :: word2_local_part1
    character(len=len(word2_input)+1) :: word2_local_part2

    ! init
    words_differ = .false.
    error_flag   = no_error
    ! 2 special switches to allow skipping words for one of the files
    ! only when inside a DIFFTOOLIGNORE/DIFFTOOLENDIGNORE pair of commands
    keep_word1   = .false.
    keep_word2   = .false.

    ! dont_switch_mode should be set when this compare_words() routine
    ! is called twice on the same pair of words 
    ! (for example first in silent mode, then in non-silent mode).
    do_not_switch_mode = .false.
    if (present(dont_switch_mode)) &
         do_not_switch_mode = dont_switch_mode

    ! take into account the possibility that a newline character
    ! is glued to the end of the word (which is used as a signal
    ! when the handle-broken-lines switch is active)
    n1_corrected = len_trim(word1_input)
    if (n1_corrected .gt. 1) then
       if (word1_input(n1_corrected:n1_corrected) .eq. newline) then
          !print *,'n1_corrected=',n1_corrected,&
          !        ' word1_input = ['//word1_input//"]"
          n1_corrected = n1_corrected - 1
       end if
    end if

    n2_corrected = len_trim(word2_input)
    if (n2_corrected .gt. 1) then
       if (word2_input(n2_corrected:n2_corrected) .eq. newline) then
          !print *,'n2_corrected=',n2_corrected,&
          !        ' word2_input = ['//word2_input//"]"
          n2_corrected = n2_corrected - 1
       end if
    end if

    n = n1_corrected
    command = word1_input(1:n)

    nc = len(realacc_command_start)
    IF (n .ge. nc) THEN
       IF (word1_input(1:nc) .eq. realacc_command_start) &
            command = realacc_command_start
    END IF
    nc = len(realacc_command_end)
    IF (n .ge. nc) THEN
       IF (word1_input(1:nc) .eq. realacc_command_end) &
            command = realacc_command_end
    END IF
    nc = len(realabsacc_command_start)
    IF (n .ge. nc) THEN
       IF (word1_input(1:nc) .eq. realabsacc_command_start) &
            command = realabsacc_command_start
    END IF
    nc = len(realabsacc_command_end)
    IF (n .ge. nc) THEN
       IF (word1_input(1:nc) .eq. realabsacc_command_end) &
            command = realabsacc_command_end
    END IF
    nc = len(ignore_command_start)
    IF (n .ge. nc) THEN
       IF (word1_input(1:nc) .eq. ignore_command_start) &
            command = ignore_command_start
    END IF
    nc = len(ignore_command_end)
    IF (n .ge. nc) THEN
       IF (word1_input(1:nc) .eq. ignore_command_end) &
            command = ignore_command_end
    END IF    

    IF (.not. do_not_switch_mode) THEN
       select case (comparing_mode)
       case(comparing_text)
          !  #[
          ! NOTE: command may contain any word in the text to be compared,
          ! not just the special difftool commands, so it is not possible
          ! to use the default case in these rules below.
          select case (command)
          case(realacc_command_start) 
             IF (debug) &
                  print *,"Switching to comparing reals (relative)"
             comparing_mode = comparing_reals_rel
             ! get the accuracy
             call get_real_acc(word1_input,acc,error_flag)
             IF (error_flag .ne. no_error) return
             
             allowed_rel_diff = 1./(10.**acc)
             IF (debug) &
                  print *,"REALACC = ",acc," Allowed_rel_diff = ",&
                          allowed_rel_diff
             
          case(realabsacc_command_start) 
             IF (debug) &
                  print *,"Switching to comparing reals (absolute)"
             comparing_mode = comparing_reals_abs
             ! get the accuracy
             call get_real_absacc(word1_input,allowed_abs_diff,error_flag)
             IF (error_flag .ne. no_error) return
             
             IF (debug) &
                  print *,"REALABSACC = ",allowed_abs_diff
             
          case(ignore_command_start)
             IF (debug) &
                  print *,"Switching to ignore mode"
             comparing_mode = comparing_switched_off
             
          case(realacc_command_end, realabsacc_command_end,&
               ignore_command_end)
             print *,"ERROR in compare_words()"
             print *,"the command "//trim(escape_commands(command))//&
                  " should always follow"
             print *,"its start command but the order seems wrong here"
             print *,"word1_input = "//trim(escape_commands(word1_input))
             print *,"word2_input = "//trim(escape_commands(word2_input))
             error_flag = error_diff_tool_syntax_error
             return

          end select
          !  #]
       case(comparing_reals_rel)
          !  #[
          select case (command)
          case(realacc_command_end) 
             comparing_mode = comparing_text
             IF (debug) &
                  print *,"Switching to comparing text"
             ! finally check to verify that there is no junk glued to
             ! the end of the ENDREALACC command (which is not permitted!)
             nc = len(realacc_command_end)
             if (n .gt. nc) then
                print *,"Found unexpected junk following the "//&
                     trim(escape_commands(realacc_command_end))//" command!"
                print *,"This is not allowed."
                print *,"command     = "//trim(escape_commands(command))
                print *,"word1_input = "//trim(escape_commands(word1_input))
                print *,"word2_input = "//trim(escape_commands(word2_input))
                error_flag = error_diff_tool_syntax_error
                return
             end if
          case(realacc_command_start,realabsacc_command_start,&
               realabsacc_command_end,ignore_command_start,ignore_command_end)
             print *,"ERROR in compare_words()"
             print *,"the command "//&
                  trim(escape_commands(realacc_command_start))
             print *," should always be terminated by its end command,"
             print *,"but the commands seem mixed up here"
             print *,"command     = "//trim(escape_commands(command))
             print *,"word1_input = "//trim(escape_commands(word1_input))
             print *,"word2_input = "//trim(escape_commands(word2_input))
             error_flag = error_diff_tool_syntax_error
             return
          end select
          !  #]
       case(comparing_reals_abs)
          !  #[
          select case (command)
          case(realabsacc_command_end) 
             comparing_mode = comparing_text
             IF (debug) &
                  print *,"Switching to comparing text"
             ! finally check to verify that there is no junk glued to
             ! the end of the ENDREALABSACC command (which is not permitted!)
             nc=len(realabsacc_command_end)
             if (n .gt. nc) then
                print *,"Found unexpected junk following the "//&
                     trim(escape_commands(realabsacc_command_end))// " command!"
                print *,"This is not allowed."
                print *,"command     = "//trim(escape_commands(command))
                print *,"word1_input = "//trim(escape_commands(word1_input))
                print *,"word2_input = "//trim(escape_commands(word2_input))
                error_flag = error_diff_tool_syntax_error
                return
             end if
          case(realacc_command_start,realacc_command_end,&
               realabsacc_command_start,ignore_command_start,&
               ignore_command_end)
             print *,"ERROR in compare_words()"
             print *,"the command "//&
                  trim(escape_commands(realabsacc_command_start))
             print *," should always be terminated by its end command,"
             print *,"but the commands seem mixed up here"
             print *,"command     = "//trim(escape_commands(command))
             print *,"word1_input = "//trim(escape_commands(word1_input))
             print *,"word2_input = "//trim(escape_commands(word2_input))
             error_flag = error_diff_tool_syntax_error
             return
          end select
          !  #]
       case(comparing_switched_off)
          !  #[
          select case (command)
          case(ignore_command_end)
             ! special case: only end the ignore mode in case
             ! both files have this command in the current word !
             ! If one has a different word, than the number of words
             ! between the DIFFTOOLIGNORE/DIFFTOOLENDIGNORE markers
             ! differ for both files (which is allowed), and we need to
             ! swallow some more words before ending the ignore mode
             n2 = n2_corrected
             nc = len(ignore_command_end)
             IF (n2 .ge. nc) THEN
                IF (word2_input(1:nc) .eq. ignore_command_end) THEN
                   comparing_mode = comparing_text
                   IF (debug) &
                        print *,"Switching to comparing text"
                END IF
             END IF
             ! finally check to verify that there is no junk glued to
             ! the end of the DIFFTOOLENDIGNORE command 
             ! (which is not permitted!)
             nc = len(ignore_command_end)
             if (n .gt. nc) then
                print *,"Found unexpected junk following the "//&
                     trim(escape_commands(ignore_command_end))//" command!"
                print *,"This is not allowed."
                print *,"command     = "//trim(escape_commands(command))
                print *,"word1_input = "//trim(escape_commands(word1_input))
                print *,"word2_input = "//trim(escape_commands(word2_input))
                error_flag = error_diff_tool_syntax_error
                return
             end if
             ! note: the 2 words are still compared to each other below,
             ! even if they are a special difftool command,
             ! so checking the 2nd word for additional junk characters
             ! is not needed.
          case(realacc_command_start,realacc_command_end,&
               realabsacc_command_start,realabsacc_command_end,&
               ignore_command_start)
             print *,"ERROR in compare_words()"
             print *,"the command "//&
                  trim(escape_commands(ignore_command_start))//&
                  " should always be"
             print *,"terminated by its end command: "//&
                  trim(escape_commands(ignore_command_end))
             print *,"but the commands seem mixed up here"
             print *,"command     = "//trim(escape_commands(command))
             print *,"word1_input = "//trim(escape_commands(word1_input))
             print *,"word2_input = "//trim(escape_commands(word2_input))
             error_flag = error_diff_tool_syntax_error
             return
          end select
          !  #]
       case default
          !  #[ this should never happen !
          print *,"ERROR in compare_words(): impossible choice !!!"
          print *,"this should never happen !"
          error_flag = error_programming
          return
          !  #]
       end select
    END IF

    select case (comparing_mode)
    case(comparing_text)
       call textcompare_words(word1_input,word2_input,words_differ,silent)
    case(comparing_reals_rel)
       !  #[
       ! note that these next 2 calls also will normalise the real number
       ! and return a normalised version as word1_local,word2_local
       call determine_is_real(word1_input,word1_local,is_real_word1)
       call determine_is_real(word2_input,word2_local,is_real_word2)
       IF (is_real_word1 .and. is_real_word2) THEN
          ! comparing the words as real numbers, allowing differences
          ! in real numbers upto the specified accuracy
          call realacc_compare_words(word1_local,word2_local,&
                                     allowed_rel_diff,acc,&
                                     words_differ,silent)
       ELSE 
          ! check if we have a complex number
          call determine_is_complex(word1_input,word1_local_part1,word1_local_part2,is_complex_word1)
          call determine_is_complex(word2_input,word2_local_part1,word2_local_part2,is_complex_word2)
          IF (is_complex_word1 .and. is_complex_word2) THEN
             !print *,"complex number found !!!"
             ! compare the real parts
             call realacc_compare_words(word1_local_part1,word2_local_part1,&
                                        allowed_rel_diff,acc,words_differ,&
                                        silent)
             IF (words_differ) return
             ! compare the imaginary parts
             call realacc_compare_words(word1_local_part2,word2_local_part2,&
                                        allowed_rel_diff,acc,words_differ,&
                                        silent)
             IF (words_differ) return
          ELSE
             ! if the words are not reals, and also not complex numbers
             ! fall back to normal text comparison
             call textcompare_words(word1_input,word2_input,words_differ,silent)
          END IF
       END IF
       !  #]
    case(comparing_reals_abs)
       !  #[
       ! note that these next 2 calls also will normalise the real number
       ! and return a normalised version as word1_local,word2_local
       call determine_is_real(word1_input,word1_local,is_real_word1)
       call determine_is_real(word2_input,word2_local,is_real_word2)
       IF (is_real_word1 .and. is_real_word2) THEN
          ! comparing the words as real numbers, allowing differences
          ! in real numbers upto the specified accuracy
          call realabsacc_compare_words(word1_local,word2_local,&
                                        allowed_abs_diff,&
                                        words_differ,silent)
       ELSE 
          ! check if we have a complex number
          call determine_is_complex(word1_input,word1_local_part1,word1_local_part2,is_complex_word1)
          call determine_is_complex(word2_input,word2_local_part1,word2_local_part2,is_complex_word2)
          IF (is_complex_word1 .and. is_complex_word2) THEN
             !print *,"complex number found !!!"
             ! compare the real parts
             call realabsacc_compare_words(word1_local_part1,word2_local_part1,&
                                           allowed_abs_diff,words_differ,&
                                           silent)
             IF (words_differ) return
             ! compare the imaginary parts
             call realabsacc_compare_words(word1_local_part2,word2_local_part2,&
                                           allowed_abs_diff,words_differ,&
                                           silent)
             IF (words_differ) return
          ELSE
             ! if the words are not reals, and also not complex numbers
             ! fall back to normal text comparison
             call textcompare_words(word1_input,word2_input,words_differ,silent)
          END IF
       END IF
       !  #]
    case(comparing_switched_off)
       !  #[

       ! nothing is checked in this case, so just always 
       ! set words_differ to false
       words_differ = .false.

       ! special note:
       ! in case the number of words differs between a set of
       ! DIFFTOOLIGNORE/DIFFTOOLENDIGNORE markers, the difftool
       ! should compensate to allow this !

       file1_at_ignore_end = .false.
       file2_at_ignore_end = .false.

       nc = len(ignore_command_end)
       n1 = n
       IF (n1 .ge. nc) THEN
          IF (word1_input(1:nc) .eq. ignore_command_end) &
               file1_at_ignore_end = .true.
       END IF
       n2 = n2_corrected
       IF (n2 .ge. nc) THEN
          IF (word2_input(1:nc) .eq. ignore_command_end) &
               file2_at_ignore_end = .true.
       END IF

       if (file1_at_ignore_end .and. .not. file2_at_ignore_end) &
            keep_word1 = .true.
       if (.not. file1_at_ignore_end .and. file2_at_ignore_end) &
            keep_word2 = .true.

       ! special note 2:
       ! when starting an ignore block, it is required that this happens
       ! in both files in the same place, so check for the DIFFTOOLIGNORE
       ! switch in file 2 as well (without these lines the absense
       ! of this switch in file2 will be silently ignored)

       nc = len(ignore_command_start)
       !n1 = n
       !n2 = n
       IF (n1 .ge. nc) THEN
          IF (word1_input(1:nc) .eq. ignore_command_START) THEN
             second_file_ok = .false.
             IF (n2 .ge. nc) THEN
                IF (word2_input(1:nc) .eq. ignore_command_START) THEN
                   second_file_ok = .true.
                END IF
             END IF
             ! this is the only case for which the compare_words
             ! routine will report a difference when comparing_switched_off
             ! is set !
             IF (.not. second_file_ok) words_differ = .true.
          END IF
       END IF

       !  #]
    case default
       !  #[
          print *,"ERROR in compare_words(): undefined comparing mode !!!"
          error_flag = error_programming
          return
       !  #]
    end select

  end subroutine compare_words
    !  #]
  subroutine textcompare_words(word1,word2,words_differ,silent)
    !  #[ just compare the words as text
    character(len=*), intent(in)  :: word1 ! input
    character(len=*), intent(in)  :: word2 ! input
    logical,          intent(out) :: words_differ ! result
    logical, optional, intent(in)  :: silent ! optional input

    ! local variable
    logical :: be_silent
    integer :: len_w1, len_w2

    be_silent = .false.
    IF (present(silent)) be_silent = silent

    IF (debug) THEN
       print *,"textcompare for:"
       print *,"     word1 = ["//word1//"]"
       print *," and word2 = ["//word2//"]"
    END IF

    ! a newline is possible because of the handle_broken_lines
    ! reconstruction code
    len_w1 = len(word1)
    IF (word1(len_w1:len_w1) .eq. newline) len_w1 = len_w1-1
    len_w2 = len(word2)
    IF (word2(len_w2:len_w2) .eq. newline) len_w2 = len_w2-1

    words_differ      = .false.
    IF (word1(1:len_w1) .ne. word2(1:len_w2)) THEN
       IF (.not. be_silent) THEN
          print *,"difference found while comparing "
          print *,"words: ["//word1(1:len_w1)//"]"
          print *,"  and: ["//word2(1:len_w2)//"]"
       END IF
       words_differ = .true.
       return
    END IF

  end subroutine textcompare_words
  !  #]
  subroutine realacc_compare_words(word1,word2,allowed_rel_diff,acc,&
                                   words_differ,silent)
    !  #[ compare the words as reals
    character(len=*),  intent(in)  :: word1            ! input
    character(len=*),  intent(in)  :: word2            ! input
    real(r8_),         intent(in)  :: allowed_rel_diff ! input
    integer,           intent(in)  :: acc              ! input
    logical,           intent(out) :: words_differ     ! result
    logical, optional, intent(in)  :: silent ! optional input

    ! local variables
    logical :: be_silent

    ! exceptions to be able to compare inf for one compiler
    ! with huge() for another compiler
    logical          :: nr1_ge_maxreal
    logical          :: nr2_ge_maxreal
    logical          :: nr1_le_minreal
    logical          :: nr2_le_minreal

    real(r8_)        :: nr1, nr2, max_abs_val, allowed_abs_diff
    character(len=2) :: acc_str
    integer          :: ios
    real(r8_), parameter :: eps = 1.e-35_r8_

    be_silent = .false.
    IF (present(silent)) be_silent = silent

    IF (debug) &
         print *,"realacc_compare for word1 = ",word1," and word2 = ",word2

    nr1_ge_maxreal = .false.
    nr2_ge_maxreal = .false.
    nr1_le_minreal = .false.
    nr2_le_minreal = .false.
    
    read(word1,*,iostat=ios) nr1
    
    ! catch the read conversion errors in word1
    IF (ios .ne. 0) THEN
       IF (debug) THEN
          print *,"problem interpreting word1, maybe it is out of range?"
          print *,"nr1 = ",nr1," word1 = ",word1
          IF (word1(1:1) .eq. '-') THEN
             print *,"setting this number to -huge()"
          ELSE
             print *,"setting this number to huge()"
          END IF
       END IF
       IF (word1(1:1) .eq. '-') THEN
          nr1 = -huge(nr1)
       ELSE
          nr1 = huge(nr1)
       END IF
    END IF
    
    read(word2,*,iostat=ios) nr2
    
    ! catch the read conversion errors in word2
    IF (ios .ne. 0) THEN
       IF (debug) THEN
          print *,"problem interpreting word2, maybe it is out of range?"
          print *,"nr2 = ",nr2," word2 = ",word2
          print *,"setting this number to huge()"
          IF (word2(1:1) .eq. '-') THEN
             print *,"setting this number to -huge()"
          ELSE
             print *,"setting this number to huge()"
          END IF
       END IF
       IF (word2(1:1) .eq. '-') THEN
          nr2 = -huge(nr2)
       ELSE
          nr2 = huge(nr2)
       END IF
    END IF
    
    IF (nr1 .ge.  huge(nr1) ) nr1_ge_maxreal = .true.
    IF (nr2 .ge.  huge(nr2) ) nr2_ge_maxreal = .true.
    IF (nr1 .le. -huge(nr1) ) nr1_le_minreal = .true.
    IF (nr2 .le. -huge(nr2) ) nr2_le_minreal = .true.
    
    IF ( nr1_ge_maxreal .and. nr2_ge_maxreal) THEN
       IF (debug) THEN
          print *,"nr1 = ",nr1," word1 = ",word1
          print *,"nr2 = ",nr2," word2 = ",word2
          print *,"these huge/inf numbers are assumed to be equal"
       ENDIF
       return
    ENDIF
    
    IF ( nr1_le_minreal .and. nr2_le_minreal) THEN
       IF (debug) THEN
          print *,"nr1 = ",nr1," word1 = ",word1
          print *,"nr2 = ",nr2," word2 = ",word2
          print *,"these -huge/-inf numbers are assumed to be equal"
       END IF
       return
    ENDIF
    
    max_abs_val = max(abs(nr1),abs(nr2))
          
    ! exception in case of zero, because a relative 
    ! diff makes no sence in that case
    IF ( (abs(nr1) .lt. eps) .or. (abs(nr2) .lt. eps) ) THEN
       allowed_abs_diff = allowed_rel_diff*1.0_r8_
    ELSE
       allowed_abs_diff = allowed_rel_diff*max_abs_val
    END IF
    
    IF (abs(nr1-nr2) .gt. allowed_abs_diff) THEN
       IF (.not. be_silent) THEN
          print *,"difference found while ",&
               "comparing reals: [",trim(word1),&
               "] and [",trim(word2),"]"
          write(acc_str,"(i2.2)") acc
          print *,"REALACC(",acc_str,") allowed_rel_diff = ",allowed_rel_diff,&
               " ENDREALACC"
          print *,"REALACC(",acc_str,") allowed_abs_diff = ",allowed_abs_diff,&
               " ENDREALACC"
          print *,"REALACC(",acc_str,") nr1 = ",nr1," nr2 = ",nr2," ENDREALACC"
       END IF
       words_differ=.true.
       return
    END IF

  end subroutine realacc_compare_words
  !  #]
  subroutine realabsacc_compare_words(word1,word2,allowed_abs_diff,&
                                      words_differ,silent)
    !  #[ compare the words as reals
    character(len=*),  intent(in)  :: word1           ! input
    character(len=*),  intent(in)  :: word2           ! input
    real(r8_),         intent(in)  :: allowed_abs_diff! input
    logical,           intent(out) :: words_differ    ! result
    logical, optional, intent(in)  :: silent ! optional input

    ! local variables
    logical :: be_silent

    ! exceptions to be able to compare inf for one compiler
    ! with huge() for another compiler
    logical          :: nr1_ge_maxreal
    logical          :: nr2_ge_maxreal
    logical          :: nr1_le_minreal
    logical          :: nr2_le_minreal

    real(r8_)        :: nr1, nr2
    integer          :: ios

    be_silent = .false.
    IF (present(silent)) be_silent = silent

    IF (debug) &
         print *,"realabsacc_compare for word1 = ",word1," and word2 = ",word2

    nr1_ge_maxreal = .false.
    nr2_ge_maxreal = .false.
    nr1_le_minreal = .false.
    nr2_le_minreal = .false.
    
    read(word1,*,iostat=ios) nr1
    
    ! catch the read conversion errors in word1
    IF (ios .ne. 0) THEN
       IF (debug) THEN
          print *,"problem interpreting word1, maybe it is out of range?"
          print *,"nr1 = ",nr1," word1 = ",word1
          IF (word1(1:1) .eq. '-') THEN
             print *,"setting this number to -huge()"
          ELSE
             print *,"setting this number to huge()"
          END IF
       END IF
       IF (word1(1:1) .eq. '-') THEN
          nr1 = -huge(nr1)
       ELSE
          nr1 = huge(nr1)
       END IF
    END IF
    
    read(word2,*,iostat=ios) nr2
    
    ! catch the read conversion errors in word2
    IF (ios .ne. 0) THEN
       IF (debug) THEN
          print *,"problem interpreting word2, maybe it is out of range?"
          print *,"nr2 = ",nr2," word2 = ",word2
          print *,"setting this number to huge()"
          IF (word2(1:1) .eq. '-') THEN
             print *,"setting this number to -huge()"
          ELSE
             print *,"setting this number to huge()"
          END IF
       END IF
       IF (word2(1:1) .eq. '-') THEN
          nr2 = -huge(nr2)
       ELSE
          nr2 = huge(nr2)
       END IF
    END IF
    
    IF (nr1 .ge.  huge(nr1) ) nr1_ge_maxreal = .true.
    IF (nr2 .ge.  huge(nr2) ) nr2_ge_maxreal = .true.
    IF (nr1 .le. -huge(nr1) ) nr1_le_minreal = .true.
    IF (nr2 .le. -huge(nr2) ) nr2_le_minreal = .true.
    
    IF ( nr1_ge_maxreal .and. nr2_ge_maxreal) THEN
       IF (debug) THEN
          print *,"nr1 = ",nr1," word1 = ",word1
          print *,"nr2 = ",nr2," word2 = ",word2
          print *,"these huge/inf numbers are assumed to be equal"
       ENDIF
       return
    ENDIF
    
    IF ( nr1_le_minreal .and. nr2_le_minreal) THEN
       IF (debug) THEN
          print *,"nr1 = ",nr1," word1 = ",word1
          print *,"nr2 = ",nr2," word2 = ",word2
          print *,"these -huge/-inf numbers are assumed to be equal"
       END IF
       return
    ENDIF
    
    IF (abs(nr1-nr2) .gt. allowed_abs_diff) THEN
       IF (.not. be_silent) THEN
          print *,"difference found while ",&
               "comparing reals: [",trim(word1),&
               "] and [",trim(word2),"]"
          print *,"REALACC(12) allowed_abs_diff = ",allowed_abs_diff,&
               " ENDREALACC"
          print *,"REALACC(12) nr1 = ",nr1," nr2 = ",nr2," ENDREALACC"
       END IF
       words_differ=.true.
       return
    END IF
    
  end subroutine realabsacc_compare_words
  !  #]
  subroutine print_context(buffer, current_pos_buffer,error_flag)
    !  #[ 
    character(len=1), dimension(:), pointer    :: buffer             ! input
    integer,                        intent(in) :: current_pos_buffer ! input
    integer, intent(out) :: error_flag

    ! local variables
    integer, parameter :: nr_context_words = 5
    integer :: copied_current_pos
    integer :: context_start
    integer :: context_end
    integer :: w, size_buffer
    character(len=1), dimension(:), pointer :: word   ! result

    nullify(word)
    error_flag = no_error
    copied_current_pos = current_pos_buffer
    size_buffer        = size(buffer)

    ! loop back a given nr of words
    backwardloop: DO w=1,nr_context_words
       call get_prev_word(buffer,copied_current_pos,word,error_flag)
       if (error_flag .ne. no_error) return

       !print *,"word ",w," : [",chararray2string(word),"]"
       deallocate(word)
       IF (copied_current_pos .le. 1) exit backwardloop
    END DO backwardloop
    context_start = copied_current_pos
    IF (context_start .lt. 1) context_start = 1

    copied_current_pos = current_pos_buffer
    ! loop forward a given nr of words
    forwardloop: DO w=1,nr_context_words
       call get_next_word(buffer,copied_current_pos,word,error_flag)
       if (error_flag .ne. no_error) return
       
       !print *,"word ",w," : [",chararray2string(word),"]"
       deallocate(word)
       IF (copied_current_pos .ge. size_buffer) exit forwardloop
    END DO forwardloop
    context_end = copied_current_pos
    IF (context_end .gt. size_buffer) context_end = size_buffer

    print *,chararray2string(buffer(context_start:context_end))

  end subroutine print_context
    !  #]
  function chararray2string(chararray,remove_newline) result(text)
    !  #[
    character(len=1), dimension(:) :: chararray      ! input
    character(len=size(chararray)) :: text           ! output
    logical, optional, intent(in)  :: remove_newline ! optional input

    integer :: n,i
    n = size(chararray)
    text = transfer(chararray,text)

    IF (present(remove_newline)) THEN
       IF (remove_newline) THEN
          DO i=1,n
             IF (text(i:i) .eq. newline) text(i:i) = space
          END DO
       END IF
    END IF

  end function chararray2string
    !  #]
  subroutine normalise_real(word_input,word_output)
    !  #[
    ! this subroutine changes the unusual reals produced by the
    ! NECSX into ordinary reals and removes any tailing newline 
    ! character that might be present 
    ! (needed for the handle_broken_lines feature)
    character(len=*),                 intent(in)  :: word_input
    character(len=len(word_input)+1), intent(out) :: word_output

    ! local variables
    integer :: l,i
    integer :: pos_E1, pos_sign1, pos_sign2
    character(len=len(word_input)) :: word_copy

    word_output(:)=' '
    l=len_trim(word_input)
    word_output(1:l)=word_input(1:l)

    !print *,"TEST: l = ",l
    !print *,"TEST: word_input  = ["//word_input//"]"
    !print *,"TEST: word_output = ["//word_output//"]"

    ! Note that empty strings may occur, when the splitting of complex
    ! numbers fail, for example when the devider is not ',' but 
    ! another character.
    if (l .eq. 0) return

    ! remove a newline that might be the last char of the word
    if (word_output(l:l) .eq. newline) word_output(l:l) = ' '

    do i=1,l
       ! - replace exponent indicators "d" and "D" by "E"
       !   needed for the NEC-SX, and maybe other machines,
       !   also make sure the 'e' indicator is converted to upper case
       if (word_output(i:i) .eq. 'e') word_output(i:i) = 'E'
       if (word_output(i:i) .eq. 'd') word_output(i:i) = 'E'
       if (word_output(i:i) .eq. 'D') word_output(i:i) = 'E'
    end do

    ! NOTE:
    ! it appears that not only the NECSX but allso the g95 and gfortran
    ! pgf90 and ifort compilers and possibly others have the "feature" 
    ! of leaving out the exponent indicator "E" in case of 3 digit exponents, 
    ! combined with a certain format.
    ! For example the following code:
    !
    !program no_exponent_test
    !  integer, parameter ::  r8_ = Selected_Real_Kind(15,307)  ! = real*8
    !  real(r8_) :: a,b,c
    !  a=1.234_r8_
    !  b=-1.5e-307_r8_
    !  c=7.8e+307_r8_
    !  print *,huge(a)
    !  print *,a,b,c
    !  print "(3(e12.3,1x))",a,b,c
    !  print "(3(d12.3,1x))",a,b,c
    !end program no_exponent_test
    !
    ! Does generate the following output when compiled with g95:
    !
    ! >./print_reals
    ! 1.7976931348623157E+308
    ! 1.234 -1.5E-307 7.8E+307
    ! 0.123E+01   -0.150-306    0.780+308
    ! 0.123D+01   -0.150-306    0.780+308
    ! >
    !
    ! And when compiled with gfortran it generates:
    !
    ! >./print_reals
    ! 1.79769313486231571E+308
    ! 1.2340000000000000  -1.50000000000000036E-307  7.80000000000000017E+307
    ! 0.123E+01   -0.150-306    0.780+308
    ! 0.123D+01   -0.150-306    0.780+308
    ! >
    !
    ! So it seems to be a feature of the language that I was not aware of
    ! and not a peculiarity of the NECSX implementation.
    ! Therefore all NECSX related optional switches have been removed now.

    ! Add exponent indicator "E" if there isn't any before the exponent digits
    ! (makes it easier lateron to make sense of a second sign in the
    !  middle of the word)
    pos_E1 = scan(trim(word_output),"E") 
    ! the check for double 'E' chars is done in determine_is_real
    ! and doesn't need to be done here as well
    IF (pos_E1 .eq. 0) THEN
       IF (len_trim(word_output) > 1) THEN ! there is no "E"
          ! check '-' and '+' signs after the possibly leading '+' or '-'
          ! sign by starting the word scan at pos 2
          pos_sign1 = scan(word_output(2:len_trim(word_output)),"+-")
          pos_sign2 = scan(word_output(2:len_trim(word_output)),"+-",back=.true.)
          ! see if a + or a - sign is present inside the word
          IF ( (pos_sign1 .ne. 0)        .and. &
               (pos_sign1 .eq. pos_sign2)      ) THEN
             ! one sign is present, and "E" is missing: insert "E"
             word_copy(:)=" "
             word_copy=trim(word_output)
             word_output(:)=" "
             ! NOTE: the index pos_sign1 actually is 1 off because the scan started
             ! at pos 2, so pos_sign1 points to the last digit before the sign
             ! and not to the sign itself in the next lines
             word_output(1:pos_sign1)=word_copy(1:pos_sign1)
             word_output(pos_sign1+1:pos_sign1+1)='E'
             word_output(pos_sign1+2:len_trim(word_copy)+1)=word_copy(pos_sign1+1:len_trim(word_copy))
          ENDIF
       ENDIF
    ENDIF

  end subroutine normalise_real
    !  #]
  subroutine determine_is_real(word_input,word_output,string_is_a_real)
    !  #[
    ! WARNING:
    ! when calling this routine MAKE SURE that the size of word_output REALLY is
    ! 1 char larger than the size of word_input !!!!
    ! If this is not the case, almost no compiler detects the error, but this may lead to
    ! memory corruption (last char of word_input may overwrite 1st char of word_output)
    ! in an inpredictable place ......
    ! This is needed because the output word might be 1 char larger then the input
    ! word if an E character needs to be inserted.

    character(len=*),                  intent(in)  :: word_input
    character(len=len(word_input)+1),  intent(out) :: word_output
    logical,           intent(out) :: string_is_a_real

    ! local parameters
    character(len=*), parameter :: allowed_real_characters = &
         "0123456789-+Ee."
    ! Note that the 'D' character cannot occur anymore since it
    ! is removed now by the normalise_real subroutine
    character(len=*), parameter :: allowed_digits = &
         "0123456789"

    ! local variable
    integer :: result
    integer :: pos_E1, pos_E2, pos_min1, pos_min2, pos_plus1, pos_plus2

    ! this subroutine changes the reals missing the exponent indicator into ordinary
    ! reals and removes any tailing newline character that might be 
    ! present (needed for the handle_broken_lines feature)
    call normalise_real(word_input,word_output)

    ! assume we have a real number
    string_is_a_real = .true.

    ! first see if we have any characters that cannot be part of a real
    result = verify(trim(word_output),allowed_real_characters)
    IF (result .ne. 0) THEN
       string_is_a_real = .false.
       return ! no use doing anymore tests
    END IF

    ! then see if there is a digit in it, to catch cases
    ! like a string of dashes: "-----" to be interpreted as a number
    result =  scan(trim(word_output),allowed_digits)
    IF (result .eq. 0) THEN
       string_is_a_real = .false.
       return ! no use doing anymore tests
    END IF

    ! note: 'e' is already converted to 'E' by normalise_real()
    pos_E1 = scan(trim(word_output),"E")
    pos_E2 = scan(trim(word_output),"E",back=.true.)

    ! see if a "E" character is present
    IF (pos_E1 .ne. 0) THEN
       IF (pos_E1 .ne. pos_E2) THEN
          ! multiple "E" chars seem present, this is not allowed
          string_is_a_real = .false.
          return ! no use doing anymore tests
       END IF
    END IF

    ! if a -/+ character is present,
    ! then make sure it is either the first character,
    ! or it follows directly the e/E character.
    IF (scan(trim(word_output),"-+") .ne. 0) THEN
       pos_plus1 = scan(trim(word_output),"+")
       pos_plus2 = scan(trim(word_output),"+",back=.true.)
       pos_min1  = scan(trim(word_output),"-")
       pos_min2  = scan(trim(word_output),"-",back=.true.)
       !print *,"pos_E1/2    = ",pos_E1,   pos_E2
       !print *,"pos_plus1/2 = ",pos_plus1,pos_plus2
       !print *,"pos_min1/2  = ",pos_min1, pos_min2

       ! a "+" character is present
       IF (pos_plus1 .ne. 0) THEN
          !  #[ see if it is in a valid position

          IF (debug) &
               print *,"a '+' sign seems to be present inside this string"

          IF (pos_plus1 .eq. pos_plus2) THEN
             ! just one "+" is present
             IF (pos_plus1 .ne. 1) THEN
                ! it seems not at the start of the string
                IF (pos_E1 .eq. 0) THEN
                   ! no "E" char present, so no valid number
                   string_is_a_real = .false.
                   return ! no use doing anymore tests
                ELSE
                   IF (pos_plus1 .ne. pos_E1+1) THEN
                      ! the "+" char does not follow the "E" char
                      ! so no valid number
                       string_is_a_real = .false.
                       return ! no use doing anymore tests
                   END IF
                END IF
             END IF
          ELSE
             ! at least 2 "+" chars are present
             IF (pos_plus1 .ne. 1) THEN
                string_is_a_real = .false.
                return ! no use doing anymore tests
             END IF

             IF (pos_E1 .eq. 0) THEN
                ! no "E" char present, so no valid number
                string_is_a_real = .false.
                return ! no use doing anymore tests
             ELSE
                IF (pos_plus2 .ne. pos_E1+1) THEN
                   ! the "+" char does not follow the "E" char
                   ! so no valid number
                   string_is_a_real = .false.
                   return ! no use doing anymore tests
                END IF
                ! a third '+' sign might be present so check for that
                IF (pos_plus2-1 .ge. pos_plus1+1) THEN
                   if (scan(trim(word_output(pos_plus1+1:pos_plus2-1)),"+") .gt. 0) then
                      ! a third '+' sign seems present, so no valid number
                      string_is_a_real = .false.
                      return ! no use doing anymore tests
                   end if
                END IF
             END IF
          END IF
          !  #]
       END IF

       ! a "-" character is present
       IF (pos_min1 .ne. 0) THEN
          !  #[ see if it is in a valid position

          IF (debug) &
               print *,"a '-' sign seems to be present inside this string"

          IF (pos_min1 .eq. pos_min2) THEN
             ! just one "-" is present
             IF (pos_min1 .ne. 1) THEN
                ! it seems not at the start of the string
                IF (pos_E1 .eq. 0) THEN
                   ! no "E" char present, so no valid number
                   string_is_a_real = .false.
                   return ! no use doing anymore tests
                ELSE
                   IF (pos_min1 .ne. pos_E1+1) THEN
                      ! the "-" char does not follow the "E" char
                      ! so no valid number
                       string_is_a_real = .false.
                       return ! no use doing anymore tests
                   END IF
                END IF
             END IF
          ELSE
             ! at least 2 "-" chars are present
             IF (pos_min1 .ne. 1)  THEN
                string_is_a_real = .false.
                return ! no use doing anymore tests
             END IF

             IF (pos_E1 .eq. 0) THEN
                ! no "E" char present, so no valid number
                string_is_a_real = .false.
                return ! no use doing anymore tests
             ELSE
                IF (pos_min2 .ne. pos_E1+1) THEN
                   ! the "-" char does not follow the "E" char
                   ! so no valid number
                   string_is_a_real = .false.
                   return ! no use doing anymore tests
                END IF
                ! a third '-' sign might be present so check for that
                IF (pos_min2-1 .ge. pos_min1+1) THEN
                   if (scan(trim(word_output(pos_min1+1:pos_min2-1)),"-") .gt. 0) then
                      ! a third '-' sign seems present, so no valid number
                      string_is_a_real = .false.
                      return ! no use doing anymore tests
                   end if
                END IF
             END IF
          END IF
          !  #]
       END IF

    END IF

    !IF (debug) THEN
    !   if (string_is_a_real) then
    !      print *,"string word_input ["//trim(word_input)//"] is a real number"
    !   else
    !      print *,"string word_input ["//trim(word_input)//"] is NOT a real number"
    !   end if
    !   print *,"word_output = ["//trim(word_output)//"]"
    !END IF

  end subroutine determine_is_real
    !  #]
  subroutine determine_is_complex(word_input,word_output_part1,word_output_part2, &
                                  string_is_a_complex_nr)
    !  #[
    ! WARNING:
    ! when calling this routine MAKE SURE that the size of word_output_part1 and
    ! word_output_part2 REALLY are 1 char larger than the size of word_input !!!!
    ! If this is not the case, almost no compiler detects the error, but this may lead to
    ! memory corruption (last char of word_input may overwrite 1st char of word_output_part1)
    ! in an inpredictable place ......

    character(len=*),  intent(in)  :: word_input
    character(len=len(word_input)+1),  intent(out) :: word_output_part1
    character(len=len(word_input)+1),  intent(out) :: word_output_part2
    logical,           intent(out) :: string_is_a_complex_nr

    ! REMARK: complex real numbers seem to be printed by default
    !         as (real,real) without any intermediate spaces
    ! EXCEPTION: gfortran seems not to follow this rule !!!!
    ! to make our code reproducable:
    ! use the write_complex_number() function available
    ! in the support/stringtools.F90 module,

    ! local parameter
    character(len=*), parameter :: allowed_cmplx_characters = &
         "0123456789-+EeDd.(,)"

    ! local variable
    integer                  :: result
    character(len=len(word_input)) :: word_part1
    character(len=len(word_input)) :: word_part2
    logical                  :: succes
    logical                  :: is_real_part1, is_real_part2

    !print *,"test inside is_complex()"
    !print *,"complex test for word = ",word

    ! first inspect the whole word
    string_is_a_complex_nr = .true.
    result = verify(trim(word_input),allowed_cmplx_characters)

    IF (result .ne. 0) string_is_a_complex_nr = .false.

    call split_complex_word(word_input,word_part1,word_part2,succes)
    IF (.not. succes)  then
       string_is_a_complex_nr = .false.
       return
    end if

    call determine_is_real(word_part1,word_output_part1,is_real_part1)
    call determine_is_real(word_part2,word_output_part2,is_real_part2)
    if (.not. is_real_part1 .or. .not. is_real_part2) then
       string_is_a_complex_nr = .false.
       return
    end if

  end subroutine determine_is_complex
    !  #]
  subroutine split_complex_word(word,part1,part2,succes)
    !  #[
    character(len=*),         intent(in)  :: word
    character(len=len(word)), intent(out) :: part1
    character(len=len(word)), intent(out) :: part2
    logical,                  intent(out) :: succes

    ! local variables
    integer :: pos_open_bracket
    integer :: pos_close_bracket
    integer :: pos_comma

    ! init 
    succes = .true.
    part1(:) = ' '
    part2(:) = ' '

    ! then inspect the 2 real parts
    pos_open_bracket  = scan(word,'(')
    pos_comma         = scan(word,',')
    pos_close_bracket = scan(word,')')

    ! check for the presence and position of the 2 brackets. 
    if ( (pos_open_bracket .ne. 1)  .or. &
         (pos_close_bracket .ne. len_trim(word)) ) then
       !print *,"bracket test failed"
       succes = .false.
       return
    end if

    ! note: if the open bracket or comma are not found,
    ! then the reported position is 0. Since the string splitting below
    ! adds 1 first, this will always run fine it seems
    !if (pos_open_bracket.lt.1)  print *,"pos_open_bracket=",pos_open_bracket
    !if (pos_comma.lt.1)         print *,"pos_comma=",pos_comma
    !if (pos_close_bracket.lt.1) print *,"pos_close_bracket=",pos_close_bracket

    part1 = word(pos_open_bracket+1:pos_comma-1)
    part2 = word(pos_comma+1:pos_close_bracket-1)

    !print *,"TEST: part1 = ",trim(part1)
    !print *,"TEST: part2 = ",trim(part2)

  end subroutine split_complex_word
    !  #]
  subroutine get_real_acc(word,acc,error_flag)
    !  #[
    character(len=*), intent(in)  :: word
    integer,          intent(out) :: acc
    integer,          intent(out) :: error_flag

    ! local variable
    integer :: ios,pos_closing_bracket

    error_flag = no_error
    acc = -1

    ! check if we really have a realacc_command in this word
    IF (len_trim(word) .lt. 7) THEN
       error_flag = error_diff_tool_syntax_error
       return
    END IF
    IF (word(1:7) .ne. realacc_command_start) THEN    
       error_flag = error_programming
       return
    END IF

    ! this word starts with the string realacc_command
    ! so at position 8 we expect the "(" character
    IF (len_trim(word) .lt. 8) THEN
       error_flag = error_diff_tool_syntax_error
       return
    END IF
    IF (word(8:8) .ne. '(') THEN
       error_flag = error_diff_tool_syntax_error
       return
    END IF
    
    pos_closing_bracket = -1
    IF (len_trim(word) .lt. 10) THEN
       error_flag = error_diff_tool_syntax_error
       return
    END IF
    IF (word(10:10) .eq. ')') THEN
       ! acc is in digit 9
       pos_closing_bracket = 10
       read(word(9:9),"(i1)",iostat=ios) acc
       IF (ios .ne. 0) goto 999
    ELSE
       IF (len_trim(word) .lt. 11) THEN
          error_flag = error_diff_tool_syntax_error
          return
       END IF
       IF (word(11:11) .eq. ')') THEN
          ! acc is in digits 9 and 10
          pos_closing_bracket = 11
          read(word(9:10),"(i2)",iostat=ios) acc
          IF (ios .ne. 0) goto 999
       ELSE
          error_flag = error_diff_tool_syntax_error
          return
       END IF
    END IF

    ! finally check to verify that there is no junk glued to
    ! the end of the REALACC() command (which is not permitted!)
    if (len_trim(word) .gt. pos_closing_bracket) then
       print *,"Found unexpected junk following the "//&
            trim(escape_commands(realacc_command_start))//" command!"
       print *,"This is not allowed."
       print *,"word = ",trim(escape_commands(word))
       error_flag = error_diff_tool_syntax_error
       return
    end if

    return

999 print *,"ERROR in get_real_acc()"
    print *,"could not read an integer from string: ",trim(word)
    error_flag = error_diff_tool_syntax_error
    return

  end subroutine get_real_acc
    !  #]
  subroutine get_real_absacc(word,absacc,error_flag)
    !  #[
    character(len=*), intent(in)  :: word
    real(r8_),        intent(out) :: absacc
    integer,          intent(out) :: error_flag

    ! local variable
    integer :: ios,i,pos_closing_bracket

    error_flag = no_error
    absacc = -1

    ! check if we really have a realabsacc_command in this word
    IF (len_trim(word) .lt. 10) THEN
       error_flag = error_diff_tool_syntax_error
       return
    END IF
    IF (word(1:10) .ne. realabsacc_command_start) THEN    
       error_flag = error_programming
       return
    END IF

    ! this word starts with the string realabsacc_command
    ! so at position 11 we expect the "(" character
    IF (len_trim(word) .lt. 11) THEN
       error_flag = error_diff_tool_syntax_error
       return
    END IF
    IF (word(11:11) .ne. '(') THEN
       error_flag = error_diff_tool_syntax_error
       return
    END IF
    
    ! find the closing bracket ')'
    pos_closing_bracket = -1
    searchclosingbracket: do i=len_trim(word),1,-1
       if (word(i:i) .eq. ')') then
          pos_closing_bracket = i
          exit searchclosingbracket
       end if
    end do searchclosingbracket

    if (pos_closing_bracket .eq. -1) then
       error_flag = error_diff_tool_syntax_error
       return
    END IF
    
    read(word(12:pos_closing_bracket-1),*,iostat=ios) absacc
    IF (ios .ne. 0) goto 999

    ! finally check to verify that there is no junk glued to
    ! the end of the REALABSACC() command (which is not permitted!)
    if (len_trim(word) .gt. pos_closing_bracket) then
       print *,"Found unexpected junk following the "//&
            trim(escape_commands(realabsacc_command_start))//" command!"
       print *,"This is not allowed."
       print *,"word = ",trim(escape_commands(word))
       error_flag = error_diff_tool_syntax_error
       return
    end if

    return

999 print *,"ERROR in get_real_absacc()"
    print *,"could not read a real from string: ",trim(word)
    error_flag = error_diff_tool_syntax_error
    return

  end subroutine get_real_absacc
    !  #]
  function escape_commands(word) result(modified_word)
    !  #[ input should be one single word!
    character(len=*), intent(in) :: word          ! input
    character(len=len(word)+128) :: modified_word ! result

    ! local variable
    integer :: pos1, pos2, n, nc, len_remainder

    modified_word(:) = ' '
    n = len_trim(word)

    !  handle "REALACC"
    nc = len(realacc_command_start)
    IF (n .ge. nc) THEN
       IF (word(1:nc) .eq. realacc_command_start) THEN
          pos2=1
          DO pos1=1,nc
             modified_word(pos2:pos2) = realacc_command_start(pos1:pos1)
             pos2 = pos2+1
             modified_word(pos2:pos2) = '_'
             pos2 = pos2+1             
          END DO
          if (n .gt. nc) then
             len_remainder = len(word(nc+1:))
             modified_word(pos2:pos2+len_remainder-1) = &
                  word(nc+1:nc+len_remainder)
          end if
          return
       END IF
    END IF

    ! handle "ENDREALACC"
    nc = len(realacc_command_end)
    IF (n .ge. nc) THEN
       IF (word(1:nc) .eq. realacc_command_end) THEN
          pos2=1
          DO pos1=1,nc
             modified_word(pos2:pos2) = realacc_command_end(pos1:pos1)
             pos2 = pos2+1
             modified_word(pos2:pos2) = '_'
             pos2 = pos2+1             
          END DO
          if (n .gt. nc) then
             len_remainder = len(word(nc+1:))
             modified_word(pos2:pos2+len_remainder-1) = &
                  word(nc+1:nc+len_remainder)
          end if
          return
       END IF
    END IF

    ! handle "REALABSACC"
    nc = len(realabsacc_command_start)
    IF (n .ge. nc) THEN
       IF (word(1:nc) .eq. realabsacc_command_start) THEN
          pos2=1
          DO pos1=1,nc
             modified_word(pos2:pos2) = realabsacc_command_start(pos1:pos1)
             pos2 = pos2+1
             modified_word(pos2:pos2) = '_'
             pos2 = pos2+1             
          END DO
          if (n .gt. nc) then
             len_remainder = len(word(nc+1:))
             modified_word(pos2:pos2+len_remainder-1) = &
                  word(nc+1:nc+len_remainder)
          end if
          return
       END IF
    END IF

    ! handle "ENDREALABSACC"
    nc = len(realabsacc_command_end)
    IF (n .ge. nc) THEN
       IF (word(1:nc) .eq. realabsacc_command_end) THEN
          pos2=1
          DO pos1=1,nc
             modified_word(pos2:pos2) = realabsacc_command_end(pos1:pos1)
             pos2 = pos2+1
             modified_word(pos2:pos2) = '_'
             pos2 = pos2+1             
          END DO
          if (n .gt. nc) then
             len_remainder = len(word(nc+1:))
             modified_word(pos2:pos2+len_remainder-1) = &
                  word(nc+1:nc+len_remainder)
          end if
          return
       END IF
    END IF

    ! handle "DIFFTOOLIGNORE"
    nc = len(ignore_command_start)
    IF (n .ge. nc) THEN
       IF (word(1:nc) .eq. ignore_command_start) THEN
          pos2=1
          DO pos1=1,nc
             modified_word(pos2:pos2) = ignore_command_start(pos1:pos1)
             pos2 = pos2+1
             modified_word(pos2:pos2) = '_'
             pos2 = pos2+1             
          END DO
          if (n .gt. nc) then
             len_remainder = len(word(nc+1:))
             modified_word(pos2:pos2+len_remainder-1) = &
                  word(nc+1:nc+len_remainder)
          end if
          return
       END IF
    END IF

    ! handle "DIFFTOOLENDIGNORE"
    nc = len(ignore_command_end)
    IF (n .ge. nc) THEN
       IF (word(1:nc) .eq. ignore_command_end) THEN
          pos2=1
          DO pos1=1,nc
             modified_word(pos2:pos2) = ignore_command_end(pos1:pos1)
             pos2 = pos2+1
             modified_word(pos2:pos2) = '_'
             pos2 = pos2+1             
          END DO
          if (n .gt. nc) then
             len_remainder = len(word(nc+1:))
             modified_word(pos2:pos2+len_remainder-1) = &
                  word(nc+1:nc+len_remainder)
          end if
          return
       END IF
    END IF

    ! default case, when nothing needs to be escaped
    modified_word = word

    return 

  end function escape_commands
    !  #]
  !-----------------------------------------------------
end module diff_module
