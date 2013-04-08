program Test_difftool
  !  #[ documentation
  ! a little program to test some specific subroutines from the diff_module
  !
  ! routines to be tested:
  !    get_real_acc
  !    split_complex_word
  !    determine_is_complex
  !    determine_is_real
  !    chararray2string
  !    realcompare_words
  !    textcompare_words
  !    ?compare_words
  !    compare_buffers_word_by_word
  !    compare_buffers_binary
  !
  ! Modifications:
  ! 03-Oct-2008 J. de Kloe   Initial version
  ! 08-Oct-2008 J. de Kloe   Added error_flag test for the init routine
  ! 13-Feb-2009 J. de Kloe   removed the NECSX exception
  ! 16-Feb-2009 J. de Kloe   adapted to new normalisation of reals (which
  !                          always returns exponent indicators in uppercase)
  ! 06-Dec-2010 J. de Kloe   Added tests for the new escape_commands() function
  ! 14-Nov-2012 J. de Kloe   remove unused use imports
  !
  !  #]
  !  #[ modules used
  USE diff_module, only: Init_diff_module, get_real_acc, split_complex_word, &
                         determine_is_complex,determine_is_real, escape_commands

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Compiler_Features, only: newline
  USE ErrorHandler, only: no_error, error_programming, &
                          error_diff_tool_syntax_error
  USE logging, only: program_abort
  USE VerbosityControl, only: VerbosityReport
  ! print_verbosity_setting, VerbosityError, VerbosityWarn, &
  !  #]
  !  #[ variables
  implicit none

  integer :: error_flag, acc, len_text, i ! realacc
  logical :: problem_found, succes, string_is_a_complex_nr,string_is_a_real
  character(len=50) :: part1,part2,exp_word_output
  character(len=50) :: word_input
  ! this string MUST be 1 char larger than the previous one !!!
  ! otherwise the call to determine_is_real might fail ...
  character(len=51) :: word_output
  character(len=15),dimension(7) :: real_numbers
  character(len=15),dimension(7) :: real_output_words
  
  !  #]
  !  #[ init

  error_flag = no_error
  problem_found = .false.
  call Init_diff_module(error_flag,ChoosenVerbosity=VerbosityReport)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_diff_module")
  !  #]
  !  #[ Testing: escape_commands

  print *,"Test01: "//trim(escape_commands("JUSTAWORD"))
  print *,"Test02: "//trim(escape_commands("PREPENDEDJUNKREALACC"))
  print *,"Test03: "//trim(escape_commands("REALACC"))
  print *,"Test04: "//trim(escape_commands("REALACCWITHJUNK"))
  print *,"Test05: "//trim(escape_commands("ENDREALACC"))
  print *,"Test06: "//trim(escape_commands("ENDREALACCWITHJUNK"))
  print *,"Test07: "//trim(escape_commands("REALABSACC"))
  print *,"Test08: "//trim(escape_commands("REALABSACCWITHJUNK"))
  print *,"Test09: "//trim(escape_commands("ENDREALABSACC"))
  print *,"Test10: "//trim(escape_commands("ENDREALABSACCWITHJUNK"))
  print *,"Test11: "//trim(escape_commands("DIFFTOOLIGNORE"))
  print *,"Test12: "//trim(escape_commands("DIFFTOOLIGNOREWITHJUNK"))
  print *,"Test13: "//trim(escape_commands("DIFFTOOLENDIGNORE"))
  print *,"Test14: "//trim(escape_commands("DIFFTOOLENDIGNOREWITHJUNK"))

  !  #]
  !  #[ Testing: get_real_acc

  ! test with valid inputs
  call get_real_acc("REALACC(11)",acc,error_flag)
  ! apply some assertions on the result
  call Check_Int("get_real_acc","acc",acc,11,problem_found)
  call Check_Int("get_real_acc","error_flag",&
                 error_flag,no_error,problem_found)

  ! test with invalid brackets
  call get_real_acc("REALACC[11]",acc,error_flag)
  ! apply some assertions on the result
  call Check_Int("get_real_acc","acc",acc,-1,problem_found)
  call Check_Int("get_real_acc","error_flag",&
                 error_flag,error_diff_tool_syntax_error,problem_found)

  ! test with invalid keyword
  call get_real_acc("REALLACC(11)",acc,error_flag)
  ! apply some assertions on the result
  call Check_Int("get_real_acc","acc",acc,-1,problem_found)
  call Check_Int("get_real_acc","error_flag",&
                 error_flag,error_programming,problem_found)

  !  #]
  !  #[ Testing: split_complex_word

  part1(:) = ' '
  part2(:) = ' '
  ! test with valid input
  call split_complex_word("(1.234,1.001e-5)",part1,part2,succes)
  ! apply some assertions on the result
  call Check_Text("split_complex_word","part1",part1,"1.234",&
                  problem_found)
  call Check_Text("split_complex_word","part2",part2,"1.001e-5",&
                  problem_found)
  call Check_Logical("split_complex_word","success",succes,.true.,&
                  problem_found)

  part1(:) = ' '
  part2(:) = ' '
  ! test with invalid input
  call split_complex_word("[1.234,1.001e-5)",part1,part2,succes)
  ! apply some assertions on the result
  call Check_Text("split_complex_word","part1",part1,"",&
                  problem_found)
  call Check_Text("split_complex_word","part2",part2,"",&
                  problem_found)
  call Check_Logical("split_complex_word","success",succes,.false.,&
                  problem_found)

  !  #]
  !  #[ Testing: determine_is_complex
  
  part1(:) = ' '
  part2(:) = ' '
  call determine_is_complex("(1.234,0.12367e-3)",part1,part2, &
                            string_is_a_complex_nr)
  ! apply some assertions on the result
  call Check_Text("determine_is_complex","part1",part1,"1.234",&
                  problem_found)
  call Check_Text("determine_is_complex","part2",part2,"0.12367E-3",&
                  problem_found)
  call Check_Logical("determine_is_complex","string_is_a_complex_nr",&
                     string_is_a_complex_nr,.true.,problem_found)

  part1(:) = ' '
  part2(:) = ' '
  call determine_is_complex("(1.234,abc)",part1,part2, &
                            string_is_a_complex_nr)
  ! apply some assertions on the result
  call Check_Text("determine_is_complex","part1",part1,"1.234",&
                  problem_found)
  call Check_Text("determine_is_complex","part2",part2,"abc",&
                  problem_found)
  call Check_Logical("determine_is_complex","string_is_a_complex_nr",&
                     string_is_a_complex_nr,.false.,problem_found)

  part1(:) = ' '
  part2(:) = ' '
  call determine_is_complex("(1.234;567.8)",part1,part2, &
                            string_is_a_complex_nr)
  ! apply some assertions on the result
  call Check_Text("determine_is_complex","part1",part1,"",&
                  problem_found)
  call Check_Text("determine_is_complex","part2",part2,"(1.234;567.8",&
                  problem_found)
  call Check_Logical("determine_is_complex","string_is_a_complex_nr",&
                     string_is_a_complex_nr,.false.,problem_found)
  !  #]
  !  #[ Testing: determine_is_real

  ! NOTE: extra spaces added here, since g95 doesn't like it if this type 
  !       of initialisation uses strings of different length
  real_numbers = (/"1.2345     ",&
                   "1.2345E+11 ",&
                   "+1.2345E+11",&
                   "+1.2345E567",&
                   "+1.2345D-11",&
                   "+1.2345+123",&
                   "+12345     "  /)

  real_output_words = (/"1.2345      ",&
                        "1.2345E+11  ",&
                        "+1.2345E+11 ",&
                        "+1.2345E567 ",&
                        "+1.2345E-11 ",& ! gets converted for NEX-SX
                        "+1.2345E+123",& ! gets converted for NEX-SX
                        "+12345      "/)

  do i=1,size(real_numbers)
     word_input(:)      = ' '
     word_output(:)     = ' '
     exp_word_output(:) = ' '
     exp_word_output    = real_output_words(i)
     word_input         = real_numbers(i)
     !print *,"testjos:word_input=",trim(word_input)
     call determine_is_real(word_input,word_output,string_is_a_real)

     ! apply some assertions on the result
     call Check_Text("determine_is_real","word_output",word_output,&
                     exp_word_output, problem_found)
     call Check_Logical("determine_is_real: "//trim(word_input),&
          "string_is_a_real",string_is_a_real,.true.,problem_found)
  end do
  !  #]

  ! still todo:

  ! chararray2string
  ! realcompare_words
  ! textcompare_words
  ! ?compare_words
  ! compare_buffers_word_by_word
  ! compare_buffers_binary

  !  #[ report the results
  if (problem_found) then
     print *,"----------------------------------------------------------"
     print *,"--- It seems the test did not validate as expected !!! ---"
     print *,"----------------------------------------------------------"
  else
     print *,"--------------------------------------------"
     print *,"--- Everything seems to run as expected  ---"
     print *,"--------------------------------------------"
  end if
  !  #]
contains
  !---------------------
  subroutine Check_Int(subr_name,var_name,intval,exp_intval,problem_found)
    !  #[
    character(len=*), intent(in)    :: subr_name
    character(len=*), intent(in)    :: var_name
    integer,          intent(in)    :: intval,exp_intval
    logical,          intent(inout) :: problem_found

    ! local variables
    character(len=30) :: intval_txt, exp_intval_txt

    if (intval .ne. exp_intval) then
       problem_found = .true.
       write(intval_txt,    *,err=998) intval
       write(exp_intval_txt,*,err=999) exp_intval
       print *,"Validation error for subroutine: "//trim(subr_name)
       print *,"expected variable ["//trim(var_name)//&
            "] to have the value: ["//trim(adjustl(exp_intval_txt))//&
            "]; but is seems to have the value: ["//&
            trim(adjustl(intval_txt))//"]"
    end if

    return

998 print *,"ERROR in Check_Int: could not convert the integer intval"
    print *,"to a string for printing"
    return

999 print *,"ERROR in Check_Int: could not convert the integer exp_intval"
    print *,"to a string for printing"
    return

  end subroutine Check_Int
    !  #]
  subroutine Check_Text(subr_name,var_name,textval,exp_textval,problem_found)
    !  #[
    character(len=*), intent(in)    :: subr_name
    character(len=*), intent(in)    :: var_name
    character(len=*), intent(in)    :: textval
    character(len=*), intent(in)    :: exp_textval
    logical,          intent(inout) :: problem_found

    ! a newline is possible because of the handle_broken_lines
    ! reconstruction code
    len_text = len_trim(textval)
    IF (len_text .ge. 1) THEN
       IF (textval(len_text:len_text) .eq. newline) len_text = len_text-1
    END IF

    if (textval(1:len_text) .ne. trim(exp_textval)) then
       problem_found = .true.
       print *,"Validation error for subroutine: "//trim(subr_name)
       print *,"expected variable ["//trim(var_name)//&
            "] to have the value: ["//trim(exp_textval)//&
            "]; but is seems to have the value: ["//&
            trim(textval(1:len_text))//"]"
    end if

  end subroutine Check_Text
    !  #]
  subroutine Check_Logical(subr_name,var_name,logval,exp_logval,problem_found)
    !  #[
    character(len=*), intent(in)    :: subr_name
    character(len=*), intent(in)    :: var_name
    logical,          intent(in)    :: logval
    logical,          intent(in)    :: exp_logval
    logical,          intent(inout) :: problem_found

    ! local variables
    character(len=30) :: logval_txt, exp_logval_txt

    ! comparing logicals seems an extension of the Fortran90 standard
    ! so this line is not allowed by the g95 compiler:
    ! if (logval .ne. exp_logval) then
    ! Therefore it is replaced by:

    if ( (        logval  .and. (.not. exp_logval)) .or. &
         ( (.not. logval) .and.        exp_logval )      ) then
       problem_found = .true.
       logval_txt=".false."
       if (logval) logval_txt=".true."
       exp_logval_txt=".false."
       if (exp_logval) exp_logval_txt=".true."

       print *,"Validation error for subroutine: "//trim(subr_name)
       print *,"expected variable ["//trim(var_name)//&
            "] to have the value: ["//trim(exp_logval_txt)//&
            "]; but is seems to have the value: ["//trim(logval_txt)//"]"
    end if

  end subroutine Check_Logical
    !  #]
  !---------------------
end program Test_difftool
