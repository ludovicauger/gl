program TestReadAuxClimData
  !  #[ Documentation
  !     a test program for the readauxclimdata module
  !     written by: J. de Kloe (KNMI)
  !
  !     Modifications:
  !     12-Jun-2008 J. de Kloe initial version
  !     02-Nov-2012 J. de Kloe remove unused use imports
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE AuxClim_DataStructure, only: AuxClim_DataType, &
                                   Init_AuxClim_DataStructure,&
                                   Delete_AuxClim_DataStructure,&
                                   AsciiWrite_AuxClim_DataStruct
  USE ReadAuxClimData, only: InitReadAuxClimFileModule, ReadAuxClimFile

  ! support modules
  USE StringTools, only: Split_path_and_filename
  USE ErrorHandler, only: no_error, error_cmdline_options, &
                          error_opening_file, &
                          request_program_to_stop
  !                        error_reading_file, 
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE LunManager, only: get_lun, free_lun !, fileunit_stdout
  USE logging, only: program_abort
  !  #]
  !  #[ variables
  implicit none
  integer                :: error_flag, nr_of_arguments
  integer                :: current_argument_nr
  character(len=256)     :: path_and_filename ! without extension
  character(len=256)     :: path
  character(len=256)     :: current_argument
  character(len=256)     :: filename ! without extension
  character(len=256)     :: filename_txt
  character(len=256)     :: executable_name, arg0, exe_path
  character(len=5)       :: bool_text
  character(len=4)       :: extension
  logical                :: do_Write_AuxClim_Text_Product
  logical                :: PrintAll
  logical                :: UseBuffering
  integer                :: fileunit
  TYPE(AuxClim_DataType) :: AuxClim
  !  #]
  !  #[ program code

  !  #[ initialisations
  error_flag = no_error
  PrintAll     = .true.  ! print complete arrays
  UseBuffering = .false. ! use the buffering module for IO or not
  !  #]
  !  #[ commandline handling

  call getarg_aeolus(0,arg0)
  call Split_path_and_filename(arg0,exe_path,executable_name)
  do_Write_AuxClim_Text_Product = .false.
  select case (trim(executable_name))
  case("TestReadAuxClimData")
     do_Write_AuxClim_Text_Product = .false.
  case("Write_AuxClim_Text_Product")
     do_Write_AuxClim_Text_Product = .true.
  case default
     print *,"Please don't rename this tool, since it uses its name"
     print *,"to decide what it should do !"
     print *,"current name seems to be: ",trim(arg0)
     print *,"allowed names are:"
     print *,"   TestReadAuxClimData        [to just test reading the file]"
     print *,"   Write_AuxClim_Text_Product [to convert the file to ascii]"
     call program_abort(error_cmdline_options,trim(arg0))
  end select

  ! read the filename without extension as 1st commandline parameter:
  nr_of_arguments = iargc_aeolus()
  IF (nr_of_arguments .lt. 1) THEN
     call Prnt_Usage_Reader_Cmdl_Options
     call program_abort(error_cmdline_options,trim(executable_name))
  END IF

  ! get the filename (this commandline argument is always present)
  call getarg_aeolus(1,path_and_filename)

  ! the first option might also be "-help" so take care of that possibility
  IF (trim(path_and_filename) .eq. "-help") THEN
     print *,"handling -help option"
     call Print_Extended_Help
     call program_abort(request_program_to_stop,trim(executable_name))
  END IF

  call Split_path_and_filename(path_and_filename,path,filename)

  ! extra sanity check
  IF (len_trim(filename) .gt. 4) THEN
     extension = filename(len_trim(filename)-3:len_trim(filename))
     IF ((extension .eq. ".DBL") .or. (extension .eq. ".HDR")) THEN
        print *,"ERROR in "//trim(executable_name)//&
             ": could not load file"
        print *,"filename seems to end with an extension: "//extension
        print *,"file: "//trim(filename)
        print *,"but this tool requires the filename to be specified"
        print *,"without extension ....."
        call Prnt_Usage_Reader_Cmdl_Options
        call program_abort(error_cmdline_options,trim(executable_name))     
     END IF
  END IF

  ! handle the optional commandline arguments
  current_argument_nr = 1
  IF (nr_of_arguments .gt. 1) THEN
     argloop: DO WHILE (current_argument_nr .lt. nr_of_arguments)
        !  #[ process the given commandline arguments

        !     but skip the first one, which was handled above
        current_argument_nr = current_argument_nr+1
        call getarg_aeolus(current_argument_nr,current_argument)

        SELECT CASE (trim(current_argument))
        CASE ("-printall")
           !  #[
           print *,"handling -printall option"
           current_argument_nr = current_argument_nr+1
           IF (current_argument_nr .gt. nr_of_arguments) THEN
              print *,"boolean switch is missing after -printall option !!!"
              call Prnt_Usage_Reader_Cmdl_Options
              call program_abort(error_cmdline_options,trim(executable_name))
           END IF
           call getarg_aeolus(current_argument_nr,bool_text)
           SELECT CASE (trim(bool_text))
              CASE("true")
                 print *,"switching to PrintAll=.true. (printing full arrays)"
                 PrintAll = .true.
              CASE("false")
                 print *,"switching to PrintAll=.false. "//&
                      "(printing only first and last elements of arrays)"
                 PrintAll = .false.
              CASE DEFAULT
                 call Prnt_Usage_Reader_Cmdl_Options
                 print *,"unrecognised switch after the -printall option: ",&
                      trim(bool_text)
                 call program_abort(error_cmdline_options,&
                      trim(executable_name))
           END SELECT
           !  #]
        CASE ("-buffering")
           !  #[
           print *,"handling -buffering option"
           current_argument_nr = current_argument_nr+1
           IF (current_argument_nr .gt. nr_of_arguments) THEN
              print *,"boolean switch is missing after -buffering option !!!"
              call Prnt_Usage_Reader_Cmdl_Options
              call program_abort(error_cmdline_options,trim(executable_name))
           END IF
           call getarg_aeolus(current_argument_nr,bool_text)
           SELECT CASE (trim(bool_text))
              CASE("true")
                 print *,"switching to UseBuffering=.true."
                 UseBuffering = .true.
              CASE("false")
                 print *,"switching to UseBuffering=.false. "
                 UseBuffering = .false.
              CASE DEFAULT
                 call Prnt_Usage_Reader_Cmdl_Options
                 print *,"unrecognised switch after the -buffering option: ",&
                      trim(bool_text)
                 call program_abort(error_cmdline_options,&
                      trim(executable_name))
           END SELECT
           !  #]
        CASE ("-help")
           !  #[
           print *,"handling -help option"
           call Print_Extended_Help
           call program_abort(request_program_to_stop,&
                              trim(executable_name))
           !  #]
        CASE DEFAULT
           !  #[
           call Prnt_Usage_Reader_Cmdl_Options
           print *,"unrecognised commandline option: ",trim(current_argument)
           IF (current_argument(1:1) .ne. '-') THEN
              print *,"This argument does not start with: -"
              print *,"Maybe you forgot the - character to indicate that this"
              print *,"is an option, or maybe you supplied the wrong number"
              print *,"of items to an option."
           END IF
           print *,"============================================"
           call program_abort(error_cmdline_options,trim(executable_name))
           !  #]
        END SELECT
        !  #]
     END DO argloop
  END IF

  !  #] end of commandline handling

  ! initialise the module and the datastructure
  call Init_AuxClim_DataStructure(AuxClim)

  call InitReadAuxClimFileModule(standalone_version=.true.,&
                                 error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadAuxClimFileModule")

  IF (UseBuffering) THEN
     call ReadAuxClimFile(AuxClim, filename, error_flag, &
                          UseBuffering, BufferSize=8192)
  ELSE
     call ReadAuxClimFile(AuxClim, filename, error_flag)
  END IF
  IF (error_flag .ne. no_error) THEN
     call Prnt_Usage_Reader_Cmdl_Options
     call program_abort(error_flag,"ReadAuxClimFile")
  END IF

  IF (do_Write_AuxClim_Text_Product) THEN
     filename_txt = trim(path_and_filename)//".TXT"
     fileunit = get_lun()
     IF (fileunit .lt. 0) THEN
        ! no fileunits available, so report an error
        print *,"Sorry, no free fileunits available..."
        call program_abort(error_opening_file,trim(executable_name))
     END IF
     open(unit=fileunit,file=filename_txt,status="replace",&
          action="write",form="FORMATTED",ERR=997)

     call AsciiWrite_AuxClim_DataStruct(AuxClim, fileunit, &
                                        prefix     = "AuxClim", &
                                        PrintAll   = PrintAll,  &
                                        error_flag = error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"AsciiWrite_AuxClim_DataStruct")

     close(unit=fileunit)
     call free_lun(fileunit)
     print *,"Conversion to ASCII was successfull"
  ELSE
     print *,"File validation was successfull"
  END IF

  call Delete_AuxClim_DataStructure(AuxClim)
  goto 111
  !  #] end of the main program
  !  #[ exception/error handlers
997 print *,"ERROR  in: "//trim(executable_name)
    print *,"could not open outputfile: ",trim(filename_txt)
    call program_abort(error_opening_file,trim(executable_name))

111 continue 
  !  #] end of the error exception handler
  !--------------------
contains ! a helper subroutine
  !--------------------
  subroutine Prnt_Usage_Reader_Cmdl_Options
    !  #[ 
    print *,"============================================"
    print *,""
    print *,"Usage: "
    print *,trim(executable_name)//" <filename[without extension]>"
    print *,"       [-printall <true|false>]"
    print *,"       [-buffering <true|false>]"
    print *,"       [-help]"
    print *,""
    print *,"============================================"

  end subroutine Prnt_Usage_Reader_Cmdl_Options
    !  #]
  subroutine Print_Extended_Help
    !  #[ 
    print *,"============================================"
    print *,""
    print *,"Usage of the AuxClim reading tool: "
    print *,""
    print *,"This tool may be used to validate ADM-Aeolus AuxClim files"
    print *,"or to convert them to a human readably ascii format."
    print *,"For these different uses, the tool may be renamed to the"
    print *,"following names:"
    print *,""
    print *,"   TestReadAuxClimdata"
    print *,"   Write_AuxClim_Text_Product"
    print *,""
    print *,"If the name starts with TestRead then it will only validate"
    print *,"the Earth Explorer format of the input file, by reading it."
    print *,"In case of trouble it should give proper explanation on"
    print *,"what is wrong."
    print *,""
    print *,"If the name starts with Write and ends with Text_Product then"
    print *,"it will try to read the Earth Explorer input file and export"
    print *,"the data to an ASCII file with the same name but with"
    print *,"extension .TXT"
    print *,""
    print *,"The tool requires the filename (without extension) of the"
    print *,"Earth Explorer input file to be used as first commandline option."
    print *,"(the only exception is the -help option described below)"
    print *,""
    print *,"The following optional commandline options are accepted after"
    print *,"the filename:"
    print *,""
    print *,"  [-printall <true|false>] "
    print *,""
    print *,"the -printall option may be used to switch between exporting"
    print *,"the full data, or just a selection to the ASCII output file."
    print *,"When set to true all data in the file is exported."
    print *,"When set to false only the first and last element of all"
    print *,"arrays in the datastructure are printed."
    print *,"It has no influence on validating files."
    print *,"By default printall is set to true."
    print *,""
    print *,"  [-buffering <true|false>] "
    print *,""
    print *,"the -buffering option may be used to switch between using"
    print *,"direct binary IO, or using the buffer module for IO."
    print *,"DirectBinary IO will read the file byte-by-byte and normally"
    print *,"you would trust the operating system to do some buffering"
    print *,"to make this a bit more efficient. However when using the"
    print *,"Fortran90 access=direct option, this seems not allways the case."
    print *,"Therefore a buffer module is provided with the L2BP software"
    print *,"which first loads a large chunck of the file into a memory buffer"
    print *,"and then passes the needed bytes on to the software when needed."
    print *,"Note that byte-level file reading is required because this is"
    print *,"the only way to be able to read the c-style binary variables"
    print *,"that are used in the Earth-Explorer file format (for which"
    print *,"sometimes no Fortran90 equivalents are available)."
    print *,"Performace gain in runtime on linux typically is a factor of 3."
    print *,""
    print *,"  [-help] "
    print *,""
    print *,"the -help option is used to print the current help text."
    print *,""
    print *,"============================================"
    print *,""

  end subroutine Print_Extended_Help
    !  #]
  !--------------------
end program TestReadAuxClimData
