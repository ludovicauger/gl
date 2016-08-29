program TestReadL1Bdata
  !  #[ Documentation
  !     a test program for the ReadL1Bdata module
  !     written by: J. de Kloe (KNMI)
  !
  ! Modifications:
  !  01-Sep-2005  D. Tan      Upgrade to DLR v1.2 TDS.
  !  28-Sep-2005  P. Poli     Compatibility with NAGware Fortran 
  !                           compile (f95)
  !  26-Oct-2005  J. de Kloe  added test for allocation of working arrays
  !  12-May-2006  D. Tan      Null use of ParKind1 module
  !  23-Nov-2006  J. de Kloe  added loop to read all BRC's in the file
  !  29-Aug-2007  D. Tan      Phase out L1B-working.
  !  31-Aug-2007  P. Poli     Introduce L1B_Headers
  !  04-Sep-2007  P. Poli     Change L1B_DataType to L1B_BRC_DataType 
  !                           and L1B_HDR_DataType
  !  16-Jan-2008  J. de Kloe  phase out integer kind i_
  !  25-Jan-2008  J. de Kloe  added a commandline option to reduce
  !                           number of read BRC's (to reduce runtime
  !                           and the amount of text output of the
  !                           test program)
  !  12-Mar-2008 J. de Kloe   adapted to changed interface of 
  !                           DirectBinaryIO
  !  27-Oct-2008 J. de Kloe   adapted to new interface 
  !                           of Init_L1B_BRC_DataStructure
  !  16-Apr-2009 J. de Kloe   added some lat,lon debug prints
  !  22-Jun-2009 J. de Kloe   added option -AllowOldL1Bfiles
  !  18-Nov-2010 J. de Kloe   activate reading of l1b_miecorepars_ads
  !  22-Mar-2011 J. de Kloe   import get_N_Meas_Max from L1B_SPH
  !  28-Mar-2011 J. de Kloe   adapt to changed datasetdescriptor interface
  !  30-Mar-2011 J. de Kloe   set log level to debug
  !  04-Apr-2011 J. de Kloe   added Write_L1B_Text_Product functionality
  !                           and added dsr_start/stop cmd line options
  !  12-Apr-2011 J. de Kloe   small bugfix in commandline handling
  !  03-Nov-2011 J. de Kloe   remove workarounds
  !  02-Nov-2012 J. de Kloe   remove unused use imports
  !  15-Jan-2014 J. de Kloe   small bugfix in commandline handling
  !  27-Feb-2014 J. de Kloe   adapt to changes in DirectBinary module
  !  25-Jun-2015 J. de Kloe   bugfix in handling of CAL and MieCorePars DSRs
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_DataStructure, only: L1B_HDR_DataType, L1B_BRC_DataType, &
       Init_L1B_HDR_DataStructure, Init_L1B_BRC_DataStructure, &
       Delete_L1B_HDR_DataStructure, Delete_L1B_BRC_DataStructure, &
       AsciiWrite_L1B_BRC_DataStruct, AsciiWrite_L1B_HDR_DataStruct
  USE L1B_SPH, only: get_N_Meas_Max
  USE DataSetDescriptor, only: get_nr_of_dataset_records
  USE ReadL1Bdata, only: ReadL1Bfile, InitReadL1BfileModule
  USE StringTools, only: Split_path_and_filename, to_lowercase
  USE ErrorHandler, only: no_error, error_cmdline_options, &
                          error_writing_file, error_opening_file, &
                          request_program_to_stop
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus 
!  USE EE_CFI_Datatypes, only: IntAul
  USE LunManager, only: get_lun, free_lun, fileunit_stdout
  USE Logging, only: Init_Logging,logmsg,log_error,program_abort
  !  #]
  !  #[ variables
  implicit none
  integer            :: error_flag, nr_of_arguments
  integer            :: current_argument_nr, dsr, dsr_start, dsr_stop
  integer            :: iBRC, Num_BRC, BRC_Start, BRC_Stop
  integer            :: fileunit
  character(len=256) :: path_and_filename ! without extension
  character(len=256) :: path
  character(len=256) :: current_argument
  character(len=256) :: ds_name
  character(len=256) :: dsr_text
  character(len=256) :: filename ! without extension
  character(len=256) :: filename_txt
  character(len=256) :: executable_name, arg0, exe_path
  character(len=5)   :: bool_text
  character(len=4)   :: extension
  character(len=4)   :: str_cntr
  logical            :: do_Write_L1B_Text_Product
  logical            :: UseGeoloc, UsePCD, UseGWD, UseMeas
  logical            :: UseMieCorePars, UseCal, UseUS, UseWV
  logical            :: PrintHeaders
  logical            :: first_ds_switch
  logical            :: PrintAll
  TYPE(L1B_HDR_DataType) :: L1B_Headers
  TYPE(L1B_BRC_DataType) :: L1B
  !  #]
  !  #[ program code

  !  #[ initialisations
  error_flag = no_error
  ! the default is to read all dsr's
  dsr       = -1
  dsr_start = -1
  dsr_stop  = -1
  ! the default is to read all datasets

  first_ds_switch = .true.
  UseGeoloc      = .true.
  UsePCD         = .true.
  UseGWD         = .true.
  UseMeas        = .true.
  UseMieCorePars = .true.
  UseCal         = .true.
  UseUS          = .true.
  UseWV          = .true.
  PrintHeaders = .true.
  PrintAll     = .true. ! print complete arrays

  !Allow_Old_L1B_FileFormats = .false.

  ! initialise the logging system
  call Init_Logging(Stdout_Log_Level_txt="DEBUG",&
                    Stderr_Log_Level_txt="NOOP",&
                    error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Logging")  

  ! initialise the module 
  call InitReadL1BfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadL1BfileModule")

  !  #]
  !  #[ commandline handling

  call getarg_aeolus(0,arg0)
  call Split_path_and_filename(arg0,exe_path,executable_name)

  do_Write_L1B_Text_Product = .false.
  select case (trim(executable_name))
  case("TestReadL1Bdata")
     do_Write_L1B_Text_Product = .false.
  case("Write_L1B_Text_Product")
     do_Write_L1B_Text_Product = .true.
  case default
     print *,"Please don't rename this tool, since it uses its name"
     print *,"to decide what it should do !"
     print *,"current name seems to be: ",trim(arg0)
     print *,"allowed names are:"
     print *,"   TestReadL1Bdata"
     print *,"   Write_L1B_Text_Product"
     call program_abort(error_cmdline_options,trim(arg0))     
  end select

  ! read the filename without extension as 1st commandline parameter:
  nr_of_arguments = iargc_aeolus()
  IF (nr_of_arguments .lt. 1) THEN
     call logmsg(log_error,"ERROR: wrong number of commandline arguments: "//&
          "at least one commandline argument giving the L1B product "//&
          "filename (without extension) should be provided")
     call Prnt_Usage_Reader_Cmdl_Options
     call program_abort(error_cmdline_options,trim(executable_name))
  END IF

  ! get the filename (this commandline argument is always present)
  call getarg_aeolus(1,path_and_filename)

  ! the first option might also be "-help" so take care of that possibility
  IF (trim(path_and_filename) .eq. "-help") THEN
     call Print_Extended_Help
     call program_abort(request_program_to_stop,trim(executable_name))
  END IF

  ! extra sanity check
  call Split_path_and_filename(path_and_filename,path,filename)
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

  ! handle the optional commandline arguments
  current_argument_nr = 1
  IF (nr_of_arguments .gt. 1) THEN
     argloop: DO WHILE (current_argument_nr .lt. nr_of_arguments)
        !  #[ process the given commandline arguments

        !     but skip the first one, which was handled above
        current_argument_nr = current_argument_nr+1
        call getarg_aeolus(current_argument_nr,current_argument)

        SELECT CASE (trim(current_argument))
        CASE ("-dsr")
           !  #[
           print *,"handling -dsr option"
           current_argument_nr = current_argument_nr+1
           IF (current_argument_nr .gt. nr_of_arguments) THEN
              print *,"dataset record number is missing after -dsr option !!!"
              call Prnt_Usage_Reader_Cmdl_Options
              call program_abort(error_cmdline_options,trim(executable_name))
           END IF
           call getarg_aeolus(current_argument_nr,dsr_text)
           !print *,"using dsr: ",trim(dsr_text)
           read(dsr_text,"(i8)",err=999) dsr
           print *,"using dsr: ",dsr
           if (dsr_start .ne. -1) then
              print *,'resetting dsr_start (cannot be used together with -dsr)'
              dsr_start = -1
           end if
           if (dsr_stop .ne. -1) then
              print *,'resetting dsr_stop (cannot be used together with -dsr)'
              dsr_stop = -1
           end if
           !  #]
        CASE ("-dsr_start")
           !  #[
           print *,"handling -dsr_start option"
           current_argument_nr = current_argument_nr+1
           IF (current_argument_nr .gt. nr_of_arguments) THEN
              print *,"dataset record number is missing "//&
                   "after -dsr_start option !!!"
              call Prnt_Usage_Reader_Cmdl_Options
              call program_abort(error_cmdline_options,trim(executable_name))
           END IF
           call getarg_aeolus(current_argument_nr,dsr_text)
           !print *,"using dsr_start: ",trim(dsr_text)
           read(dsr_text,"(i8)",err=999) dsr_start
           print *,"using dsr_start: ",dsr_start
           if (dsr .ne. -1) then
              print *,'resetting dsr (cannot be used together with -dsr_start)'
              dsr = -1
           end if
           !  #]
        CASE ("-dsr_stop")
           !  #[
           print *,"handling -dsr_stop option"
           current_argument_nr = current_argument_nr+1
           IF (current_argument_nr .gt. nr_of_arguments) THEN
              print *,"dataset record number is missing after "//&
                   "-dsr_stop option !!!"
              call Prnt_Usage_Reader_Cmdl_Options
              call program_abort(error_cmdline_options,trim(executable_name))
           END IF
           call getarg_aeolus(current_argument_nr,dsr_text)
           !print *,"using dsr_stop: ",trim(dsr_text)
           read(dsr_text,"(i8)",err=999) dsr_stop
           print *,"using dsr_stop: ",dsr_stop
           if (dsr .ne. -1) then
              print *,'resetting dsr (cannot be used together with -dsr_stop)'
              dsr = -1
           end if
           !  #]
        CASE ("-ds")
           !  #[
           print *,"handling -ds option"
           current_argument_nr = current_argument_nr+1
           IF (current_argument_nr .gt. nr_of_arguments) THEN
              print *,"dataset name is missing after -ds option !!!"
              call Prnt_Usage_Reader_Cmdl_Options
              call program_abort(error_cmdline_options,trim(executable_name))
           END IF
           call getarg_aeolus(current_argument_nr,ds_name)
           !print *,"using dsr: ",trim(ds_name)
           ! when this option is set, no datasets are read, except the 
           ! selected one(s), so set all these switches to false.
           ! However, to enable selecting 2 or more, this should only
           ! be done when the first "-ds" switch is handled
           IF (first_ds_switch) THEN
              print *,"switching all datasets off"
              UseGeoloc       = .false.
              UsePCD          = .false.
              UseGWD          = .false.
              UseMeas         = .false.
              UseMieCorePars  = .false.
              UseCal          = .false.
              UseUS           = .false.
              UseWV           = .false.
              first_ds_switch = .false.
           END IF

           SELECT CASE (trim(to_lowercase(ds_name)))
              CASE("geoloc")
                 print *,"switching geoloc dataset on"
                 UseGeoloc   = .true.
              CASE("pcd") 
                 print *,"switching pcd dataset on"
                 UsePCD      = .true.
              CASE("gwd")
                 print *,"switching gwd dataset on"
                 UseGWD      = .true.
              CASE("meas")
                 print *,"switching meas dataset on"
                 UseMeas     = .true.
              CASE("miecorepars")
                 print *,"switching miecorepars dataset on"
                 UseMieCorePars = .true.
              CASE("cal")
                 print *,"switching cal dataset on"
                 UseCal      = .true.
              CASE("us")
                 print *,"switching us dataset on"
                 UseUS       = .true.
              CASE("wv")
                 print *,"switching wv dataset on"
                 UseWV     = .true.
              CASE DEFAULT
                 call Prnt_Usage_Reader_Cmdl_Options
                 print *,"unrecognised switch after the -ds option: ",&
                      trim(ds_name)
                 call program_abort(error_cmdline_options,&
                      trim(executable_name))
           END SELECT
           !  #]
        CASE ("-noheaders")
           !  #[
           print *,"not printing headers"
           PrintHeaders = .false.
           !  #]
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
        !CASE ("-AllowOldL1Bfiles")
           !  #[
           !Allow_Old_L1B_FileFormats  = .true.
           !print *,"Activating compatibility code to allow older L1B file"
           !print *,"formats (older than L1B v5.07, or IODD v3.12)"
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

  ! initialise the module and the header datastructure
  call Init_L1B_HDR_DataStructure(L1B_Headers, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_HDR_DataStructure")  

  ! read the headers to retrieve the nr of BRC's in the file
  call ReadL1Bfile(L1B_Headers, trim(path_and_filename), &
                   error_flag, ReadHeaders=.true.)!,&
  !                 Allow_Old_L1B_FileFormats=Allow_Old_L1B_FileFormats)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"ReadL1Bfile")

  IF (do_Write_L1B_Text_Product) THEN
     filename_txt = trim(path_and_filename)//".TXT"
     fileunit = get_lun()
     IF (fileunit .lt. 0) THEN
        ! no fileunits available, so report an error
        print *,"Sorry, no free fileunits available..."
        call program_abort(error_opening_file,trim(executable_name))
     END IF
     open(unit=fileunit,file=filename_txt,status="replace",&
          action="write",form="FORMATTED",ERR=997)
  ELSE
     fileunit=Fileunit_stdout
  END IF

  IF (do_Write_L1B_Text_Product .and. PrintHeaders) THEN
     ! headers need only to be printed once, since they are
     ! the same for all BRC's, and they need to be printed, even if 
     ! Num_BRC=0, so print them outside the BRC loop
     call AsciiWrite_L1B_HDR_DataStruct(L1B_Headers, fileunit, &
                         prefix     = "L1B", &
                         error_flag = error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"AsciiWrite_L1B_HDR_DataStruct")
  END IF

  ! Set the number of BRCs
  Num_BRC = get_nr_of_dataset_records(L1B_Headers%SPH%Geolocation_DSD)
  print *,"This L1B file contains: ",Num_BRC," BRC's"

  ! sanity checks
  IF ((dsr .lt. -1) .or. (dsr .gt. Num_BRC)) THEN
     print *,"ERROR: dsr has an invalid value!"
     print *,"dsr = ",dsr
     print *,"but: Num_BRC is only: ",Num_BRC
     call program_abort(error_cmdline_options,trim(executable_name))
  END IF

  IF ((dsr_start .lt. -1) .or. (dsr_start .gt. Num_BRC)) THEN
     print *,"ERROR: dsr_start has an invalid value!"
     print *,"dsr_start = ",dsr_start
     print *,"but: Num_BRC is only: ",Num_BRC
     call program_abort(error_cmdline_options,trim(executable_name))
  END IF

  IF ((dsr_stop .lt. -1) .or. (dsr_stop .gt. Num_BRC)) THEN
     print *,"ERROR: dsr_stop has an invalid value!"
     print *,"dsr_stop = ",dsr_stop
     print *,"but: Num_BRC is only: ",Num_BRC
     call program_abort(error_cmdline_options,trim(executable_name))
  END IF

  IF (dsr_stop .lt. dsr_start) THEN
     print *,"ERROR: dsr_stop should be larger than dsr_start!"
     print *,"dsr_start = ",dsr_start
     print *,"dsr_stop  = ",dsr_stop
     call program_abort(error_cmdline_options,trim(executable_name))
  END IF

  ! default is to read all BRCs
  BRC_Start = 1
  BRC_Stop  = Num_BRC

  IF (dsr .ne. -1) THEN
     ! a specific dsr was requested 
     BRC_Start = dsr
     BRC_Stop  = dsr
  ELSE
     if (dsr_start .ne. -1) BRC_Start = dsr_start
     if (dsr_stop  .ne. -1) BRC_Stop  = dsr_stop
  END IF

  print *,"Num_BRC, BRC_Start, BRC_Stop = ",Num_BRC, BRC_Start, BRC_Stop

  ! loop over the selected BRCs in the file
  brc_loop: DO iBRC=BRC_Start, BRC_Stop
     !  #[
     ! this call initialises an empty datastructure
     ! and nullifies all pointers in it (actual allocation is done
     ! inside ReadL1Bfile below)
     call Init_L1B_BRC_DataStructure(L1B)

     ! read all datablocks
     print *,"Reading L1B file, BRC = ",iBRC
     if (iBRC .gt. 1) then
        UseMieCorePars = .false.
        UseCal = .false.
     end if
     call ReadL1Bfile(L1B_Headers, trim(path_and_filename), error_flag, &
                      L1B             = L1B,            &
                      Which_DSR       = iBRC,           &
                      ReadHeaders     = .false.,        &
                      ReadGeoloc      = UseGeoloc,      &
                      ReadPCD         = UsePCD,         & 
                      ReadGWD         = UseGWD,         &
                      ReadMeas        = UseMeas,        &
                      ReadMieCorePars = UseMieCorePars, &
                      ReadCal         = UseCal,         &
                      ReadUS          = UseUS,          &
                      ReadWV          = UseWV            )!, &
     !                 Allow_Old_L1B_FileFormats=Allow_Old_L1B_FileFormats)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"ReadL1Bfile")

     IF (do_Write_L1B_Text_Product) THEN
        write(str_cntr,"(i4.4)",err=998) iBRC
        call AsciiWrite_L1B_BRC_DataStruct(L1B, fileunit, &
                   prefix="L1B("//trim(str_cntr)//")", &
                   PrintAll         = PrintAll,       &
                   WriteGeoloc      = UseGeoloc,      &
                   WritePCD         = UsePCD,         &
                   WriteGWD         = UseGWD,         &
                   WriteMeas        = UseMeas,        &
                   WriteMieCorePars = UseMieCorePars, &
                   WriteCal         = UseCal,         &
                   WriteUS          = UseUS,          &
                   WriteWV          = UseWV,          &
                   error_flag       = error_flag)
                   
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"AsciiWrite_L1B_BRC_DataStruct")
     END IF


     print *,"Deleting L1B binary datasets for this BRC..."
     call Delete_L1B_BRC_DataStructure(L1B)
     !  #]
  END DO brc_loop

  IF (do_Write_L1B_Text_Product) THEN
     close(unit=fileunit)
     call free_lun(fileunit)
     print *,"Conversion to ASCII was successfull"
  ELSE
     print *,"File validation was successfull"
  END IF

  print *,"Deleting L1B Header datastructure"
  call Delete_L1B_HDR_DataStructure(L1B_Headers)

  goto 111 ! goto the end of the program without using stop
           ! (that messes up our testsuite for certain compilers)
  !  #] end of the main program
  !  #[ exception/error handlers
997 print *,"ERROR  in: "//trim(executable_name)
    print *,"could not open outputfile: ",trim(filename_txt)
    call program_abort(error_opening_file,trim(executable_name))

998 print *,"conversion error in: "//trim(executable_name)
    print *,"could not convert the counter iBRC = ",iBRC," to a string .."
    call program_abort(error_writing_file,trim(executable_name))    

999 print *,"ERROR: could not convert datasetrecord into an integer number!"
  print *,"dsr_text = "//trim(dsr_text)
  call program_abort(error_cmdline_options,trim(executable_name))

111 continue 
  !  #] end of the error exception handler
contains
  !-------------------
  subroutine Prnt_Usage_Reader_Cmdl_Options
    !  #[ 
    print *,"============================================"
    print *,""
    print *,"Usage: "
    print *,trim(executable_name)//" <filename[without extension]>"
    print *,"       [-ds <geoloc|pcd|gwd|meas|miecorepars|cal|us|wv>]"
    print *,"       [-dsr <which_dataset_record>]"
    print *,"       [-dsr_start <which_dataset_record>]"
    print *,"       [-dsr_stop  <which_dataset_record>]"
    print *,"       [-noheaders]"
    print *,"       [-printall <true|false>]"
    print *,"       [-help]"
    print *,""
    print *,"============================================"

  end subroutine Prnt_Usage_Reader_Cmdl_Options
    !  #]
  subroutine Print_Extended_Help
    !  #[ 
    print *,"============================================"
    print *,""
    print *,"Usage of the L1B reading tool: "
    print *,""
    print *,"This tool may be used to validate ADM-Aeolus L1B files"
    print *,"i.e. to verify the file reader code with an actual product file,"
    print *,"or to convert them to a human readable ascii format."
    print *,"For these different uses, the tool may be renamed or symlinked"
    print *,"to the following names:"
    print *,""
    print *,"   TestReadL1Bdata"
    print *,"   Write_L1B_Text_Product"
    print *,""
    print *,"If the name TestReadL1Bdata is used then it will only validate"
    print *,"the Earth Explorer format of the input file, by reading it."
    print *,"In case of trouble it should give proper explanation on"
    print *,"what is wrong."
    print *,""
    print *,"If the name Write_L1B_Text_Product is used then"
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
    print *,"  [-ds <geoloc|pcd|gwd|meas|miecorepars|cal|us|wv>]"
    print *,""
    print *,"The -ds option may be used to select using one or several"
    print *,"datasets present in the input file. When validating a file"
    print *,"this option selects which datasets are validated."
    print *,"When converting to ASCII this option selects which datasets"
    print *,"will be written to the output file."
    print *,"By default all datasets are used."
    print *,""
    print *,"  [-dsr <which_dataset_record>]"
    print *,"  [-dsr_start <which_dataset_record>]"
    print *,"  [-dsr_stop  <which_dataset_record>]"
    print *,""
    print *,"The -dsr_start and -dsr_stop options may be used to select"
    print *,"a range of BRCs in the input file."
    print *,"the -dsr option can be used to select a single BRC."
    print *,"By default all BRC's in the input file are validated/exported"
    print *,""
    print *,"  [-noheaders] "
    print *,""
    print *,"The -noheaders may be used to suppress exporting the headers"
    print *,"to the output ASCII file. It has no influence on validating"
    print *,"a file."
    print *,"By default exporting of headers is switched on."
    print *,""
    print *,"  [-printall <true|false>] "
    print *,""
    print *,"The -printall option may be used to switch between exporting"
    print *,"the full data, or just a selection to the ASCII output file."
    print *,"When set to true all data in the file is exported."
    print *,"When set to false only the first and last element of all"
    print *,"arrays in the datastructure are printed."
    print *,"It has no influence on validating files."
    print *,"By default printall is set to true."
    print *,""
    print *,"  [-help] "
    print *,""
    print *,"The -help option is used to print the current help text."
    print *,""
    print *,"============================================"
    print *,""

  end subroutine Print_Extended_Help
    !  #]

  !-------------------
end program TestReadL1Bdata
