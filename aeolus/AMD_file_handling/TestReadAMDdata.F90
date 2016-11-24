program TestReadAMDdata
  !  #[ Documentation
  !     a test program for the ReadAMDdata module
  !
  !     written by: David Tan (ECMWF)
  !     created:    07-Mar-2006
  !
  !     Modifications:
  !     07-Mar-2006 D. Tan     Original version
  !     07-Apr-2006 D. Tan     Add conversion AMD_DataStructure_to_RawProfile
  !     12-May-2006 D. Tan     Null use of ParKind1 module
  !     07-Aug-2006 J. de Kloe added proper initialisation and deallocation
  !                            for the raw_profiles array
  !     17-Aug-2006 P. Poli    Removed obsolete variables
  !     19-May-2007 D. Tan     Migrate to Copy_AMD_to_RawProfile
  !     19-Oct-2007 P. Poli    split AMD_DataType in two parts:
  !                            AMD_HDR_DataType and AMD_BRC_DataType
  !     16-Jan-2008 J. de Kloe phase out integer kind i_
  !     17-Jan-2008 J. de Kloe removed a last few 64bit incompatibilities
  !     12-Mar-2008 J. de Kloe adapted to changed interface of DirectBinaryIO
  !     30-Sep-2011 M. Rennie  Whole AMD file is read.  Also avoid fail if
  !                            only off-nadir or only nadir is present
  !     06-Oct-2011 J. de Kloe small fix needed for 64-bit compilation
  !     02-Nov-2012 J. de Kloe remove unused use imports
  !     27-Feb-2014 J. de Kloe adapt to changes in DirectBinary module
  !     03-Jun-2015 J. de Kloe add several commandline switches to allow
  !                            use of new AsciiWrite feature.
  !     15-Sep-2015 M. Rennie  For AsciiWrite: commandline switches for
  !                            nadir/offnadir, start/end date-time
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE AMD_DataStructure, only: AMD_HDR_DataType, AMD_BRC_DataType, &
       Init_AMD_HDR_DataStructure, Init_AMD_BRC_DataStructure, &
       Delete_AMD_HDR_DataStructure, Delete_AMD_BRC_DataStructure, &
       Print_AMD_HDR_DataStructure,  Print_AMD_BRC_DataStructure, &
       AsciiWrite_AMD_HDR_DataStruct, AsciiWrite_AMD_BRC_DataStruct
  USE ReadAMDdata, only: ReadAMDfile, InitReadAMDfileModule
  USE StringTools, only: Split_path_and_filename
  USE ErrorHandler, only: no_error, error_cmdline_options, &
       error_writing_file, error_opening_file, request_program_to_stop
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE Logging, only: Init_Logging,logmsg,log_error,program_abort
  USE EE_CFI_Datatypes, only: IntAus, GetIntAus, IntAl, GetIntAl, &
                              maxlen_DateTime_KVT, Convert_KVT_to_Num_DateTime, &
                              DateTimeType, DateTime_1_after_or_eq_2
  USE LunManager, only: get_lun, free_lun, fileunit_stdout
  !  #]
  !  #[ variables
  implicit none
  integer                :: error_flag, nr_of_arguments
  integer                :: current_argument_nr, dsr, dsr_start, dsr_stop
  integer                :: AMD_DSR_Start, AMD_DSR_Stop
  integer                :: fileunit
  character(len=256)     :: path_and_filename ! without extension
  character(len=256)     :: path
  character(len=256)     :: current_argument
  character(len=256)     :: dsr_text
  character(len=256)     :: filename ! without extension
  character(len=5)       :: bool_text
  character(len=4)       :: extension
  character(len=4)       :: str_cntr
  character(len=256)     :: filename_txt
  character(len=256)     :: executable_name, arg0, exe_path
  TYPE(AMD_HDR_DataType) :: AMD_Headers
  TYPE(AMD_BRC_DataType) :: AMD
  integer         :: iDSR
  integer(IntAl)  :: num_AMD_DSR1, num_AMD_DSR2
  integer(IntAl)  :: num_AMD_DSR
  integer(IntAus) :: Num_model_layers
  logical         :: do_Write_AMD_Text_Product
  logical         :: PrintHeaders
  logical         :: PrintAll
  logical         :: nadir_only, offnadir_only  
  character(len=maxlen_DateTime_KVT) :: datetime_start
  character(len=maxlen_DateTime_KVT) :: datetime_stop
  type(DateTimeType) :: datetime_start_num
  type(DateTimeType) :: datetime_stop_num

  !  #]
  !  #[ program code

  ! initialisation
  error_flag = no_error

  ! the default is to read all dsr's
  dsr       = -1
  dsr_start = -1
  dsr_stop  = -1
  PrintHeaders = .true.
  nadir_only = .false.
  offnadir_only =.false. 
  datetime_start='01-JAN-1900 01:01:01.999816'  ! very early default
  datetime_start_num = Convert_KVT_to_Num_DateTime(datetime_start)
  datetime_stop='01-JAN-2099 00:00:01.999816'  ! very late default
  datetime_stop_num = Convert_KVT_to_Num_DateTime(datetime_stop)

  ! initialise the logging system
  call Init_Logging(Stdout_Log_Level_txt="DEBUG",&
                    Stderr_Log_Level_txt="NOOP",&
                    error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Logging")  

  ! initialise the read AMD module 
  call InitReadAMDfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadAMDfileModule")

  ! commandline handling
  call getarg_aeolus(0,arg0)
  call Split_path_and_filename(arg0,exe_path,executable_name)
  do_Write_AMD_Text_Product = .false.
  select case (trim(executable_name))
  case("TestReadAMDdata")
     do_Write_AMD_Text_Product = .false.
  case("Write_AMD_Text_Product")
     do_Write_AMD_Text_Product = .true.
  case default
     print *,"Please don't rename this tool, since it uses its name"
     print *,"to decide what it should do !"
     print *,"current name seems to be: ",trim(arg0)
     print *,"allowed names are:"
     print *,"   TestReadAMDdata"
     print *,"   Write_AMD_Text_Product"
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
     call Prnt_Usage_Reader_Cmdl_Options
     ! call Print_Extended_Help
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
        CASE ("-noheaders")
           !  #[
           print *,"not printing headers"
           PrintHeaders = .false.
           !  #]
        CASE ("-nadir_only")
           !  #[
           print *,"only printing nadir profiles"
           nadir_only = .true.
           !  #]
        CASE ("-offnadir_only")
           !  #[
           print *,"only printing off-nadir profiles"
           offnadir_only = .true.
           !  #]
        CASE ("-datetime_start")
           !  #[
           print *,"handling -datetime_start option"
           current_argument_nr = current_argument_nr+1
           IF (current_argument_nr .gt. nr_of_arguments) THEN
              print *,"datetime start string is missing "//&
                   "after -datetime_start option !!!"
              call Prnt_Usage_Reader_Cmdl_Options
              call program_abort(error_cmdline_options,trim(executable_name))
           END IF
           call getarg_aeolus(current_argument_nr,datetime_start)
           ! should be in KVT datetime format
           print *,"using datetime_start: ",datetime_start
           datetime_start_num = Convert_KVT_to_Num_DateTime(datetime_start)
           !  #]
        CASE ("-datetime_stop")
           !  #[
           print *,"handling -datetime_stop option"
           current_argument_nr = current_argument_nr+1
           IF (current_argument_nr .gt. nr_of_arguments) THEN
              print *,"datetime stop string is missing "//&
                   "after -datetime_stop option !!!"
              call Prnt_Usage_Reader_Cmdl_Options
              call program_abort(error_cmdline_options,trim(executable_name))
           END IF
           call getarg_aeolus(current_argument_nr,datetime_stop)
           ! should be in KVT datetime format
           print *,"using datetime_stop: ",datetime_stop
           datetime_stop_num = Convert_KVT_to_Num_DateTime(datetime_stop)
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
        CASE ("-help")
           !  #[
           print *,"handling -help option"
           !call Print_Extended_Help
           call Prnt_Usage_Reader_Cmdl_Options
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
  END IF ! end of commandline handling

  ! initialise the header datastructure
  call Init_AMD_HDR_DataStructure(AMD_Headers, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_AMD_HDR_DataStructure")  

  !  load a proper EE_CFI formatted AMD file
  
  ! loading the AMD headers
  
  ! read the header only from AUX_MET file in EE-format
  ! to extract the nr of available profiles
  call ReadAMDfile(AMD_Headers,  trim(path_and_filename), error_flag, &
                   ReadHeaders=.true.)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"ReadAMDfile headers")
  
  IF (do_Write_AMD_Text_Product) THEN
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

  IF (do_Write_AMD_Text_Product .and. PrintHeaders) THEN
     ! headers need only to be printed once, since they are
     ! the same for all DSR's, and they need to be printed, even if 
     ! num_AMD_DSR1 and num_AMD_DSR2 are both zero,
     ! so print them outside the BRC loop
     call AsciiWrite_AMD_HDR_DataStruct(AMD_Headers, fileunit, &
                                        prefix     = "AMD", &
                                        error_flag = error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"AsciiWrite_AMD_HDR_DataStruct")
  END IF

  ! get the nr of off-nadir profiles in this file
  call GetIntAl(AMD_Headers%SPH%Num_Records_in_DS1,num_AMD_DSR1,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"GetIntAl 1")
  
  ! get the nr of nadir profiles in this file
  call GetIntAl(AMD_Headers%SPH%Num_Records_in_DS2,num_AMD_DSR2,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"GetIntAl 2")
  
  print *,"This AMD file contains: ",num_AMD_DSR1," off-nadir DSR's"
  print *,"This AMD file contains: ",num_AMD_DSR2," nadir DSR's"

  ! For allocation purposes, use the larger value
  num_AMD_DSR = max( num_AMD_DSR1, num_AMD_DSR2)

  ! sanity checks
  IF ((dsr .lt. -1) .or. (dsr .gt. num_AMD_DSR)) THEN
     print *,"ERROR: dsr has an invalid value!"
     print *,"dsr = ",dsr
     print *,"but: num_AMD_DSR is only: ",num_AMD_DSR
     call program_abort(error_cmdline_options,trim(executable_name))
  END IF

  IF ((dsr_start .lt. -1) .or. (dsr_start .gt. num_AMD_DSR)) THEN
     print *,"ERROR: dsr_start has an invalid value!"
     print *,"dsr_start = ",dsr_start
     print *,"but: num_AMD_DSR is only: ",num_AMD_DSR
     call program_abort(error_cmdline_options,trim(executable_name))
  END IF

  IF ((dsr_stop .lt. -1) .or. (dsr_stop .gt. num_AMD_DSR)) THEN
     print *,"ERROR: dsr_stop has an invalid value!"
     print *,"dsr_stop = ",dsr_stop
     print *,"but: num_AMD_DSR is only: ",num_AMD_DSR
     call program_abort(error_cmdline_options,trim(executable_name))
  END IF

  IF (dsr_stop .lt. dsr_start) THEN
     print *,"ERROR: dsr_stop should be larger than dsr_start!"
     print *,"dsr_start = ",dsr_start
     print *,"dsr_stop  = ",dsr_stop
     call program_abort(error_cmdline_options,trim(executable_name))
  END IF
  
  ! default is to read all DSR's
  AMD_DSR_Start = 1
  AMD_DSR_Stop  = Num_AMD_DSR

  IF (dsr .ne. -1) THEN
     ! a specific dsr was requested 
     AMD_DSR_Start = dsr
     AMD_DSR_Stop  = dsr
  ELSE
     if (dsr_start .ne. -1) AMD_DSR_Start = dsr_start
     if (dsr_stop  .ne. -1) AMD_DSR_Stop  = dsr_stop
  END IF

  print *,"Num_AMD_DSR, AMD_DSR_Start, AMD_DSR_Stop = ", &
           Num_AMD_DSR, AMD_DSR_Start, AMD_DSR_Stop


  ! note that each AMD structure actually may hold 2 profiles,
  ! one for off-nadir and one for nadir!  
  
  dsr_loop: DO iDSR=AMD_DSR_Start,AMD_DSR_Stop
     ! init this AMD DSR, this call initialises an empty datastructure
     ! and nullifies all pointers in it (actual allocation is done
     ! inside ReadAMDfile below)
     Num_Model_Layers = 0 ! For initialization purposes
     call Init_AMD_BRC_DataStructure(AMD, int(Num_Model_Layers), &
                                     error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"Init_AMD_BRC_DataStructure")  
     
     ! read this AMD DSR from off-nadir provided within range
     IF ( iDSR .le. num_AMD_DSR1 ) THEN
        print *,"Reading AMD file, off-nadir data, iDSR = ",iDSR
        call ReadAMDfile(AMD_Headers, trim(path_and_filename), error_flag, &
             AMD = AMD, &
             Which_DSR = iDSR,  &
             ReadHeaders=.false.,         &
             ReadGeoloc_offnadir=.true., &
             ReadGeoloc_nadir=.false.,    & 
             ReadMet_offnadir=.true.   , &
             ReadMet_nadir=.false.     )
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"ReadAMDfile off-nadir")

        ! check time is within (possibly) selected range
        IF (do_Write_AMD_Text_Product .AND. &
            DateTime_1_after_or_eq_2(AMD%Geoloc_ADS_off_nadir%DateTime,datetime_start_num) .AND. &
            DateTime_1_after_or_eq_2(datetime_stop_num,AMD%Geoloc_ADS_off_nadir%DateTime) .AND.& 
            ( .NOT. nadir_only)) THEN


          write(str_cntr,"(i4.4)",err=998) iDSR
          call AsciiWrite_AMD_BRC_DataStruct(AMD, fileunit, &
                     prefix="AMD("//trim(str_cntr)//")", &
                     PrintAll         = PrintAll,        &
                     WriteGeoloc_offnadir = .true.,   &
                     WriteGeoloc_nadir    = .false.,  &
                     WriteMet_offnadir    = .true.,   &
                     WriteMet_nadir       = .false.,  &
                     error_flag           = error_flag)
                   
          IF (error_flag .ne. no_error) &
               call program_abort(error_flag,"AsciiWrite_AMD_BRC_DataStruct")       
        END IF
        
     END IF
  
     ! read this AMD DSR from nadir provided within range
     IF ( iDSR .le. num_AMD_DSR2 ) THEN
        print *,"Reading AMD file, nadir data, iDSR = ",iDSR
        call ReadAMDfile(AMD_Headers, trim(path_and_filename), error_flag, &
             AMD = AMD, &
             Which_DSR = iDSR,  &
             ReadHeaders=.false.,         &
             ReadGeoloc_offnadir=.false., &
             ReadGeoloc_nadir=.true.,    & 
             ReadMet_offnadir=.false.   , &
             ReadMet_nadir=.true.     )
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"ReadAMDfile nadir")

        ! check time is within (possibly) selected range
        IF (do_Write_AMD_Text_Product .AND. &
            DateTime_1_after_or_eq_2(AMD%Geoloc_ADS_nadir%DateTime,datetime_start_num) .AND. &
            DateTime_1_after_or_eq_2(datetime_stop_num,AMD%Geoloc_ADS_nadir%DateTime) .AND.&
            ( .NOT. offnadir_only)) THEN

          write(str_cntr,"(i4.4)",err=998) iDSR
          call AsciiWrite_AMD_BRC_DataStruct(AMD, fileunit, &
                       prefix="AMD("//trim(str_cntr)//")", &
                       PrintAll         = PrintAll,        &
                       WriteGeoloc_offnadir = .false.,   &
                       WriteGeoloc_nadir    = .true.,  &
                       WriteMet_offnadir    = .false.,   &
                       WriteMet_nadir       = .true.,  &
                       error_flag           = error_flag)
                   
          IF (error_flag .ne. no_error) &
                    call program_abort(error_flag,"AsciiWrite_AMD_BRC_DataStruct")
        END IF
  
        print *,"Deleting AMD binary datasets for this DSR..."
        call Delete_AMD_BRC_DataStructure(AMD)
        
     END IF

  END DO dsr_loop

   IF (do_Write_AMD_Text_Product) THEN
     close(unit=fileunit)
     call free_lun(fileunit)
     print *,"Conversion to ASCII was successfull"
  ELSE
     print *,"File validation was successfull"
  END IF

  print *,"Deleting AMD Header datastructure"
  call Delete_AMD_HDR_DataStructure(AMD_Headers)

  goto 111 ! goto the end of the program without using stop
           ! (that messes up our testsuite for certain compilers)
  !  #] end of the main program
  !  #[ exception/error handlers
997 print *,"ERROR  in: "//trim(executable_name)
    print *,"could not open outputfile: ",trim(filename_txt)
    call program_abort(error_opening_file,trim(executable_name))

998 print *,"conversion error in: "//trim(executable_name)
    print *,"could not convert the counter iDSR = ",iDSR," to a string .."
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
    print *,"       [-dsr <which_dataset_record>]"
    print *,"       [-dsr_start <which_dataset_record>]"
    print *,"       [-dsr_stop  <which_dataset_record>]"
    print *,"       [-noheaders]"
    print *,"       [-printall <true|false>]"
    print *,"       [-nadir_only]"
    print *,"       [-offnadir_only]"
    print *,"       [-datetime_start 'KVT date time' e.g. '01-JAN-1900 01:01:01.999816']"
    print *,"       [-datetime_stop 'KVT date time' e.g. '01-JAN-1900 01:01:01.999816']"     
    print *,"       [-help]"
    print *,""
    print *,"============================================"

  end subroutine Prnt_Usage_Reader_Cmdl_Options
    !  #]
end program TestReadAMDdata
