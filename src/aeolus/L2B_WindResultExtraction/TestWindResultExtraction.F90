program TestWindResultExtraction
  !  #[ Documentation
  !     a test program for the WindResultIterator implementation
  !     which is now part of the l2bc_datastructure module
  !
  !     written by: J. de Kloe (KNMI)
  !
  ! Modifications:
  ! 02-Nov-2011 J. de Kloe  Initial version
  ! 24-Nov-2011 J. de Kloe  adapted to l2b_pcd changes
  ! 01-Mar-2012 J. de Kloe  adapt to changes in l2bc_datastructure
  ! 12-Mar-2012 J. de Kloe  adapt to changes in ReadL2BCfile()
  ! 14-Nov-2012 J. de Kloe  remove unused use imports
  ! 27-Feb-2014 J. de Kloe  adapt to changes in DirectBinary module
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE WindResultExtraction, only: WindResultIteratorType, WindResultType, &
       init_WindResultIterator, extract_next_windresult, get_num_wind_results
  USE L2BC_DataStructure, only: L2BC_HDR_DataType, L2BC_BRC_DataType, &
       Init_L2BC_HDR_DataStructure, Init_L2BC_BRC_DataStructure, &
       Delete_L2BC_HDR_DataStructure, Delete_L2BC_BRC_DataStructure
  USE ReadL2BCdata, only: ReadL2BCfile, InitReadL2BCfileModule
  USE DataSetDescriptor, only: get_nr_of_dataset_records
  USE AeolusConstants, only: Mie_Channel, Rayleigh_Channel
  USE StringTools, only: Split_path_and_filename
  USE ErrorHandler, only: no_error, error_cmdline_options, &
       error_allocate, request_program_to_stop, stop_iteration
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
!  USE EE_CFI_Datatypes, only: IntAs, IntAuc
  USE Logging, only: Init_Logging, program_abort
  !  #]
  !  #[ variables
  implicit none
  integer            :: error_flag, nr_of_arguments
  integer            :: channel
  integer            :: valid_count_Mie, invalid_count_Mie
  integer            :: valid_count_Rayleigh, invalid_count_Rayleigh
  integer            :: num_Mie_winds
  integer            :: num_Rayleigh_winds
  integer            :: hlos_wind
  logical            :: hlos_wind_valid
  logical            :: extract_only_valid_results
  character(len=256) :: path_and_filename ! without extension
  character(len=256) :: path
  character(len=256) :: filename ! without extension
  character(len=4)   :: extension
  TYPE(L2BC_HDR_DataType) :: L2BC_Headers
  TYPE(L2BC_BRC_DataType) :: L2BC
  TYPE(WindResultIteratorType) :: WindResultIterator
  TYPE(WindResultType)         :: WindResult
  !  #]
  !  #[ program code

  !  #[ initialisations
  error_flag = no_error

  ! initialise the logging system
  call Init_Logging(Stdout_Log_Level_txt="DEBUG",&
                    Stderr_Log_Level_txt="NOOP",&
                    error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Logging")  

  ! initialise the read module 
  call InitReadL2BCfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadL2BCfileModule")

  !  #]
  !  #[ commandline handling

  ! read the filename without extension as 1st commandline parameter:
  nr_of_arguments = iargc_aeolus()
  IF (nr_of_arguments .lt. 1) THEN
     call Print_Usage
     call program_abort(error_cmdline_options, "TestWindResultExtraction")
  END IF

  ! get the filename
  call getarg_aeolus(1,path_and_filename)

  ! the first option might also be "-help" so take care of that possibility
  IF (trim(path_and_filename) .eq. "-help") THEN
     call Print_Usage
     call program_abort(request_program_to_stop, "TestWindResultExtraction")
  END IF

  call Split_path_and_filename(path_and_filename,path,filename)

  ! extra sanity check
  extension = filename(len_trim(filename)-3:len_trim(filename))
  IF ((extension .eq. ".DBL") .or. (extension .eq. ".HDR")) THEN
     print *,"ERROR in TestWindResultExtraction"//&
          ": could not load file"
     print *,"filename seems to end with an extension: "//extension
     print *,"file: "//trim(filename)
     print *,"but this tool requires the filename to be specified"
     print *,"without extension ....."
     call Print_Usage
     call program_abort(error_cmdline_options, "TestWindResultExtraction")
  END IF

  !  #] end of commandline handling

  ! initialise the module and the header datastructure
  call Init_L2BC_HDR_DataStructure(L2BC_Headers, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L2BC_HDR_DataStructure")

  ! read the headers only, to retrieve the nr of BRC's in this file
  call ReadL2BCfile(L2BC_Headers, trim(path_and_filename), &
                    error_flag, ReadHeaders=.true.)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"ReadL2BCfile")

  ! init the BRC datastructure
  ! note: allocation is done inside ReadL2BCfile
  ! so no need to call Allocate_L2BC_BRC_DataStructure here
  call Init_L2BC_BRC_DataStructure(L2BC)
  
  ! read all datablocks
  call ReadL2BCfile(L2BC_Headers, trim(path_and_filename), error_flag, &
                    L2BC, &
                    ReadMeasMap         = .false., &
                    ReadMieGeoloc       = .true., &
                    ReadRayleighGeoloc  = .true., &
                    ReadAMDPCD          = .false., &
                    ReadMeasPCD         = .false., &
                    ReadMieWindPCD      = .true., &
                    ReadRayleighWindPCD = .true., &
                    ReadMieWind         = .true., &
                    ReadRayleighWind    = .true., &
                    ReadMieWindProfile      = .false., &
                    ReadRayleighWindProfile = .false.)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"ReadL2BCfile")

  extract_only_valid_results = .false.
  !extract_only_valid_results = .true.

  !  #[ test Mie wind extraction
  valid_count_Mie   = 0
  invalid_count_Mie = 0
  channel = Mie_channel
  call init_WindResultIterator(L2BC_Headers, L2BC, channel, &
                               extract_only_valid_results, WindResultIterator)

  call get_num_wind_results(WindResultIterator, num_Mie_winds, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_allocate,"get_num_wind_results")

  mie_wind_loop: DO
     call extract_next_windresult(WindResultIterator, WindResult, error_flag)
     if (error_flag .eq. stop_iteration) exit mie_wind_loop
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"extract_next_windresult")

     hlos_wind_valid = WindResult%Mie_Wind_Result%Validity_Flag
     hlos_wind       = WindResult%Mie_Wind_Result%Mie_Wind_Velocity
     if (hlos_wind_valid) then
        valid_count_Mie = valid_count_Mie + 1
        print *," hlos wind = ", hlos_wind, " [cm/s]"
     else
        invalid_count_Mie = invalid_count_Mie + 1
        print *," invalid hlos wind"
     end if
  END DO mie_wind_loop
  !  #]

  !  #[ test Rayleigh wind extraction
  valid_count_Rayleigh   = 0
  invalid_count_Rayleigh = 0
  channel = Rayleigh_channel
  call init_WindResultIterator(L2BC_Headers, L2BC, channel, &
                               extract_only_valid_results, WindResultIterator)

  call get_num_wind_results(WindResultIterator, num_Rayleigh_winds, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_allocate,"get_num_wind_results")

  rayl_wind_loop: DO
     call extract_next_windresult(WindResultIterator, WindResult, error_flag)
     if (error_flag .eq. stop_iteration) exit rayl_wind_loop
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"extract_next_windresult")

     hlos_wind_valid = WindResult%Rayleigh_Wind_Result%Validity_Flag
     hlos_wind       = WindResult%Rayleigh_Wind_Result%Rayleigh_Wind_Velocity
     if (hlos_wind_valid) then
        valid_count_Rayleigh = valid_count_Rayleigh + 1
        print *," hlos wind = ", hlos_wind, " [cm/s]"
     else
        invalid_count_Rayleigh = invalid_count_Rayleigh + 1
        print *," invalid hlos wind"
     end if
  END DO rayl_wind_loop

  print *,"Number of expected Mie winds: ",num_Mie_winds
  print *,"Number of expected Rayleigh winds: ",num_Rayleigh_winds

  print *,"Number of valid Mie winds extracted:   ",valid_count_Mie
  print *,"Number of invalid Mie winds extracted: ",invalid_count_Mie

  print *,"Number of valid Rayleigh winds extracted: ",valid_count_Rayleigh
  print *,"Number of invalid Rayleigh winds extracted: ",invalid_count_Rayleigh

  !  #]

  print *,"Deleting L2BC datasets"
  call Delete_L2BC_BRC_DataStructure(L2BC)

  print *,"Deleting Header datastructure"
  call Delete_L2BC_HDR_DataStructure(L2BC_Headers)

  !  #] end of the main program
contains ! helper subroutines
  !------------------------
  subroutine Print_Usage
    !  #[ 
    print *,"============================================"
    print *,""
    print *,"Usage: "
    print *,"TestWindResultExtraction <filename[without extension]>"
    print *,"or:"
    print *,"TestWindResultExtraction -help"
    print *,""
    print *,"============================================"

  end subroutine Print_Usage
    !  #]
  !------------------------
end program TestWindResultExtraction
