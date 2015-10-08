program TestReadAndWriteL1Bdata
  !  #[ Documentation
  !     a test program for the ReadL1Bdata and WriteL1Bdata modules
  !     It will first read a complete L1B file, and then write the L1B
  !     data to another file. The purpose of this is to allow comparing
  !     the read/written file with the original file using the 
  !     Write_L1B_Text_Product to verify the correct implementation
  !     of our read and write routines.
  !
  !     written by: J. de Kloe (KNMI)
  !
  ! Modifications:
  !  13-Apr-2011 J. de Kloe  initial version (based on TestReadL1Bdata.F90)
  !  03-Nov-2011 J. de Kloe  remove workarounds
  !  02-Nov-2012 J. de Kloe  remove unused use imports
  !  27-Feb-2014 J. de Kloe  adapt to changes in DirectBinary module
  !  03-Mar-2015 J. de Kloe  adapt to changed DSD list in L1B v6.04
  !  25-Jun-2015 J. de Kloe  bugfix in handling of CAL and MieCorePars DSRs
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_DataStructure, only: L1B_HDR_DataType, L1B_BRC_DataType, &
       Init_L1B_HDR_DataStructure, Init_L1B_BRC_DataStructure, &
       Delete_L1B_HDR_DataStructure, Delete_L1B_BRC_DataStructure, &
       AsciiWrite_L1B_BRC_DataStruct, AsciiWrite_L1B_HDR_DataStruct !, &
       ! for debugging:
       !Print_L1B_HDR_DataStructure
  USE L1B_SPH, only: get_N_Meas_Max
  USE FixedHeader, only: Increment_File_Version, maxlen_file_name
  USE DataSetDescriptor, only: get_nr_of_dataset_records
  USE ReadL1Bdata, only: ReadL1Bfile, InitReadL1BfileModule
  USE WriteL1Bdata, only: InitWriteL1BfileModule, WriteL1Bfile
  USE StringTools, only: Split_path_and_filename
  USE ErrorHandler, only: no_error, error_cmdline_options
!                          error_writing_file, error_opening_file, &
!                          request_program_to_stop
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus 
  !USE EE_CFI_Datatypes, only: IntAul
  !USE LunManager, only: get_lun, free_lun, fileunit_stdout
  USE Logging, only: Init_Logging,logmsg,log_error, program_abort
  !  #]
  !  #[ variables
  implicit none
  integer            :: error_flag, nr_of_arguments
  integer            :: iBRC, Num_BRC
  !integer            :: fileunit
  integer            :: AllocStatus
  character(len=256) :: path_and_filename ! without extension
  character(len=256) :: path
  character(len=256) :: filename ! without extension
  !character(len=256) :: filename_txt
  character(len=4)   :: extension
  !character(len=4)   :: str_cntr
  TYPE(L1B_HDR_DataType) :: L1B_Headers
  TYPE(L1B_BRC_DataType), dimension(:), allocatable :: L1B

  character(len=maxlen_file_name) :: L1Afilename
  character(len=maxlen_file_name) :: MRCfilename
  character(len=maxlen_file_name) :: RRCfilename
  character(len=maxlen_file_name) :: ZWCfilename
  character(len=maxlen_file_name) :: Paramfilename
  character(len=maxlen_file_name) :: SatCharfilename
  character(len=maxlen_file_name) :: OrbitScenfilename
  character(len=maxlen_file_name) :: DEMfilename
  character(len=maxlen_file_name) :: GeoidModelfilename
  character(len=maxlen_file_name) :: HBEfilename
  character(len=maxlen_file_name) :: RDBfilename
  character(len=maxlen_file_name) :: DCMZfilename

  logical :: UseMieCorePars, UseCal

  ! for debugging only
  !character(len=25) :: prefix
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

  ! initialise the module 
  call InitReadL1BfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadL1BfileModule")

  call InitWriteL1BfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitWriteL1BfileModule")

  !  #]
  !  #[ commandline handling

  ! read the filename without extension as 1st commandline parameter:
  nr_of_arguments = iargc_aeolus()
  IF (nr_of_arguments .lt. 1) THEN
     call logmsg(log_error,"ERROR: wrong number of commandline arguments: "//&
          "one commandline argument giving the L1B product "//&
          "filename (without extension) should be provided")
     call program_abort(error_cmdline_options,"TestReadAndWriteL1Bdata")
  END IF

  ! get the filename (this commandline argument is always present)
  call getarg_aeolus(1,path_and_filename)

  ! extra sanity check
  call Split_path_and_filename(path_and_filename,path,filename)
  extension = filename(len_trim(filename)-3:len_trim(filename))
  IF ((extension .eq. ".DBL") .or. (extension .eq. ".HDR")) THEN
     print *,"ERROR in TestReadAndWriteL1Bdata: could not load file"
     print *,"filename seems to end with an extension: "//extension
     print *,"file: "//trim(filename)
     print *,"but this tool requires the filename to be specified"
     print *,"without extension ....."
     call program_abort(error_cmdline_options,"TestReadAndWriteL1Bdata")
  END IF

  !  #] end of commandline handling

  ! initialise the module and the header datastructure
  call Init_L1B_HDR_DataStructure(L1B_Headers, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L1B_HDR_DataStructure")  

  ! read the headers to retrieve the nr of BRC's in the file
  call ReadL1Bfile(L1B_Headers, trim(path_and_filename), &
                   error_flag, ReadHeaders=.true.)!,&
  IF (error_flag .ne. no_error) call program_abort(error_flag,"ReadL1Bfile")

  ! Set the number of BRCs
  Num_BRC = get_nr_of_dataset_records(L1B_Headers%SPH%Geolocation_DSD)
  print *,"This L1B file contains: ",Num_BRC," BRC's"

  allocate(L1B(Num_BRC), stat=AllocStatus)
  if (AllocStatus .ne. 0) call program_abort(error_flag,"allocation problem")

  ! loop over the BRCs in the file
  brc_loop: DO iBRC=1, Num_BRC
     !  #[
     ! this call initialises an empty datastructure
     ! and nullifies all pointers in it (actual allocation is done
     ! inside ReadL1Bfile below)
     call Init_L1B_BRC_DataStructure(L1B(iBRC))

     ! read all datablocks
     print *,"Reading L1B file, BRC = ",iBRC
     UseMieCorePars = .true.
     UseCal = .true.
     if (iBRC .gt. 1) then
        UseMieCorePars = .false.
        UseCal = .false.
     end if
     call ReadL1Bfile(L1B_Headers, trim(path_and_filename), error_flag, &
                      L1B             = L1B(iBRC),      &
                      Which_DSR       = iBRC,           &
                      ReadHeaders     = .false.,        &
                      ReadGeoloc      = .true., &
                      ReadPCD         = .true., &
                      ReadGWD         = .true., &
                      ReadMeas        = .true., &
                      ReadMieCorePars = UseMieCorePars, &
                      ReadCal         = UseCal, &
                      ReadUS          = .true., &
                      ReadWV          = .true.   )
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"ReadL1Bfile")

     !  #]
  END DO brc_loop

  ! increment the file version to ensure that we do no overwrite
  ! the original L1B file, in case it is present in the same directory
  ! as the one used to write the result...
  call Increment_File_Version(L1B_Headers%FH, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Increment_File_Version")

  ! make sure the MPH product field is updated as well
  L1B_Headers%MPH%Product = L1B_Headers%FH%File_name

  ! copy these names first to a local variable
  ! this is needed because WriteL1Bfile will redefine the Filename fields
  ! in the DSD, and this causes trouble for some compilers resulting
  ! in empty strings being written to file ...
  L1Afilename        = L1B_Headers%SPH%Aeolus_L1A_Product_DSD%Filename
  MRCfilename        = L1B_Headers%SPH%Aeolus_MRC_DSD%Filename
  RRCfilename        = L1B_Headers%SPH%Aeolus_RRC_DSD%Filename
  ZWCfilename        = L1B_Headers%SPH%Aeolus_ZWC_DSD%Filename
  Paramfilename      = L1B_Headers%SPH%L1B_Proc_Params_DSD%Filename
  SatCharfilename    = L1B_Headers%SPH%Sat_Characterisation_DSD%Filename
  OrbitScenfilename  = L1B_Headers%SPH%Orbit_Scenario_File_DSD%Filename
  DEMfilename        = L1B_Headers%SPH%Digital_Elevation_Model_DSD%Filename
  GeoidModelfilename = L1B_Headers%SPH%Geoid_Model_DSD%Filename
  HBEfilename        = L1B_Headers%SPH%HBE_DSD%Filename
  RDBfilename        = L1B_Headers%SPH%RDB_DSD%Filename
  DCMZfilename       = L1B_Headers%SPH%DCMZ_DSD%Filename
  print *,'TestWriteL1Bdata: calling WriteL1Bfile'
  call WriteL1Bfile(Num_BRC, L1B_Headers, L1B, &
       L1Bresultdir       = "./", &
       L1Afilename        = L1Afilename, &
       MRCfilename        = MRCfilename, &
       RRCfilename        = RRCfilename, &
       ZWCfilename        = ZWCfilename, &
       Paramfilename      = Paramfilename, &
       SatCharfilename    = SatCharfilename, &
       OrbitScenfilename  = OrbitScenfilename, &
       DEMfilename        = DEMfilename, &
       GeoidModelfilename = GeoidModelfilename, &
       HBEfilename        = HBEfilename, &
       RDBfilename        = RDBfilename, &
       DCMZfilename       = DCMZfilename, &
       error_flag         = error_flag)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"WriteL1Bfile")

  ! clean up
  brc_loop2: DO iBRC=1, Num_BRC
     print *,"Deleting L1B binary datasets for BRC ",iBRC
     call Delete_L1B_BRC_DataStructure(L1B(iBRC))     
  end DO brc_loop2
  deallocate(L1B)

  print *,"Deleting L1B Header datastructure"
  call Delete_L1B_HDR_DataStructure(L1B_Headers)

  goto 111 ! goto the end of the program without using stop
           ! (that messes up our testsuite for certain compilers)
  !  #] end of the main program
  !  #[ exception/error handlers

!997 print *,"ERROR  in: TestReadAndWriteL1Bdata"
!    print *,"could not open outputfile: ",trim(filename_txt)
!    call program_abort(error_opening_file,"TestReadAndWriteL1Bdata")

!998 print *,"conversion error in: TestReadAndWriteL1Bdata"
!    print *,"could not convert the counter iBRC = ",iBRC," to a string .."
!    call program_abort(error_writing_file,"TestReadAndWriteL1Bdata")

111 continue 
  !  #] end of the error exception handler
end program TestReadAndWriteL1Bdata
