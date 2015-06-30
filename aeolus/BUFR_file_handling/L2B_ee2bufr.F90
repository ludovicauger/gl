program L2B_ee2bufr
  !  #[ Documentation
  ! A  program to convert an L2B file to BUFR
  !
  ! Written by: J. de Kloe, KNMI
  !
  ! Modifications:
  ! 03-Aug-2009 J. de Kloe  Initial version, based on a copy of TestBufrWrapper
  ! 06-Aug-2009 J. de Kloe  header items added to BUFR message
  ! 12-Aug-2009 J. de Kloe  Fully implemented now
  ! 22-Mar-2010 J. de Kloe  adapt bufr_fill_l2b_pcd to changed interface
  ! 24-Nov-2011 J. de Kloe  adapt to changed l2b_pcd structure
  ! 06-Jan-2012 J. de Kloe  move program_abort to logging module
  ! 20-Mar-2014 J. de Kloe  rewritten to handle new CM L2B BUFR template
  ! 15-Apr-2014 J. de Kloe  adapt to allow Regexp based filename matching
  ! 22-Apr-2014 J. de Kloe  add 3 satrange values to template
  ! 29-Apr-2014 J. de Kloe  add 3 elevation values to template
  ! 14-May-2014 J. de Kloe  add extended delayed replication for wind results
  !                         to ensure we can pack upto 65535 winds
  !                         in one BUFR message
  ! 26-Feb-2015 J. de Kloe  add conversion functions to FAdoxy (real*8)
  !                         that take missing into account
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  use adm_bufr_descr_codes, only: DD_satellite_identifier, &
       DD_satellite_instruments, DD_id_of_originating_center, &
       DD_id_of_originating_subcenter, DD_year, DD_month, DD_day, &
       DD_hour, DD_minute, DD_seconds_within_a_minute, &
       ADM_product_name, ADM_L2B_WIND_ID, ADM_receiver_channel, &
       ADM_height_bin_index, DD_latitude_high_accuracy, &
       DD_bearing_or_azimuth, DD_elevation, ADM_sat_range_of_height_bin, &
       ADM_DELTA_TIME, ADM_L2B_bin_classification_flag, &
       ADM_los_velocity_error, ADM_los_velocity, ADM_wind_validity_code, &
       DD_longitude_high_accuracy, ADM_height_bin_altitude, &
       ADM_bin_integration_length, ADM_deriv_wind_to_pressure, &
       ADM_deriv_wind_to_temperature, ADM_deriv_wind_to_backscatter, &
       DD_pressure, DD_temperature, ADM_backscatter_high_accuracy, &
       ADM_L2B_HEADER, ADM_L2B_WIND_INFO, ADM_L2B_PROFILE_INFO, &
       ADM_NUM_L2B_WINDS, & !Delayed_Descr_Repl_Factor, &
       Ext_Delayed_Descr_Repl_Factor, get_replication_code
  use bufrwrapper, only: BufrFileType, BufrMessageType, mode_write, &
       InitBufrWrapperModule, ExpandDescriptorList, jkey, &
       InitBufrFile, OpenBufrFile, CloseBufrFile, &
       InitBufrMsg, DeleteBufrMsg, &
       AddBufrDescriptor, fill_one_element, fill_one_string_element, &
       FillBufrMsgSections, set_fill_index_to_start_subset, &
       preload_BUFR_tables, SetSomeBufrLibProperties, &
       Define_RDB_Key, Pack_RDB_Key_In_Section2, EncodeBufrMsg, &
       GetBufrMsgSizeWords, GetBufrMsgSizeBytes, WriteBufrMsg
  use bufr_ee_code_tables, only: BCODE_SATID, BCODE_INSTRUMENT, &
       BCODE_CHANNEL_MIE, BCODE_CHANNEL_RAY
  use L2BC_DataStructure, only: L2BC_HDR_DataType, L2BC_BRC_DataType, &
       Init_L2BC_HDR_DataStructure, Init_L2BC_BRC_DataStructure, &
       Delete_L2BC_BRC_DataStructure, Delete_L2BC_HDR_DataStructure
  use L2B_Parameters, only: Obs_Type_clear_returns, Obs_Type_cloudy_returns, &
       Obs_Type_undefined
  use ReadL2BCdata, only: InitReadL2BCfileModule, ReadL2BCfile
  USE L2BC_SPH, only:Get_NumMieWindResults, Get_NumRayleighWindResults, &
       Get_NumMieProfiles, Get_NumRayleighProfiles
  use l2b_proc_settings, only: Get_JobOrderName_from_CmdLine
  USE JobOrder_DataStructure, only: JobOrderData_type, Print_JobOrderData, &
       Init_JobOrderData, Delete_JobOrderData, jo_get_input_path_and_filename
  USE ReadJobOrderData, only: ReadJobOrderFile


  use EE_CFI_Datatypes, only: IntAus, IntAul, &
       Get_Date_from_DateTime, Get_Time_from_DateTime, DateTimeType, &
       get_time_difference, & ! IntAuc, IntAs, GetIntAus
       IntAuc_to_FAdoxy, IntAl_to_FAdoxy, IntAul_to_FAdoxy, &
       IntAs_to_FAdoxy, IntAus_to_FAdoxy, &
       missing_indicator_FAdoxy
  
  use DateTimeMod,  only: date_type, time_type!, string2date 
  !use StringTools, only: Split_path_and_filename
  use ErrorHandler, only: no_error, error_cmdline_options, &
       error_reading_file, error_programming, error_writing_file
  use logging, only: program_abort, logmsg, log_error, log_info, log_warn, &
       log_progress, Init_Logging, start_buffering_logmsgs, &
       stop_buffering_logmsgs
  use Compiler_Features, only: iargc_aeolus,getarg_aeolus
!  use Logging, only: Init_Logging
  use Numerics, only : r8_, missing_indicator_real_r8, &
                       i4_
  use aeolusconstants, only: N_range_gates, software_TaskName_L2B_EE2BUFR
  USE StringTools, only: Join_path_and_filename, Split_path_and_filename
  USE LunManager, only: get_lun, free_lun
  !  #]
  !  #[ variables and parameters
  implicit none

  ! constants
  integer, parameter :: BEDITION              =   4
  integer, parameter :: BTABLE_MASTER         =   0
  integer, parameter :: BTABLE_MASTER_VERSION =  15
  ! use a different version here to be able to use 
  ! different local BUFR table files for L1B and L2B templates
  integer, parameter :: BTABLE_LOCAL_VERSION  =   2
  integer, parameter :: BCODE_CENTRE      =   98 ! ECMWF
  integer, parameter :: BCODE_SUBCENTRE   =    0 ! L2B processing facility = ? 
  integer, parameter :: BOBSTYPE          =    3 ! sounding
  integer, parameter :: BSUBTYPE_L2B      =  253 ! L2B
  integer, parameter :: BCOMPRESSION_FLAG =   64 ! 64=compression/0=no compr.

  ! needed for estimating memory buffer size
  integer :: bufrheadersize, headersize, profilesize, windsize
  integer :: msgsize_bits, msgsize_bytes, msgsize_words

  ! needed for filling sec2/key array
  integer, parameter :: RDBTYPE      =    2 ! sounding
  logical, parameter :: use_section2 = .true.

  ! variables
  Type(BufrFileType)    :: BufrFile
  Type(BufrMessageType) :: BufrMsg
  integer               :: error_flag
  integer               :: num_winds, num_profiles
  real(r8_)             :: key_lat_min, key_lat_max, key_lon_min, key_lon_max
  integer               :: num_defined_descr, num_descriptors
  real(r8_)             :: val

  ! NOTE that the BUXDES routine requires the expected number of
  ! expanded descriptors as input, so I added it to the interface
  ! (even though it does not seem to do anything right now)
  integer :: exp_num_of_exp_descr

  character(len=256)    :: path_and_filename_L2B, path_and_filename_BUFR
  character(len=256)    :: path_and_filename_JobOrder, l2b_file_path
  character(len=256)    :: l2b_file_bare_name, bufr_file_bare_name
  character(len=4)      :: extension
  character(len=2)      :: L2BC_Key
  integer(IntAus) :: tmp_IntAus
  integer(IntAul) :: tmp_IntAul
  integer :: NumMieWindResults, NumRayleighWindResults
  integer :: NumMieProfiles, NumRayleighProfiles
  integer :: iprofile, iwind

  !logical, parameter :: Verbose = .true. ! for debugging only
  logical, parameter :: Verbose = .false.
  integer :: TaskNumber

  TYPE(JobOrderData_type) :: JobOrderData
  TYPE(L2BC_HDR_DataType) :: L2B_Headers
  TYPE(L2BC_BRC_DataType) :: L2B

  ! variables needed for bufr encoding/decoding
  integer :: ibin, nsubset, isubset

  ! ECMWF specific key array, needed for filling sec2
  integer, dimension(jkey) :: key

  ! date time variables
  Type(date_type) :: date
  Type(time_type) :: time
  TYPE(DateTimeType) :: Reference_DateTime

  !  #]
  !  #[ Commandline and joborder handling

  ! tell the logging module to store all logging output, untill 
  ! we have loaded the JobOrder, and know which log messages should
  ! be reported and which should not ...
  call start_buffering_logmsgs()

  call Get_JobOrderName_from_CmdLine(path_and_filename_JobOrder,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_cmdline_options,"L2B_ee2bufr")

  ! initialise the JobOrder datastructure
  call Init_JobOrderData(JobOrderData)

  ! load the JobOrder file and get task id number from TaskName
  call logmsg(log_info,"Reading Joborder file: "//&
       trim(path_and_filename_JobOrder))
  call ReadJobOrderFile(JobOrderData, path_and_filename_JobOrder,&
       software_TaskName_L2B_EE2BUFR, TaskNumber, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_reading_file,"ReadJobOrderFile")
  call logmsg(log_progress,"Joborder file: "//&
       trim(path_and_filename_JobOrder)//" loaded")

  call Init_Logging(JobOrderData%Global_Configuration%Stdout_Log_Level,&
                    JobOrderData%Global_Configuration%Stderr_Log_Level,&
                    error_flag)
  if (error_flag .ne. no_error)  &
       call program_abort(error_programming,"Init_Logging")

  ! REMARK: only after the above call to Init_Logging the settings 
  !         Stdout_Log_Level, Stderr_Log_Level from the JobOrder file
  !         have been activated.
  !         Therefore at this point we can release the buffered
  !         log messages.
  call stop_buffering_logmsgs()

  ! do a test print of these settings
  if (verbose) then
     call Print_JobOrderData(JobOrderData,TaskNumber,&
          "JobOrderData",error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_programming,"Print_JobOrderData")       
  end if
  !  #]
  !  #[ load the L2B file headers
  call jo_get_input_path_and_filename(JobOrderData, input=1, &
          filename=l2b_file_bare_name,path=l2b_file_path,error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"jo_get_input_path_and_filename")

  !print *,JobOrderData%Proc_Instructions(TaskNumber)
  path_and_filename_L2B = trim(l2b_file_path)//"/"//trim(l2b_file_bare_name)
  
  if (verbose) then
     print *,"debug: l2b_file_path = "//trim(l2b_file_path)
     print *,"debug: l2b_file_bare_name = "//trim(l2b_file_bare_name)
  end if

  L2BC_Key(:) = ' '
  if (len_trim(l2b_file_bare_name) .ge. 18) &
       L2BC_Key = l2b_file_bare_name(17:18)

  if (Verbose) then
     print *,"L2BC_Key = ",L2BC_Key
  end if

  select case(L2BC_Key)
  case("2B")
     continue ! all seems fine
  case("2C")
     call logmsg(log_warn,"This conversion tool will ignore all L2C "//&
          "datasets, and only convert L2B information to BUFR")
  case default
     call logmsg(log_error,"ERROR in L2B_ee2bufr: inputfile name not "//&
          "recognised could not extract 2B/2C string from it....")
     call program_abort(error_reading_file,"L2B_ee2bufr")
  end select

  ! extra sanity check
  if (len_trim(l2b_file_bare_name) .gt. 3) then
     extension = l2b_file_bare_name(len_trim(l2b_file_bare_name)-3:&
                                    len_trim(l2b_file_bare_name)   )
     IF ((extension .eq. ".DBL") .or. (extension .eq. ".HDR")) THEN
        call logmsg(log_error,"ERROR in L2B_ee2bufr: could not load file. "//&
             "Filename seems to end with an extension: "//extension//&
             " for file: "//trim(l2b_file_bare_name)//&
             " but this tool requires the filename to be specified "//&
             "without extension .....")
        call program_abort(error_reading_file,"L2B_ee2bufr")
     END IF
  else
     call logmsg(log_error,"ERROR in L2BC_ee2bufr: could not load file; "//&
          "filename seems too short: "//trim(l2b_file_bare_name))
     call program_abort(error_reading_file,"L2B_ee2bufr")
  end if

  ! initialise the module and the datastructure
  call Init_L2BC_HDR_DataStructure(L2B_Headers, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L2BC_HDR_DataStructure")

  call InitReadL2BCfileModule(error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadL2BCfileModule")

  ! read the headers only to retrieve the nr of winds and profiles in this file
  call ReadL2BCfile(L2B_Headers, path_and_filename_L2B, error_flag, &
                    ReadHeaders=.true.)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"ReadL2BCfile")

  call Get_NumMieWindResults(L2B_Headers%SPH, tmp_IntAul, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Get_NumMieWindResults")
  NumMieWindResults = int(tmp_IntAul)
  
  call Get_NumRayleighWindResults(L2B_Headers%SPH,tmp_IntAul,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Get_NumRayleighWindResults")
  NumRayleighWindResults = int(tmp_IntAul)
  
  call Get_NumMieProfiles(L2B_Headers%SPH, tmp_IntAus, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Get_NumMieProfiles")
  NumMieProfiles = int(tmp_IntAus)
  
  call Get_NumRayleighProfiles(L2B_Headers%SPH, tmp_IntAus, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Get_NumRayleighProfiles")
  NumRayleighProfiles = int(tmp_IntAus)
  
  if (Verbose) then
     print *,"debug: NumMieWindResults      = ", NumMieWindResults
     print *,"debug: NumRayleighWindResults = ", NumRayleighWindResults
     print *,"debug: NumMieProfiles         = ", NumMieProfiles
     print *,"debug: NumRayleighProfiles    = ", NumRayleighProfiles
  end if

  !  #]
  !  #[ Init the BUFR handling and open the BUFR output file
  if (verbose) then
     call InitBufrWrapperModule(debug_in=.true.) ! switch on debugging output
  else
     call InitBufrWrapperModule(debug_in=.false.) ! switch off debugging output
  end if

  bufr_file_bare_name = l2b_file_bare_name
  bufr_file_bare_name(13:13) = 'B'
  path_and_filename_BUFR = &
       trim(l2b_file_path)//trim(bufr_file_bare_name)//".BUFR"
  if (verbose) then
     print *,"debug: path_and_filename_BUFR = ",trim(path_and_filename_BUFR)
  end if
  
  call InitBufrFile(BufrFile,error_flag,path_and_filename_BUFR,&
                    mode=mode_write)
  if (error_flag .ne. no_error) call program_abort(error_flag,"InitBufrFile")

  call OpenBufrFile(BufrFile,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"OpenBufrFile")

  !  #]
  !  #[ allocate and init memory needed for this BUFR msg

  ! assume we will use just 1 subset and delayed replication
  nsubset = 1

  ! estimate needed memory buffer size in bits
  bufrheadersize = 20000*8 ! just a silly guess
  headersize = 10 + & ! sat_id
               11 + & ! instr_id
               8  + & ! orig_center
               8  + & ! orig_subcenter
               12 + & ! year
               4  + & ! month
               6  + & ! day
               5  + & ! hour 
               6  + & ! minute
               26 + & ! seconds
               80*8   ! prod_name

  windsize =   20 + & ! wind_id
               2  + & ! channel
               5  + & ! bin
               25*3 + & ! lat
               26*3 + & ! lon
               26*3 + & ! alt
               16   + & ! azi
               15*3 + & ! elev
               18*3 + & ! satrange
               13*3 + & ! dt
               4  + & ! binclass
               15 + & ! HLOS_vel_error
               16 + & ! HLOS_vel
               16 + & ! validity
               26 + & ! int_length
               18 + & ! dhlos_dP
               18 + & ! dhlos_dT
               19 + & ! dhlos_drho
               21 + & ! P
               15 + & ! T
               20     ! rho

  profilesize = 2 + & ! channel
                4 + & ! binclass
                5 + & ! num_winds
                20*24 ! 24 repeats for wind_id

  msgsize_bits  = bufrheadersize + headersize + &
                  (NumMieWindResults+NumRayleighWindResults)*windsize + &
                  (NumMieProfiles+NumRayleighProfiles)*profilesize
  msgsize_bytes = 1+msgsize_bits/8
  msgsize_words = 1+msgsize_bytes/4

  if (verbose) then
     print *,"debug: msgsize_bits  = ", msgsize_bits
     print *,"debug: msgsize_bytes = ", msgsize_bytes
     print *,"debug: msgsize_words = ", msgsize_words
  end if

  ! allocate the needed memory to store the encoded BUFR message
  call InitBufrMsg(BufrMsg,error_flag,&
                   MaxBufrMsgSizeWords=msgsize_words)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitBufrMsg")
  ! optional input: MaxBufrMsgSizeWords=25000 ! words
  ! default for this setting is: 1600000 words (6.1 MB)

  !  #]
  !  #[ define the descriptor list
  
  num_defined_descr = 0
  
  call define_descr_list_l2b_header(BufrMsg, num_descriptors, &
                                    error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"define_descr_list_l2b_header")

  num_defined_descr = num_defined_descr + num_descriptors
  if (verbose) then
     print *,BufrMsg%ktdlst(1:BufrMsg%ktdlst_size)
  end if
  
  num_winds = NumMieWindResults + NumRayleighWindResults
  call define_descr_list_l2b_wind(BufrMsg, num_winds,&
                                  num_descriptors, error_flag)
  
  num_defined_descr = num_defined_descr + num_descriptors
  if (verbose) then
     print *,BufrMsg%ktdlst(1:BufrMsg%ktdlst_size)
  end if

  num_profiles = NumMieProfiles + NumRayleighProfiles
  call define_descr_list_l2b_profile(BufrMsg, num_profiles,&
                                     num_descriptors, error_flag)
  
  num_defined_descr = num_defined_descr + num_descriptors
  if (verbose) then
     print *,BufrMsg%ktdlst(1:BufrMsg%ktdlst_size)
  end if

  exp_num_of_exp_descr = num_defined_descr
  !  #]
  !  #[ read all L2B data
  call Init_L2BC_BRC_DataStructure(L2B)

  ! read all datablocks
  call ReadL2BCfile(L2B_Headers, path_and_filename_L2B, error_flag, &
                    L2BC            = L2B,              &
                    L2C_flag        = .false.,          &
                    ReadAll         = .true.             )
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"ReadL2BCfile")

  ! fill the header
  if (verbose) then
     print *,"adding BUFR header: "
  end if
  !  #]
  !  #[ fill BUFR header sections and preload BUFR tables
  Reference_DateTime = L2B%Meas_PCD_ADS(1)%Start_of_Obs_DateTime
  date = Get_Date_from_DateTime(Reference_DateTime)
  time = Get_Time_from_DateTime(Reference_DateTime)
  
  call FillBufrMsgSections(BufrMsg, BEDITION,&
                           BCODE_CENTRE,&
                           BOBSTYPE,&
                           BSUBTYPE_L2B,&
                           BTABLE_LOCAL_VERSION,&
                           date%year,date%month,date%day,&
                           time%hour,time%minute,&
                           BTABLE_MASTER,&
                           BTABLE_MASTER_VERSION,&
                           BCODE_SUBCENTRE,&
                           nsubset,&
                           BCOMPRESSION_FLAG,&
                           error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"FillBufrMsgSections")

  call preload_BUFR_tables(BufrMsg, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"preload_BUFR_tables")
  !  #]
  !  #[ copy data to BUFR message

  ! set delayed replication factors
  BufrMsg%kdata(1) = int(num_winds,i4_)
  BufrMsg%kdata(2) = int(num_profiles,i4_)

  ! expand the descriptor list (defines BufrMsg%ktdexp_size as well)
  call ExpandDescriptorList(BufrMsg,exp_num_of_exp_descr,error_flag,&
                            PrintList=verbose)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"ExpandDescriptorList")

  ! check size of expanded list
  if (BufrMsg%ktdexp_size .ne. num_defined_descr) then
     print *,"ERROR: expected an expanded descriptor list size of: ",&
          num_defined_descr
     print *,"But the actual size seems to be: ",BufrMsg%ktdexp_size
     call program_abort(error_programming,"expanded descriptor check")
  end if

  !        !  #[ fill the values array with data

  print *,"num_winds    = ", num_winds
  print *,"num_profiles = ", num_profiles
  !print *,"BufrMsg%ktdexp = ", BufrMsg%ktdexp(1:20)
  
  ! set the index right to start filling this subset
  isubset = 1
  call set_fill_index_to_start_subset(BufrMsg,isubset,error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"fill_one_element")

  call bufr_fill_l2b_header(BufrMsg,date,time,l2b_file_bare_name,error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"bufr_fill_l2b_header")

  ! this replication factor determines the actual number
  ! of values to be stored for this particular subset
  ! Note that BufrMsg%kdata(...) must be updated as well in case the
  ! delayed replication differs for different subsets, but for now we
  ! onyl use a single subset, so this is (not yet) needed.
  val = num_winds
  call fill_one_element(BufrMsg, val, Ext_Delayed_Descr_Repl_Factor, &
                        "replication count", error_flag, &
                        int_encode=.true.)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"fill_one_element")

  miewindloop: do iwind = 1, NumMieWindResults
     call bufr_fill_l2b_mie_wind(BufrMsg,L2B,iwind,error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"bufr_fill_l2b_mie_wind")
  end do miewindloop
 
  rayleighwindloop: do iwind = 1, NumRayleighWindResults
     call bufr_fill_l2b_rayl_wind(BufrMsg,L2B,iwind,error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"bufr_fill_l2b_rayl_wind")
  end do rayleighwindloop

  ! this replication factor determines the actual number
  ! of values to be stored for this particular subset
  ! Note that BufrMsg%kdata(...) must be updated as well in case the
  ! delayed replication differs for different subsets, but for now we
  ! onyl use a single subset, so this is (not yet) needed.
  val = num_profiles
  call fill_one_element(BufrMsg, val, Ext_Delayed_Descr_Repl_Factor, &
                        "replication count", error_flag, &
                        int_encode=.true.)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"fill_one_element")

  mieprofileloop: do iprofile = 1, NumMieProfiles
    call bufr_fill_l2b_mie_profile(BufrMsg,L2B,iprofile,error_flag)
    if (error_flag .ne. no_error) &
         call program_abort(error_flag,"bufr_fill_l2b_mie_profile")
  end do mieprofileloop

  rayleighprofileloop: do iprofile = 1, NumRayleighProfiles
    call bufr_fill_l2b_rayl_profile(BufrMsg,L2B,iprofile,error_flag)
    if (error_flag .ne. no_error) &
         call program_abort(error_flag,"bufr_fill_l2b_rayl_profile")
  end do rayleighprofileloop
  !  #]
  !  #[ finish definition and encode and write BUFR msg
  ! set some bufr properties:
  call SetSomeBufrLibProperties(&
          PackOutofRangeAsMissing = .true.,  &
          RecalcPointers          = .false., &
          DontPackEcmwfRdbKey     = .false.   )
  
  ! section 2
  if (use_section2) then
     ! fill some dummy values for now
     key_lat_min = 50._r8_ ! 50 deg
     key_lat_max = 55._r8_ ! 55 deg
     key_lon_min = -5._r8_ ! -5 deg
     key_lon_max =  5._r8_ !  5 deg
     
     ! fill the 52 key elements
     call Define_RDB_Key(key, key_lat_min, key_lat_max, &
             key_lon_min, key_lon_max, RDBTYPE, BSUBTYPE_L2B, &
             date%year, date%month, date%day, &
             time%hour, time%minute, floor(time%second), &
             nsubset, BCODE_SATID, error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"Define_RDB_Key")
        
     ! pack RDB
     call Pack_RDB_Key_In_Section2(BufrMsg,key,error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"Pack_RDB_Key_In_Section2")
     
  end if
     
  ! 3.0 encode message
  call EncodeBufrMsg(BufrMsg, exp_num_of_exp_descr, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"EncodeBufrMsg")
  
  print *,"Size of encoded BUFR msg is: ",&
       GetBufrMsgSizeWords(BufrMsg)," words"
  print *,"Size of encoded BUFR msg is: ",&
       GetBufrMsgSizeBytes(BufrMsg)," bytes"

  ! write the BUFR msg to file, and cleanup the memory used by it
  print *,"writing BUFR msg"
  call WriteBufrMsg(BufrFile,BufrMsg,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"WriteBufrMsg")
  
  ! free the memory used by the encoded BUFR message
  call DeleteBufrMsg(BufrMsg,error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"DeleteBufrMsg")
  !  #]
  !  #[ Close BUFR file and append to LIST file
  call CloseBufrFile(BufrFile,error_flag)
  if (error_flag .ne. no_error) call program_abort(error_flag,"CloseBufrFile")
  
  call AppendToProductList(path_and_filename_JobOrder,&
                           trim(bufr_file_bare_name)//".BUFR",error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"AppendToProductList")
  
  !  #]
  !  #[ cleanup some more memory
  call Delete_JobOrderData(JobOrderData)

  ! deallocate the no longer needed L2BC data
  call Delete_L2BC_BRC_DataStructure(L2B)
  call Delete_L2BC_HDR_DataStructure(L2B_Headers)
  !  #]
  print *,"--- done ---"
  !  #[ Error handlers
  goto 101
!

!999 call logmsg(log_error,...)
!  call program_abort(error_programming,"L2BC_ee2bufr")

101 continue
  !  #]
  !-------------------
contains
  !-------------------
  subroutine define_descr_list_l2b_header(BufrMsg, num_defined_descr, &
                                          error_flag)
    !  #[ add header to template
    ! descriptor list will be modified after execution of this subroutine
    Type(BufrMessageType), intent(inout) :: BufrMsg
    integer,               intent(out)   :: num_defined_descr
    integer,               intent(out)   :: error_flag

    ! init
    error_flag        = no_error

    call AddBufrDescriptor(BufrMsg,ADM_L2B_HEADER,error_flag)
    if (error_flag .ne. no_error) return

    num_defined_descr = 11 ! after descriptor expansion !

  end subroutine define_descr_list_l2b_header
    !  #]
  subroutine define_descr_list_l2b_wind(BufrMsg, num_winds,&
                                        num_defined_descr, error_flag)
    !  #[ add wind fields to template
    ! descriptor list will be modified after execution of this subroutine
    Type(BufrMessageType), intent(inout) :: BufrMsg
    integer,               intent(in)    :: num_winds
    integer,               intent(out)   :: num_defined_descr
    integer,               intent(out)   :: error_flag

    ! local variable
    integer :: repl_code

    ! init
    error_flag        = no_error

    ! add delayed replication for the winds
    repl_code = get_replication_code(num_descriptors=1, num_repeats=0)
    !repl_code = get_replication_code(num_descriptors=1, num_repeats=0)
    call AddBufrDescriptor(BufrMsg,repl_code,error_flag)
    if (error_flag .ne. no_error) return

    ! add delayed replication placeholder
    call AddBufrDescriptor(BufrMsg,Ext_Delayed_Descr_Repl_Factor,error_flag)
    if (error_flag .ne. no_error) return

    ! add table D element that describes this section
    call AddBufrDescriptor(BufrMsg,ADM_L2B_WIND_INFO,error_flag)
    if (error_flag .ne. no_error) return

    num_defined_descr = 1+33*num_winds ! after descriptor expansion !

  end subroutine define_descr_list_l2b_wind
    !  #]
  subroutine define_descr_list_l2b_profile(BufrMsg, num_profiles,&
                                           num_defined_descr, error_flag)
    !  #[ add profile fields to template
    ! descriptor list will be modified after execution of this subroutine
    Type(BufrMessageType), intent(inout) :: BufrMsg
    integer,               intent(in)    :: num_profiles
    integer,               intent(out)   :: num_defined_descr
    integer,               intent(out)   :: error_flag

    ! local variable
    integer :: repl_code

    ! init
    error_flag        = no_error

    ! add delayed replication for the profiles
    repl_code = get_replication_code(num_descriptors=1, num_repeats=0)
    call AddBufrDescriptor(BufrMsg,repl_code,error_flag)
    if (error_flag .ne. no_error) return

    ! add delayed replication placeholder
    call AddBufrDescriptor(BufrMsg,Ext_Delayed_Descr_Repl_Factor,error_flag)
    if (error_flag .ne. no_error) return

    ! add table D element that describes this section
    call AddBufrDescriptor(BufrMsg,ADM_L2B_PROFILE_INFO,error_flag)
    if (error_flag .ne. no_error) return

    num_defined_descr = 1+27*num_profiles ! after descriptor expansion !

  end subroutine define_descr_list_l2b_profile
    !  #]
  !-------------------
  subroutine bufr_fill_l2b_header(BufrMsg,date,time,l2b_file_bare_name, &
                                  error_flag)
    !  #[
    Type(BufrMessageType), intent(inout) :: BufrMsg
    Type(date_type),       intent(in)    :: date
    Type(time_type),       intent(in)    :: time    
    character(len=256),    intent(in)    :: l2b_file_bare_name
    integer,               intent(out)   :: error_flag
    
    ! local variables
    real(r8_)             :: val

    ! init
    error_flag = no_error

    ! header template: 301192
    ! [48, 130, 97, 98, 2014, 3, 19, 14, 19, 05]
    
    val = BCODE_SATID
    call fill_one_element(BufrMsg, val, DD_satellite_identifier, &
                          "Satellite ID", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    val = BCODE_INSTRUMENT
    call fill_one_element(BufrMsg, val, DD_satellite_instruments, &
                          "Instrument ID", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    val = BCODE_CENTRE
    call fill_one_element(BufrMsg, val, DD_id_of_originating_center, &
                          "Originating Center", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    val = BCODE_SUBCENTRE
    call fill_one_element(BufrMsg, val, DD_id_of_originating_subcenter, &
                          "Originating Sub-Center", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    val = date%year
    call fill_one_element(BufrMsg, val, DD_year, &
                          "Reference year", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    val = date%month
    call fill_one_element(BufrMsg, val, DD_month, &
                          "Reference month", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    val = date%day
    call fill_one_element(BufrMsg, val, DD_day, &
                          "Reference day", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    val = time%hour
    call fill_one_element(BufrMsg, val, DD_hour, &
                          "Reference hour", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    val = time%minute
    call fill_one_element(BufrMsg, val, DD_minute, &
                          "Reference minute", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    val = time%second
    call fill_one_element(BufrMsg, val, DD_seconds_within_a_minute, &
                          "Reference second", error_flag)
    if (error_flag .ne. no_error) return
    
    call fill_one_string_element(BufrMsg, trim(l2b_file_bare_name), &
                                 ADM_product_name, &
                                 "L2B Product Name", error_flag)
    if (error_flag .ne. no_error) return
    
  end subroutine bufr_fill_l2b_header
  !  #]
  !-------------------
  subroutine bufr_fill_l2b_mie_wind(BufrMsg,L2B,iwind,error_flag)
    !  #[ fill Mie wind results
    ! values array will be modified after execution of this subroutine
    Type(BufrMessageType),   intent(inout) :: BufrMsg
    TYPE(L2BC_BRC_DataType), intent(in)    :: L2B
    integer,                 intent(in)    :: iwind
    integer,                 intent(out)   :: error_flag
    
    ! local variables
    real(r8_) :: val
    integer   :: obs_type

    !val = L2B%Mie_Wind_MDS(iwind)%
    !val = L2B%Mie_Wind_MDS(iwind)%WindResult%
    !val = L2B%Mie_Geoloc_ADS(iwind)%
    !val = L2B%Mie_Wind_PCD_ADS(iwind)%
    
    ! init
    error_flag        = no_error
    
    ! wind template: '301193',
    
    ! 48001 wind result id
    val = IntAul_to_FAdoxy(L2B%Mie_Wind_MDS(iwind)%wind_result_id)
    call fill_one_element(BufrMsg, val, ADM_L2B_WIND_ID, &
                          "wind id number", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    ! 17001 channel, # channel: Mie=0 or Rayleigh=1
    val = BCODE_CHANNEL_MIE
    call fill_one_element(BufrMsg, val, ADM_receiver_channel, &
                          "channel", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    ! 17003 bin,     # range bin number (1 is upper most bin)
    val = IntAuc_to_FAdoxy(L2B%Mie_Wind_MDS(iwind)%WindResult%which_range_bin)
    call fill_one_element(BufrMsg, val, ADM_height_bin_index, &
                          "which range bin", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    ! 5001 lat,     # Latitude Start
    val = IntAl_to_FAdoxy( &
             L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%Latitude_Start,&
             scale=1.e-6_r8_) ! convert microdeg to deg
    call fill_one_element(BufrMsg, val, DD_latitude_high_accuracy, &
                          "Latitude Start", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 5001 lat,     # Latitude Stop
    val = IntAl_to_FAdoxy( &
             L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%Latitude_Stop,&
             scale=1.e-6_r8_) ! convert microdeg to deg
    call fill_one_element(BufrMsg, val, DD_latitude_high_accuracy, &
                          "Latitude Stop", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 5001 lat,     # Latitude CoG
    val = IntAl_to_FAdoxy( &
             L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%Latitude_COG,&
             scale=1.e-6_r8_) ! convert microdeg to deg
    call fill_one_element(BufrMsg, val, DD_latitude_high_accuracy, &
                          "Latitude COG", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 6001 lon,     # Longitude Start
    val = IntAl_to_FAdoxy( &
             L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%Longitude_Start,&
             scale=1.e-6_r8_) ! convert microdeg to deg
    call fill_one_element(BufrMsg, val, DD_longitude_high_accuracy, &
                          "Longitude Start", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 6001 lon,     # Longitude Stop
    val = IntAl_to_FAdoxy( &
             L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%Longitude_Stop,&
             scale=1.e-6_r8_) ! convert microdeg to deg
    call fill_one_element(BufrMsg, val, DD_longitude_high_accuracy, &
                          "Longitude Stop", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 6001 lon,     # Longitude CoG
    val = IntAl_to_FAdoxy( &
             L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%Longitude_COG,&
             scale=1.e-6_r8_) ! convert microdeg to deg
    call fill_one_element(BufrMsg, val, DD_longitude_high_accuracy, &
                          "Longitude COG", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17010 alt,     # Altitude Bottom
    val = IntAl_to_FAdoxy( &
             L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%Altitude_Bottom)
    call fill_one_element(BufrMsg, val, ADM_height_bin_altitude, &
                          "Altitude Bottom", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17010 alt,     # Altitude Top
    val = IntAl_to_FAdoxy( &
             L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%Altitude_Top)
    call fill_one_element(BufrMsg, val, ADM_height_bin_altitude, &
                          "Altitude Top", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17010 alt,     # Altitude VCoG
    val = IntAl_to_FAdoxy( &
            L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%Altitude_VCOG)
    call fill_one_element(BufrMsg, val, ADM_height_bin_altitude, &
                          "Altitude VCOG", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 5021 azi,     # LOS_Azimuth
    val = L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%LOS_Azimuth
    call fill_one_element(BufrMsg, val, DD_bearing_or_azimuth, &
                          "LOS Azimuth", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 7021 elev,    # LOS_Elevation_of_Height_bin Bottom
    val = L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%LOS_Elevation_Bottom
    call fill_one_element(BufrMsg, val, DD_elevation, &
                          "LOS Elevation Bottom", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 7021 elev,    # LOS_Elevation_of_Height_bin Top
    val = L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%LOS_Elevation_Top
    call fill_one_element(BufrMsg, val, DD_elevation, &
                          "LOS Elevation Top", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 7021 elev,    # LOS_Elevation_of_Height_bin VCOG
    val = L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%LOS_Elevation_VCOG
    call fill_one_element(BufrMsg, val, DD_elevation, &
                          "LOS Elevation VCOG", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17228 satrange,# Satellite_Range_of_Height_Bin (at range bin bottom)
    val = IntAul_to_FAdoxy( &
            L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%SatRange_Bottom)
    call fill_one_element(BufrMsg, val, ADM_sat_range_of_height_bin, &
                          "ADM sat. range of height bin bottom", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17228 satrange,# Satellite_Range_of_Height_Bin (at range bin top)
    val = IntAul_to_FAdoxy( &
            L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%SatRange_Top)
    call fill_one_element(BufrMsg, val, ADM_sat_range_of_height_bin, &
                          "ADM sat. range of height bin top", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17228 satrange,# Satellite_Range_of_Height_Bin (at range bin vcog)
    val = IntAul_to_FAdoxy( &
            L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%SatRange_VCOG)
    call fill_one_element(BufrMsg, val, ADM_sat_range_of_height_bin, &
                          "ADM sat. range of height bin vcog", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 48002 dt,      # Timedelta_Start
    val = get_time_difference(Reference_DateTime,&
         L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%DateTime_Start)
    call fill_one_element(BufrMsg, val, ADM_DELTA_TIME, &
                          "DateTime Start", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 48002 dt,      # Timedelta_Stop
    val = get_time_difference(Reference_DateTime,&
         L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%DateTime_Stop)
    call fill_one_element(BufrMsg, val, ADM_DELTA_TIME, &
                          "DateTime Stop", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 48002 dt,      # Timedelta_CoG
    val = get_time_difference(Reference_DateTime,&
         L2B%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%DateTime_COG)
    !print *,"DEBUG: Mie ",L2B%Mie_Wind_MDS(iwind)%wind_result_id,&
    !     "DateTime_COG = ",val, " Mie_Wind_Velocity = ", &
    !     L2B%Mie_Wind_MDS(iwind)%WindResult%Mie_Wind_Velocity*1.e-2_r8_ 
    call fill_one_element(BufrMsg, val, ADM_DELTA_TIME, &
                          "DateTime COG", error_flag)
    if (error_flag .ne. no_error) return

    ! 17145 binclass,       # Observation_Type: Clear=0 or Cloud=1 or ...
    obs_type = L2B%Mie_Wind_MDS(iwind)%WindResult%observation_type
    select case(obs_type)
    case(Obs_Type_undefined)
       val = missing_indicator_FAdoxy
    case(Obs_Type_clear_returns) 
       val = 0
    case(Obs_Type_cloudy_returns)
       val = 1
    case default
       val = missing_indicator_FAdoxy
    end select
    
    call fill_one_element(BufrMsg, val, ADM_L2B_bin_classification_flag, &
                          "ADM L2B bin classification flag", error_flag,&
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    ! 17063 HLOS_vel_error, # Hlos_Error_Estimate
    val =  L2B%Mie_Wind_PCD_ADS(iwind)%Mie_Wind_QC%Hlos_Error_Estimate
    call fill_one_element(BufrMsg, val, ADM_los_velocity_error, &
                          "Hlos Error Estimate", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17062 HLOS_vel,       # HLOS Wind_Velocity
    val = IntAs_to_FAdoxy( &
            L2B%Mie_Wind_MDS(iwind)%WindResult%Mie_Wind_Velocity,&
            scale=1.e-2_r8_) ! convert cm/s to m/s
    call fill_one_element(BufrMsg, val, ADM_los_velocity, &
                          "Mie Wind Velocity", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17124 validity,       # Validity_Flag: valid=0, invalid=1
    val = 1
    if (L2B%Mie_Wind_MDS(iwind)%WindResult%Validity_Flag) val = 0
    call fill_one_element(BufrMsg, val, ADM_wind_validity_code, &
                          "Validity Flag", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17042 int_length,     # Integration_Length
    val = IntAul_to_FAdoxy( &
            L2B%Mie_Wind_MDS(iwind)%WindResult%Integration_Length)
    call fill_one_element(BufrMsg, val, ADM_bin_integration_length, &
                          "Integration Length", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17130 dhlos_dP,       # Rayleigh_Wind_to_Pressure
    ! not available for Mie
    val =  missing_indicator_real_r8
    call fill_one_element(BufrMsg, val, ADM_deriv_wind_to_pressure, &
                          "ADM deriv wind to pressure", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17131 dhlos_dT,       # Rayleigh_Wind_to_Temperature
    ! not available for Mie
    val =  missing_indicator_real_r8
    call fill_one_element(BufrMsg, val, ADM_deriv_wind_to_temperature, &
                          "ADM deriv wind to temperature", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17132 dhlos_drho,     # Rayleigh_Wind_to_Backscatter_ratio
    ! not available for Mie
    val =  missing_indicator_real_r8
    call fill_one_element(BufrMsg, val, ADM_deriv_wind_to_backscatter, &
                          "ADM deriv wind to backscatter", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 7004 P,       # Reference_Pressure
    ! not available for Mie
    val =  missing_indicator_real_r8
    call fill_one_element(BufrMsg, val, DD_pressure, &
                          "Reference Pressure", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 12001 T,       # Reference_Temperature
    ! not available for Mie
    val =  missing_indicator_real_r8
    call fill_one_element(BufrMsg, val, DD_temperature, &
                          "Reference Temperature", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17020 rho,     # Reference_Backscatter_Ratio
    val =  L2B%Mie_Wind_PCD_ADS(iwind)%Mie_Wind_QC%Scattering_Ratio
    call fill_one_element(BufrMsg, val, ADM_backscatter_high_accuracy, &
                          "Backscatter Ratio", error_flag)
    if (error_flag .ne. no_error) return
    
  end subroutine bufr_fill_l2b_mie_wind
     !  #]
  subroutine bufr_fill_l2b_rayl_wind(BufrMsg,L2B,iwind,error_flag)

    !  #[ fill Rayleigh wind results
    ! values array will be modified after execution of this subroutine
    Type(BufrMessageType),   intent(inout) :: BufrMsg
    TYPE(L2BC_BRC_DataType), intent(in)    :: L2B
    integer,                 intent(in)    :: iwind
    integer,                 intent(out)   :: error_flag
    
    ! local variables
    real(r8_) :: val
    integer   :: obs_type
    
    !val = L2B%Rayleigh_Wind_MDS(iwind)%
    !val = L2B%Rayleigh_Wind_MDS(iwind)%WindResult%
    !val = L2B%Rayleigh_Geoloc_ADS(iwind)%
    !val = L2B%Rayleigh_Wind_PCD_ADS(iwind)%
    
    ! init
    error_flag        = no_error
    
    ! wind template: '301193',
    
    ! 48001 wind result id
    val = IntAul_to_FAdoxy(L2B%Rayleigh_Wind_MDS(iwind)%wind_result_id)
    call fill_one_element(BufrMsg, val, ADM_L2B_WIND_ID, &
                          "wind id number", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    ! 17001 channel, # channel: Mie=0 or Rayleigh=1
    val = BCODE_CHANNEL_RAY
    call fill_one_element(BufrMsg, val, ADM_receiver_channel, &
                          "channel", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    ! 17003 bin,     # range bin number (1 is upper most bin)
    val = IntAuc_to_FAdoxy( &
            L2B%Rayleigh_Wind_MDS(iwind)%WindResult%which_range_bin)
    call fill_one_element(BufrMsg, val, ADM_height_bin_index, &
                          "which range bin", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    ! 5001 lat,     # Latitude Start
    val = IntAl_to_FAdoxy( &
         L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%Latitude_Start,&
         scale=1.e-6_r8_) ! convert microdeg to deg
    call fill_one_element(BufrMsg, val, DD_latitude_high_accuracy, &
                          "Latitude Start", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 5001 lat,     # Latitude Stop
    val = IntAl_to_FAdoxy( &
         L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%Latitude_Stop,&
         scale=1.e-6_r8_) ! convert microdeg to deg
    call fill_one_element(BufrMsg, val, DD_latitude_high_accuracy, &
                          "Latitude Stop", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 5001 lat,     # Latitude CoG
    val = IntAl_to_FAdoxy( &
         L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%Latitude_COG,&
         scale=1.e-6_r8_) ! convert microdeg to deg
    call fill_one_element(BufrMsg, val, DD_latitude_high_accuracy, &
                          "Latitude COG", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 6001 lon,     # Longitude Start
    val = IntAl_to_FAdoxy( &
         L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%Longitude_Start,&
         scale=1.e-6_r8_) ! convert microdeg to deg
    call fill_one_element(BufrMsg, val, DD_longitude_high_accuracy, &
                          "Longitude Start", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 6001 lon,     # Longitude Stop
    val = IntAl_to_FAdoxy( &
         L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%Longitude_Stop,&
         scale=1.e-6_r8_) ! convert microdeg to deg
    call fill_one_element(BufrMsg, val, DD_longitude_high_accuracy, &
                          "Longitude Stop", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 6001 lon,     # Longitude CoG
    val = IntAl_to_FAdoxy( &
         L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%Longitude_COG,&
         scale=1.e-6_r8_) ! convert microdeg to deg
    call fill_one_element(BufrMsg, val, DD_longitude_high_accuracy, &
                          "Longitude COG", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17010 alt,     # Altitude Bottom
    val = IntAl_to_FAdoxy( &
         L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%Altitude_Bottom)
    call fill_one_element(BufrMsg, val, ADM_height_bin_altitude, &
                          "Altitude Bottom", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17010 alt,     # Altitude Top
    val = IntAl_to_FAdoxy( &
         L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%Altitude_Top)
    call fill_one_element(BufrMsg, val, ADM_height_bin_altitude, &
                          "Altitude Top", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17010 alt,     # Altitude VCoG
    val = IntAl_to_FAdoxy( &
         L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%Altitude_VCOG)
    call fill_one_element(BufrMsg, val, ADM_height_bin_altitude, &
                          "Altitude VCOG", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 5021 azi,     # LOS_Azimuth
    val = L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%LOS_Azimuth
    call fill_one_element(BufrMsg, val, DD_bearing_or_azimuth, &
                          "LOS Azimuth", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 7021 elev,    # LOS_Elevation_of_Height_bin Bottom
    val = L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%&
              LOS_Elevation_Bottom
    call fill_one_element(BufrMsg, val, DD_elevation, &
                          "LOS Elevation Bottom", error_flag)
    if (error_flag .ne. no_error) return

    ! 7021 elev,    # LOS_Elevation_of_Height_bin Top
    val = L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%&
              LOS_Elevation_Top
    call fill_one_element(BufrMsg, val, DD_elevation, &
                          "LOS Elevation Top", error_flag)
    if (error_flag .ne. no_error) return

    ! 7021 elev,    # LOS_Elevation_of_Height_bin VCoG
    val = L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%&
              LOS_Elevation_VCOG
    call fill_one_element(BufrMsg, val, DD_elevation, &
                          "LOS Elevation VCOG", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17228 satrange,# Satellite_Range_of_Height_Bin (at range bin bottom)
    val = IntAul_to_FAdoxy( &
         L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%SatRange_Bottom)
    call fill_one_element(BufrMsg, val, ADM_sat_range_of_height_bin, &
                          "ADM sat. range of height bin bottom", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17228 satrange,# Satellite_Range_of_Height_Bin (at range bin top)
    val = IntAul_to_FAdoxy( &
         L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%SatRange_Top)
    call fill_one_element(BufrMsg, val, ADM_sat_range_of_height_bin, &
                          "ADM sat. range of height bin top", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17228 satrange,# Satellite_Range_of_Height_Bin (at range bin vcog)
    val = IntAul_to_FAdoxy( &
         L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%SatRange_VCOG)
    call fill_one_element(BufrMsg, val, ADM_sat_range_of_height_bin, &
                          "ADM sat. range of height bin vcog", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 48002 dt,      # Timedelta_Start
    val = get_time_difference(Reference_DateTime,&
         L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%DateTime_Start)
    call fill_one_element(BufrMsg, val, ADM_DELTA_TIME, &
                          "DateTime Start", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 48002 dt,      # Timedelta_Stop
    val = get_time_difference(Reference_DateTime,&
         L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%DateTime_Stop)
    call fill_one_element(BufrMsg, val, ADM_DELTA_TIME, &
                          "DateTime Stop", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 48002 dt,      # Timedelta_CoG
    val = get_time_difference(Reference_DateTime,&
         L2B%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%DateTime_COG)
    !print *,"DEBUG: Rayleigh ",L2B%Rayleigh_Wind_MDS(iwind)%wind_result_id,&
    !     "DateTime_COG = ",val, "Rayleigh_Wind_Velocity = ", &
    !     L2B%Rayleigh_Wind_MDS(iwind)%WindResult%&
    !         Rayleigh_Wind_Velocity*1.e-2_r8_
    call fill_one_element(BufrMsg, val, ADM_DELTA_TIME, &
                          "DateTime COG", error_flag)
    if (error_flag .ne. no_error) return

    ! 17145 binclass,       # Observation_Type: Clear=0 or Cloud=1 or ...
    obs_type = L2B%Rayleigh_Wind_MDS(iwind)%WindResult%observation_type
    select case(obs_type)
    case(Obs_Type_undefined)
       val = missing_indicator_FAdoxy
    case(Obs_Type_clear_returns) 
       val = 0
    case(Obs_Type_cloudy_returns)
       val = 1
    case default
       val = missing_indicator_FAdoxy
    end select
    
    call fill_one_element(BufrMsg, val, ADM_L2B_bin_classification_flag, &
                          "ADM L2B bin classification flag", error_flag,&
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    ! 17063 HLOS_vel_error, # Hlos_Error_Estimate
    val = L2B%Rayleigh_Wind_PCD_ADS(iwind)%Rayleigh_Wind_QC%Hlos_Error_Estimate
    call fill_one_element(BufrMsg, val, ADM_los_velocity_error, &
                          "Hlos Error Estimate", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17062 HLOS_vel,       # HLOS Wind_Velocity
    val = IntAs_to_FAdoxy( &
            L2B%Rayleigh_Wind_MDS(iwind)%WindResult%Rayleigh_Wind_Velocity,&
            scale=1.e-2_r8_) ! convert cm/s to m/s
    call fill_one_element(BufrMsg, val, ADM_los_velocity, &
                          "Rayleigh Wind Velocity", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17124 validity,       # Validity_Flag: valid=0, invalid=1
    val = 1
    if (L2B%Rayleigh_Wind_MDS(iwind)%WindResult%Validity_Flag) val = 0
    call fill_one_element(BufrMsg, val, ADM_wind_validity_code, &
                          "Validity Flag", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17042 int_length,     # Integration_Length
    val = IntAul_to_FAdoxy( &
            L2B%Rayleigh_Wind_MDS(iwind)%WindResult%Integration_Length)
    call fill_one_element(BufrMsg, val, ADM_bin_integration_length, &
                          "Integration Length", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17130 dhlos_dP,       # Rayleigh_Wind_to_Pressure
    val = IntAs_to_FAdoxy( &
            L2B%Rayleigh_Wind_MDS(iwind)%WindResult%Rayleigh_Wind_to_Pressure,&
            scale=1.e-6_r8_) ! convert [10^-6 m/s/Pa] to [m/s/Pa]
    call fill_one_element(BufrMsg, val, ADM_deriv_wind_to_pressure, &
                          "ADM deriv wind to pressure", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17131 dhlos_dT,       # Rayleigh_Wind_to_Temperature
    val = IntAs_to_FAdoxy( &
         L2B%Rayleigh_Wind_MDS(iwind)%WindResult%Rayleigh_Wind_to_Temperature, &
         scale=1.e-2_r8_) ! convert [cm/s/K] to m/s/K
    call fill_one_element(BufrMsg, val, ADM_deriv_wind_to_temperature, &
                          "ADM deriv wind to temperature", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17132 dhlos_drho,     # Rayleigh_Wind_to_Backscatter_ratio
    val = IntAs_to_FAdoxy( L2B%Rayleigh_Wind_MDS(iwind)%WindResult%&
                           Rayleigh_Wind_to_Backscat_Ratio, &
                           scale=1.e-2_r8_) ! convert [cm/s] to m/s
    call fill_one_element(BufrMsg, val, ADM_deriv_wind_to_backscatter, &
                          "ADM deriv wind to backscatter", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 7004 P,       # Reference_Pressure
    val = IntAul_to_FAdoxy( &
             L2B%Rayleigh_Wind_MDS(iwind)%WindResult%Reference_Pressure)
    call fill_one_element(BufrMsg, val, DD_pressure, &
                          "Reference Pressure", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 12001 T,       # Reference_Temperature
    val = IntAus_to_FAdoxy( &
         L2B%Rayleigh_Wind_MDS(iwind)%WindResult%Reference_Temperature, &
         scale=1.e-2_r8_) ! convert [10^-2 K] to [K]
    call fill_one_element(BufrMsg, val, DD_temperature, &
                          "Reference Temperature", error_flag)
    if (error_flag .ne. no_error) return
    
    ! 17020 rho,     # Reference_Backscatter_Ratio
    val = IntAul_to_FAdoxy( &
         L2B%Rayleigh_Wind_MDS(iwind)%WindResult%Reference_Backscatter_Ratio,&
         scale=1.e-6_r8_) ! convert [10^-6] to [1]
    call fill_one_element(BufrMsg, val, ADM_backscatter_high_accuracy, &
                          "Reference Backscatter Ratio", error_flag)
    if (error_flag .ne. no_error) return
    
  end subroutine bufr_fill_l2b_rayl_wind
     !  #]
  !-------------------
  subroutine bufr_fill_l2b_mie_profile(BufrMsg,L2B,iprofile,error_flag)
    !  #[
    ! values array will be modified after execution of this subroutine
    Type(BufrMessageType),   intent(inout) :: BufrMsg
    TYPE(L2BC_BRC_DataType), intent(in)    :: L2B
    integer,                 intent(in)    :: iprofile
    integer,                 intent(out)   :: error_flag
    
    ! local variables
    real(r8_) :: val
    integer   :: obs_type
    
    !val = L2B%Mie_Wind_Profile_MDS(iprofile)%

    error_flag = no_error

    ! profile template: 301194

    ! 17001 channel, # channel: Mie=0 or Rayleigh=1
    val = BCODE_CHANNEL_MIE
    call fill_one_element(BufrMsg, val, ADM_receiver_channel, &
                          "channel", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return

    ! 17145 binclass,       # Observation_Type: Clear=0 or Cloud=1 or ...
    obs_type = L2B%Mie_Wind_Profile_MDS(iprofile)%L2B_Wind_Profile%Obs_Type
    select case(obs_type)
    case(Obs_Type_undefined)
       val = missing_indicator_FAdoxy
    case(Obs_Type_clear_returns) 
       val = 0
    case(Obs_Type_cloudy_returns)
       val = 1
    case default
       val = missing_indicator_FAdoxy
    end select
    
    call fill_one_element(BufrMsg, val, ADM_L2B_bin_classification_flag, &
                          "ADM L2B bin classification flag", error_flag,&
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    ! 48003 number of winds in profile
    val = IntAuc_to_FAdoxy( L2B%Mie_Wind_Profile_MDS(iprofile)%&
                                L2B_Wind_Profile%num_winds_in_profile)
    call fill_one_element(BufrMsg, val, ADM_NUM_L2B_WINDS, &
                          "ADM num L2B winds in Profile", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return

    ! 101024 replicate 24 times
    ! 24x 48001 wind id number

    do ibin = 1, N_range_gates ! 24
       val = IntAul_to_FAdoxy( L2B%Mie_Wind_Profile_MDS(iprofile)%&
                                   L2B_Wind_Profile%wind_result_id_number(ibin))
       call fill_one_element(BufrMsg, val, ADM_L2B_WIND_ID, &
                             "wind id number", error_flag, &
                             int_encode=.true.)
       if (error_flag .ne. no_error) return
    end do

    !print *,"DEBUG: Mie ",iprofile,":",&
    !     L2B%Mie_Wind_Profile_MDS(iprofile)%&
    !     L2B_Wind_Profile%num_winds_in_profile," ==> ",&
    !     L2B%Mie_Wind_Profile_MDS(iprofile)%&
    !     L2B_Wind_Profile%wind_result_id_number(:)

  end subroutine bufr_fill_l2b_mie_profile
    !  #]
  subroutine bufr_fill_l2b_rayl_profile(BufrMsg,L2B,iprofile,error_flag)
    !  #[
    ! values array will be modified after execution of this subroutine
    Type(BufrMessageType),   intent(inout) :: BufrMsg
    TYPE(L2BC_BRC_DataType), intent(in)    :: L2B
    integer,                 intent(in)    :: iprofile
    integer,                 intent(out)   :: error_flag
    
    ! local variables
    real(r8_) :: val
    integer   :: obs_type
    
    !val = L2B%Rayleigh_Wind_Profile_MDS(iprofile)%

    error_flag = no_error

    ! profile template: 301194

    ! 17001 channel, # channel: Mie=0 or Rayleigh=1
    val = BCODE_CHANNEL_RAY
    call fill_one_element(BufrMsg, val, ADM_receiver_channel, &
                          "channel", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return

    ! 17145 binclass,       # Observation_Type: Clear=0 or Cloud=1 or ...
    obs_type = L2B%Rayleigh_Wind_Profile_MDS(iprofile)%L2B_Wind_Profile%Obs_Type
    select case(obs_type)
    case(Obs_Type_undefined)
       val = missing_indicator_FAdoxy
    case(Obs_Type_clear_returns) 
       val = 0
    case(Obs_Type_cloudy_returns)
       val = 1
    case default
       val = missing_indicator_FAdoxy
    end select
    
    call fill_one_element(BufrMsg, val, ADM_L2B_bin_classification_flag, &
                          "ADM L2B bin classification flag", error_flag,&
                          int_encode=.true.)
    if (error_flag .ne. no_error) return
    
    ! 48003 number of winds in profile
    val = IntAuc_to_FAdoxy(L2B%Rayleigh_Wind_Profile_MDS(iprofile)%&
                               L2B_Wind_Profile%num_winds_in_profile)
    call fill_one_element(BufrMsg, val, ADM_NUM_L2B_WINDS, &
                          "ADM num L2B winds in Profile", error_flag, &
                          int_encode=.true.)
    if (error_flag .ne. no_error) return

    ! 101024 replicate 24 times
    ! 24x 48001 wind id number

    do ibin = 1, N_range_gates ! 24
       val = IntAul_to_FAdoxy(L2B%Rayleigh_Wind_Profile_MDS(iprofile)%&
                                  L2B_Wind_Profile%wind_result_id_number(ibin))
       call fill_one_element(BufrMsg, val, ADM_L2B_WIND_ID, &
                             "wind id number", error_flag, &
                             int_encode=.true.)
       if (error_flag .ne. no_error) return
    end do

    !print *,"DEBUG: Rayleigh ",iprofile,":",&
    !     L2B%Rayleigh_Wind_Profile_MDS(iprofile)%&
    !     L2B_Wind_Profile%num_winds_in_profile," ==> ",&
    !     L2B%Rayleigh_Wind_Profile_MDS(iprofile)%&
    !     L2B_Wind_Profile%wind_result_id_number(:)

  end subroutine bufr_fill_l2b_rayl_profile
    !  #]
  !-------------------
  subroutine AppendToProductList(path_and_filename_JobOrder,&
                                 BufrFile, error_flag)
    !  #[

    ! append to the little Product List file, required by the 
    ! Thin Layer system:
    character(len=*), intent(in)  :: path_and_filename_JobOrder
    character(len=*), intent(in)  :: BufrFile
    integer,          intent(out) :: error_flag

    ! local variable
    integer            :: fileunit, l
    character(len=256) :: order_id, ProductListFileName
    character(len=256) :: filename_JobOrder
    character(len=256) :: pathname_JobOrder

    ! init
    error_flag = no_error

    call Split_path_and_filename(path_and_filename_JobOrder,&
                                 pathname_JobOrder,filename_JobOrder)

    ! expected format for filename_JobOrder is:
    ! JobOrder.<order_id>.xml
    ! so remove leading "JobOrder." and tailing ".xml"
    ! to get the <order_id> string.

    l = len_trim(filename_JobOrder)

    if (l .le. 13) then
       call logmsg(log_error,"could not extract <order_id> from "//&
            "filename_JobOrder in subroutine WriteProductListL2BC; reason: "//&
            "length filename_JobOrder is smaller than the expected minimum "//&
            "of 13 characters")
       error_flag = error_writing_file
       return
    end if
    if (filename_JobOrder(1:9) .ne. "JobOrder.") then
       call logmsg(log_error,"could not extract <order_id> from "//&
            "filename_JobOrder in subroutine AppendToProductList; reason: "//&
            "filename_JobOrder does not start with string 'JobOrder'")
       error_flag = error_writing_file
       return
    end if
    if (filename_JobOrder(l-3:l) .ne. ".xml") then 
       call logmsg(log_error,"could not extract <order_id> from "//&
            "filename_JobOrder in subroutine AppendToProductList; reason: "//&
            "filename_JobOrder does not have '.xml' extention")
       error_flag = error_writing_file
       return
    end if
    order_id = filename_JobOrder(10:l-4)
    !print *,"test: order_id = ",trim(order_id)
    
    ProductListFileName = &
         Join_path_and_filename(pathname_JobOrder,trim(order_id)//".LIST")
    !print *,"test: ProductListFileName = ",trim(ProductListFileName)

    fileunit = get_lun()
    open(unit=fileunit,file=ProductListFileName,status="unknown",&
         action="write",position="append",err=999)
    write(fileunit,"(a)",err=998) trim(BufrFile)
    close(fileunit)
    call free_lun(fileunit)

    return

998 call logmsg(log_error,"could not write ProductList: "//&
                          trim(ProductListFileName))
       error_flag = error_writing_file
       return

999 call logmsg(log_error,"could not open ProductList: "//&
                          trim(ProductListFileName))
       error_flag = error_writing_file
       return

     end subroutine AppendToProductList
    !  #]

  !-------------------
end program L2B_ee2bufr
