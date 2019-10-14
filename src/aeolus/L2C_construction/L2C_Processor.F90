program L2C_Processor
  !  #[ Documentation
  !     A L2C processor that reads an ODB-2 file (aeolus_l2c.odb in 
  !     the current directory) and a L2B product file
  !     adds empty L2C datasets to it, then fills the L2C structures
  !     with the ODB-2 content and writes it out 
  !     as a L2C product file
  !
  ! written by: J. de Kloe (KNMI)
  ! created:    21-Jan-2008
  !
  ! Modifications:
  !  12-Mar-2008 J. de Kloe    adapt to changed interface of DirectBinaryIO
  !  09-Jan-2009 D. Tan        update MPH/Product, 2B -> 2C
  !  13-Jan-2009 D. Tan        update SPH/Sph_Descriptor
  !  10-Aug-2010 B. Krzeminski copied from main directory
  !  11-Aug-2010 B. Krzeminski Added AppendL2C
  !  28-Mar-2011 J. de Kloe    adapt to changed datasetdescriptor interface
  !  12-Apr-2011 J. de Kloe    adapt to changed interface of Fill_FH_Items
  !  27-May-2011 J. de Kloe    remove unused N_Meas fields for the L2C datasets
  !  01-Sep-2011 J. de Kloe    adapted to interface changes
  !  13-Sep-2011 J. de Kloe    adapted to interface changes
  !  24-Nov-2011 J. de Kloe    adapted to interface changes
  !  15-Mar-2012 J. de Kloe    adapted dummy mode to new CM L2BC datastructure
  !  19-Apr-2012 J. de Kloe    adapt to changed L2BC_SPH definition
  !  04-May-2012 J. de Kloe    bugfix in optional arguments of ReadL2BCfile
  !  10-May-2012 J. de Kloe    adapt to changed interfaces
  !  17-May-2012 M. Rennie     make it a working L2C_Processor via interfacing 
  !                            to ODB-2 file
  !  31-May-2012 M. Rennie     put ODB-2 in wrapper module    
  !  14-Nov-2012 J. de Kloe    remove unused use imports
  !                            and make some integer conversions explicit
  !  06-Dec-2012 M. Rennie     Ensure that L2B file number is matched to value
  !                            in ODB and fill in some fields left empty
  !  27-Feb-2014 J. de Kloe    adapt to changes in DirectBinary module
  !  12-Mar-2014 M. Rennie     Fill in L2B_?_Obs_QC_Flags, so can tell
  !                            whether L2B ob was used in data assimilation
  !  13-May-2014 J. de Kloe    use  Ref_Doc_L2BC from aeolusconstants.F90
  !  03-Oct-2014 M. Rennie     Ensure that final_error is OK for IntAus
  !  04-Nov-2014 J. de Kloe    adapt to new baseline field in mph
  !  06-Nov-2014 M. Rennie     Put logging to WARNING level
  !  13-Nov-2014 M. Rennie     Default log mode for Dummy, some tidying
  !  25-Nov-2014 M. Rennie     Fill in SPH properly for L2C
  !  05-mar-2015 J. de Kloe    add a missing catch_error call
  !  03-Feb-2016 M. Rennie     Include checks on the time and distance
  !                            diff when filling L2C.  To help in cases
  !                            where wind id in aeolus_l2c.odb is not unique
  !  03-Mar-2016 M. Rennie     Pass ODB-2 filename as second argument
  !  11-Apr-2016 M. Rennie     Ensure can handle 9 digit retrtype@hdr and
  !                            use same baseline as input L2B file
  !  03-Jun-2016 J. de Kloe    capital P for all L2C_Processor occurrences
  !  06-Mar-2017 M. Rennie     A bit more log progress
  !  26-Apr-2017 M. Rennie     Fill in VecWind_MDS wind_result_id and 
  !                            Start_of_Obs_Datetime
  !
  !  #]
  !  #[ Modules used
  USE AeolusConstants, only: pi
  USE L2BC_DataStructure, only: L2BC_HDR_DataType, &
                                L2BC_BRC_DataType, &
                                Init_L2BC_HDR_DataStructure, &
                                Init_L2BC_BRC_DataStructure, &
                                Delete_L2BC_HDR_DataStructure, &
                                Delete_L2BC_BRC_DataStructure
  USE L2C_Mie_AssimPCD_ADS, only: Init_L2C_Mie_AssimPCD_ADS
  USE L2C_Rayleigh_AssimPCD_ADS, only: Init_L2C_Rayleigh_AssimPCD_ADS
  USE L2C_MieVec_MDS,      only: Init_L2C_MieVec_MDS
  USE L2C_RayleighVec_MDS, only: Init_L2C_RayleighVec_MDS
  USE L2BC_Sph, only: Fill_L2C_SPH_items
  !for testing only
  !USE L2BC_Sph, only: AsciiWrite_L2BC_SPH
  USE DataSetDescriptor, only: get_nr_of_dataset_records
  USE FixedHeader, only: file_type_L2C_N, Fill_FH_items, Print_FH
  USE MainProductHeader, only: Fill_MPH_items, Print_MPH
  USE ReadL2BCdata, only: InitReadL2BCfileModule, ReadL2BCfile
  USE WriteL2BCdata, only: InitWriteL2BCfileModule, WriteL2BCfile
  USE StringTools, only: Split_path_and_filename
  USE ErrorHandler, only: no_error, error_cmdline_options, &
                          error_allocate, error_writing_file, &
                          error_reading_file, error_no_data_selected
  USE Logging, only: logmsg, catch_error, program_abort, &
                     log_error, log_progress, Init_Logging, &
                     log_warn,log_info
  ! log_warn, log_info, log_debug


  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE EE_CFI_Datatypes, only: IntAs, IntAuc, IntAus, IntAl, IntAul, IntAd, &
                              DateTimeType, Convert_XML_to_Num_DateTime, &
                              Convert_KVT_to_Num_DateTime, maxval_IntAus, &
                              get_time_difference, SetDateTime
  USE DateTimeMod, only: date_type, time_type, convert_int_to_date, &
        convert_HHMMSS_to_time
  USE LatLon_Handling, only: get_distance, ensure_lon_range_180_180
  USE LunManager, only: get_lun, free_lun !, fileunit_stdout
  USE AeolusConstants, only: software_version, Ref_Doc_L2BC, &
                             Mie_Channel, Rayleigh_Channel ! N_range_gates, 
  USE Numerics, only: r8_
  USE L2B_parameters, only: Obs_Type_cloudy_returns, Obs_Type_clear_returns
                          ! not used: Obs_Type_undefined, 

  ! ODB-2 wrapper module
  USE odb2_module, only: ODB2_type,ODB2_read_setup, ODB2_read_row, &
                         ODB2_read_close 

  !  #]
  !  #[ variables
  implicit none
  integer             :: error_flag, nr_of_arguments
  integer             :: AllocStatus
  integer             :: Num_Mie_Winds
  integer             :: Num_Rayleigh_Winds
  integer             :: iwind
  integer(IntAul)     :: Num_Valid_Clear_Winds_L2C_Mie
  integer(IntAul)     :: Num_Valid_Clear_Winds_L2C_Ray
  integer(IntAul)     :: Num_Valid_Cloud_Winds_L2C_Mie
  integer(IntAul)     :: Num_Valid_Cloud_Winds_L2C_Ray
  integer(IntAul)     :: Num_Invalid_Clear_Winds_L2C_Mie
  integer(IntAul)     :: Num_Invalid_Clear_Winds_L2C_Ray
  integer(IntAul)     :: Num_Invalid_Cloud_Winds_L2C_Mie
  integer(IntAul)     :: Num_Invalid_Cloud_Winds_L2C_Ray

  character(len=256)  :: L2B_Path_and_FileName ! without extension
  character(len=256)  :: L2B_FileName          ! without extension
  character(len=256)  :: L2B_Path
  character(len=4)    :: extension
  character(len=6)    :: str_cntr
  character(len=256)  :: Dummy_L2C_Proc_Params_File
  character(len=256)  :: tmp_filename_L1B
  character(len=256)  :: tmp_filename_MET
  character(len=256)  :: tmp_filename_RBC
  character(len=256)  :: tmp_filename_CLM
  character(len=256)  :: tmp_filename_CAL
  character(len=256)  :: tmp_filename_L2B_PAR
  TYPE(L2BC_HDR_DataType) :: L2BC_Headers
  TYPE(L2BC_BRC_DataType) :: L2BC
  type(DateTimeType) :: DateTimeStart
  type(DateTimeType) :: DateTimeStop
  logical            :: SwitchProductError
  character(len=256) :: executable_name
  character(len=256) :: exe_path
  character(len=256) :: arg0
  logical            :: dummy_mode

  ! Variables related to time/distance comparison
  ! for matching L2B data with ODB-2 results
  TYPE(date_type)    :: date_odb
  TYPE(time_type)    :: time_odb
  TYPE(DateTimeType) :: datetime_odb, L2B_datetime
  real(r8_)          :: time_diff, distance, odb_lat, odb_lon
  real(r8_)          :: L2B_lat, L2B_lon
  real(r8_), parameter :: dist_thresh = 0.01_r8_ ! [km]
  real(r8_), parameter :: time_thresh = 1._r8_   ! [s]
  logical            :: odb_ob_found 
  integer            :: ct_not_found
  character(len=256) :: ODB_Path_and_FileName ! without extension
  character(len=256) :: ODB_FileName          ! without extension
  character(len=256) :: ODB_Path
 
  !-----------------------
  ! ODB-2 declarations
  !-----------------------
  TYPE(ODB2_type)    :: ODB_settings
  integer            :: odb_error  
  integer            :: iodb
  integer            :: obstype, new_retrtype, channel_type
  integer            :: file_number, wind_id_odb

  !  #]
  !  #[ program code

  !  #[ initialisations
  error_flag = no_error
  
  ! init the datastructure
  ! note: allocation is done inside ReadL2BCfile
  ! so no need to call Allocate_L2BC_BRC_DataStructure here
  call Init_L2BC_BRC_DataStructure(L2BC)

  call Init_L2BC_HDR_DataStructure(L2BC_Headers, error_flag)
  call catch_error(error_flag, "Init_L2BC_HDR_DataStructure")

  !  #]
  !  #[ commandline handling

  call getarg_aeolus(0,arg0)
  call Split_path_and_filename(arg0,exe_path,executable_name)

  ! read the filename without extension as 1st commandline parameter:
  nr_of_arguments = iargc_aeolus()
  dummy_mode = .false.
  IF (executable_name == "Dummy_L2C_Processor") THEN
     dummy_mode = .true.

     IF (nr_of_arguments /= 1) THEN
      call Print_Usage_Cmdl_Options
      call program_abort(error_cmdline_options, executable_name)
    END IF

    call getarg_aeolus(1,L2B_Path_and_FileName)
    call Split_path_and_filename(L2B_Path_and_FileName,L2B_Path,L2B_FileName)

    call logmsg(log_info,"L2B_Path_and_FileName = "//trim(L2B_Path_and_FileName))
    call logmsg(log_info,"L2B_Path              = "//trim(L2B_Path))
    call logmsg(log_info,"L2B_FileName          = "//trim(L2B_FileName))    

    !stick to defaults in dummy mode
    !call Init_Logging("INFO","NOOP",error_flag)
    !call catch_error(error_flag,"Init_Logging")

    call logmsg(log_progress,"Running L2C processor in Dummy mode")

  ELSE IF (executable_name == "L2C_Processor") THEN
    IF (nr_of_arguments /= 2) THEN
      call Print_Usage_Cmdl_Options
      call program_abort(error_cmdline_options, executable_name)
    END IF

    ! first argument is filename
    call getarg_aeolus(1,L2B_Path_and_FileName)
    call Split_path_and_filename(L2B_Path_and_FileName,L2B_Path,L2B_FileName)

    call logmsg(log_info,"L2B_Path_and_FileName = "//trim(L2B_Path_and_FileName))
    call logmsg(log_info,"L2B_Path              = "//trim(L2B_Path))
    call logmsg(log_info,"L2B_FileName          = "//trim(L2B_FileName))

    ! second argument is filename
    call getarg_aeolus(2,ODB_Path_and_FileName)
    call Split_path_and_filename(ODB_Path_and_FileName,ODB_Path,ODB_FileName)

    call logmsg(log_info,"ODB_Path_and_FileName = "//trim(ODB_Path_and_FileName))
    call logmsg(log_info,"ODB_Path              = "//trim(ODB_Path))
    call logmsg(log_info,"ODB_FileName          = "//trim(ODB_FileName))

    ! avoid lots of output in operational processor
    call Init_Logging("PROGRESS","NOOP",error_flag)
    !call Init_Logging("INFO","NOOP",error_flag)

    call catch_error(error_flag,"Init_Logging")

    call logmsg(log_progress,"Running L2C processor in operational mode")

  ELSE
    print *,"Please don't rename this tool, since it uses its name"
    print *,"to decide what it should do !"
    print *,"current name seems to be: ",trim(executable_name)
    print *,"allowed names are:"
    print *,"   Dummy_L2C_Processor"
    print *,"   L2C_Processor"
    call program_abort(error_cmdline_options,trim(arg0))
  END IF

  ! extra sanity checks
  extension = L2B_FileName(len_trim(L2B_FileName)-3:len_trim(L2B_FileName))
  IF ((extension .eq. ".DBL") .or. (extension .eq. ".HDR")) THEN
     print *,"ERROR in " // trim(executable_name) // ": could not load file"
     print *,"filename seems to end with an extension: "//extension
     print *,"file: "//trim(L2B_FileName)
     print *,"but this tool requires the filename to be specified"
     print *,"without extension ....."
     call Print_Usage_Cmdl_Options
     call program_abort(error_cmdline_options, executable_name)     
  END IF

  extension = ODB_FileName(len_trim(ODB_FileName)-3:len_trim(ODB_FileName))
  IF (extension .eq. ".odb") THEN
     print *,"ERROR in " // trim(executable_name) // ": could not load file"
     print *,"filename seems to end with an extension: "//extension
     print *,"file: "//trim(ODB_FileName)
     print *,"but this tool requires the filename to be specified"
     print *,"without extension ....."
     call Print_Usage_Cmdl_Options
     call program_abort(error_cmdline_options, executable_name)
  END IF

  !  #] end of commandline handling
  !  #[ set-up ODB-2 reading

  !------------------------------------------
  ! ODB-2 read and put into profiles structure
  !------------------------------------------
  ODB_settings%filename=trim(ODB_FileName)
  call ODB2_read_setup(ODB_settings, odb_error)

  ! The expected order of columns in the odb:
  ! ------------------------------------------
  ! 1= lat@hdr, 2= lon@hdr, 3= retrtype@hdr, 4= hlos_ob_err@aeolus_l2c, 5= hlos_fg@aeolus_l2c, 
  ! 6= u_fg@aeolus_l2c, 7= u_fg_err@aeolus_l2c, 8= v_fg@aeolus_l2c,9= v_fg_err@aeolus_l2c,
  ! 10= hlos_fg_err@aeolus_l2c,11= hlos_an@aeolus_l2c, 12= hlos_an_err@aeolus_l2c, 
  ! 13= u_an@aeolus_l2c, 14= v_an@aeolus_l2c, 15 = final_obs_error@errstat, 16 = datum_status@body,
  ! 17=date@hdr, 18=time@hdr

  !  #] end set-up of ODB-2 reading
  !  #[ reading L2B file and add dummy L2C datasets

  call InitReadL2BCfileModule(error_flag=error_flag)
  call catch_error(error_flag, "InitReadL2BCfileModule")

  ! read the headers only, to retrieve the nr of BRC's in this file
  call ReadL2BCfile(L2BC_Headers, L2B_FileName, error_flag, &
                    ReadHeaders=.true.)
  call catch_error(error_flag, "ReadL2BCfile")

  call logmsg(log_progress,"Successfully read L2B file headers")

  ! read all L2B datablocks
  call ReadL2BCfile(L2BC_Headers, L2B_FileName, error_flag, L2BC, &
                    ReadMeasMap                = .true.,       &
                    ReadMieGrouping            = .true.,       &
                    ReadRayleighGrouping       = .true.,       &
                    ReadMieGeoloc              = .true.,       &
                    ReadRayleighGeoloc         = .true.,       &
                    ReadAMDPCD                 = .true.,       &
                    ReadMeasPCD                = .true.,       &
                    ReadMieWindPCD             = .true.,       &
                    ReadRayleighWindPCD        = .true.,       &
                    ReadMieWind                = .true.,       &
                    ReadRayleighWind           = .true.,       &
                    ReadMieWindProfile         = .true.,       &
                    ReadRayleighWindProfile    = .true.)
  call catch_error(error_flag, "ReadL2BCfile")

  call logmsg(log_progress,"Successfully read L2B datasets ")

  ! Set the number of winds
  Num_Mie_Winds      = size(L2BC%Mie_Wind_MDS)
  Num_Rayleigh_Winds = size(L2BC%Rayleigh_Wind_MDS)

  write(str_cntr,"(i6)",err=999) Num_Mie_Winds
  call logmsg(log_info,&
                 "Num_Mie_Winds = "//&
                 trim(adjustl(str_cntr))) 
  write(str_cntr,"(i6)",err=999) Num_Rayleigh_Winds
  call logmsg(log_info,&
                 "Num_Rayleigh_Winds = "//&
                 trim(adjustl(str_cntr)))

  allocate(L2BC%Mie_Assim_PCD_ADS(Num_Mie_Winds), &
           L2BC%Rayleigh_Assim_PCD_ADS(Num_Rayleigh_Winds), &
           L2BC%Mie_VecWind_MDS(Num_Mie_Winds), &
           L2BC%Rayleigh_VecWind_MDS(Num_Rayleigh_Winds), &
           STAT=AllocStatus)
  IF (AllocStatus .ne. 0) THEN
     call logmsg(log_error,"ERROR in " // trim(executable_name) // ": " //&
                 "allocation problem while allocating L2C datasets")
     call program_abort(error_allocate, executable_name)
  END IF

  ! initialise the L2C Mie datasets
  wind_loop1: DO iwind=1,Num_Mie_Winds
     !  #[ loop

     call Init_L2C_Mie_AssimPCD_ADS(L2BC%Mie_Assim_PCD_ADS(iwind))
     call Init_L2C_MieVec_MDS(L2BC%Mie_VecWind_MDS(iwind))

     !  #]
  END DO wind_loop1

  write(str_cntr,"(i6)",err=999) Num_Mie_Winds
  call logmsg(log_progress,&
              "Successfully added L2C Mie DSRs for all winds, count: "//&
               trim(adjustl(str_cntr)))


  ! initialise the L2C Rayleigh datasets
  wind_loop2: DO iwind=1,Num_Rayleigh_Winds
     !  #[ loop

     call Init_L2C_Rayleigh_AssimPCD_ADS(L2BC%Rayleigh_Assim_PCD_ADS(iwind))
     call Init_L2C_RayleighVec_MDS(L2BC%Rayleigh_VecWind_MDS(iwind))

     !  #]
  END DO wind_loop2

  write(str_cntr,"(i6)",err=999) Num_Rayleigh_Winds
  call logmsg(log_progress,&
              "Successfully added L2C Rayleigh DSRs for all winds, count: "//&
               trim(adjustl(str_cntr)))

  call logmsg(log_progress,"Successfully read L2B file: "//trim(L2B_FileName))

  !  #]
  !  #[ modify header fields to change them from L2B to L2C
  call logmsg(log_progress,"Filling L2C specific header fields")

  DateTimeStart = Convert_KVT_to_Num_DateTime(&
                     L2BC_Headers%MPH%Sensing_Start)
  DateTimeStop  = Convert_KVT_to_Num_DateTime(&
                     L2BC_Headers%MPH%Sensing_Stop)

! don't use this, it gives rounding differences for the Fixed Header fields!
!  DateTimeStart = Convert_XML_to_Num_DateTime(&
!                  L2BC_Headers%FH%Validity_Period%Validity_Start//".000000")
!  DateTimeStop  = Convert_XML_to_Num_DateTime(&
!                  L2BC_Headers%FH%Validity_Period%Validity_Stop//".000000")
  call Fill_FH_items(L2BC_Headers%FH, &
       file_description    = "Level 2C Product", &
       notes               = "L2C_Processor, version: "//&
       software_version, &
       file_class          = L2BC_Headers%FH%file_class, &
       file_type           = file_type_L2C_N, &
       ValidityPeriodStart = DateTimeStart, &
       ValidityPeriodStop  = DateTimeStop, &
       file_version        = 1, & ! this should always be 1 for us
       system              = L2BC_Headers%FH%Source%System, &
       creator             = "AE_L2B_L2C_WIND/IPF2C_L2B_L2C", &
       creator_version     = software_version, &
       StartStopConvention = .true.,&
       error_flag          = error_flag)
  call catch_error(error_flag, "Fill_FH_items")

  select case(trim(L2BC_Headers%MPH%Product_Err))
  case("1")
     SwitchProductError = .true.
  case("0")
     SwitchProductError = .false.
  case default
      call logmsg(log_error,"ERROR in " // trim(executable_name) // ": "//&
                  "Incorrect value for MPH KVT field: Product_Err = "//&
                  L2BC_Headers%MPH%Product_Err//&
                  " possible values are '0' or '1'")
      call program_abort(error_reading_file,"Fill_FH_items")
  end select

  ! Modify the Product name AE_cccc_ALD_U_N_2B -> AE_cccc_ALD_U_N_2C
  L2BC_Headers%MPH%Product(18:18)='C'

  ! Make sure the same baseline of the L2B is passed to L2C file

  call Fill_MPH_items(L2BC_Headers%MPH, &
       product           = L2BC_Headers%MPH%Product,&
       proc_stage        = L2BC_Headers%MPH%Proc_Stage, &
       ref_doc           = Ref_Doc_L2BC, &
       !ref_doc           = L2BC_Headers%MPH%Ref_Doc, &
       proc_center       = L2BC_Headers%MPH%Proc_Center, &
       software_version  = software_version, &
       baseline          = L2BC_Headers%MPH%Baseline, &
       product_err       = SwitchProductError, &
       tot_size          = 0_IntAd,& ! filled by WriteL2BCfile below
       sph_size          = 0_IntAl,& ! filled by WriteL2BCfile below
       num_DSD           = 0_IntAl,& ! filled by WriteL2BCfile below
       num_data_sets     = 0_IntAl,& ! filled by WriteL2BCfile below
       DateTimeStart     = DateTimeStart, &
       DateTimeStop      = DateTimeStop, &
       error_flag        = error_flag)
  call catch_error(error_flag, "Fill_MPH_items")

  ! Initialise values for the Sph_Descriptor
   Num_Valid_Clear_Winds_L2C_Mie = 0_IntAul
   Num_Valid_Clear_Winds_L2C_Ray = 0_IntAul
   Num_Valid_Cloud_Winds_L2C_Mie = 0_IntAul
   Num_Valid_Cloud_Winds_L2C_Ray = 0_IntAul
   Num_Invalid_Clear_Winds_L2C_Mie = 0_IntAul
   Num_Invalid_Clear_Winds_L2C_Ray = 0_IntAul
   Num_Invalid_Cloud_Winds_L2C_Mie = 0_IntAul
   Num_Invalid_Cloud_Winds_L2C_Ray = 0_IntAul

  ! handling of the extra DSD's is done in WriteL2BCfile below

  call logmsg(log_progress,"Succesfully filled L2C specific header fields")
  !  #]

  !----------------------------------- 
  ! Fill in the L2C product properly
  !-----------------------------------
  if (.not. dummy_mode) then

    call logmsg(log_progress, "Starting adding L2C data from ODB-2 file")

    ! initialise counters    
    iodb = 0
    ct_not_found = 0

    odb_loop: do
      !  #[ ODB loop

      !initialise
      odb_ob_found=.false.
      ! Read next row of ODB
      call ODB2_read_row(ODB_settings, odb_error)
 
      if ( odb_error /= 0) then
        call logmsg(log_warn,"Problem reading ODB-2 file. "// &
                    "Could be the last row (which is normal behaviour).")
        exit
      end if
      iodb=iodb + 1 ! count odb rows

      !print *, 'iodb',iodb
      !print *, 'retrtype@hdr',ODB_settings%one_row(3)
      ! Extract variables from hashed variable retrtype@hdr,
      ! in particular the wind_id
      obstype=INT(ODB_settings%one_row(3))/100000000
      new_retrtype=INT(ODB_settings%one_row(3)) - obstype*100000000
      channel_type=new_retrtype/10000000
      new_retrtype=new_retrtype - channel_type*10000000
      file_number=new_retrtype/100000
      wind_id_odb=new_retrtype - file_number*100000

      ! ODB Geolocation info
      odb_lat=ODB_settings%one_row(1)*(180.0_r8_/pi)  !degrees
      odb_lon=ODB_settings%one_row(2)*(180.0_r8_/pi)  !degrees -180->180 deg E   

      !ODB Time information
      date_odb=convert_int_to_date(INT(ODB_settings%one_row(17)))
      time_odb=convert_HHMMSS_to_time(real(ODB_settings%one_row(18),r8_))

      !print *, 'ODB date',ODB_settings%one_row(17)
      !print *, 'ODB time',ODB_settings%one_row(18)
      !print *, 'obstype',obstype
      !print *, 'channel_type', channel_type
      !print *, 'file_number', file_number
      !print *, 'wind_id_odb',wind_id_odb

      call SetDateTime(datetime_odb,&
                       date_odb%year,date_odb%month,date_odb%day,&
                       time_odb%hour,time_odb%minute,time_odb%second)
 
      write(str_cntr,"(i6)",err=999) wind_id_odb
      call logmsg(log_info,&
                 "ODB wind id = "//&
                 trim(adjustl(str_cntr)))
        
      ! Fill in structures if channel and wind_ids match    
      if (channel_type .eq. Mie_Channel) then 
        !print *, 'Got past channel check'
        ! loop over Mie wind results of the L2B file
        do iwind=1,Num_Mie_Winds
          !  #[ loop
          ! first criteria is to have a matching wind id number
          !print *, 'wind_id_odb',wind_id_odb
          !print *, 'L2BC%Mie_Wind_MDS(iwind)%wind_result_id',L2BC%Mie_Wind_MDS(iwind)%wind_result_id
          if (L2BC%Mie_Wind_MDS(iwind)%wind_result_id .eq. wind_id_odb) then
            !print *, 'Got past wind id check'
            call logmsg(log_info,"Have a wind id match for Mie.")
 
            ! Check the wind result is within a certain distance and time
            
            ! calculate the time difference in [s] between
            ! the ODB ob and this L2B ob
            L2B_datetime = L2BC%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%Datetime_COG
            time_diff = get_time_difference(datetime_odb,L2B_datetime)
            !print *, 'datetime_odb, L2B_datetime',datetime_odb,L2B_datetime
            !print *, 'time_diff', time_diff

            ! calculate the distance in [km] between the ODB ob and this L2B ob
            L2B_lat=L2BC%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%Latitude_COG * &
                          1.e-6_r8_ ! [convert 10^-6 degN to degN] 
            L2B_lon=ensure_lon_range_180_180(L2BC%Mie_Geoloc_ADS(iwind)%WindResult_Geolocation%Longitude_COG * &
                          1.e-6_r8_) ! [convert 10^-6 degE to degE]

            !print *, 'L2B_lat, odb_lat',L2B_lat, odb_lat
            !print *, 'L2B_lon, odb_lon', L2B_lon, odb_lon

            distance = get_distance(odb_lat,odb_lon,L2B_lat,L2B_lon)            
            !print *, 'distance', distance
        
            if ((time_diff .le. time_thresh).and.(distance .le. dist_thresh)) then                         
             !print *, 'distance', distance
             !print *, 'time_diff', time_diff

             call logmsg(log_info,"Found Mie match.")
              odb_ob_found=.true.

              ! Fill Mie L2C elements
                            
              ! Mie_Assim_PCD_ADS

              L2BC%Mie_Assim_PCD_ADS(iwind)%wind_result_id = wind_id_odb

              L2BC%Mie_Assim_PCD_ADS(iwind)% & 
              L2C_Mie_Quality_Params%Obs_Type = int(obstype, IntAuc)

              ! screening flags from datum_status@body
              L2BC%Mie_Assim_PCD_ADS(iwind)%L2C_Mie_Quality_Params% &
              L2C_Mie_Bin_QC% &
              L2B_Mie_Obs_Screening% &
              L2B_Mie_Obs_QC_Flags=NINT(ODB_settings%one_row(16),IntAuc)

              !N.B. the meaning of datum_status@body
              !active bit1,    bit 0
              !passive bit1,   bit 1
              !rejected bit1,    bit 2
              !blacklisted bit1,  bit 3
              !use_emiskf_only bit1, bit4

              ! Fill in some information for SPH              
              if (int(obstype, IntAuc) .EQ. Obs_Type_cloudy_returns) then
                !check if rejected 
                if (BTEST(NINT(ODB_settings%one_row(16),IntAuc), 2)) then 
                  !rejected
                  Num_Invalid_Cloud_Winds_L2C_Mie=Num_Invalid_Cloud_Winds_L2C_Mie + 1_IntAul
                else
                  !not rejected
                  Num_Valid_Cloud_Winds_L2C_Mie=Num_Valid_Cloud_Winds_L2C_Mie + 1_IntAul 
                
                end if 

              else if (int(obstype, IntAuc) .EQ. Obs_Type_clear_returns) then
                !check if rejected 
                if (BTEST(NINT(ODB_settings%one_row(16),IntAuc), 2)) then
                  !rejected
                  Num_Invalid_Clear_Winds_L2C_Mie=Num_Invalid_Clear_Winds_L2C_Mie + 1_IntAul
                else
                  !not rejected
                  Num_Valid_Clear_Winds_L2C_Mie=Num_Valid_Clear_Winds_L2C_Mie + 1_IntAul

                end if

              else
                call logmsg(log_error,"Obstype not recognised, Mie!")
              end if

              ! to be determined
              !L2BC%Mie_Assim_PCD_ADS(iwind)%L2C_Mie_Quality_Params% &
              !L2C_Mie_Bin_QC% &
              !L2B_Mie_Obs_Screening% &
              !L2B_Mie_Obs_QC=

              !check on final_error size
              if (100.0_r8_*ODB_settings%one_row(15) .GT. maxval_IntAus) then
                L2BC%Mie_Assim_PCD_ADS(iwind)% &
                L2C_Mie_Quality_Params%L2C_Mie_Bin_QC% &
                Assimilation_Model_PCD%HLOS_Observation_Errors% &
                final_error=maxval_IntAus
              else
                L2BC%Mie_Assim_PCD_ADS(iwind)% &
                L2C_Mie_Quality_Params%L2C_Mie_Bin_QC% &
                Assimilation_Model_PCD%HLOS_Observation_Errors% &
                final_error = NINT(100.0_r8_*ODB_settings%one_row(15),IntAus) ! [cm/s] integer
              end if

              !L2BC%Mie_Assim_PCD_ADS(iwind)%L2C_Mie_Quality_Params% &
              !L2C_Mie_Bin_QC% &
              !Assimilation_Model_PCD%HLOS_Observation_Errors%

              L2BC%Mie_Assim_PCD_ADS(iwind)%L2C_Mie_Quality_Params% &
              L2C_Mie_Bin_QC% &
              Assimilation_Model_PCD%background_hlos &
              = NINT(100.0_r8_*ODB_settings%one_row(5),IntAs) ! [cm/s] integer

              !L2BC%Mie_Assim_PCD_ADS(iwind)%L2C_Mie_Quality_Params% &
              !L2C_Mie_Bin_QC% &
              !Assimilation_Model_PCD%background_hlos_error &
              != NINT(100.0_r8_*ODB_settings%one_row(?)) ! [cm/s] integer

              !L2BC%Mie_Assim_PCD_ADS(iwind)%L2C_Mie_Quality_Params% &
              !L2C_Mie_Bin_QC% &
              !Assimilation_Model_PCD%L2B_hlos_reliability &
              != ? !  [Between zero and one]

              L2BC%Mie_Assim_PCD_ADS(iwind)%L2C_Mie_Quality_Params% &
              L2C_Mie_Bin_QC% &
              Assimilation_Model_PCD%analysis_hlos &
              = NINT(100.0_r8_*ODB_settings%one_row(11),IntAs) ! [cm/s] integer

              !L2BC%Mie_Assim_PCD_ADS(iwind)%L2C_Mie_Quality_Params% &
              !L2C_Mie_Bin_QC% &
              !Assimilation_Model_PCD%zonal_wind_background_error &
              != NINT(100.0_r8_*ODB_settings%one_row(?)) ! 

              !L2BC%Mie_Assim_PCD_ADS(iwind)%L2C_Mie_Quality_Params% &
              !L2C_Mie_Bin_QC% &
              !Assimilation_Model_PCD%meridional_wind_background_err &
              != NINT(100.0_r8_*ODB_settings%one_row(?)) !


              ! Mie_VecWind_MDS:

              L2BC%Mie_VecWind_MDS(iwind)%wind_result_id = wind_id_odb
              L2BC%Mie_VecWind_MDS(iwind)%Start_of_Obs_DateTime = &
              L2BC%Mie_Geoloc_ADS(iwind)%Start_of_Obs_DateTime

              L2BC%Mie_VecWind_MDS(iwind)% &
              Height_Bin_VecWind%Validity_Flag=.true.

              L2BC%Mie_VecWind_MDS(iwind)% &
              Height_Bin_VecWind%Background_Zonal_WindVeloc &
              = NINT(100.0_r8_*ODB_settings%one_row(6),IntAs) ! [cm/s] integer

              L2BC%Mie_VecWind_MDS(iwind)% &
              Height_Bin_VecWind%Background_Meridional_WindVeloc &
              = NINT(100.0_r8_*ODB_settings%one_row(8),IntAs) ! [cm/s] integer

              L2BC%Mie_VecWind_MDS(iwind)% &
              Height_Bin_VecWind%Analysis_Zonal_WindVeloc &
              = NINT(100.0_r8_*ODB_settings%one_row(13),IntAs) ! [cm/s] integer

              L2BC%Mie_VecWind_MDS(iwind)% &
              Height_Bin_VecWind%Analysis_Meridional_WindVeloc &
              = NINT(100.0_r8_*ODB_settings%one_row(14),IntAs) ! [cm/s] integer

            end if ! test on time and distance
          end if   ! test on wind id
            !  #]
        end do  ! loop over Mie winds    
      end if  ! test on Mie channel

      if (channel_type .eq. Rayleigh_Channel) then 
        ! loop over Rayleigh wind results of the L2B file
        do iwind=1,Num_Rayleigh_Winds
          !  #[ loop
          ! first criteria is to have a matching wind id number
          if (L2BC%Rayleigh_Wind_MDS(iwind)%wind_result_id .eq. wind_id_odb) then 
          
            call logmsg(log_info,"Have a wind id match for Rayleigh.")

            ! Check the wind result is within a certain distance and time
            
            ! calculate the time difference in [s] between
            ! the ODB ob and this L2B ob
            L2B_datetime = L2BC%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%Datetime_COG
            time_diff = get_time_difference(datetime_odb,L2B_datetime)
            !print *, 'datetime_odb, L2B_datetime',datetime_odb,L2B_datetime
            !print *, 'time_diff', time_diff

            ! calculate the distance in [km] between the ODB ob and this L2B ob
            L2B_lat=L2BC%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%Latitude_COG * &
                          1.e-6_r8_ ! [convert 10^-6 degN to degN] 
            L2B_lon=ensure_lon_range_180_180(L2BC%Rayleigh_Geoloc_ADS(iwind)%WindResult_Geolocation%Longitude_COG * &
                          1.e-6_r8_) ! [convert 10^-6 degE to degE]

            !print *, 'L2B_lat, odb_lat',L2B_lat, odb_lat
            !print *, 'L2B_lon, odb_lon', L2B_lon, odb_lon

            distance = get_distance(odb_lat,odb_lon,L2B_lat,L2B_lon)            
            !print *, 'distance', distance
        
            if ((time_diff .le. time_thresh).and.(distance .le. dist_thresh)) then                     
              !print *, 'distance', distance
              !print *, 'time_diff', time_diff
          
              call logmsg(log_info,"Found Rayleigh match.")
              odb_ob_found=.true.

              ! Fill Mie L2C elements

              ! Rayleigh_Assim_PCD_ADS

              L2BC%Rayleigh_Assim_PCD_ADS(iwind)%wind_result_id = wind_id_odb

              L2BC%Rayleigh_Assim_PCD_ADS(iwind)% &
              L2C_Rayleigh_Quality_Params%Obs_Type = int(obstype,IntAuc)

              ! screening flags from datum_status@body
              L2BC%Rayleigh_Assim_PCD_ADS(iwind)%L2C_Rayleigh_Quality_Params% &
              L2C_Rayleigh_Bin_QC% &
              L2B_Rayleigh_Obs_Screening% &
              L2B_Rayleigh_Obs_QC_Flags=NINT(ODB_settings%one_row(16),IntAuc)

              ! Fill in some information for SPH
              if (int(obstype, IntAuc) .EQ. Obs_Type_cloudy_returns) then
                !check if rejected 
                if (BTEST(NINT(ODB_settings%one_row(16),IntAuc), 2)) then
                  !rejected
                  Num_Invalid_Cloud_Winds_L2C_Ray=Num_Invalid_Cloud_Winds_L2C_Ray + 1_IntAul
                else
                  !not rejected
                  Num_Valid_Cloud_Winds_L2C_Ray=Num_Valid_Cloud_Winds_L2C_Ray + 1_IntAul

                end if

              else if (int(obstype, IntAuc) .EQ. Obs_Type_clear_returns) then
                !check if rejected 
                if (BTEST(NINT(ODB_settings%one_row(16),IntAuc), 2)) then
                  !rejected
                  Num_Invalid_Clear_Winds_L2C_Ray=Num_Invalid_Clear_Winds_L2C_Ray + 1_IntAul
                else
                  !not rejected
                  Num_Valid_Clear_Winds_L2C_Ray=Num_Valid_Clear_Winds_L2C_Ray + 1_IntAul

                end if

              else
                call logmsg(log_error,"Obstype not recognised, Ray!")
              end if

              ! to be determined
              !L2BC%Rayleigh_Assim_PCD_ADS(iwind)%L2C_Rayleigh_Quality_Params% &
              !L2C_Rayleigh_Bin_QC% &
              !L2B_Rayleigh_Obs_Screening% &
              !L2B_Rayleigh_Obs_QC=

              !check on final_error size
              if (100.0_r8_*ODB_settings%one_row(15) .GT. maxval_IntAus) then 
                L2BC%Rayleigh_Assim_PCD_ADS(iwind)% &
                L2C_Rayleigh_Quality_Params%L2C_Rayleigh_Bin_QC% &
                Assimilation_Model_PCD%HLOS_Observation_Errors% &
                final_error=maxval_IntAus
              else
                L2BC%Rayleigh_Assim_PCD_ADS(iwind)% &
                L2C_Rayleigh_Quality_Params%L2C_Rayleigh_Bin_QC% &
                Assimilation_Model_PCD%HLOS_Observation_Errors% &
                final_error = NINT(100.0_r8_*ODB_settings%one_row(15),IntAus) ! [cm/s] integer
              end if

              !L2BC%Rayleigh_Assim_PCD_ADS(iwind)% &
              !L2C_Rayleigh_Quality_Params%L2C_Rayleigh_Bin_QC% &
              !Assimilation_Model_PCD%HLOS_Observation_Errors%

              L2BC%Rayleigh_Assim_PCD_ADS(iwind)% &
              L2C_Rayleigh_Quality_Params%L2C_Rayleigh_Bin_QC% &
              Assimilation_Model_PCD%background_hlos &
              = NINT(100.0_r8_*ODB_settings%one_row(5),IntAs) ! [cm/s] integer

              !L2BC%Rayleigh_Assim_PCD_ADS(iwind)% &
              !L2C_Rayleigh_Quality_Params%L2C_Rayleigh_Bin_QC% &
              !Assimilation_Model_PCD%background_hlos_error &
              != NINT(100.0_r8_*ODB_settings%one_row(?)) ! [cm/s] integer

              !L2BC%Rayleigh_Assim_PCD_ADS(iwind)% &
              !L2C_Rayleigh_Quality_Params%L2C_Rayleigh_Bin_QC% &
              !Assimilation_Model_PCD%L2B_hlos_reliability &
              != ? !  [Between zero and one]

              L2BC%Rayleigh_Assim_PCD_ADS(iwind)% &
              L2C_Rayleigh_Quality_Params%L2C_Rayleigh_Bin_QC% &
              Assimilation_Model_PCD%analysis_hlos &
              = NINT(100.0_r8_*ODB_settings%one_row(11),IntAs) ! [cm/s] integer

              !L2BC%Rayleigh_Assim_PCD_ADS(iwind)% &
              !L2C_Rayleigh_Quality_Params%L2C_Rayleigh_Bin_QC% &
              !Assimilation_Model_PCD%zonal_wind_background_error &
              != NINT(100.0_r8_*ODB_settings%one_row(?)) !

              !L2BC%Rayleigh_Assim_PCD_ADS(iwind)% &
              !L2C_Rayleigh_Quality_Params%L2C_Rayleigh_Bin_QC% &
              !Assimilation_Model_PCD%meridional_wind_background_err &
              != NINT(100.0_r8_*ODB_settings%one_row(?)) !

              ! Rayleigh_VecWind_MDS:

              L2BC%Rayleigh_VecWind_MDS(iwind)%wind_result_id = wind_id_odb
              L2BC%Rayleigh_VecWind_MDS(iwind)%Start_of_Obs_DateTime = &
              L2BC%Rayleigh_Geoloc_ADS(iwind)%Start_of_Obs_DateTime

              L2BC%Rayleigh_VecWind_MDS(iwind)% &
              Height_Bin_VecWind%Validity_Flag=.true.

              L2BC%Rayleigh_VecWind_MDS(iwind)% &
              Height_Bin_VecWind%Background_Zonal_WindVeloc &
              = NINT(100.0_r8_*ODB_settings%one_row(6),IntAs) ! [cm/s] integer

              L2BC%Rayleigh_VecWind_MDS(iwind)% &
              Height_Bin_VecWind%Background_Meridional_WindVeloc &
              = NINT(100.0_r8_*ODB_settings%one_row(8),IntAs) ! [cm/s] integer

              L2BC%Rayleigh_VecWind_MDS(iwind)% &
              Height_Bin_VecWind%Analysis_Zonal_WindVeloc &
              = NINT(100.0_r8_*ODB_settings%one_row(13),IntAs) ! [cm/s] integer

              L2BC%Rayleigh_VecWind_MDS(iwind)% &
              Height_Bin_VecWind%Analysis_Meridional_WindVeloc &
              = NINT(100.0_r8_*ODB_settings%one_row(14),IntAs) ! [cm/s] integer
            end if  ! test of time and distance 
            
          end if  ! test on wind id
            !  #]
        end do  ! loop over Rayleigh winds
      end if  ! test on Rayleigh channel

      if (.not. odb_ob_found) then
        write(str_cntr,"(i6)",err=999) iodb
        call logmsg(log_info,"Could not find a matching L2B observation for row "// &
                  trim(str_cntr) // " of the aeolus_l2c.odb file")
        ct_not_found = ct_not_found + 1  ! count up number of rows where a matching L2B ob
                                         ! was not found
      end if
      !  #]
    end do odb_loop

    write(str_cntr,"(i6)",err=999) iodb
    ! Finish ODB-2 stage
    call logmsg(log_progress, "Closing ODB-2 file, after reading " // &
                               trim(str_cntr) // " rows")

    write(str_cntr,"(i6)",err=999) ct_not_found
    call logmsg(log_progress, trim(str_cntr) //" ODB rows could not find a match within this L2B file")

    write(str_cntr,"(i6)",err=999) iodb - ct_not_found
    call logmsg(log_progress, trim(str_cntr) //" ODB rows could find a match within this L2B file")

    if (ct_not_found .eq. iodb) then
      call logmsg(log_error,"Could not find any matches between ODB obs and L2B obs!!" //&  
                  " Something must be wrong.")
      error_flag=error_no_data_selected
      call program_abort (error_flag, "No matches found")

    endif

    call ODB2_read_close(ODB_settings, odb_error)

    if (error_flag .ne. no_error) call program_abort (error_flag, "AppendL2C")
    call logmsg(log_progress, "L2C data appended succesfully")
  endif  ! if .not. dummy_mode

!   print *, "Num_Valid_Clear_Winds_L2C_Mie", Num_Valid_Clear_Winds_L2C_Mie
!   print *, "Num_Valid_Clear_Winds_L2C_Ray", Num_Valid_Clear_Winds_L2C_Ray
!   print *, "Num_Valid_Cloud_Winds_L2C_Mie", Num_Valid_Cloud_Winds_L2C_Mie
!   print *, "Num_Valid_Cloud_Winds_L2C_Ray", Num_Valid_Cloud_Winds_L2C_Ray
!   print *, "Num_Invalid_Clear_Winds_L2C_Mie", Num_Invalid_Clear_Winds_L2C_Mie
!   print *, "Num_Invalid_Clear_Winds_L2C_Ray", Num_Invalid_Clear_Winds_L2C_Ray
!   print *, "Num_Invalid_Cloud_Winds_L2C_Mie", Num_Invalid_Cloud_Winds_L2C_Mie
!   print *, "Num_Invalid_Cloud_Winds_L2C_Ray", Num_Invalid_Cloud_Winds_L2C_Ray

  ! update the SPH element Sph_Descriptor
  call Fill_L2C_SPH_items(L2BC_Headers%SPH, &
       SPH_Descriptor = "AEOLUS_L2C_SPECIFIC_HEADER", &
       Num_Valid_Clear_Winds_L2C_Mie = Num_Valid_Clear_Winds_L2C_Mie, &
       Num_Valid_Clear_Winds_L2C_Ray = Num_Valid_Clear_Winds_L2C_Ray, &
       Num_Valid_Cloud_Winds_L2C_Mie = Num_Valid_Cloud_Winds_L2C_Mie, &
       Num_Valid_Cloud_Winds_L2C_Ray = Num_Valid_Cloud_Winds_L2C_Ray, &
       Num_Invalid_Clear_Winds_L2C_Mie = Num_Invalid_Clear_Winds_L2C_Mie, &
       Num_Invalid_Clear_Winds_L2C_Ray = Num_Invalid_Clear_Winds_L2C_Ray, &
       Num_Invalid_Cloud_Winds_L2C_Mie = Num_Invalid_Cloud_Winds_L2C_Mie, &
       Num_Invalid_Cloud_Winds_L2C_Ray = Num_Invalid_Cloud_Winds_L2C_Ray, &
       error_flag = error_flag)
  call catch_error(error_flag, "Fill_L2C_SPH_items")

  !  #[ writing L2C product file
  call logmsg(log_progress,"Writing L2C product file")

  call InitWriteL2BCfileModule(error_flag=error_flag)
  call catch_error(error_flag, "InitWriteL2BCfileModule")

  Dummy_L2C_Proc_Params_File = &
       "AE_TEST_AUX_PAR_2C_20050109T000000_20110109T000000_0009.EEF"

  ! NOTE: this intermediate step is needed. If you insert these L2BC fields
  ! directly in the call to WriteL2BCfile() apparantly there is a conflict
  ! caused by filling memory by using data from the same location.
  ! At least for the current g95 version I end up with empty strings
  ! if I do this (might be a g95 bug though)
  tmp_filename_L1B     = L2BC_Headers%SPH%L1B_DSD%Filename
  tmp_filename_MET     = L2BC_Headers%SPH%Met_DSD%Filename
  tmp_filename_RBC     = L2BC_Headers%SPH%RBC_DSD%Filename
  tmp_filename_CLM     = L2BC_Headers%SPH%CLM_DSD%Filename
  tmp_filename_CAL     = L2BC_Headers%SPH%CAL_DSD%Filename
  tmp_filename_L2B_PAR = L2BC_Headers%SPH%L2B_Param_DSD%Filename

  !print *,"test: L1B = ",trim(tmp_filename_L1B)
  !print *,"test: MET = ",trim(tmp_filename_MET)
  !print *,"test: RBC = ",trim(tmp_filename_RBC)
  !print *,"test: CLM = ",trim(tmp_filename_CLM)
  !print *,"test: CAL = ",trim(tmp_filename_CAL)
  !print *,"test: PAR = ",trim(tmp_filename_L2B_PAR)
  !print *,"test: L2B_FileName = ",trim(L2B_FileName)

  call WriteL2BCfile(L2BC_Headers, L2BC, &
       L2BCresultdir     = "./", &
       L1Bfilename       = tmp_filename_L1B, &
       NWPfilename       = tmp_filename_MET, &
       RBCfilename       = tmp_filename_RBC, &
       CLMfilename       = tmp_filename_CLM, &
       CALfilename       = tmp_filename_CAL, &
       Paramfilename     = tmp_filename_L2B_PAR, &
       error_flag        = error_flag, &
       L2Bfilename       = L2B_FileName, &
       Param2Cfilename   = Dummy_L2C_Proc_Params_File, &
       L2C_flag          = .true.)
  call catch_error(error_flag, "WriteL2BCfile")

  call logmsg(log_progress,"Successfully written L2C product file named: "//&
              trim(L2BC_Headers%FH%File_Name))
  !  #]
  !  #[ test prints for the header fields

  ! for testing only
  !call Print_FH(L2BC_Headers%FH,error_flag,"L2C%FH")
  !IF (error_flag .ne. no_error)  &
  !     call program_abort(error_flag,"Print_FH")

  ! for testing only
  !call Print_MPH(L2BC_Headers%MPH,error_flag,"L2C%MPH")
  !IF (error_flag .ne. no_error)  &
  !     call program_abort(error_flag,"Print_MPH")

  ! for testing only
  !call AsciiWrite_L2BC_SPH(L2BC_Headers%SPH,fileunit_stdout,"L2C%SPH",&
  !                         error_flag,L2C_flag=.true.)
  !IF (error_flag .ne. no_error)  &
  !     call program_abort(error_flag,"Print_SPH")

  !  #]
  !  #[ clean up
  call Delete_L2BC_BRC_DataStructure(L2BC)
  call Delete_L2BC_HDR_DataStructure(L2BC_Headers)
  !  #]

  !  #] end of the main program
  goto 111
  !  #[ exception/error handlers
!997 print *,"ERROR  in: Dummy_L2C_Processor"
!    print *,"could not open outputfile: ",trim(filename_txt)
!    call program_abort(error_opening_file,"Dummy_L2C_Processor")

!998 print *,"conversion error in: Dummy_L2C_Processor"
!    print *,"could not convert the counter iBRC = ",iBRC," to a string .."
!    call program_abort(error_writing_file,"Dummy_L2C_Processor")    

!998 print *,"ERROR: could not convert argument: "//trim(txt_count)
!    print *,"to an integer ..."
!    call program_abort(error_cmdline_options,executable_name)

999 print *,"ERROR: could not convert iBRC into a string!"
  call program_abort(error_writing_file, executable_name)

  !  #] end of the error exception handler
111 continue 
  !--------------------
contains ! a helper subroutine
  !--------------------
  subroutine Print_Usage_Cmdl_Options
    !  #[ 
    print *,"============================================"
    print *,""
    print *,"Usage: "
    if (dummy_mode) then
      print *,"Dummy_L2C_Processor <L2B_filename[without extension]>"
    else
      print *,"L2C_Processor <L2B_filename[without extension]> <ODB_filename[without extension]>"
    endif
    print *,""
    print *,"============================================"

  end subroutine Print_Usage_Cmdl_Options
    !  #]
  !--------------------
end program L2C_Processor
