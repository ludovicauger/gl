module L1B_SPH
  !  #[ Documentation

  !
  ! this module defines the Specific Product Header for the ee_cfi fileformat
  ! for the L1B processor wind measurement output data files 
  ! The SPH format may differ for different filedefinitions, therefore
  ! we use a private definition for this filetype only
  !
  ! for a description, see 
  ! L1B_iodd, version 2, (6-5-2005), sec.6.2, p.6-2, table 6-1
  !
  ! Written by J. de Kloe (KNMI)
  !
  ! Modifications:
  ! 29-Sep-2005  J. de Kloe   Original version
  ! 19-Oct-2005  D. Tan       Add Measurement_DSD + Geoid_Model_DSD
  ! 02-Mar-2006  J. de Kloe   adapted to changes in XML_module
  ! 13-Mar-2006  J. de Kloe   added error_flag/prefix to print_DSD 
  ! 12-May-2006  D. Tan       Null use of ParKind1 module
  ! 03-Nov-2006  P. Poli      upgrade to L1BP v1.04 ;
  !                           moved and cleaned-up reading part
  ! 07-May-2007  J. de Kloe   added dsd handling in Read_L1B_SPH_KVT
  !                           and adapted to enable reading L1BP v1.06 
  !                           files
  ! 08-Jun-2007  J. de Kloe   adapted to changed xml interface, and
  !                           implemented Get_L1B_SPH_from_xml_tree()
  ! 15-Jun-2007  J. de Kloe   changed to check for integer L1B version 
  !                           numbers when doing a few workarounds
  ! 03-Sep-2007  P. Poli      added tests to prevent allocation of 
  !                           DSDs if they have already been allocated
  !                           inside routine Get_L1B_SPH_from_xml_tree
  ! 03-Jan-2008  J. de Kloe   added nullify statements to make the code
  !                           more robust
  ! 16-Jan-2008  J. de Kloe   phase out integer kind i_ 
  ! 18-Jan-2008  J. de Kloe   implemented workaround for changed tag
  !                           name for the DSD's in v1.08
  ! 21-Feb-2008  J. de Kloe   adapted to L1B v1.09
  ! 01-Oct-2008  J. de Kloe   make a number of string truncations 
  !                           explicit to avoid warnings with gfortran
  ! 07-Nov-2008  J. de Kloe   updated to Dorits L1B product version 5.00
  ! 26-Jan-2009  J. de Kloe   updated to Dorits L1B product version 5.02
  ! 18-Nov-2010  J. de Kloe   implemented units for those items that
  !                           need it and added and activated the
  !                           AsciiWrite routine
  ! 22-Mar-2011  J. de Kloe   added get_N_Meas_Max, get_NF_Order_Max functions,
  !                           and fill_L1B_SPH_items, Copy_L1B_SPH_to_xml_tree 
  !                           routines
  ! 23-Mar-2011  J. de Kloe   added getByteSize and Write subroutines and
  !                           replaced all print statements by logmsg calls
  ! 24-Mar-2011  J. de Kloe   adapt to changed datasetdescriptor interface
  ! 08-Apr-2011  J. de Kloe   corrected mistake in KVT field names
  ! 08-Apr-2011  J. de Kloe   added units in XML HDR file
  ! 15-Apr-2011  J. de Kloe   updated initialisation and added extra 
  !                           verification checks on the KVT formatting
  ! 03-Nov-2011  J. de Kloe   remove workarounds
  ! 16-Feb-2012  J. de kloe   simplify Get_ByteSize* functions
  ! 27-Nov-2012  J. de Kloe   remove no longer needed init_KVT_module routine
  ! 06-Mar-2014  J. de Kloe   move to buffering file IO for binary files
  ! 08-Apr-2014  J. de Kloe   adapt to L1B v6.03 file format
  ! 20-Feb-2015  M. Rennie    adapt to L1B v6.04 file format
  !
  !  #] 
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE XML_module, only: xml_node_type, xml_node_get_string, &
                        ee_h_name, ee_vh_name, ee_sph_name, &
                        check_length_xml_item, xml_tree_read_string_attribute, &
                        check_string_length, xml_tree_add_and_set_attribute, &
                        xml_tree_add_child, xml_add_SPH_item

  USE EE_CFI_Datatypes, only: maxlen_IntAl, maxlen_FAdoxy, IntAl, FAdoxy, &
       Check_Unit_from_xml_tree, missing_indicator_IntAl, &
       SetIntAl, maxlen_FAdo76, SetFAdo76, missing_indicator_FAdoxy, &
       SetFAdoFull_or_Missing, Remove_Plus_Sign, verify_correct_kvt_format
  USE DataSetDescriptor, only: DSD_type, Init_DSD, &
                               maxlen_DS_Name, maxlen_DS_Type, &
                               Read_DSD_from_KVT, Get_DSD_from_xml_tree, &
                               AsciiWrite_DSD, Add_DSD_to_xml_SPH, &
                               GetByteSize_DSD_KVT, Write_DSD_to_KVT, &
                               get_start_of_ds, get_end_of_ds
  ! support modules
  USE LunManager, only: fileunit_stdout
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE KVT_module, only: max_str_len, &
                        read_kvt_string, read_spare_kvt_string, &
                        Compare_XML_to_KVT_item_Repl, write_kvt_string, &
                        write_spare_kvt_string
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type, &
                            GetFilePointer
  USE ErrorHandler, only: no_error, error_allocate, error_programming, &
                          error_reading_file, error_writing_file
  USE Numerics, only: i8_
  USE Compiler_Features, only: newline
  !  #]
  !  #[ Type definitions and parameters
  implicit none

  ! Names of reference datasets in L1B products
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_Geolocation_ADS=&
                                              "Geolocation_ADS"
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_Prod_Conf_Data_ADS=&
                                              "Product_Confidence_Data_ADS"
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_Ground_Wind_Det_ADS=&
                                              "Ground_Wind_Detection_ADS"
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_Measurement_ADS=&
                                              "Measurement_ADS"
  ! this GADS is introduced in L1B v5.00 (Dorits modification of v1.11)
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_Mie_Core_Pars_GADS=&
                                              "Mie_Core_Params_GADS"
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_Calibr_Char_GADS=&
                                              "Calibration_Char_GADS"
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_Useful_Signal_DSD=&
                                              "Useful_Signal_MDS"
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_Wind_Velocity_MDS=&
                                              "Wind_Velocity_MDS"
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_Aeolus_L1AP=&
                                              "Aeolus_Level_1A_Product"
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_Aeolus_MRC=&
                                              "Aeolus_MRC"
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_Aeolus_RRC=&
                                              "Aeolus_RRC"
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_Aeolus_ZWC=&
                                              "Aeolus_ZWC"
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_L1B_Proc_Pars=&
                                              "Level_1B_Proc_Params"
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_Sat_Char=&
                                              "Satellite_Characterisation"
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_Orbit_Scenario_File=&
                                              "Orbit_Scenario_File"
  ! this reference DSD is introduced in L1B v1.06
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_DEM=&
                                              "Digital_Elevation_Model"
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_Geoid_Model=&
                                              "Geoid_Model"

  !  These reference DSD are introduced in L1B v6.04
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_HBE=&
                                              "Harmonic_Bias_Estimation"
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_RDB=&
                                              "Range_Dependent_Bias"
  character(len=maxlen_DS_Name) ,parameter :: L1B_DS_Name_DCMZ=&
                                              "Dark_Current_Memory_Zone"
  

  ! Types (Annotation/Measurement) of attached datasets in L1B products
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_Geolocation_ADS     = "A"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_Prod_Conf_Data_ADS  = "A"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_Ground_Wind_Det_ADS = "A"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_Measurement_ADS     = "A"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_Mie_Core_Pars_GADS  = "G"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_Calibr_Char_GADS    = "G"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_Useful_Signal_DSD   = "M"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_Wind_Velocity_MDS   = "M"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_Aeolus_L1AP         = "R"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_Aeolus_MRC          = "R"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_Aeolus_RRC          = "R"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_Aeolus_ZWC          = "R"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_L1B_Proc_Pars       = "R"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_Sat_Char            = "R"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_Orbit_Scenario_File = "R"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_DEM                 = "R"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_Geoid_Model         = "R"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_HBE                 = "R"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_RDB                 = "R"
  character(len=maxlen_DS_Type) ,parameter :: L1B_DS_Type_DCMZ                = "R"

  integer,          parameter :: maxlen_SPH_Descriptor = 28
  ! these next 2 seem to be FAdo76
  integer,          parameter :: maxlen_Sat_Track = 15
  integer,          parameter :: maxlen_Base_Laser_Frequency = 15
  character(len=2), parameter :: Num_DSD_string_L1B = "20"
  integer,          parameter :: Num_DSD_L1B = 20
  integer,          parameter :: Num_DS_L1B = 8 ! used by the l1b writer

  TYPE L1B_SPH_type ! see section 6.2 of the L1B_iodd_2.1
     !  #[ the L1B specific product header
     character(len=maxlen_SPH_Descriptor) :: SPH_Descriptor
     character(len=maxlen_IntAl)          :: Intersect_Start_Lat  ! [10-6DegN]
     character(len=maxlen_IntAl)          :: Intersect_Start_Long ! [10-6DegE]
     character(len=maxlen_IntAl)          :: Intersect_Stop_Lat   ! [10-6DegN]
     character(len=maxlen_IntAl)          :: Intersect_Stop_Long  ! [10-6DegE]
     character(len=maxlen_Sat_Track)      :: Sat_Track            ! [deg]
     ! Spare 1 (KVT length 50)
     !                                       1234567890123456789012345678901
     character(len=maxlen_Base_Laser_Frequency) :: Base_Laser_Frequency ! [GHz]
     character(len=maxlen_IntAl)          :: N_Max        ! array size
     character(len=maxlen_IntAl)          :: N_Max_Actual ! actual num meas. used
     character(len=maxlen_IntAl)          :: Total_Num_of_Observations
     character(len=maxlen_IntAl)          :: Total_Num_of_Measurements
     character(len=maxlen_IntAl)          :: Total_Num_of_Reference_Pulses
     ! Spare 2 (KVT length 50)
     character(len=maxlen_IntAl)          :: Num_of_Mie_Obs_Used
     character(len=maxlen_IntAl)          :: Num_of_Rayleigh_Obs_Used
     character(len=maxlen_IntAl)          :: Num_of_Mie_Meas_Used
     character(len=maxlen_IntAl)          :: Num_of_Rayleigh_Meas_Used
     character(len=maxlen_IntAl)          :: Num_of_Mie_Ref_Pulses_Used
     character(len=maxlen_IntAl)          :: Num_of_Rayleigh_Ref_Pulses_Used
     ! Spare 3 (KVT length 100)
     !                                       1234567890123456789012345678901
     character(len=maxlen_IntAl)          :: Num_of_Mie_Zero_Wind_Detected
     character(len=maxlen_IntAl)          :: Num_of_Rayleigh_Zero_Wind_Det
     ! this one was renamed in v5.02. Old name: Num_of_Mie_Ground_Echo_Bins
     character(len=maxlen_IntAl)          :: Num_Mie_Meas_Ground_Echo_Det
     ! this one was renamed in v5.02. Old name: Num_of_Rayleigh_Grnd_Echo_Bins
     character(len=maxlen_IntAl)          :: Num_Rayl_Meas_Ground_Echo_Det
     ! Spare 4 (KVT length 100)
     character(len=maxlen_IntAl)          :: Tnum_of_Meas_Invalid
     character(len=maxlen_IntAl)          :: Tnum_of_Pls_valid_st_flag_false
     character(len=maxlen_IntAl)          :: Tnum_of_Sat_Not_on_Target_Meas
     character(len=maxlen_IntAl)          :: Tnum_of_Corrupt_Mie_Meas_Bins
     character(len=maxlen_IntAl)          :: Tnum_of_Corrupt_Rayl_Meas_Bins
     character(len=maxlen_IntAl)          :: Tnum_of_Corrupt_Mie_Ref_Pulses
     character(len=maxlen_IntAl)          :: Tnum_of_Corr_Rayleigh_Ref_Pulss
     ! added in L1B v1.04:
     character(len=maxlen_IntAl)          :: NF_Order
     ! Spare 5 (KVT length 100)
     !                                       1234567890123456789012345678901
     ! the list of 17 DSD's

     TYPE(DSD_type), pointer :: Geolocation_DSD
     TYPE(DSD_type), pointer :: Product_Conf_Data_DSD
     TYPE(DSD_type), pointer :: Ground_Wind_Detection_DSD
     TYPE(DSD_type), pointer :: Measurement_DSD
     TYPE(DSD_type), pointer :: Mie_Core_Params_DSD ! added in v5.00
     TYPE(DSD_type), pointer :: Cal_DSD
     TYPE(DSD_type), pointer :: Useful_Signal_DSD
     TYPE(DSD_type), pointer :: Wind_Velocity_DSD
     TYPE(DSD_type), pointer :: Aeolus_L1A_Product_DSD
     TYPE(DSD_type), pointer :: Aeolus_MRC_DSD
     TYPE(DSD_type), pointer :: Aeolus_RRC_DSD
     TYPE(DSD_type), pointer :: Aeolus_ZWC_DSD
     TYPE(DSD_type), pointer :: L1B_Proc_Params_DSD
     TYPE(DSD_type), pointer :: Sat_Characterisation_DSD
     TYPE(DSD_type), pointer :: Orbit_Scenario_File_DSD
     TYPE(DSD_type), pointer :: Digital_Elevation_Model_DSD ! added in v1.06
     TYPE(DSD_type), pointer :: Geoid_Model_DSD
     TYPE(DSD_type), pointer :: HBE_DSD ! added in v6.04
     TYPE(DSD_type), pointer :: RDB_DSD ! added in v6.04
     TYPE(DSD_type), pointer :: DCMZ_DSD ! added in v6.04

     !
  END TYPE L1B_SPH_type
    !  #]

  !  #]
  !  #[ Module interface
  ! all is public for the moment
  public
  !  #]
contains
  !---------------------------------
  subroutine Init_L1B_SPH(L1B_SPH,error_flag)
    !  #[
    TYPE(L1B_SPH_type), pointer :: L1B_SPH
    integer, intent(out) :: error_flag
    
    error_flag = no_error
    IF (.not. associated(L1B_SPH)) THEN
       call logmsg(log_error,"ERROR in Init_L1B_SPH(): "//&
            "The pointer to this L1B_SPH seems not associated !!")
       error_flag = error_programming
       return
    END IF

    ! see the remark in MainProductHeader.F90 for the reason why I use
    ! the form x(:)=' ' to initialise the strings

    L1B_SPH%SPH_Descriptor(:)       = ' '

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Intersect_Start_Lat,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Intersect_Start_Long,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Intersect_Stop_Lat,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Intersect_Stop_Long,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetFAdo76(missing_indicator_FAdoxy,&
                   L1B_SPH%Sat_Track,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! Spare 1

    call SetFAdo76(missing_indicator_FAdoxy,&
                   L1B_SPH%Base_Laser_Frequency,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%N_Max,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%N_Max_Actual,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Total_Num_of_Observations,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Total_Num_of_Measurements,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Total_Num_of_Reference_Pulses,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! Spare 2
    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Num_of_Mie_Obs_Used,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Num_of_Rayleigh_Obs_Used,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Num_of_Mie_Meas_Used,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Num_of_Rayleigh_Meas_Used,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Num_of_Mie_Ref_Pulses_Used,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Num_of_Rayleigh_Ref_Pulses_Used,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! Spare 3

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Num_of_Mie_Zero_Wind_Detected,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Num_of_Rayleigh_Zero_Wind_Det,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Num_Mie_Meas_Ground_Echo_Det,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Num_Rayl_Meas_Ground_Echo_Det,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! Spare 4

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Tnum_of_Meas_Invalid,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Tnum_of_Pls_valid_st_flag_false,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Tnum_of_Sat_Not_on_Target_Meas,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Tnum_of_Corrupt_Mie_Meas_Bins,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Tnum_of_Corrupt_Rayl_Meas_Bins,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Tnum_of_Corrupt_Mie_Ref_Pulses,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%Tnum_of_Corr_Rayleigh_Ref_Pulss,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
                  L1B_SPH%NF_Order,error_flag)
    IF (error_flag .ne. no_error) goto 999

    ! Spare 5

    ! the list of 20 DSD's
    nullify(L1B_SPH%Geolocation_DSD)
    nullify(L1B_SPH%Product_Conf_Data_DSD)
    nullify(L1B_SPH%Ground_Wind_Detection_DSD)
    nullify(L1B_SPH%Measurement_DSD)
    nullify(L1B_SPH%Mie_Core_Params_DSD)
    nullify(L1B_SPH%Cal_DSD)
    nullify(L1B_SPH%Useful_Signal_DSD)
    nullify(L1B_SPH%Wind_Velocity_DSD)
    nullify(L1B_SPH%Aeolus_L1A_Product_DSD)
    nullify(L1B_SPH%Aeolus_MRC_DSD)
    nullify(L1B_SPH%Aeolus_RRC_DSD)
    nullify(L1B_SPH%Aeolus_ZWC_DSD)
    nullify(L1B_SPH%L1B_Proc_Params_DSD)
    nullify(L1B_SPH%Sat_Characterisation_DSD)
    nullify(L1B_SPH%Orbit_Scenario_File_DSD)
    nullify(L1B_SPH%Digital_Elevation_Model_DSD)
    nullify(L1B_SPH%Geoid_Model_DSD)
    nullify(L1B_SPH%HBE_DSD)
    nullify(L1B_SPH%RDB_DSD)
    nullify(L1B_SPH%DCMZ_DSD)
    
    return

999 call logmsg(log_error,'aborting Init_L1B_SPH')
    return

  end subroutine Init_L1B_SPH
    !  #]
  subroutine Print_L1B_SPH(L1B_SPH, prefix, error_flag)
    !  #[
    TYPE(L1B_SPH_type), pointer     :: L1B_SPH
    character(len=*),   intent(in)  :: prefix    
    integer,            intent(out) :: error_flag

    call AsciiWrite_L1B_SPH(L1B_SPH, fileunit_stdout, prefix, error_flag)
    if (error_flag .ne. no_error) return
    
  end subroutine Print_L1B_SPH
    !  #]
  subroutine AsciiWrite_L1B_SPH(L1B_SPH, fileunit, prefix, error_flag)
    !  #[
    TYPE(L1B_SPH_type), pointer     :: L1B_SPH
    integer,            intent(in)  :: fileunit
    character(len=*),   intent(in)  :: prefix
    integer,            intent(out) :: error_flag

    ! local variable
    character(len=256) :: txt

    ! init
    error_flag = no_error

    IF (.not. associated(L1B_SPH)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//"[seems not associated]"
       return
    END IF

    txt = L1B_SPH%SPH_Descriptor
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Sph_Descriptor                  = "//trim(txt)

    txt = L1B_SPH%Intersect_Start_Lat
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Intersect_Start_Lat             = "//&
         trim(txt)//" [10-6DegN]"

    txt = L1B_SPH%Intersect_Start_Long
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Intersect_Start_Long            = "//&
         trim(txt)//" [10-6DegE]"

    txt = L1B_SPH%Intersect_Stop_Lat
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Intersect_Stop_Lat              = "//&
         trim(txt)//" [10-6DegN]"

    txt = L1B_SPH%Intersect_Stop_Long
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Intersect_Stop_Long             = "//&
         trim(txt)//" [10-6DegE]"

    txt = L1B_SPH%Sat_Track
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Sat_Track                       = "//&
         trim(txt)//" [deg]"

    ! Spare 1

    txt = L1B_SPH%Base_Laser_Frequency
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Base_Laser_Frequency            = "//&
         trim(txt)//" [GHz]"

    txt = L1B_SPH%N_Max
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%N_Max                           = "//trim(txt)

    txt = L1B_SPH%N_Max_Actual
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%N_Max_Actual                    = "//trim(txt)

    txt = L1B_SPH%Total_Num_of_Observations
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Total_Num_of_Observations       = "//trim(txt)

    txt = L1B_SPH%Total_Num_of_Measurements
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Total_Num_of_Measurements       = "//trim(txt)

    txt = L1B_SPH%Total_Num_of_Reference_Pulses
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Total_Num_of_Reference_Pulses   = "//trim(txt)

    ! Spare 2

    txt = L1B_SPH%Num_of_Mie_Obs_Used
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_of_Mie_Obs_Used             = "//trim(txt)

    txt = L1B_SPH%Num_of_Rayleigh_Obs_Used
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_of_Rayleigh_Obs_Used        = "//trim(txt)

    txt = L1B_SPH%Num_of_Mie_Meas_Used
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_of_Mie_Meas_Used            = "//trim(txt)

    txt = L1B_SPH%Num_of_Rayleigh_Meas_Used
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_of_Rayleigh_Meas_Used       = "//trim(txt)

    txt = L1B_SPH%Num_of_Mie_Ref_Pulses_Used
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_of_Mie_Ref_Pulses_Used      = "//trim(txt)

    txt = L1B_SPH%Num_of_Rayleigh_Ref_Pulses_Used
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_of_Rayleigh_Ref_Pulses_Used = "//trim(txt)

    ! Spare 3

    txt = L1B_SPH%Num_of_Mie_Zero_Wind_Detected
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_of_Mie_Zero_Wind_Detected   = "//trim(txt)

    txt = L1B_SPH%Num_of_Rayleigh_Zero_Wind_Det
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_of_Rayleigh_Zero_Wind_Det   = "//trim(txt)

    txt = L1B_SPH%Num_Mie_Meas_Ground_Echo_Det
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Mie_Meas_Ground_Echo_Det    = "//trim(txt)

    txt = L1B_SPH%Num_Rayl_Meas_Ground_Echo_Det
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Rayl_Meas_Ground_Echo_Det   = "//trim(txt)

    ! Spare 4

    txt = L1B_SPH%Tnum_of_Meas_Invalid
    IF (len_trim(txt).eq.0) txt = "[empty]"
     write(fileunit,"(a)",err=999) &
          trim(prefix)//"%Tnum_of_Meas_Invalid            = "//trim(txt)

    txt = L1B_SPH%Tnum_of_Pls_valid_st_flag_false
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Tnum_of_Pls_valid_st_flag_false  = "//trim(txt)

    txt = L1B_SPH%Tnum_of_Sat_Not_on_Target_Meas
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Tnum_of_Sat_Not_on_Target_Meas   = "//trim(txt)

    txt = L1B_SPH%Tnum_of_Corrupt_Mie_Meas_Bins
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Tnum_of_Corrupt_Mie_Meas_Bins    = "//trim(txt)

    txt = L1B_SPH%Tnum_of_Corrupt_Rayl_Meas_Bins
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Tnum_of_Corrupt_Rayl_Meas_Bins   = "//trim(txt)

    txt = L1B_SPH%Tnum_of_Corrupt_Mie_Ref_Pulses
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Tnum_of_Corrupt_Mie_Ref_Pulses   = "//trim(txt)

    txt = L1B_SPH%Tnum_of_Corr_Rayleigh_Ref_Pulss
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Tnum_of_Corr_Rayleigh_Ref_Pulss  = "//trim(txt)

    txt = L1B_SPH%NF_Order
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%NF_Order                         = "//trim(txt)

    ! Spare_5

    ! list of DSD's

    call AsciiWrite_DSD(L1B_SPH%Geolocation_DSD,fileunit,&
         trim(prefix)//"%Geolocation_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_DSD(L1B_SPH%Product_Conf_Data_DSD,fileunit,&
         trim(prefix)//"%Product_Conf_Data_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_DSD(L1B_SPH%Ground_Wind_Detection_DSD,fileunit,&
         trim(prefix)//"%Ground_Wind_Detection_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_DSD(L1B_SPH%Measurement_DSD,fileunit,&
         trim(prefix)//"%Measurement_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_DSD(L1B_SPH%Mie_Core_Params_DSD,fileunit,&
         trim(prefix)//"%Mie_Core_Params_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_DSD(L1B_SPH%Cal_DSD,fileunit,&
         trim(prefix)//"%Cal_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_DSD(L1B_SPH%Useful_Signal_DSD,fileunit,&
         trim(prefix)//"%Useful_Signal_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_DSD(L1B_SPH%Wind_Velocity_DSD,fileunit,&
         trim(prefix)//"%Wind_Velocity_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_DSD(L1B_SPH%Aeolus_L1A_Product_DSD,fileunit,&
         trim(prefix)//"%Aeolus_L1A_Product_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_DSD(L1B_SPH%Aeolus_MRC_DSD,fileunit,&
         trim(prefix)//"%Aeolus_MRC_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_DSD(L1B_SPH%Aeolus_RRC_DSD,fileunit,&
         trim(prefix)//"%Aeolus_RRC_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_DSD(L1B_SPH%Aeolus_ZWC_DSD,fileunit,&
         trim(prefix)//"%Aeolus_ZWC_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_DSD(L1B_SPH%L1B_Proc_Params_DSD,fileunit,&
         trim(prefix)//"%L1B_Proc_Params_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_DSD(L1B_SPH%Sat_Characterisation_DSD,fileunit,&
         trim(prefix)//"%Sat_Characterisation_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_DSD(L1B_SPH%Orbit_Scenario_File_DSD,fileunit,&
         trim(prefix)//"%Orbit_Scenario_File_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    if (associated(L1B_SPH%Digital_Elevation_Model_DSD)) then
       call AsciiWrite_DSD(L1B_SPH%Digital_Elevation_Model_DSD,fileunit,&
            trim(prefix)//"%Digital_Elevation_Model_DSD",error_flag)
       IF (error_flag .ne. no_error) return
    end if

    call AsciiWrite_DSD(L1B_SPH%Geoid_Model_DSD,fileunit,&
         trim(prefix)//"%Geoid_Model_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_DSD(L1B_SPH%HBE_DSD,fileunit,&
         trim(prefix)//"%HBE_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_DSD(L1B_SPH%RDB_DSD,fileunit,&
         trim(prefix)//"%RDB_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_DSD(L1B_SPH%DCMZ_DSD,fileunit,&
         trim(prefix)//"%DCMZ_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    return

999 call logmsg(log_error,"error writing to ascii output file")
   error_flag = error_writing_file

   return
    
 end subroutine AsciiWrite_L1B_SPH
    !  #]
  subroutine Delete_L1B_SPH(L1B_SPH)
    !  #[
    TYPE(L1B_SPH_type), pointer :: L1B_SPH

    IF (associated(L1B_SPH%Geolocation_DSD)) THEN
       deallocate(L1B_SPH%Geolocation_DSD)
       nullify(L1B_SPH%Geolocation_DSD)
    END IF

    IF (associated(L1B_SPH%Product_Conf_Data_DSD)) THEN
       deallocate(L1B_SPH%Product_Conf_Data_DSD)
       nullify(L1B_SPH%Product_Conf_Data_DSD)
    END IF

    IF (associated(L1B_SPH%Ground_Wind_Detection_DSD)) THEN
       deallocate(L1B_SPH%Ground_Wind_Detection_DSD)
       nullify(L1B_SPH%Ground_Wind_Detection_DSD)
    END IF

    IF (associated(L1B_SPH%Measurement_DSD)) THEN
       deallocate(L1B_SPH%Measurement_DSD)
       nullify(L1B_SPH%Measurement_DSD)
    END IF

    IF (associated(L1B_SPH%Mie_Core_Params_DSD)) THEN
       deallocate(L1B_SPH%Mie_Core_Params_DSD)
       nullify(L1B_SPH%Mie_Core_Params_DSD)
    END IF

    IF (associated(L1B_SPH%Cal_DSD)) THEN
       deallocate(L1B_SPH%Cal_DSD)
       nullify(L1B_SPH%Cal_DSD)
    END IF

    IF (associated(L1B_SPH%Useful_Signal_DSD)) THEN
       deallocate(L1B_SPH%Useful_Signal_DSD)
       nullify(L1B_SPH%Useful_Signal_DSD)
    END IF

    IF (associated(L1B_SPH%Wind_Velocity_DSD)) THEN
       deallocate(L1B_SPH%Wind_Velocity_DSD)
       nullify(L1B_SPH%Wind_Velocity_DSD)
    END IF

    IF (associated(L1B_SPH%Aeolus_L1A_Product_DSD)) THEN
       deallocate(L1B_SPH%Aeolus_L1A_Product_DSD)
       nullify(L1B_SPH%Aeolus_L1A_Product_DSD)
    END IF

    IF (associated(L1B_SPH%Aeolus_MRC_DSD)) THEN
       deallocate(L1B_SPH%Aeolus_MRC_DSD)
       nullify(L1B_SPH%Aeolus_MRC_DSD)
    END IF

    IF (associated(L1B_SPH%Aeolus_RRC_DSD)) THEN
       deallocate(L1B_SPH%Aeolus_RRC_DSD)
       nullify(L1B_SPH%Aeolus_RRC_DSD)
    END IF

    IF (associated(L1B_SPH%Aeolus_ZWC_DSD)) THEN
       deallocate(L1B_SPH%Aeolus_ZWC_DSD)
       nullify(L1B_SPH%Aeolus_ZWC_DSD)
    END IF

    IF (associated(L1B_SPH%L1B_Proc_Params_DSD)) THEN
       deallocate(L1B_SPH%L1B_Proc_Params_DSD)
       nullify(L1B_SPH%L1B_Proc_Params_DSD)
    END IF

    IF (associated(L1B_SPH%Sat_Characterisation_DSD)) THEN
       deallocate(L1B_SPH%Sat_Characterisation_DSD)
       nullify(L1B_SPH%Sat_Characterisation_DSD)
    END IF

    IF (associated(L1B_SPH%Orbit_Scenario_File_DSD)) THEN
       deallocate(L1B_SPH%Orbit_Scenario_File_DSD)
       nullify(L1B_SPH%Orbit_Scenario_File_DSD)
    END IF

    IF (associated(L1B_SPH%Digital_Elevation_Model_DSD)) THEN
       deallocate(L1B_SPH%Digital_Elevation_Model_DSD)
       nullify(L1B_SPH%Digital_Elevation_Model_DSD)
    END IF

    IF (associated(L1B_SPH%Geoid_Model_DSD)) THEN
       deallocate(L1B_SPH%Geoid_Model_DSD)
       nullify(L1B_SPH%Geoid_Model_DSD)
    END IF

    IF (associated(L1B_SPH%HBE_DSD)) THEN
       deallocate(L1B_SPH%HBE_DSD)
       nullify(L1B_SPH%HBE_DSD)
    END IF

    IF (associated(L1B_SPH%RDB_DSD)) THEN
       deallocate(L1B_SPH%RDB_DSD)
       nullify(L1B_SPH%RDB_DSD)
    END IF

    IF (associated(L1B_SPH%DCMZ_DSD)) THEN
       deallocate(L1B_SPH%DCMZ_DSD)
       nullify(L1B_SPH%DCMZ_DSD)
    END IF

  end subroutine Delete_L1B_SPH
    !  #]
  subroutine fill_L1B_SPH_items(L1B_SPH,&
       SPH_Descriptor, Intersect_Start_Lat, Intersect_Start_Long,&
       Intersect_Stop_Lat, Intersect_Stop_Long, Sat_Track,&
       Base_Laser_Frequency, N_Max, N_Max_Actual,&
       Total_Num_of_Observations, Total_Num_of_Measurements,&
       Total_Num_of_Reference_Pulses, Num_of_Mie_Obs_Used,&
       Num_of_Rayleigh_Obs_Used, Num_of_Mie_Meas_Used,&
       Num_of_Rayleigh_Meas_Used, Num_of_Mie_Ref_Pulses_Used,&
       Num_of_Rayleigh_Ref_Pulses_Used, Num_of_Mie_Zero_Wind_Detected,&
       Num_of_Rayleigh_Zero_Wind_Det, Num_Mie_Meas_Ground_Echo_Det,&
       Num_Rayl_Meas_Ground_Echo_Det, Tnum_of_Meas_Invalid,&
       Tnum_of_Pls_valid_st_flag_false, Tnum_of_Sat_Not_on_Target_Meas,&
       Tnum_of_Corrupt_Mie_Meas_Bins, Tnum_of_Corrupt_Rayl_Meas_Bins,&
       Tnum_of_Corrupt_Mie_Ref_Pulses, Tnum_of_Corr_Rayleigh_Ref_Pulss,&
       NF_Order, error_flag)
    !  #[
    TYPE(L1B_SPH_type), pointer :: L1B_SPH  ! filled on output
    
    character(len=maxlen_SPH_Descriptor) :: SPH_Descriptor
    integer(IntAl),  intent(in)          :: Intersect_Start_Lat  ! [10-6DegN]
    integer(IntAl),  intent(in)          :: Intersect_Start_Long ! [10-6DegE]
    integer(IntAl),  intent(in)          :: Intersect_Stop_Lat   ! [10-6DegN]
    integer(IntAl),  intent(in)          :: Intersect_Stop_Long  ! [10-6DegE]
    real(FAdoxy),    intent(in)          :: Sat_Track            ! [deg]
    real(FAdoxy),    intent(in)          :: Base_Laser_Frequency ! [GHz]
    integer(IntAl),  intent(in)          :: N_Max        ! array size
    integer(IntAl),  intent(in)          :: N_Max_Actual ! actual num meas. used
    integer(IntAl),  intent(in)          :: Total_Num_of_Observations
    integer(IntAl),  intent(in)          :: Total_Num_of_Measurements
    integer(IntAl),  intent(in)          :: Total_Num_of_Reference_Pulses
    integer(IntAl),  intent(in)          :: Num_of_Mie_Obs_Used
    integer(IntAl),  intent(in)          :: Num_of_Rayleigh_Obs_Used
    integer(IntAl),  intent(in)          :: Num_of_Mie_Meas_Used
    integer(IntAl),  intent(in)          :: Num_of_Rayleigh_Meas_Used
    integer(IntAl),  intent(in)          :: Num_of_Mie_Ref_Pulses_Used
    integer(IntAl),  intent(in)          :: Num_of_Rayleigh_Ref_Pulses_Used
    integer(IntAl),  intent(in)          :: Num_of_Mie_Zero_Wind_Detected
    integer(IntAl),  intent(in)          :: Num_of_Rayleigh_Zero_Wind_Det
    integer(IntAl),  intent(in)          :: Num_Mie_Meas_Ground_Echo_Det
    integer(IntAl),  intent(in)          :: Num_Rayl_Meas_Ground_Echo_Det
    integer(IntAl),  intent(in)          :: Tnum_of_Meas_Invalid
    integer(IntAl),  intent(in)          :: Tnum_of_Pls_valid_st_flag_false
    integer(IntAl),  intent(in)          :: Tnum_of_Sat_Not_on_Target_Meas
    integer(IntAl),  intent(in)          :: Tnum_of_Corrupt_Mie_Meas_Bins
    integer(IntAl),  intent(in)          :: Tnum_of_Corrupt_Rayl_Meas_Bins
    integer(IntAl),  intent(in)          :: Tnum_of_Corrupt_Mie_Ref_Pulses
    integer(IntAl),  intent(in)          :: Tnum_of_Corr_Rayleigh_Ref_Pulss
    integer(IntAl),  intent(in)          :: NF_Order
    integer,         intent(out)         :: error_flag    ! output

    ! local variables
    character(len=maxlen_IntAl)  :: txt_IntAl
    character(len=maxlen_FAdoxy) :: txt_FAdoxy

    ! local constants (for now)
    integer, parameter :: Allowed_N_Max = 67

    ! init
    error_flag = no_error
    
    call check_string_length(SPH_Descriptor,"Sph_Descriptor",&
                             maxlen_SPH_Descriptor,"Fill_L1B_SPH_items") 
    L1B_SPH%SPH_Descriptor = SPH_Descriptor

    call SetIntAl(Intersect_Start_Lat,L1B_SPH%Intersect_Start_Lat,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Intersect_Start_Long,L1B_SPH%Intersect_Start_Long,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Intersect_Stop_Lat,L1B_SPH%Intersect_Stop_Lat,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Intersect_Stop_Long,L1B_SPH%Intersect_Stop_Long,error_flag)
    IF (error_flag .ne. no_error) return

    IF (Sat_Track .lt. -360. .or. Sat_Track .gt. 360.) THEN
       call SetFAdoFull_or_Missing(Sat_Track,txt_FAdoxy,error_flag)
       IF (error_flag .ne. no_error) return
       call logmsg(log_warn,"WARNING in Fill_L1B_SPH_items(): "//&
            "Sat_Track ="//trim(txt_FAdoxy),realacc_precision=12)
    END IF
    call SetFAdo76(Sat_Track,L1B_SPH%Sat_Track,error_flag)
    IF (error_flag .ne. no_error) return
    
    call SetFAdo76(Base_Laser_Frequency,L1B_SPH%Base_Laser_Frequency,error_flag)
    IF (error_flag .ne. no_error) return

    IF ( (N_Max .lt. 0) .or. &
         (N_Max .gt. Allowed_N_Max) ) THEN
       call SetIntAl(N_Max,txt_IntAl,error_flag)
       IF (error_flag .ne. no_error) return
       call logmsg(log_warn,"WARNING in Fill_L1B_SPH_items(): "//&
            "unlikely value N_Max = "//trim(txt_IntAl))
    END IF
    call SetIntAl(N_Max,L1B_SPH%N_Max,error_flag)
    IF (error_flag .ne. no_error) return

    IF ( (N_Max_Actual .lt. 0) .or. &
         (N_Max_Actual .gt. N_Max) ) THEN
       call SetIntAl(N_Max_Actual,txt_IntAl,error_flag)
       IF (error_flag .ne. no_error) return
       call logmsg(log_warn,"WARNING in Fill_L1B_SPH_items(): "//&
            "unlikely value N_Max = "//trim(txt_IntAl))
    END IF
    call SetIntAl(N_Max_Actual,L1B_SPH%N_Max_Actual,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Total_Num_of_Observations,&
         L1B_SPH%Total_Num_of_Observations,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Total_Num_of_Measurements,&
         L1B_SPH%Total_Num_of_Measurements,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Total_Num_of_Reference_Pulses,&
         L1B_SPH%Total_Num_of_Reference_Pulses,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Num_of_Mie_Obs_Used,&
         L1B_SPH%Num_of_Mie_Obs_Used,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Num_of_Rayleigh_Obs_Used,&
         L1B_SPH%Num_of_Rayleigh_Obs_Used,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Num_of_Mie_Meas_Used,&
         L1B_SPH%Num_of_Mie_Meas_Used,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Num_of_Rayleigh_Meas_Used,&
         L1B_SPH%Num_of_Rayleigh_Meas_Used,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Num_of_Mie_Ref_Pulses_Used,&
         L1B_SPH%Num_of_Mie_Ref_Pulses_Used,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Num_of_Rayleigh_Ref_Pulses_Used,&
         L1B_SPH%Num_of_Rayleigh_Ref_Pulses_Used,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Num_of_Mie_Zero_Wind_Detected,&
         L1B_SPH%Num_of_Mie_Zero_Wind_Detected,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Num_of_Rayleigh_Zero_Wind_Det,&
         L1B_SPH%Num_of_Rayleigh_Zero_Wind_Det,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Num_Mie_Meas_Ground_Echo_Det,&
         L1B_SPH%Num_Mie_Meas_Ground_Echo_Det,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Num_Rayl_Meas_Ground_Echo_Det,&
         L1B_SPH%Num_Rayl_Meas_Ground_Echo_Det,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Tnum_of_Meas_Invalid,&
         L1B_SPH%Tnum_of_Meas_Invalid,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Tnum_of_Pls_valid_st_flag_false,&
         L1B_SPH%Tnum_of_Pls_valid_st_flag_false,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Tnum_of_Sat_Not_on_Target_Meas,&
         L1B_SPH%Tnum_of_Sat_Not_on_Target_Meas,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Tnum_of_Corrupt_Mie_Meas_Bins,&
         L1B_SPH%Tnum_of_Corrupt_Mie_Meas_Bins,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Tnum_of_Corrupt_Rayl_Meas_Bins,&
         L1B_SPH%Tnum_of_Corrupt_Rayl_Meas_Bins,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Tnum_of_Corrupt_Mie_Ref_Pulses,&
         L1B_SPH%Tnum_of_Corrupt_Mie_Ref_Pulses,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(Tnum_of_Corr_Rayleigh_Ref_Pulss,&
         L1B_SPH%Tnum_of_Corr_Rayleigh_Ref_Pulss,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAl(NF_Order,L1B_SPH%NF_Order,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine fill_L1B_SPH_items
    !  #]
  subroutine Copy_L1B_SPH_to_xml_tree(L1B_SPH, path_in, xml_tree, error_flag)
    !  #[
    TYPE(L1B_SPH_type),  pointer     :: L1B_SPH     ! input
    character(len=*),    intent(in)  :: path_in
    TYPE(xml_node_type), pointer     :: xml_tree    ! points to updated struct
    integer,             intent(out) :: error_flag  ! result

    ! local variables
    character(len=max_str_len) :: path
    character(len=max_str_len) :: path_dsd
    integer                    :: which_DSD
    character(len=max_str_len) :: dsd_count_string

    ! init
    error_flag = no_error

    ! add the <Specific_Product_Header></Specific_Product_Header> tags
    path = trim(path_in)//"/"//ee_vh_name
    call xml_tree_add_child(xml_tree,path,ee_sph_name,error_flag)
    IF (error_flag .ne. no_error) return

    ! fill all items inside the L1B_SPH
    call xml_add_SPH_item(xml_tree, path_in, "Sph_Descriptor",&
                          L1B_SPH%SPH_Descriptor, error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Intersect_Start_Lat",&
                          Remove_Plus_Sign(L1B_SPH%Intersect_Start_Lat),&
                          error_flag, phys_unit='10-6DegN')
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Intersect_Start_Long",&
                          Remove_Plus_Sign(L1B_SPH%Intersect_Start_Long),&
                          error_flag, phys_unit='10-6DegE')
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Intersect_Stop_Lat",&
                          Remove_Plus_Sign(L1B_SPH%Intersect_Stop_Lat),&
                          error_flag, phys_unit='10-6DegN')
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Intersect_Stop_Long",&
                          Remove_Plus_Sign(L1B_SPH%Intersect_Stop_Long),&
                          error_flag, phys_unit='10-6DegE')
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Sat_Track",&
                          Remove_Plus_Sign(L1B_SPH%Sat_Track),&
                          error_flag, phys_unit='deg')
    IF (error_flag .ne. no_error) return

    ! Spare_1
    call xml_add_SPH_item(xml_tree, path_in,"Spare_1",&
                          newline,error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Base_Laser_Frequency",&
                          Remove_Plus_Sign(L1B_SPH%Base_Laser_Frequency),&
                          error_flag, phys_unit='GHz')
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "N_Max",&
                          Remove_Plus_Sign(L1B_SPH%N_Max),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "N_Max_Actual",&
                          Remove_Plus_Sign(L1B_SPH%N_Max_Actual),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Total_Num_of_Observations",&
                          Remove_Plus_Sign(L1B_SPH%Total_Num_of_Observations),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Total_Num_of_Measurements",&
                          Remove_Plus_Sign(L1B_SPH%Total_Num_of_Measurements),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Total_Num_of_Reference_Pulses",&
                          Remove_Plus_Sign(L1B_SPH%Total_Num_of_Reference_Pulses),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    ! Spare_2
    call xml_add_SPH_item(xml_tree, path_in,"Spare_2",&
                          newline,error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Mie_Observations_Used",&
                          Remove_Plus_Sign(L1B_SPH%Num_of_Mie_Obs_Used),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Rayleigh_Observations_Used",&
                          Remove_Plus_Sign(L1B_SPH%Num_of_Rayleigh_Obs_Used),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Mie_Measurements_Used",&
                          Remove_Plus_Sign(L1B_SPH%Num_of_Mie_Meas_Used),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Rayleigh_Measurements_Used",&
                          Remove_Plus_Sign(L1B_SPH%Num_of_Rayleigh_Meas_Used),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Mie_Reference_Pulses_Used",&
                          Remove_Plus_Sign(L1B_SPH%Num_of_Mie_Ref_Pulses_Used),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Rayleigh_Reference_Pulses_Used",&
                          Remove_Plus_Sign(L1B_SPH%Num_of_Rayleigh_Ref_Pulses_Used),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    ! Spare_3
    call xml_add_SPH_item(xml_tree, path_in,"Spare_3",newline,error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Mie_Zero_Wind_Detected",&
                          Remove_Plus_Sign(L1B_SPH%Num_of_Mie_Zero_Wind_Detected),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Rayleigh_Zero_Wind_Detected",&
                          Remove_Plus_Sign(L1B_SPH%Num_of_Rayleigh_Zero_Wind_Det),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, &
                          "Num_Mie_Measurements_Ground_Echo_Detected",&
                          Remove_Plus_Sign(L1B_SPH%Num_Mie_Meas_Ground_Echo_Det),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, &
                          "Num_Rayleigh_Measurements_Ground_Echo_Detected",&
                          Remove_Plus_Sign(L1B_SPH%Num_Rayl_Meas_Ground_Echo_Det),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    ! Spare_4
    call xml_add_SPH_item(xml_tree, path_in,"Spare_4",newline,error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, &
                          "Total_Num_of_Measurement_Invalid",&
                          Remove_Plus_Sign(L1B_SPH%Tnum_of_Meas_Invalid),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, &
                          "Total_Num_of_Pulse_Validity_Status_Flag_False",&
                          Remove_Plus_Sign(L1B_SPH%Tnum_of_Pls_valid_st_flag_false),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, &
                          "Total_Num_of_Sat_Not_on_Target_Measurements",&
                          Remove_Plus_Sign(L1B_SPH%Tnum_of_Sat_Not_on_Target_Meas),&
                          error_flag )
    IF (error_flag .ne. no_error) return


    call xml_add_SPH_item(xml_tree, path_in, &
                          "Total_Num_of_Corrupt_Mie_Measurement_Bins",&
                          Remove_Plus_Sign(L1B_SPH%Tnum_of_Corrupt_Mie_Meas_Bins),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, &
                          "Total_Num_of_Corrupt_Rayleigh_Measurement_Bins",&
                          Remove_Plus_Sign(L1B_SPH%Tnum_of_Corrupt_Rayl_Meas_Bins),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, &
                          "Total_Num_of_Corrupt_Mie_Reference_Pulses",&
                          Remove_Plus_Sign(L1B_SPH%Tnum_of_Corrupt_Mie_Ref_Pulses),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, &
                          "Total_Num_of_Corrupt_Rayleigh_Reference_Pulses",&
                          Remove_Plus_Sign(L1B_SPH%Tnum_of_Corr_Rayleigh_Ref_Pulss),&
                          error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "NF_Order",&
                          Remove_Plus_Sign(L1B_SPH%NF_Order), error_flag )
    IF (error_flag .ne. no_error) return

    ! Spare_5
    call xml_add_SPH_item(xml_tree, path_in,"Spare_5",newline,error_flag)
    IF (error_flag .ne. no_error) return

    ! add the <List_of_DSDs></List_of_DSDs> tags
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name
    call xml_tree_add_child(xml_tree,path,"List_of_Dsds",error_flag)
    IF (error_flag .ne. no_error) return

    dsd_count_string = Num_DSD_string_L1B
    path_dsd = trim(path)//"/List_of_Dsds"
    call xml_tree_add_and_set_attribute(xml_tree,path_dsd,"count",&
                                        trim(dsd_count_string),&
                                        error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = 0

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%Geolocation_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%Product_Conf_Data_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%Ground_Wind_Detection_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%Measurement_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%Mie_Core_Params_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%Cal_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%Useful_Signal_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%Wind_Velocity_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%Aeolus_L1A_Product_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%Aeolus_MRC_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%Aeolus_RRC_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%Aeolus_ZWC_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%L1B_Proc_Params_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%Sat_Characterisation_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%Orbit_Scenario_File_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%Digital_Elevation_Model_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%Geoid_Model_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%HBE_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%RDB_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L1B_SPH%DCMZ_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Copy_L1B_SPH_to_xml_tree
    !  #]
  subroutine Get_L1B_SPH_from_xml_tree(xml_tree, path_in, L1B_SPH, error_flag)
    !  #[ read the specific product header (XML values)

    TYPE(xml_node_type), pointer     :: xml_tree         ! input
    character(len=*),    intent(in)  :: path_in          ! input
    TYPE(L1B_SPH_type),  pointer     :: L1B_SPH          ! result
    integer,             intent(out) :: error_flag       ! output

    ! local variables
    character(len=max_str_len) :: path
    character(len=max_str_len) :: text
    character(len=max_str_len) :: attr_value
    character(len=10)          :: expected_unit
    character(len=2)           :: expected_dsd_count
    integer                    :: AllocStatus
    integer                    :: which_DSD

    ! init
    error_flag = no_error

    IF (.not. associated(L1B_SPH)) THEN
       call logmsg(log_error,"ERROR in Get_L1B_SPH_from_xml_tree(): "//&
            "the pointer L1B_SPH seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_L1B_SPH_from_xml_tree(): "//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !----------------------------------!
    ! copying the L1B_SPH XML elements !
    !----------------------------------!

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Sph_Descriptor"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%SPH_Descriptor = &
         check_length_xml_item(text,path,maxlen_SPH_Descriptor,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Intersect_Start_Lat"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Intersect_Start_Lat = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    ! check the unit
    expected_unit = '10-6DegN'
    call Check_Unit_from_xml_tree(xml_tree,path,&
                                  expected_unit, error_flag)
    IF (error_flag .ne. no_error) return

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Intersect_Start_Long"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Intersect_Start_Long = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    ! check the unit
    expected_unit = '10-6DegE'
    call Check_Unit_from_xml_tree(xml_tree,path,&
                                  expected_unit, error_flag)
    IF (error_flag .ne. no_error) return

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Intersect_Stop_Lat"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Intersect_Stop_Lat = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    ! check the unit
    expected_unit = '10-6DegN'
    call Check_Unit_from_xml_tree(xml_tree,path,&
                                  expected_unit, error_flag)
    IF (error_flag .ne. no_error) return

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Intersect_Stop_Long"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Intersect_Stop_Long = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    ! check the unit
    expected_unit = '10-6DegE'
    call Check_Unit_from_xml_tree(xml_tree,path,&
                                  expected_unit, error_flag)
    IF (error_flag .ne. no_error) return

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Sat_Track"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Sat_Track = &
         check_length_xml_item(text,path,maxlen_FAdoxy,&
                               "Get_L1B_SPH_from_xml_tree")

    ! Spare_1: no need to read this one

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Base_Laser_Frequency"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Base_Laser_Frequency = &
         check_length_xml_item(text,path,maxlen_FAdoxy,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/N_Max"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%N_Max = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/N_Max_Actual"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%N_Max_Actual = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Observations"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Total_Num_of_Observations = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Measurements"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Total_Num_of_Measurements = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Reference_Pulses"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Total_Num_of_Reference_Pulses = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    ! Spare_2: no need to read this one

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Mie_Observations_Used"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Num_of_Mie_Obs_Used = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Rayleigh_Observations_Used"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Num_of_Rayleigh_Obs_Used = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Mie_Measurements_Used"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Num_of_Mie_Meas_Used = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Rayleigh_Measurements_Used"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Num_of_Rayleigh_Meas_Used = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Mie_Reference_Pulses_Used"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Num_of_Mie_Ref_Pulses_Used = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Rayleigh_Reference_Pulses_Used"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Num_of_Rayleigh_Ref_Pulses_Used = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    ! Spare_3: no need to read this one

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Mie_Zero_Wind_Detected"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Num_of_Mie_Zero_Wind_Detected = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Rayleigh_Zero_Wind_Detected"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Num_of_Rayleigh_Zero_Wind_Det = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Mie_Measurements_Ground_Echo_Detected"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Num_Mie_Meas_Ground_Echo_Det = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Rayleigh_Measurements_Ground_Echo_Detected"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Num_Rayl_Meas_Ground_Echo_Det = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    ! Spare_4: no need to read this one

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Measurement_Invalid"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Tnum_of_Meas_Invalid = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Pulse_Validity_Status_Flag_False"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Tnum_of_Pls_valid_st_flag_false = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Sat_Not_on_Target_Measurements"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Tnum_of_Sat_Not_on_Target_Meas = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Corrupt_Mie_Measurement_Bins"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Tnum_of_Corrupt_Mie_Meas_Bins = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Corrupt_Rayleigh_Measurement_Bins"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Tnum_of_Corrupt_Rayl_Meas_Bins = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Corrupt_Mie_Reference_Pulses"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Tnum_of_Corrupt_Mie_Ref_Pulses = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Total_Num_of_Corrupt_Rayleigh_Reference_Pulses"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%Tnum_of_Corr_Rayleigh_Ref_Pulss = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    path  =trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/NF_Order"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L1B_SPH%NF_Order = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L1B_SPH_from_xml_tree")

    ! Spare_5: no need to read this one

    ! check the count arribute for the List_of_Dsds tag
    expected_dsd_count = "20"
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//"/List_of_Dsds"

    call xml_tree_read_string_attribute(xml_tree,path,"count",attr_value,&
                                        error_flag)
    IF (error_flag .ne. no_error) return
    
    if (trim(attr_value) .ne. trim(expected_dsd_count)) then
       call logmsg(log_error,"ERROR in count attribute for List_of_Dsds:"//&
            "expected count ["//trim(expected_dsd_count)//&
            "] differs from actual count ["//trim(attr_value)//"]")
       error_flag = error_reading_file
       return
    end if

    which_DSD = 0
    !  #[ DSD 1 Geolocation_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%Geolocation_DSD)) THEN
       allocate(L1B_SPH%Geolocation_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L1B_SPH%Geolocation_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%Geolocation_DSD,which_DSD,&
                               L1B_DS_Name_Geolocation_ADS, &
                               L1B_DS_Type_Geolocation_ADS, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 2 Product_Conf_Data_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%Product_Conf_Data_DSD)) THEN
       allocate(L1B_SPH%Product_Conf_Data_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L1B_SPH%Product_Conf_Data_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%Product_Conf_Data_DSD,which_DSD,&
                               L1B_DS_Name_Prod_Conf_Data_ADS, &
                               L1B_DS_Type_Prod_Conf_Data_ADS, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 3 Ground_Wind_Detection_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%Ground_Wind_Detection_DSD)) THEN
       allocate(L1B_SPH%Ground_Wind_Detection_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L1B_SPH%Ground_Wind_Detection_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%Ground_Wind_Detection_DSD,which_DSD,&
                               L1B_DS_Name_Ground_Wind_Det_ADS, &
                               L1B_DS_Type_Ground_Wind_Det_ADS, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 4 Measurement_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%Measurement_DSD)) THEN
       allocate(L1B_SPH%Measurement_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L1B_SPH%Measurement_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%Measurement_DSD,which_DSD,&
                               L1B_DS_Name_Measurement_ADS, &
                               L1B_DS_Type_Measurement_ADS, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 5 Mie_Core_Params_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%Mie_Core_Params_DSD)) THEN
       allocate(L1B_SPH%Mie_Core_Params_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF
       
       call Init_DSD(L1B_SPH%Mie_Core_Params_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF
    
    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%Mie_Core_Params_DSD,which_DSD,&
                               L1B_DS_Name_Mie_Core_Pars_GADS, &
                               L1B_DS_Type_Mie_Core_Pars_GADS, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 6 Cal_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%Cal_DSD)) THEN
       allocate(L1B_SPH%Cal_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L1B_SPH%Cal_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%Cal_DSD,which_DSD,&
                               L1B_DS_Name_Calibr_Char_GADS, &
                               L1B_DS_Type_Calibr_Char_GADS, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 7 Useful_Signal_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%Useful_Signal_DSD)) THEN
       allocate(L1B_SPH%Useful_Signal_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L1B_SPH%Useful_Signal_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%Useful_Signal_DSD,which_DSD,&
                               L1B_DS_Name_Useful_Signal_DSD, &
                               L1B_DS_Type_Useful_Signal_DSD, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 8 Wind_Velocity_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%Wind_Velocity_DSD)) THEN
       allocate(L1B_SPH%Wind_Velocity_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L1B_SPH%Wind_Velocity_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%Wind_Velocity_DSD,which_DSD,&
                               L1B_DS_Name_Wind_Velocity_MDS, &
                               L1B_DS_Type_Wind_Velocity_MDS, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 9 Aeolus_L1A_Product_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%Aeolus_L1A_Product_DSD)) THEN
       allocate(L1B_SPH%Aeolus_L1A_Product_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L1B_SPH%Aeolus_L1A_Product_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%Aeolus_L1A_Product_DSD,which_DSD,&
                               L1B_DS_Name_Aeolus_L1AP, &
                               L1B_DS_Type_Aeolus_L1AP, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 10 Aeolus_MRC_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%Aeolus_MRC_DSD)) THEN
       allocate(L1B_SPH%Aeolus_MRC_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L1B_SPH%Aeolus_MRC_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%Aeolus_MRC_DSD,which_DSD,&
                               L1B_DS_Name_Aeolus_MRC, &
                               L1B_DS_Type_Aeolus_MRC, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 11 Aeolus_RRC_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%Aeolus_RRC_DSD)) THEN
       allocate(L1B_SPH%Aeolus_RRC_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L1B_SPH%Aeolus_RRC_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%Aeolus_RRC_DSD,which_DSD,&
                               L1B_DS_Name_Aeolus_RRC, &
                               L1B_DS_Type_Aeolus_RRC, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 12 Aeolus_ZWC_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%Aeolus_ZWC_DSD)) THEN
       allocate(L1B_SPH%Aeolus_ZWC_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L1B_SPH%Aeolus_ZWC_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%Aeolus_ZWC_DSD,which_DSD,&
                               L1B_DS_Name_Aeolus_ZWC, &
                               L1B_DS_Type_Aeolus_ZWC, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 13 L1B_Proc_Params_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%L1B_Proc_Params_DSD)) THEN
       allocate(L1B_SPH%L1B_Proc_Params_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L1B_SPH%L1B_Proc_Params_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%L1B_Proc_Params_DSD,which_DSD,&
                               L1B_DS_Name_L1B_Proc_Pars, &
                               L1B_DS_Type_L1B_Proc_Pars, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 14 Sat_Characterisation_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%Sat_Characterisation_DSD)) THEN
       allocate(L1B_SPH%Sat_Characterisation_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L1B_SPH%Sat_Characterisation_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%Sat_Characterisation_DSD,which_DSD,&
                               L1B_DS_Name_Sat_Char, &
                               L1B_DS_Type_Sat_Char, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 15 Orbit_Scenario_File_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%Orbit_Scenario_File_DSD)) THEN
       allocate(L1B_SPH%Orbit_Scenario_File_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L1B_SPH%Orbit_Scenario_File_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%Orbit_Scenario_File_DSD,which_DSD,&
                               L1B_DS_Name_Orbit_Scenario_File, &
                               L1B_DS_Type_Orbit_Scenario_File, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 16 Digital_Elevation_Model_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%Digital_Elevation_Model_DSD)) THEN
       allocate(L1B_SPH%Digital_Elevation_Model_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF
       
       call Init_DSD(L1B_SPH%Digital_Elevation_Model_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF
       
    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%Digital_Elevation_Model_DSD,which_DSD,&
                               L1B_DS_Name_DEM, &
                               L1B_DS_Type_DEM, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 17 Geoid_Model_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%Geoid_Model_DSD)) THEN
       allocate(L1B_SPH%Geoid_Model_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L1B_SPH%Geoid_Model_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%Geoid_Model_DSD,which_DSD,&
                               L1B_DS_Name_Geoid_Model, &
                               L1B_DS_Type_Geoid_Model, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 18 HBE_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%HBE_DSD)) THEN
       allocate(L1B_SPH%HBE_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L1B_SPH%HBE_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%HBE_DSD,which_DSD,&
                               L1B_DS_Name_HBE, &
                               L1B_DS_Type_HBE, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 19 RDB_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%RDB_DSD)) THEN
       allocate(L1B_SPH%RDB_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF
  
       call Init_DSD(L1B_SPH%RDB_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF
    
    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L1B_SPH%RDB_DSD,which_DSD,&
                               L1B_DS_Name_RDB, &
                               L1B_DS_Type_RDB, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 20 DCMZ_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L1B_SPH%DCMZ_DSD)) THEN
       allocate(L1B_SPH%DCMZ_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return 
       END IF
  
       call Init_DSD(L1B_SPH%DCMZ_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF
    
    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&   
                               L1B_SPH%DCMZ_DSD,which_DSD,&
                               L1B_DS_Name_DCMZ, &
                               L1B_DS_Type_DCMZ, &
                               error_flag)
    IF (error_flag .ne. no_error) return
    !  #]

    return

  end subroutine Get_L1B_SPH_from_xml_tree
    !  #]
  !---------------------------------
  subroutine Write_L1B_SPH_to_KVT(L1B_SPH, fileunit, error_flag)
    !  #[ write the specific product header (KVT values)
    TYPE(L1B_SPH_type), pointer     :: L1B_SPH      ! input
    !integer,            intent(in)  :: fileunit     ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in)  :: fileunit
    integer,            intent(out) :: error_flag   ! output

    ! local variables
    character(len=64) :: var_name
    character(len=64) :: var_value
    character(len=64) :: phys_unit
    integer           :: max_value_length
    integer(i8_)      :: begpos,endpos
    integer(IntAl)    :: size_SPH_calc
    !integer(IntAl)    :: num_value_IntAl
    !real(FAdoxy)      :: num_value_FAdoxy
    !character(len=maxlen_IntAl)  :: str_value_IntAl
    character(len=maxlen_IntAl)  :: verified_str_value_IntAl
    !character(len=maxlen_FAdo76) :: str_value_FAdo76
    character(len=maxlen_FAdo76) :: verified_str_value_FAdo76
    character(len=30) :: txt_size1, txt_size2

    !---------------------------------
    ! writing the L1B SPH KVT elements
    !---------------------------------

    ! init
    error_flag = no_error

    IF (.not. associated(L1B_SPH)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_SPH_KVT(): "//&
            "The pointer to this SPH seems not associated !!")
       error_flag = error_programming
       return
    END IF

    ! save start position
    !inquire(unit=fileunit,nextrec=begpos)
    call GetFilePointer(fileunit,begpos,error_flag)
    IF (error_flag .ne. no_error) goto 998

    !  #[ SPH_Descriptor 
    var_name="SPH_DESCRIPTOR"
    var_value=L1B_SPH%SPH_Descriptor
    max_value_length=maxlen_SPH_Descriptor ! =28
    call write_kvt_string(fileunit,var_name,var_value,max_value_length,&
                          error_flag,use_quotes=.true.)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Intersect_Start_Lat
    var_name="INTERSECT_START_LAT"
    max_value_length=maxlen_IntAl  ! =11
    phys_unit="10-6DegN"
    call verify_correct_kvt_format(L1B_SPH%Intersect_Start_Lat,'IntAl',&
         'L1B_SPH%Intersect_Start_Lat',verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl,&
                          max_value_length,error_flag, &
                          phys_unit=phys_unit)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Intersect_Start_Lat
    var_name="INTERSECT_START_LONG"
    max_value_length=maxlen_IntAl  ! =11
    phys_unit="10-6DegE"
    call verify_correct_kvt_format(L1B_SPH%Intersect_Start_Long,'IntAl',&
         'L1B_SPH%Intersect_Start_Long',verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl,&
                          max_value_length,error_flag, &
                          phys_unit=phys_unit)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Intersect_Stop_Lat
    var_name="INTERSECT_STOP_LAT"
    max_value_length=maxlen_IntAl  ! =11
    phys_unit="10-6DegN"
    call verify_correct_kvt_format(L1B_SPH%Intersect_Stop_Lat,'IntAl',&
         'L1B_SPH%Intersect_Stop_Lat',verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl,&
                          max_value_length,error_flag, &
                          phys_unit=phys_unit)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Intersect_Stop_Lat
    var_name="INTERSECT_STOP_LONG"
    max_value_length=maxlen_IntAl  ! =11
    phys_unit="10-6DegE"
    call verify_correct_kvt_format(L1B_SPH%Intersect_Stop_Long,'IntAl',&
         'L1B_SPH%Intersect_Stop_Long',verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl,&
                          max_value_length,error_flag, &
                          phys_unit=phys_unit)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Sat_Track
    var_name="SAT_TRACK"
    max_value_length=maxlen_FAdo76  ! =15
    phys_unit="deg"
    call verify_correct_kvt_format(L1B_SPH%Sat_Track,'FAdo76',&
         'L1B_SPH%Sat_Track',verified_str_value_FAdo76,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_FAdo76,&
                          max_value_length,error_flag, &
                          phys_unit=phys_unit)
    IF (error_flag .ne. no_error) goto 998
    !  #]

    !  #[ Spare_1: this is a spare value without content
    max_value_length = 50
    call write_spare_kvt_string(fileunit,max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]

    !  #[ Base_Laser_Frequency
    var_name="BASE_LASER_FREQUENCY"
    max_value_length=maxlen_FAdo76  ! =15
    phys_unit="GHz"
    call verify_correct_kvt_format(L1B_SPH%Base_Laser_Frequency,'FAdo76',&
         'L1B_SPH%Base_Laser_Frequency',verified_str_value_FAdo76,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_FAdo76,&
                          max_value_length,error_flag, &
                          phys_unit=phys_unit)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ N_Max
    var_name="N_MAX"
    max_value_length=maxlen_IntAl  ! =11
    phys_unit="10-6DegE"
    call verify_correct_kvt_format(L1B_SPH%N_Max,'IntAl',&
         'L1B_SPH%N_Max',verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ N_Max_Actual
    var_name="N_MAX_ACTUAL"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%N_Max_Actual,'IntAl',&
         'L1B_SPH%N_Max_Actual',verified_str_value_IntAl,&
         error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Total_Num_of_Observations
    var_name="TOTAL_NUM_OF_OBSERVATIONS"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Total_Num_of_Observations,'IntAl',&
         'L1B_SPH%Total_Num_of_Observations',verified_str_value_IntAl,&
         error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Total_Num_of_Measurements
    var_name="TOTAL_NUM_OF_MEASUREMENTS"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Total_Num_of_Measurements,'IntAl',&
         'L1B_SPH%Total_Num_of_Measurements',verified_str_value_IntAl,&
         error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Total_Num_of_Reference_Pulses
    var_name="TOTAL_NUM_OF_REFERENCE_PULSES"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Total_Num_of_Reference_Pulses,&
         'IntAl','L1B_SPH%Total_Num_of_Reference_Pulses',&
         verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]

    !  #[ Spare_2: this is a spare value without content
    max_value_length = 50
    call write_spare_kvt_string(fileunit,max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    
    !  #[ Num_of_Mie_Obs_Used
    var_name="NUM_MIE_OBSERVATIONS_USED"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Num_of_Mie_Obs_Used,'IntAl',&
         'L1B_SPH%Num_of_Mie_Obs_Used',verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_of_Rayleigh_Obs_Used
    var_name="NUM_RAYLEIGH_OBSERVATIONS_USED"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Num_of_Rayleigh_Obs_Used,'IntAl',&
         'L1B_SPH%Num_of_Rayleigh_Obs_Used',&
         verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_of_Mie_Meas_Used
    var_name="NUM_MIE_MEASUREMENTS_USED"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Num_of_Mie_Meas_Used,'IntAl',&
         'L1B_SPH%Num_of_Mie_Meas_Used',verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_of_Rayleigh_Meas_Used
    var_name="NUM_RAYLEIGH_MEASUREMENTS_USED"
    var_value=L1B_SPH%Num_of_Rayleigh_Meas_Used
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Num_of_Rayleigh_Meas_Used,'IntAl',&
         'L1B_SPH%Num_of_Rayleigh_Meas_Used',&
         verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_of_Mie_Ref_Pulses_Used
    var_name="NUM_MIE_REFERENCE_PULSES_USED"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Num_of_Mie_Ref_Pulses_Used,'IntAl',&
         'L1B_SPH%Num_of_Mie_Ref_Pulses_Used',&
         verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_of_Rayleigh_Ref_Pulses_Used
    var_name="NUM_RAYLEIGH_REFERENCE_PULSES_USED"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Num_of_Rayleigh_Ref_Pulses_Used,&
         'IntAl','L1B_SPH%Num_of_Rayleigh_Ref_Pulses_Used',&
         verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]

    !  #[ Spare_3: this is a spare value without content
    max_value_length = 100
    call write_spare_kvt_string(fileunit,max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]

    !  #[ Num_of_Mie_Zero_Wind_Detected
    var_name="NUM_MIE_ZERO_WIND_DETECTED"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Num_of_Mie_Zero_Wind_Detected,&
         'IntAl','L1B_SPH%Num_of_Mie_Zero_Wind_Detected',&
         verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_of_Rayleigh_Zero_Wind_Det
    var_name="NUM_RAYLEIGH_ZERO_WIND_DETECTED"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Num_of_Rayleigh_Zero_Wind_Det,&
         'IntAl','L1B_SPH%Num_of_Rayleigh_Zero_Wind_Det',&
         verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Mie_Meas_Ground_Echo_Det
    var_name="NUM_MIE_MEASUREMENTS_GROUND_ECHO_DETECTED"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Num_Mie_Meas_Ground_Echo_Det,&
         'IntAl','L1B_SPH%Num_Mie_Meas_Ground_Echo_Det',&
         verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Rayl_Meas_Ground_Echo_Det
    var_name="NUM_RAYLEIGH_MEASUREMENTS_GROUND_ECHO_DETECTED"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Num_Rayl_Meas_Ground_Echo_Det,&
         'IntAl','L1B_SPH%Num_Rayl_Meas_Ground_Echo_Det',&
         verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]

    !  #[ Spare_4: this is a spare value without content
    max_value_length = 100
    call write_spare_kvt_string(fileunit,max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]

    !  #[ Tnum_of_Meas_Invalid
    var_name="TOTAL_NUM_OF_MEASUREMENT_INVALID"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Tnum_of_Meas_Invalid,&
         'IntAl','L1B_SPH%Tnum_of_Meas_Invalid',&
         verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Tnum_of_Pls_valid_st_flag_false
    var_name="TOTAL_NUM_OF_PULSE_VALIDITY_STATUS_FLAG_FALSE"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Tnum_of_Pls_valid_st_flag_false,&
         'IntAl','L1B_SPH%Tnum_of_Pls_valid_st_flag_false',&
         verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Tnum_of_Sat_Not_on_Target_Meas
    var_name="TOTAL_NUM_OF_SAT_NOT_ON_TARGET_MEASUREMENTS"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Tnum_of_Sat_Not_on_Target_Meas,&
         'IntAl','L1B_SPH%Tnum_of_Sat_Not_on_Target_Meas',&
         verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Tnum_of_Corrupt_Mie_Meas_Bins
    var_name="TOTAL_NUM_OF_CORRUPT_MIE_MEASUREMENT_BINS"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Tnum_of_Corrupt_Mie_Meas_Bins,&
         'IntAl','L1B_SPH%Tnum_of_Corrupt_Mie_Meas_Bins',&
         verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Tnum_of_Corrupt_Rayl_Meas_Bins
    var_name="TOTAL_NUM_OF_CORRUPT_RAYLEIGH_MEASUREMENT_BINS"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Tnum_of_Corrupt_Rayl_Meas_Bins,&
         'IntAl','L1B_SPH%Tnum_of_Corrupt_Rayl_Meas_Bins',&
         verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Tnum_of_Corrupt_Mie_Ref_Pulses
    var_name="TOTAL_NUM_OF_CORRUPT_MIE_REFERENCE_PULSES"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Tnum_of_Corrupt_Mie_Ref_Pulses,&
         'IntAl','L1B_SPH%Tnum_of_Corrupt_Mie_Ref_Pulses',&
         verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Tnum_of_Corr_Rayleigh_Ref_Pulss
    var_name="TOTAL_NUM_OF_CORRUPT_RAYLEIGH_REFERENCE_PULSES"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%Tnum_of_Corr_Rayleigh_Ref_Pulss,&
         'IntAl','L1B_SPH%Tnum_of_Corr_Rayleigh_Ref_Pulss',&
         verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ NF_Order
    var_name="NF_ORDER"
    max_value_length=maxlen_IntAl  ! =11
    call verify_correct_kvt_format(L1B_SPH%NF_Order,&
         'IntAl','L1B_SPH%NF_Order',&
         verified_str_value_IntAl,error_flag)
    IF (error_flag .ne. no_error) goto 998
    call write_kvt_string(fileunit,var_name,verified_str_value_IntAl, &
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]

    !  #[ Spare_5: this is a spare value without content
    max_value_length = 100
    call write_spare_kvt_string(fileunit,max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]

    ! Write Geolocation_DSD
    call Write_DSD_to_KVT(L1B_SPH%Geolocation_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Write Product_Conf_Data_DSD
    call Write_DSD_to_KVT(L1B_SPH%Product_Conf_Data_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Write Ground_Wind_Detection_DSD
    call Write_DSD_to_KVT(L1B_SPH%Ground_Wind_Detection_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Write Measurement_DSD
    call Write_DSD_to_KVT(L1B_SPH%Measurement_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Write Mie_Core_Params_DSD
    call Write_DSD_to_KVT(L1B_SPH%Mie_Core_Params_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Write Cal_DSD
    call Write_DSD_to_KVT(L1B_SPH%Cal_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Write Useful_Signal_DSD
    call Write_DSD_to_KVT(L1B_SPH%Useful_Signal_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Write Wind_Velocity_DSD
    call Write_DSD_to_KVT(L1B_SPH%Wind_Velocity_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Write Aeolus_L1A_Product_DSD
    call Write_DSD_to_KVT(L1B_SPH%Aeolus_L1A_Product_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Write Aeolus_MRC_DSD
    call Write_DSD_to_KVT(L1B_SPH%Aeolus_MRC_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Write Aeolus_RRC_DSD
    call Write_DSD_to_KVT(L1B_SPH%Aeolus_RRC_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Write Aeolus_ZWC_DSD
    call Write_DSD_to_KVT(L1B_SPH%Aeolus_ZWC_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Write L1B_Proc_Params_DSD
    call Write_DSD_to_KVT(L1B_SPH%L1B_Proc_Params_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Write Sat_Characterisation_DSD
    call Write_DSD_to_KVT(L1B_SPH%Sat_Characterisation_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Write Orbit_Scenario_File_DSD
    call Write_DSD_to_KVT(L1B_SPH%Orbit_Scenario_File_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Write Digital_Elevation_Model_DSD
    call Write_DSD_to_KVT(L1B_SPH%Digital_Elevation_Model_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! Write Geoid_Model_DSD
    call Write_DSD_to_KVT(L1B_SPH%Geoid_Model_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write HBE_DSD
    call Write_DSD_to_KVT(L1B_SPH%HBE_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write RDB_DSD
    call Write_DSD_to_KVT(L1B_SPH%RDB_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write DCMZ_DSD
    call Write_DSD_to_KVT(L1B_SPH%DCMZ_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998
    
    ! save end position
    !inquire(unit=fileunit,nextrec=endpos)
    call GetFilePointer(fileunit,endpos,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! calculate L1B SPH Size
    size_SPH_calc = int(endpos-begpos,IntAl)

    ! compare size with GetByteSize result
    IF (size_SPH_calc .ne. GetByteSize_L1B_SPH_KVT()) THEN
       write(txt_size1,*,err=996) size_SPH_calc
       write(txt_size2,*,err=997) GetByteSize_L1B_SPH_KVT()
       call logmsg(log_error,"ERROR in Write_L1B_SPH_to_KVT: "//&
            "SPH size calculated by GetByteSize_L1B_SPH_KVT does not "//&
            "match actual nr of bytes written to file !!! "//&
            "size_SPH_calc = "//trim(txt_size1)//&
            " GetByteSize_L1B_SPH_KVT() = "//trim(txt_size2))
       error_flag = error_programming
       return
    ENDIF

    !------------------------------
    ! done
    !------------------------------

    return

996 call logmsg(log_error,"ERROR: could not convert integer to string "//&
         "for variable: size_SPH_calc")
    error_flag = error_programming
    goto 998

997 call logmsg(log_error,"ERROR: could not convert integer to string "//&
         "for result of function: GetByteSize_L1B_SPH_KVT()")
    error_flag = error_programming
    goto 998

998 call logmsg(log_error,"ABORTING subroutine Write_L1B_SPH_KVT")
    return

  end subroutine Write_L1B_SPH_to_KVT
    !  #]
  subroutine Read_L1B_SPH_KVT(SPH, fileunit, error_flag, Compare)
    !  #[ read the specific product header (KVT values)

    ! compare with the file:
    ! L1bP_Draft_1/aeolus/common/PFR/src/PFR_LevelOneBRead.cc
    ! lines 340-620    

    TYPE(L1B_SPH_type), pointer     :: SPH
    !integer,            intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in)  :: fileunit
    integer,            intent(out) :: error_flag
    logical, optional,  intent(in)  :: Compare

    ! local variables
    character(len=max_str_len) :: exp_name
    character(len=max_str_len) :: exp_ds_type
    character(len=12)          :: phys_unit
    logical                    :: order_as_expected
    logical                    :: distance_check_ok
    integer(i8_)               :: DS_distance
    integer(i8_)               :: filepos
    character(len=max_str_len) :: value
    integer                    :: exp_val_length
    integer                    :: which_DSD, AllocStatus
    logical                    :: do_Compare
    character(len=30)          :: txt1, txt2

    !------------------------------
    ! reading the SPH KVT elements
    !------------------------------

    ! init
    error_flag = no_error

    do_Compare = .false.
    IF (present(Compare)) do_Compare = Compare

    IF (.not. associated(SPH)) THEN
       call logmsg(log_error,"ERROR in Read_L1B_SPH_KVT(): "//&
            "The pointer to this SPH seems not associated !!")
       error_flag = error_programming
       return
    END IF

    !  #[ read the specific product header descriptor
    exp_val_length = len(SPH%SPH_DESCRIPTOR)
    exp_name       = "SPH_DESCRIPTOR"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,expect_quotes=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%SPH_Descriptor, value, &
            "L1B%SPH%Sph_Descriptor",error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%SPH_DESCRIPTOR = value(1:maxlen_SPH_Descriptor)
    END IF
    !  #]
    !  #[ read the lat. of the intersection of WGS84 DEM and los for meas 1 brc 1
    exp_val_length = len(SPH%Intersect_Start_Lat)
    exp_name       = "INTERSECT_START_LAT"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,expected_phys_unit="10-6DegN")
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Intersect_Start_Lat, value, &
            "L1B%SPH%Intersect_Start_Lat",error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Intersect_Start_Lat = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the lon. of the intersection of WGS84 DEM and los for meas 1 brc 1
    exp_val_length = len(SPH%Intersect_Start_Long)
    exp_name       = "INTERSECT_START_LONG"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,expected_phys_unit="10-6DegE")
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Intersect_Start_Long, value, &
            "L1B%SPH%Intersect_Start_Long",error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Intersect_Start_Long = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the lat. of the intersection of WGS84 DEM and los for
    !     the last meas of the last brc
    exp_val_length = len(SPH%Intersect_Stop_Lat)
    exp_name       = "INTERSECT_STOP_LAT"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,expected_phys_unit="10-6DegN")
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Intersect_Stop_Lat, value, &
            "L1B%SPH%Intersect_Stop_Lat",error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Intersect_Stop_Lat = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the lon. of the intersection of WGS84 DEM and los for 
    !     the last meas of the last brc
    exp_val_length = len(SPH%Intersect_Stop_Long)
    exp_name       = "INTERSECT_STOP_LONG"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,expected_phys_unit="10-6DegE")
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Intersect_Stop_Long, value, &
            "L1B%SPH%Intersect_Stop_Long",error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Intersect_Stop_Long = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the sub-sat. track heading direction at sensing start time
    !     as specified in the SPH block
    exp_val_length = len(SPH%Sat_Track)
    exp_name       = "SAT_TRACK"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,expected_phys_unit="deg")
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Sat_Track, value, &
            "L1B%SPH%Sat_Track",error_flag,CompareAsReal=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Sat_Track = value(1:maxlen_FAdoxy)
    END IF
    !  #]

    !  #[ Spare_1: this is a spare value without content
    exp_val_length = 50
    call read_spare_kvt_string(fileunit,exp_val_length,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]

    !  #[ read the Base Laser Transmit frequency
    exp_val_length = len(SPH%Base_Laser_Frequency)
    exp_name       = "BASE_LASER_FREQUENCY"
    phys_unit="GHz"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,expected_phys_unit=phys_unit)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Base_Laser_Frequency, value, &
            "L1B%SPH%Base_Laser_Frequency",error_flag,CompareAsReal=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Base_Laser_Frequency = value(1:maxlen_FAdoxy)
    END IF
    !  #]
    !  #[ read the measurement array size (max nr of measurements present in L1A)
    exp_val_length = len(SPH%N_Max)
    exp_name       = "N_MAX"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%N_Max, value, &
            "L1B%SPH%N_Max",error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%N_Max = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the measurement array size 
    !     (max nr of measurements that can be used in the L1B output)
    exp_val_length = len(SPH%N_Max_Actual)
    exp_name       = "N_MAX_ACTUAL"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%N_Max_Actual, value, &
            "L1B%SPH%N_Max_Actual",error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%N_Max_Actual = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the nr of observations
    exp_val_length = len(SPH%Total_Num_of_Observations)
    exp_name       = "TOTAL_NUM_OF_OBSERVATIONS"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Total_Num_of_Observations, value, &
            "L1B%SPH%Total_Num_of_Observations",error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Total_Num_of_Observations = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the nr of measurements
    exp_val_length = len(SPH%Total_Num_of_Measurements)
    exp_name       = "TOTAL_NUM_OF_MEASUREMENTS"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Total_Num_of_Measurements, value, &
            "L1B%SPH%Total_Num_of_Measurements",error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Total_Num_of_Measurements = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the total nr of reference pulses
    exp_val_length = len(SPH%Total_Num_of_Reference_Pulses)
    exp_name       = "TOTAL_NUM_OF_REFERENCE_PULSES"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Total_Num_of_Reference_Pulses, value, &
            "L1B%SPH%Total_Num_of_Reference_Pulses",error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Total_Num_of_Reference_Pulses = value(1:maxlen_IntAl)
    END IF
    !  #]

    !  #[ Spare_2: this is a spare value without content
    exp_val_length = 50
    call read_spare_kvt_string(fileunit,exp_val_length,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]

    !  #[ read the nr of obs. used for Mie wind velocity estimates 
    !     (24, 1 for each altitude bin)
    exp_val_length = len(SPH%Num_of_Mie_Obs_Used)
    exp_name       = "NUM_MIE_OBSERVATIONS_USED"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Num_of_Mie_Obs_Used, value, &
            "L1B%SPH%Num_of_Mie_Obs_Used",error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Num_of_Mie_Obs_Used = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the nr of obs. used for Rayleigh wind velocity estimates 
    !     (24, 1 for each altitude bin)
    exp_val_length = len(SPH%Num_of_Rayleigh_Obs_Used)
    exp_name       = "NUM_RAYLEIGH_OBSERVATIONS_USED"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Num_of_Rayleigh_Obs_Used, value, &
            "L1B%SPH%Num_of_Rayleigh_Obs_Used",error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Num_of_Rayleigh_Obs_Used = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the nr of meas. used for Mie wind velocity estimates 
    !     (24, 1 for each altitude bin)
    exp_val_length = len(SPH%Num_of_Mie_Meas_Used)
    exp_name       = "NUM_MIE_MEASUREMENTS_USED"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Num_of_Mie_Meas_Used, value, &
            "L1B%SPH%Num_of_Mie_Meas_Used",error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Num_of_Mie_Meas_Used = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the nr of meas. used for Rayleigh wind velocity estimates 
    !     (24, 1 for each altitude bin)
    exp_val_length = len(SPH%Num_of_Rayleigh_Meas_Used)
    exp_name       = "NUM_RAYLEIGH_MEASUREMENTS_USED"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Num_of_Rayleigh_Meas_Used, value, &
            "L1B%SPH%Num_of_Rayleigh_Meas_Used",error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Num_of_Rayleigh_Meas_Used = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the nr of Mie reference pulses used
    exp_val_length = len(SPH%Num_of_Mie_Ref_Pulses_Used)
    exp_name       = "NUM_MIE_REFERENCE_PULSES_USED"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Num_of_Mie_Ref_Pulses_Used, value, &
            "L1B%SPH%Num_of_Mie_Ref_Pulses_Used",error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Num_of_Mie_Ref_Pulses_Used = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the nr of Rayleigh reference pulses used
    exp_val_length = len(SPH%Num_of_Rayleigh_Ref_Pulses_Used)
    exp_name       = "NUM_RAYLEIGH_REFERENCE_PULSES_USED"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Num_of_Rayleigh_Ref_Pulses_Used, value, &
            "L1B%SPH%Num_of_Rayleigh_Ref_Pulses_Used",error_flag,&
            CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Num_of_Rayleigh_Ref_Pulses_Used = value(1:maxlen_IntAl)
    END IF
    !  #]

    !  #[ Spare_3: this is a spare value without content
    exp_val_length = 100
    call read_spare_kvt_string(fileunit,exp_val_length,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]

    !  #[ read the nr of obs. in which Mie zero wind is detected
    exp_val_length = len(SPH%Num_of_Mie_Zero_Wind_Detected)
    exp_name       = "NUM_MIE_ZERO_WIND_DETECTED"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Num_of_Mie_Zero_Wind_Detected, value, &
            "L1B%SPH%Num_of_Mie_Zero_Wind_Detected",error_flag,&
            CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Num_of_Mie_Zero_Wind_Detected = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the nr of obs. in which Rayleigh zero wind is detected
    exp_val_length = len(SPH%Num_of_Rayleigh_Zero_Wind_Det)
    exp_name       = "NUM_RAYLEIGH_ZERO_WIND_DETECTED"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return
    
    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Num_of_Rayleigh_Zero_Wind_Det, value, &
            "L1B%SPH%Num_of_Rayleigh_Zero_Wind_Det",error_flag,&
            CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Num_of_Rayleigh_Zero_Wind_Det = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the nr of Mie Measurement ground echo detections
    exp_val_length = len(SPH%Num_Mie_Meas_Ground_Echo_Det)
    exp_name = "NUM_MIE_MEASUREMENTS_GROUND_ECHO_DETECTED"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Num_Mie_Meas_Ground_Echo_Det, value, &
            "L1B%SPH%Num_Mie_Meas_Ground_Echo_Det",error_flag,&
            CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Num_Mie_Meas_Ground_Echo_Det = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the nr of Rayleigh Measurement ground echo detections
    exp_val_length = len(SPH%Num_Rayl_Meas_Ground_Echo_Det)
    exp_name = "NUM_RAYLEIGH_MEASUREMENTS_GROUND_ECHO_DETECTED"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Num_Rayl_Meas_Ground_Echo_Det, value, &
            "L1B%SPH%Num_Rayl_Meas_Ground_Echo_Det",error_flag,&
            CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Num_Rayl_Meas_Ground_Echo_Det = value(1:maxlen_IntAl)
    END IF
    !  #]

    !  #[ Spare_4: this is a spare value without content
    exp_val_length = 100
    call read_spare_kvt_string(fileunit,exp_val_length,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]

    !  #[ read the total nr of meas. with laser transm. freq. unlocked
    exp_val_length = len(SPH%Tnum_of_Meas_Invalid)
    exp_name       = "TOTAL_NUM_OF_MEASUREMENT_INVALID"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Tnum_of_Meas_Invalid, value, &
            "L1B%SPH%Tnum_of_Meas_Invalid",error_flag,&
            CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Tnum_of_Meas_Invalid = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the total nr of ref. pulses with laser transm. freq. unlocked
    exp_val_length = len(SPH%Tnum_of_Pls_valid_st_flag_false)
    exp_name       = "TOTAL_NUM_OF_PULSE_VALIDITY_STATUS_FLAG_FALSE"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Tnum_of_Pls_valid_st_flag_false, value, &
            "L1B%SPH%Tnum_of_Pls_valid_st_flag_false",error_flag,&
            CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Tnum_of_Pls_valid_st_flag_false = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the total nr of meas.with sat. not on target status
    exp_val_length = len(SPH%Tnum_of_Sat_Not_On_Target_Meas)
    exp_name       = "TOTAL_NUM_OF_SAT_NOT_ON_TARGET_MEASUREMENTS"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Tnum_of_Sat_Not_On_Target_Meas, value, &
            "L1B%SPH%Tnum_of_Sat_Not_On_Target_Meas",error_flag,&
            CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Tnum_of_Sat_Not_On_Target_Meas = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the total nr of corrupt Mie measurements
    exp_val_length = len(SPH%Tnum_of_Corrupt_Mie_Meas_Bins)
    exp_name       = "TOTAL_NUM_OF_CORRUPT_MIE_MEASUREMENT_BINS"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Tnum_of_Corrupt_Mie_Meas_Bins, value, &
            "L1B%SPH%Tnum_of_Corrupt_Mie_Meas_Bins",error_flag,&
            CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Tnum_of_Corrupt_Mie_Meas_Bins = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the total nr of corrupt Rayleigh measurements
    exp_val_length = len(SPH%Tnum_of_Corrupt_Rayl_Meas_Bins)
    exp_name       = "TOTAL_NUM_OF_CORRUPT_RAYLEIGH_MEASUREMENT_BINS"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Tnum_of_Corrupt_Rayl_Meas_Bins, value, &
            "L1B%SPH%Tnum_of_Corrupt_Rayl_Meas_Bins",error_flag,&
            CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Tnum_of_Corrupt_Rayl_Meas_Bins = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the total nr of corrupt Mie reference pulses
    exp_val_length = len(SPH%Tnum_of_Corrupt_Mie_Ref_Pulses)
    exp_name       = "TOTAL_NUM_OF_CORRUPT_MIE_REFERENCE_PULSES"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Tnum_of_Corrupt_Mie_Ref_Pulses, value, &
            "L1B%SPH%Tnum_of_Corrupt_Mie_Ref_Pulses",error_flag,&
            CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Tnum_of_Corrupt_Mie_Ref_Pulses = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the total nr of corrupt Rayleigh reference pulses
    exp_val_length = len(SPH%Tnum_of_Corr_Rayleigh_Ref_Pulss)
    exp_name       = "TOTAL_NUM_OF_CORRUPT_RAYLEIGH_REFERENCE_PULSES"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Tnum_of_Corr_Rayleigh_Ref_Pulss, value, &
            "L1B%SPH%Tnum_of_Corr_Rayleigh_Ref_Pulss",error_flag,&
            CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Tnum_of_Corr_Rayleigh_Ref_Pulss = value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read the number of Fourier terms used in the harmonic bias estimation
    exp_val_length = len(SPH%Nf_Order)
    exp_name       = "NF_ORDER"
    call read_kvt_string(fileunit,exp_name,value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) return

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(SPH%Nf_Order, value, &
            "L1B%SPH%Nf_Order",error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! store the result
       SPH%Nf_Order = value(1:maxlen_IntAl)
    END IF
    !  #]

    !  #[ Spare_5: this is a spare value without content
    exp_val_length = 100
    call read_spare_kvt_string(fileunit,exp_val_length,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]

    !------------------------------
    ! read and check the DSD's 
    !------------------------------
    
    which_DSD = 0
    !  #[ DSD 1 Geolocation_DSD
    which_DSD = which_DSD + 1
    IF (.not. associated(SPH%Geolocation_DSD)) THEN
       allocate(SPH%Geolocation_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in subroutine "//&
               "Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%Geolocation_DSD,error_flag)
       IF (error_flag .ne. no_error) return

       ! Read the Geolocation_DSD without comparing
       call Read_DSD_from_KVT(SPH%Geolocation_DSD, fileunit, &
            L1B_DS_Name_Geolocation_ADS, L1B_DS_Type_Geolocation_ADS, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Geolocation_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%Geolocation_DSD,fileunit,&
            L1B_DS_Name_Geolocation_ADS, L1B_DS_Type_Geolocation_ADS, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ DSD 2 Product_Conf_Data_DSD
    which_DSD = which_DSD + 1
    IF (.not. associated(SPH%Product_Conf_Data_DSD)) THEN
       allocate(SPH%Product_Conf_Data_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%Product_Conf_Data_DSD,error_flag)
       IF (error_flag .ne. no_error) return

       ! Read the Product_Conf_Data_DSD without comparing
       call Read_DSD_from_KVT(SPH%Product_Conf_Data_DSD, fileunit, &
            L1B_DS_Name_Prod_Conf_Data_ADS, L1B_DS_Type_Prod_Conf_Data_ADS, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Product_Conf_Data_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%Product_Conf_Data_DSD,fileunit,&
            L1B_DS_Name_Prod_Conf_Data_ADS, L1B_DS_Type_Prod_Conf_Data_ADS, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ DSD 3 Ground_Wind_Detection_DSD
    which_DSD = which_DSD + 1
    IF (.not. associated(SPH%Ground_Wind_Detection_DSD)) THEN
       allocate(SPH%Ground_Wind_Detection_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%Ground_Wind_Detection_DSD,error_flag)
       IF (error_flag .ne. no_error) return

       ! Read the Ground_Wind_Detection_DSD without comparing
       call Read_DSD_from_KVT(SPH%Ground_Wind_Detection_DSD, fileunit, &
            L1B_DS_Name_Ground_Wind_Det_ADS, L1B_DS_Type_Ground_Wind_Det_ADS, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Ground_Wind_Detection_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%Ground_Wind_Detection_DSD,fileunit,&
            L1B_DS_Name_Ground_Wind_Det_ADS, L1B_DS_Type_Ground_Wind_Det_ADS, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ DSD 4 Measurement_DSD
    which_DSD = which_DSD + 1
    IF (.not. associated(SPH%Measurement_DSD)) THEN
       allocate(SPH%Measurement_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%Measurement_DSD,error_flag)
       IF (error_flag .ne. no_error) return

       ! Read the Measurement_DSD without comparing
       call Read_DSD_from_KVT(SPH%Measurement_DSD, fileunit, &
            L1B_DS_Name_Measurement_ADS, L1B_DS_Type_Measurement_ADS, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Measurement_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%Measurement_DSD,fileunit,&
            L1B_DS_Name_Measurement_ADS, L1B_DS_Type_Measurement_ADS, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ DSD 5 Mie_Core_Params_DSD
    which_DSD = which_DSD + 1
    IF (.not. associated(SPH%Mie_Core_Params_DSD)) THEN
       allocate(SPH%Mie_Core_Params_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%Mie_Core_Params_DSD,error_flag)
       IF (error_flag .ne. no_error) return
       
       ! Read the Mie_Core_Params_DSD without comparing
       call Read_DSD_from_KVT(SPH%Mie_Core_Params_DSD, fileunit, &
            L1B_DS_Name_Mie_Core_Pars_GADS, L1B_DS_Type_Mie_Core_Pars_GADS, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Mie_Core_Params_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%Mie_Core_Params_DSD,fileunit,&
            L1B_DS_Name_Mie_Core_Pars_GADS, L1B_DS_Type_Mie_Core_Pars_GADS, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ DSD 6 Calibration_Char_GADS
    which_DSD = which_DSD + 1
    IF (.not. associated(SPH%Cal_DSD)) THEN
       allocate(SPH%Cal_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%Cal_DSD,error_flag)
       IF (error_flag .ne. no_error) return

       ! Read the Cal_DSD without comparing
       call Read_DSD_from_KVT(SPH%Cal_DSD, fileunit, &
            L1B_DS_Name_Calibr_Char_GADS, L1B_DS_Type_Calibr_Char_GADS, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Cal_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%Cal_DSD,fileunit,&
            L1B_DS_Name_Calibr_Char_GADS, L1B_DS_Type_Calibr_Char_GADS, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ DSD 7 Useful_Signal_DSD

    which_DSD = which_DSD + 1
    exp_ds_type = L1B_DS_Type_Useful_Signal_DSD
    IF (.not. associated(SPH%Useful_Signal_DSD)) THEN
       allocate(SPH%Useful_Signal_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%Useful_Signal_DSD,error_flag)
       IF (error_flag .ne. no_error) return

       ! Read the Useful_Signal_DSD without comparing
       call Read_DSD_from_KVT(SPH%Useful_Signal_DSD, fileunit, &
            L1B_DS_Name_Useful_Signal_DSD, exp_ds_type, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Useful_Signal_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%Useful_Signal_DSD,fileunit,&
            L1B_DS_Name_Useful_Signal_DSD, exp_ds_type, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF

    !  #]
    !  #[ DSD 8 Wind_Velocity_DSD

    which_DSD = which_DSD + 1
    exp_ds_type = L1B_DS_Type_Wind_Velocity_MDS
    IF (.not. associated(SPH%Wind_Velocity_DSD)) THEN
       allocate(SPH%Wind_Velocity_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%Wind_Velocity_DSD,error_flag)
       IF (error_flag .ne. no_error) return

       ! Read the Wind_Velocity_DSD without comparing
       call Read_DSD_from_KVT(SPH%Wind_Velocity_DSD, fileunit, &
            L1B_DS_Name_Wind_Velocity_MDS, exp_ds_type, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Wind_Velocity_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%Wind_Velocity_DSD,fileunit,&
            L1B_DS_Name_Wind_Velocity_MDS, exp_ds_type, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF

    !  #]
    !  #[ DSD 9 Aeolus_L1A_Product_DSD
    which_DSD = which_DSD + 1
    IF (.not. associated(SPH%Aeolus_L1A_Product_DSD)) THEN
       allocate(SPH%Aeolus_L1A_Product_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%Aeolus_L1A_Product_DSD,error_flag)
       IF (error_flag .ne. no_error) return

       ! Read the Aeolus_L1A_Product_DSD without comparing
       call Read_DSD_from_KVT(SPH%Aeolus_L1A_Product_DSD, fileunit, &
            L1B_DS_Name_Aeolus_L1AP, L1B_DS_Type_Aeolus_L1AP, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Aeolus_L1A_Product_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%Aeolus_L1A_Product_DSD,fileunit,&
            L1B_DS_Name_Aeolus_L1AP, L1B_DS_Type_Aeolus_L1AP, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]       
    !  #[ DSD 10 Aeolus_MRC_DSD
    which_DSD = which_DSD + 1
    IF (.not. associated(SPH%Aeolus_MRC_DSD)) THEN
       allocate(SPH%Aeolus_MRC_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%Aeolus_MRC_DSD,error_flag)
       IF (error_flag .ne. no_error) return

       ! Read the Aeolus_MRC_DSD without comparing
       call Read_DSD_from_KVT(SPH%Aeolus_MRC_DSD, fileunit, &
            L1B_DS_Name_Aeolus_MRC, L1B_DS_Type_Aeolus_MRC, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Aeolus_MRC_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%Aeolus_MRC_DSD,fileunit,&
            L1B_DS_Name_Aeolus_MRC, L1B_DS_Type_Aeolus_MRC, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]       
    !  #[ DSD 11 Aeolus_RRC_DSD
    which_DSD = which_DSD + 1
    IF (.not. associated(SPH%Aeolus_RRC_DSD)) THEN
       allocate(SPH%Aeolus_RRC_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%Aeolus_RRC_DSD,error_flag)
       IF (error_flag .ne. no_error) return

       ! Read the Aeolus_RRC_DSD without comparing
       call Read_DSD_from_KVT(SPH%Aeolus_RRC_DSD, fileunit, &
            L1B_DS_Name_Aeolus_RRC, L1B_DS_Type_Aeolus_RRC, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Aeolus_RRC_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%Aeolus_RRC_DSD,fileunit,&
            L1B_DS_Name_Aeolus_RRC, L1B_DS_Type_Aeolus_RRC, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]       
    !  #[ DSD 12 Aeolus_ZWC_DSD
    which_DSD = which_DSD + 1
    IF (.not. associated(SPH%Aeolus_ZWC_DSD)) THEN
       allocate(SPH%Aeolus_ZWC_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%Aeolus_ZWC_DSD,error_flag)
       IF (error_flag .ne. no_error) return

       ! Read the Aeolus_ZWC_DSD without comparing
       call Read_DSD_from_KVT(SPH%Aeolus_ZWC_DSD, fileunit, &
            L1B_DS_Name_Aeolus_ZWC, L1B_DS_Type_Aeolus_ZWC, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Aeolus_ZWC_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%Aeolus_ZWC_DSD,fileunit,&
            L1B_DS_Name_Aeolus_ZWC, L1B_DS_Type_Aeolus_ZWC, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]       
    !  #[ DSD 13 Level_1B_Proc_Params_DSD
    which_DSD = which_DSD + 1
    IF (.not. associated(SPH%L1B_Proc_Params_DSD)) THEN
       allocate(SPH%L1B_Proc_Params_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%L1B_Proc_Params_DSD,error_flag)
       IF (error_flag .ne. no_error) return

       ! Read the Aeolus_L1B_Proc_Params_DSD without comparing
       call Read_DSD_from_KVT(SPH%L1B_Proc_Params_DSD, fileunit, &
            L1B_DS_Name_L1B_Proc_Pars, L1B_DS_Type_L1B_Proc_Pars, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Aeolus_L1B_Proc_Params_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%L1B_Proc_Params_DSD,fileunit,&
            L1B_DS_Name_L1B_Proc_Pars, L1B_DS_Type_L1B_Proc_Pars, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]       
    !  #[ DSD 14 Sat_Characterisation_DSD
    which_DSD = which_DSD + 1
    IF (.not. associated(SPH%Sat_Characterisation_DSD)) THEN
       allocate(SPH%Sat_Characterisation_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%Sat_Characterisation_DSD,error_flag)
       IF (error_flag .ne. no_error) return

       ! Read the Sat_Characterisation_DSD without comparing
       call Read_DSD_from_KVT(SPH%Sat_Characterisation_DSD, fileunit, &
            L1B_DS_Name_Sat_Char, L1B_DS_Type_Sat_Char, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Sat_Characterisation_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%Sat_Characterisation_DSD,fileunit,&
            L1B_DS_Name_Sat_Char, L1B_DS_Type_Sat_Char, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]       
    !  #[ DSD 15 Orbit_Scenario_File_DSD
    which_DSD = which_DSD + 1
    IF (.not. associated(SPH%Orbit_Scenario_File_DSD)) THEN
       allocate(SPH%Orbit_Scenario_File_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%Orbit_Scenario_File_DSD,error_flag)
       IF (error_flag .ne. no_error) return

       ! Read the Orbit_Scenario_File_DSD without comparing
       call Read_DSD_from_KVT(SPH%Orbit_Scenario_File_DSD, fileunit, &
            L1B_DS_Name_Orbit_Scenario_File, L1B_DS_Type_Orbit_Scenario_File, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Orbit_Scenario_File_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%Orbit_Scenario_File_DSD,fileunit,&
            L1B_DS_Name_Orbit_Scenario_File, L1B_DS_Type_Orbit_Scenario_File, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]       
    !  #[ DSD 16 Digital_Elevation_Model
    which_DSD = which_DSD + 1
    IF (.not. associated(SPH%Digital_Elevation_Model_DSD)) THEN
       allocate(SPH%Digital_Elevation_Model_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%Digital_Elevation_Model_DSD,error_flag)
       IF (error_flag .ne. no_error) return
       
       ! Read the Digital_Elevation_Model_DSD without comparing
       call Read_DSD_from_KVT(SPH%Digital_Elevation_Model_DSD, fileunit, &
            L1B_DS_Name_DEM, L1B_DS_Type_DEM, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Digital_Elevation_Model_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%Digital_Elevation_Model_DSD,fileunit,&
            L1B_DS_Name_DEM, L1B_DS_Type_DEM, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]       
    !  #[ DSD 17 Geoid_Model
    which_DSD = which_DSD + 1
    IF (.not. associated(SPH%Geoid_Model_DSD)) THEN
       allocate(SPH%Geoid_Model_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%Geoid_Model_DSD,error_flag)
       IF (error_flag .ne. no_error) return
       
       ! Read the Geoid_Model_DSD without comparing
       call Read_DSD_from_KVT(SPH%Geoid_Model_DSD, fileunit, &
            L1B_DS_Name_Geoid_Model, L1B_DS_Type_Geoid_Model, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Sat_Characterisation_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%Geoid_Model_DSD,fileunit,&
            L1B_DS_Name_Geoid_Model, L1B_DS_Type_Geoid_Model, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]       
    !  #[ DSD 18 HBE
    which_DSD = which_DSD + 1
    IF (.not. associated(SPH%HBE_DSD)) THEN
       allocate(SPH%HBE_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%HBE_DSD,error_flag)
       IF (error_flag .ne. no_error) return

       ! Read the HBE_DSD without comparing
       call Read_DSD_from_KVT(SPH%HBE_DSD, fileunit, &
            L1B_DS_Name_HBE, L1B_DS_Type_HBE, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Sat_Characterisation_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%HBE_DSD,fileunit,&
            L1B_DS_Name_HBE, L1B_DS_Type_HBE, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]   
    !  #[ DSD 19 RDB
    which_DSD = which_DSD + 1
    IF (.not. associated(SPH%RDB_DSD)) THEN
       allocate(SPH%RDB_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%RDB_DSD,error_flag)
       IF (error_flag .ne. no_error) return
         
       ! Read the RDB_DSD without comparing
       call Read_DSD_from_KVT(SPH%RDB_DSD, fileunit, &
            L1B_DS_Name_RDB, L1B_DS_Type_RDB, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE 
       ! Read the Sat_Characterisation_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%RDB_DSD,fileunit,&
            L1B_DS_Name_RDB, L1B_DS_Type_RDB, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #] 
    !  #[ DSD 20 DCMZ
    which_DSD = which_DSD + 1
    IF (.not. associated(SPH%DCMZ_DSD)) THEN
       allocate(SPH%DCMZ_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L1B_SPH_KVT")
          error_flag = error_allocate
          return
       END IF
       call Init_DSD(SPH%DCMZ_DSD,error_flag)
       IF (error_flag .ne. no_error) return

       ! Read the DCMZ_DSD without comparing
       call Read_DSD_from_KVT(SPH%DCMZ_DSD, fileunit, &
            L1B_DS_Name_DCMZ, L1B_DS_Type_DCMZ, &
            error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Sat_Characterisation_DSD and compare if needed
       call Read_DSD_from_KVT(SPH%DCMZ_DSD,fileunit,&
            L1B_DS_Name_DCMZ, L1B_DS_Type_DCMZ, &
            error_flag,Compare=.true.)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #] 
 

    !  #[ check if the DS's are in the expected order
    order_as_expected = .true.
    IF ( get_start_of_ds(SPH%Geolocation_DSD) .gt. &
         get_start_of_ds(SPH%Product_Conf_Data_DSD)) &
         order_as_expected = .false.
    IF ( get_start_of_ds(SPH%Product_Conf_Data_DSD) .gt. &
         get_start_of_ds(SPH%Ground_Wind_Detection_DSD)) &
         order_as_expected = .false.
    IF ( get_start_of_ds(SPH%Ground_Wind_Detection_DSD) .gt. &
         get_start_of_ds(SPH%Measurement_DSD)) &
         order_as_expected = .false.
    IF ( get_start_of_ds(SPH%Measurement_DSD) .gt. &
         get_start_of_ds(SPH%Mie_Core_Params_DSD)) &
         order_as_expected = .false.
    IF ( get_start_of_ds(SPH%Mie_Core_Params_DSD) .gt. &
         get_start_of_ds(SPH%Cal_DSD)) &
         order_as_expected = .false.
    IF ( get_start_of_ds(SPH%Cal_DSD) .gt. &
         get_start_of_ds(SPH%Useful_Signal_DSD)) &
         order_as_expected = .false.    
    IF ( get_start_of_ds(SPH%Useful_Signal_DSD) .gt. &
         get_start_of_ds(SPH%Wind_Velocity_DSD)) &
         order_as_expected = .false.    
       
    ! these have been checked:
    !     Geolocation_DSD
    !     Product_Conf_Data_DSD
    !     Ground_Wind_Detection_DSD
    !     Measurement_DSD
    !     Mie_Core_Params_DSD
    !     Cal_DSD
    !     Useful_Signal_DSD
    !     Wind_Velocity_DSD
    
    ! the next 9 datasets are in external files, so their filepointer start
    ! values cannot be checked:
    !     Aeolus_Level_1A_Product_DSD
    !     Aeolus_MRC_DSD
    !     Aeolus_RRC_DSD
    !     Aeolus_ZWC_DSD
    !     Level_1B_Proc_Params_DSD
    !     Satellite_Characterisation_DSD
    !     Orbit_Scenario_File_DSD
    !     Digital_Elevation_Model_DSD
    !     Geoid_Model_DSD
    !     HBE
    !     RDB
    !     DCMZ

    
    IF (order_as_expected) THEN
       call logmsg(log_debug,"DSD order is OK")
    ELSE
       call logmsg(log_warn,"DSD order is not as expected")
    END IF
    !  #]

    !  #[ check if the DS's are following each other without gaps
    distance_check_ok = .true.
       
    ! request a filepointer pointing to the first byte AFTER
    ! the last byte of the KVT header
    !inquire(unit=fileunit,nextrec=filepos)
    call GetFilePointer(fileunit,filepos,error_flag)
    IF (error_flag .ne. no_error) goto 998

    DS_distance = filepos - get_start_of_ds(SPH%Geolocation_DSD)
    IF ( DS_distance .ne. 0) THEN
       write(txt1,*,err=990) DS_distance
       call logmsg(log_warn,"WARNING: there seem to be unexpected "//&
            "extra bytes between the KVT header and the Geolocation_ADS; "//&
            "DS_distance = "//trim(adjustl(txt1)))
       distance_check_ok = .false.
    END IF
    
    DS_distance = get_start_of_ds(SPH%Product_Conf_Data_DSD) - &
                  get_end_of_ds(SPH%Geolocation_DSD) - 1
    IF ( DS_distance .ne. 0) THEN
       write(txt1,*,err=990) DS_distance
       call logmsg(log_warn,"WARNING: there seem to be unexpected "//&
            "extra bytes between the Geolocation_ADS and the "//&
            "Product_Conf_ADS; DS_distance = "//trim(adjustl(txt1)))
       distance_check_ok = .false.
    END IF
    
    DS_distance = get_start_of_ds(SPH%Ground_Wind_Detection_DSD) - &
                  get_end_of_ds(SPH%Product_Conf_Data_DSD) - 1
    IF ( DS_distance .ne. 0) THEN
       write(txt1,*,err=990) DS_distance
       call logmsg(log_warn,"WARNING: there seem to be unexpected "//&
            "extra bytes between the Product_Conf_ADS and the "//&
            "Ground_Wind_Detection_ADS; DS_distance = "//trim(adjustl(txt1)))
       distance_check_ok = .false.
    END IF
       
    DS_distance = get_start_of_ds(SPH%Measurement_DSD) - &
                  get_end_of_ds(SPH%Ground_Wind_Detection_DSD) - 1
    IF ( DS_distance .ne. 0) THEN
       write(txt1,*,err=990) DS_distance
       call logmsg(log_warn,"WARNING: there seem to be unexpected "//&
            "extra bytes between the Ground_Wind_Detection_ADS and the "//&
            "Measurement_ADS; DS_distance = "//trim(adjustl(txt1)))
       distance_check_ok = .false.
    END IF
       
    DS_distance = get_start_of_ds(SPH%Mie_Core_Params_DSD) - &
                  get_end_of_ds(SPH%Measurement_DSD) - 1
    IF ( DS_distance .ne. 0) THEN
       write(txt1,*,err=990) DS_distance
       call logmsg(log_warn,"WARNING: there seem to be unexpected "//&
            "extra bytes between the Measurement_ADS and the "//&
            "Mie_Core_Params_GADS; DS_distance = "//trim(adjustl(txt1)))
       distance_check_ok = .false.
    END IF
    
    DS_distance = get_start_of_ds(SPH%Cal_DSD) - &
                  get_end_of_ds(SPH%Mie_Core_Params_DSD) - 1
    IF ( DS_distance .ne. 0) THEN
       write(txt1,*,err=990) DS_distance
       call logmsg(log_warn,"WARNING: there seem to be unexpected "//&
            "extra bytes between the Mie_Core_Params_GADS and the "//&
            "Cal_GADS; DS_distance = "//trim(adjustl(txt1)))
       distance_check_ok = .false.
    END IF

    DS_distance = get_start_of_ds(SPH%Useful_Signal_DSD) - &
                  get_end_of_ds(SPH%Cal_DSD) - 1
    IF ( DS_distance .ne. 0) THEN
       write(txt1,*,err=990) DS_distance
       call logmsg(log_warn,"WARNING: there seem to be unexpected "//&
            "extra bytes between the Cal_GADS and the "//&
            "Useful_Signal_MDS; DS_distance = "//trim(adjustl(txt1)))
       distance_check_ok = .false.
    END IF
       
    DS_distance = get_start_of_ds(SPH%Wind_Velocity_DSD) - &
                  get_end_of_ds(SPH%Useful_Signal_DSD) - 1
    IF ( DS_distance .ne. 0) THEN
       write(txt1,*,err=990) DS_distance
       call logmsg(log_warn,"WARNING: there seem to be unexpected "//&
            "extra bytes between the Useful_Signal_MDS and the "//&
            "Wind_Velocity_MDS; DS_distance = "//trim(adjustl(txt1)))
       distance_check_ok = .false.
    END IF
       
    ! these have been checked:
    !     Geolocation_DSD
    !     Product_Conf_Data_DSD
    !     Ground_Wind_Detection_DSD
    !     Measurement_DSD
    !     Cal_DSD
    !     Useful_Signal_DSD
    !     Wind_Velocity_DSD
    
    ! the next 9 datasets are in external files, so their distance
    ! values have no meaning
    !     Aeolus_Level_1A_Product_DSD
    !     Aeolus_MRC_DSD
    !     Aeolus_RRC_DSD
    !     Aeolus_ZWC_DSD
    !     Level_1B_Proc_Params_DSD
    !     Satellite_Characterisation_DSD
    !     Orbit_Scenario_File_DSD
    !     Digital_Elevation_Model_DSD
    !     Geoid_Model_DSD
    !     HBE
    !     RDB
    !     DCMZ

    IF (distance_check_ok) THEN
       call logmsg(log_debug,"DS distance check OK")
    ELSE
       call logmsg(log_warn,"DS distance check failed")
    END IF
    !  #]

    !     if something is wrong (for debugging)
    IF ( .not. order_as_expected .or. &
         .not. distance_check_ok      ) THEN
       !  #[ print binary dataset start/end filepointers

       call logmsg(log_error,"--------------------------------------------")
       
       ! retrieve filepos
       !inquire(unit=fileunit,nextrec=filepos)
    call GetFilePointer(fileunit,filepos,error_flag)
    IF (error_flag .ne. no_error) goto 998

       write(txt1,*,err=991) filepos
       call logmsg(log_error,"filepos = "//trim(adjustl(txt1)))
       
       write(txt1,*,err=992) get_start_of_ds(SPH%Geolocation_DSD)
       write(txt2,*,err=993) get_end_of_ds(SPH%Geolocation_DSD)
       call logmsg(log_error,"SPH%Geolocation_DSD%start_of_ds = "//&
            trim(adjustl(txt1)))
       call logmsg(log_error,"SPH%Geolocation_DSD%end_of_ds   = "//&
            trim(adjustl(txt2)))

       write(txt1,*,err=992) get_start_of_ds(SPH%Product_Conf_Data_DSD)
       write(txt2,*,err=993) get_end_of_ds(SPH%Product_Conf_Data_DSD)
       call logmsg(log_error,"SPH%Product_Conf_Data_DSD%start_of_ds = "//&
            trim(adjustl(txt1)))
       call logmsg(log_error,"SPH%Product_Conf_Data_DSD%end_of_ds   = "//&
            trim(adjustl(txt2)))
       
       write(txt1,*,err=992) get_start_of_ds(SPH%Ground_Wind_Detection_DSD)
       write(txt2,*,err=993) get_end_of_ds(SPH%Ground_Wind_Detection_DSD)
       call logmsg(log_error,"SPH%Ground_Wind_Detection_DSD%start_of_ds = "//&
            trim(adjustl(txt1)))
       call logmsg(log_error,"SPH%Ground_Wind_Detection_DSD%end_of_ds   = "//&
            trim(adjustl(txt2)))
       
       write(txt1,*,err=992) get_start_of_ds(SPH%Measurement_DSD)
       write(txt2,*,err=993) get_end_of_ds(SPH%Measurement_DSD)
       call logmsg(log_error,"SPH%Measurement_DSD%start_of_ds = "//&
            trim(adjustl(txt1)))
       call logmsg(log_error,"SPH%Measurement_DSD%end_of_ds   = "//&
            trim(adjustl(txt2)))
       
       write(txt1,*,err=992) get_start_of_ds(SPH%Cal_DSD)
       write(txt2,*,err=993) get_end_of_ds(SPH%Cal_DSD)
       call logmsg(log_error,"SPH%Cal_Char_DSD%start_of_ds = "//&
            trim(adjustl(txt1)))
       call logmsg(log_error,"SPH%Cal_Char_DSD%end_of_ds   = "//&
            trim(adjustl(txt2)))
       
       write(txt1,*,err=992) get_start_of_ds(SPH%Useful_Signal_DSD)
       write(txt2,*,err=993) get_end_of_ds(SPH%Useful_Signal_DSD)
       call logmsg(log_error,"SPH%Useful_Signal_DSD%start_of_ds = "//&
            trim(adjustl(txt1)))
       call logmsg(log_error,"SPH%Useful_Signal_DSD%end_of_ds   = "//&
            trim(adjustl(txt2)))
       
       write(txt1,*,err=992) get_start_of_ds(SPH%Wind_Velocity_DSD)
       write(txt2,*,err=993) get_end_of_ds(SPH%Wind_Velocity_DSD)
       call logmsg(log_error,"SPH%Wind_Velocity_DSD%start_of_ds = "//&
            trim(adjustl(txt1)))
       call logmsg(log_error,"SPH%Wind_Velocity_DSD%end_of_ds   = "//&
            trim(adjustl(txt2)))
       
       call logmsg(log_error,"--------------------------------------------")
       call logmsg(log_error,"Please check whether the datafile "//&
            "definition has been updated ......")
       call logmsg(log_error,"--------------------------------------------")

       error_flag = error_reading_file
       return
    END IF
    
    !  #]
    
    !------------------------------
    ! done
    !------------------------------

    return
990 call logmsg(log_error,"could not convert DS_distance from "//&
         "integer to string")
    error_flag = error_programming
    goto 998

991 call logmsg(log_error,"could not convert filepos from "//&
         "integer to string")
    error_flag = error_programming
    goto 998

992 call logmsg(log_error,"could not convert "//&
         "...%start_of_ds from integer to string")
    error_flag = error_programming
    goto 998

993 call logmsg(log_error,"could not convert "//&
         "...%end_of_ds from integer to string")
    error_flag = error_programming
    goto 998

998 call logmsg(log_error,"ABORTING subroutine Read_L1B_SPH_KVT")
    return

  end subroutine Read_L1B_SPH_KVT
    !  #]
  !---------------------------------
  function GetByteSize_L1B_SPH_KVT() result(KVT_bytesize)
    !  #[
    integer :: KVT_bytesize ! result

    ! KVT sizes have size(key)+size(=)+size(value)+size(terminator)
    KVT_bytesize = &
         !     len(key)                len(=)  len(value)      len(unit)   len(terminator)
         !                                                  or len(quotes)
         len("Sph_Descriptor")       + 1 + maxlen_SPH_Descriptor + 2         + 1 + &
         len("Intersect_Start_Lat")  + 1 + maxlen_IntAl  + len("<10-6DegN>") + 1 + &
         len("Intersect_Start_Long") + 1 + maxlen_IntAl  + len("<10-6DegE>") + 1 + &
         len("Intersect_Stop_Lat")   + 1 + maxlen_IntAl  + len("<10-6DegN>") + 1 + &
         len("Intersect_Stop_Long")  + 1 + maxlen_IntAl  + len("<10-6DegE>") + 1 + &
         len("Sat_Track")            + 1 + maxlen_FAdo76 + len("<deg>")      + 1
 
    KVT_bytesize = KVT_bytesize + &
         50+1+& ! spare_1
         len("Base_Laser_Frequency") + 1 + maxlen_FAdo76+  len("<GHz>")      + 1 + &
         len("N_Max")                         + 1 + maxlen_IntAl             + 1 + &
         len("N_Max_Actual")                  + 1 + maxlen_IntAl             + 1 + &
         len("Total_Num_of_Observations")     + 1 + maxlen_IntAl             + 1 + &
         len("Total_Num_of_Measurements")     + 1 + maxlen_IntAl             + 1 + &
         len("Total_Num_of_Reference_Pulses") + 1 + maxlen_IntAl             + 1

    KVT_bytesize = KVT_bytesize + &
         50+1+& ! spare_2
         len("Num_Mie_Observations_Used")          + 1 + maxlen_IntAl             + 1 + &
         len("Num_Rayleigh_Observations_Used")     + 1 + maxlen_IntAl             + 1 + &
         len("Num_Mie_Measurements_Used")          + 1 + maxlen_IntAl             + 1 + &
         len("Num_Rayleigh_Measurements_Used")     + 1 + maxlen_IntAl             + 1 + &
         len("Num_Mie_Reference_Pulses_Used")      + 1 + maxlen_IntAl             + 1 + &
         len("Num_Rayleigh_Reference_Pulses_Used") + 1 + maxlen_IntAl             + 1

    KVT_bytesize = KVT_bytesize + &
         100+1+& ! spare_3
         len("Num_Mie_Zero_Wind_Detected")        + 1 + maxlen_IntAl             + 1 + &
         len("Num_Rayleigh_Zero_Wind_Detected")   + 1 + maxlen_IntAl             + 1 + &
         len("Num_Mie_Measurements_Ground_Echo_Detected")    + 1 + maxlen_IntAl             + 1 + &
         len("Num_Rayleigh_Measurements_Ground_Echo_Detected")   + 1 + maxlen_IntAl             + 1

    KVT_bytesize = KVT_bytesize + &
         100+1+& ! spare_4
         len("Total_num_of_Measurement_Invalid")               + 1 + maxlen_IntAl             + 1 + &
         len("Total_Num_of_Pulse_Validity_Status_Flag_False")  + 1 + maxlen_IntAl             + 1 + &
         len("Total_num_of_Sat_Not_on_Target_Measurements")    + 1 + maxlen_IntAl             + 1 + &
         len("Total_num_of_Corrupt_Mie_Measurement_Bins")      + 1 + maxlen_IntAl             + 1 + &
         len("Total_num_of_Corrupt_Rayleigh_Measurement_Bins") + 1 + maxlen_IntAl             + 1 + &
         len("Total_num_of_Corrupt_Mie_Reference_Pulses")      + 1 + maxlen_IntAl             + 1 + &
         len("Total_num_of_Corrupt_Rayleigh_Reference_Pulses") + 1 + maxlen_IntAl             + 1 + &
         len("NF_Order")                                       + 1 + maxlen_IntAl             + 1

    KVT_bytesize = KVT_bytesize + &
         100+1+& ! spare_5
         Num_DSD_L1B*GetByteSize_DSD_KVT() ! the 20 L1B DSD's

  end function GetByteSize_L1B_SPH_KVT
    !  #]
  function get_N_Meas_Max(L1B_SPH) result(N_Meas_Max)
    !  #[ get the numerical value of L1B_SPH%N_MAX
    TYPE(L1B_SPH_type),  pointer :: L1B_SPH
    integer :: N_Meas_Max, ios

    read(L1B_SPH%N_MAX, "(i11)",iostat=ios) N_Meas_Max
    IF (ios .ne. 0) goto 999

    return

    999 call logmsg(log_error,"ERROR in get_N_Meas_Max: "//&
             "could not read integer from string L1B_SPH%N_MAX: "//&
             trim(L1B_SPH%N_MAX))
    N_Meas_Max = -1 ! use -1 here to signal the error
    return

  end function get_N_Meas_Max
    !  #]
  function get_NF_Order_Max(L1B_SPH) result(NF_Order_Max)
    !  #[ get the numerical value of L1B_SPH%NF_ORDER
    TYPE(L1B_SPH_type),  pointer :: L1B_SPH
    integer :: NF_Order_Max, ios

    read(L1B_SPH%NF_ORDER, "(i11)",iostat=ios) NF_Order_Max
    IF (ios .ne. 0) goto 999

    return

    999 call logmsg(log_error,"ERROR in get_NF_Order_Max: "//&
             "could not read integer from string L1B_SPH%NF_ORDER: "//&
             trim(L1B_SPH%NF_ORDER))
    NF_Order_Max = -1 ! use -1 here to signal the error
    return

  end function get_NF_Order_Max
    !  #]

  !---------------------------------------------
end module L1B_SPH
