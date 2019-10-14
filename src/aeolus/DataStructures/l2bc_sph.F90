module L2BC_SPH
  !  #[ Documentation

  !
  ! this module defines the Specific Product Header for the ee_cfi fileformat
  ! for the L2B/L2C processor wind product data files
  ! The SPH format may differ for different filedefinitions, therefore
  ! we use a private definition for this filetype only
  !
  ! for a description, see 
  ! AE-IF-ECMWF-L2BP-001 (L2B IODD), sec.4.2, table 11
  !
  ! Written by J. de Kloe (KNMI)
  !
  ! History:
  !   28-Nov-2005 P. Poli     Added routine Write_L2B_SPH_to_KVT
  !   28-Nov-2005 P. Poli     Added number variables in SPH
  !   ...         J. de Kloe  small correction in USE statements
  !   02-Mar-2006 J. de Kloe  adapted to changes in XML_module
  !   13-Mar-2006 J. de Kloe  Add M_Meas parameter
  !   13-Mar-2006 J. de Kloe  added Read_L2B_SPH_from_KVT and 
  !                           GetByteSize_L2B_SPH_KVT routines
  !   26-Apr-2006 D. Tan      Update for IODD Draft 1.0D
  !   13-Jul-2006 D. Tan      Re-order DSDs
  !   17-Jul-2006 D. Tan      New L2B DSDs (Aeolus_Level_1B_Product 
  !                           and Clim_Product)
  !   18-Jul-2006 D. Tan      Additional L1B statistics
  !   18-Sep-2006 P. Poli     Removed remaining instances of L1B_File_Name
  !   26-Oct-2006 D. Tan      Generalize to L2BC, i.e. L2C-specific DSDs
  !   15-Nov-2006 J. de Kloe  reintroduced the Read_L2B_SPH_from_KVT
  !                           and GetByteSize_L2B_SPH_KVT code from march 13
  !   15-Nov-2006 J. de Kloe  Added 4 integer L2C items to the struct 
  !                           and implemented L2C handling in many routines
  !   01-Dec-2006 D. Tan      Change integer L2C items to bin-level
  !   20-Feb-2007 J. de Kloe  changed filling of intersection lat-lon values to
  !                           use integers as input to prevent rounding issues
  !   23-Feb-2007 J. de Kloe  some small corrections to the AsciiWrite code
  !                           and added some Get* routines
  !   02-Mar-2007 J. de Kloe  adapted to the latest IODD change (reordering of
  !                           DSD's and replaced routine add_L2B_SPH_item() by
  !                           the more generic xml_add_SPH_item defined in 
  !                           xml_module.F90
  !   09-Mar-2007 D. Tan      Use ee_sph_name.
  !   15-Mar-2007 J. de Kloe  removed use of SummaryVars
  !   07-Jun-2007 J. de Kloe  adapted to changed xml interface
  !   18-Jun-2007 J. de Kloe  cleaned Fill_L2BC_SPH_items subroutine
  !   03-Sep-2007 P. Poli     added tests to prevent allocation of 
  !                           DSDs if they have already been allocated
  !                           inside routine Get_L2BC_SPH_from_xml_tree
  !   16-Jan-2008 J. de Kloe  phase out integer kind i_ 
  !   01-Oct-2008 J. de Kloe  make a number of string truncations 
  !                           explicit to avoid warnings with gfortran
  !   12-Jul-2010 J. de Kloe  added error handlers on several write statements
  !   18-Nov=2010 J. de Kloe  implemented units for those items that need
  !                           it and added and activated the AsciiWrite routine
  !   23-Mar-2011 J. de Kloe  replaced all print statements by logmsg() calls
  !   23-Mar-2011 J. de Kloe  remove use of the name 'variable' since that has
  !                           become a reserved fortran attribute in 
  !                           fortran2003. This hopefully will prevent 
  !                           future trouble when compilers start to implement
  !                           the fortran2003 standard. See also:
  !                      http://developers.sun.com/solaris/articles/f2k.html
  !                           (thanks to the emacs syntax highlighting
  !                           feature that pointed me to this)
  !   25-Mar-2011 J. de Kloe  adapt the the changed datasetdescriptor interface
  !   11-Apr-2011 J. de Kloe  added units in the xml handling
  !   13-Sep-2011 J. de Kloe  change counters for meas. and obs. to IntAus
  !   21-Sep-2011 J. de Kloe  phase out the last few warmup related fields
  !   10-Nov-2011 J. de Kloe  phase out use of N_Meas_Max
  !   23-Nov-2011 J. de Kloe  split the PCD ADS into 3 parts
  !   21-Feb-2012 J. de Kloe  small bugfix in DS naming
  !   28-Feb-2012 J. de Kloe  adapted to changed l2bc_datastructure
  !   08-Mar-2012 J. de Kloe  rename l2b_brc_pcd_ads to l2b_brc_pcd_ads
  !   14-Mar-2012 J. de Kloe  bugfix in GetByteSize_L2BC_SPH_KVT
  !   15-Mar-2012 J. de Kloe  split Fill_L2BC_SPH_items in Fill_L2B_SPH_items
  !                           and Fill_L2C_SPH_items
  !   16-Mar-2012 J. de Kloe  added Mie/Rayleigh grouping DSD's
  !   20-Mar-2012 J. de Kloe  phase out N_Obs_Max_Mie/N_Obs_Max_Rayleigh
  !   18-Apr-2012 J. de Kloe  update to the new CM situation
  !   27-Nov-2012 J. de Kloe  use uppercase KVT tagnames
  !   24-Sep-2012 J. de Kloe  remove old debug print
  !   03-Mar-2014 J. de Kloe  move to buffering file IO for binary files
  !   12-Jul-2016 M. Rennie   Change NumMeasurements to IntAul 
  !
  !  #] 
  !  #[ Modules used

  USE XML_module, only: max_str_len, xml_node_type, xml_node_get_string, &
                        check_length_xml_item, &
                        check_string_length, xml_tree_set_string_node_value, &
                        xml_tree_add_child, ee_vh_name, ee_sph_name, &
                        xml_tree_add_and_set_attribute, &
                        xml_add_SPH_item, xml_tree_read_string_attribute

  USE EE_CFI_Datatypes, only: &
       IntAus, maxlen_IntAus, SetIntAus, GetIntAus, &
       IntAul, maxlen_IntAul, SetIntAul, GetIntAul, &
       IntAl,  maxlen_IntAl,  SetIntAl, &
       IntAd, Check_Unit_from_xml_tree, &
       FAdoxy, maxlen_FAdo36, SetFAdo36, &
       maxlen_FAdoxy, SetFAdoFull_or_Missing, &
       Remove_Plus_Sign, FAdoxy, &
       missing_indicator_IntAus, missing_indicator_intaul, &
       missing_indicator_IntAl, missing_indicator_FAdoxy
  USE DataSetDescriptor, only: DSD_type, Init_DSD, AsciiWrite_DSD, &
       Add_DSD_to_xml_SPH, Write_DSD_to_KVT, &
       Get_DSD_from_xml_tree, Read_DSD_from_KVT, &
       GetByteSize_DSD_KVT, Print_DSD, get_start_of_ds, &
       maxlen_DS_Name, maxlen_DS_Type, get_ds_distance, do_ds_distance_check
  USE KVT_module, only: write_kvt_string, write_spare_kvt_string, &
                        read_kvt_string,  read_spare_kvt_string, &
                        Compare_XML_to_KVT_item_Repl
  USE DirectBinaryIO, only: DirectBinaryIO_fileunit_type, &
                            GetFilePointer
  USE L2BC_DS_Settings, only: set_L2BC_string

  ! support modules
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE ErrorHandler, only: no_error, error_allocate, error_programming, &
       error_reading_file, error_writing_file
  USE LunManager, only: fileunit_stdout
  USE Compiler_Features, only: newline
  USE AeolusConstants, only: N_range_gates
  USE Numerics, only: i8_
  !  #]
  !  #[ Type definitions and parameters
  implicit none

  ! Names of attached datasets in L2B products ! maxlen_DS_Name = 28
  character(len=maxlen_DS_Name), parameter :: &
       L2B_DS_Name_Meas_Map_ADS        = "Meas_Map_ADS                "
  character(len=maxlen_DS_Name), parameter :: &
       L2B_DS_Name_Mie_Grouping_ADS    = "Mie_Grouping_ADS            "
  character(len=maxlen_DS_Name), parameter :: &
       L2B_DS_Name_Rayl_Grouping_ADS   = "Rayleigh_Grouping_ADS       "
  character(len=maxlen_DS_Name), parameter :: &
       L2B_DS_Name_Mie_Geoloc_ADS      = "Mie_Geolocation_ADS         "
  character(len=maxlen_DS_Name), parameter :: &
       L2B_DS_Name_Rayl_Geoloc_ADS     = "Rayleigh_Geolocation_ADS    "
  character(len=maxlen_DS_Name), parameter :: &
       L2B_DS_Name_AMD_PCD_ADS         = "AMD_Product_Confid_Data_ADS "
  character(len=maxlen_DS_Name), parameter :: &
       L2B_DS_Name_Meas_PCD_ADS        = "Meas_Product_Confid_Data_ADS"
  character(len=maxlen_DS_Name), parameter :: &
       L2B_DS_Name_Mie_Wind_PCD_ADS    = "Mie_Wind_Prod_Conf_Data_ADS "
  character(len=maxlen_DS_Name), parameter :: &
       L2B_DS_Name_Rayl_Wind_PCD_ADS   = "Rayl_Wind_Prod_Conf_Data_ADS"
  character(len=maxlen_DS_Name),parameter :: &
       L2B_DS_Name_Mie_Wind_MDS        = "Mie_Wind_MDS                "
  character(len=maxlen_DS_Name),parameter :: &
       L2B_DS_Name_Rayl_Wind_MDS       = "Rayleigh_Wind_MDS           "
  character(len=maxlen_DS_Name),parameter :: &
       L2B_DS_Name_Mie_Profile_MDS     = "Mie_Profile_MDS             "
  character(len=maxlen_DS_Name),parameter :: &
       L2B_DS_Name_Rayl_Profile_MDS    = "Rayleigh_Profile_MDS        "
  
  ! Names of attached datasets in L2C products
  character(len=maxlen_DS_Name),parameter :: &
       L2C_DS_Name_Mie_AssimPCD_ADS    = "Mie_Assim_PCD_ADS           "
  character(len=maxlen_DS_Name),parameter :: &
       L2C_DS_Name_Rayl_AssimPCD_ADS   = "Rayl_Assim_PCD_ADS          "
  character(len=maxlen_DS_Name),parameter :: &
       L2C_DS_Name_MieVec_MDS          = "Mie_VecWind_MDS             "
  character(len=maxlen_DS_Name),parameter :: &
       L2C_DS_Name_RayleighVec_MDS     = "Rayleigh_VecWind_MDS        "
  
  ! Names of reference datasets in L2B products
  character(len=maxlen_DS_Name),parameter :: &
       L2B_DS_Name_L1B_Product         = "Aeolus_Level_1B_Product     "
  character(len=maxlen_DS_Name),parameter :: &
       L2B_DS_Name_Aux_Met_MDS         = "Aux_Met_Product             "
  character(len=maxlen_DS_Name),parameter :: &
       L2B_DS_Name_Aux_RBC_Product     = "Aux_RBC_Product             "
  character(len=maxlen_DS_Name),parameter :: &
       L2B_DS_Name_Aux_CLM_Product     = "Aux_Clim_Product            "
  character(len=maxlen_DS_Name),parameter :: &
       L2B_DS_Name_Aux_CAL_Product     = "Aux_Cal_Product             "
  character(len=maxlen_DS_Name),parameter ::&
       L2B_DS_Name_L2B_Param_ADS       = "Level_2B_Proc_Params        "

  ! Names of reference datasets in L2C products
  character(len=maxlen_DS_Name),parameter :: &
       L2C_DS_Name_L2B_Product     = "Aeolus_Level_2B_Product     "
  character(len=maxlen_DS_Name),parameter :: &
       L2C_DS_Name_L2C_Param_ADS   = "Level_2C_Proc_Params        "

  ! Types (Annotation/Measurement) of attached datasets in L2B products
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_Meas_Map_ADS      = "A"
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_Mie_Grouping_ADS  = "A"
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_Rayl_Grouping_ADS = "A"
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_Mie_Geoloc_ADS    = "A"
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_Rayl_Geoloc_ADS   = "A"
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_AMD_PCD_ADS       = "A"
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_Meas_PCD_ADS      = "A"
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_Mie_Wind_PCD_ADS  = "A"
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_Rayl_Wind_PCD_ADS = "A"
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_Mie_Wind_MDS      = "M"
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_Rayl_Wind_MDS     = "M"
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_Mie_Profile_MDS   = "M"
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_Rayl_Profile_MDS  = "M"
  
  ! Types (Annotation/Measurement) of attached datasets in L2C products
  character(len=maxlen_DS_Type),parameter :: L2C_DS_Type_Mie_AssimPCD_ADS  = "A"
  character(len=maxlen_DS_Type),parameter :: L2C_DS_Type_Rayl_AssimPCD_ADS = "A"
  character(len=maxlen_DS_Type),parameter :: L2C_DS_Type_MieVec_MDS        = "M"
  character(len=maxlen_DS_Type),parameter :: L2C_DS_Type_RayleighVec_MDS   = "M"

  ! DS_Types for "reference datasets" in the L2B product file
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_L1B_Product       = "R"
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_Aux_Met_MDS       = "R"
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_Aux_RBC_Product   = "R"
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_Aux_CLM_Product   = "R"
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_Aux_CAL_Product   = "R"
  character(len=maxlen_DS_Type),parameter :: L2B_DS_Type_L2B_Param_ADS     = "R"

  ! DS_Types for "reference datasets" in the L2C product file
  character(len=maxlen_DS_Type),parameter :: L2C_DS_Type_L2B_Product       = "R"
  character(len=maxlen_DS_Type),parameter :: L2C_DS_Type_L2C_Param_ADS     = "R"

  integer, parameter :: maxlen_SPH_Descriptor   = 28

  ! these numbers are constant for the L2B and L2C file types
  ! but since they are used both in this module, and in the 
  ! l2bc_datastructure module, it is better to use parameters for them
  character(len=2), parameter :: Num_DSD_string_L2B="19"
  character(len=2), parameter :: Num_DSD_string_L2C="25"
  integer,          parameter :: Num_DSD_L2B = 19
  integer,          parameter :: Num_DSD_L2C = 25
  integer,          parameter :: Num_DS_L2B  = 13 ! used by the l2b writer
  integer,          parameter :: Num_DS_L2C  = 17 ! used by the l2c writer

  TYPE L2BC_SPH_type
     !  #[
     character(len=maxlen_SPH_Descriptor) :: SPH_Descriptor
     ! Spare_1
     ! these next 8 numbers are needed to allocate the L2BC datastructure
     ! before the actual binary data can be read
     character(len=maxlen_IntAul) :: NumMeasurements
     character(len=maxlen_IntAus) :: NumMieGroups
     character(len=maxlen_IntAus) :: NumRayleighGroups
     character(len=maxlen_IntAul) :: NumMieWindResults
     character(len=maxlen_IntAul) :: NumRayleighWindResults
     ! TODO: to make things consistent, the next 2 should have type IntAul
     ! since the profile_id also has this data type
     character(len=maxlen_IntAus) :: NumMieProfiles
     character(len=maxlen_IntAus) :: NumRayleighProfiles
     character(len=maxlen_IntAus) :: NumAMDprofiles
     !
     character(len=maxlen_IntAl)  :: Intersect_Start_Lat
     character(len=maxlen_IntAl)  :: Intersect_Start_Long
     character(len=maxlen_IntAl)  :: Intersect_Stop_Lat
     character(len=maxlen_IntAl)  :: Intersect_Stop_Long
     character(len=maxlen_FAdo36) :: Sat_Track
     !
     ! Spare_2
     !
     ! report nr of profiles that hold at least one valid wind retrieval
     character(len=maxlen_IntAus) :: Num_Valid_Clear_Mie_Profiles
     character(len=maxlen_IntAus) :: Num_Valid_Clear_Rayleigh_Prof
     character(len=maxlen_IntAus) :: Num_Valid_Cloud_Mie_Profiles
     character(len=maxlen_IntAus) :: Num_Valid_Cloud_Rayleigh_Prof
     !
     ! report nr of profiles that hold no valid wind retrieval at all
     character(len=maxlen_IntAus) :: Num_Invalid_Clear_Mie_Profiles
     character(len=maxlen_IntAus) :: Num_Invalid_Clear_Rayleigh_Prof
     character(len=maxlen_IntAus) :: Num_Invalid_Cloud_Mie_Profiles
     character(len=maxlen_IntAus) :: Num_Invalid_Cloud_Rayleigh_Prof
     !
     ! report nr of profiles reaching the surface
     character(len=maxlen_IntAus) :: Num_Profiles_Surface_Mie
     character(len=maxlen_IntAus) :: Num_Profiles_Surface_Ray
     !
     ! report nr of individual valid wind retrievals
     character(len=maxlen_IntAul) :: Num_Valid_Clear_Winds_L2B_Mie
     character(len=maxlen_IntAul) :: Num_Valid_Clear_Winds_L2B_Ray
     character(len=maxlen_IntAul) :: Num_Valid_Cloud_Winds_L2B_Mie
     character(len=maxlen_IntAul) :: Num_Valid_Cloud_Winds_L2B_Ray
     !
     ! report nr of individual invalid wind retrievals
     character(len=maxlen_IntAul) :: Num_Invalid_Clear_Winds_L2B_Mie
     character(len=maxlen_IntAul) :: Num_Invalid_Clear_Winds_L2B_Ray
     character(len=maxlen_IntAul) :: Num_Invalid_Cloud_Winds_L2B_Mie
     character(len=maxlen_IntAul) :: Num_Invalid_Cloud_Winds_L2B_Ray
     !                               1234567890123456789012345678901
     !
     ! Spare_3
     !
     ! the L2C elements:
     !
     ! report nr of individual valid wind retrievals
     character(len=maxlen_IntAul) :: Num_Valid_Clear_Winds_L2C_Mie  ! (L2C only)
     character(len=maxlen_IntAul) :: Num_Valid_Clear_Winds_L2C_Ray  ! (L2C only)
     character(len=maxlen_IntAul) :: Num_Valid_Cloud_Winds_L2C_Mie  ! (L2C only)
     character(len=maxlen_IntAul) :: Num_Valid_Cloud_Winds_L2C_Ray  ! (L2C only)
     !
     ! report nr of individual invalid wind retrievals
     character(len=maxlen_IntAul) :: Num_Invalid_Clear_Winds_L2C_Mie !(L2C only)
     character(len=maxlen_IntAul) :: Num_Invalid_Clear_Winds_L2C_Ray !(L2C only)
     character(len=maxlen_IntAul) :: Num_Invalid_Cloud_Winds_L2C_Mie !(L2C only)
     character(len=maxlen_IntAul) :: Num_Invalid_Cloud_Winds_L2C_Ray !(L2C only)
     !                               1234567890123456789012345678901
     !
     ! Spare_4 (L2C only)
     !
     ! the 13 attached L2B-related DSD's
     TYPE(DSD_type), pointer :: Meas_Map_DSD
     TYPE(DSD_type), pointer :: Mie_Grouping_DSD
     TYPE(DSD_type), pointer :: Rayleigh_Grouping_DSD
     TYPE(DSD_type), pointer :: Mie_Geolocation_DSD
     TYPE(DSD_type), pointer :: Rayleigh_Geolocation_DSD
     TYPE(DSD_type), pointer :: AMD_PCD_DSD
     TYPE(DSD_type), pointer :: Meas_PCD_DSD
     TYPE(DSD_type), pointer :: Mie_Wind_PCD_DSD
     TYPE(DSD_type), pointer :: Rayleigh_Wind_PCD_DSD
     TYPE(DSD_type), pointer :: Mie_Wind_DSD
     TYPE(DSD_type), pointer :: Rayleigh_Wind_DSD
     TYPE(DSD_type), pointer :: Mie_Profile_DSD
     TYPE(DSD_type), pointer :: Rayleigh_Profile_DSD
     ! the 4 attached L2C-related DSDs
     TYPE(DSD_type), pointer :: Mie_Assim_PCD_DSD      ! (L2C only)
     TYPE(DSD_type), pointer :: Rayleigh_Assim_PCD_DSD ! (L2C only)
     TYPE(DSD_type), pointer :: Mie_VecWind_DSD        ! (L2C only)
     TYPE(DSD_type), pointer :: Rayleigh_VecWind_DSD   ! (L2C only)
     ! the 6 referenced L2B-related DSD's
     TYPE(DSD_type), pointer :: L1B_DSD
     TYPE(DSD_type), pointer :: Met_DSD
     TYPE(DSD_type), pointer :: RBC_DSD
     TYPE(DSD_type), pointer :: CLM_DSD
     TYPE(DSD_type), pointer :: CAL_DSD
     TYPE(DSD_type), pointer :: L2B_Param_DSD
     ! the 2 referenced L2C-related DSD's
     TYPE(DSD_type), pointer :: L2B_DSD              ! (L2C only)
     TYPE(DSD_type), pointer :: L2C_Param_DSD        ! (L2C only)
     !
  END TYPE L2BC_SPH_type
    !  #]

  !  #]
  !  #[ Module interface
  ! all is public for the moment
  !  #]
contains
  !---------------------------------
  subroutine Init_L2BC_SPH(L2BC_SPH,error_flag)
    !  #[
    TYPE(L2BC_SPH_type), pointer     :: L2BC_SPH
    integer,             intent(out) :: error_flag
    
    error_flag = no_error
    IF (.not. associated(L2BC_SPH)) THEN
       call logmsg(log_error,"ERROR in Init_L2BC_SPH(): "//&
            "The pointer to this L2BC_SPH seems not associated !!")
       error_flag = error_programming
       return
    END IF

    ! see the remark in MainProductHeader.F90 for the reason why I use
    ! the form x(:)=' ' to initialise the strings

    L2BC_SPH%SPH_Descriptor(:)                = ' '
    !
    ! Spare_1
    !
    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%NumMeasurements,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAus(missing_indicator_IntAus,&
         L2BC_SPH%NumMieGroups,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAus(missing_indicator_IntAus,&
         L2BC_SPH%NumRayleighGroups,error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%NumMieWindResults,error_flag)
    IF (error_flag .ne. no_error) goto 999
    
    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%NumRayleighWindResults,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAus(missing_indicator_IntAus,&
         L2BC_SPH%NumMieProfiles,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAus(missing_indicator_IntAus,&
         L2BC_SPH%NumRayleighProfiles,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAus(missing_indicator_IntAus,&
         L2BC_SPH%NumAMDprofiles,error_flag)
    IF (error_flag .ne. no_error) goto 999

    !
    call SetIntAl(missing_indicator_IntAl,&
         L2BC_SPH%Intersect_Start_Lat,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
         L2BC_SPH%Intersect_Start_Long,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
         L2BC_SPH%Intersect_Stop_Lat,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAl(missing_indicator_IntAl,&
         L2BC_SPH%Intersect_Stop_Long,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetFAdo36(missing_indicator_FAdoxy,&
         L2BC_SPH%Sat_Track,error_flag)
    IF (error_flag .ne. no_error) goto 999
    !
    ! Spare_2
    !
    call SetIntAus(missing_indicator_IntAus,&
         L2BC_SPH%Num_Valid_Clear_Mie_Profiles,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAus(missing_indicator_IntAus,&
         L2BC_SPH%Num_Valid_Clear_Rayleigh_Prof,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAus(missing_indicator_IntAus,&
         L2BC_SPH%Num_Valid_Cloud_Mie_Profiles,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAus(missing_indicator_IntAus,&
         L2BC_SPH%Num_Valid_Cloud_Rayleigh_Prof,error_flag)
    IF (error_flag .ne. no_error) goto 999

    !
    call SetIntAus(missing_indicator_IntAus,&
         L2BC_SPH%Num_Invalid_Clear_Mie_Profiles,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAus(missing_indicator_IntAus,&
         L2BC_SPH%Num_Invalid_Clear_Rayleigh_Prof,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAus(missing_indicator_IntAus,&
         L2BC_SPH%Num_Invalid_Cloud_Mie_Profiles,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAus(missing_indicator_IntAus,&
         L2BC_SPH%Num_Invalid_Cloud_Rayleigh_Prof,error_flag)
    IF (error_flag .ne. no_error) goto 999

    !
    call SetIntAus(missing_indicator_IntAus,&
         L2BC_SPH%Num_Profiles_Surface_Mie,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAus(missing_indicator_IntAus,&
         L2BC_SPH%Num_Profiles_Surface_Ray,error_flag)
    IF (error_flag .ne. no_error) goto 999

    !
    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%Num_Valid_Clear_Winds_L2B_Mie,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%Num_Valid_Clear_Winds_L2B_Ray,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%Num_Valid_Cloud_Winds_L2B_Mie,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%Num_Valid_Cloud_Winds_L2B_Ray,error_flag)
    IF (error_flag .ne. no_error) goto 999

    !
    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%Num_Invalid_Clear_Winds_L2B_Mie,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%Num_Invalid_Clear_Winds_L2B_Ray,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%Num_Invalid_Cloud_Winds_L2B_Mie,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%Num_Invalid_Cloud_Winds_L2B_Ray,error_flag)
    IF (error_flag .ne. no_error) goto 999

    !
    ! Spare_3
    !
    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%Num_Valid_Clear_Winds_L2C_Mie,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%Num_Valid_Clear_Winds_L2C_Ray,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%Num_Valid_Cloud_Winds_L2C_Mie,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%Num_Valid_Cloud_Winds_L2C_Ray,error_flag)
    IF (error_flag .ne. no_error) goto 999

    !
    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%Num_Invalid_Clear_Winds_L2C_Mie,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%Num_Invalid_Clear_Winds_L2C_Ray,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%Num_Invalid_Cloud_Winds_L2C_Mie,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call SetIntAul(missing_indicator_IntAul,&
         L2BC_SPH%Num_Invalid_Cloud_Winds_L2C_Ray,error_flag)
    IF (error_flag .ne. no_error) goto 999

    !
    ! spare 4 
    !
    nullify(L2BC_SPH%Meas_Map_DSD)             ! L2B
    nullify(L2BC_SPH%Mie_Grouping_DSD)         ! L2B
    nullify(L2BC_SPH%Rayleigh_Grouping_DSD)    ! L2B
    nullify(L2BC_SPH%Mie_Geolocation_DSD)      ! L2B
    nullify(L2BC_SPH%Rayleigh_Geolocation_DSD) ! L2B
    nullify(L2BC_SPH%AMD_PCD_DSD)              ! L2B
    nullify(L2BC_SPH%Meas_PCD_DSD)             ! L2B
    nullify(L2BC_SPH%Mie_Wind_PCD_DSD)         ! L2B
    nullify(L2BC_SPH%Rayleigh_Wind_PCD_DSD)    ! L2B
    nullify(L2BC_SPH%Mie_Wind_DSD)             ! L2B
    nullify(L2BC_SPH%Rayleigh_Wind_DSD)        ! L2B
    nullify(L2BC_SPH%Mie_Profile_DSD)          ! L2B
    nullify(L2BC_SPH%Rayleigh_Profile_DSD)     ! L2B

    nullify(L2BC_SPH%Mie_Assim_PCD_DSD)        ! L2C
    nullify(L2BC_SPH%Rayleigh_Assim_PCD_DSD)   ! L2C
    nullify(L2BC_SPH%Mie_VecWind_DSD)          ! L2C
    nullify(L2BC_SPH%Rayleigh_VecWind_DSD)     ! L2C

    nullify(L2BC_SPH%L1B_DSD)       ! L2B
    nullify(L2BC_SPH%Met_DSD)       ! L2B
    nullify(L2BC_SPH%RBC_DSD)       ! L2B
    nullify(L2BC_SPH%CLM_DSD)       ! L2B
    nullify(L2BC_SPH%CAL_DSD)       ! L2B
    nullify(L2BC_SPH%L2B_Param_DSD) ! L2B

    nullify(L2BC_SPH%L2B_DSD)       ! L2C
    nullify(L2BC_SPH%L2C_Param_DSD) ! L2C

    return

999 call logmsg(log_error,'aborting Init_L2BC_SPH')
    return

  end subroutine Init_L2BC_SPH
    !  #]
  subroutine Print_L2BC_SPH(L2BC_SPH,prefix,L2C_flag,error_flag)
    !  #[
    TYPE(L2BC_SPH_type), pointer     :: L2BC_SPH   ! input
    character(len=*),    intent(in)  :: prefix     ! input
    logical,             intent(in)  :: L2C_flag   ! switch
    integer,             intent(out) :: error_flag ! output

    call AsciiWrite_L2BC_SPH(L2BC_SPH,fileunit_stdout,prefix,&
                             L2C_flag,error_flag)
    if (error_flag .ne. no_error) return

  end subroutine Print_L2BC_SPH
    !  #]
  subroutine AsciiWrite_L2BC_SPH(L2BC_SPH,fileunit,prefix,&
                                 L2C_flag,error_flag)
    !  #[
    TYPE(L2BC_SPH_type), pointer     :: L2BC_SPH
    integer,             intent(in)  :: fileunit
    character(len=*),    intent(in)  :: prefix
    logical,             intent(in)  :: L2C_flag
    integer,             intent(out) :: error_flag

    ! local variable
    character(len=256) :: txt

    error_flag = no_error

    IF (.not. associated(L2BC_SPH)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//"[seems not associated]"
       return
    END IF

    txt = L2BC_SPH%SPH_Descriptor
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Sph_Descriptor                = "//trim(txt)

    ! Spare_1

    txt = L2BC_SPH%NumMeasurements
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%NumMeasurements               = "//trim(txt)

    txt = L2BC_SPH%NumMieGroups
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%NumMieGroups                  = "//trim(txt)

    txt = L2BC_SPH%NumRayleighGroups
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%NumRayleighGroups             = "//trim(txt)

    txt = L2BC_SPH%NumMieWindResults
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%NumMieWindResults             = "//trim(txt)

    txt = L2BC_SPH%NumRayleighWindResults
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%NumRayleighWindResults        = "//trim(txt)

    txt = L2BC_SPH%NumMieProfiles
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%NumMieProfiles                = "//trim(txt)

    txt = L2BC_SPH%NumRayleighProfiles
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%NumRayleighProfiles           = "//trim(txt)

    txt = L2BC_SPH%NumAMDprofiles
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%NumAMDprofiles                = "//trim(txt)

    txt = L2BC_SPH%Intersect_Start_Lat
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Intersect_Start_Lat           = "//trim(txt)

    txt = L2BC_SPH%Intersect_Start_Long
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Intersect_Start_Long          = "//trim(txt)

    txt = L2BC_SPH%Intersect_Stop_Lat
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Intersect_Stop_Lat            = "//trim(txt)

    txt = L2BC_SPH%Intersect_Stop_Long
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Intersect_Stop_Long           = "//trim(txt)

    txt = L2BC_SPH%Sat_Track
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Sat_Track                     = "//trim(txt)

    ! Spare_2

    txt = L2BC_SPH%Num_Valid_Clear_Mie_Profiles
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Valid_Clear_Mie_Profiles  = "//trim(txt)

    txt = L2BC_SPH%Num_Valid_Clear_Rayleigh_Prof
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Valid_Clear_Rayleigh_Prof = "//trim(txt)

    txt = L2BC_SPH%Num_Valid_Cloud_Mie_Profiles
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Valid_Cloud_Mie_Profiles  = "//trim(txt)

    txt = L2BC_SPH%Num_Valid_Cloud_Rayleigh_Prof
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Valid_Cloud_Rayleigh_Prof = "//trim(txt)

    txt = L2BC_SPH%Num_Invalid_Clear_Mie_Profiles
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Invalid_Clear_Mie_Profiles  = "//trim(txt)

    txt = L2BC_SPH%Num_Invalid_Clear_Rayleigh_Prof
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Invalid_Clear_Rayleigh_Prof = "//trim(txt)

    txt = L2BC_SPH%Num_Invalid_Cloud_Mie_Profiles
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Invalid_Cloud_Mie_Profiles  = "//trim(txt)

    txt = L2BC_SPH%Num_Invalid_Cloud_Rayleigh_Prof
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Invalid_Cloud_Rayleigh_Prof = "//trim(txt)
    !

    txt = L2BC_SPH%Num_Profiles_Surface_Mie
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Profiles_Surface_Mie = "//trim(txt)

    txt = L2BC_SPH%Num_Profiles_Surface_Ray
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Profiles_Surface_Ray = "//trim(txt)

    txt = L2BC_SPH%Num_Valid_Clear_Winds_L2B_Mie
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Valid_Clear_Winds_L2B_Mie = "//trim(txt)

    txt = L2BC_SPH%Num_Valid_Clear_Winds_L2B_Ray
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Valid_Clear_Winds_L2B_Ray = "//trim(txt)

    txt = L2BC_SPH%Num_Valid_Cloud_Winds_L2B_Mie
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Valid_Cloud_Winds_L2B_Mie = "//trim(txt)

    txt = L2BC_SPH%Num_Valid_Cloud_Winds_L2B_Ray
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Valid_Cloud_Winds_L2B_Ray = "//trim(txt)

    txt = L2BC_SPH%Num_Invalid_Clear_Winds_L2B_Mie
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Invalid_Clear_Winds_L2B_Mie = "//trim(txt)

    txt = L2BC_SPH%Num_Invalid_Clear_Winds_L2B_Ray
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Invalid_Clear_Winds_L2B_Ray = "//trim(txt)

    txt = L2BC_SPH%Num_Invalid_Cloud_Winds_L2B_Mie
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Invalid_Cloud_Winds_L2B_Mie = "//trim(txt)

    txt = L2BC_SPH%Num_Invalid_Cloud_Winds_L2B_Ray
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Invalid_Cloud_Winds_L2B_Ray = "//trim(txt)

    ! Spare_3

    IF (L2C_flag) THEN

       txt = L2BC_SPH%Num_Valid_Clear_Winds_L2C_Mie
       IF (len_trim(txt).eq.0) txt = "[empty]"
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Num_Valid_Clear_Winds_L2C_Mie = "//trim(txt)
       
       txt = L2BC_SPH%Num_Valid_Clear_Winds_L2C_Ray
       IF (len_trim(txt).eq.0) txt = "[empty]"
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Num_Valid_Clear_Winds_L2C_Ray = "//trim(txt)

       txt = L2BC_SPH%Num_Valid_Cloud_Winds_L2C_Mie
       IF (len_trim(txt).eq.0) txt = "[empty]"
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Num_Valid_Cloud_Winds_L2C_Mie = "//trim(txt)
       
       txt = L2BC_SPH%Num_Valid_Cloud_Winds_L2C_Ray
       IF (len_trim(txt).eq.0) txt = "[empty]"
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Num_Valid_Cloud_Winds_L2C_Ray = "//trim(txt)
       
       txt = L2BC_SPH%Num_Invalid_Clear_Winds_L2C_Mie
       IF (len_trim(txt).eq.0) txt = "[empty]"
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Num_Invalid_Clear_Winds_L2C_Mie = "//trim(txt)
       
       txt = L2BC_SPH%Num_Invalid_Clear_Winds_L2C_Ray
       IF (len_trim(txt).eq.0) txt = "[empty]"
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Num_Invalid_Clear_Winds_L2C_Ray = "//trim(txt)
       
       txt = L2BC_SPH%Num_Invalid_Cloud_Winds_L2C_Mie
       IF (len_trim(txt).eq.0) txt = "[empty]"
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Num_Invalid_Cloud_Winds_L2C_Mie = "//trim(txt)
       
       txt = L2BC_SPH%Num_Invalid_Cloud_Winds_L2C_Ray
       IF (len_trim(txt).eq.0) txt = "[empty]"
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Num_Invalid_Cloud_Winds_L2C_Ray = "//trim(txt)

       ! Spare_4

    END IF

    call AsciiWrite_DSD(L2BC_SPH%Meas_Map_DSD,fileunit,&
         trim(prefix)//"%Meas_Map_DSD",error_flag)
    IF (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2BC_SPH%Mie_Grouping_DSD,fileunit,&
         trim(prefix)//"%Mie_Grouping_DSD",error_flag)
    IF (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2BC_SPH%Rayleigh_Grouping_DSD,fileunit,&
         trim(prefix)//"%Rayleigh_Grouping_DSD",error_flag)
    IF (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2BC_SPH%Mie_Geolocation_DSD,fileunit,&
         trim(prefix)//"%Mie_Geolocation_DSD",error_flag)
    IF (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2BC_SPH%Rayleigh_Geolocation_DSD,fileunit,&
         trim(prefix)//"%Rayleigh_Geolocation_DSD",error_flag)
    IF (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2BC_SPH%AMD_PCD_DSD, fileunit, &
         trim(prefix)//"%AMD_PCD_DSD",error_flag)
    IF (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2BC_SPH%Meas_PCD_DSD, fileunit, &
         trim(prefix)//"%Meas_PCD_DSD",error_flag)
    IF (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2BC_SPH%Mie_Wind_PCD_DSD, fileunit, &
         trim(prefix)//"%Mie_Wind_PCD_DSD",error_flag)
    IF (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2BC_SPH%Rayleigh_Wind_PCD_DSD, fileunit, &
         trim(prefix)//"%Rayleigh_Wind_PCD_DSD",error_flag)
    IF (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2BC_SPH%Mie_Wind_DSD, fileunit, &
         trim(prefix)//"%Mie_Wind_DSD",error_flag)
    IF (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2BC_SPH%Rayleigh_Wind_DSD, fileunit, &
         trim(prefix)//"%Rayleigh_Wind_DSD",error_flag)
    IF (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2BC_SPH%Mie_Profile_DSD, fileunit, &
         trim(prefix)//"%Mie_Profile_DSD",error_flag)
    IF (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2BC_SPH%Rayleigh_Profile_DSD, fileunit, &
         trim(prefix)//"%Rayleigh_Profile_DSD",error_flag)
    IF (error_flag .ne. no_error) return

    IF (L2C_flag) THEN
       call AsciiWrite_DSD(L2BC_SPH%Mie_Assim_PCD_DSD, fileunit, &
            trim(prefix)//"%Mie_Assim_PCD_DS",error_flag)
       IF (error_flag .ne. no_error) return
       call AsciiWrite_DSD(L2BC_SPH%Rayleigh_Assim_PCD_DSD, fileunit, &
            trim(prefix)//"%Rayleigh_Assim_PCD_DS",error_flag)
       IF (error_flag .ne. no_error) return
       call AsciiWrite_DSD(L2BC_SPH%Mie_VecWind_DSD, fileunit, &
            trim(prefix)//"%Mie_VecWind_DSD",error_flag)
       IF (error_flag .ne. no_error) return
       call AsciiWrite_DSD(L2BC_SPH%Rayleigh_VecWind_DSD, fileunit, &
         trim(prefix)//"%Rayleigh_VecWind_DSD",error_flag)
       IF (error_flag .ne. no_error) return
    END IF
    
    call AsciiWrite_DSD(L2BC_SPH%L1B_DSD, fileunit, &
         trim(prefix)//"%L1B_DSD",error_flag)
    IF (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2BC_SPH%Met_DSD, fileunit, &
         trim(prefix)//"%Met_DSD",error_flag)
    IF (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2BC_SPH%RBC_DSD, fileunit, &
         trim(prefix)//"%RBC_DSD",error_flag)
    IF (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2BC_SPH%CLM_DSD, fileunit, &
         trim(prefix)//"%CLM_DSD",error_flag)
    IF (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2BC_SPH%CAL_DSD, fileunit, &
         trim(prefix)//"%CAL_DSD",error_flag)
    IF (error_flag .ne. no_error) return
    call AsciiWrite_DSD(L2BC_SPH%L2B_Param_DSD, fileunit, &
         trim(prefix)//"%L2B_Param_DSD",error_flag)
    IF (error_flag .ne. no_error) return

   IF (L2C_flag) THEN
      call AsciiWrite_DSD(L2BC_SPH%L2B_DSD, fileunit, &
         trim(prefix)//"%L2B_DSD",error_flag)
      IF (error_flag .ne. no_error) return
      call AsciiWrite_DSD(L2BC_SPH%L2C_Param_DSD, fileunit, &
         trim(prefix)//"%L2C_Param_DSD",error_flag)
      IF (error_flag .ne. no_error) return
   ENDIF

   return

999 call logmsg(log_error,"error writing to ascii output file")
   error_flag = error_writing_file

   return

 end subroutine AsciiWrite_L2BC_SPH
    !  #]
  subroutine Delete_L2BC_SPH(L2BC_SPH)
    !  #[

    TYPE(L2BC_SPH_type), pointer :: L2BC_SPH

    IF (associated(L2BC_SPH%Meas_Map_DSD)) &
         deallocate(L2BC_SPH%Meas_Map_DSD)
    IF (associated(L2BC_SPH%Mie_Grouping_DSD)) &
         deallocate(L2BC_SPH%Mie_Grouping_DSD)
    IF (associated(L2BC_SPH%Rayleigh_Grouping_DSD)) &
         deallocate(L2BC_SPH%Rayleigh_Grouping_DSD)
    IF (associated(L2BC_SPH%Mie_Geolocation_DSD)) &
         deallocate(L2BC_SPH%Mie_Geolocation_DSD)
    IF (associated(L2BC_SPH%Rayleigh_Geolocation_DSD)) &
         deallocate(L2BC_SPH%Rayleigh_Geolocation_DSD)
    IF (associated(L2BC_SPH%AMD_PCD_DSD)) &
         deallocate(L2BC_SPH%AMD_PCD_DSD)
    IF (associated(L2BC_SPH%Meas_PCD_DSD)) &
         deallocate(L2BC_SPH%Meas_PCD_DSD)
    IF (associated(L2BC_SPH%Mie_Wind_PCD_DSD)) &
         deallocate(L2BC_SPH%Mie_Wind_PCD_DSD)
    IF (associated(L2BC_SPH%Rayleigh_Wind_PCD_DSD)) &
         deallocate(L2BC_SPH%Rayleigh_Wind_PCD_DSD)
    IF (associated(L2BC_SPH%Mie_Wind_DSD)) &
         deallocate(L2BC_SPH%Mie_Wind_DSD)
    IF (associated(L2BC_SPH%Rayleigh_Wind_DSD)) &
         deallocate(L2BC_SPH%Rayleigh_Wind_DSD)
    IF (associated(L2BC_SPH%Mie_Profile_DSD)) &
         deallocate(L2BC_SPH%Mie_Profile_DSD)
    IF (associated(L2BC_SPH%Rayleigh_Profile_DSD)) &
         deallocate(L2BC_SPH%Rayleigh_Profile_DSD)

    IF (associated(L2BC_SPH%Mie_Assim_PCD_DSD)) &
         deallocate(L2BC_SPH%Mie_Assim_PCD_DSD)
    IF (associated(L2BC_SPH%Rayleigh_Assim_PCD_DSD)) &
         deallocate(L2BC_SPH%Rayleigh_Assim_PCD_DSD)
    IF (associated(L2BC_SPH%Mie_VecWind_DSD)) &
         deallocate(L2BC_SPH%Mie_VecWind_DSD)
    IF (associated(L2BC_SPH%Rayleigh_VecWind_DSD)) &
         deallocate(L2BC_SPH%Rayleigh_VecWind_DSD)

    IF (associated(L2BC_SPH%L1B_DSD)) &
         deallocate(L2BC_SPH%L1B_DSD)
    IF (associated(L2BC_SPH%Met_DSD)) &
         deallocate(L2BC_SPH%Met_DSD)
    IF (associated(L2BC_SPH%RBC_DSD)) &
         deallocate(L2BC_SPH%RBC_DSD)
    IF (associated(L2BC_SPH%CLM_DSD)) &
         deallocate(L2BC_SPH%CLM_DSD)
    IF (associated(L2BC_SPH%CAL_DSD)) &
         deallocate(L2BC_SPH%CAL_DSD)
    IF (associated(L2BC_SPH%L2B_Param_DSD)) &
         deallocate(L2BC_SPH%L2B_Param_DSD)

    IF (associated(L2BC_SPH%L2B_DSD)) &
         deallocate(L2BC_SPH%L2B_DSD)
    IF (associated(L2BC_SPH%L2C_Param_DSD)) &
         deallocate(L2BC_SPH%L2C_Param_DSD)

  end subroutine Delete_L2BC_SPH
    !  #]
  subroutine Fill_L2B_SPH_items(L2BC_SPH, SPH_Descriptor, &
       NumMeasurements, &
       NumMieGroups, NumRayleighGroups, NumMieWindResults, &
       NumRayleighWindResults, NumMieProfiles, NumRayleighProfiles, &
       NumAMDprofiles, &
       Intersect_Start_Lat, Intersect_Start_Long, &
       Intersect_Stop_Lat, Intersect_Stop_Long, &
       Sat_Track, &
       Num_Valid_Clear_Mie_Profiles, Num_Valid_Clear_Rayleigh_Prof, &
       Num_Valid_Cloud_Mie_Profiles, Num_Valid_Cloud_Rayleigh_Prof, &
       Num_Invalid_Clear_Mie_Profiles, Num_Invalid_Clear_Rayleigh_Prof, &
       Num_Invalid_Cloud_Mie_Profiles, Num_Invalid_Cloud_Rayleigh_Prof, &
       Num_Profiles_Surface_Mie, Num_Profiles_Surface_Ray, &
       Num_Valid_Clear_Winds_L2B_Mie, Num_Valid_Clear_Winds_L2B_Ray, &
       Num_Valid_Cloud_Winds_L2B_Mie, Num_Valid_Cloud_Winds_L2B_Ray, &
       Num_Invalid_Clear_Winds_L2B_Mie, Num_Invalid_Clear_Winds_L2B_Ray, &
       Num_Invalid_Cloud_Winds_L2B_Mie, Num_Invalid_Cloud_Winds_L2B_Ray, &
       error_flag)
    !  #[

    ! Remark: the DSD structures are not yet filled inside this routine
    ! To get the needed sizes the GetByteSize functions are used,
    ! this is done in the WriteL2Bdata module.
    ! If we would do it here, the SPH module would become dependant
    ! on the L2B_Datastructure module, which in turn is dependent on this
    ! SPH module, and this cyclic dependency cannot be properly compiled.

    TYPE(L2BC_SPH_type), pointer  :: L2BC_SPH       ! filled on output
    character(len=*), intent(in)  :: SPH_Descriptor
    integer(IntAul),  intent(in)  :: NumMeasurements
    integer(IntAus),  intent(in)  :: NumMieGroups
    integer(IntAus),  intent(in)  :: NumRayleighGroups
    integer(IntAul),  intent(in)  :: NumMieWindResults
    integer(IntAul),  intent(in)  :: NumRayleighWindResults
    integer(IntAus),  intent(in)  :: NumMieProfiles
    integer(IntAus),  intent(in)  :: NumRayleighProfiles
    integer(IntAus),  intent(in)  :: NumAMDprofiles
    integer(IntAl),   intent(in)  :: Intersect_Start_Lat
    integer(IntAl),   intent(in)  :: Intersect_Start_Long
    integer(IntAl),   intent(in)  :: Intersect_Stop_Lat
    integer(IntAl),   intent(in)  :: Intersect_Stop_Long
    real(FAdoxy),     intent(in)  :: Sat_Track

    integer(IntAus),  intent(in)  :: Num_Valid_Clear_Mie_Profiles
    integer(IntAus),  intent(in)  :: Num_Valid_Clear_Rayleigh_Prof
    integer(IntAus),  intent(in)  :: Num_Valid_Cloud_Mie_Profiles
    integer(IntAus),  intent(in)  :: Num_Valid_Cloud_Rayleigh_Prof
    integer(IntAus),  intent(in)  :: Num_Invalid_Clear_Mie_Profiles
    integer(IntAus),  intent(in)  :: Num_Invalid_Clear_Rayleigh_Prof
    integer(IntAus),  intent(in)  :: Num_Invalid_Cloud_Mie_Profiles
    integer(IntAus),  intent(in)  :: Num_Invalid_Cloud_Rayleigh_Prof
    integer(IntAus),  intent(in)  :: Num_Profiles_Surface_Mie
    integer(IntAus),  intent(in)  :: Num_Profiles_Surface_Ray

    integer(IntAul),  intent(in)  :: Num_Valid_Clear_Winds_L2B_Mie
    integer(IntAul),  intent(in)  :: Num_Valid_Clear_Winds_L2B_Ray
    integer(IntAul),  intent(in)  :: Num_Valid_Cloud_Winds_L2B_Mie
    integer(IntAul),  intent(in)  :: Num_Valid_Cloud_Winds_L2B_Ray
    integer(IntAul),  intent(in)  :: Num_Invalid_Clear_Winds_L2B_Mie
    integer(IntAul),  intent(in)  :: Num_Invalid_Clear_Winds_L2B_Ray
    integer(IntAul),  intent(in)  :: Num_Invalid_Cloud_Winds_L2B_Mie
    integer(IntAul),  intent(in)  :: Num_Invalid_Cloud_Winds_L2B_Ray

    integer,          intent(out) :: error_flag    ! output

    ! local variables
    character(len=maxlen_IntAus) :: txt_IntAus
    character(len=maxlen_IntAul) :: txt_IntAul
    character(len=maxlen_FAdoxy) :: txt_FAdoxy

    ! init
    error_flag = no_error

    IF (.not. associated(L2BC_SPH)) THEN
       call logmsg(log_error,"ERROR in Fill_L2BC_SPH_items(): "//&
            "The pointer to this L2BC_SPH seems not associated !!")
       error_flag = error_programming
       return
    END IF

    !  #[ SPH_Descriptor
    call check_string_length(SPH_Descriptor,"Sph_Descriptor",&
                             maxlen_SPH_Descriptor,"Fill_L2BC_SPH_items") 
    L2BC_SPH%SPH_Descriptor = SPH_Descriptor
    !  #]
    !  #[ NumMeasurements
    IF (NumMeasurements .lt. 0) THEN
       call SetIntAul(NumMeasurements,txt_IntAul,error_flag)
       IF (error_flag .ne. no_error) return
       call logmsg(log_warn,"WARNING in Fill_L2BC_SPH_items(): "//&
            "unlikely value NumMeasurements = "//trim(txt_IntAul))
    END IF
    call SetIntAul(NumMeasurements,L2BC_SPH%NumMeasurements,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ NumMieGroups
    IF (NumMieGroups .lt. 0) THEN
       call SetIntAus(NumMieGroups,txt_IntAus,error_flag)
       IF (error_flag .ne. no_error) return
       call logmsg(log_warn,"WARNING in Fill_L2BC_SPH_items(): "//&
            "unlikely value NumMieGroups = "//trim(txt_IntAus))
    END IF
    call SetIntAus(NumMieGroups,L2BC_SPH%NumMieGroups,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ NumRayleighGroups
    IF (NumRayleighGroups .lt. 0) THEN
       call SetIntAus(NumRayleighGroups,txt_IntAus,error_flag)
       IF (error_flag .ne. no_error) return
       call logmsg(log_warn,"WARNING in Fill_L2BC_SPH_items(): "//&
            "unlikely value NumRayleighGroups = "//trim(txt_IntAus))
    END IF
    call SetIntAus(NumRayleighGroups,L2BC_SPH%NumRayleighGroups,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ NumMieWindResults
    IF (NumMieWindResults .lt. 0) THEN
       call SetIntAul(NumMieWindResults,txt_IntAul,error_flag)
       IF (error_flag .ne. no_error) return
       call logmsg(log_warn,"WARNING in Fill_L2BC_SPH_items(): "//&
            "unlikely value NumMieWindResults = "//trim(txt_IntAus))
    END IF
    call SetIntAul(NumMieWindResults,L2BC_SPH%NumMieWindResults,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ NumRayleighWindResults
    IF (NumRayleighWindResults .lt. 0) THEN
       call SetIntAul(NumRayleighWindResults,txt_IntAul,error_flag)
       IF (error_flag .ne. no_error) return
       call logmsg(log_warn,"WARNING in Fill_L2BC_SPH_items(): "//&
            "unlikely value NumRayleighWindResults = "//trim(txt_IntAul))
    END IF
    call SetIntAul(NumRayleighWindResults,L2BC_SPH%NumRayleighWindResults,&
                   error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ NumMieProfiles
    IF (NumMieProfiles .lt. 0) THEN
       call SetIntAus(NumMieProfiles,txt_IntAus,error_flag)
       IF (error_flag .ne. no_error) return
       call logmsg(log_warn,"WARNING in Fill_L2BC_SPH_items(): "//&
            "unlikely value NumMieProfiles = "//trim(txt_IntAus))
    END IF
    call SetIntAus(NumMieProfiles,L2BC_SPH%NumMieProfiles,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ NumRayleighProfiles
    IF (NumRayleighProfiles .lt. 0) THEN
       call SetIntAus(NumRayleighProfiles,txt_IntAus,error_flag)
       IF (error_flag .ne. no_error) return
       call logmsg(log_warn,"WARNING in Fill_L2BC_SPH_items(): "//&
            "unlikely value NumRayleighProfiles = "//trim(txt_IntAus))
    END IF
    call SetIntAus(NumRayleighProfiles,L2BC_SPH%NumRayleighProfiles,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ NumAMDprofiles
    IF (NumAMDprofiles .lt. 0) THEN
       call SetIntAus(NumAMDprofiles,txt_IntAus,error_flag)
       IF (error_flag .ne. no_error) return
       call logmsg(log_warn,"WARNING in Fill_L2BC_SPH_items(): "//&
            "unlikely value NumAMDprofiles = "//trim(txt_IntAus))
    END IF
    call SetIntAus(NumAMDprofiles,L2BC_SPH%NumAMDprofiles,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Intersect_Start_Lat
    call SetIntAl(Intersect_Start_Lat,L2BC_SPH%Intersect_Start_Lat,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Intersect_Start_Long
    call SetIntAl(Intersect_Start_Long,L2BC_SPH%Intersect_Start_Long,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Intersect_Stop_Lat
    call SetIntAl(Intersect_Stop_Lat,L2BC_SPH%Intersect_Stop_Lat,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Intersect_Stop_Long
    call SetIntAl(Intersect_Stop_Long,L2BC_SPH%Intersect_Stop_Long,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Sat_Track
    IF (Sat_Track .lt. -360. .or. Sat_Track .gt. 360.) THEN
       call SetFAdoFull_or_Missing(Sat_Track,txt_FAdoxy,error_flag)
       IF (error_flag .ne. no_error) return
       call logmsg(log_warn,"WARNING in Fill_L2BC_SPH_items(): "//&
            "Sat_Track ="//trim(txt_FAdoxy),realacc_precision=12)
    END IF
    call SetFAdo36(Sat_Track,L2BC_SPH%Sat_Track,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Num_Valid_Clear_Mie_Profiles
    call SetIntAus(Num_Valid_Clear_Mie_Profiles,&
                   L2BC_SPH%Num_Valid_Clear_Mie_Profiles,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Num_Valid_Clear_Rayleigh_Prof
    call SetIntAus(Num_Valid_Clear_Rayleigh_Prof,&
                   L2BC_SPH%Num_Valid_Clear_Rayleigh_Prof,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Num_Valid_Cloud_Mie_Profiles
    call SetIntAus(Num_Valid_Cloud_Mie_Profiles,&
                   L2BC_SPH%Num_Valid_Cloud_Mie_Profiles,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Num_Valid_Cloud_Rayleigh_Prof
    call SetIntAus(Num_Valid_Cloud_Rayleigh_Prof,&
                   L2BC_SPH%Num_Valid_Cloud_Rayleigh_Prof,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Num_Invalid_Clear_Mie_Profiles
    call SetIntAus(Num_Invalid_Clear_Mie_Profiles,&
                   L2BC_SPH%Num_Invalid_Clear_Mie_Profiles,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Num_Invalid_Clear_Rayleigh_Prof
    call SetIntAus(Num_Invalid_Clear_Rayleigh_Prof,&
                   L2BC_SPH%Num_Invalid_Clear_Rayleigh_Prof,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Num_Invalid_Cloud_Mie_Profiles
    call SetIntAus(Num_Invalid_Cloud_Mie_Profiles,&
                   L2BC_SPH%Num_Invalid_Cloud_Mie_Profiles,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Num_Invalid_Cloud_Rayleigh_Prof
    call SetIntAus(Num_Invalid_Cloud_Rayleigh_Prof,&
                   L2BC_SPH%Num_Invalid_Cloud_Rayleigh_Prof,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Num_Profiles_Surface_Mie
    call SetIntAus(Num_Profiles_Surface_Mie,&
                   L2BC_SPH%Num_Profiles_Surface_Mie,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Num_Profiles_Surface_Ray
    call SetIntAus(Num_Profiles_Surface_Ray,&
                   L2BC_SPH%Num_Profiles_Surface_Ray,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Num_Valid_Clear_Winds_L2B_Mie
    call SetIntAul(Num_Valid_Clear_Winds_L2B_Mie,&
                   L2BC_SPH%Num_Valid_Clear_Winds_L2B_Mie,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Num_Valid_Clear_Winds_L2B_Ray
    call SetIntAul(Num_Valid_Clear_Winds_L2B_Ray,&
                   L2BC_SPH%Num_Valid_Clear_Winds_L2B_Ray,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Num_Valid_Cloud_Winds_L2B_Mie
    call SetIntAul(Num_Valid_Cloud_Winds_L2B_Mie,&
                   L2BC_SPH%Num_Valid_Cloud_Winds_L2B_Mie,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Num_Valid_Cloud_Winds_L2B_Ray
    call SetIntAul(Num_Valid_Cloud_Winds_L2B_Ray,&
                   L2BC_SPH%Num_Valid_Cloud_Winds_L2B_Ray,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Num_Invalid_Clear_Winds_L2B_Mie
    call SetIntAul(Num_Invalid_Clear_Winds_L2B_Mie,&
                   L2BC_SPH%Num_Invalid_Clear_Winds_L2B_Mie,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Num_Invalid_Clear_Winds_L2B_Ray
    call SetIntAul(Num_Invalid_Clear_Winds_L2B_Ray,&
                   L2BC_SPH%Num_Invalid_Clear_Winds_L2B_Ray,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Num_Invalid_Cloud_Winds_L2B_Mie
    call SetIntAul(Num_Invalid_Cloud_Winds_L2B_Mie,&
                   L2BC_SPH%Num_Invalid_Cloud_Winds_L2B_Mie,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Num_Invalid_Cloud_Winds_L2B_Ray
    call SetIntAul(Num_Invalid_Cloud_Winds_L2B_Ray,&
                   L2BC_SPH%Num_Invalid_Cloud_Winds_L2B_Ray,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]

  end subroutine Fill_L2B_SPH_items
    !  #]
  subroutine Fill_L2C_SPH_items(L2BC_SPH, SPH_Descriptor, &
       Num_Valid_Clear_Winds_L2C_Mie, Num_Valid_Clear_Winds_L2C_Ray, &
       Num_Valid_Cloud_Winds_L2C_Mie, Num_Valid_Cloud_Winds_L2C_Ray, &
       Num_Invalid_Clear_Winds_L2C_Mie, Num_Invalid_Clear_Winds_L2C_Ray, &
       Num_Invalid_Cloud_Winds_L2C_Mie, Num_Invalid_Cloud_Winds_L2C_Ray, &
       error_flag)
    !  #[

    ! Remark: the DSD structures are not yet filled inside this routine
    ! To get the needed sizes the GetByteSize functions are used,
    ! this is done in the WriteL2Bdata module.
    ! If we would do it here, the SPH module would become dependant
    ! on the L2B_Datastructure module, which in turn is dependent on this
    ! SPH module, and this cyclic dependency cannot be properly compiled.

    TYPE(L2BC_SPH_type), pointer  :: L2BC_SPH       ! filled on output
    character(len=*), intent(in)  :: SPH_Descriptor          ! input
    integer(IntAul),  intent(in)  :: Num_Valid_Clear_Winds_L2C_Mie
    integer(IntAul),  intent(in)  :: Num_Valid_Clear_Winds_L2C_Ray
    integer(IntAul),  intent(in)  :: Num_Valid_Cloud_Winds_L2C_Mie
    integer(IntAul),  intent(in)  :: Num_Valid_Cloud_Winds_L2C_Ray
    integer(IntAul),  intent(in)  :: Num_Invalid_Clear_Winds_L2C_Mie
    integer(IntAul),  intent(in)  :: Num_Invalid_Clear_Winds_L2C_Ray
    integer(IntAul),  intent(in)  :: Num_Invalid_Cloud_Winds_L2C_Mie
    integer(IntAul),  intent(in)  :: Num_Invalid_Cloud_Winds_L2C_Ray

    integer,          intent(out) :: error_flag    ! output

    ! init
    error_flag = no_error

    IF (.not. associated(L2BC_SPH)) THEN
       call logmsg(log_error,"ERROR in Fill_L2BC_SPH_items(): "//&
            "The pointer to this L2BC_SPH seems not associated !!")
       error_flag = error_programming
       return
    END IF

    call check_string_length(SPH_Descriptor,"Sph_Descriptor",&
                             maxlen_SPH_Descriptor,"Fill_L2BC_SPH_items") 
    L2BC_SPH%SPH_Descriptor = SPH_Descriptor


    call SetIntAul(Num_Valid_Clear_Winds_L2C_Mie,&
                   L2BC_SPH%Num_Valid_Clear_Winds_L2C_Mie,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAul(Num_Valid_Clear_Winds_L2C_Ray,&
                   L2BC_SPH%Num_Valid_Clear_Winds_L2C_Ray,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAul(Num_Valid_Cloud_Winds_L2C_Mie,&
                   L2BC_SPH%Num_Valid_Cloud_Winds_L2C_Mie,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAul(Num_Valid_Cloud_Winds_L2C_Ray,&
                   L2BC_SPH%Num_Valid_Cloud_Winds_L2C_Ray,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAul(Num_Invalid_Clear_Winds_L2C_Mie,&
                   L2BC_SPH%Num_Invalid_Clear_Winds_L2C_Mie,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAul(Num_Invalid_Clear_Winds_L2C_Ray,&
                   L2BC_SPH%Num_Invalid_Clear_Winds_L2C_Ray,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAul(Num_Invalid_Cloud_Winds_L2C_Mie,&
                   L2BC_SPH%Num_Invalid_Cloud_Winds_L2C_Mie,error_flag)
    IF (error_flag .ne. no_error) return

    call SetIntAul(Num_Invalid_Cloud_Winds_L2C_Ray,&
                   L2BC_SPH%Num_Invalid_Cloud_Winds_L2C_Ray,error_flag)
    IF (error_flag .ne. no_error) return
       
  end subroutine Fill_L2C_SPH_items
    !  #]
  subroutine Copy_L2BC_SPH_to_xml_tree(L2BC_SPH, path_in, &
                                       xml_tree, error_flag, L2C_flag)
    !  #[
    TYPE(L2BC_SPH_type), pointer     :: L2BC_SPH    ! input
    character(len=*),    intent(in)  :: path_in
    TYPE(xml_node_type), pointer     :: xml_tree    ! points to updated struct
    integer,             intent(out) :: error_flag  ! result
    logical,   optional, intent(in)  :: L2C_flag

    ! local variables
    character(len=max_str_len) :: path
    character(len=max_str_len) :: path_dsd
    integer                    :: which_DSD
    character(len=max_str_len) :: dsd_count_string
    logical     :: L2C_flag_local

    ! interpret optional arugment(s)
    L2C_flag_local=.false.
    IF (present(L2C_flag)) L2C_flag_local=L2C_flag

    ! init
    error_flag = no_error

    ! add the <Specific_Product_Header></Specific_Product_Header> tags
    path = trim(path_in)//"/"//ee_vh_name
    call xml_tree_add_child(xml_tree,path,ee_sph_name,error_flag)
    IF (error_flag .ne. no_error) return

    ! fill all items inside the L2BC_SPH
    call xml_add_SPH_item(xml_tree, path_in, "Sph_Descriptor",&
                          L2BC_SPH%SPH_Descriptor, error_flag)
    IF (error_flag .ne. no_error) return

    ! Spare_1
    call xml_add_SPH_item(xml_tree, path_in, "Spare_1",newline,error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "NumMeasurements",&
                    Remove_Plus_Sign(L2BC_SPH%NumMeasurements),error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "NumMieGroups",&
                          Remove_Plus_Sign(L2BC_SPH%NumMieGroups),error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "NumRayleighGroups",&
         Remove_Plus_Sign(L2BC_SPH%NumRayleighGroups),error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "NumMieWindResults",&
         Remove_Plus_Sign(L2BC_SPH%NumMieWindResults),error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "NumRayleighWindResults",&
         Remove_Plus_Sign(L2BC_SPH%NumRayleighWindResults),error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "NumMieProfiles",&
         Remove_Plus_Sign(L2BC_SPH%NumMieProfiles),error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "NumRayleighProfiles",&
         Remove_Plus_Sign(L2BC_SPH%NumRayleighProfiles),error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "NumAMDprofiles",&
         Remove_Plus_Sign(L2BC_SPH%NumAMDprofiles),error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Intersect_Start_Lat",&
                          Remove_Plus_Sign(L2BC_SPH%Intersect_Start_Lat),&
                          error_flag, phys_unit='10-6DegN')
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Intersect_Start_Long",&
                          Remove_Plus_Sign(L2BC_SPH%Intersect_Start_Long),&
                          error_flag, phys_unit='10-6DegE')
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Intersect_Stop_Lat",&
                          Remove_Plus_Sign(L2BC_SPH%Intersect_Stop_Lat),&
                          error_flag, phys_unit='10-6DegN')
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Intersect_Stop_Long",&
                          Remove_Plus_Sign(L2BC_SPH%Intersect_Stop_Long),&
                          error_flag, phys_unit='10-6DegE')
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Sat_Track",&
                          Remove_Plus_Sign(L2BC_SPH%Sat_Track),&
                          error_flag, phys_unit='deg')
    IF (error_flag .ne. no_error) return

    ! Spare_2
    call xml_add_SPH_item(xml_tree, path_in, "Spare_2",&
                          newline,error_flag)
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Valid_Clear_Mie_Profiles",&
         Remove_Plus_Sign(L2BC_SPH%Num_Valid_Clear_Mie_Profiles),&
         error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Valid_Clear_Rayleigh_Prof",&
         Remove_Plus_Sign(L2BC_SPH%Num_Valid_Clear_Rayleigh_Prof),&
         error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Valid_Cloud_Mie_Profiles",&
         Remove_Plus_Sign(L2BC_SPH%Num_Valid_Cloud_Mie_Profiles),&
         error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Valid_Cloud_Rayleigh_Prof",&
         Remove_Plus_Sign(L2BC_SPH%Num_Valid_Cloud_Rayleigh_Prof),&
         error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Invalid_Clear_Mie_Profiles",&
         Remove_Plus_Sign(L2BC_SPH%Num_Invalid_Clear_Mie_Profiles),&
         error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Invalid_Clear_Rayleigh_Prof",&
         Remove_Plus_Sign(L2BC_SPH%Num_Invalid_Clear_Rayleigh_Prof),&
         error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Invalid_Cloud_Mie_Profiles",&
         Remove_Plus_Sign(L2BC_SPH%Num_Invalid_Cloud_Mie_Profiles),&
         error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Invalid_Cloud_Rayleigh_Prof",&
         Remove_Plus_Sign(L2BC_SPH%Num_Invalid_Cloud_Rayleigh_Prof),&
         error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Profiles_Surface_Mie",&
         Remove_Plus_Sign(L2BC_SPH%Num_Profiles_Surface_Mie),&
         error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Profiles_Surface_Ray",&
         Remove_Plus_Sign(L2BC_SPH%Num_Profiles_Surface_Ray),&
         error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Valid_Clear_Winds_L2B_Mie",&
         Remove_Plus_Sign(L2BC_SPH%Num_Valid_Clear_Winds_L2B_Mie),&
         error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Valid_Clear_Winds_L2B_Ray",&
         Remove_Plus_Sign(L2BC_SPH%Num_Valid_Clear_Winds_L2B_Ray),&
         error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Valid_Cloud_Winds_L2B_Mie",&
         Remove_Plus_Sign(L2BC_SPH%Num_Valid_Cloud_Winds_L2B_Mie),&
         error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Valid_Cloud_Winds_L2B_Ray",&
         Remove_Plus_Sign(L2BC_SPH%Num_Valid_Cloud_Winds_L2B_Ray),&
         error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Invalid_Clear_Winds_L2B_Mie",&
         Remove_Plus_Sign(L2BC_SPH%Num_Invalid_Clear_Winds_L2B_Mie),&
         error_flag )
    IF (error_flag .ne. no_error) return
    
    call xml_add_SPH_item(xml_tree, path_in, "Num_Invalid_Clear_Winds_L2B_Ray",&
         Remove_Plus_Sign(L2BC_SPH%Num_Invalid_Clear_Winds_L2B_Ray),&
         error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Invalid_Cloud_Winds_L2B_Mie",&
         Remove_Plus_Sign(L2BC_SPH%Num_Invalid_Cloud_Winds_L2B_Mie),&
         error_flag )
    IF (error_flag .ne. no_error) return

    call xml_add_SPH_item(xml_tree, path_in, "Num_Invalid_Cloud_Winds_L2B_Ray",&
         Remove_Plus_Sign(L2BC_SPH%Num_Invalid_Cloud_Winds_L2B_Ray),&
         error_flag )
    IF (error_flag .ne. no_error) return

    ! Spare_3
    call xml_add_SPH_item(xml_tree, path_in, "Spare_3",&
                          newline,error_flag)
    IF (error_flag .ne. no_error) return

    IF (L2C_flag_local) THEN

       call xml_add_SPH_item(xml_tree, path_in, &
            "Num_Valid_Clear_Winds_L2C_Mie",&
            Remove_Plus_Sign(L2BC_SPH%Num_Valid_Clear_Winds_L2C_Mie),&
            error_flag )
       IF (error_flag .ne. no_error) return
       
       call xml_add_SPH_item(xml_tree, path_in, &
            "Num_Valid_Clear_Winds_L2C_Ray",&
            Remove_Plus_Sign(L2BC_SPH%Num_Valid_Clear_Winds_L2C_Ray),&
            error_flag )
       IF (error_flag .ne. no_error) return
       
       call xml_add_SPH_item(xml_tree, path_in, &
            "Num_Valid_Cloud_Winds_L2C_Mie",&
            Remove_Plus_Sign(L2BC_SPH%Num_Valid_Cloud_Winds_L2C_Mie),&
            error_flag )
       IF (error_flag .ne. no_error) return
       
       call xml_add_SPH_item(xml_tree, path_in, &
            "Num_Valid_Cloud_Winds_L2C_Ray",&
            Remove_Plus_Sign(L2BC_SPH%Num_Valid_Cloud_Winds_L2C_Ray),&
            error_flag )
       IF (error_flag .ne. no_error) return
       
       call xml_add_SPH_item(xml_tree, path_in, &
            "Num_Invalid_Clear_Winds_L2C_Mie",&
            Remove_Plus_Sign(L2BC_SPH%Num_Invalid_Clear_Winds_L2C_Mie),&
            error_flag )
       IF (error_flag .ne. no_error) return
       
       call xml_add_SPH_item(xml_tree, path_in, &
            "Num_Invalid_Clear_Winds_L2C_Ray",&
            Remove_Plus_Sign(L2BC_SPH%Num_Invalid_Clear_Winds_L2C_Ray),&
            error_flag )
       IF (error_flag .ne. no_error) return
       
       call xml_add_SPH_item(xml_tree, path_in, &
            "Num_Invalid_Cloud_Winds_L2C_Mie",&
            Remove_Plus_Sign(L2BC_SPH%Num_Invalid_Cloud_Winds_L2C_Mie),&
            error_flag )
       IF (error_flag .ne. no_error) return
       
       call xml_add_SPH_item(xml_tree, path_in, &
            "Num_Invalid_Cloud_Winds_L2C_Ray",&
            Remove_Plus_Sign(L2BC_SPH%Num_Invalid_Cloud_Winds_L2C_Ray),&
            error_flag )
       IF (error_flag .ne. no_error) return
              
       ! Spare_4
       call xml_add_SPH_item(xml_tree, path_in, "Spare_4",newline,error_flag)
       IF (error_flag .ne. no_error) return

    END IF

    ! add the <List_of_DSDs></List_of_DSDs> tags
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name
    call xml_tree_add_child(xml_tree,path,"List_of_Dsds",error_flag)
    IF (error_flag .ne. no_error) return

    IF (L2C_flag_local) THEN
       dsd_count_string=Num_DSD_string_L2C
    ELSE
       dsd_count_string=Num_DSD_string_L2B
    END IF
    path_dsd = trim(path)//"/List_of_Dsds"
    call xml_tree_add_and_set_attribute(xml_tree,path_dsd,"count",&
                                        trim(dsd_count_string),&
                                        error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = 0

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L2BC_SPH%Meas_Map_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L2BC_SPH%Mie_Grouping_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L2BC_SPH%Rayleigh_Grouping_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,L2BC_SPH%Mie_Geolocation_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in,&
                            L2BC_SPH%Rayleigh_Geolocation_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in, L2BC_SPH%AMD_PCD_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in, L2BC_SPH%Meas_PCD_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in, L2BC_SPH%Mie_Wind_PCD_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in, L2BC_SPH%Rayleigh_Wind_PCD_DSD,&
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in, L2BC_SPH%Mie_Wind_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in, L2BC_SPH%Rayleigh_Wind_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in, L2BC_SPH%Mie_Profile_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in, L2BC_SPH%Rayleigh_Profile_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    IF (L2C_flag_local) THEN
       which_DSD = which_DSD + 1
       call Add_DSD_to_xml_SPH(xml_tree, path_in, L2BC_SPH%Mie_Assim_PCD_DSD, &
                               which_DSD, error_flag)
       IF (error_flag .ne. no_error) return

       which_DSD = which_DSD + 1
       call Add_DSD_to_xml_SPH(xml_tree, path_in, &
                               L2BC_SPH%Rayleigh_Assim_PCD_DSD, &
                               which_DSD, error_flag)
       IF (error_flag .ne. no_error) return

       which_DSD = which_DSD + 1
       call Add_DSD_to_xml_SPH(xml_tree, path_in, L2BC_SPH%Mie_VecWind_DSD, &
                               which_DSD, error_flag)
       IF (error_flag .ne. no_error) return

       which_DSD = which_DSD + 1
       call Add_DSD_to_xml_SPH(xml_tree,path_in,L2BC_SPH%Rayleigh_VecWind_DSD, &
                               which_DSD, error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in, L2BC_SPH%L1B_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in, L2BC_SPH%Met_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in, L2BC_SPH%RBC_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in, L2BC_SPH%CLM_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in, L2BC_SPH%CAL_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    which_DSD = which_DSD + 1
    call Add_DSD_to_xml_SPH(xml_tree, path_in, L2BC_SPH%L2B_Param_DSD, &
                            which_DSD, error_flag)
    IF (error_flag .ne. no_error) return

    ! TODO: consistency_DSDs(L2BC_SPH,L2C_flag_local)

    IF (L2C_flag_local) THEN
       which_DSD = which_DSD + 1
       call Add_DSD_to_xml_SPH(xml_tree, path_in, L2BC_SPH%L2B_DSD, &
                               which_DSD, error_flag)
       IF (error_flag .ne. no_error) return

       which_DSD = which_DSD + 1
       call Add_DSD_to_xml_SPH(xml_tree, path_in, L2BC_SPH%L2C_Param_DSD, &
                               which_DSD, error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    return

  end subroutine Copy_L2BC_SPH_to_xml_tree
    !  #]
  subroutine Get_L2BC_SPH_from_xml_tree(xml_tree, path_in, &
                                        L2BC_SPH, error_flag, L2C_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree   ! input
    character(len=*),    intent(in)  :: path_in    ! input
    TYPE(L2BC_SPH_type), pointer     :: L2BC_SPH   ! result
    integer,             intent(out) :: error_flag ! output
    logical,  optional,  intent(in)  :: L2C_flag   ! switch (opt. input)

    ! local variables
    character(len=max_str_len) :: path
    character(len=max_str_len) :: text
    character(len=max_str_len) :: attr_value
    character(len=10)          :: expected_unit
    character(len=2)           :: expected_dsd_count
    integer                    :: AllocStatus, which_DSD
    logical                    :: L2C_flag_local

    ! init
    error_flag = no_error

    ! interpret optional arugment(s)
    L2C_flag_local=.false.
    IF (present(L2C_flag)) L2C_flag_local=L2C_flag

    IF (.not. associated(L2BC_SPH)) THEN
       call logmsg(log_error,"ERROR in Get_L2BC_SPH_from_xml_tree(): "//&
            "the pointer L2BC_SPH seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_L2BC_SPH_from_xml_tree(): "//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !----------------------------------
    ! copying the L2BC_SPH XML elements
    !----------------------------------

    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//"/Sph_Descriptor"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%SPH_Descriptor = &
         check_length_xml_item(text,path,maxlen_SPH_Descriptor,&
                               "Get_L2BC_SPH_from_xml_tree")

    ! Spare_1: no need to read this one
    !  #[ NumMeasurements
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//"/NumMeasurements"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%NumMeasurements = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ NumMieGroups
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//"/NumMieGroups"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%NumMieGroups = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ NumRayleighGroups
    path = trim(path_in)//"/"//ee_vh_name//"/"//&
         ee_sph_name//"/NumRayleighGroups"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%NumRayleighGroups = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ NumMieWindResults
    path = trim(path_in)//"/"//ee_vh_name//"/"//&
         ee_sph_name//"/NumMieWindResults"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%NumMieWindResults = &
         check_length_xml_item(text,path,maxlen_IntAul,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ NumRayleighWindResults
    path = trim(path_in)//"/"//ee_vh_name//"/"//&
         ee_sph_name//"/NumRayleighWindResults"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%NumRayleighWindResults = &
         check_length_xml_item(text,path,maxlen_IntAul,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ NumMieProfiles
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//"/NumMieProfiles"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%NumMieProfiles = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ NumRayleighProfiles
    path = trim(path_in)//"/"//ee_vh_name//"/"//&
         ee_sph_name//"/NumRayleighProfiles"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%NumRayleighProfiles = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ NumAMDprofiles
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//"/NumAMDprofiles"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%NumAMDprofiles = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ Intersect_Start_Lat
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Intersect_Start_Lat"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Intersect_Start_Lat = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L2BC_SPH_from_xml_tree")
    ! check the unit
    expected_unit = '10-6DegN'
    call Check_Unit_from_xml_tree(xml_tree,path,&
                                  expected_unit, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Intersect_Start_Long
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Intersect_Start_Long"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Intersect_Start_Long = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L2BC_SPH_from_xml_tree")

    ! check the unit
    expected_unit = '10-6DegE'
    call Check_Unit_from_xml_tree(xml_tree,path,&
                                  expected_unit, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Intersect_Stop_Lat
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Intersect_Stop_Lat"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Intersect_Stop_Lat = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L2BC_SPH_from_xml_tree")

    ! check the unit
    expected_unit = '10-6DegN'
    call Check_Unit_from_xml_tree(xml_tree,path,&
                                  expected_unit, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Intersect_Stop_Long
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Intersect_Stop_Long"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Intersect_Stop_Long = &
         check_length_xml_item(text,path,maxlen_IntAl,&
                               "Get_L2BC_SPH_from_xml_tree")

    ! check the unit
    expected_unit = '10-6DegE'
    call Check_Unit_from_xml_tree(xml_tree,path,&
                                  expected_unit, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ Sat_Track
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Sat_Track"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Sat_Track = &
         check_length_xml_item(text,path,maxlen_FAdo36,&
                               "Get_L2BC_SPH_from_xml_tree")

    ! check the unit
    expected_unit = 'deg'
    call Check_Unit_from_xml_tree(xml_tree,path,&
                                  expected_unit, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    ! Spare_2: no need to read this one
    !  #[ Num_Valid_Clear_Mie_Profiles
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Valid_Clear_Mie_Profiles"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Num_Valid_Clear_Mie_Profiles = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ Num_Valid_Clear_Rayleigh_Prof
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Valid_Clear_Rayleigh_Prof"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Num_Valid_Clear_Rayleigh_Prof = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ Num_Valid_Cloud_Mie_Profiles
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Valid_Cloud_Mie_Profiles"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Num_Valid_Cloud_Mie_Profiles = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ Num_Valid_Cloud_Rayleigh_Prof
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Valid_Cloud_Rayleigh_Prof"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Num_Valid_Cloud_Rayleigh_Prof = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ Num_Invalid_Clear_Mie_Profiles
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Invalid_Clear_Mie_Profiles"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Num_Invalid_Clear_Mie_Profiles = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ Num_Invalid_Clear_Rayleigh_Prof
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Invalid_Clear_Rayleigh_Prof"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Num_Invalid_Clear_Rayleigh_Prof = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ Num_Invalid_Cloud_Mie_Profiles
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Invalid_Cloud_Mie_Profiles"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Num_Invalid_Cloud_Mie_Profiles = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ Num_Invalid_Cloud_Rayleigh_Prof
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Invalid_Cloud_Rayleigh_Prof"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Num_Invalid_Cloud_Rayleigh_Prof = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ Num_Profiles_Surface_Mie
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Profiles_Surface_Mie"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Num_Profiles_Surface_Mie = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ Num_Profiles_Surface_Ray
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Profiles_Surface_Ray"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Num_Profiles_Surface_Ray = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ Num_Valid_Clear_Winds_L2B_Mie
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Valid_Clear_Winds_L2B_Mie"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Num_Valid_Clear_Winds_L2B_Mie = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ Num_Valid_Clear_Winds_L2B_Ray
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Valid_Clear_Winds_L2B_Ray"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Num_Valid_Clear_Winds_L2B_Ray = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ Num_Valid_Cloud_Winds_L2B_Mie
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Valid_Cloud_Winds_L2B_Mie"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Num_Valid_Cloud_Winds_L2B_Mie = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ Num_Valid_Cloud_Winds_L2B_Ray
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Valid_Cloud_Winds_L2B_Ray"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Num_Valid_Cloud_Winds_L2B_Ray = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ Num_Invalid_Clear_Winds_L2B_Mie
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Invalid_Clear_Winds_L2B_Mie"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Num_Invalid_Clear_Winds_L2B_Mie = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ Num_Invalid_Clear_Winds_L2B_Ray
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Invalid_Clear_Winds_L2B_Ray"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Num_Invalid_Clear_Winds_L2B_Ray = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ Num_Invalid_Cloud_Winds_L2B_Mie
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Invalid_Cloud_Winds_L2B_Mie"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Num_Invalid_Cloud_Winds_L2B_Mie = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    !  #[ Num_Invalid_Cloud_Winds_L2B_Ray
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/Num_Invalid_Cloud_Winds_L2B_Ray"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    L2BC_SPH%Num_Invalid_Cloud_Winds_L2B_Ray = &
         check_length_xml_item(text,path,maxlen_IntAus,&
                               "Get_L2BC_SPH_from_xml_tree")
    !  #]
    ! Spare_3: no need to read this one

    IF (L2C_flag_local) THEN
       !  #[ Num_Valid_Clear_Winds_L2C_Mie
       path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
            "/Num_Valid_Clear_Winds_L2C_Mie"
       call xml_node_get_string(xml_tree,path,text,error_flag)
       IF (error_flag .ne. no_error) return
       L2BC_SPH%Num_Valid_Clear_Winds_L2C_Mie = &
            check_length_xml_item(text,path,maxlen_IntAus,&
                                  "Get_L2BC_SPH_from_xml_tree")
       !  #]
       !  #[ Num_Valid_Clear_Winds_L2C_Ray
       path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
            "/Num_Valid_Clear_Winds_L2C_Ray"
       call xml_node_get_string(xml_tree,path,text,error_flag)
       IF (error_flag .ne. no_error) return
       L2BC_SPH%Num_Valid_Clear_Winds_L2C_Ray = &
            check_length_xml_item(text,path,maxlen_IntAus,&
                                  "Get_L2BC_SPH_from_xml_tree")
       !  #]
       !  #[ Num_Valid_Cloud_Winds_L2C_Mie
       path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
            "/Num_Valid_Cloud_Winds_L2C_Mie"
       call xml_node_get_string(xml_tree,path,text,error_flag)
       IF (error_flag .ne. no_error) return
       L2BC_SPH%Num_Valid_Cloud_Winds_L2C_Mie = &
            check_length_xml_item(text,path,maxlen_IntAus,&
                                  "Get_L2BC_SPH_from_xml_tree")
       !  #]
       !  #[ Num_Valid_Cloud_Winds_L2C_Ray
       path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
            "/Num_Valid_Cloud_Winds_L2C_Ray"
       call xml_node_get_string(xml_tree,path,text,error_flag)
       IF (error_flag .ne. no_error) return
       L2BC_SPH%Num_Valid_Cloud_Winds_L2C_Ray = &
            check_length_xml_item(text,path,maxlen_IntAus,&
                                  "Get_L2BC_SPH_from_xml_tree")
       !  #]
       !  #[ Num_Invalid_Clear_Winds_L2C_Mie
       path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
            "/Num_Invalid_Clear_Winds_L2C_Mie"
       call xml_node_get_string(xml_tree,path,text,error_flag)
       IF (error_flag .ne. no_error) return
       L2BC_SPH%Num_Invalid_Clear_Winds_L2C_Mie = &
            check_length_xml_item(text,path,maxlen_IntAus,&
                                  "Get_L2BC_SPH_from_xml_tree")
       !  #]
       !  #[ Num_Invalid_Clear_Winds_L2C_Ray
       path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
            "/Num_Invalid_Clear_Winds_L2C_Ray"
       call xml_node_get_string(xml_tree,path,text,error_flag)
       IF (error_flag .ne. no_error) return
       L2BC_SPH%Num_Invalid_Clear_Winds_L2C_Ray = &
            check_length_xml_item(text,path,maxlen_IntAus,&
                                  "Get_L2BC_SPH_from_xml_tree")
       !  #]
       !  #[ Num_Invalid_Cloud_Winds_L2C_Mie
       path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
            "/Num_Invalid_Cloud_Winds_L2C_Mie"
       call xml_node_get_string(xml_tree,path,text,error_flag)
       IF (error_flag .ne. no_error) return
       L2BC_SPH%Num_Invalid_Cloud_Winds_L2C_Mie = &
            check_length_xml_item(text,path,maxlen_IntAus,&
                                  "Get_L2BC_SPH_from_xml_tree")
       !  #]
       !  #[ Num_Invalid_Cloud_Winds_L2C_Ray
       path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
            "/Num_Invalid_Cloud_Winds_L2C_Ray"
       call xml_node_get_string(xml_tree,path,text,error_flag)
       IF (error_flag .ne. no_error) return
       L2BC_SPH%Num_Invalid_Cloud_Winds_L2C_Ray = &
            check_length_xml_item(text,path,maxlen_IntAus,&
                                  "Get_L2BC_SPH_from_xml_tree")
       !  #]
       ! Spare_4: no need to read this one
    END IF

    !  #[ List_of_Dsds
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name//&
         "/List_of_Dsds"
    call xml_tree_read_string_attribute(xml_tree,path,"count",attr_value,&
                                        error_flag)
    IF (error_flag .ne. no_error) return
    !  #]

    IF (L2C_flag_local) THEN
       expected_dsd_count = Num_DSD_string_L2C
    ELSE
       expected_dsd_count = Num_DSD_string_L2B
    END IF

    if (trim(attr_value) .ne. trim(expected_dsd_count)) then
       call logmsg(log_error,"ERROR in count attribute for List_of_Dsds:"//&
            "expected count ["//trim(expected_dsd_count)//&
            "] differs from actual count ["//trim(attr_value)//"]")
       error_flag = error_reading_file
       return
    end if

    which_DSD = 0
    !  #[ DSD 1 Meas_Map_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%Meas_Map_DSD)) THEN
       allocate(L2BC_SPH%Meas_Map_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%Meas_Map_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%Meas_Map_DSD,which_DSD,&
                               L2B_DS_Name_Meas_Map_ADS,&
                               L2B_DS_Type_Meas_Map_ADS,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 2 Mie_Grouping_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%Mie_Grouping_DSD)) THEN
       allocate(L2BC_SPH%Mie_Grouping_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%Mie_Grouping_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%Mie_Grouping_DSD,which_DSD,&
                               L2B_DS_Name_Mie_Grouping_ADS,&
                               L2B_DS_Type_Mie_Grouping_ADS,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 3 Rayleigh_Grouping_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%Rayleigh_Grouping_DSD)) THEN
       allocate(L2BC_SPH%Rayleigh_Grouping_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%Rayleigh_Grouping_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%Rayleigh_Grouping_DSD,which_DSD,&
                               L2B_DS_Name_Rayl_Grouping_ADS,&
                               L2B_DS_Type_Rayl_Grouping_ADS,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 4 Mie_Geolocation_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%Mie_Geolocation_DSD)) THEN
       allocate(L2BC_SPH%Mie_Geolocation_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%Mie_Geolocation_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%Mie_Geolocation_DSD,which_DSD,&
                               L2B_DS_Name_Mie_Geoloc_ADS,&
                               L2B_DS_Type_Mie_Geoloc_ADS,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 5 Geolocation_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%Rayleigh_Geolocation_DSD)) THEN
       allocate(L2BC_SPH%Rayleigh_Geolocation_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%Rayleigh_Geolocation_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%Rayleigh_Geolocation_DSD,which_DSD,&
                               L2B_DS_Name_Rayl_Geoloc_ADS,&
                               L2B_DS_Type_Rayl_Geoloc_ADS,error_flag)
    IF (error_flag .ne. no_error) return

    !  #]
    !  #[ DSD 6 AMD_PCD_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%AMD_PCD_DSD)) THEN
       allocate(L2BC_SPH%AMD_PCD_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%AMD_PCD_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%AMD_PCD_DSD,which_DSD,&
                               L2B_DS_Name_AMD_PCD_ADS, &
                               L2B_DS_Type_AMD_PCD_ADS, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 7 Meas_PCD_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%Meas_PCD_DSD)) THEN
       allocate(L2BC_SPH%Meas_PCD_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%Meas_PCD_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%Meas_PCD_DSD,which_DSD,&
                               L2B_DS_Name_Meas_PCD_ADS, &
                               L2B_DS_Type_Meas_PCD_ADS, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 8 Mie_Wind_PCD_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%Mie_Wind_PCD_DSD)) THEN
       allocate(L2BC_SPH%Mie_Wind_PCD_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%Mie_Wind_PCD_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%Mie_Wind_PCD_DSD,which_DSD,&
                               L2B_DS_Name_Mie_Wind_PCD_ADS, &
                               L2B_DS_Type_Mie_Wind_PCD_ADS, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 9 Rayleigh_Wind_PCD_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%Rayleigh_Wind_PCD_DSD)) THEN
       allocate(L2BC_SPH%Rayleigh_Wind_PCD_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%Rayleigh_Wind_PCD_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%Rayleigh_Wind_PCD_DSD,which_DSD,&
                               L2B_DS_Name_Rayl_Wind_PCD_ADS, &
                               L2B_DS_Type_Rayl_Wind_PCD_ADS, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 10 Mie_Wind_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%Mie_Wind_DSD)) THEN
       allocate(L2BC_SPH%Mie_Wind_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%Mie_Wind_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%Mie_Wind_DSD,which_DSD,&
                               L2B_DS_Name_Mie_Wind_MDS,&
                               L2B_DS_Type_Mie_Wind_MDS, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 11 Rayleigh_Wind_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%Rayleigh_Wind_DSD)) THEN
       allocate(L2BC_SPH%Rayleigh_Wind_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%Rayleigh_Wind_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%Rayleigh_Wind_DSD,which_DSD,&
                               L2B_DS_Name_Rayl_Wind_MDS, &
                               L2B_DS_Type_Rayl_Wind_MDS, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 12 Mie_Profile_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%Mie_Profile_DSD)) THEN
       allocate(L2BC_SPH%Mie_Profile_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%Mie_Profile_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%Mie_Profile_DSD,which_DSD,&
                               L2B_DS_Name_Mie_Profile_MDS,&
                               L2B_DS_Type_Mie_Profile_MDS, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 13 Rayleigh_Profile_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%Rayleigh_Profile_DSD)) THEN
       allocate(L2BC_SPH%Rayleigh_Profile_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%Rayleigh_Profile_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%Rayleigh_Profile_DSD,which_DSD,&
                               L2B_DS_Name_Rayl_Profile_MDS, &
                               L2B_DS_Type_Rayl_Profile_MDS, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]

    IF (L2C_flag_local) THEN
       !  #[ DSD 14 Mie_Assim_PCD_DSD
       which_DSD = which_DSD + 1
       IF (.not.associated(L2BC_SPH%Mie_Assim_PCD_DSD)) THEN
          allocate(L2BC_SPH%Mie_Assim_PCD_DSD,STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             error_flag = error_allocate
             return
          END IF
       
          call Init_DSD(L2BC_SPH%Mie_Assim_PCD_DSD,error_flag)
          IF (error_flag .ne. no_error) return
       END IF
       
       ! get the DSD from the xml_tree structure
       call Get_DSD_from_xml_tree(xml_tree,path_in,&
                                  L2BC_SPH%Mie_Assim_PCD_DSD,which_DSD,&
                                  L2C_DS_Name_Mie_AssimPCD_ADS,&
                                  L2C_DS_Type_Mie_AssimPCD_ADS,error_flag)
       IF (error_flag .ne. no_error) return
       !  #]
       !  #[ DSD 15 Rayleigh_Assim_PCD_DSD
       which_DSD = which_DSD + 1
       IF (.not.associated(L2BC_SPH%Rayleigh_Assim_PCD_DSD)) THEN
          allocate(L2BC_SPH%Rayleigh_Assim_PCD_DSD,STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             error_flag = error_allocate
             return
          END IF
       
          call Init_DSD(L2BC_SPH%Rayleigh_Assim_PCD_DSD,error_flag)
          IF (error_flag .ne. no_error) return
       END IF
       
       ! get the DSD from the xml_tree structure
       call Get_DSD_from_xml_tree(xml_tree,path_in,&
                                  L2BC_SPH%Rayleigh_Assim_PCD_DSD,which_DSD,&
                                  L2C_DS_Name_Rayl_AssimPCD_ADS,&
                                  L2C_DS_Type_Rayl_AssimPCD_ADS,error_flag)
       IF (error_flag .ne. no_error) return
       !  #]
       !  #[ DSD 16 Mie_VecWind_DSD
       which_DSD = which_DSD + 1
       IF (.not.associated(L2BC_SPH%Mie_VecWind_DSD)) THEN
          allocate(L2BC_SPH%Mie_VecWind_DSD,STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             error_flag = error_allocate
             return
          END IF
       
          call Init_DSD(L2BC_SPH%Mie_VecWind_DSD,error_flag)
          IF (error_flag .ne. no_error) return
       END IF
       
       ! get the DSD from the xml_tree structure
       call Get_DSD_from_xml_tree(xml_tree,path_in,&
                                 L2BC_SPH%Mie_VecWind_DSD,which_DSD,&
                                 L2C_DS_Name_MieVec_MDS,&
                                 L2C_DS_Type_MieVec_MDS, error_flag)
       IF (error_flag .ne. no_error) return
       !  #]
       !  #[ DSD 17 Rayleigh_VecWind_DSD
       which_DSD = which_DSD + 1
       IF (.not.associated(L2BC_SPH%Rayleigh_VecWind_DSD)) THEN
          allocate(L2BC_SPH%Rayleigh_VecWind_DSD,STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             error_flag = error_allocate
             return
          END IF
       
          call Init_DSD(L2BC_SPH%Rayleigh_VecWind_DSD,error_flag)
          IF (error_flag .ne. no_error) return
       END IF
       
       ! get the DSD from the xml_tree structure
       call Get_DSD_from_xml_tree(xml_tree,path_in, &
                                  L2BC_SPH%Rayleigh_VecWind_DSD,&
                                  which_DSD,&
                                  L2C_DS_Name_RayleighVec_MDS, &
                                  L2C_DS_Type_RayleighVec_MDS, error_flag)
       IF (error_flag .ne. no_error) return
       !  #]
    END IF

    !  #[ DSD 14 or 18 L1B_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%L1B_DSD)) THEN
       allocate(L2BC_SPH%L1B_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%L1B_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%L1B_DSD,which_DSD,&
                               L2B_DS_Name_L1B_Product, &
                               L2B_DS_Type_L1B_Product, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 15 or 19 Met_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%Met_DSD)) THEN
       allocate(L2BC_SPH%Met_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%Met_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%Met_DSD,which_DSD,&
                               L2B_DS_Name_Aux_Met_MDS,&
                               L2B_DS_Type_Aux_Met_MDS, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 16 or 20 RBC_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%RBC_DSD)) THEN
       allocate(L2BC_SPH%RBC_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%RBC_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%RBC_DSD,which_DSD,&
                               L2B_DS_Name_Aux_RBC_Product, &
                               L2B_DS_Type_Aux_RBC_Product, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 17 or 21 CLM_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%CLM_DSD)) THEN
       allocate(L2BC_SPH%CLM_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%CLM_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%CLM_DSD,which_DSD,&
                               L2B_DS_Name_Aux_CLM_Product, &
                               L2B_DS_Type_Aux_CLM_Product, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 18 or 22 CLM_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%CAL_DSD)) THEN
       allocate(L2BC_SPH%CAL_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%CAL_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%CAL_DSD,which_DSD,&
                               L2B_DS_Name_Aux_CAL_Product, &
                               L2B_DS_Type_Aux_CAL_Product, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ DSD 19 or 23 L2B_Param_DSD
    which_DSD = which_DSD + 1
    IF (.not.associated(L2BC_SPH%L2B_Param_DSD)) THEN
       allocate(L2BC_SPH%L2B_Param_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          error_flag = error_allocate
          return
       END IF

       call Init_DSD(L2BC_SPH%L2B_Param_DSD,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    ! get the DSD from the xml_tree structure
    call Get_DSD_from_xml_tree(xml_tree,path_in,&
                               L2BC_SPH%L2B_Param_DSD,which_DSD,&
                               L2B_DS_Name_L2B_Param_ADS, &
                               L2B_DS_Type_L2B_Param_ADS, error_flag)
    IF (error_flag .ne. no_error) return
    !  #]

    IF (L2C_flag_local) THEN
       !  #[ DSD 24 L2B_DSD
       which_DSD = which_DSD + 1
       IF (.not.associated(L2BC_SPH%L2B_DSD)) THEN
          allocate(L2BC_SPH%L2B_DSD,STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             error_flag = error_allocate
             return
          END IF
       
          call Init_DSD(L2BC_SPH%L2B_DSD,error_flag)
          IF (error_flag .ne. no_error) return
       END IF
       
       ! get the DSD from the xml_tree structure
       call Get_DSD_from_xml_tree(xml_tree,path_in,L2BC_SPH%L2B_DSD,which_DSD,&
                                  L2C_DS_Name_L2B_Product,&
                                  L2C_DS_Type_L2B_Product, error_flag)
       IF (error_flag .ne. no_error) return
       !  #]
       !  #[ DSD 25 L2C_Param_DSD
       which_DSD = which_DSD + 1
       IF (.not.associated(L2BC_SPH%L2C_Param_DSD)) THEN
          allocate(L2BC_SPH%L2C_Param_DSD,STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             error_flag = error_allocate
             return
          END IF
       
          call Init_DSD(L2BC_SPH%L2C_Param_DSD,error_flag)
          IF (error_flag .ne. no_error) return
       END IF
       
       ! get the DSD from the xml_tree structure
       call Get_DSD_from_xml_tree(xml_tree,path_in,&
                                  L2BC_SPH%L2C_Param_DSD,which_DSD,&
                                  L2C_DS_Name_L2C_Param_ADS, &
                                  L2C_DS_Type_L2C_Param_ADS, error_flag)
       IF (error_flag .ne. no_error) return
       !  #]
    END IF

  end subroutine Get_L2BC_SPH_from_xml_tree
    !  #]
  !---------------------------------
  subroutine Write_L2BC_SPH_to_KVT(L2BC_SPH, fileunit, error_flag, L2C_flag)
    !  #[
    ! Writes the L2B/L2C Specific Product Header (KVT values).

    TYPE(L2BC_SPH_type), pointer     :: L2BC_SPH   ! input
    !integer,             intent(in)  :: fileunit   ! input
    TYPE(DirectBinaryIO_fileunit_type), intent(in)  :: fileunit
    integer,             intent(out) :: error_flag ! output
    logical, optional,   intent(in)  :: L2C_flag   ! optional input

    ! local variables
    character(len=64) :: var_name
    character(len=64) :: var_value
    character(len=64) :: phys_unit
    integer           :: max_value_length
    integer(i8_)      :: begpos,endpos
    integer(IntAl)    :: size_SPH_calc
    logical           :: L2C_flag_local

    ! interpret optional arugment(s)
    L2C_flag_local=.false.
    IF (present(L2C_flag)) L2C_flag_local=L2C_flag

    !---------------------------------
    ! Writing the L2B SPH KVT elements
    !---------------------------------

    error_flag = no_error
    IF (.not. associated(L2BC_SPH)) THEN
       call logmsg(log_error,"ERROR in Write_L2BC_SPH_to_KVT(): "//&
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
    var_value=L2BC_SPH%SPH_Descriptor
    max_value_length=maxlen_SPH_Descriptor
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag,&
                          use_quotes=.true.)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Spare_1
    ! Spare_1: this is a spare value without content
    max_value_length = 40
    call write_spare_kvt_string(fileunit,max_value_length,error_flag)
    IF (error_flag .ne. no_error) return
    !  #]
    !  #[ NumMeasurements
    var_name="NUMMEASUREMENTS"
    var_value=L2BC_SPH%NumMeasurements
    max_value_length=maxlen_IntAul
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ NumMieGroups
    var_name="NUMMIEGROUPS"
    var_value=L2BC_SPH%NumMieGroups
    max_value_length=maxlen_IntAus
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ NumRayleighGroups
    var_name="NUMRAYLEIGHGROUPS"
    var_value=L2BC_SPH%NumRayleighGroups
    max_value_length=maxlen_IntAus
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ NumMieWindResults
    var_name="NUMMIEWINDRESULTS"
    var_value=L2BC_SPH%NumMieWindResults
    max_value_length=maxlen_IntAul
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ NumRayleighWindResults
    var_name="NUMRAYLEIGHWINDRESULTS"
    var_value=L2BC_SPH%NumRayleighWindResults
    max_value_length=maxlen_IntAul
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ NumMieProfiles
    var_name="NUMMIEPROFILES"
    var_value=L2BC_SPH%NumMieProfiles
    max_value_length=maxlen_IntAus
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ NumRayleighProfiles
    var_name="NUMRAYLEIGHPROFILES"
    var_value=L2BC_SPH%NumRayleighProfiles
    max_value_length=maxlen_IntAus
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ NumAMDprofiles
    var_name="NUMAMDPROFILES"
    var_value=L2BC_SPH%NumAMDprofiles
    max_value_length=maxlen_IntAus
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Intersect_Start_Lat
    var_name="INTERSECT_START_LAT"
    var_value=L2BC_SPH%Intersect_Start_Lat
    max_value_length=maxlen_IntAl  ! =11
    phys_unit="10-6DegN"
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag, &
                          phys_unit=phys_unit)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Intersect_Start_Long
    var_name="INTERSECT_START_LONG"
    var_value=L2BC_SPH%Intersect_Start_Long
    max_value_length=maxlen_IntAl  ! =11
    phys_unit="10-6DegE"
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag, &
                          phys_unit=phys_unit)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Intersect_Stop_Lat
    var_name="INTERSECT_STOP_LAT"
    var_value=L2BC_SPH%Intersect_Stop_Lat
    max_value_length=maxlen_IntAl  ! =11
    phys_unit="10-6DegN"
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag, &
                          phys_unit=phys_unit )
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Intersect_Stop_Long
    var_name="INTERSECT_STOP_LONG"
    var_value=L2BC_SPH%Intersect_Stop_Long
    max_value_length=maxlen_IntAl  ! =11
    phys_unit="10-6DegE"
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag, &
                          phys_unit=phys_unit)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Sat_Track
    var_name="SAT_TRACK"
    var_value=L2BC_SPH%Sat_Track
    max_value_length=maxlen_FAdo36  ! =11
    phys_unit="deg"
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag, &
                          phys_unit=phys_unit)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Spare_2: 
    ! Spare_2: this is a spare value without content
    max_value_length = 40
    call write_spare_kvt_string(fileunit,max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Valid_Clear_Mie_Profiles
    var_name="NUM_VALID_CLEAR_MIE_PROFILES"
    var_value=L2BC_SPH%Num_Valid_Clear_Mie_Profiles
    max_value_length=maxlen_IntAus
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Valid_Clear_Rayleigh_Prof
    var_name="NUM_VALID_CLEAR_RAYLEIGH_PROF"
    var_value=L2BC_SPH%Num_Valid_Clear_Rayleigh_Prof
    max_value_length=maxlen_IntAus
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Valid_Cloud_Mie_Profiles
    var_name="NUM_VALID_CLOUD_MIE_PROFILES"
    var_value=L2BC_SPH%Num_Valid_Cloud_Mie_Profiles
    max_value_length=maxlen_IntAus
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Valid_Cloud_Rayleigh_Prof
    var_name="NUM_VALID_CLOUD_RAYLEIGH_PROF"
    var_value=L2BC_SPH%Num_Valid_Cloud_Rayleigh_Prof
    max_value_length=maxlen_IntAus
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Invalid_Clear_Mie_Profiles
    var_name="NUM_INVALID_CLEAR_MIE_PROFILES"
    var_value=L2BC_SPH%Num_Invalid_Clear_Mie_Profiles
    max_value_length=maxlen_IntAus
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Invalid_Clear_Rayleigh_Prof
    var_name="NUM_INVALID_CLEAR_RAYLEIGH_PROF"
    var_value=L2BC_SPH%Num_Invalid_Clear_Rayleigh_Prof
    max_value_length=maxlen_IntAus
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Invalid_Cloud_Mie_Profiles
    var_name="NUM_INVALID_CLOUD_MIE_PROFILES"
    var_value=L2BC_SPH%Num_Invalid_Cloud_Mie_Profiles
    max_value_length=maxlen_IntAus
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Invalid_Cloud_Rayleigh_Prof
    var_name="NUM_INVALID_CLOUD_RAYLEIGH_PROF"
    var_value=L2BC_SPH%Num_Invalid_Cloud_Rayleigh_Prof
    max_value_length=maxlen_IntAus
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Profiles_Surface_Mie
    var_name="NUM_PROFILES_SURFACE_MIE"
    var_value=L2BC_SPH%Num_Profiles_Surface_Mie
    max_value_length=maxlen_IntAus
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Profiles_Surface_Ray
    var_name="NUM_PROFILES_SURFACE_RAY"
    var_value=L2BC_SPH%Num_Profiles_Surface_Ray
    max_value_length=maxlen_IntAus
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Valid_Clear_Winds_L2B_Mie
    var_name="NUM_VALID_CLEAR_WINDS_L2B_MIE"
    var_value=L2BC_SPH%Num_Valid_Clear_Winds_L2B_Mie
    max_value_length=maxlen_IntAul
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Valid_Clear_Winds_L2B_Ray
    var_name="NUM_VALID_CLEAR_WINDS_L2B_RAY"
    var_value=L2BC_SPH%Num_Valid_Clear_Winds_L2B_Ray
    max_value_length=maxlen_IntAul
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Valid_Cloud_Winds_L2B_Mie
    var_name="NUM_VALID_CLOUD_WINDS_L2B_MIE"
    var_value=L2BC_SPH%Num_Valid_Cloud_Winds_L2B_Mie
    max_value_length=maxlen_IntAul
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Valid_Cloud_Winds_L2B_Ray
    var_name="NUM_VALID_CLOUD_WINDS_L2B_RAY"
    var_value=L2BC_SPH%Num_Valid_Cloud_Winds_L2B_Ray
    max_value_length=maxlen_IntAul
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Invalid_Clear_Winds_L2B_Mie
    var_name="NUM_INVALID_CLEAR_WINDS_L2B_MIE"
    var_value=L2BC_SPH%Num_Invalid_Clear_Winds_L2B_Mie
    max_value_length=maxlen_IntAul
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Invalid_Clear_Winds_L2B_Ray
    var_name="NUM_INVALID_CLEAR_WINDS_L2B_RAY"
    var_value=L2BC_SPH%Num_Invalid_Clear_Winds_L2B_Ray
    max_value_length=maxlen_IntAul
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Invalid_Cloud_Winds_L2B_Mie
    var_name="NUM_INVALID_CLOUD_WINDS_L2B_MIE"
    var_value=L2BC_SPH%Num_Invalid_Cloud_Winds_L2B_Mie
    max_value_length=maxlen_IntAul
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Num_Invalid_Cloud_Winds_L2B_Ray
    var_name="NUM_INVALID_CLOUD_WINDS_L2B_RAY"
    var_value=L2BC_SPH%Num_Invalid_Cloud_Winds_L2B_Ray
    max_value_length=maxlen_IntAul
    call write_kvt_string(fileunit,var_name,var_value,&
                          max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    !  #[ Spare_3
    ! Spare_3: this is a spare value without content
    max_value_length = 40
    call write_spare_kvt_string(fileunit,max_value_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]
    IF (L2C_flag_local) THEN
       !  #[ Num_Valid_Clear_Winds_L2C_Mie
       var_name="NUM_VALID_CLEAR_WINDS_L2C_MIE"
       var_value=L2BC_SPH%Num_Valid_Clear_Winds_L2C_Mie
       max_value_length=maxlen_IntAul
       call write_kvt_string(fileunit,var_name,var_value,&
                             max_value_length,error_flag)
       IF (error_flag .ne. no_error) goto 998
       !  #]
       !  #[ Num_Valid_Clear_Winds_L2C_Ray
       var_name="NUM_VALID_CLEAR_WINDS_L2C_RAY"
       var_value=L2BC_SPH%Num_Valid_Clear_Winds_L2C_Ray
       max_value_length=maxlen_IntAul
       call write_kvt_string(fileunit,var_name,var_value,&
                             max_value_length,error_flag)
       IF (error_flag .ne. no_error) goto 998
       !  #]
       !  #[ Num_Valid_Cloud_Winds_L2C_Mie
       var_name="NUM_VALID_CLOUD_WINDS_L2C_MIE"
       var_value=L2BC_SPH%Num_Valid_Cloud_Winds_L2C_Mie
       max_value_length=maxlen_IntAul
       call write_kvt_string(fileunit,var_name,var_value,&
                             max_value_length,error_flag)
       IF (error_flag .ne. no_error) goto 998
       !  #]
       !  #[ Num_Valid_Cloud_Winds_L2C_Ray
       var_name="NUM_VALID_CLOUD_WINDS_L2C_RAY"
       var_value=L2BC_SPH%Num_Valid_Cloud_Winds_L2C_Ray
       max_value_length=maxlen_IntAul
       call write_kvt_string(fileunit,var_name,var_value,&
                             max_value_length,error_flag)
       IF (error_flag .ne. no_error) goto 998
       !  #]
       !  #[ Num_Invalid_Clear_Winds_L2C_Mie
       var_name="NUM_INVALID_CLEAR_WINDS_L2C_MIE"
       var_value=L2BC_SPH%Num_Invalid_Clear_Winds_L2C_Mie
       max_value_length=maxlen_IntAul
       call write_kvt_string(fileunit,var_name,var_value,&
                             max_value_length,error_flag)
       IF (error_flag .ne. no_error) goto 998
       !  #]
       !  #[ Num_Invalid_Clear_Winds_L2C_Ray
       var_name="NUM_INVALID_CLEAR_WINDS_L2C_RAY"
       var_value=L2BC_SPH%Num_Invalid_Clear_Winds_L2C_Ray
       max_value_length=maxlen_IntAul
       call write_kvt_string(fileunit,var_name,var_value,&
                             max_value_length,error_flag)
       IF (error_flag .ne. no_error) goto 998
       !  #]
       !  #[ Num_Invalid_Cloud_Winds_L2C_Mie
       var_name="NUM_INVALID_CLOUD_WINDS_L2C_MIE"
       var_value=L2BC_SPH%Num_Invalid_Cloud_Winds_L2C_Mie
       max_value_length=maxlen_IntAul
       call write_kvt_string(fileunit,var_name,var_value,&
                             max_value_length,error_flag)
       IF (error_flag .ne. no_error) goto 998
       !  #]
       !  #[ Num_Invalid_Cloud_Winds_L2C_Ray
       var_name="NUM_INVALID_CLOUD_WINDS_L2C_RAY"
       var_value=L2BC_SPH%Num_Invalid_Cloud_Winds_L2C_Ray
       max_value_length=maxlen_IntAul
       call write_kvt_string(fileunit,var_name,var_value,&
                             max_value_length,error_flag)
       IF (error_flag .ne. no_error) goto 998
       !  #]
       !  #[ Spare_4
       ! Spare_4: this is a spare value without content
       max_value_length = 40
       call write_spare_kvt_string(fileunit,max_value_length,error_flag)
       IF (error_flag .ne. no_error) goto 998
       !  #]
    END IF
    
    ! Write Meas_Map_DSD
    call Write_DSD_to_KVT(L2BC_SPH%Meas_Map_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write Mie_Grouping_DSD
    call Write_DSD_to_KVT(L2BC_SPH%Mie_Grouping_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write Rayleigh_Grouping_DSD
    call Write_DSD_to_KVT(L2BC_SPH%Rayleigh_Grouping_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write Mie_Geolocation_DSD
    call Write_DSD_to_KVT(L2BC_SPH%Mie_Geolocation_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write Rayleigh_Geolocation_DSD
    call Write_DSD_to_KVT(L2BC_SPH%Rayleigh_Geolocation_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write AMD_PCD_DSD
    call Write_DSD_to_KVT(L2BC_SPH%AMD_PCD_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write Meas_PCD_DSD
    call Write_DSD_to_KVT(L2BC_SPH%Meas_PCD_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write Mie_Wind_PCD_DSD
    call Write_DSD_to_KVT(L2BC_SPH%Mie_Wind_PCD_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write Rayleigh_Wind_PCD_DSD
    call Write_DSD_to_KVT(L2BC_SPH%Rayleigh_Wind_PCD_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write Mie_Wind_DSD
    call Write_DSD_to_KVT(L2BC_SPH%Mie_Wind_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write Rayleigh_Wind_DSD
    call Write_DSD_to_KVT(L2BC_SPH%Rayleigh_Wind_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write Mie_Profile_DSD
    call Write_DSD_to_KVT(L2BC_SPH%Mie_Profile_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write Rayleigh_Profile_DSD
    call Write_DSD_to_KVT(L2BC_SPH%Rayleigh_Profile_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    IF (L2C_flag_local) THEN
       ! Write Mie_Assim_PCD_DSD
       call Write_DSD_to_KVT(L2BC_SPH%Mie_Assim_PCD_DSD,fileunit,error_flag)
       IF (error_flag .ne. no_error) goto 998
       
       ! Write Rayleigh_Assim_PCD_DSD
       call Write_DSD_to_KVT(L2BC_SPH%Rayleigh_Assim_PCD_DSD, &
                             fileunit,error_flag)
       IF (error_flag .ne. no_error) goto 998
       
       ! Write Mie_VecWind_DSD
       call Write_DSD_to_KVT(L2BC_SPH%Mie_VecWind_DSD,fileunit,error_flag)
       IF (error_flag .ne. no_error) goto 998
       
       ! Write Rayleigh_VecWind_DSD
       call Write_DSD_to_KVT(L2BC_SPH%Rayleigh_VecWind_DSD,&
                                 fileunit,error_flag)
       IF (error_flag .ne. no_error) goto 998
    END IF

    ! Write L1B_DSD
    call Write_DSD_to_KVT(L2BC_SPH%L1B_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write Met_DSD
    call Write_DSD_to_KVT(L2BC_SPH%Met_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write RBC_DSD
    call Write_DSD_to_KVT(L2BC_SPH%RBC_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write CLM_DSD
    call Write_DSD_to_KVT(L2BC_SPH%CLM_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write CAL_DSD
    call Write_DSD_to_KVT(L2BC_SPH%CAL_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! Write L2B_Param_DSD
    call Write_DSD_to_KVT(L2BC_SPH%L2B_Param_DSD,fileunit,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! TODO: (possibly) consistency_DSDs(L2BC_SPH,L2C_flag_local)

    IF (L2C_flag_local) THEN
       ! Write L2B_DSD
       call Write_DSD_to_KVT(L2BC_SPH%L2B_DSD,fileunit,error_flag)
       IF (error_flag .ne. no_error) goto 998
       
       ! Write L2C_Param_DSD
       call Write_DSD_to_KVT(L2BC_SPH%L2C_Param_DSD,fileunit,error_flag)
       IF (error_flag .ne. no_error) goto 998
    END IF

    ! save end position
    !inquire(unit=fileunit,nextrec=endpos)
    call GetFilePointer(fileunit,endpos,error_flag)
    IF (error_flag .ne. no_error) goto 998

    ! calculate L2BC SPH Size
    size_SPH_calc = int(endpos-begpos,IntAl)

    ! compare size with GetByteSize result
    IF (size_SPH_calc .ne. GetByteSize_L2BC_SPH_KVT(L2C_flag)) THEN
       call logmsg(log_error,"ERROR in Write_L2BC_SPH_to_KVT: "//&
            "SPH size calculated by GetByteSize_L2B_SPH_KVT does not "//&
            "match actual nr of bytes written to file !!!")
       error_flag = error_programming
       return
    ENDIF

    !------------------------------
    ! done
    !------------------------------
    return

998 call logmsg(log_error,"ABORTING subroutine Write_L2BC_SPH_to_KVT")
    return

  end subroutine Write_L2BC_SPH_to_KVT
    !  #]
  subroutine Read_L2BC_SPH_from_KVT(L2BC_SPH, fileunit, error_flag, &
                                    Compare, L2C_flag)
    !  #[
    ! Reads the L2B or L2C Specific Product Header (KVT values).

    ! if Compare=.true. then
    ! assume the values are already read from the XML file
    ! so read and compare them, and then replace the ones in memory by
    ! those read, because those read are in KVT format, which is the
    ! convention of choice.

    TYPE(L2BC_SPH_type), pointer     :: L2BC_SPH
    !integer,             intent(in)  :: fileunit
    TYPE(DirectBinaryIO_fileunit_type), intent(in)  :: fileunit
    integer,             intent(out) :: error_flag
    logical,   optional, intent(in)  :: Compare
    logical,   optional, intent(in)  :: L2C_flag

    ! local variables
    character(len=max_str_len) :: exp_name
    character(len=max_str_len) :: kvt_value
    character(len=max_str_len) :: exp_phys_unit
    integer                    :: exp_val_length
    integer                    :: AllocStatus
    integer(i8_)               :: filepos
    integer(IntAd)             :: DS_distance
    logical                    :: do_Compare
    logical                    :: order_as_expected
    logical                    :: distance_check_ok
    logical                    :: check_ok
    logical                    :: L2C_flag_local
    character(len=3)           :: L2BC_string
    character(len=7)           :: L2BCsph_string
    character(len=30)          :: txt1, txt2, txt3

    !---------------------------------
    ! Reading the L2B SPH KVT elements
    !---------------------------------

    ! init
    error_flag = no_error

    ! interpret optional arugment(s)
    L2C_flag_local=.false.
    IF (present(L2C_flag)) L2C_flag_local=L2C_flag
    L2BC_string    = set_L2BC_string(L2C_flag_local)
    L2BCsph_string = L2BC_string//"_SPH"

    IF (.not. associated(L2BC_SPH)) THEN
       call logmsg(log_error,"ERROR in Read_L2BC_SPH_from_KVT(): "//&
            "The pointer to this L2BC_SPH seems not associated !!")
       error_flag = error_programming
       return
    END IF

    do_Compare = .false.
    IF (present(Compare)) do_Compare = Compare

    IF (do_Compare) THEN
       call logmsg(log_debug,"Read_L2BC_SPH_from_KVT: "//&
            "reading and comparing "//trim(L2BC_string)//" SPH-KVT "//&
            "items with the XML items in memory")
    ELSE
       call logmsg(log_debug,"Read_L2BC_MPH_from_KVT: reading "//&
            trim(L2BC_string)//" SPH-KVT items ")
    END IF

    !  #[ read the SPH_Descriptor 
    exp_val_length = len(L2BC_SPH%SPH_Descriptor)
    exp_name       = "SPH_DESCRIPTOR"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,expect_quotes=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(L2BC_SPH%SPH_Descriptor, kvt_value, &
            trim(L2BCsph_string)//"%Sph_Descriptor",error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%SPH_Descriptor = kvt_value(1:maxlen_SPH_Descriptor)
    END IF
    !  #]

    !  #[ Read Spare_1: this is a spare value without content
    exp_val_length = 40
    call read_spare_kvt_string(fileunit,exp_val_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]

    !  #[ read NumMeasurements
    exp_val_length = len(L2BC_SPH%NumMeasurements)
    exp_name       = "NUMMEASUREMENTS"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(L2BC_SPH%NumMeasurements, kvt_value, &
            trim(L2BCsph_string)//"%NumMeasurements",&
            error_flag, CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%NumMeasurements = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ read NumMieGroups
    exp_val_length = len(L2BC_SPH%NumMieGroups)
    exp_name       = "NUMMIEGROUPS"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(L2BC_SPH%NumMieGroups, kvt_value, &
            trim(L2BCsph_string)//"%NumMieGroups",&
            error_flag, CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%NumMieGroups = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ read NumRayleighGroups
    exp_val_length = len(L2BC_SPH%NumRayleighGroups)
    exp_name       = "NUMRAYLEIGHGROUPS"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(L2BC_SPH%NumRayleighGroups, &
            kvt_value, trim(L2BCsph_string)//"%NumRayleighGroups",&
            error_flag, CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%NumRayleighGroups = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ read NumMieWindResults
    exp_val_length = len(L2BC_SPH%NumMieWindResults)
    exp_name       = "NUMMIEWINDRESULTS"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(L2BC_SPH%NumMieWindResults, &
            kvt_value, trim(L2BCsph_string)//"%NumMieWindResults",&
            error_flag, CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%NumMieWindResults = kvt_value(1:maxlen_IntAul)
    END IF
    !  #]
    !  #[ read NumRayleighWindResults
    exp_val_length = len(L2BC_SPH%NumRayleighWindResults)
    exp_name       = "NUMRAYLEIGHWINDRESULTS"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(L2BC_SPH%NumRayleighWindResults, &
            kvt_value, trim(L2BCsph_string)//"%NumRayleighWindResults",&
            error_flag, CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%NumRayleighWindResults = kvt_value(1:maxlen_IntAul)
    END IF
    !  #]
    !  #[ read NumMieProfiles
    exp_val_length = len(L2BC_SPH%NumMieProfiles)
    exp_name       = "NUMMIEPROFILES"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(L2BC_SPH%NumMieProfiles, kvt_value, &
            trim(L2BCsph_string)//"%NumMieProfiles",&
            error_flag, CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%NumMieProfiles = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ read NumRayleighProfiles
    exp_val_length = len(L2BC_SPH%NumRayleighProfiles)
    exp_name       = "NUMRAYLEIGHPROFILES"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(L2BC_SPH%NumRayleighProfiles, &
            kvt_value, trim(L2BCsph_string)//"%NumRayleighProfiles",&
            error_flag, CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%NumRayleighProfiles = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ read NumAMDprofiles
    exp_val_length = len(L2BC_SPH%NumAMDprofiles)
    exp_name       = "NUMAMDPROFILES"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(L2BC_SPH%NumAMDprofiles, kvt_value, &
            trim(L2BCsph_string)//"%NumAMDprofiles",&
            error_flag, CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%NumAMDprofiles = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ read Intersect_Start_Lat
    exp_val_length = len(L2BC_SPH%Intersect_Start_Lat)
    exp_name       = "INTERSECT_START_LAT"
    exp_phys_unit  = "10-6DegN"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.,&
         expected_phys_unit=exp_phys_unit)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(L2BC_SPH%Intersect_Start_Lat, &
            kvt_value, &
            trim(L2BCsph_string)//"%Intersect_Start_Lat",error_flag,&
            CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Intersect_Start_Lat = kvt_value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read Intersect_Start_Long
    exp_val_length = len(L2BC_SPH%Intersect_Start_Long)
    exp_name       = "INTERSECT_START_LONG"
    exp_phys_unit  = "10-6DegE"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.,&
         expected_phys_unit=exp_phys_unit)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(L2BC_SPH%Intersect_Start_Long,&
            kvt_value,&
            trim(L2BCsph_string)//"%Intersect_Start_Long",error_flag,&
            CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Intersect_Start_Long = kvt_value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read Intersect_Stop_Lat
    exp_val_length = len(L2BC_SPH%Intersect_Stop_Lat)
    exp_name       = "INTERSECT_STOP_LAT"
    exp_phys_unit  = "10-6DegN"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.,&
         expected_phys_unit=exp_phys_unit)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(L2BC_SPH%Intersect_Stop_Lat, &
            kvt_value, &
            trim(L2BCsph_string)//"%Intersect_Stop_Lat",error_flag,&
            CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Intersect_Stop_Lat = kvt_value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read Intersect_Stop_Long
    exp_val_length = len(L2BC_SPH%Intersect_Stop_Long)
    exp_name       = "INTERSECT_STOP_LONG"
    exp_phys_unit  = "10-6DegE"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.,&
         expected_phys_unit=exp_phys_unit)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(L2BC_SPH%Intersect_Stop_Long,&
            kvt_value,&
            trim(L2BCsph_string)//"%Intersect_Stop_Long",error_flag,&
            CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Intersect_Stop_Long = kvt_value(1:maxlen_IntAl)
    END IF
    !  #]
    !  #[ read Sat_Track
    exp_val_length = len(L2BC_SPH%Sat_Track)
    exp_name       = "SAT_TRACK"
    exp_phys_unit  = "deg"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.,&
         expected_phys_unit=exp_phys_unit)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(L2BC_SPH%Sat_Track, kvt_value, &
            trim(L2BCsph_string)//"%Sat_Track",error_flag,CompareAsReal=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Sat_Track = kvt_value(1:maxlen_FAdo36)
    END IF
    !  #]

    !  #[ Read Spare_2: this is a spare value without content
    exp_val_length = 40
    call read_spare_kvt_string(fileunit,exp_val_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]

    !  #[ Num_Valid_Clear_Mie_Profiles
    exp_val_length = len(L2BC_SPH%Num_Valid_Clear_Mie_Profiles)
    exp_name       = "NUM_VALID_CLEAR_MIE_PROFILES"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(&
            L2BC_SPH%Num_Valid_Clear_Mie_Profiles, &
            kvt_value, trim(L2BCsph_string)//"%Num_Valid_Clear_Mie_Profiles",&
            error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Num_Valid_Clear_Mie_Profiles = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ Num_Valid_Clear_Rayleigh_Prof
    exp_val_length = len(L2BC_SPH%Num_Valid_Clear_Rayleigh_Prof)
    exp_name       = "NUM_VALID_CLEAR_RAYLEIGH_PROF"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(&
            L2BC_SPH%Num_Valid_Clear_Rayleigh_Prof, &
            kvt_value, trim(L2BCsph_string)//"%Num_Valid_Clear_Rayleigh_Prof",&
            error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Num_Valid_Clear_Rayleigh_Prof = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ Num_Valid_Cloud_Mie_Profiles
    exp_val_length = len(L2BC_SPH%Num_Valid_Cloud_Mie_Profiles)
    exp_name       = "NUM_VALID_CLOUD_MIE_PROFILES"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(&
            L2BC_SPH%Num_Valid_Cloud_Mie_Profiles, &
            kvt_value, trim(L2BCsph_string)//"%Num_Valid_Cloud_Mie_Profiles",&
            error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Num_Valid_Cloud_Mie_Profiles = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ Num_Valid_Cloud_Rayleigh_Prof
    exp_val_length = len(L2BC_SPH%Num_Valid_Cloud_Rayleigh_Prof)
    exp_name       = "NUM_VALID_CLOUD_RAYLEIGH_PROF"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(&
            L2BC_SPH%Num_Valid_Cloud_Rayleigh_Prof, &
            kvt_value, trim(L2BCsph_string)//"%Num_Valid_Cloud_Rayleigh_Prof",&
            error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Num_Valid_Cloud_Rayleigh_Prof = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ Num_Invalid_Clear_Mie_Profiles
    exp_val_length = len(L2BC_SPH%Num_Invalid_Clear_Mie_Profiles)
    exp_name       = "NUM_INVALID_CLEAR_MIE_PROFILES"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(&
            L2BC_SPH%Num_Invalid_Clear_Mie_Profiles, &
            kvt_value, trim(L2BCsph_string)//"%Num_Invalid_Clear_Mie_Profiles",&
            error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Num_Invalid_Clear_Mie_Profiles = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ Num_Invalid_Clear_Rayleigh_Prof
    exp_val_length = len(L2BC_SPH%Num_Invalid_Clear_Rayleigh_Prof)
    exp_name       = "NUM_INVALID_CLEAR_RAYLEIGH_PROF"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(&
            L2BC_SPH%Num_Invalid_Clear_Rayleigh_Prof, kvt_value, &
            trim(L2BCsph_string)//"%Num_Invalid_Clear_Rayleigh_Prof",&
            error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Num_Invalid_Clear_Rayleigh_Prof = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ Num_Invalid_Cloud_Mie_Profiles
    exp_val_length = len(L2BC_SPH%Num_Invalid_Cloud_Mie_Profiles)
    exp_name       = "NUM_INVALID_CLOUD_MIE_PROFILES"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(&
            L2BC_SPH%Num_Invalid_Cloud_Mie_Profiles, &
            kvt_value, trim(L2BCsph_string)//"%Num_Invalid_Cloud_Mie_Profiles",&
            error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Num_Invalid_Cloud_Mie_Profiles = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ Num_Invalid_Cloud_Rayleigh_Prof
    exp_val_length = len(L2BC_SPH%Num_Invalid_Cloud_Rayleigh_Prof)
    exp_name       = "NUM_INVALID_CLOUD_RAYLEIGH_PROF"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(&
            L2BC_SPH%Num_Invalid_Cloud_Rayleigh_Prof, kvt_value, &
            trim(L2BCsph_string)//"%Num_Invalid_Cloud_Rayleigh_Prof",&
            error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Num_Invalid_Cloud_Rayleigh_Prof = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ Num_Profiles_Surface_Mie
    exp_val_length = len(L2BC_SPH%Num_Profiles_Surface_Mie)
    exp_name       = "NUM_PROFILES_SURFACE_MIE"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(L2BC_SPH%Num_Profiles_Surface_Mie, &
            kvt_value, trim(L2BCsph_string)//"%Num_Profiles_Surface_Mie",&
            error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Num_Profiles_Surface_Mie = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ Num_Profiles_Surface_Ray
    exp_val_length = len(L2BC_SPH%Num_Profiles_Surface_Ray)
    exp_name       = "NUM_PROFILES_SURFACE_RAY"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(L2BC_SPH%Num_Profiles_Surface_Ray, &
            kvt_value, trim(L2BCsph_string)//"%Num_Profiles_Surface_Ray",&
            error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Num_Profiles_Surface_Ray = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ Num_Valid_Clear_Winds_L2B_Mie
    exp_val_length = len(L2BC_SPH%Num_Valid_Clear_Winds_L2B_Mie)
    exp_name       = "NUM_VALID_CLEAR_WINDS_L2B_MIE"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(&
            L2BC_SPH%Num_Valid_Clear_Winds_L2B_Mie, &
            kvt_value, trim(L2BCsph_string)//"%Num_Valid_Clear_Winds_L2B_Mie",&
            error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Num_Valid_Clear_Winds_L2B_Mie = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ Num_Valid_Clear_Winds_L2B_Ray
    exp_val_length = len(L2BC_SPH%Num_Valid_Clear_Winds_L2B_Ray)
    exp_name       = "NUM_VALID_CLEAR_WINDS_L2B_RAY"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(&
            L2BC_SPH%Num_Valid_Clear_Winds_L2B_Ray, &
            kvt_value, trim(L2BCsph_string)//"%Num_Valid_Clear_Winds_L2B_Ray",&
            error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Num_Valid_Clear_Winds_L2B_Ray = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ Num_Valid_Cloud_Winds_L2B_Mie
    exp_val_length = len(L2BC_SPH%Num_Valid_Cloud_Winds_L2B_Mie)
    exp_name       = "NUM_VALID_CLOUD_WINDS_L2B_MIE"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(&
            L2BC_SPH%Num_Valid_Cloud_Winds_L2B_Mie, &
            kvt_value, trim(L2BCsph_string)//"%Num_Valid_Cloud_Winds_L2B_Mie",&
            error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Num_Valid_Cloud_Winds_L2B_Mie = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ Num_Valid_Cloud_Winds_L2B_Ray
    exp_val_length = len(L2BC_SPH%Num_Valid_Cloud_Winds_L2B_Ray)
    exp_name       = "NUM_VALID_CLOUD_WINDS_L2B_RAY"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(&
            L2BC_SPH%Num_Valid_Cloud_Winds_L2B_Ray, &
            kvt_value, trim(L2BCsph_string)//"%Num_Valid_Cloud_Winds_L2B_Ray",&
            error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Num_Valid_Cloud_Winds_L2B_Ray = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ Num_Invalid_Clear_Winds_L2B_Mie
    exp_val_length = len(L2BC_SPH%Num_Invalid_Clear_Winds_L2B_Mie)
    exp_name       = "NUM_INVALID_CLEAR_WINDS_L2B_MIE"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(&
            L2BC_SPH%Num_Invalid_Clear_Winds_L2B_Mie, kvt_value, &
            trim(L2BCsph_string)//"%Num_Invalid_Clear_Winds_L2B_Mie",&
            error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Num_Invalid_Clear_Winds_L2B_Mie = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ Num_Invalid_Clear_Winds_L2B_Ray
    exp_val_length = len(L2BC_SPH%Num_Invalid_Clear_Winds_L2B_Ray)
    exp_name       = "NUM_INVALID_CLEAR_WINDS_L2B_RAY"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(&
            L2BC_SPH%Num_Invalid_Clear_Winds_L2B_Ray, kvt_value, &
            trim(L2BCsph_string)//"%Num_Invalid_Clear_Winds_L2B_Ray",&
            error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Num_Invalid_Clear_Winds_L2B_Ray = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ Num_Invalid_Cloud_Winds_L2B_Mie
    exp_val_length = len(L2BC_SPH%Num_Invalid_Cloud_Winds_L2B_Mie)
    exp_name       = "NUM_INVALID_CLOUD_WINDS_L2B_MIE"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(&
            L2BC_SPH%Num_Invalid_Cloud_Winds_L2B_Mie, kvt_value, &
            trim(L2BCsph_string)//"%Num_Invalid_Cloud_Winds_L2B_Mie",&
            error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Num_Invalid_Cloud_Winds_L2B_Mie = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]
    !  #[ Num_Invalid_Cloud_Winds_L2B_Ray
    exp_val_length = len(L2BC_SPH%Num_Invalid_Cloud_Winds_L2B_Ray)
    exp_name       = "NUM_INVALID_CLOUD_WINDS_L2B_RAY"
    call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
         expected_value_length=exp_val_length,is_numerical=.true.)
    IF (error_flag .ne. no_error) goto 998

    IF (do_Compare) THEN
       call Compare_XML_to_KVT_item_Repl(&
            L2BC_SPH%Num_Invalid_Cloud_Winds_L2B_Ray, kvt_value, &
            trim(L2BCsph_string)//"%Num_Invalid_Cloud_Winds_L2B_Ray",&
            error_flag,CompareAsInteger=.true.)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       L2BC_SPH%Num_Invalid_Cloud_Winds_L2B_Ray = kvt_value(1:maxlen_IntAus)
    END IF
    !  #]

    !  #[ Read Spare_3: this is a spare value without content
    exp_val_length = 40
    call read_spare_kvt_string(fileunit,exp_val_length,error_flag)
    IF (error_flag .ne. no_error) goto 998
    !  #]

    IF (L2C_flag_local) THEN
       !  #[ Num_Valid_Clear_Winds_L2C_Mie
       exp_val_length = len(L2BC_SPH%Num_Valid_Clear_Winds_L2C_Mie)
       exp_name       = "NUM_VALID_CLEAR_WINDS_L2C_MIE"
       call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
            expected_value_length=exp_val_length,is_numerical=.true.)
       IF (error_flag .ne. no_error) goto 998
       
       IF (do_Compare) THEN
          call Compare_XML_to_KVT_item_Repl(&
               L2BC_SPH%Num_Valid_Clear_Winds_L2C_Mie, kvt_value, &
               trim(L2BCsph_string)//"%Num_Valid_Clear_Winds_L2C_Mie",&
               error_flag,CompareAsInteger=.true.)
          IF (error_flag .ne. no_error) goto 998
       ELSE
          L2BC_SPH%Num_Valid_Clear_Winds_L2C_Mie = kvt_value(1:maxlen_IntAus)
       END IF
       !  #]
       !  #[ Num_Valid_Clear_Winds_L2C_Ray
       exp_val_length = len(L2BC_SPH%Num_Valid_Clear_Winds_L2C_Ray)
       exp_name       = "NUM_VALID_CLEAR_WINDS_L2C_RAY"
       call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
            expected_value_length=exp_val_length,is_numerical=.true.)
       IF (error_flag .ne. no_error) goto 998
       
       IF (do_Compare) THEN
          call Compare_XML_to_KVT_item_Repl(&
               L2BC_SPH%Num_Valid_Clear_Winds_L2C_Ray, kvt_value, &
               trim(L2BCsph_string)//"%Num_Valid_Clear_Winds_L2C_Ray",&
               error_flag,CompareAsInteger=.true.)
          IF (error_flag .ne. no_error) goto 998
       ELSE
          L2BC_SPH%Num_Valid_Clear_Winds_L2C_Ray = kvt_value(1:maxlen_IntAus)
       END IF
       !  #]
       !  #[ Num_Valid_Cloud_Winds_L2C_Mie
       exp_val_length = len(L2BC_SPH%Num_Valid_Cloud_Winds_L2C_Mie)
       exp_name       = "NUM_VALID_CLOUD_WINDS_L2C_MIE"
       call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
            expected_value_length=exp_val_length,is_numerical=.true.)
       IF (error_flag .ne. no_error) goto 998
       
       IF (do_Compare) THEN
          call Compare_XML_to_KVT_item_Repl(&
               L2BC_SPH%Num_Valid_Cloud_Winds_L2C_Mie, kvt_value, &
               trim(L2BCsph_string)//"%Num_Valid_Cloud_Winds_L2C_Mie",&
               error_flag,CompareAsInteger=.true.)
          IF (error_flag .ne. no_error) goto 998
       ELSE
          L2BC_SPH%Num_Valid_Cloud_Winds_L2C_Mie = kvt_value(1:maxlen_IntAus)
       END IF
       !  #]
       !  #[ Num_Valid_Cloud_Winds_L2C_Ray
       exp_val_length = len(L2BC_SPH%Num_Valid_Cloud_Winds_L2C_Ray)
       exp_name       = "NUM_VALID_CLOUD_WINDS_L2C_RAY"
       call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
            expected_value_length=exp_val_length,is_numerical=.true.)
       IF (error_flag .ne. no_error) goto 998
       
       IF (do_Compare) THEN
          call Compare_XML_to_KVT_item_Repl(&
               L2BC_SPH%Num_Valid_Cloud_Winds_L2C_Ray, kvt_value, &
               trim(L2BCsph_string)//"%Num_Valid_Cloud_Winds_L2C_Ray",&
               error_flag,CompareAsInteger=.true.)
          IF (error_flag .ne. no_error) goto 998
       ELSE
          L2BC_SPH%Num_Valid_Cloud_Winds_L2C_Ray = kvt_value(1:maxlen_IntAus)
       END IF
       !  #]
       !  #[ Num_Invalid_Clear_Winds_L2C_Mie
       exp_val_length = len(L2BC_SPH%Num_Invalid_Clear_Winds_L2C_Mie)
       exp_name       = "NUM_INVALID_CLEAR_WINDS_L2C_MIE"
       call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
            expected_value_length=exp_val_length,is_numerical=.true.)
       IF (error_flag .ne. no_error) goto 998
       
       IF (do_Compare) THEN
          call Compare_XML_to_KVT_item_Repl(&
               L2BC_SPH%Num_Invalid_Clear_Winds_L2C_Mie, kvt_value, &
               trim(L2BCsph_string)//"%Num_Invalid_Clear_Winds_L2C_Mie",&
               error_flag,CompareAsInteger=.true.)
          IF (error_flag .ne. no_error) goto 998
       ELSE
          L2BC_SPH%Num_Invalid_Clear_Winds_L2C_Mie = kvt_value(1:maxlen_IntAus)
       END IF
       !  #]
       !  #[ Num_Invalid_Clear_Winds_L2C_Ray
       exp_val_length = len(L2BC_SPH%Num_Invalid_Clear_Winds_L2C_Ray)
       exp_name       = "NUM_INVALID_CLEAR_WINDS_L2C_RAY"
       call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
            expected_value_length=exp_val_length,is_numerical=.true.)
       IF (error_flag .ne. no_error) goto 998
       
       IF (do_Compare) THEN
          call Compare_XML_to_KVT_item_Repl(&
               L2BC_SPH%Num_Invalid_Clear_Winds_L2C_Ray, kvt_value, &
               trim(L2BCsph_string)//"%Num_Invalid_Clear_Winds_L2C_Ray",&
               error_flag,CompareAsInteger=.true.)
          IF (error_flag .ne. no_error) goto 998
       ELSE
          L2BC_SPH%Num_Invalid_Clear_Winds_L2C_Ray = kvt_value(1:maxlen_IntAus)
       END IF
       !  #]
       !  #[ Num_Invalid_Cloud_Winds_L2C_Mie
       exp_val_length = len(L2BC_SPH%Num_Invalid_Cloud_Winds_L2C_Mie)
       exp_name       = "NUM_INVALID_CLOUD_WINDS_L2C_MIE"
       call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
            expected_value_length=exp_val_length,is_numerical=.true.)
       IF (error_flag .ne. no_error) goto 998
       
       IF (do_Compare) THEN
          call Compare_XML_to_KVT_item_Repl(&
               L2BC_SPH%Num_Invalid_Cloud_Winds_L2C_Mie, kvt_value, &
               trim(L2BCsph_string)//"%Num_Invalid_Cloud_Winds_L2C_Mie",&
               error_flag,CompareAsInteger=.true.)
          IF (error_flag .ne. no_error) goto 998
       ELSE
          L2BC_SPH%Num_Invalid_Cloud_Winds_L2C_Mie = kvt_value(1:maxlen_IntAus)
       END IF
       !  #]
       !  #[ Num_Invalid_Cloud_Winds_L2C_Ray
       exp_val_length = len(L2BC_SPH%Num_Invalid_Cloud_Winds_L2C_Ray)
       exp_name       = "NUM_INVALID_CLOUD_WINDS_L2C_RAY"
       call read_kvt_string(fileunit,exp_name,kvt_value,error_flag,&
            expected_value_length=exp_val_length,is_numerical=.true.)
       IF (error_flag .ne. no_error) goto 998
       
       IF (do_Compare) THEN
          call Compare_XML_to_KVT_item_Repl(&
               L2BC_SPH%Num_Invalid_Cloud_Winds_L2C_Ray, kvt_value, &
               trim(L2BCsph_string)//"%Num_Invalid_Cloud_Winds_L2C_Ray",&
               error_flag,CompareAsInteger=.true.)
          IF (error_flag .ne. no_error) goto 998
       ELSE
          L2BC_SPH%Num_Invalid_Cloud_Winds_L2C_Ray = kvt_value(1:maxlen_IntAus)
       END IF
       !  #]

       !  #[ Read Spare_4: this is a spare value without content
       exp_val_length = 40
       call read_spare_kvt_string(fileunit,exp_val_length,error_flag)
       IF (error_flag .ne. no_error) goto 998
       !  #]    
    END IF

    !  #[ read the Meas_Map_DSD
    IF (.not. associated(L2BC_SPH%Meas_Map_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%Meas_Map_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%Meas_Map_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the Meas_Map_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%Meas_Map_DSD,fileunit,&
            L2B_DS_Name_Meas_Map_ADS,L2B_DS_Type_Meas_Map_ADS,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Meas_Map_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%Meas_Map_DSD,fileunit,&
            L2B_DS_Name_Meas_Map_ADS,L2B_DS_Type_Meas_Map_ADS,&
            error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read the Mie_Grouping_DSD
    IF (.not. associated(L2BC_SPH%Mie_Grouping_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%Mie_Grouping_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%Mie_Grouping_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the Mie_Grouping_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%Mie_Grouping_DSD,fileunit,&
            L2B_DS_Name_Mie_Grouping_ADS, &
            L2B_DS_Type_Mie_Grouping_ADS, error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Mie_Grouping_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%Mie_Grouping_DSD,fileunit,&
            L2B_DS_Name_Mie_Grouping_ADS, &
            L2B_DS_Type_Mie_Grouping_ADS, error_flag, Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read the Rayleigh_Grouping_DSD
    IF (.not. associated(L2BC_SPH%Rayleigh_Grouping_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%Rayleigh_Grouping_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%Rayleigh_Grouping_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the Rayleigh_Grouping_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%Rayleigh_Grouping_DSD,fileunit,&
            L2B_DS_Name_Rayl_Grouping_ADS, &
            L2B_DS_Type_Rayl_Grouping_ADS, error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Rayleigh_Grouping_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%Rayleigh_Grouping_DSD,fileunit,&
            L2B_DS_Name_Rayl_Grouping_ADS, &
            L2B_DS_Type_Rayl_Grouping_ADS, error_flag, Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read the Mie_Geolocation_DSD
    IF (.not. associated(L2BC_SPH%Mie_Geolocation_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%Mie_Geolocation_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%Mie_Geolocation_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the Mie_Geolocation_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%Mie_Geolocation_DSD,fileunit,&
            L2B_DS_Name_Mie_Geoloc_ADS,&
            L2B_DS_Type_Mie_Geoloc_ADS,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Geolocation_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%Mie_Geolocation_DSD,fileunit,&
            L2B_DS_Name_Mie_Geoloc_ADS,&
            L2B_DS_Type_Mie_Geoloc_ADS,error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read the Rayleigh_Geolocation_DSD
    IF (.not. associated(L2BC_SPH%Rayleigh_Geolocation_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%Rayleigh_Geolocation_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%Rayleigh_Geolocation_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the Rayleigh_Geolocation_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%Rayleigh_Geolocation_DSD,fileunit,&
            L2B_DS_Name_Rayl_Geoloc_ADS,&
            L2B_DS_Type_Rayl_Geoloc_ADS,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Geolocation_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%Rayleigh_Geolocation_DSD,fileunit,&
            L2B_DS_Name_Rayl_Geoloc_ADS,&
            L2B_DS_Type_Rayl_Geoloc_ADS,error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read the AMD_PCD_DSD
    IF (.not. associated(L2BC_SPH%AMD_PCD_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%AMD_PCD_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%AMD_PCD_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the AMD_PCD_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%AMD_PCD_DSD,fileunit,&
            L2B_DS_Name_AMD_PCD_ADS,L2B_DS_Type_AMD_PCD_ADS,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the AMD_PCD_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%AMD_PCD_DSD,fileunit,&
            L2B_DS_Name_AMD_PCD_ADS,L2B_DS_Type_AMD_PCD_ADS,&
            error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read the Meas_PCD_DSD
    IF (.not. associated(L2BC_SPH%Meas_PCD_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%Meas_PCD_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%Meas_PCD_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the Meas_PCD_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%Meas_PCD_DSD,fileunit,&
            L2B_DS_Name_Meas_PCD_ADS,L2B_DS_Type_Meas_PCD_ADS,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Meas_PCD_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%Meas_PCD_DSD,fileunit,&
            L2B_DS_Name_Meas_PCD_ADS,L2B_DS_Type_Meas_PCD_ADS,&
            error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read the Mie_Wind_PCD_DSD
    IF (.not. associated(L2BC_SPH%Mie_Wind_PCD_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%Mie_Wind_PCD_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%Mie_Wind_PCD_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the Mie_Wind_PCD_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%Mie_Wind_PCD_DSD,fileunit,&
            L2B_DS_Name_Mie_Wind_PCD_ADS,&
            L2B_DS_Type_Mie_Wind_PCD_ADS,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Mie_Wind_PCD_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%Mie_Wind_PCD_DSD,fileunit,&
            L2B_DS_Name_Mie_Wind_PCD_ADS,&
            L2B_DS_Type_Mie_Wind_PCD_ADS,&
            error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read the Rayleigh_Wind_PCD_DSD
    IF (.not. associated(L2BC_SPH%Rayleigh_Wind_PCD_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%Rayleigh_Wind_PCD_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%Rayleigh_Wind_PCD_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the Rayleigh_Wind_PCD_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%Rayleigh_Wind_PCD_DSD,fileunit,&
            L2B_DS_Name_Rayl_Wind_PCD_ADS,&
            L2B_DS_Type_Rayl_Wind_PCD_ADS,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Wind_PCD_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%Rayleigh_Wind_PCD_DSD,fileunit,&
            L2B_DS_Name_Rayl_Wind_PCD_ADS,&
            L2B_DS_Type_Rayl_Wind_PCD_ADS,&
            error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read the Mie_Wind_DSD
    IF (.not. associated(L2BC_SPH%Mie_Wind_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%Mie_Wind_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%Mie_Wind_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the Mie_Wind_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%Mie_Wind_DSD,fileunit,&
            L2B_DS_Name_Mie_Wind_MDS,&
            L2B_DS_Type_Mie_Wind_MDS,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Mie_Wind_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%Mie_Wind_DSD,fileunit,&
            L2B_DS_Name_Mie_Wind_MDS,&
            L2B_DS_Type_Mie_Wind_MDS,error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read the Rayleigh_DSD
    IF (.not. associated(L2BC_SPH%Rayleigh_Wind_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%Rayleigh_Wind_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%Rayleigh_Wind_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the Mie_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%Rayleigh_Wind_DSD,fileunit,&
            L2B_DS_Name_Rayl_Wind_MDS,&
            L2B_DS_Type_Rayl_Wind_MDS,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Mie_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%Rayleigh_Wind_DSD,fileunit,&
            L2B_DS_Name_Rayl_Wind_MDS,&
            L2B_DS_Type_Rayl_Wind_MDS,error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read the Mie_Profile_DSD
    IF (.not. associated(L2BC_SPH%Mie_Profile_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%Mie_Profile_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%Mie_Profile_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the Mie_Profile_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%Mie_Profile_DSD,fileunit,&
            L2B_DS_Name_Mie_Profile_MDS,&
            L2B_DS_Type_Mie_Profile_MDS,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Mie_Profile_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%Mie_Profile_DSD,fileunit,&
            L2B_DS_Name_Mie_Profile_MDS,&
            L2B_DS_Type_Mie_Profile_MDS,error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read the Rayleigh_Profile_DSD
    IF (.not. associated(L2BC_SPH%Rayleigh_Profile_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%Rayleigh_Profile_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%Rayleigh_Profile_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the Mie_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%Rayleigh_Profile_DSD,fileunit,&
            L2B_DS_Name_Rayl_Profile_MDS,&
            L2B_DS_Type_Rayl_Profile_MDS,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Mie_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%Rayleigh_Profile_DSD,fileunit,&
            L2B_DS_Name_Rayl_Profile_MDS,&
            L2B_DS_Type_Rayl_Profile_MDS,error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]

    IF (L2C_flag_local) THEN
       !  #[ read the Mie_Assim_PCD_DSD
       IF (.not. associated(L2BC_SPH%Mie_Assim_PCD_DSD)) THEN
          ! allow this, to enable the possibility of reading the dbl file only,
          ! without reading the HDR files.
          allocate(L2BC_SPH%Mie_Assim_PCD_DSD,STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             call logmsg(log_error,"Allocation failure in "//&
                  "subroutine Read_L2BC_SPH_from_KVT()")
             error_flag = error_allocate
             goto 998
          END IF
          call Init_DSD(L2BC_SPH%Mie_Assim_PCD_DSD,error_flag)
          IF (error_flag .ne. no_error) goto 998
          
          ! Read the Mie_Assim_PCD_DSD without comparing
          call Read_DSD_from_KVT(L2BC_SPH%Mie_Assim_PCD_DSD,fileunit,&
               L2C_DS_Name_Mie_AssimPCD_ADS,&
               L2C_DS_Type_Mie_AssimPCD_ADS,error_flag)
          IF (error_flag .ne. no_error) goto 998
       ELSE
          ! Read the Mie_Assim_PCD_DSD and compare if needed
          call Read_DSD_from_KVT(L2BC_SPH%Mie_Assim_PCD_DSD,fileunit,&
               L2C_DS_Name_Mie_AssimPCD_ADS,&
               L2C_DS_Type_Mie_AssimPCD_ADS,error_flag,Compare)
          IF (error_flag .ne. no_error) goto 998
       END IF
       !  #]
       !  #[ read the Rayleigh_Assim_PCD_DSD
       IF (.not. associated(L2BC_SPH%Rayleigh_Assim_PCD_DSD)) THEN
          ! allow this, to enable the possibility of reading the dbl file only,
          ! without reading the HDR files.
          allocate(L2BC_SPH%Rayleigh_Assim_PCD_DSD,STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             call logmsg(log_error,"Allocation failure in "//&
                  "subroutine Read_L2BC_SPH_from_KVT()")
             error_flag = error_allocate
             goto 998
          END IF
          call Init_DSD(L2BC_SPH%Rayleigh_Assim_PCD_DSD,error_flag)
          IF (error_flag .ne. no_error) goto 998
          
          ! Read the Rayleigh_Assim_PCD_DSD without comparing
          call Read_DSD_from_KVT(L2BC_SPH%Rayleigh_Assim_PCD_DSD,fileunit,&
               L2C_DS_Name_Rayl_AssimPCD_ADS,&
               L2C_DS_Type_Rayl_AssimPCD_ADS,error_flag)
          IF (error_flag .ne. no_error) goto 998
       ELSE
          ! Read the Rayleigh_Assim_PCD_DSD and compare if needed
          call Read_DSD_from_KVT(L2BC_SPH%Rayleigh_Assim_PCD_DSD,fileunit,&
               L2C_DS_Name_Rayl_AssimPCD_ADS,&
               L2C_DS_Type_Rayl_AssimPCD_ADS,error_flag,Compare)
          IF (error_flag .ne. no_error) goto 998
       END IF
       !  #]
       !  #[ read the Mie_VecWind_DSD
       IF (.not. associated(L2BC_SPH%Mie_VecWind_DSD)) THEN
          ! allow this, to enable the possibility of reading the dbl file only,
          ! without reading the HDR files.
          allocate(L2BC_SPH%Mie_VecWind_DSD,STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             call logmsg(log_error,"Allocation failure in "//&
                  "subroutine Read_L2BC_SPH_from_KVT()")
             error_flag = error_allocate
             goto 998
          END IF
          call Init_DSD(L2BC_SPH%Mie_VecWind_DSD,error_flag)
          IF (error_flag .ne. no_error) goto 998
          
          ! Read the Mie_VecWind_DSD without comparing
          call Read_DSD_from_KVT(L2BC_SPH%Mie_VecWind_DSD,fileunit,&
               L2C_DS_Name_MieVec_MDS,L2C_DS_Type_MieVec_MDS,error_flag)
          IF (error_flag .ne. no_error) goto 998
       ELSE
          ! Read the Mie_VecWind_DSD and compare if needed
          call Read_DSD_from_KVT(L2BC_SPH%Mie_VecWind_DSD,fileunit,&
               L2C_DS_Name_MieVec_MDS,L2C_DS_Type_MieVec_MDS,error_flag,Compare)
          IF (error_flag .ne. no_error) goto 998
       END IF
       !  #]
       !  #[ read the Rayleigh_VecWind_DSD
       IF (.not. associated(L2BC_SPH%Rayleigh_VecWind_DSD)) THEN
          ! allow this, to enable the possibility of reading the dbl file only,
          ! without reading the HDR files.
          allocate(L2BC_SPH%Rayleigh_VecWind_DSD,STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             call logmsg(log_error,"Allocation failure in "//&
                  "subroutine Read_L2BC_SPH_from_KVT()")
             error_flag = error_allocate
             goto 998
          END IF
          call Init_DSD(L2BC_SPH%Rayleigh_VecWind_DSD,error_flag)
          IF (error_flag .ne. no_error) goto 998
          
          ! Read the Rayleigh_VecWind_DSD without comparing
          call Read_DSD_from_KVT(L2BC_SPH%Rayleigh_VecWind_DSD,fileunit,&
               L2C_DS_Name_RayleighVec_MDS,L2C_DS_Type_RayleighVec_MDS,error_flag)
          IF (error_flag .ne. no_error) goto 998
       ELSE
          ! Read the Rayleigh_VecWind_DSD and compare if needed
          call Read_DSD_from_KVT(L2BC_SPH%Rayleigh_VecWind_DSD,fileunit,&
               L2C_DS_Name_RayleighVec_MDS,L2C_DS_Type_RayleighVec_MDS,error_flag,Compare)
          IF (error_flag .ne. no_error) goto 998
       END IF
       !  #]
    END IF

    !  #[ read the L1B_DSD

    IF (.not. associated(L2BC_SPH%L1B_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%L1B_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%L1B_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the L1B_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%L1B_DSD,fileunit,&
            L2B_DS_Name_L1B_Product,L2B_DS_Type_L1B_Product,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the L1B_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%L1B_DSD,fileunit,&
            L2B_DS_Name_L1B_Product,L2B_DS_Type_L1B_Product,error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF

    !  #]
    !  #[ read the Met_DSD
    IF (.not. associated(L2BC_SPH%Met_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%Met_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%Met_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the Met_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%Met_DSD,fileunit,&
            L2B_DS_Name_Aux_Met_MDS, &
            L2B_DS_Type_Aux_Met_MDS,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the Met_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%Met_DSD,fileunit,&
            L2B_DS_Name_Aux_Met_MDS, &
            L2B_DS_Type_Aux_Met_MDS,error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read the RBC_DSD

    IF (.not. associated(L2BC_SPH%RBC_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%RBC_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%RBC_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the RBC_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%RBC_DSD,fileunit,&
            L2B_DS_Name_Aux_RBC_Product, &
            L2B_DS_Type_Aux_RBC_Product,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the RBC_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%RBC_DSD,fileunit,&
            L2B_DS_Name_Aux_RBC_Product, &
            L2B_DS_Type_Aux_RBC_Product,error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF

    !  #]
    !  #[ read the CLM_DSD

    IF (.not. associated(L2BC_SPH%CLM_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%CLM_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%CLM_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the CLM_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%CLM_DSD,fileunit,&
            L2B_DS_Name_Aux_CLM_Product,&
            L2B_DS_Type_Aux_CLM_Product,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the CLM_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%CLM_DSD,fileunit,&
            L2B_DS_Name_Aux_CLM_Product,&
            L2B_DS_Type_Aux_CLM_Product,error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF

    !  #]
    !  #[ read the CAL_DSD
    IF (.not. associated(L2BC_SPH%CAL_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%CAL_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%CAL_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the CAL_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%CAL_DSD,fileunit,&
            L2B_DS_Name_Aux_CAL_Product, &
            L2B_DS_Type_Aux_CAL_Product,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the CAL_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%CAL_DSD,fileunit,&
            L2B_DS_Name_Aux_CAL_Product,&
            L2B_DS_Type_Aux_CAL_Product,error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]
    !  #[ read the L2B_Param_DSD
    IF (.not. associated(L2BC_SPH%L2B_Param_DSD)) THEN
       ! allow this, to enable the possibility of reading the dbl file only,
       ! without reading the HDR files.
       allocate(L2BC_SPH%L2B_Param_DSD,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation failure in "//&
               "subroutine Read_L2BC_SPH_from_KVT()")
          error_flag = error_allocate
          goto 998
       END IF
       call Init_DSD(L2BC_SPH%L2B_Param_DSD,error_flag)
       IF (error_flag .ne. no_error) goto 998

       ! Read the L2B_Param_DSD without comparing
       call Read_DSD_from_KVT(L2BC_SPH%L2B_Param_DSD,fileunit,&
            L2B_DS_Name_L2B_Param_ADS,L2B_DS_Type_L2B_Param_ADS,error_flag)
       IF (error_flag .ne. no_error) goto 998
    ELSE
       ! Read the L2B_Param_DSD and compare if needed
       call Read_DSD_from_KVT(L2BC_SPH%L2B_Param_DSD,fileunit,&
            L2B_DS_Name_L2B_Param_ADS,L2B_DS_Type_L2B_Param_ADS,error_flag,Compare)
       IF (error_flag .ne. no_error) goto 998
    END IF
    !  #]

    IF (L2C_flag_local) THEN
       !  #[ read the L2B_DSD
       IF (.not. associated(L2BC_SPH%L2B_DSD)) THEN
          ! allow this, to enable the possibility of reading the dbl file only,
          ! without reading the HDR files.
          allocate(L2BC_SPH%L2B_DSD,STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             call logmsg(log_error,"Allocation failure in "//&
                  "subroutine Read_L2BC_SPH_from_KVT()")
             error_flag = error_allocate
             goto 998
          END IF
          call Init_DSD(L2BC_SPH%L2B_DSD,error_flag)
          IF (error_flag .ne. no_error) goto 998
          
          ! Read the L2B_DSD without comparing
          call Read_DSD_from_KVT(L2BC_SPH%L2B_DSD,fileunit,&
               L2C_DS_Name_L2B_Product,L2C_DS_Type_L2B_Product,error_flag)
          IF (error_flag .ne. no_error) goto 998
       ELSE
          ! Read the L2B_DSD and compare if needed
          call Read_DSD_from_KVT(L2BC_SPH%L2B_DSD,fileunit,&
               L2C_DS_Name_L2B_Product,L2C_DS_Type_L2B_Product,error_flag,&
               Compare)
          IF (error_flag .ne. no_error) goto 998
       END IF
       !  #]
       !  #[ read the L2C_Param_DSD
       IF (.not. associated(L2BC_SPH%L2C_Param_DSD)) THEN
          ! allow this, to enable the possibility of reading the dbl file only,
          ! without reading the HDR files.
          allocate(L2BC_SPH%L2C_Param_DSD,STAT=AllocStatus)
          IF (AllocStatus .ne. 0) THEN
             call logmsg(log_error,"Allocation failure in "//&
                  "subroutine Read_L2BC_SPH_from_KVT()")
             error_flag = error_allocate
             goto 998
          END IF
          call Init_DSD(L2BC_SPH%L2C_Param_DSD,error_flag)
          IF (error_flag .ne. no_error) goto 998
          
          ! Read the L2C_Param_DSD without comparing
          call Read_DSD_from_KVT(L2BC_SPH%L2C_Param_DSD,fileunit,&
               L2C_DS_Name_L2C_Param_ADS,L2C_DS_Type_L2C_Param_ADS,error_flag)
          IF (error_flag .ne. no_error) goto 998
       ELSE
          ! Read the L2C_Param_DSD and compare if needed
          call Read_DSD_from_KVT(L2BC_SPH%L2C_Param_DSD,fileunit,&
               L2C_DS_Name_L2C_Param_ADS,L2C_DS_Type_L2C_Param_ADS,error_flag,Compare)
          IF (error_flag .ne. no_error) goto 998
       END IF
       !  #]
    END IF

    !  #[ check if the DS's are in the expected order
    order_as_expected = .true.
    IF ( get_start_of_ds(L2BC_SPH%Meas_Map_DSD) .gt. &
         get_start_of_ds(L2BC_SPH%Mie_Grouping_DSD)) &
         order_as_expected = .false.
    IF ( get_start_of_ds(L2BC_SPH%Mie_Grouping_DSD) .gt. &
         get_start_of_ds(L2BC_SPH%Rayleigh_Grouping_DSD)) &
         order_as_expected = .false.
    IF ( get_start_of_ds(L2BC_SPH%Rayleigh_Grouping_DSD) .gt. &
         get_start_of_ds(L2BC_SPH%Mie_Geolocation_DSD)) &
         order_as_expected = .false.
    IF ( get_start_of_ds(L2BC_SPH%Mie_Geolocation_DSD) .gt. &
         get_start_of_ds(L2BC_SPH%Rayleigh_Geolocation_DSD)) &
         order_as_expected = .false.
    IF ( get_start_of_ds(L2BC_SPH%Rayleigh_Geolocation_DSD) .gt. &
         get_start_of_ds(L2BC_SPH%AMD_PCD_DSD)) &
         order_as_expected = .false.
    IF ( get_start_of_ds(L2BC_SPH%AMD_PCD_DSD) .gt. &
         get_start_of_ds(L2BC_SPH%Meas_PCD_DSD)) &
         order_as_expected = .false.
    IF ( get_start_of_ds(L2BC_SPH%Meas_PCD_DSD) .gt. &
         get_start_of_ds(L2BC_SPH%Mie_Wind_PCD_DSD)) &
         order_as_expected = .false.
    IF ( get_start_of_ds(L2BC_SPH%Mie_Wind_PCD_DSD) .gt. &
         get_start_of_ds(L2BC_SPH%Rayleigh_Wind_PCD_DSD)) &
         order_as_expected = .false.
    IF ( get_start_of_ds(L2BC_SPH%Rayleigh_Wind_PCD_DSD) .gt. &
         get_start_of_ds(L2BC_SPH%Mie_Wind_DSD)) &
         order_as_expected = .false.
    IF ( get_start_of_ds(L2BC_SPH%Mie_Wind_DSD) .gt. &
         get_start_of_ds(L2BC_SPH%Rayleigh_Wind_DSD)) &
         order_as_expected = .false.
    IF ( get_start_of_ds(L2BC_SPH%Rayleigh_wind_DSD) .gt. &
         get_start_of_ds(L2BC_SPH%Mie_Profile_DSD)) &
         order_as_expected = .false.
    IF ( get_start_of_ds(L2BC_SPH%Mie_Profile_DSD) .gt. &
         get_start_of_ds(L2BC_SPH%Rayleigh_Profile_DSD)) &
         order_as_expected = .false.

    IF (L2C_flag_local) THEN
       IF ( get_start_of_ds(L2BC_SPH%Rayleigh_Profile_DSD) .gt. &
            get_start_of_ds(L2BC_SPH%Mie_Assim_PCD_DSD)) &
            order_as_expected = .false.
       IF ( get_start_of_ds(L2BC_SPH%Mie_Assim_PCD_DSD) .gt. &
            get_start_of_ds(L2BC_SPH%Rayleigh_Assim_PCD_DSD)) &
            order_as_expected = .false.
       IF ( get_start_of_ds(L2BC_SPH%Rayleigh_Assim_PCD_DSD) .gt. &
            get_start_of_ds( L2BC_SPH%Mie_VecWind_DSD)) &
            order_as_expected = .false.
       IF ( get_start_of_ds(L2BC_SPH%Mie_VecWind_DSD) .gt. &
            get_start_of_ds(L2BC_SPH%Rayleigh_VecWind_DSD)) &
            order_as_expected = .false.
    END IF

    ! the L1B_DSD, Met_DSD, RBC_DSD, CLM_DSD and L2B_Param_DSD point to
    ! external files so their filepointer start values cannot be checked

    ! the L2B_DSD and L2C_Param_DSD point to
    ! external files so their filepointer start values cannot be checked

    IF (order_as_expected) THEN
       call logmsg(log_debug,"DSD order is OK")
    ELSE
       call logmsg(log_error,"ERROR in Read_L2BC_SPH_from_KVT: "//&
            "order of DSD's is not as expected for this file")
       error_flag = error_reading_file
       return
    END IF
    !  #]

    !  #[ check if the DS's are following each other without gaps
    
    distance_check_ok = .true.
       
    ! request a filepointer pointing to the first byte AFTER
    ! the last byte of the KVT header
    !inquire(unit=fileunit,nextrec=filepos)
    call GetFilePointer(fileunit,filepos,error_flag)
    IF (error_flag .ne. no_error) goto 998

    DS_distance = filepos - get_start_of_ds(L2BC_SPH%Meas_Map_DSD)
    IF ( DS_distance .ne. 0) THEN
       write(txt1,*,err=990) DS_distance
       write(txt2,*,err=991) filepos
       write(txt3,*,err=992) get_start_of_ds(L2BC_SPH%Meas_Map_DSD)
       call logmsg(log_warn,"WARNING: there seem to be unexpected extra "//&
            "bytes between the KVT header and the Meas_Map_ADS. "//&
            "Maybe the L2B fileformat has changed? "//&
            "DS_distance = "//trim(adjustl(txt1))//&
            "; filepos = "//trim(adjustl(txt2))//&
            "; "//trim(L2BCsph_string)//"%Meas_Map_DSD%start_of_ds = "//&
            trim(adjustl(txt3)))
       distance_check_ok = .false.
    END IF

    call do_ds_distance_check(&
         L2BC_SPH%Meas_Map_DSD,    "Meas_Map_DSD",&
         L2BC_SPH%Mie_Grouping_DSD,"Mie_Grouping_DSD",&
         L2BC_string, check_ok, error_flag)
    if (error_flag .ne. no_error) return
    if (.not. check_ok) distance_check_ok = .false.

    call do_ds_distance_check(&
         L2BC_SPH%Mie_Grouping_DSD,     "Mie_Grouping_DSD",&
         L2BC_SPH%Rayleigh_Grouping_DSD,"Rayleigh_Grouping_DSD",&
         L2BC_string, check_ok, error_flag)
    if (error_flag .ne. no_error) return
    if (.not. check_ok) distance_check_ok = .false.

    call do_ds_distance_check(&
         L2BC_SPH%Rayleigh_Grouping_DSD, "Rayleigh_Grouping_DSD",&
         L2BC_SPH%Mie_Geolocation_DSD,   "Mie_Geolocation_DSD",&
         L2BC_string, check_ok, error_flag)
    if (error_flag .ne. no_error) return
    if (.not. check_ok) distance_check_ok = .false.

    call do_ds_distance_check(&
         L2BC_SPH%Mie_Geolocation_DSD,     "Mie_Geolocation_DSD",&
         L2BC_SPH%Rayleigh_Geolocation_DSD,"Rayleigh_Geolocation_DSD",&
         L2BC_string, check_ok, error_flag)
    if (error_flag .ne. no_error) return
    if (.not. check_ok) distance_check_ok = .false.
    
    call do_ds_distance_check(&
         L2BC_SPH%Rayleigh_Geolocation_DSD,"Rayleigh_Geolocation_DSD",&
         L2BC_SPH%AMD_PCD_DSD,             "AMD_PCD_DSD",&
         L2BC_string, check_ok, error_flag)
    if (error_flag .ne. no_error) return
    if (.not. check_ok) distance_check_ok = .false.
    
    call do_ds_distance_check(&
         L2BC_SPH%AMD_PCD_DSD, "AMD_PCD_DSD",&
         L2BC_SPH%Meas_PCD_DSD,"Meas_PCD_DSD",&
         L2BC_string, check_ok, error_flag)
    if (error_flag .ne. no_error) return
    if (.not. check_ok) distance_check_ok = .false.
    
    call do_ds_distance_check(&
         L2BC_SPH%Meas_PCD_DSD,    "Meas_PCD_DSD",&
         L2BC_SPH%Mie_Wind_PCD_DSD,"Mie_Wind_PCD_DSD",&
         L2BC_string, check_ok, error_flag)
    if (error_flag .ne. no_error) return
    if (.not. check_ok) distance_check_ok = .false.

    call do_ds_distance_check(&
         L2BC_SPH%Mie_Wind_PCD_DSD,     "Mie_Wind_PCD_DSD",&
         L2BC_SPH%Rayleigh_Wind_PCD_DSD,"Rayleigh_Wind_PCD_DSD",&
         L2BC_string, check_ok, error_flag)
    if (error_flag .ne. no_error) return
    if (.not. check_ok) distance_check_ok = .false.
    
    call do_ds_distance_check(&
         L2BC_SPH%Rayleigh_Wind_PCD_DSD,"Rayleigh_Wind_PCD_DSD",&
         L2BC_SPH%Mie_Wind_DSD,         "Mie_Wind_DSD",&
         L2BC_string, check_ok, error_flag)
    if (error_flag .ne. no_error) return
    if (.not. check_ok) distance_check_ok = .false.
    
    call do_ds_distance_check(&
         L2BC_SPH%Mie_Wind_DSD,     "Mie_Wind_DSD",&
         L2BC_SPH%Rayleigh_Wind_DSD,"Rayleigh_Wind_DSD",&
         L2BC_string, check_ok, error_flag)
    if (error_flag .ne. no_error) return
    if (.not. check_ok) distance_check_ok = .false.
    
    call do_ds_distance_check(&
         L2BC_SPH%Rayleigh_Wind_DSD,"Rayleigh_Wind_DSD",&
         L2BC_SPH%Mie_Profile_DSD,  "Mie_Profile_DSD",&
         L2BC_string, check_ok, error_flag)
    if (error_flag .ne. no_error) return
    if (.not. check_ok) distance_check_ok = .false.
    
    call do_ds_distance_check(&
         L2BC_SPH%Mie_Profile_DSD,     "Mie_Profile_DSD",&
         L2BC_SPH%Rayleigh_Profile_DSD,"Rayleigh_Profile_DSD",&
         L2BC_string, check_ok, error_flag)
    if (error_flag .ne. no_error) return
    if (.not. check_ok) distance_check_ok = .false.
    
    IF (L2C_flag_local) THEN
       
       call do_ds_distance_check(&
            L2BC_SPH%Rayleigh_Profile_DSD,"Rayleigh_Profile_DSD",&
            L2BC_SPH%Mie_Assim_PCD_DSD,   "Mie_Assim_PCD_DSD",&
            L2BC_string, check_ok, error_flag)
       if (error_flag .ne. no_error) return
       if (.not. check_ok) distance_check_ok = .false.
       
       call do_ds_distance_check(&
            L2BC_SPH%Mie_Assim_PCD_DSD,     "Mie_Assim_PCD_DSD",&
            L2BC_SPH%Rayleigh_Assim_PCD_DSD,"Rayleigh_Assim_PCD_DSD",&
            L2BC_string, check_ok, error_flag)
       if (error_flag .ne. no_error) return
       if (.not. check_ok) distance_check_ok = .false.

       call do_ds_distance_check(&
            L2BC_SPH%Rayleigh_Assim_PCD_DSD,"Rayleigh_Assim_PCD_DSD",&
            L2BC_SPH%Mie_VecWind_DSD,       "Mie_VecWind_DSD",&
            L2BC_string, check_ok, error_flag)
       if (error_flag .ne. no_error) return
       if (.not. check_ok) distance_check_ok = .false.
       
       call do_ds_distance_check(&
            L2BC_SPH%Mie_VecWind_DSD,     "Mie_VecWind_DSD",&
            L2BC_SPH%Rayleigh_VecWind_DSD,"Rayleigh_VecWind_DSD",&
            L2BC_string, check_ok, error_flag)
       if (error_flag .ne. no_error) return
       if (.not. check_ok) distance_check_ok = .false.
       
    END IF
       
    ! the L1B_DSD, Met_DSD, RBC_DSD, CLM_DSD and L2B_Param_DSD point to 
    ! external files so their distance values have no meaning

    ! the L2B_DSD and L2C_Param_DSD point to
    ! external files so their distance values have no meaning

    IF (distance_check_ok) THEN
       call logmsg(log_debug,"DS distance check OK")
    ELSE
       call logmsg(log_error,"ERROR in Read_L2BC_SPH_from_KVT: DS"//&
            " distance check failed. The end_of_ds field in one DSD seems"//&
            " not consistent with start_of_ds field in the next DSD")
       error_flag = error_reading_file
       return
    END IF
    !  #]

    ! check if the datasets have the expected size:
    !
    ! I wish to use the GetByteSize functions for this check,
    ! which makes the module dependent on the actual dataset,
    ! which can only be allocated after the SPH has been read !!!
    ! therefore this test is moved to the ReadL2Bdata module.
    ! JK. 14-aug-2006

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
         "L2BC_SPH%Geolocation_DSD%start_of_ds from integer to string")
    error_flag = error_programming
    goto 998

998 call logmsg(log_error,"ABORTING subroutine Read_L2BC_SPH_to_KVT")
    return

  end subroutine Read_L2BC_SPH_from_KVT
    !  #]
  !---------------------------------
  function GetByteSize_L2BC_SPH_KVT(L2C_flag) result(KVT_bytesize)
    !  #[
    ! optional input parameter
    logical,   optional, intent(in)  :: L2C_flag

    ! result
    integer(IntAl) :: KVT_bytesize

    ! local variable
    logical        :: L2C_flag_local

    ! interpret optional arugment(s)
    L2C_flag_local=.false.
    IF (present(L2C_flag)) L2C_flag_local=L2C_flag

    ! KVT sizes have size(key)+size(=)+size(value)+size(terminator)
    KVT_bytesize = &
         !     len(key)                  len(=)  len(value)      len(unit)   len(terminator)
         !                                                    or len(quotes)
         int(len("Sph_Descriptor")         + 1 + maxlen_SPH_Descriptor + 2         + 1 + &
             40+1+& ! spare_1
             len("NumMeasurements")        + 1 + maxlen_IntAul                     + 1 + &
             len("NumMieGroups")           + 1 + maxlen_IntAus                     + 1 + &
             len("NumRayleighGroups")      + 1 + maxlen_IntAus                     + 1 + &
             len("NumMieWindResults")      + 1 + maxlen_IntAul                     + 1 + &
             len("NumRayleighWindResults") + 1 + maxlen_IntAul                     + 1 + &
             len("NumMieProfiles")         + 1 + maxlen_IntAus                     + 1 + &
             len("NumRayleighProfiles")    + 1 + maxlen_IntAus                     + 1 + &
             len("NumAMDprofiles")         + 1 + maxlen_IntAus                     + 1 + &
             len("Intersect_Start_Lat")    + 1 + maxlen_IntAl  + len("<10-6DegN>") + 1 + &
             len("Intersect_Start_Long")   + 1 + maxlen_IntAl  + len("<10-6DegE>") + 1 + &
             len("Intersect_Stop_Lat")     + 1 + maxlen_IntAl  + len("<10-6DegN>") + 1 + &
             len("Intersect_Stop_Long")    + 1 + maxlen_IntAl  + len("<10-6DegE>") + 1 + &
             len("Sat_Track")              + 1 + maxlen_FAdo36 + len("<deg>")      + 1,IntAl)
 
    KVT_bytesize = KVT_bytesize + &         
         int(40+1+& ! spare_2
             len("Num_Valid_Clear_Mie_Profiles")    + 1 + maxlen_IntAus            + 1 + &
             len("Num_Valid_Clear_Rayleigh_Prof")   + 1 + maxlen_IntAus            + 1 + &
             len("Num_Valid_Cloud_Mie_Profiles")    + 1 + maxlen_IntAus            + 1 + &
             len("Num_Valid_Cloud_Rayleigh_Prof")   + 1 + maxlen_IntAus            + 1 + &
             len("Num_Invalid_Clear_Mie_Profiles")  + 1 + maxlen_IntAus            + 1 + &
             len("Num_Invalid_Clear_Rayleigh_Prof") + 1 + maxlen_IntAus            + 1 + &
             len("Num_Invalid_Cloud_Mie_Profiles")  + 1 + maxlen_IntAus            + 1 + &
             len("Num_Invalid_Cloud_Rayleigh_Prof") + 1 + maxlen_IntAus            + 1 + &
             len("Num_Profiles_Surface_Mie")        + 1 + maxlen_IntAus            + 1 + &
             len("Num_Profiles_Surface_Ray")        + 1 + maxlen_IntAus            + 1 + &
             len("Num_Valid_Clear_Winds_L2B_Mie")   + 1 + maxlen_IntAul            + 1 + &
             len("Num_Valid_Clear_Winds_L2B_Ray")   + 1 + maxlen_IntAul            + 1 + &
             len("Num_Valid_Cloud_Winds_L2B_Mie")   + 1 + maxlen_IntAul            + 1 + &
             len("Num_Valid_Cloud_Winds_L2B_Ray")   + 1 + maxlen_IntAul            + 1 + &
             len("Num_Invalid_Clear_Winds_L2B_Mie") + 1 + maxlen_IntAul            + 1 + &
             len("Num_Invalid_Clear_Winds_L2B_Ray") + 1 + maxlen_IntAul            + 1 + &
             len("Num_Invalid_Cloud_Winds_L2B_Mie") + 1 + maxlen_IntAul            + 1 + &
             len("Num_Invalid_Cloud_Winds_L2B_Ray") + 1 + maxlen_IntAul            + 1 + &
             40+1,IntAl) ! spare_3
    ! the optional L2C items are added below
    
    KVT_bytesize = KVT_bytesize + &         
         int(Num_DSD_L2B*GetByteSize_DSD_KVT(),IntAl) ! the 19 L2B DSD's
    ! the optional L2C DSD's are added below
    
    IF (L2C_flag_local) THEN
       KVT_bytesize = KVT_bytesize + &
            ! len(key)                len(=)  len(value)      len(unit)   len(terminator)
            !                                              or len(quotes)
            int(len("Num_Valid_Clear_Winds_L2C_Mie")   + 1 + maxlen_IntAul + 1 + &
                len("Num_Valid_Clear_Winds_L2C_Ray")   + 1 + maxlen_IntAul + 1 + &
                len("Num_Valid_Cloud_Winds_L2C_Mie")   + 1 + maxlen_IntAul + 1 + &
                len("Num_Valid_Cloud_Winds_L2C_Ray")   + 1 + maxlen_IntAul + 1 + &
                len("Num_Invalid_Clear_Winds_L2C_Mie") + 1 + maxlen_IntAul + 1 + &
                len("Num_Invalid_Clear_Winds_L2C_Ray") + 1 + maxlen_IntAul + 1 + &
                len("Num_Invalid_Cloud_Winds_L2C_Mie") + 1 + maxlen_IntAul + 1 + &
                len("Num_Invalid_Cloud_Winds_L2C_Ray") + 1 + maxlen_IntAul + 1 + &
                (Num_DSD_L2C-Num_DSD_L2B)*GetByteSize_DSD_KVT() + & ! the 6 L2C DSD's
                40+1,IntAl) ! spare_4
    END IF

  end function GetByteSize_L2BC_SPH_KVT
    !  #]
  subroutine Get_NumMeasurements(L2BC_SPH,NumMeasurements,error_flag)
    !  #[
    TYPE(L2BC_SPH_type), intent(in)  :: L2BC_SPH        ! input
    integer(IntAul),     intent(out) :: NumMeasurements ! output
    integer,             intent(out) :: error_flag      ! output

    error_flag = no_error
    call GetIntAul(L2BC_SPH%NumMeasurements,NumMeasurements,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Get_NumMeasurements
    !  #]
  subroutine Get_NumMieGroups(L2BC_SPH,NumMieGroups,error_flag)
    !  #[
    TYPE(L2BC_SPH_type), intent(in)  :: L2BC_SPH     ! input
    integer(IntAus),     intent(out) :: NumMieGroups ! output
    integer,             intent(out) :: error_flag   ! output

    error_flag = no_error
    call GetIntAus(L2BC_SPH%NumMieGroups,NumMieGroups,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Get_NumMieGroups
    !  #]
  subroutine Get_NumRayleighGroups(L2BC_SPH,NumRayleighGroups,error_flag)
    !  #[
    TYPE(L2BC_SPH_type), intent(in)  :: L2BC_SPH          ! input
    integer(IntAus),     intent(out) :: NumRayleighGroups ! output
    integer,             intent(out) :: error_flag        ! output

    error_flag = no_error
    call GetIntAus(L2BC_SPH%NumRayleighGroups,NumRayleighGroups,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Get_NumRayleighGroups
    !  #]
  subroutine Get_NumMieWindResults(L2BC_SPH,NumMieWindResults,error_flag)
    !  #[
    TYPE(L2BC_SPH_type), intent(in)  :: L2BC_SPH          ! input
    integer(IntAul),     intent(out) :: NumMieWindResults ! output
    integer,             intent(out) :: error_flag        ! output

    error_flag = no_error
    call GetIntAul(L2BC_SPH%NumMieWindResults,NumMieWindResults,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Get_NumMieWindResults
    !  #]
  subroutine Get_NumRayleighWindResults(L2BC_SPH,NumRayleighWindResults,&
                                        error_flag)
    !  #[
    TYPE(L2BC_SPH_type), intent(in)  :: L2BC_SPH               ! input
    integer(IntAul),     intent(out) :: NumRayleighWindResults ! output
    integer,             intent(out) :: error_flag             ! output

    error_flag = no_error
    call GetIntAul(L2BC_SPH%NumRayleighWindResults,NumRayleighWindResults,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Get_NumRayleighWindResults
    !  #]
  subroutine Get_NumMieProfiles(L2BC_SPH,NumMieProfiles,error_flag)
    !  #[
    TYPE(L2BC_SPH_type), intent(in)  :: L2BC_SPH       ! input
    integer(IntAus),     intent(out) :: NumMieProfiles ! output
    integer,             intent(out) :: error_flag     ! output

    error_flag = no_error
    call GetIntAus(L2BC_SPH%NumMieProfiles,NumMieProfiles,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Get_NumMieProfiles
    !  #]
  subroutine Get_NumRayleighProfiles(L2BC_SPH,NumRayleighProfiles,error_flag)
    !  #[
    TYPE(L2BC_SPH_type), intent(in)  :: L2BC_SPH            ! input
    integer(IntAus),     intent(out) :: NumRayleighProfiles ! output
    integer,             intent(out) :: error_flag          ! output

    error_flag = no_error
    call GetIntAus(L2BC_SPH%NumRayleighProfiles,NumRayleighProfiles,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Get_NumRayleighProfiles
    !  #]
  subroutine Get_NumAMDprofiles(L2BC_SPH,NumAMDprofiles,error_flag)
    !  #[
    TYPE(L2BC_SPH_type), intent(in)  :: L2BC_SPH       ! input
    integer(IntAus),     intent(out) :: NumAMDprofiles ! output
    integer,             intent(out) :: error_flag     ! output

    error_flag = no_error
    call GetIntAus(L2BC_SPH%NumAMDprofiles,NumAMDprofiles,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Get_NumAMDprofiles
    !  #]
  !---------------------------------
end module L2BC_SPH
