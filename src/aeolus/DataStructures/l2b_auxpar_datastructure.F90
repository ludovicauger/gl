module L2B_AuxPar_DataStructure
  !  #[ Description
  ! a module to define the L2B AuxPar GADS datastructure
  ! used by the L2B processor
  !
  ! created: 05-04-2006, by: J. de Kloe
  !
  ! Modifications
  ! 10-Apr-2006 J.de Kloe  implemented WVM_Params reading
  ! 24-Apr-2006 J. de Kloe fully implemented now
  ! 03-May-2006 D. Tan     Remove Mie_Core_Use_Threshold 
  !                        (cf SNR_Threshold).
  ! 01-Nov-2006 J. de Kloe added AMD_Matchup_Params_type
  ! 03-Nov-2006 P. Poli    upgrade to L1BP v1.04
  ! 05-Mar-2007 J. de Kloe added Rangebin_Mismatch_Tolerance and
  !                        implemented CLM_Matchup_Params handling
  ! 07-Aug-2007 D. Tan     Fix SPR#20 (extra underscores)
  ! 11-Dec-2007 D. Tan     Comment out check_length_xml_item twice
  ! 17-Dec-2007 J. de Kloe implemented unit checking for Mie Core pars
  ! 16-Jan-2008 J. de Kloe phase out integer kind i_ 
  ! 03-Jul-2008 J. de Kloe added ZWC_Params_Type
  ! 17-Jul-2008 J. de Kloe added a pair of REALACC commands in the
  !                        ZWC_Params ascii write routine
  ! 01-Oct-2008 J. de Kloe make a few string truncations 
  !                        explicit to avoid warnings with gfortran
  ! 28-Nov-2008 J. de Kloe added Scat_Ratio_One_If_No_Mie choice 
  !                        for the Scat_Ratio_Method
  ! 05-Jan-2010 J. de Kloe added Ignore_Mie_Meas_Invalid_Switch and
  !                        Ignore_Rayl_Meas_Invalid_Switch to the 
  !                        datastructure
  ! 05-Jan-2010 J. de Kloe moved the Get*from_xml_tree subroutines to 
  !                        the ee_cfi_datatypes module
  ! 11-Jan-2010 J. de Kloe implement method Scat_Ratio_from_L1B_refined
  ! 19-Jan-2010 J. de Kloe implement additional switches and screening pars
  ! 23-Mar-2010 J. de Kloe various format and unit changes
  ! 30-Jun-2010 J. de Kloe added Copy_L1B_Mie_Core_Algorithm_Params 
  !                        and Maximum_Altitude_for_Assuming_Rho_1
  ! 09-Jul-2010 J. de Kloe renamed Maximum_Altitude_for_Assuming_Rho_1
  !                        to Minimum_Altitude_for_Assuming_Rho_1
  ! 12-Jul-2010 J. de Kloe added error handlers on some write statements
  ! 24-Mar-2011 J. de Kloe phase out use of verbosity module
  ! 22-Sep-2011 J. de Kloe added BRC_Grouping_Params
  ! 22-Sep-2011 J. de Kloe remove warmup_pulse_min_height switch
  ! 05-Jan-2012 J. de Kloe small reorder of constant parameters
  ! 15-Aug-2013 M. Rennie  Add new option for Mie error quantifier
  ! 10-Feb-2014 J. de Kloe adapt case statements to F90 standard
  ! 02-Jul-2015 J. de Kloe add Max_Analysis_Time_Diff parameter
  ! 19-Nov-2015 J. de Kloe update PrintProfile calls   
  ! 09-Dec-2015 J. de Kloe added Dont_Use methods
  ! 11-Dec-2015 J. de Kloe make explicit that L1B scat_ratio is from Mie channel
  ! 17-Mar-2016 J. de Kloe add new rayleigh height ass. methods
  ! 18-Mar-2016 J. de Kloe add new parameters for the optical properties
  !                        algorithm (k_power, FP_Xtalk_factor)
  ! 21-Mar-2016 J. de Kloe add new constant Class_Layer_Detected
  ! 02-Jun-2016 J. de Kloe define separate threshold profiles for Mie/Rayl.
  ! 27-Sep-2016 M. Rennie  New set of parameters under RBC_Algorithm_Params
  ! 04-Oct-2016 M. Rennie  New set of parameters: RDB_Params
  ! 05-Oct-2016 M. Rennie  Add units for new RBC_Algorithm_Params
  ! 14-Dec-2016 J. de Kloe Add 2 new switches:
  !                        flag_clear_Mie_results_invalid
  !                        flag_cloud_Rayl_results_invalid
  ! 09-Mar-2017 J. de Kloe Add 5 new Opt. Properties parameters
  ! 31-Jul-2017 J. de Kloe Add 2 new Opt. Properties parameters
  ! 07-Aug-2017 J. de Kloe add a second set of Mie_Core_Algorithm_Params
  !                        for the internal reference pulse fitting
  !
  !  #]
  !  #[ modules used
  USE FixedHeader, only: &
       FH_type, Init_FH, Fill_FH_items, AsciiWrite_FH,&
       FH_maxlen_file_description => maxlen_file_description,&
       FH_maxlen_notes            => maxlen_notes,&
       FH_maxlen_mission          => maxlen_mission,&
       FH_maxlen_file_class       => maxlen_file_class,&
       FH_maxlen_file_version     => maxlen_file_version,&
       FH_maxlen_system           => maxlen_system,&
       FH_maxlen_creator          => maxlen_creator,&
       FH_maxlen_creator_version  => maxlen_creator_version

  USE MainProductHeader, only: &
       MPH_type, Init_MPH, Fill_MPH_items, AsciiWrite_MPH, &
       MPH_maxlen_ref_doc      => maxlen_ref_doc, &
       MPH_maxlen_software_ver => maxlen_software_ver,&
       MPH_maxlen_proc_center  => maxlen_proc_center

  USE L2B_AuxPar_SPH, only: L2B_AuxPar_SPH_type, AsciiWrite_L2B_AuxPar_SPH,&
                            Delete_L2B_AuxPar_SPH
  USE EE_CFI_Datatypes, only: &
       IntAuc, missing_indicator_IntAuc, SetIntAuc_or_Missing, maxlen_IntAuc,&
       IntAs,  missing_indicator_IntAs,  SetIntAs_or_Missing,  maxlen_IntAs, &
       IntAus, missing_indicator_IntAus, SetIntAus_or_Missing, maxlen_IntAus,&
       IntAl,  missing_indicator_IntAl,  SetIntAl_or_missing,  maxlen_IntAl, &
       IntAul, missing_indicator_IntAul, SetIntAul_or_missing, maxlen_IntAul,&
       FAdoxy, missing_indicator_FAdoxy, SetFAdoFull_or_Missing, SetBoolXML, &
       GetIntAs, GetIntAus, GetIntAl, GetIntAul, GetFAdoxy, GetBoolXML, &
       maxlen_BoolXML, maxlen_FAdoxy_full, maxlen_IntAuc, &
       GetBoolean_from_xml_tree, GetIntAs_from_xml_tree, &
       GetIntAus_from_xml_tree, GetIntAl_from_xml_tree, &
       GetIntAul_from_xml_tree, GetFAdoxy_from_xml_tree, &
       GetIntAuc_from_xml_tree, &
       Check_Unit_from_xml_tree
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE numerics, only: r8_
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
                          error_writing_file, error_reading_file
  USE LunManager, only: fileunit_stdout
  USE XML_module, only: max_str_len, check_length_xml_item, xml_node_type, &
                        xml_node_get_string, &
                        check_length_xml_item, xml_tree_read_string_attribute
  USE StringTools, only: to_lowercase
  USE ProfileInterpolate, only: profile_type, init_profile, &
                                interp_type_linear, extrap_type_linear
  !                              PrintProfile
  !  #]
  !  #[ Parameter and data type definitions
  implicit none
  !  #[ FH_Default_Fields
  TYPE FH_Default_Fields_Type
     character(len=FH_maxlen_file_description) :: File_Description
     character(len=FH_maxlen_notes)            :: Notes
     character(len=FH_maxlen_mission)          :: Mission
     !character(len=maxlen_mission_id)         :: Mission_Id
     ! this item is unused for now. It defines the 1st 2 characters
     ! for our EE-files ('AE'), but there is no field in the FH to
     ! store this, and this 'AE' is hardcoded anyway in the function
     ! Create_EE_CFI_Filename in the fixedheader module, so we don't
     ! need it.
     character(len=FH_maxlen_file_class)       :: File_Class
     character(len=FH_maxlen_file_version)     :: File_Version
     character(len=FH_maxlen_system)           :: System
     character(len=FH_maxlen_creator)          :: Creator
     character(len=FH_maxlen_creator_version)  :: Creator_Version
  END TYPE FH_Default_Fields_Type
  !  #]
  !  #[ MPH_Default_Fields
  TYPE MPH_Default_Fields_Type
     character(len=MPH_maxlen_ref_doc)      :: Ref_Doc
     character(len=MPH_maxlen_software_ver) :: Software_Ver
     character(len=MPH_maxlen_proc_center)  :: Proc_Center
  END TYPE MPH_Default_Fields_Type
  !  #]
  !  #[ WVM Params and subtypes

  TYPE BRC_Grouping_Params_type
     integer(IntAuc) :: grouping_method
     ! note:  -1 signals missing for the next 6 fields
     real(FAdoxy)    :: max_vert_rangebin_misalignm_mie ! [m]
     real(FAdoxy)    :: max_vert_rangebin_misalignm_ray ! [m]
     real(FAdoxy)    :: max_horiz_acc_length_mie        ! [km]
     real(FAdoxy)    :: max_horiz_acc_length_rayleigh   ! [km]
     real(FAdoxy)    :: max_all_gap_between_mie_meas    ! [km]
     real(FAdoxy)    :: max_all_gap_between_rayl_meas   ! [km]
     ! this one signals for combine_BRCs grouping, how many
     ! BRCs are to be combined in a single group
     integer(IntAul) :: num_BRCs_to_merge
  END type BRC_Grouping_Params_type

  ! possible grouping methods:
  integer(IntAuc), parameter :: grouping_method_undefined = 0
  integer(IntAuc), parameter :: grouping_method_classic   = 1
  integer(IntAuc), parameter :: grouping_method_advanced  = 2
  integer(IntAuc), parameter :: grouping_method_combine_BRCs = 3
  
  character(len=*), parameter :: unit_vert_misalignment = "m"
  character(len=*), parameter :: unit_hor_misalignment  = "km"

  TYPE Threshold_Type
     real(FAdoxy) :: Threshold_Value ! [none] or [m-1]
     real(FAdoxy) :: Altitude ! [km]
  END TYPE Threshold_Type

  !character(len=*), parameter :: unit_Thresh_Value_Backsc_Ratio = "none"
  character(len=*), parameter :: unit_Thresh_Value_Extinction   = "m-1"
  character(len=*), parameter :: unit_Altitude                  = "km"

  TYPE Classification_Params_type
     integer(IntAuc) :: Classification_Type_Mie
     integer(IntAuc) :: Classification_Type_Rayleigh
     TYPE(Threshold_Type), dimension(:), pointer :: Threshold_SR_Mie
     TYPE(Threshold_Type), dimension(:), pointer :: Threshold_SR_Rayl
     TYPE(Threshold_Type), dimension(:), pointer :: Threshold_Ext_Mie
     TYPE(Threshold_Type), dimension(:), pointer :: Threshold_Ext_Rayl
  END TYPE Classification_Params_type

  ! allowed enum values for Classification_Type_Mie/Rayleigh
  ! NOTE: these are also defined in the module DataStructures/L2B_Proc_Settings
  !       but should be moved here, if/once we phase out the commandline 
  !       switches
                                               
  integer(IntAuc), parameter :: Class_undefined         = 0
  ! used for initialisation only
  integer(IntAuc), parameter :: Class_No_Clouds         = 1
  ! dont actually do classification, just assume clear sky 
  integer(IntAuc), parameter :: Class_Copy_E2S_Input    = 2
  ! copy the input that was used for the E2S
  integer(IntAuc), parameter :: Class_Ext_Threshold     = 3  
  ! set a threshold on extinction derived from Rayleigh
  integer(IntAuc), parameter :: Class_Cal_Mie_Threshold = 4
  ! calibrate Mie using extinction and set a threshold on it
  integer(IntAuc), parameter :: Class_Rayleigh_Slope    = 5
  ! use a threshold on the slope of the Rayleigh profile
  integer(IntAuc), parameter :: Class_Mie_Slope         = 6
  ! use a threshold on the slope of the Mie profile
  integer(IntAuc), parameter :: Class_Backscat_Ratio    = 7
  ! set a threshold on the backscatter ratio
  integer(IntAuc), parameter :: Class_Adjacent_Mie_Backscatter  = 8
  integer(IntAuc), parameter :: Class_Adjacent_Rayl_Backscatter = 9
  ! set a threshold on transmission
  integer(IntAuc), parameter :: Class_Tau               = 10
  ! trust the new Optical Properties algorithm if it finds a
  ! cloud/aerosol layer
  integer(IntAuc), parameter :: Class_Layer_Detected    = 11
  ! two possible other types (see email David Tan 11-11-2005)
  ! without need for an extinction value
  ! ==>using the ratio (and not the difference) of backscatter in 
  !    adjacent height bins.     

  TYPE Optical_Properties_Params_type
     integer(IntAuc) :: ScatRatio_Method
     integer(IntAuc) :: ScatRatio_Method2
     integer(IntAuc) :: PartExt_Method
     integer(IntAuc) :: MolExt_Method
     real(FAdoxy)    :: Min_Altitude_for_Assuming_Rho_1 ! [km]
     real(FAdoxy)    :: k_power
     real(FAdoxy)    :: FP_Xtalk_factor
     integer(IntAuc) :: window_width_x ! median filter settings
     integer(IntAuc) :: window_width_y ! in routine Feature_Detect_2D
     logical         :: calibr_from_auxcal
     logical         :: xtalk_from_auxcal
     logical         :: Apply_Median_Filter
     logical         :: Apply_2D_Feature_Finder
     real(FAdoxy)    :: FP_On_Upper_Bin_Std_Threshold
  END TYPE Optical_Properties_Params_type

  ! allowed enum values for ScatRatio_Method and ScatRatio_Method2
  ! missing_indicator, used for initialisation
  integer(IntAuc), parameter :: Scat_Ratio_Undefined        = 0
  ! get the value from the L1B input file (available for Mie rangebins only)
  integer(IntAuc), parameter :: Scat_Ratio_from_L1B_Mie     = 1
  ! get the value from the L1B input file (available for Mie rangebins only)
  ! use refined scattering_ratio if available, if not use 
  ! normal scattering_ratio (if available)
  integer(IntAuc), parameter :: Scat_Ratio_from_L1B_Mie_refined = 2
  ! calc. the value by comparing Mie and Rayleigh US
  integer(IntAuc), parameter :: Scat_Ratio_from_MieRayl     = 3
  ! calc. the value by assuming a backscatter to extinction ratio for aerosols
  integer(IntAuc), parameter :: Scat_Ratio_from_RaylOnly    = 4
  ! assume 1 if we have no Mie rangebin for this Rayleigh rangebin
  integer(IntAuc), parameter :: Scat_Ratio_One_If_No_Mie    = 5
  ! dont use the fall-back option
  integer(IntAuc), parameter :: Scat_Ratio_Dont_Use         = 99
  
  ! posible sources for extinction by particles
  integer(IntAuc), parameter :: PartExt_Method_Undefined   = 0
  integer(IntAuc), parameter :: PartExt_Method_Old         = 1
  integer(IntAuc), parameter :: PartExt_Method_Iterative   = 2
  integer(IntAuc), parameter :: PartExt_Method_Dont_Use    = 3

  ! posible sources for extinction by molecules (and also backscatter
  ! which only has the added factor 8*pi/3)
  integer(IntAuc), parameter :: MolExt_Method_Undefined    = 0
  integer(IntAuc), parameter :: MolExt_Method_Parametrised = 1
  integer(IntAuc), parameter :: MolExt_Method_Proper       = 2
  integer(IntAuc), parameter :: MolExt_Method_Dont_Use     = 3

  TYPE Error_Quantifier_Params_type
     integer(IntAuc) :: ErrorQuantMethod_Mie
     integer(IntAuc) :: ErrorQuantMethod_Rayleigh
  END TYPE Error_Quantifier_Params_type

  ! allowed enum values for ErrorQuantMethod_Mie
  ! NOTE: these are also defined in the module DataStructures/L2B_Proc_Settings
  !       but should be removed there, if/once we phase out the commandline 
  !       switches
  integer(IntAuc), parameter :: ErrorQuantMethod_Mie_undefined  = 0
  integer(IntAuc), parameter :: ErrorQuantMethod_Mie_1Bweighted = 1
  integer(IntAuc), parameter :: ErrorQuantMethod_Mie_core_sens  = 2
  integer(IntAuc), parameter :: ErrorQuantMethod_Mie_core_sens2 = 3
  !                             1234567890123456789012345678901

  ! allowed enum values for ErrorQuantMethod_Rayleigh
  integer(IntAuc), parameter :: ErrorQuantMethod_Ray_undefined  = 0
  integer(IntAuc), parameter :: ErrorQuantMethod_Ray_1Bweighted = 1
  integer(IntAuc), parameter :: ErrorQuantMethod_Ray_iliad_sens = 2

  integer, parameter :: WVM_maxlen_File_Type      = 49 !??? is this correct
  integer, parameter :: WVM_maxlen_Sph_Descriptor = 59 !??? is this correct

  TYPE Mie_PCD_Params_type
     real(FAdoxy)    :: Alpha_Correction
     integer(IntAs)  :: Summation_Index
  END TYPE Mie_PCD_Params_type

  TYPE Mie_Core_Algorithm_Params_type
     real(FAdoxy)    :: SNR_Threshold ! [dB] ! no longer used at L2BP stage !
     ! the processor will process all data now, and report a flag if 
     ! the SNR is below the threshold profile defined in Mie_Algorithm_Params
     real(FAdoxy)    :: Start_FWHM
     real(FAdoxy)    :: Residual_Error_Threshold
     integer(IntAs)  :: Max_Iterations_Lorentz_Fit
     real(FAdoxy)    :: FWHM_Upper_Threshold
     real(FAdoxy)    :: FWHM_Lower_Threshold
     real(FAdoxy)    :: Peak_Height_Upper_Threshold
     real(FAdoxy)    :: Peak_Height_Lower_Threshold
     real(FAdoxy)    :: Peak_Location_Threshold
     real(FAdoxy)    :: Nonlinear_Optimization_Thresh
     integer(IntAs)  :: Max_Iter_Nonlinear_Optimization
     !                  1234567890123456789012345678901
     integer(IntAs)  :: Num_Spectral_Sub_Samples
  END TYPE Mie_Core_Algorithm_Params_type

  ! unit definitions are used in 2 places, to check the xml file
  ! when reading it, and to print in the AsciiWrite routines.
  ! So it is probably a good idea to specify them in a single
  ! place like this, to ensure consistency through the code.
! character(len=*), parameter :: unit_SNR_Threshold = "dB" ! currently not used
  character(len=*), parameter :: unit_Start_FWHM                = "ACCD pixel"
  character(len=*), parameter :: unit_Residual_Error_Threshold  = "A.U."
  character(len=*), parameter :: unit_Upper_Threshold           = "ACCD pixel"
  character(len=*), parameter :: unit_Lower_Threshold           = "ACCD pixel"
  character(len=*), parameter :: unit_Peak_Height_Upper_Thresh  = "ACCD counts"
  character(len=*), parameter :: unit_Peak_Height_Lower_Thresh  = "ACCD counts"
  character(len=*), parameter :: unit_Peak_Location_Threshold   = "ACCD pixel"
  character(len=*), parameter :: unit_Nonlinear_Opt_Threshold   = "A.U."
  character(len=*), parameter :: unit_MaxIter_Nonlin_Opt_Thresh = "A.U."
  character(len=*), parameter :: unit_Num_Spectral_Sub_Samples  = "A.U."

  TYPE Corrupt_Data_Detect_Params_type
     integer(IntAus) :: Max_Signal_Derivative      ! [PixelLevel]
     integer(IntAus) :: Pixel_Saturation_Threshold ! [PixelLevel]
  END TYPE Corrupt_Data_Detect_Params_type

  character(len=*), parameter :: unit_Max_Signal_Derivative   = "PixelLevel"
  character(len=*), parameter :: unit_Pixel_Saturation_Thresh = "PixelLevel"

  TYPE Common_Processing_Params_type
     TYPE(Mie_PCD_Params_type)             :: Mie_PCD_Params
     TYPE(Mie_Core_Algorithm_Params_type)  :: Mie_Core_Algorithm_Params
     TYPE(Mie_Core_Algorithm_Params_type)  :: Mie_Core_Algorithm_Params_rp
     TYPE(Corrupt_Data_Detect_Params_type) :: Corrupt_Data_Detection_Params
     !    1234567890123456789012345678901
  END TYPE Common_Processing_Params_type

  TYPE SNR_Threshold_type
     real(FAdoxy)    :: Threshold_Value
     real(FAdoxy)    :: Altitude_Low     ! in [km]
     real(FAdoxy)    :: Altitude_High    ! in [km]
     integer(IntAuc) :: Altitude_Reference
  END TYPE SNR_Threshold_type

  ! this one is already defined above, just below Threshold_Type
  !character(len=*), parameter :: unit_Altitude = "km"

  ! allow enum values for Altitude_Reference
  integer(IntAuc), parameter :: Altitude_Reference_undefined = 0
  integer(IntAuc), parameter :: Altitude_Reference_DEM       = 1
  integer(IntAuc), parameter :: Altitude_Reference_Geoid     = 2

  TYPE Mie_Algorithm_Params_type
     !                  1234567890123456789012345678901
     logical         :: Copy_L1B_Mie_Core_Algo_Params
     logical         :: Copy_MieCoreAlgParams_to_IntRef
     integer(IntAuc) :: Mie_Height_Assignment_Method
     real(FAdoxy)    :: Mie_Height_Weight_Upper
     logical         :: Skip_Mie_Non_Linearity_Corr
     logical         :: Extrapolate_Mie_CalibrationData
     logical         :: Use_Ref_Pulse_Zero_Freq
     logical         :: Use_Meas_Zero_Freq
     real(FAdoxy)    :: Offset_Subtr_Col20_Weight
     type(SNR_Threshold_type), dimension(:), pointer :: SNR_Threshold
     logical         :: flag_clear_Mie_results_invalid
  END TYPE Mie_Algorithm_Params_type

  ! possible values for Mie_Height_Assignment_Method
  !                             1234567890123456789012345678901
  integer(IntAuc), parameter :: Mie_HghtAss_Meth_Undefined      = 0
  integer(IntAuc), parameter :: Mie_HghtAss_Meth_UseFixedWeight = 1

  TYPE RBC_Algorithm_Params_type
     !                  1234567890123456789012345678901
     integer(IntAuc) :: Rayleigh_Height_Assignm_Method
     real(FAdoxy)    :: Rayleigh_Height_Weight_Upper
     logical         :: Do_Mie_Decontamination
     logical         :: flag_cloud_Rayl_results_invalid
     
     ! some thresholds
     real(FAdoxy)    :: LOS_min        ! in [m/s]
     real(FAdoxy)    :: LOS_max        ! in [m/s]
     real(FAdoxy)    :: LOS_ref_min    ! in [m/s]
     real(FAdoxy)    :: LOS_ref_max    ! in [m/s]
     real(FAdoxy)    :: dLOSdR_min     ! in [m/s]
     real(FAdoxy)    :: dLOSdR_max     ! in [m/s]
     real(FAdoxy)    :: dLOSdT_min     ! in [m/sK]
     real(FAdoxy)    :: dLOSdT_max     ! in [m/sK]     
     real(FAdoxy)    :: dLOSdP_min     ! in [m/shPa]
     real(FAdoxy)    :: dLOSdP_max     ! in [m/shPa]
     real(FAdoxy)    :: dLOSdrho_min   ! in [m/s]
     real(FAdoxy)    :: dLOSdrho_max   ! in [m/s]

  END TYPE RBC_Algorithm_Params_type

  character(len=*), parameter :: unit_LOS     = "m/s"
  character(len=*), parameter :: unit_dLOS_dT = "m/sK"
  character(len=*), parameter :: unit_dLOS_dP = "m/shPa"

  ! possible values for Rayleigh_Height_Assignm_Method
  !                             1234567890123456789012345678901
  integer(IntAuc), parameter :: Rayl_HghtAssMeth_Undefined      = 0
  integer(IntAuc), parameter :: Rayl_HghtAssMeth_UseFixedWeight = 1
  ! the next 2 methods are based on the article:
  ! "The performance of Aeolus in heterogeneous atmospheric conditions"
  ! by" X.J. Sun et al, Atmos. Meas. Tech., 7, 2695-2717, 2014
  ! (et al. includes G. J. Marseille)
  ! and assume no particles are present
  integer(IntAuc), parameter :: Rayl_HghtAssMeth_Calc_From_P_T  = 2
  integer(IntAuc), parameter :: Rayl_HghtAssMeth_Climatological = 3

  TYPE AMD_Matchup_Params_type
     integer(IntAuc) :: Matchup_Method
     integer(IntAul) :: Max_Allowed_Time_Diff ! in [s]
     integer(IntAul) :: Max_Allowed_Distance  ! in [km]
     integer(IntAul) :: Max_Analysis_Time_Diff ! in [s] ! not used if zero
  END TYPE AMD_Matchup_Params_type

  character(len=*), parameter :: unit_Coll_Dist_Thresh = "km"
  character(len=*), parameter :: unit_Coll_Time_Diff   = "s"
  character(len=*), parameter :: unit_An_Time_Diff     = "s"

  ! allowed enum values for Matchup_Method
  integer(IntAuc), parameter :: Matchup_Method_undefined  = 0
  integer(IntAuc), parameter :: Matchup_Dummy             = 1
  integer(IntAuc), parameter :: Matchup_Nearest_Neighbour = 2

  TYPE CLM_Matchup_Params_type
     integer(IntAuc) :: Matchup_Method
  END TYPE CLM_Matchup_Params_type

  ! allowed enum values for Matchup_Method are defined above
  ! and are identical to the ones for AMD_Matchup_Params_type

  ! parameters related to the handling of the zero wind correction
  TYPE ZWC_Params_Type
     !                     1234567890123456789012345678901
     ! if these are true, the values from the L1B product file
     ! will be used, if they are false, the numbers specified
     ! below are used.
     integer(IntAuc)    :: ZWC_scheme_Mie         ! switch
     integer(IntAuc)    :: ZWC_scheme_Rayleigh    ! switch
     ! needed for Mie processing
     real(FAdoxy)       :: mie_ground_corr_weighting       ! factor
     real(FAdoxy)       :: mie_HBE_ground_corr_weighting   ! factor
     ! needed for Rayleigh processing
     real(FAdoxy)       :: rayleigh_ground_corr_weighting  ! factor
     real(FAdoxy)       :: rayl_HBE_ground_corr_weighting  ! factor
     real(FAdoxy)       :: mie_rayl_ground_corr_weighting  ! factor
     real(FAdoxy)       :: mie_rayl_HBE_ground_corr_wghtng ! factor
     real(FAdoxy)       :: mie_rayl_ground_corr_offset     ! [m/s]
  END TYPE ZWC_Params_Type

  ! parameters related to the handling of the range dependent bias correction
  TYPE RDB_Params_Type
     !                     1234567890123456789012345678901
     ! Switches to control whether the RDB correction is done
     ! one for each channel
     logical            :: Do_Mie_RDB_corr
     logical            :: Do_Rayleigh_RDB_corr
  END TYPE RDB_Params_Type

  character(len=*), parameter :: unit_ground_correction = "m/s"

  ! possible values for the ZWC_scheme_* switches are:

  ! for initialising only
  integer(IntAuc), parameter :: ZWC_scheme_undefined = -1
  ! apply the Mie/Rayleigh_Channel_Total_Zero_Wind_Correction
  ! numbers as reported in the L1B product (GWD ADS)
  integer(IntAuc), parameter :: ZWC_scheme_use_total_L1B_corr = 1
  ! use the weighting factors as reported in the L1B product (GWD ADS)
  ! to calculate the corrections (should yield the same result as the
  ! previous scheme)
  integer(IntAuc), parameter :: ZWC_scheme_copy_L1B_settings = 2
  ! use the weighting parameters defined in the L2B Aux Par file
  ! to calculate the corrections
  integer(IntAuc), parameter :: ZWC_scheme_use_L2B_settings = 3

  TYPE WVM_Params_Type
     character(len=WVM_maxlen_File_Type)      :: File_Type
     ! shouldn't the next item be in a Sph_Default_Fields section ???
     character(len=WVM_maxlen_Sph_Descriptor) :: Sph_Descriptor
     real(FAdoxy)       :: Rangebin_Mismatch_Tolerance ! [m]
     logical            :: Line_of_Sight_Wind_Flag
     integer(IntAs)     :: N_Obs_Mie_Max
     integer(IntAs)     :: N_Obs_Rayleigh_Max
     TYPE(BRC_Grouping_Params_type)       :: brc_grouping_params
     TYPE(Classification_Params_type)     :: Classification_Params
     TYPE(Optical_Properties_Params_type) :: Optical_Properties_Params
     TYPE(Error_Quantifier_Params_type)   :: Error_Quantifier_Params
     TYPE(Common_Processing_Params_type)  :: Common_Processing_Params
     TYPE(Mie_Algorithm_Params_type)      :: Mie_Algorithm_Params
     TYPE(RBC_Algorithm_Params_type)      :: RBC_Algorithm_Params
     TYPE(AMD_Matchup_Params_type)        :: AMD_Matchup_Params
     TYPE(CLM_Matchup_Params_type)        :: CLM_Matchup_Params
     TYPE(ZWC_Params_Type)                :: ZWC_Params
     TYPE(RDB_Params_Type)                :: RDB_Params
  END TYPE WVM_Params_Type

  character(len=*), parameter :: unit_Rangebin_Mismatch_Toler = "m"

  !  #]
  !  #[ Screening_Params and subtypes

     !<L1B_Geolocation_Screening_Params>
  TYPE L1B_GeolocScreening_Params_type
     real(FAdoxy)   :: Latitude_Min              ! [degrees]
     real(FAdoxy)   :: Latitude_Max              ! [degrees]
     real(FAdoxy)   :: Longitude_Min             ! [degrees]
     real(FAdoxy)   :: Longitude_Max             ! [degrees]
     real(FAdoxy)   :: Altitude_Min              ! [km]
     real(FAdoxy)   :: Altitude_Max              ! [km]
     real(FAdoxy)   :: Altitude_DEM_Min          ! [km]
     real(FAdoxy)   :: Altitude_DEM_Max          ! [km]
     real(FAdoxy)   :: Geoid_Separation_Min      ! [km]
     real(FAdoxy)   :: Geoid_Separation_Max      ! [km]
     real(FAdoxy)   :: Topocentric_Elevation_Min ! [degrees]
     real(FAdoxy)   :: Topocentric_Elevation_Max ! [degrees]
     real(FAdoxy)   :: Topocentric_Azimuth_Min   ! [degrees]
     real(FAdoxy)   :: Topocentric_Azimuth_Max   ! [degrees]
     real(FAdoxy)   :: AOCS_LOS_Velocity_Min     ! [m/s]
     real(FAdoxy)   :: AOCS_LOS_Velocity_Max     ! [m/s]
  END TYPE L1B_GeolocScreening_Params_type

  character(len=*), parameter :: unit_Latitude  = "degrees"
  character(len=*), parameter :: unit_Longitude = "degrees"
  !character(len=*), parameter :: unit_Altitude  = "km"
  ! already defined below Threshold_Type above
  character(len=*), parameter :: unit_Geoid_Separation      = "km"
  character(len=*), parameter :: unit_Topocentric_Elevation = "degrees"
  character(len=*), parameter :: unit_Topocentric_Azimuth   = "degrees"
  character(len=*), parameter :: unit_AOCS_LOS_Velocity     = "m/s"

  TYPE L1B_Obs_Scr_Params_type
     !                 1234567890123456789012345678901
     integer(IntAl) :: L1B_Laser_Freq_Unlocked_Thresh
     integer(IntAl) :: L1B_Ref_Pulses_Unlocked_Thresh
     real(FAdoxy)   :: L1B_Laser_Freq_Offset_Thresh    ! [GHz]
     real(FAdoxy)   :: L1B_Laser_UV_Energy_Thresh      ! [mJ]
     real(FAdoxy)   :: L1B_Laser_Freq_Offs_StdevThresh ! [GHz]
     real(FAdoxy)   :: L1B_Laser_UV_Energy_StdevThresh ! [mJ]
     real(FAdoxy)   :: L1B_Mie_Mean_Emit_Freq_Min      ! [GHz]
     real(FAdoxy)   :: L1B_Mie_Mean_Emit_Freq_Max      ! [GHz]
     real(FAdoxy)   :: L1B_Mie_Emit_Freq_Stdev_Thresh  ! [GHz] 
     real(FAdoxy)   :: L1B_Rayleigh_Mean_Emit_Freq_Min ! [GHz]
     real(FAdoxy)   :: L1B_Rayleigh_Mean_Emit_Freq_Max ! [GHz]
     real(FAdoxy)   :: L1B_RayleighEmitFreqStdevThresh ! [GHz]
     integer(IntAl) :: L1B_Sat_Not_on_Target_Thresh
     integer(IntAl) :: L1B_Mie_Corrupt_Thresh
     integer(IntAl) :: L1B_Rayleigh_Corrupt_Thresh
     integer(IntAl) :: L1B_Mie_Ref_PulsesCorruptThresh
     integer(IntAl) :: L1B_Rayl_RefPulsesCorruptThresh
     integer(IntAl) :: L1B_Mie_Invalid_Meas_Thresh
     integer(IntAl) :: L1B_Mie_Invalid_RefPulsesThresh
     integer(IntAl) :: L1B_Rayl_Invalid_Meas_Thresh
     integer(IntAl) :: L1B_Rayl_InvalidRefPulsesThresh
     !                 1234567890123456789012345678901
  END TYPE L1B_Obs_Scr_Params_type

  ! use a common unit for all frequency related parameters
  character(len=*), parameter :: unit_Laser_Frequency = "GHz"
  ! use a common unit for all laser UV energy related parameters
  character(len=*), parameter :: unit_Laser_UV_Energy = "mJ"

  TYPE L1B_Mie_Meas_Scr_Params_type
     !                 1234567890123456789012345678901
     integer(IntAl) :: L1B_MieMeasInvalidRefPlssThresh
     real(FAdoxy)   :: L1B_Avg_Laser_Freq_Offset_Min   ! [GHz]
     real(FAdoxy)   :: L1B_Avg_Laser_Freq_Offset_Max   ! [GHz]
     real(FAdoxy)   :: L1B_Avg_UV_Energy_Min           ! [mJ]
     real(FAdoxy)   :: L1B_Avg_UV_Energy_Max           ! [mJ]
     real(FAdoxy)   :: L1B_Laser_FreqOffsetStdevThresh ! [GHz]
     real(FAdoxy)   :: L1B_UV_Energy_Stdev_Thresh      ! [mJ]
     real(FAdoxy)   :: L1B_VelofAttUncertaintyErrorMin ! [m/s]
     real(FAdoxy)   :: L1B_VelofAttUncertaintyErrorMax ! [m/s]
     real(FAdoxy)   :: L1B_Mie_Mean_Emitted_Freq_Min   ! [GHz]
     real(FAdoxy)   :: L1B_Mie_Mean_Emitted_Freq_Max   ! [GHz]
     real(FAdoxy)   :: L1B_Mie_Emitted_FreqStdevThresh ! [GHz]
     real(FAdoxy)   :: L1B_Meas_Ref_Pulse_FWHM_Min     ! [PixelIndex]
     real(FAdoxy)   :: L1B_Meas_Ref_Pulse_FWHM_Max     ! [PixelIndex]
     real(FAdoxy)   :: L1B_Scattering_Ratio_Min
     real(FAdoxy)   :: L1B_Scattering_Ratio_Max
     real(FAdoxy)   :: L1B_Mie_SNR_Thresh
     real(FAdoxy)   :: Mie_Ground_Bin_Thickness_Thresh ! [m]
     integer(IntAs) :: Max_Signal_Derivative           ! [PixelLevel]
     integer(IntAs) :: Pixel_Saturation_Thresh         ! [PixelLevel]
     logical        :: Ignore_Mie_Meas_Invalid_Switch
     !                 1234567890123456789012345678901
  END TYPE L1B_Mie_Meas_Scr_Params_type

  ! the next 2 are defined above, just below L1B_Obs_Scr_Params_type
  ! unit_Laser_Frequency = "GHz" 
  ! unit_Laser_UV_Energy = "mJ"

  character(len=*), parameter :: unit_Vel_of_Att_uncertainty = "m/s"
  character(len=*), parameter :: unit_bin_thickness_thresh   = "m"

  ! the next 2 are defined above, just below Corrupt_Data_Detect_Params_type
  !unit_Max_Signal_Derivative   = "PixelLevel"
  !unit_Pixel_Saturation_Thresh = "PixelLevel"

  character(len=*), parameter :: unit_response = "PixelIndex"

  TYPE L1B_Rayl_Meas_Scr_Params_type
     !                 1234567890123456789012345678901
     integer(IntAl) :: L1B_RayMeasInvalidRefPlssThresh
     real(FAdoxy)   :: L1B_Avg_Laser_Freq_Offset_Min   ! [GHz]
     real(FAdoxy)   :: L1B_Avg_Laser_Freq_Offset_Max   ! [GHz]
     real(FAdoxy)   :: L1B_Avg_UV_Energy_Min           ! [mJ]
     real(FAdoxy)   :: L1B_Avg_UV_Energy_Max           ! [mJ]
     real(FAdoxy)   :: L1B_Laser_FreqOffsetStdevThresh ! [GHz]
     real(FAdoxy)   :: L1B_UV_Energy_Stdev_Thresh      ! [mJ]
     real(FAdoxy)   :: L1B_VelOfAttUncertaintyErrorMin ! [m/s]
     real(FAdoxy)   :: L1B_VelOfAttUncertaintyErrorMax ! [m/s]
     real(FAdoxy)   :: L1B_Rayl_Mean_Emitted_Freq_Min  ! [GHz]
     real(FAdoxy)   :: L1B_Rayl_Mean_Emitted_Freq_Max  ! [GHz]
     real(FAdoxy)   :: L1B_Rayl_EmittedFreqStdevThresh ! [GHz]
     real(FAdoxy)   :: L1B_Rayleigh_SNR_Min
     real(FAdoxy)   :: L1B_Rayleigh_SNR_Max
     real(FAdoxy)   :: Rayl_Ground_Bin_ThicknessThresh ! [m]
     integer(IntAs) :: Pixel_Saturation_Thresh         ! [PixelLevel]
     logical        :: Ignore_Rayl_Meas_Invalid_Switch
     !                 1234567890123456789012345678901
  END TYPE L1B_Rayl_Meas_Scr_Params_type

  ! the next 2 are defined above, just below L1B_Obs_Scr_Params_type
  ! unit_Laser_Frequency = "GHz" 
  ! unit_Laser_UV_Energy = "mJ"

  ! the next 2 are defined above, just below L1B_Mie_Meas_Scr_Params_type
  ! unit_Vel_of_Att_uncertainty = "m/s"
  ! unit_bin_thickness_thresh   = "m"

  ! the next one is defined above, just below Corrupt_Data_Detect_Params_type
  ! unit_Pixel_Saturation_Thresh = "PixelLevel"

  TYPE Sat_Char_Data_Scr_Params_type
     real(FAdoxy) :: Tripod_Obscur_Corr_Min
     real(FAdoxy) :: Tripod_Obscur_Corr_Max
  END TYPE Sat_Char_Data_Scr_Params_type

  TYPE Mie_RespCalibDataScrParams_type
     real(FAdoxy) :: Meas_Resp_Min                  ! [PixelIndex]
     real(FAdoxy) :: Meas_Resp_Max                  ! [PixelIndex]
     real(FAdoxy) :: Meas_Err_Resp_Min              ! [PixelIndex]
     real(FAdoxy) :: Meas_Err_Resp_Max              ! [PixelIndex]
     real(FAdoxy) :: Ref_Pulse_Resp_Min             ! [PixelIndex]
     real(FAdoxy) :: Ref_Pulse_Resp_Max             ! [PixelIndex]
     real(FAdoxy) :: Ref_Pulse_Err_Resp_Min         ! [PixelIndex]
     real(FAdoxy) :: Ref_Pulse_Err_Resp_Max         ! [PixelIndex]
     real(FAdoxy) :: Ref_Pulse_Zero_Freq_Min        ! [PixelIndex]
     real(FAdoxy) :: Ref_Pulse_Zero_Freq_Max        ! [PixelIndex]
     real(FAdoxy) :: Ref_Pulse_Mean_Sensitivity_Min ! [PixelIndex/GHz]
     real(FAdoxy) :: Ref_Pulse_Mean_Sensitivity_Max ! [PixelIndex/GHz]
     real(FAdoxy) :: Meas_Zero_Freq_Min             ! [PixelIndex]
     real(FAdoxy) :: Meas_Zero_Freq_Max             ! [PixelIndex]
     real(FAdoxy) :: Meas_Mean_Sensitivity_Min      ! [PixelIndex/GHz]
     real(FAdoxy) :: Meas_Mean_Sensitivity_Max      ! [PixelIndex/GHz]
  END TYPE Mie_RespCalibDataScrParams_type

  ! this unit is defined above, just below L1B_Mie_Meas_Scr_Params_type
  !character(len=*), parameter :: unit_response = "PixelIndex"

  character(len=*), parameter :: unit_sensitivity = "PixelIndex/GHz"

  TYPE L1B_CalCharData_Scr_Params_type
     TYPE(Sat_Char_Data_Scr_Params_type)   :: Sat_Char_Data_Scr_Params
     TYPE(Mie_RespCalibDataScrParams_type) :: Mie_Resp_Calib_Data_Scr_Params
  END TYPE L1B_CalCharData_Scr_Params_type

  TYPE L1B_GWD_ADS_Scr_Params_type
     !               1234567890123456789012345678901
     real(FAdoxy) :: Zero_Wind_Corr_Min               ! [m/s]
     real(FAdoxy) :: Zero_Wind_Corr_Max               ! [m/s]
     real(FAdoxy) :: Zero_Wind_Corr_WeightFactor_Min
     real(FAdoxy) :: Zero_Wind_Corr_WeightFactor_Max
     real(FAdoxy) :: Mie_Rayl_Correction_Offset_Min   ! [m/s]
     real(FAdoxy) :: Mie_Rayl_Correction_Offset_Max   ! [m/s]
  END TYPE L1B_GWD_ADS_Scr_Params_type

  character(len=*), parameter :: unit_zero_wind_correction = "m/s"

  TYPE L1B_Screening_Params_type
     !    1234567890123456789012345678901
     TYPE(L1B_GeolocScreening_Params_type) :: L1B_GeolocScreening_Params
     TYPE(L1B_Obs_Scr_Params_type)         :: L1B_Obs_Screening_Params
     TYPE(L1B_Mie_Meas_Scr_Params_type)    :: L1B_Mie_Meas_Screening_Params
     TYPE(L1B_Rayl_Meas_Scr_Params_type)   :: L1B_Rayl_Meas_Screening_Params
     TYPE(L1B_CalCharData_Scr_Params_type) :: L1B_Cal_Char_Data_Scr_Params
     TYPE(L1B_GWD_ADS_Scr_Params_type)     :: L1B_GWD_ADS_Screening_Params
  END TYPE L1B_Screening_Params_type

  TYPE L2B_AMD_Screening_Params_type
     real(FAdoxy) :: L2B_AMD_p_min                  ! [Pa]
     real(FAdoxy) :: L2B_AMD_p_max                  ! [Pa]
     real(FAdoxy) :: L2B_AMD_T_min                  ! [K]
     real(FAdoxy) :: L2B_AMD_T_max                  ! [K]
  END TYPE L2B_AMD_Screening_Params_type

  character(len=*), parameter :: unit_L2B_AMD_p        = "Pa"
  character(len=*), parameter :: unit_L2B_AMD_T        = "K"

  TYPE Screening_Params_Type
     TYPE(L1B_Screening_Params_type)     :: L1B_Screening_Params
     TYPE(L2B_AMD_Screening_Params_type) :: L2B_AMD_Screening_Params
  END TYPE Screening_Params_Type
  !  #]
  !  #[ AuxParData / AuxPar
  TYPE L2B_AuxParData_type
     TYPE(FH_Default_Fields_Type)  :: FH_Default_Fields
     TYPE(MPH_Default_Fields_Type) :: MPH_Default_Fields
     TYPE(WVM_Params_Type)         :: WVM_Params
     TYPE(Screening_Params_Type)   :: Screening_Params
  END TYPE L2B_AuxParData_type

  TYPE L2B_AuxPar_Type
     ! default headers needed for all EE_CFI type files
     TYPE(FH_type),             pointer :: FH
     TYPE(MPH_type),            pointer :: MPH
     TYPE(L2B_AuxPar_SPH_type), pointer :: SPH
     !
     ! the attached dataset
     TYPE(L2B_AuxParData_type), pointer :: Data
  END TYPE L2B_AuxPar_Type

! REMARK: The generic FAdoxy should not be used in xml files!
!         the values for x and y should be specified !
!         This is not yet the case for most L2B_Auc_Par IODD elements
!         therefore this temporary maxlen_FAdoxy is needed

    ! temporary value
    integer, parameter :: maxlen_FAdoxy = 10

  !  #]
  !  #]
  !  #[ Module interface
  !     everything is public in this module
  !  #]
contains
  !-----------------------------------------------------
  !  #[ FH_Default_Fields
  subroutine Init_FH_Default_Fields(FH_Default_Fields)
    !  #[
    TYPE(FH_Default_Fields_type), intent(out) :: FH_Default_Fields
    
    FH_Default_Fields%File_Description(:) = ' '
    FH_Default_Fields%Notes(:)            = ' '
    FH_Default_Fields%Mission(:)          = ' '
    !FH_Default_Fields%Mission_Id(:)       = ' ' ! not used for now
    FH_Default_Fields%File_Class(:)       = ' '
    FH_Default_Fields%File_Version(:)     = ' '
    FH_Default_Fields%System(:)           = ' '
    FH_Default_Fields%Creator(:)          = ' '
    FH_Default_Fields%Creator_Version(:)  = ' '

  end subroutine Init_FH_Default_Fields
    !  #]
  subroutine AsciiWrite_FH_Default_Fields(FH_Default_Fields, fileunit, &
                                          prefix, error_flag)
    !  #[
    TYPE(FH_Default_Fields_type), intent(in)  :: FH_Default_Fields
    integer,                      intent(in)  :: fileunit
    character(len=*),             intent(in)  :: prefix
    integer,                      intent(out) :: error_flag
    
    ! local variables
    character(len=256) :: txt

    error_flag = no_error

    txt = FH_Default_Fields%File_Description
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%File_Description = "//trim(txt)

    txt = FH_Default_Fields%Notes
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Notes            = "//trim(txt)

    txt = FH_Default_Fields%Mission
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mission          = "//trim(txt)

    ! not used?
    !txt = FH_Default_Fields%Mission_Id
    !IF (len_trim(txt).eq.0) txt = "[empty]"
    !write(fileunit,"(a)",err=999) &
    !     trim(prefix)//"%Mission_Id       = "//trim(txt)

    txt = FH_Default_Fields%File_Class
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%File_Class       = "//trim(txt)

    txt = FH_Default_Fields%File_Version
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%File_Version     = "//trim(txt)

    txt = FH_Default_Fields%System
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%System           = "//trim(txt)

    txt = FH_Default_Fields%Creator
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Creator          = "//trim(txt)

    txt = FH_Default_Fields%Creator_Version
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Creator_Version  = "//trim(txt)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_FH_Default_Fields "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return
    
  end subroutine AsciiWrite_FH_Default_Fields
    !  #]
  subroutine Get_FH_Def_Flds_from_xml_tree(xml_tree, xml_path, &
                                           FH_Default_Fields, error_flag)
    !  #[
    TYPE(xml_node_type),          pointer     :: xml_tree
    character(len=*),             intent(in)  :: xml_path
    TYPE(FH_Default_Fields_type), intent(out) :: FH_Default_Fields
    integer,                      intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path
    character(len=max_str_len)  :: text

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_FH_Def_Flds_from_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the FH_Default_Fields XML elements
    !------------------------------

    path = trim(xml_path)//"/File_Description"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH_Default_Fields%File_Description = check_length_xml_item(text,path,&
         FH_maxlen_file_description,"Get_FH_Def_Flds_from_xml_tree")

    path = trim(xml_path)//"/Notes"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH_Default_Fields%Notes = check_length_xml_item(text,path,&
         FH_maxlen_notes,"Get_FH_Def_Flds_from_xml_tree")

    path = trim(xml_path)//"/Mission"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH_Default_Fields%Mission = check_length_xml_item(text,path,&
         FH_maxlen_mission,"Get_FH_Def_Flds_from_xml_tree")

    !path = trim(xml_path)//"/Mission_Id" ! not used?

    path = trim(xml_path)//"/File_Class"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
!    FH_Default_Fields%File_Class = check_length_xml_item(text,path,&
!         FH_maxlen_file_class,"Get_FH_Def_Flds_from_xml_tree")
!   Use of check_length_xml_item disabled 11/12/07 while File_Class is obsolete.
!   TODO: review.
    FH_Default_Fields%File_Class = text(1:FH_maxlen_file_class)

    path = trim(xml_path)//"/File_Version"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH_Default_Fields%File_Version = check_length_xml_item(text,path,&
         FH_maxlen_file_version,"Get_FH_Def_Flds_from_xml_tree")

    path = trim(xml_path)//"/System"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH_Default_Fields%System = check_length_xml_item(text,path,&
         FH_maxlen_system,"Get_FH_Def_Flds_from_xml_tree")

    path = trim(xml_path)//"/Creator"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH_Default_Fields%Creator = check_length_xml_item(text,path,&
         FH_maxlen_creator,"Get_FH_Def_Flds_from_xml_tree")

    path = trim(xml_path)//"/Creator_Version"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    FH_Default_Fields%Creator_Version = check_length_xml_item(text,path,&
         FH_maxlen_creator_version,"Get_FH_Def_Flds_from_xml_tree")

    return

  end subroutine Get_FH_Def_Flds_from_xml_tree
    !  #]
  !  #]
  !-----------------------------------------------------
  !  #[ MPH_Default_Fields
  subroutine Init_MPH_Default_Fields(MPH_Default_Fields)
    !  #[
    TYPE(MPH_Default_Fields_type), intent(out) :: MPH_Default_Fields
    
    MPH_Default_Fields%Ref_Doc(:)      = ' '
    MPH_Default_Fields%Software_Ver(:) = ' '
    MPH_Default_Fields%Proc_Center(:)  = ' '

  end subroutine Init_MPH_Default_Fields
    !  #]
  subroutine AsciiWrite_MPH_Default_Fields(MPH_Default_Fields, fileunit, &
                                           prefix, error_flag)
    !  #[
    TYPE(MPH_Default_Fields_type), intent(in)  :: MPH_Default_Fields
    integer,                       intent(in)  :: fileunit
    character(len=*),              intent(in)  :: prefix
    integer,                       intent(out) :: error_flag
    
    ! local variables
    character(len=256) :: txt

    error_flag = no_error

    txt = MPH_Default_Fields%Ref_Doc
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Doc      = "//trim(txt)

    txt = MPH_Default_Fields%Software_Ver
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Software_Ver = "//trim(txt)

    txt = MPH_Default_Fields%Proc_Center
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Proc_Center  = "//trim(txt)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_MPH_Default_Fields "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return
    
  end subroutine AsciiWrite_MPH_Default_Fields
    !  #]
  subroutine Get_MPH_Def_Flds_from_xml_tree(xml_tree, xml_path, &
                                            MPH_Default_Fields, error_flag)
    !  #[
    TYPE(xml_node_type),           pointer     :: xml_tree
    character(len=*),              intent(in)  :: xml_path
    TYPE(MPH_Default_Fields_type), intent(out) :: MPH_Default_Fields
    integer,                       intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path
    character(len=max_str_len)  :: text

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_MPH_Def_Flds_from_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the MPH_Default_Fields XML elements
    !------------------------------

    path = trim(xml_path)//"/Ref_Doc"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    MPH_Default_Fields%Ref_Doc = check_length_xml_item(text,path,&
         MPH_maxlen_ref_doc,"Get_MPH_Def_Flds_from_xml_tree")

    path = trim(xml_path)//"/Software_Ver"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    MPH_Default_Fields%Software_Ver = check_length_xml_item(text,path,&
         MPH_maxlen_software_ver,"Get_MPH_Def_Flds_from_xml_tree")

    path = trim(xml_path)//"/Proc_Center"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
!    MPH_Default_Fields%Proc_Center = check_length_xml_item(text,path,&
!         MPH_maxlen_proc_center,"Get_MPH_Def_Flds_from_xml_tree")
!   Use of check_length_xml_item disabled 11/12/07 while Proc_Center is obsolete.
!   TODO: review.
    MPH_Default_Fields%Proc_Center = text(1:MPH_maxlen_proc_center)

    return

  end subroutine Get_MPH_Def_Flds_from_xml_tree
    !  #]
  !  #]
  !-----------------------------------------------------
  !  #[ WVM Params
  subroutine Init_BRC_Grouping_Params(BRC_Grouping_Params)
    !  #[
    TYPE(BRC_Grouping_Params_type), intent(out) :: BRC_Grouping_Params
    
    BRC_Grouping_Params%grouping_method                 = grouping_method_undefined
    BRC_Grouping_Params%max_vert_rangebin_misalignm_mie = missing_indicator_FAdoxy
    BRC_Grouping_Params%max_vert_rangebin_misalignm_ray = missing_indicator_FAdoxy
    BRC_Grouping_Params%max_Horiz_acc_length_mie        = missing_indicator_FAdoxy
    BRC_Grouping_Params%max_Horiz_acc_length_rayleigh   = missing_indicator_FAdoxy
    BRC_Grouping_Params%max_all_gap_between_mie_meas    = missing_indicator_FAdoxy
    BRC_Grouping_Params%max_all_gap_between_rayl_meas   = missing_indicator_FAdoxy
    BRC_Grouping_Params%num_BRCs_to_merge               = missing_indicator_IntAul
    
  end subroutine Init_BRC_Grouping_Params
    !  #]
  !subroutine Delete_BRC_Grouping_Params(BRC_Grouping_Params)
    !  #[ not needed at the moment
  !  TYPE(BRC_Grouping_Params_type), intent(out) :: BRC_Grouping_Params
  !  
  !end subroutine Delete_BRC_Grouping_Params
    !  #]
  subroutine Get_BRC_Grouping_Method_Text(BRC_Grouping_Method,&
                                          BRC_Grouping_Method_Text,error_flag)
    !  #[
    integer(IntAuc),  intent(in)  :: BRC_Grouping_Method
    character(len=*), intent(out) :: BRC_Grouping_Method_Text
    integer,          intent(out) :: error_flag

    BRC_Grouping_Method_Text(:) = ' '
    error_flag    = no_error

    select case(BRC_Grouping_Method)
    case(grouping_method_undefined)
       BRC_Grouping_Method_Text = "undefined"
    case(grouping_method_classic)
       BRC_Grouping_Method_Text = "classic"
    case(grouping_method_advanced)
       BRC_Grouping_Method_Text = "advanced"
    case(grouping_method_combine_BRCs)
       BRC_Grouping_Method_Text = "combine_BRCs"
    case default
       call logmsg(log_error,"ERROR in Get_BRC_Grouping_Method_Text "//&
                   "unknown enum value for BRC_Grouping_Method")
       error_flag = error_writing_file
       return
    end select

  end subroutine Get_BRC_Grouping_Method_Text
    !  #]
  subroutine Get_BRC_Grouping_Method_Code(BRC_Grouping_Method_Text, &
                                          BRC_Grouping_Method,error_flag)
    !  #[
    character(len=*), intent(in)  :: BRC_Grouping_Method_Text
    integer(IntAuc),  intent(out) :: BRC_Grouping_Method
    integer,          intent(out) :: error_flag

    BRC_Grouping_Method = grouping_method_undefined
    error_flag = no_error

    select case(trim(BRC_Grouping_Method_Text))
    case("undefined")
       ! this should only be used for initialisation of the datastructure
       ! as missing, and should not be present in the input file!
       call logmsg(log_error,"ERROR in Get_BRC_Grouping_Method_Code: "//&
         "invalid setting for BRC_Grouping_Method: [undefined]"//&
         " this should only be used for initialisation of the "//&
         " datastructure as missing_indicator, and should not be present"//&
         " in the L2B_Aux_Par input file!")
       error_flag = error_reading_file
       return
    case("classic")
       BRC_Grouping_Method = grouping_method_classic
    case("advanced")
       BRC_Grouping_Method = grouping_method_advanced
    case("combine_BRCs")
       BRC_Grouping_Method = grouping_method_combine_BRCs
    case default
       call logmsg(log_error,"ERROR in Get_BRC_Grouping_Method_Code: "//&
            "invalid setting for BRC_Grouping_Method: ["//&
            trim(BRC_Grouping_Method_Text)//"] this grouping type is unknown")
       error_flag = error_reading_file
       return
   end select

 end subroutine Get_BRC_Grouping_Method_Code
    !  #]
  subroutine AsciiWrite_BRC_Grouping_Params(BRC_Grouping_Params,fileunit,&
                                            prefix, error_flag)
    !  #[
    TYPE(BRC_Grouping_Params_type), intent(in)  :: BRC_Grouping_Params
    integer,                        intent(in)  :: fileunit
    character(len=*),               intent(in)  :: prefix
    integer,                        intent(out) :: error_flag

    ! local variables
    character(len=256) :: txt
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=maxlen_IntAul)      :: str_IntAul

    error_flag = no_error
    call Get_BRC_Grouping_Method_Text(BRC_Grouping_Params%grouping_method,&
                                      txt,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%grouping_method                 = "//trim(txt)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(&
         BRC_Grouping_Params%max_vert_rangebin_misalignm_mie,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%max_vert_rangebin_misalignm_mie = "//&
         trim(str_FAdoxy)//&
         " ["//trim(unit_vert_misalignment)//"]"

    call SetFAdoFull_or_Missing(&
         BRC_Grouping_Params%max_vert_rangebin_misalignm_ray,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%max_vert_rangebin_misalignm_ray = "//&
         trim(str_FAdoxy)//&
         " ["//trim(unit_vert_misalignment)//"]"

    call SetFAdoFull_or_Missing(&
         BRC_Grouping_Params%max_horiz_acc_length_mie,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%max_horiz_acc_length_mie        = "//&
         trim(str_FAdoxy)//&
         " ["//trim(unit_hor_misalignment)//"]"

    call SetFAdoFull_or_Missing(&
         BRC_Grouping_Params%max_horiz_acc_length_rayleigh,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%max_horiz_acc_length_rayleigh   = "//&
         trim(str_FAdoxy)//&
         " ["//trim(unit_hor_misalignment)//"]"

    call SetFAdoFull_or_Missing(&
         BRC_Grouping_Params%max_all_gap_between_mie_meas,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%max_all_gap_between_mie_meas    = "//&
         trim(str_FAdoxy)//&
         " ["//trim(unit_hor_misalignment)//"]"

    call SetFAdoFull_or_Missing(&
         BRC_Grouping_Params%max_all_gap_between_rayl_meas,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%max_all_gap_between_rayl_meas   = "//&
         trim(str_FAdoxy)//&
         " ["//trim(unit_hor_misalignment)//"]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAul_or_Missing( &
         BRC_Grouping_Params%num_BRCs_to_merge, &
         str_IntAul, error_flag)
    if (error_flag .ne. no_error) return
    
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%num_BRCs_to_merge               = "//&
         trim(str_IntAul)
    
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_BRC_Grouping_Params "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_BRC_Grouping_Params
    !  #]
  subroutine Get_BRC_GroupParams_fr_xml_tree(xml_tree, xml_path, &
                                             BRC_Grouping_Params, error_flag)
    !  #[
    TYPE(xml_node_type),            pointer     :: xml_tree
    character(len=*),               intent(in)  :: xml_path
    TYPE(BRC_Grouping_Params_type), intent(out) :: BRC_Grouping_Params
    integer,                        intent(out) :: error_flag

    ! local variables
    character(len=max_str_len) :: path
    character(len=max_str_len) :: text
    real(FAdoxy) :: value_FAdoxy
    integer(IntAul) :: value_IntAul
    
    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_BRC_GroupParams_fr_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the BRC_Grouping_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/Grouping_Method"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    call Get_BRC_Grouping_Method_Code(text,&
         BRC_Grouping_Params%grouping_method,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Max_Vertical_Rangebin_Misalignment_Mie"
    call GetFAdoxy_from_xml_tree(xml_tree,path,value_FAdoxy,&
                                 error_flag,unit=unit_vert_misalignment)
    IF (error_flag .ne. no_error) return

    if (value_FAdoxy .lt. -0.5) then
       BRC_Grouping_Params%max_vert_rangebin_misalignm_mie = &
            missing_indicator_FAdoxy
    else
       BRC_Grouping_Params%max_vert_rangebin_misalignm_mie = value_FAdoxy
    end if

    path = trim(xml_path)//"/Max_Vertical_Rangebin_Misalignment_Rayleigh"
    call GetFAdoxy_from_xml_tree(xml_tree,path,value_FAdoxy,&
                                 error_flag,unit=unit_vert_misalignment)
    IF (error_flag .ne. no_error) return

    if (value_FAdoxy .lt. -0.5) then
       BRC_Grouping_Params%max_vert_rangebin_misalignm_ray = &
            missing_indicator_FAdoxy
    else
       BRC_Grouping_Params%max_vert_rangebin_misalignm_ray = value_FAdoxy
    end if

    path = trim(xml_path)//"/Max_Horizontal_Accumulation_Length_Mie"
    call GetFAdoxy_from_xml_tree(xml_tree,path,value_FAdoxy, &
                                 error_flag,unit=unit_hor_misalignment)
    IF (error_flag .ne. no_error) return

    if (value_FAdoxy .lt. -0.5) then
       BRC_Grouping_Params%max_horiz_acc_length_mie = &
            missing_indicator_FAdoxy
    else
       BRC_Grouping_Params%max_horiz_acc_length_mie = value_FAdoxy
    end if

    path = trim(xml_path)//"/Max_Horizontal_Accumulation_Length_Rayleigh"
    call GetFAdoxy_from_xml_tree(xml_tree,path,value_FAdoxy,&
                                 error_flag,unit=unit_hor_misalignment)
    IF (error_flag .ne. no_error) return

    if (value_FAdoxy .lt. -0.5) then
       BRC_Grouping_Params%max_horiz_acc_length_rayleigh = &
            missing_indicator_FAdoxy
    else
       BRC_Grouping_Params%max_horiz_acc_length_rayleigh = value_FAdoxy
    end if

    path = trim(xml_path)//"/Max_Allowed_Gap_Between_Mie_Measurements"
    call GetFAdoxy_from_xml_tree(xml_tree,path,value_FAdoxy,&
                                 error_flag,unit=unit_hor_misalignment)
    IF (error_flag .ne. no_error) return

    if (value_FAdoxy .lt. -0.5) then
       BRC_Grouping_Params%max_all_gap_between_mie_meas = &
            missing_indicator_FAdoxy
    else
       BRC_Grouping_Params%max_all_gap_between_mie_meas = value_FAdoxy
    end if

    path = trim(xml_path)//"/Max_Allowed_Gap_Between_Rayleigh_Measurements"
    call GetFAdoxy_from_xml_tree(xml_tree,path,value_FAdoxy,&
                                 error_flag,unit=unit_hor_misalignment)
    IF (error_flag .ne. no_error) return

    if (value_FAdoxy .lt. -0.5) then
       BRC_Grouping_Params%max_all_gap_between_rayl_meas = &
            missing_indicator_FAdoxy
    else
       BRC_Grouping_Params%max_all_gap_between_rayl_meas = value_FAdoxy
    end if

    path = trim(xml_path)//"/num_BRCs_to_merge"
    call GetIntAul_from_xml_tree(xml_tree, path, value_IntAul, error_flag)
    IF (error_flag .ne. no_error) return

    BRC_Grouping_Params%num_BRCs_to_merge = value_IntAul
    
  end subroutine Get_BRC_GroupParams_fr_xml_tree
    !  #]
  !-----------------------------------------------------
  subroutine Init_Classification_Params(Classification_Params)
    !  #[
    TYPE(Classification_Params_type), intent(out) :: Classification_Params
    
    Classification_Params%Classification_Type_Mie      = Class_undefined
    Classification_Params%Classification_Type_Rayleigh = Class_undefined
    nullify(Classification_Params%Threshold_SR_Mie)
    nullify(Classification_Params%Threshold_SR_Rayl)
    nullify(Classification_Params%Threshold_Ext_Mie)
    nullify(Classification_Params%Threshold_Ext_Rayl)

  end subroutine Init_Classification_Params
    !  #]
  subroutine Delete_Classification_Params(Classification_Params)
    !  #[
    TYPE(Classification_Params_type), intent(inout) :: Classification_Params
    
    IF (associated(Classification_Params%Threshold_SR_Mie)) &
         deallocate(Classification_Params%Threshold_SR_Mie)
    IF (associated(Classification_Params%Threshold_SR_Rayl)) &
         deallocate(Classification_Params%Threshold_SR_Rayl)
    IF (associated(Classification_Params%Threshold_Ext_Mie)) &
         deallocate(Classification_Params%Threshold_Ext_Mie)
    IF (associated(Classification_Params%Threshold_Ext_Rayl)) &
         deallocate(Classification_Params%Threshold_Ext_Rayl)

  end subroutine Delete_Classification_Params
    !  #]
  subroutine Get_Class_Type_Text(Class_Type,Class_Text,error_flag)
    !  #[
    integer(IntAuc),  intent(in)  :: Class_Type
    character(len=*), intent(out) :: Class_Text
    integer,          intent(out) :: error_flag

    Class_Text(:) = ' '
    error_flag    = no_error

    select case(Class_Type)
    case(Class_undefined)
       Class_Text = "Class_undefined"
    case(Class_No_Clouds)
       Class_Text = "Class_No_Clouds"
    case(Class_Copy_E2S_Input)
       Class_Text = "Class_Copy_E2S_Input"
    case(Class_Ext_Threshold)
       Class_Text = "Class_Ext_Threshold"
    case(Class_Cal_Mie_Threshold)
       Class_Text = "Class_Cal_Mie_Threshold"
    case(Class_Rayleigh_Slope)
       Class_Text = "Class_Rayleigh_Slope"
    case(Class_Mie_Slope)
       Class_Text = "Class_Mie_Slope"
    case(Class_Backscat_Ratio)
       Class_Text = "Class_Backscat_Ratio"
    case(Class_Adjacent_Mie_Backscatter)
       Class_Text = "Class_Adjacent_Mie_Backscatter"
    case(Class_Adjacent_Rayl_Backscatter)
       Class_Text = "Class_Adjacent_Rayl_Backscatter"
    case(Class_Tau)
       Class_Text = "Class_Tau"
    case(Class_Layer_Detected)
       Class_Text = "Class_Layer_Detected"
    case default
       call logmsg(log_error,"ERROR in Get_Class_Type_Text "//&
                   "unknown enum value for Classification_Type")
       error_flag = error_writing_file
       return
    end select

  end subroutine Get_Class_Type_Text
    !  #]
  subroutine Get_Class_Type_Code(Class_Text,Class_Type,error_flag)
    !  #[
    character(len=*), intent(in)  :: Class_Text
    integer(IntAuc),  intent(out) :: Class_Type
    integer,          intent(out) :: error_flag

    Class_Type = Class_undefined
    error_flag = no_error

    select case(trim(Class_Text))
    case("Class_undefined")
       ! this should only be used for initialisation of the datastructure
       ! as missing, and should not be present in the input file!
       call logmsg(log_error,"ERROR in Get_Class_Type_Code: "//&
         "invalid setting for Classification_Type: [Class_undefined]"//&
         " this should only be used for initialisation of the "//&
         " datastructure as missing_indicator, and should not be present"//&
         " in the L2B_Aux_Par input file!")
       error_flag = error_reading_file
       return
    case("Class_No_Clouds")
       Class_Type = Class_No_Clouds
    case("Class_Copy_E2S_Input")
       Class_Type = Class_Copy_E2S_Input
    case("Class_Ext_Threshold")
       Class_Type = Class_Ext_Threshold
    case("Class_Cal_Mie_Threshold")
       Class_Type = Class_Cal_Mie_Threshold
    case("Class_Rayleigh_Slope")
       Class_Type = Class_Rayleigh_Slope
    case("Class_Mie_Slope")
       Class_Type = Class_Mie_Slope
    case("Class_Backscat_Ratio")
       Class_Type = Class_Backscat_Ratio
    case("Class_Adjacent_Mie_Backscatter")
       Class_Type = Class_Adjacent_Mie_Backscatter
    case("Class_Adjacent_Rayl_Backscatter")
       Class_Type = Class_Adjacent_Rayl_Backscatter
    case("Class_Tau")
       Class_Type = Class_Tau
    case("Class_Layer_Detected")
       Class_Type = Class_Layer_Detected
    case default
       call logmsg(log_error,"ERROR in Get_Class_Type_Code: "//&
            "invalid setting for Classification_Type: ["//&
            trim(Class_Text)//"] this Classification type is unknown")
       error_flag = error_reading_file
       return
   end select

  end subroutine Get_Class_Type_Code
    !  #]
  subroutine AsciiWrite_threshold_profile(Threshold_Profile, fileunit, &
                                          prefix, error_flag, unit)
    !  #[
    TYPE(Threshold_Type), dimension(:), &
                      pointer     :: Threshold_Profile ! input
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag
    character(len=*), optional, intent(in) :: unit
    
    ! local variables
    character(len=2)   :: str_cntr
    !character(len=256) :: txt
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    integer :: i
    
    error_flag = no_error

    IF (.not. associated(Threshold_Profile)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//"(:) [is not associated]"
       return
    END IF
    
    DO i=1, size(Threshold_Profile)
       write(str_cntr,"(i2.2)",err=998) i
       
       call SetFAdoFull_or_Missing(Threshold_Profile(i)%Threshold_Value,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       
       if (present(unit)) then
          write(fileunit,"(a)",err=999) &
               trim(prefix)//"("//trim(str_cntr)//")%Threshold_Value = "//&
               trim(str_FAdoxy)//" ["//trim(unit)//"]"
       else
          write(fileunit,"(a)",err=999) &
               trim(prefix)//"("//trim(str_cntr)//")%Threshold_Value = "//&
               trim(str_FAdoxy)
       end if

       call SetFAdoFull_or_Missing(Threshold_Profile(i)%Altitude,&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return

       write(fileunit,"(a)",err=999) &
            trim(prefix)//"("//trim(str_cntr)//")%Altitude        = "//&
            trim(str_FAdoxy)//" ["//unit_Altitude//"]"
    END DO

    return

998 call logmsg(log_error,"ERROR in AsciiWrite_threshold_profile "//&
         "could not convert the counter i  to a string"//&
         "(maybe the format is too small?)")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_threshold_profile "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return


  end subroutine AsciiWrite_threshold_profile
    !  #]
  
  subroutine AsciiWrite_Classific_Params(Classification_Params,fileunit,&
                                         prefix, error_flag)
    !  #[
    TYPE(Classification_Params_type), intent(in)  :: Classification_Params
    integer,                          intent(in)  :: fileunit
    character(len=*),                 intent(in)  :: prefix
    integer,                          intent(out) :: error_flag

    ! local variables
    character(len=256) :: txt

    error_flag = no_error
  
    call Get_Class_Type_Text(&
         Classification_Params%Classification_Type_Mie,txt,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Classification_Type_Mie      = "//trim(txt)

    call Get_Class_Type_Text(&
         Classification_Params%Classification_Type_Rayleigh,txt,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Classification_Type_Rayleigh = "//trim(txt)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call AsciiWrite_threshold_profile( &
            Classification_Params%Threshold_SR_Mie, &
            fileunit, trim(prefix)//"%Threshold_SR_Mie", error_flag)
    if (error_flag .ne. no_error) return

    call AsciiWrite_threshold_profile( &
            Classification_Params%Threshold_SR_Rayl, &
            fileunit, trim(prefix)//"%Threshold_SR_Rayl", error_flag)
    if (error_flag .ne. no_error) return

    call AsciiWrite_threshold_profile( &
            Classification_Params%Threshold_Ext_Mie, &
            fileunit, trim(prefix)//"%Threshold_Ext_Mie", &
            error_flag, unit="m-1")
    if (error_flag .ne. no_error) return

    call AsciiWrite_threshold_profile( &
            Classification_Params%Threshold_Ext_Rayl, &
            fileunit, trim(prefix)//"%Threshold_Ext_Rayl", &
            error_flag, unit="m-1")
    if (error_flag .ne. no_error) return

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Classific_Params "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Classific_Params
    !  #]

  subroutine get_thresh_prof_from_xml_tree(xml_tree, xml_path, name, &
                    Threshold_Profile, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    character(len=*),    intent(in)  :: name
    TYPE(Threshold_Type), dimension(:), &
                         pointer     :: Threshold_Profile ! input/output
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len) :: path
    character(len=max_str_len) :: attr_value
    character(len=3)           :: str_cntr
    integer                    :: i, count, ios, AllocStatus
    
    ! get the nr of points in the Threshold profile
    path = trim(xml_path)//"/List_of_"//trim(name)//"s"
    call xml_tree_read_string_attribute(xml_tree,path,"count",attr_value,&
                                        error_flag)
    IF (error_flag .ne. no_error) return
    
    read(attr_value,*,iostat=ios) count
    IF (ios .ne. 0) goto 999

    ! allocate the needed array for storing the Thresholds
    ! but deallocate it first in case the array was already allocated
    IF (associated(Threshold_Profile)) deallocate(Threshold_Profile)
    allocate(Threshold_Profile(count), stat=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error,"ERROR in get_thresh_prof_from_xml_tree():"//&
            " memory allocation failed")
       error_flag = error_allocate
       return
    END IF

    DO i=1,count
       write(str_cntr,"(i3)",err=998) i

       path = trim(xml_path)//"/List_of_"//trim(name)//"s"//&
            "/"//trim(name)//"["//trim(adjustl(str_cntr))//"]"//&
            "/Threshold_Value"
       call GetFAdoxy_from_xml_tree(xml_tree, path, &
            Threshold_Profile(i)%Threshold_Value, error_flag)
       IF (error_flag .ne. no_error) return

       path = trim(xml_path)//"/List_of_"//trim(name)//"s"//&
            "/"//trim(name)//"["//trim(adjustl(str_cntr))//"]"//&
            "/Altitude"
       call GetFAdoxy_from_xml_tree(xml_tree, path, &
            Threshold_Profile(i)%Altitude, error_flag,&
            unit=unit_Altitude)
       IF (error_flag .ne. no_error) return

    END DO

    return

998 call logmsg(log_error,"ERROR in get_thresh_prof_from_xml_tree():"//&
         " could not convert counter i to a proper counter string ")
    error_flag = error_writing_file
    return


999 call logmsg(log_error,"ERROR in get_thresh_prof_from_xml_tree():"//&
         " could not convert the count attribute string ["//trim(attr_value)//&
         " to a value for item ["//trim(path)//"]")
    error_flag = error_reading_file
    return
    
  end subroutine get_thresh_prof_from_xml_tree
    !  #]
  subroutine Get_Class_Params_from_xml_tree(xml_tree, xml_path, &
                                            Classification_Params, error_flag)
    !  #[
    TYPE(xml_node_type),              pointer     :: xml_tree
    character(len=*),                 intent(in)  :: xml_path
    TYPE(Classification_Params_type), intent(out) :: Classification_Params
    integer,                          intent(out) :: error_flag

    ! local variables
    character(len=max_str_len) :: path
    character(len=max_str_len) :: text

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_Class_Params_from_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the Classification_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/Classification_Type_Mie"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    call Get_Class_Type_Code(text,&
         Classification_Params%Classification_Type_Mie,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Classification_Type_Rayleigh"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    call Get_Class_Type_Code(text,&
         Classification_Params%Classification_Type_Rayleigh,error_flag)
    IF (error_flag .ne. no_error) return

    call get_thresh_prof_from_xml_tree(xml_tree, xml_path, &
         "Mie_BackscatterRatio_Threshold", &
         Classification_Params%Threshold_SR_Mie, &
         error_flag)
    IF (error_flag .ne. no_error) return

    call get_thresh_prof_from_xml_tree(xml_tree, xml_path, &
         "Rayleigh_BackscatterRatio_Threshold", &
         Classification_Params%Threshold_SR_Rayl, &
         error_flag)
    IF (error_flag .ne. no_error) return
    
    call get_thresh_prof_from_xml_tree(xml_tree, xml_path, &
         "Mie_Extinction_Threshold", &
         Classification_Params%Threshold_Ext_Mie, &
         error_flag)
    IF (error_flag .ne. no_error) return

    call get_thresh_prof_from_xml_tree(xml_tree, xml_path, &
         "Rayleigh_Extinction_Threshold", &
         Classification_Params%Threshold_Ext_Rayl, &
         error_flag)
    IF (error_flag .ne. no_error) return
    
    return

  end subroutine Get_Class_Params_from_xml_tree
    !  #]
  !-----------------------------------------------------
  subroutine Init_Optical_Properties_Params(Optical_Properties_Params)
    !  #[
    TYPE(Optical_Properties_Params_type), intent(out) :: &
         Optical_Properties_Params
    
    Optical_Properties_Params%ScatRatio_Method  = Scat_Ratio_Undefined
    Optical_Properties_Params%ScatRatio_Method2 = Scat_Ratio_Undefined
    Optical_Properties_Params%PartExt_Method    = PartExt_Method_Undefined
    Optical_Properties_Params%MolExt_Method     = MolExt_Method_Undefined
    Optical_Properties_Params%Min_Altitude_for_Assuming_Rho_1 = &
                                                missing_indicator_FAdoxy
    Optical_Properties_Params%k_power         = missing_indicator_FAdoxy
    Optical_Properties_Params%FP_Xtalk_factor = missing_indicator_FAdoxy
    Optical_Properties_Params%window_width_x  = missing_indicator_IntAuc
    Optical_Properties_Params%window_width_y  = missing_indicator_IntAuc
    Optical_Properties_Params%calibr_from_auxcal = .false.
    Optical_Properties_Params%xtalk_from_auxcal = .false.
    Optical_Properties_Params%Apply_Median_Filter = .false.
    Optical_Properties_Params%Apply_2D_Feature_Finder = .false.
    Optical_Properties_Params%FP_On_Upper_Bin_Std_Threshold =&
                                                missing_indicator_FAdoxy
    
  end subroutine Init_Optical_Properties_Params
    !  #]
  subroutine Get_Scat_Ratio_Method_Text(Scat_Ratio_Method,&
                                   Scat_Ratio_Method_Text,error_flag)
    !  #[
    integer(IntAuc),  intent(in)  :: Scat_Ratio_Method
    character(len=*), intent(out) :: Scat_Ratio_Method_Text
    integer,          intent(out) :: error_flag

    error_flag                = no_error
    Scat_Ratio_Method_Text(:) = ' '

    select case(Scat_Ratio_Method)
    case(Scat_Ratio_Undefined)
       Scat_Ratio_Method_Text = "Scat_Ratio_Undefined"
    case(Scat_Ratio_from_L1B_Mie)
       Scat_Ratio_Method_Text = "Scat_Ratio_from_L1B_Mie"
    case(Scat_Ratio_from_L1B_Mie_refined)
       Scat_Ratio_Method_Text = "Scat_Ratio_from_L1B_Mie_refined"
    case(Scat_Ratio_from_MieRayl)
       Scat_Ratio_Method_Text = "Scat_Ratio_from_MieRayl"
    case(Scat_Ratio_from_RaylOnly)
       Scat_Ratio_Method_Text = "Scat_Ratio_from_RaylOnly"
    case(Scat_Ratio_One_If_No_Mie)
       Scat_Ratio_Method_Text = "Scat_Ratio_One_If_No_Mie"
    case(Scat_Ratio_Dont_Use)
       Scat_Ratio_Method_Text = "Scat_Ratio_Dont_Use"
    case default
       call logmsg(log_error,"ERROR in Get_Scat_Ratio_Method_Text "//&
                   "unknown enum value for Scat_Ratio_Method")
       error_flag = error_writing_file
       return
    end select

  end subroutine Get_Scat_Ratio_Method_Text
    !  #]
  subroutine Get_Scat_Ratio_Method_Code(Scat_Ratio_Method_Text,&
                                        Scat_Ratio_Method,error_flag)
    !  #[
    character(len=*), intent(in)  :: Scat_Ratio_Method_Text
    integer(IntAuc),  intent(out) :: Scat_Ratio_Method
    integer,          intent(out) :: error_flag

    Scat_Ratio_Method = Scat_Ratio_Undefined
    error_flag = no_error

    select case(trim(Scat_Ratio_Method_Text))
    case("Scat_Ratio_Undefined")
       ! this should only be used for initialisation of the datastructure
       ! as missing, and should not be present in the input file!
       call logmsg(log_error,"ERROR in Get_Scat_Ratio_Method_Code: "//&
         "invalid setting for Scat_Ratio_Method: [Scat_Ratio_Undefined]"//&
         " this should only be used for initialisation of the "//&
         " datastructure as missing_indicator, and should not be present"//&
         " in the L2B_Aux_Par input file!")
       error_flag = error_reading_file
       return
    case("Scat_Ratio_from_L1B_Mie")
       Scat_Ratio_Method = Scat_Ratio_from_L1B_Mie
    case("Scat_Ratio_from_L1B_Mie_refined")
       Scat_Ratio_Method = Scat_Ratio_from_L1B_Mie_refined
    case("Scat_Ratio_from_MieRayl")
       Scat_Ratio_Method = Scat_Ratio_from_MieRayl
    case("Scat_Ratio_from_RaylOnly")
       Scat_Ratio_Method = Scat_Ratio_from_RaylOnly
    case("Scat_Ratio_One_If_No_Mie")
       Scat_Ratio_Method = Scat_Ratio_One_If_No_Mie
    case("Scat_Ratio_Dont_Use")
       Scat_Ratio_Method = Scat_Ratio_Dont_Use
    case default
       call logmsg(log_error,"ERROR in Get_Scat_Ratio_Method_Code: "//&
            "invalid setting for Scat_Ratio_Method: ["//&
            trim(Scat_Ratio_Method_Text)//&
            "] this Scat_Ratio_Method is unknown")
       error_flag = error_reading_file
       return
   end select

 end subroutine Get_Scat_Ratio_Method_Code
    !  #]
  subroutine Get_PartExt_Method_Text(PartExt_Method,&
                                     PartExt_Method_Text,error_flag)
    !  #[
    integer(IntAuc),  intent(in)  :: PartExt_Method
    character(len=*), intent(out) :: PartExt_Method_Text
    integer,          intent(out) :: error_flag

    error_flag                = no_error
    PartExt_Method_Text(:) = ' '

    select case(PartExt_Method)
    case(PartExt_Method_Undefined)
       PartExt_Method_Text = "PartExt_Method_Undefined"
    case(PartExt_Method_Old)
       PartExt_Method_Text = "PartExt_Method_Old"
    case(PartExt_Method_Iterative)
       PartExt_Method_Text = "PartExt_Method_Iterative"
    case(PartExt_Method_Dont_Use)
       PartExt_Method_Text = "PartExt_Method_Dont_Use"
    case default
       call logmsg(log_error,"ERROR in Get_PartExt_Method_Text "//&
                   "unknown enum value for PartExt_Method")
       error_flag = error_writing_file
       return
    end select

  end subroutine Get_PartExt_Method_Text
    !  #]
  subroutine Get_PartExt_Method_Code(PartExt_Method_Text,&
                                     PartExt_Method,error_flag)
    !  #[
    character(len=*), intent(in)  :: PartExt_Method_Text
    integer(IntAuc),  intent(out) :: PartExt_Method
    integer,          intent(out) :: error_flag

    PartExt_Method = PartExt_Method_Undefined
    error_flag = no_error

    select case(trim(PartExt_Method_Text))
    case("PartExt_Method_Undefined")
       ! this should only be used for initialisation of the datastructure
       ! as missing, and should not be present in the input file!
       call logmsg(log_error,"ERROR in Get_PartExt_Method_Code: "//&
         "invalid setting for PartExt_Method: [PartExt_Method_Undefined]"//&
         " this should only be used for initialisation of the "//&
         " datastructure as missing_indicator, and should not be present"//&
         " in the L2B_Aux_Par input file!")
       error_flag = error_reading_file
       return
    case("PartExt_Method_Old")
       PartExt_Method = PartExt_Method_Old
    case("PartExt_Method_Iterative")
       PartExt_Method = PartExt_Method_Iterative
    case("PartExt_Method_Dont_Use")
       PartExt_Method = PartExt_Method_Dont_Use
    case default
       call logmsg(log_error,"ERROR in Get_PartExt_Method_Code: "//&
            "invalid setting for PartExt_Method: ["//&
            trim(PartExt_Method_Text)//&
            "] this PartExt_Method is unknown")
       error_flag = error_reading_file
       return
   end select

 end subroutine Get_PartExt_Method_Code
    !  #]
  subroutine Get_MolExt_Method_Text(MolExt_Method,&
                                    MolExt_Method_Text,error_flag)
    !  #[
    integer(IntAuc),  intent(in)  :: MolExt_Method
    character(len=*), intent(out) :: MolExt_Method_Text
    integer,          intent(out) :: error_flag

    error_flag                = no_error
    MolExt_Method_Text(:) = ' '

    select case(MolExt_Method)
    case(MolExt_Method_Undefined)
       MolExt_Method_Text = "MolExt_Method_Undefined"
    case(MolExt_Method_Parametrised)
       MolExt_Method_Text = "MolExt_Method_Parametrised"
    case(MolExt_Method_Proper)
       MolExt_Method_Text = "MolExt_Method_Proper"
    case(MolExt_Method_Dont_Use)
       MolExt_Method_Text = "MolExt_Method_Dont_Use"
    case default
       call logmsg(log_error,"ERROR in Get_MolExt_Method_Text "//&
                   "unknown enum value for MolExt_Method")
       error_flag = error_writing_file
       return
    end select

  end subroutine Get_MolExt_Method_Text
    !  #]
  subroutine Get_MolExt_Method_Code(MolExt_Method_Text,&
                                    MolExt_Method,error_flag)
    !  #[
    character(len=*), intent(in)  :: MolExt_Method_Text
    integer(IntAuc),  intent(out) :: MolExt_Method
    integer,          intent(out) :: error_flag

    MolExt_Method = MolExt_Method_Undefined
    error_flag = no_error

    select case(trim(MolExt_Method_Text))
    case("MolExt_Method_Undefined")
       ! this should only be used for initialisation of the datastructure
       ! as missing, and should not be present in the input file!
       call logmsg(log_error,"ERROR in Get_MolExt_Method_Code: "//&
         "invalid setting for MolExt_Method: [MolExt_Method_Undefined]"//&
         " this should only be used for initialisation of the "//&
         " datastructure as missing_indicator, and should not be present"//&
         " in the L2B_Aux_Par input file!")
       error_flag = error_reading_file
       return
    case("MolExt_Method_Parametrised")
       MolExt_Method = MolExt_Method_Parametrised
    case("MolExt_Method_Proper")
       MolExt_Method = MolExt_Method_Proper
    case("MolExt_Method_Dont_Use")
       MolExt_Method = MolExt_Method_Dont_Use
    case default
       call logmsg(log_error,"ERROR in Get_MolExt_Method_Code: "//&
            "invalid setting for MolExt_Method: ["//&
            trim(MolExt_Method_Text)//&
            "] this MolExt_Method is unknown")
       error_flag = error_reading_file
       return
   end select

 end subroutine Get_MolExt_Method_Code
    !  #]
  subroutine AsciiWrite_Optical_Prop_Params(Optical_Properties_Params,&
                                            fileunit,prefix, error_flag)
    !  #[
    TYPE(Optical_Properties_Params_type), &
                      intent(in)  :: Optical_Properties_Params
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag

    ! local variables
    character(len=256)          :: txt
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=maxlen_IntAuc) :: str_IntAuc

    error_flag = no_error

    call Get_Scat_Ratio_Method_Text(&
         Optical_Properties_Params%ScatRatio_Method,txt,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Scat_Ratio_Method               = "//trim(txt)

    call Get_Scat_Ratio_Method_Text(&
         Optical_Properties_Params%ScatRatio_Method2,txt,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Scat_Ratio_Method2              = "//trim(txt)

    call Get_PartExt_Method_Text(&
         Optical_Properties_Params%PartExt_Method,txt,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%PartExt_Method                  = "//trim(txt)

    call Get_MolExt_Method_Text(&
         Optical_Properties_Params%MolExt_Method,txt,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%MolExt_Method                   = "//trim(txt)
    
    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(&
         Optical_Properties_Params%Min_Altitude_for_Assuming_Rho_1,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Min_Altitude_for_Assuming_Rho_1 = "//&
         trim(str_FAdoxy)//" [km]"

    call SetFAdoFull_or_Missing(&
         Optical_Properties_Params%k_power,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%k_power                         = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         Optical_Properties_Params%FP_Xtalk_factor,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%FP_Xtalk_factor                 = "//&
         trim(str_FAdoxy)
    
    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAuc_or_Missing(&
         Optical_Properties_Params%window_width_x,&
         str_IntAuc, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%window_width_x                  = "//&
         trim(str_IntAuc)

    call SetIntAuc_or_Missing(&
         Optical_Properties_Params%window_width_y,&
         str_IntAuc, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%window_width_y                  = "//&
         trim(str_IntAuc)

    IF (Optical_Properties_Params%calibr_from_auxcal) THEN
       txt = "true"
    ELSE
       txt = "false"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%calibr_from_auxcal              = "//trim(txt)

    IF (Optical_Properties_Params%xtalk_from_auxcal) THEN
       txt = "true"
    ELSE
       txt = "false"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%xtalk_from_auxcal               = "//trim(txt)

    IF (Optical_Properties_Params%Apply_Median_Filter) THEN
       txt = "true"
    ELSE
       txt = "false"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Apply_Median_Filter             = "//trim(txt)

    IF (Optical_Properties_Params%Apply_2D_Feature_Finder) THEN
       txt = "true"
    ELSE
       txt = "false"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Apply_2D_Feature_Finder         = "//trim(txt)
    
    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(&
         Optical_Properties_Params%FP_On_Upper_Bin_Std_Threshold,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%FP_On_Upper_Bin_Std_Threshold   = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"
    
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Classific_Params "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Optical_Prop_Params
    !  #]
  subroutine Get_OptPropPars_from_xml_tree(xml_tree, xml_path, &
                                      Optical_Properties_Params, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    TYPE(Optical_Properties_Params_type), &
                         intent(out) :: Optical_Properties_Params
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path
    character(len=max_str_len)  :: text

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_OptPropPars_from_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the Optical_Properties_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/ScatRatio_Method"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    call Get_Scat_Ratio_Method_Code(text,&
         Optical_Properties_Params%ScatRatio_Method,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/ScatRatio_Method2"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    call Get_Scat_Ratio_Method_Code(text,&
         Optical_Properties_Params%ScatRatio_Method2,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/PartExt_Method"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    call Get_PartExt_Method_Code(text,&
         Optical_Properties_Params%PartExt_Method,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/MolExt_Method"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    call Get_MolExt_Method_Code(text,&
         Optical_Properties_Params%MolExt_Method,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Minimum_Altitude_for_Assuming_Rho_1"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Optical_Properties_Params%Min_Altitude_for_Assuming_Rho_1,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/k_power "
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Optical_Properties_Params%k_power,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/FP_Xtalk_factor "
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Optical_Properties_Params%FP_Xtalk_factor,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Median_Filter_Window_Width_x"
    call GetIntAuc_from_xml_tree(xml_tree,path,&
         Optical_Properties_Params%window_width_x, error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Median_Filter_Window_Width_y"
    call GetIntAuc_from_xml_tree(xml_tree,path,&
         Optical_Properties_Params%window_width_y, error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Calibration_from_AuxCal"
    call GetBoolean_from_xml_tree(xml_tree,path,&
             Optical_Properties_Params%calibr_from_auxcal, error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Cross_Talk_from_AuxCal"
    call GetBoolean_from_xml_tree(xml_tree,path,&
             Optical_Properties_Params%xtalk_from_auxcal, error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Apply_Median_Filter"
    call GetBoolean_from_xml_tree(xml_tree,path,&
             Optical_Properties_Params%Apply_Median_Filter, error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Apply_2D_Feature_Finder"
    call GetBoolean_from_xml_tree(xml_tree,path,&
         Optical_Properties_Params%Apply_2D_Feature_Finder,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/FP_On_Upper_Bin_Std_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Optical_Properties_Params%FP_On_Upper_Bin_Std_Threshold,error_flag)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Get_OptPropPars_from_xml_tree
    !  #]
  !-----------------------------------------------------
  subroutine Init_Error_Quantifier_Params(Error_Quantifier_Params)
    !  #[
    TYPE(Error_Quantifier_Params_type), intent(out) :: Error_Quantifier_Params
    
    Error_Quantifier_Params%ErrorQuantMethod_Mie      = &
         ErrorQuantMethod_Mie_undefined
    Error_Quantifier_Params%ErrorQuantMethod_Rayleigh = &
         ErrorQuantMethod_Ray_undefined

  end subroutine Init_Error_Quantifier_Params
    !  #]
  subroutine Get_ErrorQuantMethod_Mie_Text(ErrorQuantMethod_Mie,&
                                   ErrorQuantMethod_Mie_Text,error_flag)
    !  #[
    integer(IntAuc),  intent(in)  :: ErrorQuantMethod_Mie
    character(len=*), intent(out) :: ErrorQuantMethod_Mie_Text
    integer,          intent(out) :: error_flag

    error_flag                = no_error
    ErrorQuantMethod_Mie_Text(:) = ' '

    select case(ErrorQuantMethod_Mie)
    case(ErrorQuantMethod_Mie_undefined)
       ErrorQuantMethod_Mie_Text = "ErrorQuantMethod_Mie_undefined"
    case(ErrorQuantMethod_Mie_1Bweighted)
       ErrorQuantMethod_Mie_Text = "ErrorQuantMethod_Mie_1Bweighted"
    case(ErrorQuantMethod_Mie_core_sens)
       ErrorQuantMethod_Mie_Text = "ErrorQuantMethod_Mie_core_sens"
    case(ErrorQuantMethod_Mie_core_sens2)
       ErrorQuantMethod_Mie_Text = "ErrorQuantMethod_Mie_core_sens2"
    case default
       call logmsg(log_error,"ERROR in Get_ErrorQuantMethod_Mie_Text "//&
                   "unknown enum value for ErrorQuantMethod_Mie")
       error_flag = error_writing_file
       return
    end select

  end subroutine Get_ErrorQuantMethod_Mie_Text
    !  #]
  subroutine Get_ErrorQuantMethod_Rayl_Text(ErrorQuantMethod_Rayleigh,&
                                   ErrorQuantMethod_Rayleigh_Text,error_flag)
    !  #[
    integer(IntAuc),  intent(in)  :: ErrorQuantMethod_Rayleigh
    character(len=*), intent(out) :: ErrorQuantMethod_Rayleigh_Text
    integer,          intent(out) :: error_flag

    error_flag                = no_error
    ErrorQuantMethod_Rayleigh_Text(:) = ' '

    select case(ErrorQuantMethod_Rayleigh)
    case(ErrorQuantMethod_Ray_undefined)
       ErrorQuantMethod_Rayleigh_Text = "ErrorQuantMethod_Ray_undefined"
    case(ErrorQuantMethod_Ray_1Bweighted)
       ErrorQuantMethod_Rayleigh_Text = "ErrorQuantMethod_Ray_1Bweighted"
    case(ErrorQuantMethod_Ray_iliad_sens)
       ErrorQuantMethod_Rayleigh_Text = "ErrorQuantMethod_Ray_iliad_sens"
    case default
       call logmsg(log_error,"ERROR in Get_ErrorQuantMethod_Rayl_Text "//&
                   "unknown enum value for ErrorQuantMethod_Rayleigh")
       error_flag = error_writing_file
       return
    end select

  end subroutine Get_ErrorQuantMethod_Rayl_Text
    !  #]
  subroutine Get_ErrorQuantMethodMie_Code(ErrorQuantMethod_Mie_Text,&
                                          ErrorQuantMethod_Mie,error_flag)
    !  #[
    character(len=*), intent(in)  :: ErrorQuantMethod_Mie_Text
    integer(IntAuc),  intent(out) :: ErrorQuantMethod_Mie
    integer,          intent(out) :: error_flag

    ErrorQuantMethod_Mie = ErrorQuantMethod_Mie_undefined
    error_flag = no_error

    select case(trim(ErrorQuantMethod_Mie_Text))
    case("ErrorQuantMethod_Mie_undefined")
       ! this should only be used for initialisation of the datastructure
       ! as missing, and should not be present in the input file!
       call logmsg(log_error,"ERROR in Get_ErrorQuantMethodMie_Code:"//&
         " invalid setting for ErrorQuantMethod_Mie:"//&
         " [ErrorQuantMethod_Mie_undefined]"//&
         " this should only be used for initialisation of the "//&
         " datastructure as missing_indicator, and should not be present"//&
         " in the L2B_Aux_Par input file!")
       error_flag = error_reading_file
       return
    case("ErrorQuantMethod_Mie_1Bweighted")
       ErrorQuantMethod_Mie = ErrorQuantMethod_Mie_1Bweighted
    case("ErrorQuantMethod_Mie_core_sens")
       ErrorQuantMethod_Mie = ErrorQuantMethod_Mie_core_sens
    case("ErrorQuantMethod_Mie_core_sens2")
       ErrorQuantMethod_Mie = ErrorQuantMethod_Mie_core_sens2
    case default
       call logmsg(log_error,"ERROR in Get_ErrorQuantMethodMie_Code: "//&
            "invalid setting for ErrorQuantMethod_Mie: ["//&
            trim(ErrorQuantMethod_Mie_Text)//&
            "] this ErrorQuantMethod_Mie is unknown")
       error_flag = error_reading_file
       return
    end select

  end subroutine Get_ErrorQuantMethodMie_Code
    !  #]
  subroutine Get_ErrorQuantMethodRayl_Code(ErrorQuantMethod_Rayleigh_Text,&
                                       ErrorQuantMethod_Rayleigh,error_flag)
    !  #[
    character(len=*), intent(in)  :: ErrorQuantMethod_Rayleigh_Text
    integer(IntAuc),  intent(out) :: ErrorQuantMethod_Rayleigh
    integer,          intent(out) :: error_flag

    ErrorQuantMethod_Rayleigh = ErrorQuantMethod_Ray_undefined
    error_flag = no_error

    select case(trim(ErrorQuantMethod_Rayleigh_Text))
    case("ErrorQuantMethod_Ray_undefined")
       ! this should only be used for initialisation of the datastructure
       ! as missing, and should not be present in the input file!
       call logmsg(log_error,"ERROR in Get_ErrorQuantMethodRayl_Code:"//&
         " invalid setting for ErrorQuantMethod_Rayleigh:"//&
         " [ErrorQuantMethod_Ray_undefined]"//&
         " this should only be used for initialisation of the "//&
         " datastructure as missing_indicator, and should not be present"//&
         " in the L2B_Aux_Par input file!")
       error_flag = error_reading_file
       return
    case("ErrorQuantMethod_Ray_1Bweighted")
       ErrorQuantMethod_Rayleigh = ErrorQuantMethod_Ray_1Bweighted
    case("ErrorQuantMethod_Ray_iliad_sens")
       ErrorQuantMethod_Rayleigh = ErrorQuantMethod_Ray_iliad_sens
    case default
       call logmsg(log_error,"ERROR in Get_ErrorQuantMethodRayl_Code: "//&
            "invalid setting for ErrorQuantMethod_Rayleigh: ["//&
            trim(ErrorQuantMethod_Rayleigh_Text)//&
            "] this ErrorQuantMethod_Rayleigh is unknown")
       error_flag = error_reading_file
       return
    end select

  end subroutine Get_ErrorQuantMethodRayl_Code
    !  #]
  subroutine AsciiWrite_Error_Quant_Params(Error_Quantifier_Params,&
                                           fileunit,prefix, error_flag)
    !  #[
    TYPE(Error_Quantifier_Params_type), &
                      intent(in)  :: Error_Quantifier_Params
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag

    ! local variables
    character(len=256)          :: txt

    error_flag = no_error

    call Get_ErrorQuantMethod_Mie_Text(&
         Error_Quantifier_Params%ErrorQuantMethod_Mie,txt,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%ErrorQuantMethod_Mie       = "//trim(txt)

    call Get_ErrorQuantMethod_Rayl_Text(&
         Error_Quantifier_Params%ErrorQuantMethod_Rayleigh,txt,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%ErrorQuantMethod_Rayleigh  = "//trim(txt)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Error_Quant_Params "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Error_Quant_Params
    !  #]
  subroutine Get_ErrorQuantPars_from_xmltree(xml_tree, xml_path, &
                                      Error_Quantifier_Params, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    TYPE(Error_Quantifier_Params_type), &
                         intent(out) :: Error_Quantifier_Params
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path
    character(len=max_str_len)  :: text

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_ErrorQuantPars_from_xmltree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the Error_Quantifier_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/ErrorQuantMethod_Mie"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    call Get_ErrorQuantMethodMie_Code(text,&
         Error_Quantifier_Params%ErrorQuantMethod_Mie,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/ErrorQuantMethod_Rayleigh"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    call Get_ErrorQuantMethodRayl_Code(text,&
         Error_Quantifier_Params%ErrorQuantMethod_Rayleigh,error_flag)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Get_ErrorQuantPars_from_xmltree
    !  #]
  !-----------------------------------------------------
  subroutine Init_Mie_PCD_Params(Mie_PCD_Params)
    !  #[
    TYPE(Mie_PCD_Params_type), intent(out) :: Mie_PCD_Params

    Mie_PCD_Params%Alpha_Correction = missing_indicator_FAdoxy
    Mie_PCD_Params%Summation_Index  = missing_indicator_IntAs

  end subroutine Init_Mie_PCD_Params
    !  #]
  subroutine AsciiWrite_Mie_PCD_Params(Mie_PCD_Params,fileunit, &
                                      prefix, error_flag)
    !  #[
    TYPE(Mie_PCD_Params_type), intent(in)  :: Mie_PCD_Params
    integer,                   intent(in)  :: fileunit
    character(len=*),          intent(in)  :: prefix
    integer,                   intent(out) :: error_flag

    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=maxlen_IntAs)       :: str_IntAs

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Mie_PCD_Params%Alpha_Correction,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Alpha_Correction = "//trim(str_FAdoxy)


    call SetIntAs_or_Missing(Mie_PCD_Params%Summation_Index,&
                             str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Summation_Index  = "//trim(str_IntAs)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Mie_PCD_Params "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Mie_PCD_Params
    !  #]
  subroutine Get_Mie_PCD_Params_from_xmltree(xml_tree, xml_path, &
                                             Mie_PCD_Params, error_flag)
    !  #[

    TYPE(xml_node_type),       pointer     :: xml_tree
    character(len=*),          intent(in)  :: xml_path
    TYPE(Mie_PCD_Params_Type), intent(out) :: Mie_PCD_Params
    integer,                   intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_Mie_PCD_Params_from_xmltree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the Mie_PCD_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/Alpha_Correction"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_PCD_Params%Alpha_Correction,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Summation_Index"
    call GetIntAs_from_xml_tree(xml_tree,path,&
         Mie_PCD_Params%Summation_Index,error_flag)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Get_Mie_PCD_Params_from_xmltree

    !  #]
  !-----------------------------------------------------
  subroutine Init_Mie_Core_Algorithm_Params(Mie_Core_Algorithm_Params)
    !  #[
    TYPE(Mie_Core_Algorithm_Params_type), intent(out) :: &
         Mie_Core_Algorithm_Params

    Mie_Core_Algorithm_Params%SNR_Threshold = missing_indicator_FAdoxy
    Mie_Core_Algorithm_Params%Start_FWHM    = missing_indicator_FAdoxy
    Mie_Core_Algorithm_Params%Residual_Error_Threshold = &
         missing_indicator_FAdoxy
    Mie_Core_Algorithm_Params%Max_Iterations_Lorentz_Fit = &
         missing_indicator_IntAs
    Mie_Core_Algorithm_Params%FWHM_Upper_Threshold = &
         missing_indicator_FAdoxy
    Mie_Core_Algorithm_Params%FWHM_Lower_Threshold = &
         missing_indicator_FAdoxy
    Mie_Core_Algorithm_Params%Peak_Height_Upper_Threshold = &
         missing_indicator_FAdoxy
    Mie_Core_Algorithm_Params%Peak_Height_Lower_Threshold = &
         missing_indicator_FAdoxy
    Mie_Core_Algorithm_Params%Peak_Location_Threshold = &
         missing_indicator_FAdoxy
    Mie_Core_Algorithm_Params%Nonlinear_Optimization_Thresh = &
         missing_indicator_FAdoxy
    Mie_Core_Algorithm_Params%Max_Iter_Nonlinear_Optimization = &
         missing_indicator_IntAs
    Mie_Core_Algorithm_Params%Num_Spectral_Sub_Samples = &
         missing_indicator_IntAs

  end subroutine Init_Mie_Core_Algorithm_Params
    !  #]
  subroutine AsciiWrite_Mie_Core_Algo_Params(Mie_Core_Algorithm_Params,&
                                             fileunit, prefix, error_flag)
    !  #[
    TYPE(Mie_Core_Algorithm_Params_type), &
                      intent(in)  :: Mie_Core_Algorithm_Params
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag

    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=maxlen_IntAs)       :: str_IntAs

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Mie_Core_Algorithm_Params%SNR_Threshold,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%SNR_Threshold                   = "//trim(str_FAdoxy)
! this one is currently not used
!         trim(str_FAdoxy)//" ["//unit_SNR_Threshold//"]"

    call SetFAdoFull_or_Missing(Mie_Core_Algorithm_Params%Start_FWHM,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Start_FWHM                      = "//&
         trim(str_FAdoxy)//" ["//unit_Start_FWHM//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Core_Algorithm_Params%Residual_Error_Threshold,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Residual_Error_Threshold        = "//&
         trim(str_FAdoxy)//" ["//unit_Residual_Error_Threshold//"]"

    call SetIntAs_or_Missing(&
         Mie_Core_Algorithm_Params%Max_Iterations_Lorentz_Fit,&
         str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Max_Iterations_Lorentz_Fit      = "//trim(str_IntAs)

    call SetFAdoFull_or_Missing(&
         Mie_Core_Algorithm_Params%FWHM_Upper_Threshold,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%FWHM_Upper_Threshold            = "//&
         trim(str_FAdoxy)//" ["//unit_Upper_Threshold//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Core_Algorithm_Params%FWHM_Lower_Threshold,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%FWHM_Lower_Threshold            = "//&
         trim(str_FAdoxy)//" ["//unit_Lower_Threshold//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Core_Algorithm_Params%Peak_Height_Upper_Threshold,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Peak_Height_Upper_Threshold     = "//&
         trim(str_FAdoxy)//" ["//unit_Peak_Height_Upper_Thresh//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Core_Algorithm_Params%Peak_Height_Lower_Threshold,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Peak_Height_Lower_Threshold     = "//&
         trim(str_FAdoxy)//" ["//unit_Peak_Height_Lower_Thresh//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Core_Algorithm_Params%Peak_Location_Threshold,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Peak_Location_Threshold         = "//&
         trim(str_FAdoxy)//" ["//unit_Peak_Location_Threshold//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Core_Algorithm_Params%Nonlinear_Optimization_Thresh,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Nonlinear_Optimization_Thresh   = "//&
         trim(str_FAdoxy)//" ["//unit_Nonlinear_Opt_Threshold//"]"

    call SetIntAs_or_Missing(&
         Mie_Core_Algorithm_Params%Max_Iter_Nonlinear_Optimization,&
         str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Max_Iter_Nonlinear_Optimization = "//&
         trim(str_IntAs)//" ["//unit_MaxIter_Nonlin_Opt_Thresh//"]"

    call SetIntAs_or_Missing(&
         Mie_Core_Algorithm_Params%Num_Spectral_Sub_Samples,&
         str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Num_Spectral_Sub_Samples        = "//&
         trim(str_IntAs)//" ["//unit_Num_Spectral_Sub_Samples//"]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Mie_Core_Algo_Params "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Mie_Core_Algo_Params
    !  #]
  subroutine GetMieCoreAlgoPars_from_xmltree(xml_tree, xml_path, &
                            Mie_Core_Algorithm_Params, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    TYPE(Mie_Core_Algorithm_Params_Type), &
                         intent(out) :: Mie_Core_Algorithm_Params
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in GetMieCoreAlgoPars_from_xmltree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the Mie_Core_Algorithm_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/SNR_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Core_Algorithm_Params%SNR_Threshold,error_flag)
! this one is currently not used
!         unit=unit_SNR_Threshold)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Start_FWHM"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Core_Algorithm_Params%Start_FWHM,error_flag,&
         unit=unit_Start_FWHM)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Residual_Error_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Core_Algorithm_Params%Residual_Error_Threshold,error_flag,&
         unit=unit_Residual_Error_Threshold)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Max_Iterations_Lorentz_Fit"
    call GetIntAs_from_xml_tree(xml_tree,path,&
         Mie_Core_Algorithm_Params%Max_Iterations_Lorentz_Fit,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/FWHM_Upper_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Core_Algorithm_Params%FWHM_Upper_Threshold,error_flag,&
         unit=unit_Upper_Threshold)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/FWHM_Lower_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Core_Algorithm_Params%FWHM_Lower_Threshold,error_flag,&
         unit=unit_Lower_Threshold)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Peak_Height_Upper_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Core_Algorithm_Params%Peak_Height_Upper_Threshold,error_flag,&
         unit=unit_Peak_Height_Upper_Thresh)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Peak_Height_Lower_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Core_Algorithm_Params%Peak_Height_Lower_Threshold,error_flag,&
         unit=unit_Peak_Height_Lower_Thresh)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Peak_Location_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Core_Algorithm_Params%Peak_Location_Threshold,error_flag,&
         unit=unit_Peak_Location_Threshold)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Nonlinear_Optimization_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Core_Algorithm_Params%Nonlinear_Optimization_Thresh,error_flag,&
         unit=unit_Nonlinear_Opt_Threshold)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Max_Iterations_Nonlinear_Optimization"
    call GetIntAs_from_xml_tree(xml_tree,path,&
         Mie_Core_Algorithm_Params%Max_Iter_Nonlinear_Optimization,error_flag,&
         unit=unit_MaxIter_Nonlin_Opt_Thresh)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Num_Spectral_Sub_Samples"
    call GetIntAs_from_xml_tree(xml_tree,path,&
         Mie_Core_Algorithm_Params%Num_Spectral_Sub_Samples,error_flag,&
         unit_Num_Spectral_Sub_Samples)
    IF (error_flag .ne. no_error) return

    return

  end subroutine GetMieCoreAlgoPars_from_xmltree
    !  #]
  !-----------------------------------------------------
  subroutine Init_Corrupt_Data_Detect_Params(Corrupt_Data_Detection_Params)
    !  #[
    TYPE(Corrupt_Data_Detect_Params_type), intent(out) :: &
         Corrupt_Data_Detection_Params

    Corrupt_Data_Detection_Params%Max_Signal_Derivative      = &
         missing_indicator_IntAus
    Corrupt_Data_Detection_Params%Pixel_Saturation_Threshold = &
         missing_indicator_IntAus

  end subroutine Init_Corrupt_Data_Detect_Params
    !  #]
  subroutine AsciiWrite_Corr_Data_Det_Pars(Corrupt_Data_Detection_Params,&
                                           fileunit, prefix, error_flag)
    !  #[
    TYPE(Corrupt_Data_Detect_Params_type), &
                               intent(in)  :: Corrupt_Data_Detection_Params
    integer,                   intent(in)  :: fileunit
    character(len=*),          intent(in)  :: prefix
    integer,                   intent(out) :: error_flag

    ! local variables
    character(len=maxlen_IntAus) :: str_IntAus

    call SetIntAus_or_Missing(&
         Corrupt_Data_Detection_Params%Max_Signal_Derivative,&
         str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Max_Signal_Derivative      = "//&
         trim(str_IntAus)//" ["//unit_Max_Signal_Derivative//"]"

    call SetIntAus_or_Missing(&
         Corrupt_Data_Detection_Params%Pixel_Saturation_Threshold,&
         str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Pixel_Saturation_Threshold = "//&
         trim(str_IntAus)//" ["//unit_Pixel_Saturation_Thresh//"]"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_CorrDataDetectPars "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return
    
  end subroutine AsciiWrite_Corr_Data_Det_Pars
  !  #]
  subroutine GetCorrDataDetPars_from_xmltree(xml_tree, xml_path, &
                               Corrupt_Data_Detection_Params, error_flag)

    !  #[

    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    TYPE(Corrupt_Data_Detect_Params_Type), &
                         intent(out) :: Corrupt_Data_Detection_Params
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in GetCorrDataDetPars_from_xmltree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the Corrupt_Data_Detection_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/Max_Signal_Derivative"
    call GetIntAus_from_xml_tree(xml_tree,path,&
         Corrupt_Data_Detection_Params%Max_Signal_Derivative,error_flag,&
         unit=unit_Max_Signal_Derivative)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Pixel_Saturation_Threshold"
    call GetIntAus_from_xml_tree(xml_tree,path,&
         Corrupt_Data_Detection_Params%Pixel_Saturation_Threshold,error_flag,&
         unit=unit_Pixel_Saturation_Thresh)
    IF (error_flag .ne. no_error) return

    return

  end subroutine GetCorrDataDetPars_from_xmltree

    !  #]
  !-----------------------------------------------------
  subroutine Init_Common_Processing_Params(Common_Processing_Params)
    !  #[
    TYPE(Common_Processing_Params_type), intent(out) :: &
         Common_Processing_Params
    
    call Init_Mie_PCD_Params(Common_Processing_Params%Mie_PCD_Params)
    call Init_Mie_Core_Algorithm_Params(&
                  Common_Processing_Params%Mie_Core_Algorithm_Params)
    call Init_Mie_Core_Algorithm_Params(&
                  Common_Processing_Params%Mie_Core_Algorithm_Params_rp)
    call Init_Corrupt_Data_Detect_Params(&
                  Common_Processing_Params%Corrupt_Data_Detection_Params)

  end subroutine Init_Common_Processing_Params
    !  #]
  subroutine AsciiWrite_Common_Proc_Params(Common_Processing_Params,fileunit, &
                                           prefix, error_flag)
    !  #[
    TYPE(Common_Processing_Params_type), &
                      intent(in)  :: Common_Processing_Params
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag

    error_flag = no_error
    
    call AsciiWrite_Mie_PCD_Params(Common_Processing_Params%Mie_PCD_Params,&
         fileunit, trim(prefix)//"%Mie_PCD_Params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_Mie_Core_Algo_Params(&
         Common_Processing_Params%Mie_Core_Algorithm_Params,&
         fileunit, trim(prefix)//"%Mie_Core_Algorithm_Params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_Mie_Core_Algo_Params(&
         Common_Processing_Params%Mie_Core_Algorithm_Params_rp,&
         fileunit, trim(prefix)//"%Mie_Core_Algorithm_Params_rp", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_Corr_Data_Det_Pars(&
         Common_Processing_Params%Corrupt_Data_Detection_Params,&
         fileunit, trim(prefix)//"%Corrupt_Data_Detection_Params", error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine AsciiWrite_Common_Proc_Params
    !  #]
  subroutine Get_CommProcParams_from_xmltree(xml_tree, xml_path, &
                                      Common_Processing_Params, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    TYPE(Common_Processing_Params_type), &
                         intent(out) :: Common_Processing_Params
    integer,             intent(out) :: error_flag

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_CommProcParams_from_xmltree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the Common_Processing_Params XML elements
    !------------------------------

    call Get_Mie_PCD_Params_from_xmltree(xml_tree, &
         trim(xml_path)//"/Mie_PCD_Params", &
         Common_Processing_Params%Mie_PCD_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call GetMieCoreAlgoPars_from_xmltree(xml_tree, &
         trim(xml_path)//"/Mie_Core_Algorithm_Params", &
         Common_Processing_Params%Mie_Core_Algorithm_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call GetCorrDataDetPars_from_xmltree(xml_tree, &
         trim(xml_path)//"/Corrupt_Data_Detection_Params", &
         Common_Processing_Params%Corrupt_Data_Detection_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call GetMieCoreAlgoPars_from_xmltree(xml_tree, &
         trim(xml_path)//"/Mie_Core_Algorithm_Params_Reference_Pulse", &
         Common_Processing_Params%Mie_Core_Algorithm_Params_rp, error_flag)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Get_CommProcParams_from_xmltree
    !  #]
  !-----------------------------------------------------
  subroutine init_SNR_Threshold(SNR_Threshold)
    !  #[
    TYPE(SNR_Threshold_type), intent(out) :: SNR_Threshold

    SNR_Threshold%Threshold_Value    = missing_indicator_FAdoxy
    SNR_Threshold%Altitude_Low       = missing_indicator_FAdoxy
    SNR_Threshold%Altitude_High      = missing_indicator_FAdoxy
    SNR_Threshold%Altitude_Reference = Altitude_Reference_undefined

  end subroutine init_SNR_Threshold
    !  #]
  subroutine AsciiWrite_SNR_Threshold(SNR_Threshold,fileunit,prefix,error_flag)
    !  #[
    TYPE(SNR_Threshold_type), intent(in) :: SNR_Threshold
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag

    ! local variables
    real(FAdoxy)                      :: value_FAdoxy
    character(len=maxlen_FAdoxy_full) :: str_value_FAdoxy
    character(len=256)                :: txt

    value_FAdoxy = SNR_Threshold%Threshold_Value
    call SetFAdoFull_or_Missing(value_FAdoxy,str_value_FAdoxy,error_flag)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Threshold_Value    = "//&
         trim(str_value_FAdoxy)

    value_FAdoxy = SNR_Threshold%Altitude_Low
    call SetFAdoFull_or_Missing(value_FAdoxy,str_value_FAdoxy,error_flag)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Altitude_Low       = "//&
         trim(str_value_FAdoxy)

    value_FAdoxy = SNR_Threshold%Altitude_High
    call SetFAdoFull_or_Missing(value_FAdoxy,str_value_FAdoxy,error_flag)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Altitude_High      = "//&
         trim(str_value_FAdoxy)

    call Get_Altitude_Reference_txt(SNR_Threshold%Altitude_Reference,&
                                    txt,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Altitude_Reference = "//trim(txt)

    return

999 call logmsg(log_error,"ERROR in write_SNR_Threshold "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_SNR_Threshold
    !  #]
  subroutine Get_Altitude_Reference_Txt(Altitude_Reference,txt,error_flag)
    !  #[
    integer(IntAuc),  intent(in)  :: Altitude_Reference
    character(len=*), intent(out) :: txt
    integer,          intent(out) :: error_flag
    
    error_flag = no_error
    txt(:) = ' '

    select case(Altitude_Reference)
    case(Altitude_Reference_undefined)
       txt = "undefined"
    case(Altitude_Reference_DEM)
       txt = "DEM" 
    case(Altitude_Reference_Geoid)
       txt = "Geoid"
    case default
       call logmsg(log_error,"ERROR in Get_Altitude_Reference_Txt "//&
            "unknown enum value for Altitude_Reference")
       error_flag = error_reading_file
       return
    end select

  end subroutine Get_Altitude_Reference_Txt
    !  #]
  subroutine Get_Altitude_Reference_Code(txt,Altitude_Reference,error_flag)
    !  #[
    character(len=*), intent(in)  :: txt
    integer(IntAuc),  intent(out) :: Altitude_Reference
    integer,          intent(out) :: error_flag
    
    error_flag = no_error
    Altitude_Reference = Altitude_Reference_undefined

    select case(trim(txt))
    case("undefined")
       Altitude_Reference = Altitude_Reference_undefined
    case("DEM")
       Altitude_Reference = Altitude_Reference_DEM
    case("Geoid")
       Altitude_Reference = Altitude_Reference_Geoid
    case default
       call logmsg(log_error,"ERROR in Get_Altitude_Reference_Code "//&
            "unknown text value for Altitude_Reference: "//trim(txt))
       error_flag = error_reading_file
       return
    end select

  end subroutine Get_Altitude_Reference_Code
    !  #]
  subroutine get_SNR_Threshold_from_xml_tree(xml_tree, xml_path, &
                                             SNR_Threshold, error_flag)
    !  #[
    TYPE(xml_node_type),      pointer     :: xml_tree
    character(len=*),         intent(in)  :: xml_path
    TYPE(SNR_Threshold_Type), intent(out) :: SNR_Threshold
    integer,                  intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path
    character(len=max_str_len)  :: text
    !character(len=max_str_len)  :: attr_name
    !character(len=max_str_len)  :: attr_value

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in get_SNR_Threshold_from_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    path = trim(xml_path)//"/Threshold_Value"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
                                 SNR_Threshold%Threshold_Value,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Altitude_Low"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
                                 SNR_Threshold%Altitude_Low,error_flag,&
                                 unit=unit_Altitude)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Altitude_High"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
                                 SNR_Threshold%Altitude_High,error_flag,&
                                 unit=unit_Altitude)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Altitude_Reference"
    call xml_node_get_string(xml_tree, path, text, error_flag)
    IF (error_flag .ne. no_error) return

    call Get_Altitude_Reference_Code(text,SNR_Threshold%Altitude_Reference,&
                                     error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine get_SNR_Threshold_from_xml_tree
    !  #]
  !-----------------------------------------------------
  subroutine Init_Mie_Algorithm_Params(Mie_Algorithm_Params)
    !  #[
    TYPE(Mie_Algorithm_Params_type), intent(out) :: Mie_Algorithm_Params

    Mie_Algorithm_Params%Copy_L1B_Mie_Core_Algo_Params   = .false.
    Mie_Algorithm_Params%Copy_MieCoreAlgParams_to_IntRef = .false.
    Mie_Algorithm_Params%Mie_Height_Assignment_Method    = &
         Mie_HghtAss_Meth_Undefined
    Mie_Algorithm_Params%Mie_Height_Weight_Upper         = &
         missing_indicator_FAdoxy
    Mie_Algorithm_Params%Skip_Mie_Non_Linearity_Corr     = .false.
    Mie_Algorithm_Params%Extrapolate_Mie_CalibrationData = .false.
    Mie_Algorithm_Params%Use_Ref_Pulse_Zero_Freq         = .false.
    Mie_Algorithm_Params%Use_Meas_Zero_Freq              = .false.
    Mie_Algorithm_Params%Offset_Subtr_Col20_Weight = &
         missing_indicator_FAdoxy
    nullify(Mie_Algorithm_Params%SNR_Threshold)
    Mie_Algorithm_Params%flag_clear_Mie_results_invalid = .false.
    
  end subroutine Init_Mie_Algorithm_Params
    !  #]
  subroutine AsciiWrite_Mie_Algorithm_Params(Mie_Algorithm_Params, &
                                             fileunit, prefix, error_flag)
    !  #[
    TYPE(Mie_Algorithm_Params_type), &
                      intent(in)  :: Mie_Algorithm_Params
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag

    ! local variables
    real(FAdoxy)                      :: value_FAdoxy
    character(len=maxlen_FAdoxy_full) :: str_value_FAdoxy
    character(len=256)                :: txt, i_txt
    integer                           :: i,num_thresholds

    IF (Mie_Algorithm_Params%Copy_L1B_Mie_Core_Algo_Params) THEN
       txt = "true"
    ELSE
       txt = "false"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Copy_L1B_Mie_Core_Algo_Params    = "//trim(txt)

    IF (Mie_Algorithm_Params%Copy_MieCoreAlgParams_to_IntRef) THEN
       txt = "true"
    ELSE
       txt = "false"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Copy_MieCoreAlgParams_to_IntRef = "//trim(txt)

    call Get_Mie_Height_Assignm_Meth_Txt(&
              Mie_Algorithm_Params%Mie_Height_Assignment_Method,&
              txt, error_flag)

    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Height_Assignment_Method     = "//trim(txt)

    write(fileunit,"(a)",err=999) "REALACC(12)"
    
    value_FAdoxy = Mie_Algorithm_Params%Mie_Height_Weight_Upper
    call SetFAdoFull_or_Missing(value_FAdoxy,str_value_FAdoxy,error_flag)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Height_Weight_Upper          = "//&
         trim(str_value_FAdoxy)
    write(fileunit,"(a)",err=999) "ENDREALACC"

    IF (Mie_Algorithm_Params%Skip_Mie_Non_Linearity_Corr) THEN
       txt = "true"
    ELSE
       txt = "false"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Skip_Mie_Non_Linearity_Corr      = "//trim(txt)

    IF (Mie_Algorithm_Params%Extrapolate_Mie_CalibrationData) THEN
       txt = "true"
    ELSE
       txt = "false"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Extrapolate_Mie_Calibration_Data = "//trim(txt)

    IF (Mie_Algorithm_Params%Use_Ref_Pulse_Zero_Freq) THEN
       txt = "true"
    ELSE
       txt = "false"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Use_Ref_Pulse_Zero_Freq          = "//trim(txt)

    IF (Mie_Algorithm_Params%Use_Meas_Zero_Freq) THEN
       txt = "true"
    ELSE
       txt = "false"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Use_Meas_Zero_Freq               = "//trim(txt)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    value_FAdoxy = Mie_Algorithm_Params%Offset_Subtr_Col20_Weight
    call SetFAdoFull_or_Missing(value_FAdoxy,str_value_FAdoxy,error_flag)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Offset_Subtr_Col20_Weight        = "//&
         trim(str_value_FAdoxy)

    if (associated(Mie_Algorithm_Params%SNR_Threshold)) then
       num_thresholds = size(Mie_Algorithm_Params%SNR_Threshold)
       do i=1,num_thresholds
          write(i_txt,*,err=998) i
          call AsciiWrite_SNR_Threshold(Mie_Algorithm_Params%SNR_Threshold(i),&
                              fileunit,&
                              prefix=trim(prefix)//"%SNR_Threshold("//&
                              trim(adjustl(i_txt))//")",&
                              error_flag=error_flag)
          if (error_flag .ne. no_error) return
       end do
    else
       write(fileunit,"(a)",err=999) &
         trim(prefix)//"%SNR_Threshold                    = "//&
         "[seems not associated]"
    end if

    write(fileunit,"(a)",err=999) "ENDREALACC"

    IF (Mie_Algorithm_Params%flag_clear_Mie_results_invalid) THEN
       txt = "true"
    ELSE
       txt = "false"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flag_clear_Mie_results_invalid = "//trim(txt)

    return

998 call logmsg(log_error,"ERROR in AsciiWrite_Mie_Algorithm_Params "//&
                          "could not convert integer to string...")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWrite_Mie_Algorithm_Params "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_Mie_Algorithm_Params
    !  #]
  subroutine Get_Mie_Height_Assignm_Meth_Txt(&
                  Mie_Height_Assignment_Method, txt, error_flag)
    !  #[
    integer(IntAuc),  intent(in)  :: Mie_Height_Assignment_Method
    character(len=*), intent(out) :: txt
    integer,          intent(out) :: error_flag
    
    error_flag = no_error
    txt(:) = ' '
    
    select case(Mie_Height_Assignment_Method)
    case(Mie_HghtAss_Meth_Undefined)
       txt = "undefined_height_assignment_method"
    case(Mie_HghtAss_Meth_UseFixedWeight)
       txt = "use_fixed_weight"
    case default
       call logmsg(log_error,"ERROR in Get_Mie_Height_Assignm_Meth_Txt "//&
            "unknown enum value for Mie_Height_Assignment_Method")
       error_flag = error_reading_file
       return
    end select
    
  end subroutine Get_Mie_Height_Assignm_Meth_Txt
    !  #]
  subroutine Get_Mie_HeightAssignm_Meth_Code(txt, &
                  Mie_Height_Assignment_Method, error_flag)
    !  #[
    character(len=*), intent(in)  :: txt
    integer(IntAuc),  intent(out) :: Mie_Height_Assignment_Method
    integer,          intent(out) :: error_flag
    
    error_flag = no_error
    Mie_Height_Assignment_Method = Mie_HghtAss_Meth_Undefined
        
    select case(trim(txt))
    case("undefined")
       Mie_Height_Assignment_Method = Mie_HghtAss_Meth_Undefined
    case("use_fixed_weight")
       Mie_Height_Assignment_Method = Mie_HghtAss_Meth_UseFixedWeight
    case default
       call logmsg(log_error,"ERROR in Get_Mie_HeightAssignm_Meth_Code "//&
            "unknown text value for Mie_Height_Assignment_Method. "//&
            "Allowed values are: [use_fixed_weight|undefined]")
       error_flag = error_reading_file
       return
    end select
    
  end subroutine Get_Mie_HeightAssignm_Meth_Code
    !  #]
  subroutine Get_Mie_Alg_Pars_from_xml_tree(xml_tree, xml_path, &
                                            Mie_Algorithm_Params, error_flag)
    !  #[
    TYPE(xml_node_type),             pointer     :: xml_tree
    character(len=*),                intent(in)  :: xml_path
    TYPE(Mie_Algorithm_Params_Type), intent(out) :: Mie_Algorithm_Params
    integer,                         intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path, tpath
    character(len=max_str_len)  :: text, i_txt
    character(len=max_str_len)  :: attr_name
    character(len=max_str_len)  :: attr_value
    integer                     :: i, num_thresholds
    integer                     :: status

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_Mie_Alg_Pars_from_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the Mie_Algorithm_Params XML elements
    !------------------------------
    path = trim(xml_path)//"/Copy_L1B_Mie_Core_Algorithm_Params"
    call GetBoolean_from_xml_tree(xml_tree,path,&
             Mie_Algorithm_Params%Copy_L1B_Mie_Core_Algo_Params,error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Copy_MieCoreAlgParams_to_IntRef"
    call GetBoolean_from_xml_tree(xml_tree,path,&
         Mie_Algorithm_Params%Copy_MieCoreAlgParams_to_IntRef, error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Mie_Height_Assignment_Method"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return

    call Get_Mie_HeightAssignm_Meth_Code(text, &
             Mie_Algorithm_Params%Mie_Height_Assignment_Method, error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Mie_Height_Weight_Upper"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
             Mie_Algorithm_Params%Mie_Height_Weight_Upper,error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Skip_Mie_Non_Linearity_Correction"
    call GetBoolean_from_xml_tree(xml_tree,path,&
             Mie_Algorithm_Params%Skip_Mie_Non_Linearity_Corr,error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Extrapolate_Mie_Calibration_Data"
    call GetBoolean_from_xml_tree(xml_tree,path,&
             Mie_Algorithm_Params%Extrapolate_Mie_CalibrationData,error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/Use_Ref_Pulse_Zero_Freq"
    call GetBoolean_from_xml_tree(xml_tree,path,&
             Mie_Algorithm_Params%Use_Ref_Pulse_Zero_Freq,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Use_Meas_Zero_Freq"
    call GetBoolean_from_xml_tree(xml_tree,path,&
             Mie_Algorithm_Params%Use_Meas_Zero_Freq,error_flag)
    IF (error_flag .ne. no_error) return
   
    path = trim(xml_path)//"/Offset_Subtraction_Col20_Weight"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
             Mie_Algorithm_Params%Offset_Subtr_Col20_Weight,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/List_of_SNR_Thresholds"
    attr_name = "count"
    call xml_tree_read_string_attribute(xml_tree,path,attr_name,&
                                        attr_value,error_flag)
    read(attr_value,*,err=999) num_thresholds
    allocate(Mie_Algorithm_Params%SNR_Threshold(num_thresholds),STAT=status)
    if (status .ne. 0) then
       call logmsg(log_error,"ALLOCATION ERROR in "//&
                             "Get_Mie_Alg_Pars_from_xml_tree")
       error_flag = error_allocate
       return
    end if

    do i=1,num_thresholds
       write(i_txt,*,err=998) i
       tpath=trim(path)//"/SNR_Threshold["//trim(adjustl(i_txt))//"]"

       call init_SNR_Threshold(Mie_Algorithm_Params%SNR_Threshold(i))

       call get_SNR_Threshold_from_xml_tree(xml_tree, tpath, &
                                Mie_Algorithm_Params%SNR_Threshold(i),&
                                error_flag)
       if (error_flag .ne. no_error) return
    end do

    path = trim(xml_path)//"/Flag_Clear_Mie_Results_Invalid"
    call GetBoolean_from_xml_tree(xml_tree,path,&
            Mie_Algorithm_Params%flag_clear_Mie_results_invalid, error_flag)
    IF (error_flag .ne. no_error) return
    
    return

998 call logmsg(log_error,"ERROR in Get_Mie_Alg_Pars_from_xml_tree "//&
                          "could not convert integer to string...")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in Get_Mie_Alg_Pars_from_xml_tree"//&
                          "could not convert attribute value to integer: ["//&
                          trim(attr_value)//"]")
    error_flag = error_reading_file
    return

  end subroutine Get_Mie_Alg_Pars_from_xml_tree
    !  #]
  subroutine Delete_Mie_Algorithm_Params(Mie_Algorithm_Params)
    !  #[
    TYPE(Mie_Algorithm_Params_Type), intent(inout) :: Mie_Algorithm_Params

    if (associated(Mie_Algorithm_Params%SNR_Threshold)) then
       deallocate(Mie_Algorithm_Params%SNR_Threshold)
    end if

  end subroutine Delete_Mie_Algorithm_Params
    !  #]
  !-----------------------------------------------------
  subroutine Init_RBC_Algorithm_Params(RBC_Algorithm_Params)
    !  #[
    TYPE(RBC_Algorithm_Params_type), intent(out) :: RBC_Algorithm_Params

    RBC_Algorithm_Params%Rayleigh_Height_Assignm_Method = &
         Rayl_HghtAssMeth_Undefined
    RBC_Algorithm_Params%Rayleigh_Height_Weight_Upper = &
         missing_indicator_FAdoxy
    RBC_Algorithm_Params%Do_Mie_Decontamination = .false.
    RBC_Algorithm_Params%flag_cloud_Rayl_results_invalid = .false.
    
    RBC_Algorithm_Params%LOS_min = missing_indicator_FAdoxy
    RBC_Algorithm_Params%LOS_max = missing_indicator_FAdoxy
    RBC_Algorithm_Params%LOS_ref_min = missing_indicator_FAdoxy
    RBC_Algorithm_Params%LOS_ref_max = missing_indicator_FAdoxy
    RBC_Algorithm_Params%dLOSdR_min = missing_indicator_FAdoxy
    RBC_Algorithm_Params%dLOSdR_max = missing_indicator_FAdoxy
    RBC_Algorithm_Params%dLOSdT_min = missing_indicator_FAdoxy
    RBC_Algorithm_Params%dLOSdT_max = missing_indicator_FAdoxy
    RBC_Algorithm_Params%dLOSdP_min = missing_indicator_FAdoxy
    RBC_Algorithm_Params%dLOSdP_max = missing_indicator_FAdoxy
    RBC_Algorithm_Params%dLOSdrho_min = missing_indicator_FAdoxy
    RBC_Algorithm_Params%dLOSdrho_max = missing_indicator_FAdoxy

  end subroutine Init_RBC_Algorithm_Params
    !  #]
  subroutine AsciiWrite_RBC_Algorithm_Params(RBC_Algorithm_Params, &
                                             fileunit, prefix, error_flag)
    !  #[
    TYPE(RBC_Algorithm_Params_type), &
                      intent(in)  :: RBC_Algorithm_Params
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag

    ! local variables
    real(FAdoxy)                      :: value_FAdoxy
    character(len=maxlen_FAdoxy_full) :: str_value_FAdoxy
    character(len=256)                :: txt

    call Get_Rayl_HeightAssignm_Meth_Txt(&
              RBC_Algorithm_Params%Rayleigh_Height_Assignm_Method,&
              txt, error_flag)

    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_Height_Assignm_Method = "//trim(txt)

    write(fileunit,"(a)",err=999) "REALACC(12)"
    
    value_FAdoxy = RBC_Algorithm_Params%Rayleigh_Height_Weight_Upper
    call SetFAdoFull_or_Missing(value_FAdoxy,str_value_FAdoxy,error_flag)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_Height_Weight_Upper   = "//&
         trim(str_value_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    IF (RBC_Algorithm_Params%Do_Mie_Decontamination) THEN
       txt = "true"
    ELSE
       txt = "false"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Do_Mie_Decontamination         = "//trim(txt)

    IF (RBC_Algorithm_Params%flag_cloud_Rayl_results_invalid) THEN
       txt = "true"
    ELSE
       txt = "false"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flag_cloud_Rayl_results_invalid = "//trim(txt)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    value_FAdoxy = RBC_Algorithm_Params%LOS_min
    call SetFAdoFull_or_Missing(value_FAdoxy,str_value_FAdoxy,error_flag)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%LOS_min   = "//&
         trim(str_value_FAdoxy)//&
         " ["//trim(unit_LOS)//"]"

    value_FAdoxy = RBC_Algorithm_Params%LOS_max
    call SetFAdoFull_or_Missing(value_FAdoxy,str_value_FAdoxy,error_flag)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%LOS_max   = "//&
         trim(str_value_FAdoxy)//&
         " ["//trim(unit_LOS)//"]"

    value_FAdoxy = RBC_Algorithm_Params%LOS_ref_min
    call SetFAdoFull_or_Missing(value_FAdoxy,str_value_FAdoxy,error_flag)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%LOS_ref_min   = "//&
         trim(str_value_FAdoxy)//&
         " ["//trim(unit_LOS)//"]"

    value_FAdoxy = RBC_Algorithm_Params%LOS_ref_max
    call SetFAdoFull_or_Missing(value_FAdoxy,str_value_FAdoxy,error_flag)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%LOS_ref_max   = "//&
         trim(str_value_FAdoxy)//&
         " ["//trim(unit_LOS)//"]"

    value_FAdoxy = RBC_Algorithm_Params%dLOSdR_min
    call SetFAdoFull_or_Missing(value_FAdoxy,str_value_FAdoxy,error_flag)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%dLOSdR_min   = "//&
         trim(str_value_FAdoxy)//&
         " ["//trim(unit_LOS)//"]"

    value_FAdoxy = RBC_Algorithm_Params%dLOSdR_max
    call SetFAdoFull_or_Missing(value_FAdoxy,str_value_FAdoxy,error_flag)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%dLOSdR_max   = "//&
         trim(str_value_FAdoxy)//&
         " ["//trim(unit_LOS)//"]"

    value_FAdoxy = RBC_Algorithm_Params%dLOSdT_min
    call SetFAdoFull_or_Missing(value_FAdoxy,str_value_FAdoxy,error_flag)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%dLOSdT_min   = "//&
         trim(str_value_FAdoxy)//&
         " ["//trim(unit_dLOS_dT)//"]"

    value_FAdoxy = RBC_Algorithm_Params%dLOSdT_max
    call SetFAdoFull_or_Missing(value_FAdoxy,str_value_FAdoxy,error_flag)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%dLOSdT_max   = "//&
         trim(str_value_FAdoxy)//&
         " ["//trim(unit_dLOS_dT)//"]"

    value_FAdoxy = RBC_Algorithm_Params%dLOSdP_min
    call SetFAdoFull_or_Missing(value_FAdoxy,str_value_FAdoxy,error_flag)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%dLOSdP_min   = "//&
         trim(str_value_FAdoxy)//&
         " ["//trim(unit_dLOS_dP)//"]"

    value_FAdoxy = RBC_Algorithm_Params%dLOSdP_max
    call SetFAdoFull_or_Missing(value_FAdoxy,str_value_FAdoxy,error_flag)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%dLOSdP_max   = "//&
         trim(str_value_FAdoxy)//&
         " ["//trim(unit_dLOS_dP)//"]"

    value_FAdoxy = RBC_Algorithm_Params%dLOSdrho_min
    call SetFAdoFull_or_Missing(value_FAdoxy,str_value_FAdoxy,error_flag)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%dLOSdrho_min   = "//&
         trim(str_value_FAdoxy)//&
         " ["//trim(unit_LOS)//"]"

    value_FAdoxy = RBC_Algorithm_Params%dLOSdrho_max
    call SetFAdoFull_or_Missing(value_FAdoxy,str_value_FAdoxy,error_flag)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%dLOSdrho_max   = "//&
         trim(str_value_FAdoxy)//&
         " ["//trim(unit_LOS)//"]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_RBC_Algorithm_Params "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_RBC_Algorithm_Params
    !  #]
  subroutine Get_Rayl_HeightAssignm_Meth_Txt(&
                 Rayl_Height_Assignment_Method, txt, error_flag)
    !  #[
    integer(IntAuc),  intent(in)  :: Rayl_Height_Assignment_Method
    character(len=*), intent(out) :: txt
    integer,          intent(out) :: error_flag
    
    error_flag = no_error
    txt(:) = ' '
    
    select case(Rayl_Height_Assignment_Method)
    case(Rayl_HghtAssMeth_Undefined)
       txt = "undefined_height_assignment_method"
    case(Rayl_HghtAssMeth_UseFixedWeight)
       txt = "use_fixed_weight"
    case(Rayl_HghtAssMeth_Calc_From_P_T)
       txt = "calculate_from_pressure_and_temperature"
    case(Rayl_HghtAssMeth_Climatological)
       txt = "calculate_from_climatological_beta_m"
    case default
       call logmsg(log_error,"ERROR in Get_Rayl_HeightAssignm_Meth_Txt "//&
            "unknown enum value for Rayl_Height_Assignment_Method")
       error_flag = error_reading_file
       return
    end select
    
  end subroutine Get_Rayl_HeightAssignm_Meth_Txt
    !  #]
  subroutine Get_Rayl_HeightAssignmMeth_Code(txt, &
                 Rayl_Height_Assignment_Method, error_flag)
    !  #[
    character(len=*), intent(in)  :: txt
    integer(IntAuc),  intent(out) :: Rayl_Height_Assignment_Method
    integer,          intent(out) :: error_flag
    
    error_flag = no_error
    Rayl_Height_Assignment_Method = Rayl_HghtAssMeth_Undefined
        
    select case(txt)
    case("undefined")
       Rayl_Height_Assignment_Method = Rayl_HghtAssMeth_Undefined
    case("use_fixed_weight")
       Rayl_Height_Assignment_Method = Rayl_HghtAssMeth_UseFixedWeight
    case("calculate_from_pressure_and_temperature")
       Rayl_Height_Assignment_Method = Rayl_HghtAssMeth_Calc_From_P_T
    case("calculate_from_climatological_beta_m")
       Rayl_Height_Assignment_Method = Rayl_HghtAssMeth_Climatological
    case default
       call logmsg(log_error,"ERROR in Get_Rayl_HeightAssignmMeth_Code "//&
            "unknown text value for Rayl_Height_Assignment_Method. "//&
            "Allowed values are: [use_fixed_height|"//&
            "calculate_from_pressure_and_temperature|"//&
            "calculate_from_climatological_beta_m|"//&
            "undefined]")
       error_flag = error_reading_file
       return
    end select
    
  end subroutine Get_Rayl_HeightAssignmMeth_Code
    !  #]
  subroutine Get_RBC_Alg_Pars_from_xml_tree(xml_tree, xml_path, &
                                            RBC_Algorithm_Params, error_flag)
    !  #[
    TYPE(xml_node_type),             pointer     :: xml_tree
    character(len=*),                intent(in)  :: xml_path
    TYPE(RBC_Algorithm_Params_Type), intent(out) :: RBC_Algorithm_Params
    integer,                         intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path
    character(len=max_str_len)  :: text

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_RBC_Alg_Pars_from_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the RBC_Algorithm_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/Rayleigh_Height_Assignment_Method"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return

    call Get_Rayl_HeightAssignmMeth_Code(text, &
             RBC_Algorithm_Params%Rayleigh_Height_Assignm_Method, error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Rayleigh_Height_Weight_Upper"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
            RBC_Algorithm_Params%Rayleigh_Height_Weight_Upper,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Do_Mie_Decontamination"
    call GetBoolean_from_xml_tree(xml_tree,path,&
            RBC_Algorithm_Params%Do_Mie_Decontamination,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Flag_Cloudy_Rayleigh_Results_Invalid"
    call GetBoolean_from_xml_tree(xml_tree,path,&
            RBC_Algorithm_Params%flag_cloud_Rayl_results_invalid,error_flag)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/LOS_min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
            RBC_Algorithm_Params%LOS_min,error_flag, unit=unit_LOS)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/LOS_max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
            RBC_Algorithm_Params%LOS_max,error_flag, unit=unit_LOS)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/LOS_ref_min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
            RBC_Algorithm_Params%LOS_ref_min,error_flag, unit=unit_LOS)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/LOS_ref_max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
            RBC_Algorithm_Params%LOS_ref_max,error_flag, unit=unit_LOS)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/dLOSdR_min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
            RBC_Algorithm_Params%dLOSdR_min,error_flag, unit=unit_LOS)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/dLOSdR_max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
            RBC_Algorithm_Params%dLOSdR_max,error_flag, unit=unit_LOS)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/dLOSdT_min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
            RBC_Algorithm_Params%dLOSdT_min,error_flag, unit=unit_dLOS_dT)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/dLOSdT_max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
            RBC_Algorithm_Params%dLOSdT_max,error_flag, unit=unit_dLOS_dT)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/dLOSdP_min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
            RBC_Algorithm_Params%dLOSdP_min,error_flag, unit=unit_dLOS_dP)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/dLOSdP_max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
            RBC_Algorithm_Params%dLOSdP_max,error_flag, unit=unit_dLOS_dP)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/dLOSdrho_min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
            RBC_Algorithm_Params%dLOSdrho_min,error_flag, unit=unit_LOS)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/dLOSdrho_max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
            RBC_Algorithm_Params%dLOSdrho_max,error_flag, unit=unit_LOS)
    IF (error_flag .ne. no_error) return

  end subroutine Get_RBC_Alg_Pars_from_xml_tree
    !  #]
  !-----------------------------------------------------
  subroutine Get_Matchup_Method_Txt(Matchup_Method,txt,error_flag)
    !  #[
    integer(IntAuc),    intent(in)  :: Matchup_Method
    character(len=256), intent(out) :: txt
    integer,            intent(out) :: error_flag

    txt(:) = ' '
    error_flag = no_error

    select case (Matchup_Method)
    case (Matchup_Method_undefined)
       txt = "Undefined"
    case (Matchup_Dummy)
       txt = "Dummy"
    case (Matchup_Nearest_Neighbour)
       txt = "Nearest_Neighbour"
    case default
       call logmsg(log_error,"ERROR in Get_Matchup_Method_Txt "//&
            "unknown enum value for Matchup_Method")
       error_flag = error_programming
       return
    end select

  end subroutine Get_Matchup_Method_txt
    !  #]
  subroutine Get_Matchup_Method_Code(txt,Matchup_Method,error_flag)
    !  #[
    character(len=256), intent(in)  :: txt
    integer(IntAuc),    intent(out) :: Matchup_Method
    integer,            intent(out) :: error_flag

    Matchup_Method = Matchup_Method_undefined
    error_flag = no_error

    select case (trim(txt))
    case ("Undefined")
       Matchup_Method = Matchup_Method_undefined
    case ("Dummy")
       Matchup_Method = Matchup_Dummy
    case ("Nearest_Neighbour")
       Matchup_Method = Matchup_Nearest_Neighbour 
    case default
       call logmsg(log_error,"ERROR in Get_Matchup_Method_Code():"//&
            "unexpected value ["//&
            trim(txt)//"] for Matchup_Method")
       error_flag = error_reading_file
       return
    end select

  end subroutine Get_Matchup_Method_Code
    !  #]
  !-----------------------------------------------------
  subroutine Init_AMD_Matchup_Params(AMD_Matchup_Params)
    !  #[
    TYPE(AMD_Matchup_Params_type), intent(out) :: AMD_Matchup_Params

    AMD_Matchup_Params%Matchup_Method         = Matchup_Method_undefined
    AMD_Matchup_Params%Max_Allowed_Time_Diff  = 0
    AMD_Matchup_Params%Max_Allowed_Distance   = 0
    AMD_Matchup_Params%Max_Analysis_Time_Diff = 0
    
  end subroutine Init_AMD_Matchup_Params
    !  #]

  subroutine AsciiWrite_AMD_Matchup_Params(AMD_Matchup_Params, &
                                           fileunit, prefix, error_flag)
    !  #[
    TYPE(AMD_Matchup_Params_type), &
                      intent(in)  :: AMD_Matchup_Params
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag

    ! local variables
    character(len=256)           :: txt
    character(len=maxlen_IntAul) :: str_IntAul

    call Get_Matchup_Method_Txt(AMD_Matchup_Params%Matchup_Method,txt,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Matchup_Method        = "//trim(txt)

    call SetIntAul_or_Missing(AMD_Matchup_Params%Max_Allowed_Time_Diff,&
                              str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Max_Allowed_Time_Diff = "//trim(str_IntAul)//&
         " ["//trim(unit_Coll_Time_Diff)//"]"

    call SetIntAul_or_Missing(AMD_Matchup_Params%Max_Allowed_Distance,&
                              str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Max_Allowed_Distance  = "//trim(str_IntAul)//&
         " ["//trim(unit_Coll_Dist_Thresh)//"]"

    call SetIntAul_or_Missing(AMD_Matchup_Params%Max_Analysis_Time_Diff,&
                              str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Max_Analysis_Time_Diff = "//trim(str_IntAul)//&
         " ["//trim(unit_An_Time_Diff)//"]"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_AMD_Matchup_Params "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_AMD_Matchup_Params
    !  #]
  subroutine Get_AMDMatchupPars_fr_xml_tree(xml_tree, xml_path, &
                                            AMD_Matchup_Params, error_flag)
    !  #[
    TYPE(xml_node_type),           pointer     :: xml_tree
    character(len=*),              intent(in)  :: xml_path
    TYPE(AMD_Matchup_Params_Type), intent(out) :: AMD_Matchup_Params
    integer,                       intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path
    character(len=max_str_len)  :: text

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_AMDMatchupPars_fr_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the AMD_Matchup_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/Matchup_Method"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return

    call Get_Matchup_Method_Code(text,AMD_Matchup_Params%Matchup_Method,&
                                 error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Max_Allowed_Time_Diff"
    call GetIntAul_from_xml_tree(xml_tree,path,&
         AMD_Matchup_Params%Max_Allowed_Time_Diff,error_flag,&
         unit=unit_Coll_Time_Diff)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Max_Allowed_Distance"
    call GetIntAul_from_xml_tree(xml_tree,path,&
         AMD_Matchup_Params%Max_Allowed_Distance,error_flag,&
         unit=unit_Coll_Dist_Thresh)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Max_Analysis_Time_Diff"
    call GetIntAul_from_xml_tree(xml_tree,path,&
         AMD_Matchup_Params%Max_Analysis_Time_Diff,error_flag,&
         unit=unit_An_Time_Diff)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Get_AMDMatchupPars_fr_xml_tree
    !  #]
  !-----------------------------------------------------
  subroutine Init_CLM_Matchup_Params(CLM_Matchup_Params)
    !  #[
    TYPE(CLM_Matchup_Params_type), intent(out) :: CLM_Matchup_Params

    CLM_Matchup_Params%Matchup_Method = Matchup_Method_undefined

  end subroutine Init_CLM_Matchup_Params
    !  #]
  subroutine AsciiWrite_CLM_Matchup_Params(CLM_Matchup_Params, &
                                           fileunit, prefix, error_flag)
    !  #[
    TYPE(CLM_Matchup_Params_type), &
                      intent(in)  :: CLM_Matchup_Params
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag

    ! local variables
    character(len=256)           :: txt

    call Get_Matchup_Method_Txt(CLM_Matchup_Params%Matchup_Method,txt,&
                                error_flag)
    if (error_flag .ne. no_error) return

    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Matchup_Method        = "//trim(txt)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_CLM_Matchup_Params "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_CLM_Matchup_Params
    !  #]
  subroutine Get_CLMMatchupPars_fr_xml_tree(xml_tree, xml_path, &
                                            CLM_Matchup_Params, error_flag)
    !  #[
    TYPE(xml_node_type),           pointer     :: xml_tree
    character(len=*),              intent(in)  :: xml_path
    TYPE(CLM_Matchup_Params_Type), intent(out) :: CLM_Matchup_Params
    integer,                       intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path
    character(len=max_str_len)  :: text

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_CLMMatchupPars_fr_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the CLM_Matchup_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/Matchup_Method"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return

    call Get_Matchup_Method_Code(text,CLM_Matchup_Params%Matchup_Method,&
                                 error_flag)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Get_CLMMatchupPars_fr_xml_tree
    !  #]
  !-----------------------------------------------------
  subroutine Init_ZWC_Params(ZWC_Params)
    !  #[
    TYPE(ZWC_Params_type), intent(out) :: ZWC_Params

    ZWC_Params%ZWC_scheme_Mie                  = ZWC_scheme_undefined
    ZWC_Params%ZWC_scheme_Rayleigh             = ZWC_scheme_undefined
    ZWC_Params%mie_ground_corr_weighting       = missing_indicator_FAdoxy
    ZWC_Params%mie_HBE_ground_corr_weighting   = missing_indicator_FAdoxy
    ZWC_Params%rayleigh_ground_corr_weighting  = missing_indicator_FAdoxy
    ZWC_Params%rayl_HBE_ground_corr_weighting  = missing_indicator_FAdoxy
    ZWC_Params%mie_rayl_ground_corr_weighting  = missing_indicator_FAdoxy
    ZWC_Params%mie_rayl_HBE_ground_corr_wghtng = missing_indicator_FAdoxy
    ZWC_Params%mie_rayl_ground_corr_offset     = missing_indicator_FAdoxy

  end subroutine Init_ZWC_Params
    !  #]
  subroutine AsciiWrite_ZWC_Params(ZWC_Params, &
                                   fileunit, prefix, error_flag)
    !  #[
    TYPE(ZWC_Params_type), intent(in)  :: ZWC_Params
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag

    ! local variables
    character(len=256) :: txt
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy

    write(fileunit,"(a)",err=999) "REALACC(12)"

    select case (ZWC_Params%ZWC_scheme_Mie)
    case(ZWC_scheme_undefined)
       txt = "undefined"
    case(ZWC_scheme_use_total_L1B_corr)
       txt = "use total L1B correction"
    case(ZWC_scheme_copy_L1B_settings)
       txt = "copy L1B settings"
    case(ZWC_scheme_use_L2B_settings)
       txt = "use L2B settings"
    case default
       txt = "undefined scheme (this should never happen!"
    end select

    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%ZWC_scheme_Mie                  = "//trim(txt)

    select case (ZWC_Params%ZWC_scheme_Rayleigh)
    case(ZWC_scheme_undefined)
       txt = "undefined"
    case(ZWC_scheme_use_total_L1B_corr)
       txt = "use total L1B correction"
    case(ZWC_scheme_copy_L1B_settings)
       txt = "copy L1B settings"
    case(ZWC_scheme_use_L2B_settings)
       txt = "use L2B settings"
    case default
       txt = "undefined scheme (this should never happen!"
    end select

    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%ZWC_scheme_Rayleigh             = "//trim(txt)

    call SetFAdoFull_or_Missing(ZWC_Params%mie_ground_corr_weighting,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%mie_ground_corr_weighting       = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(ZWC_Params%mie_HBE_ground_corr_weighting,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%mie_HBE_ground_corr_weighting   = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(ZWC_Params%rayleigh_ground_corr_weighting,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%rayleigh_ground_corr_weighting  = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(ZWC_Params%rayl_HBE_ground_corr_weighting,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%rayl_HBE_ground_corr_weighting  = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(ZWC_Params%mie_rayl_ground_corr_weighting,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%mie_rayl_ground_corr_weighting  = "//trim(str_FAdoxy)


    call SetFAdoFull_or_Missing(ZWC_Params%mie_rayl_HBE_ground_corr_wghtng,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%mie_rayl_HBE_ground_corr_wghtng = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(ZWC_Params%mie_rayl_ground_corr_offset,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%mie_rayl_ground_corr_offset     = "//&
         trim(str_FAdoxy)//" ["//trim(unit_ground_correction)//"]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_ZWC_Params "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_ZWC_Params
    !  #]
  subroutine Get_ZWC_Params_from_xml_tree(xml_tree, xml_path, &
                                          ZWC_Params, error_flag)
    !  #[
    TYPE(xml_node_type),   pointer     :: xml_tree
    character(len=*),      intent(in)  :: xml_path
    TYPE(ZWC_Params_Type), intent(out) :: ZWC_Params
    integer,               intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path
    character(len=max_str_len)  :: text

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_ZWC_Params_from_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the ZWC_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/ZWC_Scheme_Mie"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    select case(trim(text))
    case("ZWC_scheme_use_total_L1B_correction") 
       ZWC_Params%ZWC_scheme_Mie = ZWC_scheme_use_total_L1B_corr
    case("ZWC_scheme_copy_L1B_settings") 
       ZWC_Params%ZWC_scheme_Mie = ZWC_scheme_copy_L1B_settings
    case("ZWC_scheme_use_L2B_settings") 
       ZWC_Params%ZWC_scheme_Mie = ZWC_scheme_use_L2B_settings
    case default
       call logmsg(log_error,"ERROR in Get_ZWC_Params_from_xml_tree():"//&
            "expected a value ZWC_scheme_use_total_L1B_correction, "//&
            "ZWC_scheme_copy_L1B_settings, or ZWC_scheme_use_L2B_settings, "//&
            "but detected a value ["//&
            trim(text)//"] for item ["//trim(path)//&
            "]. Note that case is important for tagnames!")
       error_flag = error_reading_file
       return
    end select

    path = trim(xml_path)//"/ZWC_Scheme_Rayleigh"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    select case(trim(text))
    case("ZWC_scheme_use_total_L1B_correction") 
       ZWC_Params%ZWC_scheme_Rayleigh = ZWC_scheme_use_total_L1B_corr
    case("ZWC_scheme_copy_L1B_settings") 
       ZWC_Params%ZWC_scheme_Rayleigh = ZWC_scheme_copy_L1B_settings
    case("ZWC_scheme_use_L2B_settings") 
       ZWC_Params%ZWC_scheme_Rayleigh = ZWC_scheme_use_L2B_settings
    case default
       call logmsg(log_error,"ERROR in Get_ZWC_Params_from_xml_tree():"//&
            "expected a value ZWC_scheme_use_total_L1B_correction, "//&
            "ZWC_scheme_copy_L1B_settings, or ZWC_scheme_use_L2B_settings, "//&
            "but detected a value ["//&
            trim(text)//"] for item ["//trim(path)//&
            "]. Note that case is important for tagnames!")
       error_flag = error_reading_file
       return
    end select

    path = trim(xml_path)//"/Mie_Ground_Correction_Weighting"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         ZWC_Params%mie_ground_corr_weighting,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Mie_HBE_Ground_Correction_Weighting"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         ZWC_Params%mie_HBE_ground_corr_weighting,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Rayleigh_Ground_Correction_Weighting"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         ZWC_Params%rayleigh_ground_corr_weighting,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Rayleigh_HBE_Ground_Correction_Weighting"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         ZWC_Params%rayl_HBE_ground_corr_weighting,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Mie_Rayleigh_Ground_Correction_Weighting"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         ZWC_Params%mie_rayl_ground_corr_weighting,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Mie_Rayleigh_HBE_Ground_Correction_Weighting"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         ZWC_Params%mie_rayl_HBE_ground_corr_wghtng,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Mie_Rayleigh_Ground_Correction_Offset"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         ZWC_Params%mie_rayl_ground_corr_offset,error_flag,&
         unit=unit_ground_correction)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Get_ZWC_Params_from_xml_tree
    !  #]
  !-----------------------------------------------------
  subroutine Init_RDB_Params(RDB_Params)
    !  #[
    TYPE(RDB_Params_type), intent(out) :: RDB_Params

    RDB_Params%Do_Mie_RDB_corr      = .false.
    RDB_Params%Do_Rayleigh_RDB_corr = .false.

  end subroutine Init_RDB_Params
    !  #]
  subroutine AsciiWrite_RDB_Params(RDB_Params, &
                                  fileunit, prefix, error_flag)
    !  #[
    TYPE(RDB_Params_type), &
                      intent(in)  :: RDB_Params
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag

    ! local variables
    character(len=256)                :: txt

    IF (RDB_Params%Do_Mie_RDB_corr) THEN
       txt = "true"
    ELSE
       txt = "false"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Do_Mie_RDB_corr      = "//trim(txt)

    IF (RDB_Params%Do_Rayleigh_RDB_corr) THEN
       txt = "true"
    ELSE
       txt = "false"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Do_Rayleigh_RDB_corr = "//trim(txt)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_RDB_Params "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_RDB_Params
    !  #]
  subroutine Get_RDB_Params_from_xml_tree(xml_tree, xml_path, &
                                          RDB_Params, error_flag)
    !  #[
    TYPE(xml_node_type),   pointer     :: xml_tree
    character(len=*),      intent(in)  :: xml_path
    TYPE(RDB_Params_Type), intent(out) :: RDB_Params
    integer,               intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_RDB_Params_from_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    path = trim(xml_path)//"/Do_Mie_RDB_corr"
    call GetBoolean_from_xml_tree(xml_tree,path,&
            RDB_Params%Do_Mie_RDB_corr,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Do_Rayleigh_RDB_corr"
    call GetBoolean_from_xml_tree(xml_tree,path,&
            RDB_Params%Do_Rayleigh_RDB_corr,error_flag)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Get_RDB_Params_from_xml_tree
    !  #]
  !-----------------------------------------------------
  subroutine Init_WVM_Params(WVM_Params)
    !  #[
    TYPE(WVM_Params_Type), intent(out) :: WVM_Params

    WVM_Params%File_Type(:)                    = ' '
    WVM_Params%Sph_Descriptor(:)               = ' '
    WVM_Params%Rangebin_Mismatch_Tolerance     = missing_indicator_FAdoxy
    WVM_Params%Line_of_Sight_Wind_Flag         = .false.
    WVM_Params%N_Obs_Mie_Max                   = missing_indicator_IntAs
    WVM_Params%N_Obs_Rayleigh_Max              = missing_indicator_IntAs

    call Init_BRC_Grouping_Params(WVM_Params%brc_grouping_params)
    call Init_Classification_Params(WVM_Params%Classification_Params)
    call Init_Optical_Properties_Params(WVM_Params%Optical_Properties_Params)
    call Init_Error_Quantifier_Params(WVM_Params%Error_Quantifier_Params)
    call Init_Common_Processing_Params(WVM_Params%Common_Processing_Params)
    call Init_Mie_Algorithm_Params(WVM_Params%Mie_Algorithm_Params)
    call Init_RBC_Algorithm_Params(WVM_Params%RBC_Algorithm_Params)
    call Init_AMD_Matchup_Params(WVM_Params%AMD_Matchup_Params)
    call Init_CLM_Matchup_Params(WVM_Params%CLM_Matchup_Params)
    call Init_ZWC_Params(WVM_Params%ZWC_Params)
    call Init_RDB_Params(WVM_Params%RDB_Params)

  end subroutine Init_WVM_Params
    !  #]
  subroutine Delete_WVM_Params(WVM_Params)
    !  #[
    TYPE(WVM_Params_Type), intent(inout) :: WVM_Params

    call Delete_Classification_Params(WVM_Params%Classification_Params)
    call Delete_Mie_Algorithm_Params(WVM_Params%Mie_Algorithm_Params)

  end subroutine Delete_WVM_Params
    !  #]
  subroutine AsciiWrite_WVM_Params(WVM_Params, fileunit, &
                                   prefix, error_flag)
    !  #[
    TYPE(WVM_Params_type), intent(in)  :: WVM_Params
    integer,               intent(in)  :: fileunit
    character(len=*),      intent(in)  :: prefix
    integer,               intent(out) :: error_flag
   
    ! local variables
    character(len=256)          :: txt
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=maxlen_IntAs) :: str_IntAs

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    txt = WVM_Params%File_Type
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%File_Type                       = "//trim(txt)

    txt = WVM_Params%Sph_Descriptor
    IF (len_trim(txt).eq.0) txt = "[empty]"
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Sph_Descriptor                  = "//trim(txt)

    call SetFAdoFull_or_Missing(WVM_Params%Rangebin_Mismatch_Tolerance,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rangebin_Mismatch_Tolerance     = "//&
         trim(str_FAdoxy)//" ["//unit_Rangebin_Mismatch_Toler//"]"

    IF (WVM_Params%Line_of_Sight_Wind_Flag) THEN
       txt = "true (so reporting LOS wind)"
    ELSE
       txt = "false (so reporting HLOS wind)"
    END IF
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Line_of_Sight_Wind_Flag         = "//trim(txt)

    call SetIntAs_or_Missing(WVM_Params%N_Obs_Mie_Max,str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%N_Obs_Mie_Max                   = "//trim(str_IntAs)

    call SetIntAs_or_Missing(WVM_Params%N_Obs_Rayleigh_Max,&
                             str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%N_Obs_Rayleigh_Max              = "//trim(str_IntAs)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call AsciiWrite_BRC_Grouping_Params(WVM_Params%brc_grouping_params,&
         fileunit,trim(prefix)//"%brc_grouping_params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_Classific_Params(WVM_Params%Classification_Params, &
         fileunit, trim(prefix)//"%Classification_Params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_Optical_Prop_Params(WVM_Params%Optical_Properties_Params, &
         fileunit, trim(prefix)//"%Optical_Properties_Params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_Error_Quant_Params(&
         WVM_Params%Error_Quantifier_Params,fileunit,&
         trim(prefix)//"%Error_Quantifier_Params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_Common_Proc_Params(&
         WVM_Params%Common_Processing_Params,fileunit,&
         trim(prefix)//"%Common_Processing_Params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_Mie_Algorithm_Params(&
         WVM_Params%Mie_Algorithm_Params,fileunit,&
         trim(prefix)//"%Mie_Algorithm_Params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_RBC_Algorithm_Params(&
         WVM_Params%RBC_Algorithm_Params,fileunit,&
         trim(prefix)//"%RBC_Algorithm_Params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_AMD_Matchup_Params(&
         WVM_Params%AMD_Matchup_Params,fileunit,&
         trim(prefix)//"%AMD_Matchup_Params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_CLM_Matchup_Params(&
         WVM_Params%CLM_Matchup_Params,fileunit,&
         trim(prefix)//"%CLM_Matchup_Params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_ZWC_Params(&
         WVM_Params%ZWC_Params,fileunit,&
         trim(prefix)//"%ZWC_Params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_RDB_Params(&
         WVM_Params%RDB_Params,fileunit,&
         trim(prefix)//"%RDB_Params", error_flag)
    IF (error_flag .ne. no_error) return

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_WVM_Params "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return
   
  end subroutine AsciiWrite_WVM_Params
    !  #]
  subroutine Get_WVM_Params_from_xml_tree(xml_tree, xml_path, &
                                          WVM_Params, error_flag)
    !  #[
    TYPE(xml_node_type),   pointer     :: xml_tree
    character(len=*),      intent(in)  :: xml_path
    TYPE(WVM_Params_Type), intent(out) :: WVM_Params
    integer,               intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path
    character(len=max_str_len)  :: text

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_WVM_Params_from_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the WVM_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/File_Type"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    WVM_Params%File_Type = check_length_xml_item(text,path,&
         WVM_maxlen_File_Type,"Get_WVM_Params_from_xml_tree")

    path = trim(xml_path)//"/Sph_Descriptor"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    WVM_Params%Sph_Descriptor = check_length_xml_item(text,path,&
         WVM_maxlen_Sph_Descriptor,"Get_WVM_Params_from_xml_tree")

    path = trim(xml_path)//"/Rangebin_Mismatch_Tolerance"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         WVM_Params%Rangebin_Mismatch_Tolerance,error_flag,&
         unit=unit_Rangebin_Mismatch_Toler)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Line_of_Sight_Wind_Flag"
    call xml_node_get_string(xml_tree,path,text,error_flag)
    IF (error_flag .ne. no_error) return
    select case (to_lowercase(trim(text)))
    case("true") 
       WVM_Params%Line_of_Sight_Wind_Flag = .true.
    case("false") 
       WVM_Params%Line_of_Sight_Wind_Flag = .false.
    case default
       call logmsg(log_error,"ERROR in Get_WVM_Params_from_xml_tree():"//&
            "expected a value True or False, but detected a value ["//&
            trim(text)//"] for item ["//trim(path)//"]")
       error_flag = error_reading_file
       return
    end select

    path = trim(xml_path)//"/N_Obs_Mie_Max"
    call GetIntAs_from_xml_tree(xml_tree,path,&
         WVM_Params%N_Obs_Mie_Max,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/N_Obs_Rayleigh_Max"
    call GetIntAs_from_xml_tree(xml_tree,path,&
         WVM_Params%N_Obs_Rayleigh_Max,error_flag)
    IF (error_flag .ne. no_error) return

    call Get_BRC_GroupParams_fr_xml_tree(xml_tree, &
         trim(xml_path)//"/BRC_Grouping_Params", &
         WVM_Params%BRC_Grouping_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call Get_Class_Params_from_xml_tree(xml_tree, &
         trim(xml_path)//"/Classification_Params", &
         WVM_Params%Classification_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call Get_OptPropPars_from_xml_tree(xml_tree, &
         trim(xml_path)//"/Optical_Properties_Params", &
         WVM_Params%Optical_Properties_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call Get_ErrorQuantPars_from_xmltree(xml_tree, &
         trim(xml_path)//"/Error_Quantifier_Params", &
         WVM_Params%Error_Quantifier_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call Get_CommProcParams_from_xmltree(xml_tree, &
         trim(xml_path)//"/Common_Processing_Params", &
         WVM_Params%Common_Processing_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call Get_Mie_Alg_Pars_from_xml_tree(xml_tree, &
         trim(xml_path)//"/Mie_Algorithm_Params", &
         WVM_Params%Mie_Algorithm_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call Get_RBC_Alg_Pars_from_xml_tree(xml_tree, &
         trim(xml_path)//"/RBC_Algorithm_Params", &
         WVM_Params%RBC_Algorithm_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call Get_AMDMatchupPars_fr_xml_tree(xml_tree, &
         trim(xml_path)//"/AMD_Matchup_Params", &
         WVM_Params%AMD_Matchup_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call Get_CLMMatchupPars_fr_xml_tree(xml_tree, &
         trim(xml_path)//"/CLM_Matchup_Params", &
         WVM_Params%CLM_Matchup_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call Get_ZWC_Params_from_xml_tree(xml_tree, &
         trim(xml_path)//"/ZWC_Params", &
         WVM_Params%ZWC_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call Get_RDB_Params_from_xml_tree(xml_tree, &
         trim(xml_path)//"/RDB_Params", &
         WVM_Params%RDB_Params, error_flag)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Get_WVM_Params_from_xml_tree
    !  #]
  !  #]
  !-----------------------------------------------------
  !  #[ Screening_Params
  subroutine Init_L1B_GeolocScreening_Params(L1B_GeolocScreening_Params)
    !  #[
    TYPE(L1B_GeolocScreening_Params_type), &
         intent(out) :: L1B_GeolocScreening_Params

    L1B_GeolocScreening_Params%Latitude_Min = missing_indicator_FAdoxy
    L1B_GeolocScreening_Params%Latitude_Max = missing_indicator_FAdoxy
    L1B_GeolocScreening_Params%Longitude_Min = missing_indicator_FAdoxy
    L1B_GeolocScreening_Params%Longitude_Max = missing_indicator_FAdoxy
    L1B_GeolocScreening_Params%Altitude_Min = missing_indicator_FAdoxy
    L1B_GeolocScreening_Params%Altitude_Max = missing_indicator_FAdoxy
    L1B_GeolocScreening_Params%Altitude_DEM_Min = missing_indicator_FAdoxy
    L1B_GeolocScreening_Params%Altitude_DEM_Max = missing_indicator_FAdoxy
    L1B_GeolocScreening_Params%Geoid_Separation_Min = missing_indicator_FAdoxy
    L1B_GeolocScreening_Params%Geoid_Separation_Max = missing_indicator_FAdoxy
    L1B_GeolocScreening_Params%Topocentric_Elevation_Min = &
         missing_indicator_FAdoxy
    L1B_GeolocScreening_Params%Topocentric_Elevation_Max = &
         missing_indicator_FAdoxy
    L1B_GeolocScreening_Params%Topocentric_Azimuth_Min = &
         missing_indicator_FAdoxy
    L1B_GeolocScreening_Params%Topocentric_Azimuth_Max = &
         missing_indicator_FAdoxy
    L1B_GeolocScreening_Params%AOCS_LOS_Velocity_Min = &
         missing_indicator_FAdoxy
    L1B_GeolocScreening_Params%AOCS_LOS_Velocity_Max = &
         missing_indicator_FAdoxy
    
  end subroutine Init_L1B_GeolocScreening_Params
    !  #]
  subroutine AsciiWrite_L1B_GeolocScr_Params(&
                L1B_GeolocScreening_Params,fileunit, prefix, error_flag)
    !  #[
    TYPE(L1B_GeolocScreening_Params_type), &
                      intent(in)  :: L1B_GeolocScreening_Params
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag
    
    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy

    error_flag = no_error
    
    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(L1B_GeolocScreening_Params%Latitude_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Latitude_Min              = "//&
         trim(str_FAdoxy)//" ["//unit_Latitude//"]"

    call SetFAdoFull_or_Missing(L1B_GeolocScreening_Params%Latitude_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Latitude_Max              = "//&
         trim(str_FAdoxy)//" ["//unit_Latitude//"]"

    call SetFAdoFull_or_Missing(L1B_GeolocScreening_Params%Longitude_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Longitude_Min             = "//&
         trim(str_FAdoxy)//" ["//unit_Longitude//"]"

    call SetFAdoFull_or_Missing(L1B_GeolocScreening_Params%Longitude_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Longitude_Max             = "//&
         trim(str_FAdoxy)//" ["//unit_Longitude//"]"

    call SetFAdoFull_or_Missing(L1B_GeolocScreening_Params%Altitude_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Altitude_Min              = "//&
         trim(str_FAdoxy)//" ["//unit_Altitude//"]"

    call SetFAdoFull_or_Missing(L1B_GeolocScreening_Params%Altitude_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Altitude_Max              = "//&
         trim(str_FAdoxy)//" ["//unit_Altitude//"]"

    call SetFAdoFull_or_Missing(L1B_GeolocScreening_Params%Altitude_DEM_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Altitude_DEM_Min          = "//&
         trim(str_FAdoxy)//" ["//unit_Altitude//"]"

    call SetFAdoFull_or_Missing(L1B_GeolocScreening_Params%Altitude_DEM_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Altitude_DEM_Max          = "//&
         trim(str_FAdoxy)//" ["//unit_Altitude//"]"

    call SetFAdoFull_or_Missing(L1B_GeolocScreening_Params%Geoid_Separation_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Geoid_Separation_Min      = "//&
         trim(str_FAdoxy)//" ["//unit_Geoid_Separation//"]"

    call SetFAdoFull_or_Missing(L1B_GeolocScreening_Params%Geoid_Separation_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Geoid_Separation_Max      = "//&
         trim(str_FAdoxy)//" ["//unit_Geoid_Separation//"]"

    call SetFAdoFull_or_Missing(&
            L1B_GeolocScreening_Params%Topocentric_Elevation_Min,&
            str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Topocentric_Elevation_Min = "//&
         trim(str_FAdoxy)//" ["//unit_Topocentric_Elevation//"]"

    call SetFAdoFull_or_Missing(&
            L1B_GeolocScreening_Params%Topocentric_Elevation_Max,&
            str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Topocentric_Elevation_Max = "//&
         trim(str_FAdoxy)//" ["//unit_Topocentric_Elevation//"]"

    call SetFAdoFull_or_Missing(&
            L1B_GeolocScreening_Params%Topocentric_Azimuth_Min,&
            str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Topocentric_Azimuth_Min   = "//&
         trim(str_FAdoxy)//" ["//unit_Topocentric_Azimuth//"]"

    call SetFAdoFull_or_Missing(&
            L1B_GeolocScreening_Params%Topocentric_Azimuth_Max,&
            str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Topocentric_Azimuth_Max   = "//&
         trim(str_FAdoxy)//" ["//unit_Topocentric_Azimuth//"]"

    call SetFAdoFull_or_Missing(&
            L1B_GeolocScreening_Params%AOCS_LOS_Velocity_Min,&
            str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%AOCS_LOS_Velocity_Min     = "//&
         trim(str_FAdoxy)//" ["//unit_AOCS_LOS_Velocity//"]"

    call SetFAdoFull_or_Missing(&
            L1B_GeolocScreening_Params%AOCS_LOS_Velocity_Max,&
                 str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%AOCS_LOS_Velocity_Max     = "//&
         trim(str_FAdoxy)//" ["//unit_AOCS_LOS_Velocity//"]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L1B_GeolocScr_Params "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return
   
  end subroutine AsciiWrite_L1B_GeolocScr_Params
    !  #]
  subroutine Get_L1BGeolocScrPars_fr_xmltree(xml_tree, xml_path, &
                L1B_GeolocScreening_Params, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    TYPE(L1B_GeolocScreening_Params_type), &
                         intent(out) :: L1B_GeolocScreening_Params
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_L1BObsScrPars_from_xmltree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the L1B_Obs_Screening_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/Latitude_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GeolocScreening_Params%Latitude_Min,&
         error_flag,unit=unit_Latitude)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Latitude_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GeolocScreening_Params%Latitude_Max,&
         error_flag,unit=unit_Latitude)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Longitude_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GeolocScreening_Params%Longitude_Min,&
         error_flag,unit=unit_Longitude)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Longitude_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GeolocScreening_Params%Longitude_Max,&
         error_flag,unit=unit_Longitude)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Altitude_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GeolocScreening_Params%Altitude_Min,&
         error_flag,unit=unit_Altitude)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Altitude_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GeolocScreening_Params%Altitude_Max,&
         error_flag,unit=unit_Altitude)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Altitude_DEM_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GeolocScreening_Params%Altitude_DEM_Min,&
         error_flag,unit=unit_Altitude)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Altitude_DEM_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GeolocScreening_Params%Altitude_DEM_Max,&
         error_flag,unit=unit_Altitude)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Geoid_Separation_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GeolocScreening_Params%Geoid_Separation_Min,&
         error_flag,unit=unit_Geoid_Separation)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Geoid_Separation_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GeolocScreening_Params%Geoid_Separation_Max,&
         error_flag,unit=unit_Geoid_Separation)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Topocentric_Elevation_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GeolocScreening_Params%Topocentric_Elevation_Min,&
         error_flag,unit=unit_Topocentric_Elevation)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Topocentric_Elevation_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GeolocScreening_Params%Topocentric_Elevation_Max,&
         error_flag,unit=unit_Topocentric_Elevation)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Topocentric_Azimuth_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GeolocScreening_Params%Topocentric_Azimuth_Min,&
         error_flag,unit=unit_Topocentric_Azimuth)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Topocentric_Azimuth_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GeolocScreening_Params%Topocentric_Azimuth_Max,&
         error_flag,unit=unit_Topocentric_Azimuth)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/AOCS_LOS_Velocity_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GeolocScreening_Params%AOCS_LOS_Velocity_Min,&
         error_flag,unit=unit_AOCS_LOS_Velocity)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/AOCS_LOS_Velocity_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GeolocScreening_Params%AOCS_LOS_Velocity_Max,&
         error_flag,unit=unit_AOCS_LOS_Velocity)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Get_L1BGeolocScrPars_fr_xmltree
    !  #]
  !-----------------------------------------------------
  subroutine Init_L1B_Obs_Screening_Params(L1B_Obs_Screening_Params)
    !  #[
    TYPE(L1B_Obs_Scr_Params_type), &
         intent(out) :: L1B_Obs_Screening_Params

    L1B_Obs_Screening_Params%L1B_Laser_Freq_Unlocked_Thresh = &
         missing_indicator_IntAl
    L1B_Obs_Screening_Params%L1B_Ref_Pulses_Unlocked_Thresh = &
         missing_indicator_IntAl
    L1B_Obs_Screening_Params%L1B_Laser_Freq_Offset_Thresh = &
         missing_indicator_FAdoxy
    L1B_Obs_Screening_Params%L1B_Laser_UV_Energy_Thresh = &
         missing_indicator_FAdoxy
    L1B_Obs_Screening_Params%L1B_Laser_Freq_Offs_StdevThresh = &
         missing_indicator_FAdoxy
    L1B_Obs_Screening_Params%L1B_Laser_UV_Energy_StdevThresh = &
         missing_indicator_FAdoxy
    L1B_Obs_Screening_Params%L1B_Mie_Mean_Emit_Freq_Min = &
         missing_indicator_FAdoxy
    L1B_Obs_Screening_Params%L1B_Mie_Mean_Emit_Freq_Max = &
         missing_indicator_FAdoxy
    L1B_Obs_Screening_Params%L1B_Mie_Emit_Freq_Stdev_Thresh = &
         missing_indicator_FAdoxy
    L1B_Obs_Screening_Params%L1B_Rayleigh_Mean_Emit_Freq_Min = &
         missing_indicator_FAdoxy
    L1B_Obs_Screening_Params%L1B_Rayleigh_Mean_Emit_Freq_Max = &
         missing_indicator_FAdoxy
    L1B_Obs_Screening_Params%L1B_RayleighEmitFreqStdevThresh = &
         missing_indicator_FAdoxy
    L1B_Obs_Screening_Params%L1B_Sat_Not_on_Target_Thresh = &
         missing_indicator_IntAl
    L1B_Obs_Screening_Params%L1B_Mie_Corrupt_Thresh = &
         missing_indicator_IntAl
    L1B_Obs_Screening_Params%L1B_Rayleigh_Corrupt_Thresh = &
         missing_indicator_IntAl
    L1B_Obs_Screening_Params%L1B_Mie_Ref_PulsesCorruptThresh = &
         missing_indicator_IntAl
    L1B_Obs_Screening_Params%L1B_Rayl_RefPulsesCorruptThresh = &
         missing_indicator_IntAl
    L1B_Obs_Screening_Params%L1B_Mie_Invalid_Meas_Thresh = &
         missing_indicator_IntAl
    L1B_Obs_Screening_Params%L1B_Mie_Invalid_RefPulsesThresh = &
         missing_indicator_IntAl
    L1B_Obs_Screening_Params%L1B_Rayl_Invalid_Meas_Thresh = &
         missing_indicator_IntAl
    L1B_Obs_Screening_Params%L1B_Rayl_InvalidRefPulsesThresh = &
         missing_indicator_IntAl
    
  end subroutine Init_L1B_Obs_Screening_Params
    !  #]
  subroutine AsciiWrite_L1B_Obs_Scr_Params(&
                L1B_Obs_Screening_Params,fileunit, prefix, error_flag)
    !  #[
    TYPE(L1B_Obs_Scr_Params_type), intent(in)  :: L1B_Obs_Screening_Params
    integer,                       intent(in)  :: fileunit
    character(len=*),              intent(in)  :: prefix
    integer,                       intent(out) :: error_flag
    
    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=maxlen_IntAl) :: str_IntAl

    error_flag = no_error
    
    call SetIntAl_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Laser_Freq_Unlocked_Thresh,&
         str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Laser_Freq_Unlocked_Thresh  = "//&
         trim(str_IntAl)

    call SetIntAl_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Ref_Pulses_Unlocked_Thresh, &
         str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Ref_Pulses_Unlocked_Thresh  = "//&
         trim(str_IntAl)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Laser_Freq_Offset_Thresh,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Laser_Freq_Offset_Thresh    = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Laser_UV_Energy_Thresh,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Laser_UV_Energy_Thresh      = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_UV_Energy//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Laser_Freq_Offs_StdevThresh,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Laser_Freq_Offs_StdevThresh = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Laser_UV_Energy_StdevThresh,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Laser_UV_Energy_StdevThresh = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_UV_Energy//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Mie_Mean_Emit_Freq_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Mie_Mean_Emit_Freq_Min      = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Mie_Mean_Emit_Freq_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Mie_Mean_Emit_Freq_Max      = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Mie_Emit_Freq_Stdev_Thresh,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Mie_Emit_Freq_Stdev_Thresh  = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Rayleigh_Mean_Emit_Freq_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Rayleigh_Mean_Emit_Freq_Min = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Rayleigh_Mean_Emit_Freq_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Rayleigh_Mean_Emit_Freq_Max = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Obs_Screening_Params%L1B_RayleighEmitFreqStdevThresh,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_RayleighEmitFreqStdevThresh = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAl_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Sat_Not_on_Target_Thresh,&
         str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Sat_Not_on_Target_Thresh    = "//&
         trim(str_IntAl)

    call SetIntAl_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Mie_Corrupt_Thresh,&
         str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Mie_Corrupt_Thresh          = "//&
         trim(str_IntAl)

    call SetIntAl_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Rayleigh_Corrupt_Thresh,&
         str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Rayleigh_Corrupt_Thresh     = "//&
         trim(str_IntAl)

    call SetIntAl_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Mie_Ref_PulsesCorruptThresh,&
         str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Mie_Ref_PulsesCorruptThresh = "//&
         trim(str_IntAl)

    call SetIntAl_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Rayl_RefPulsesCorruptThresh,&
         str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Rayl_RefPulsesCorruptThresh = "//&
         trim(str_IntAl)

    call SetIntAl_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Mie_Invalid_Meas_Thresh,&
         str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Mie_Invalid_Meas_Thresh     = "//&
         trim(str_IntAl)

    call SetIntAl_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Mie_Invalid_RefPulsesThresh,&
         str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Mie_Invalid_RefPulsesThresh = "//&
         trim(str_IntAl)

    call SetIntAl_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Rayl_Invalid_Meas_Thresh,&
         str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Rayl_Invalid_Meas_Thresh    = "//&
         trim(str_IntAl)

    call SetIntAl_or_Missing(&
         L1B_Obs_Screening_Params%L1B_Rayl_InvalidRefPulsesThresh,&
         str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Rayl_InvalidRefPulsesThresh = "//&
         trim(str_IntAl)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L1B_Obs_Scr_Params "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return
   
  end subroutine AsciiWrite_L1B_Obs_Scr_Params
    !  #]
  subroutine Get_L1BObsScrPars_from_xmltree(xml_tree, xml_path, &
                L1B_Obs_Screening_Params, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    TYPE(L1B_Obs_Scr_Params_type), &
                         intent(out) :: L1B_Obs_Screening_Params
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_L1BObsScrPars_from_xmltree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the L1B_Obs_Screening_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/L1B_Laser_Freq_Unlocked_Threshold"
    call GetIntAl_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Laser_Freq_Unlocked_Thresh,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Ref_Pulses_Unlocked_Threshold"
    call GetIntAl_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Ref_Pulses_Unlocked_Thresh,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Laser_Freq_Offset_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Laser_Freq_Offset_Thresh,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Laser_UV_Energy_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Laser_UV_Energy_Thresh,&
         error_flag,unit=unit_Laser_UV_Energy)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/L1B_Laser_Freq_Offs_Stdev_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Laser_Freq_Offs_StdevThresh,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return
    
    path = trim(xml_path)//"/L1B_Laser_UV_Energy_Stdev_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Laser_UV_Energy_StdevThresh,&
         error_flag,unit=unit_Laser_UV_Energy)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Mie_Mean_Emit_Freq_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Mie_Mean_Emit_Freq_Min,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Mie_Mean_Emit_Freq_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Mie_Mean_Emit_Freq_Max,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Mie_Emit_Freq_Stdev_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Mie_Emit_Freq_Stdev_Thresh,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Rayleigh_Mean_Emit_Freq_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Rayleigh_Mean_Emit_Freq_Min,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Rayleigh_Mean_Emit_Freq_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Rayleigh_Mean_Emit_Freq_Max,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Rayleigh_Emit_Freq_Stdev_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_RayleighEmitFreqStdevThresh,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Sat_Not_on_Target_Threshold"
    call GetIntAl_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Sat_Not_on_Target_Thresh,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Mie_Corrupt_Threshold"
    call GetIntAl_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Mie_Corrupt_Thresh,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Rayleigh_Corrupt_Threshold"
    call GetIntAl_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Rayleigh_Corrupt_Thresh,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Mie_Ref_Pulses_Corrupt_Threshold"
    call GetIntAl_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Mie_Ref_PulsesCorruptThresh,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Rayl_Ref_Pulses_Corrupt_Threshold"
    call GetIntAl_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Rayl_RefPulsesCorruptThresh,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Mie_Invalid_Meas_Threshold"
    call GetIntAl_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Mie_Invalid_Meas_Thresh,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Mie_Invalid_Ref_Pulses_Threshold"
    call GetIntAl_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Mie_Invalid_RefPulsesThresh,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Rayl_Invalid_Meas_Threshold"
    call GetIntAl_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Rayl_Invalid_Meas_Thresh,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Rayl_Invalid_Ref_Pulses_Threshold"
    call GetIntAl_from_xml_tree(xml_tree,path,&
         L1B_Obs_Screening_Params%L1B_Rayl_InvalidRefPulsesThresh,error_flag)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Get_L1BObsScrPars_from_xmltree
    !  #]
  !-----------------------------------------------------
  subroutine Init_L1B_Mie_Meas_Scr_Params(L1B_Mie_Meas_Screening_Params)
    !  #[
    TYPE(L1B_Mie_Meas_Scr_Params_type), &
         intent(out) :: L1B_Mie_Meas_Screening_Params

    L1B_Mie_Meas_Screening_Params%L1B_MieMeasInvalidRefPlssThresh = &
         missing_indicator_IntAl
    L1B_Mie_Meas_Screening_Params%L1B_Avg_Laser_Freq_Offset_Min = &
         missing_indicator_FAdoxy
    L1B_Mie_Meas_Screening_Params%L1B_Avg_Laser_Freq_Offset_Max = &
         missing_indicator_FAdoxy
    L1B_Mie_Meas_Screening_Params%L1B_Avg_UV_Energy_Min = &
         missing_indicator_FAdoxy
    L1B_Mie_Meas_Screening_Params%L1B_Avg_UV_Energy_Max = &
         missing_indicator_FAdoxy
    L1B_Mie_Meas_Screening_Params%L1B_Laser_FreqOffsetStdevThresh = &
         missing_indicator_FAdoxy
    L1B_Mie_Meas_Screening_Params%L1B_UV_Energy_Stdev_Thresh = &
         missing_indicator_FAdoxy
    L1B_Mie_Meas_Screening_Params%L1B_VelofAttUncertaintyErrorMin = &
         missing_indicator_FAdoxy
    L1B_Mie_Meas_Screening_Params%L1B_VelofAttUncertaintyErrorMax = &
         missing_indicator_FAdoxy
    L1B_Mie_Meas_Screening_Params%L1B_Mie_Mean_Emitted_Freq_Min = &
         missing_indicator_FAdoxy
    L1B_Mie_Meas_Screening_Params%L1B_Mie_Mean_Emitted_Freq_Max = &
         missing_indicator_FAdoxy
    L1B_Mie_Meas_Screening_Params%L1B_Mie_Emitted_FreqStdevThresh = &
         missing_indicator_FAdoxy
    L1B_Mie_Meas_Screening_Params%L1B_Meas_Ref_Pulse_FWHM_Min = &
         missing_indicator_FAdoxy
    L1B_Mie_Meas_Screening_Params%L1B_Meas_Ref_Pulse_FWHM_Max = &
         missing_indicator_FAdoxy
    L1B_Mie_Meas_Screening_Params%L1B_Scattering_Ratio_Min = &
         missing_indicator_FAdoxy
    L1B_Mie_Meas_Screening_Params%L1B_Scattering_Ratio_Max = &
         missing_indicator_FAdoxy
    L1B_Mie_Meas_Screening_Params%L1B_Mie_SNR_Thresh = &
         missing_indicator_FAdoxy
    L1B_Mie_Meas_Screening_Params%Mie_Ground_Bin_Thickness_Thresh = &
         missing_indicator_FAdoxy
    L1B_Mie_Meas_Screening_Params%Max_Signal_Derivative = &
         missing_indicator_IntAs
    L1B_Mie_Meas_Screening_Params%Pixel_Saturation_Thresh = &
         missing_indicator_IntAs
    L1B_Mie_Meas_Screening_Params%Ignore_Mie_Meas_Invalid_Switch = &
         .false.

  end subroutine Init_L1B_Mie_Meas_Scr_Params
    !  #]         
  subroutine AsciiWrite_L1B_MieMeasScrParams(&
                L1B_Mie_Meas_Screening_Params,fileunit, prefix, error_flag)
    !  #[
    TYPE(L1B_Mie_Meas_Scr_Params_type), &
                      intent(in)  :: L1B_Mie_Meas_Screening_Params
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag
    
    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=maxlen_IntAl)   :: str_IntAl
    character(len=maxlen_IntAs)   :: str_IntAs
    character(len=maxlen_BoolXML) :: str_Bool

    error_flag = no_error
    
    call SetIntAl_or_Missing(&
         L1B_Mie_Meas_Screening_Params%L1B_MieMeasInvalidRefPlssThresh, &
         str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_MieMeasInvalidRefPlssThresh = "//&
         trim(str_IntAl)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(&
         L1B_Mie_Meas_Screening_Params%L1B_Avg_Laser_Freq_Offset_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Avg_Laser_Freq_Offset_Min   = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Mie_Meas_Screening_Params%L1B_Avg_Laser_Freq_Offset_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Avg_Laser_Freq_Offset_Max   = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Mie_Meas_Screening_Params%L1B_Avg_UV_Energy_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Avg_UV_Energy_Min           = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_UV_Energy//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Mie_Meas_Screening_Params%L1B_Avg_UV_Energy_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Avg_UV_Energy_Max           = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_UV_Energy//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Mie_Meas_Screening_Params%L1B_Laser_FreqOffsetStdevThresh, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Laser_FreqOffsetStdevThresh = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Mie_Meas_Screening_Params%L1B_UV_Energy_Stdev_Thresh, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_UV_Energy_Stdev_Thresh      = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_UV_Energy//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Mie_Meas_Screening_Params%L1B_VelofAttUncertaintyErrorMin, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_VelofAttUncertaintyErrorMin = "//&
         trim(str_FAdoxy)//" ["//unit_Vel_of_Att_uncertainty//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Mie_Meas_Screening_Params%L1B_VelofAttUncertaintyErrorMax, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_VelofAttUncertaintyErrorMax = "//&
         trim(str_FAdoxy)//" ["//unit_Vel_of_Att_uncertainty//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Mie_Meas_Screening_Params%L1B_Mie_Mean_Emitted_Freq_Min, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Mie_Mean_Emitted_Freq_Min   = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Mie_Meas_Screening_Params%L1B_Mie_Mean_Emitted_Freq_Max, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Mie_Mean_Emitted_Freq_Max   = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Mie_Meas_Screening_Params%L1B_Mie_Emitted_FreqStdevThresh, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Mie_Emitted_FreqStdevThresh = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Mie_Meas_Screening_Params%L1B_Meas_Ref_Pulse_FWHM_Min, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Meas_Reference_Pulse_FWHM_Min = "//&
         trim(str_FAdoxy)//" ["//unit_response//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Mie_Meas_Screening_Params%L1B_Meas_Ref_Pulse_FWHM_Max, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Meas_Reference_Pulse_FWHM_Max = "//&
         trim(str_FAdoxy)//" ["//unit_response//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Mie_Meas_Screening_Params%L1B_Scattering_Ratio_Min, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Scattering_Ratio_Min        = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         L1B_Mie_Meas_Screening_Params%L1B_Scattering_Ratio_Max, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Scattering_Ratio_Max        = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         L1B_Mie_Meas_Screening_Params%L1B_Mie_SNR_Thresh, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Mie_SNR_Thresh              = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         L1B_Mie_Meas_Screening_Params%Mie_Ground_Bin_Thickness_Thresh, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Ground_Bin_Thickness_Thresh = "//&
         trim(str_FAdoxy)//" ["//unit_bin_thickness_thresh//"]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAs_or_Missing(&
         L1B_Mie_Meas_Screening_Params%Max_Signal_Derivative,&
         str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Max_Signal_Derivative           = "//&
         trim(str_IntAs)//" ["//unit_Max_Signal_Derivative//"]"

    call SetIntAs_or_Missing(&
         L1B_Mie_Meas_Screening_Params%Pixel_Saturation_Thresh,&
         str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Pixel_Saturation_Thresh         = "//&
         trim(str_IntAs)//" ["//unit_Pixel_Saturation_Thresh//"]"

    call SetBoolXML(L1B_Mie_Meas_Screening_Params%&
                    Ignore_Mie_Meas_Invalid_Switch,str_Bool)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ignore_Mie_Meas_Invalid_Switch  = "//&
         trim(str_Bool)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L1B_MieMeasScrParams "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return
   
  end subroutine AsciiWrite_L1B_MieMeasScrParams
    !  #]
  subroutine GetL1BMieMeasScrParsFromXmlTree(xml_tree, xml_path, &
                L1B_Mie_Meas_Screening_Params, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    TYPE(L1B_Mie_Meas_Scr_Params_type), &
                         intent(out) :: L1B_Mie_Meas_Screening_Params
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in GetL1BMieMeasScrParsFromXmlTree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the L1B_Mie_Meas_Screening_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/L1B_Mie_Meas_Invalid_Ref_Pulses_Threshold"
    call GetIntAl_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%L1B_MieMeasInvalidRefPlssThresh,&
         error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Avg_Laser_Freq_Offset_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%L1B_Avg_Laser_Freq_Offset_Min,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Avg_Laser_Freq_Offset_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%L1B_Avg_Laser_Freq_Offset_Max,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Avg_UV_Energy_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%L1B_Avg_UV_Energy_Min,&
         error_flag,unit=unit_Laser_UV_Energy)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Avg_UV_Energy_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%L1B_Avg_UV_Energy_Max,&
         error_flag,unit=unit_Laser_UV_Energy)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Laser_Freq_Offset_Stdev_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%L1B_Laser_FreqOffsetStdevThresh,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_UV_Energy_Stdev_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%L1B_UV_Energy_Stdev_Thresh,&
         error_flag,unit=unit_Laser_UV_Energy)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Vel_of_Att_Uncertainty_Error_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%L1B_VelofAttUncertaintyErrorMin,&
         error_flag,unit=unit_Vel_of_Att_uncertainty)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Vel_of_Att_Uncertainty_Error_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%L1B_VelofAttUncertaintyErrorMax,&
         error_flag,unit=unit_Vel_of_Att_uncertainty)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Mie_Mean_Emitted_Freq_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%L1B_Mie_Mean_Emitted_Freq_Min,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Mie_Mean_Emitted_Freq_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%L1B_Mie_Mean_Emitted_Freq_Max,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Mie_Emitted_Freq_Stdev_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%L1B_Mie_Emitted_FreqStdevThresh,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Meas_Reference_Pulse_FWHM_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%L1B_Meas_Ref_Pulse_FWHM_Min,&
         error_flag,unit=unit_response)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Meas_Reference_Pulse_FWHM_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%L1B_Meas_Ref_Pulse_FWHM_Max,&
         error_flag,unit=unit_response)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Scattering_Ratio_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%L1B_Scattering_Ratio_Min,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Scattering_Ratio_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%L1B_Scattering_Ratio_Max,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Mie_SNR_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%L1B_Mie_SNR_Thresh,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Mie_Ground_Bin_Thickness_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%Mie_Ground_Bin_Thickness_Thresh,&
         error_flag,unit=unit_bin_thickness_thresh)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Max_Signal_Derivative"
    call GetIntAs_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%Max_Signal_Derivative,&
         error_flag,unit=unit_Max_Signal_Derivative)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Pixel_Saturation_Threshold"
    call GetIntAs_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%Pixel_Saturation_Thresh,&
         error_flag,unit=unit_Pixel_Saturation_Thresh)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Ignore_Mie_Meas_Invalid_Switch"
    call GetBoolean_from_xml_tree(xml_tree,path,&
         L1B_Mie_Meas_Screening_Params%Ignore_Mie_Meas_Invalid_Switch,&
         error_flag)
    IF (error_flag .ne. no_error) return

    return

  end subroutine GetL1BMieMeasScrParsFromXmlTree
    !  #]
  !-----------------------------------------------------
  subroutine Init_L1B_Rayl_Meas_Scr_Params(L1B_Rayl_Meas_Screening_Params)
    !  #[
    TYPE(L1B_Rayl_Meas_Scr_Params_type), &
         intent(out) :: L1B_Rayl_Meas_Screening_Params

    L1B_Rayl_Meas_Screening_Params%L1B_RayMeasInvalidRefPlssThresh = &
         missing_indicator_IntAl
    L1B_Rayl_Meas_Screening_Params%L1B_Avg_Laser_Freq_Offset_Min = &
         missing_indicator_FAdoxy
    L1B_Rayl_Meas_Screening_Params%L1B_Avg_Laser_Freq_Offset_Max = &
         missing_indicator_FAdoxy
    L1B_Rayl_Meas_Screening_Params%L1B_Avg_UV_Energy_Min = &
         missing_indicator_FAdoxy
    L1B_Rayl_Meas_Screening_Params%L1B_Avg_UV_Energy_Max = &
         missing_indicator_FAdoxy
    L1B_Rayl_Meas_Screening_Params%L1B_Laser_FreqOffsetStdevThresh = &
         missing_indicator_FAdoxy
    L1B_Rayl_Meas_Screening_Params%L1B_UV_Energy_Stdev_Thresh = &
         missing_indicator_FAdoxy
    L1B_Rayl_Meas_Screening_Params%L1B_VelOfAttUncertaintyErrorMin = &
         missing_indicator_FAdoxy
    L1B_Rayl_Meas_Screening_Params%L1B_VelOfAttUncertaintyErrorMax = &
         missing_indicator_FAdoxy
    L1B_Rayl_Meas_Screening_Params%L1B_Rayl_Mean_Emitted_Freq_Min = &
         missing_indicator_FAdoxy
    L1B_Rayl_Meas_Screening_Params%L1B_Rayl_Mean_Emitted_Freq_Max = &
         missing_indicator_FAdoxy
    L1B_Rayl_Meas_Screening_Params%L1B_Rayl_EmittedFreqStdevThresh = &
         missing_indicator_FAdoxy
    L1B_Rayl_Meas_Screening_Params%L1B_Rayleigh_SNR_Min = &
         missing_indicator_FAdoxy
    L1B_Rayl_Meas_Screening_Params%L1B_Rayleigh_SNR_Max = &
         missing_indicator_FAdoxy
    L1B_Rayl_Meas_Screening_Params%Rayl_Ground_Bin_ThicknessThresh = &
         missing_indicator_FAdoxy
    L1B_Rayl_Meas_Screening_Params%Pixel_Saturation_Thresh = &
         missing_indicator_IntAs
    L1B_Rayl_Meas_Screening_Params%Ignore_Rayl_Meas_Invalid_Switch = &
         .false.

  end subroutine Init_L1B_Rayl_Meas_Scr_Params
    !  #]
  subroutine AsciiWrite_L1BRaylMeasScrParams(&
                L1B_Rayl_Meas_Screening_Params,fileunit, prefix, error_flag)
    !  #[
    TYPE(L1B_Rayl_Meas_Scr_Params_type), &
                      intent(in)  :: L1B_Rayl_Meas_Screening_Params
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag
    
    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=maxlen_IntAl)   :: str_IntAl
    character(len=maxlen_IntAs)   :: str_IntAs
    character(len=maxlen_BoolXML) :: str_Bool

    error_flag = no_error
    
    call SetIntAl_or_Missing(&
         L1B_Rayl_Meas_Screening_Params%L1B_RayMeasInvalidRefPlssThresh, &
         str_IntAl,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_RayMeasInvalidRefPlssThresh = "//&
         trim(str_IntAl)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(&
         L1B_Rayl_Meas_Screening_Params%L1B_Avg_Laser_Freq_Offset_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Avg_Laser_Freq_Offset_Min   = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Rayl_Meas_Screening_Params%L1B_Avg_Laser_Freq_Offset_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Avg_Laser_Freq_Offset_Max   = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Rayl_Meas_Screening_Params%L1B_Avg_UV_Energy_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Avg_UV_Energy_Min           = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_UV_Energy//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Rayl_Meas_Screening_Params%L1B_Avg_UV_Energy_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Avg_UV_Energy_Max           = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_UV_Energy//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Rayl_Meas_Screening_Params%L1B_Laser_FreqOffsetStdevThresh, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Laser_FreqOffsetStdevThresh = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Rayl_Meas_Screening_Params%L1B_UV_Energy_Stdev_Thresh, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_UV_Energy_Stdev_Thresh      = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_UV_Energy//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Rayl_Meas_Screening_Params%L1B_VelofAttUncertaintyErrorMin, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_VelofAttUncertaintyErrorMin = "//&
         trim(str_FAdoxy)//" ["//unit_Vel_of_Att_uncertainty//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Rayl_Meas_Screening_Params%L1B_VelofAttUncertaintyErrorMax, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_VelofAttUncertaintyErrorMax = "//&
         trim(str_FAdoxy)//" ["//unit_Vel_of_Att_uncertainty//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Rayl_Meas_Screening_Params%L1B_Rayl_Mean_Emitted_Freq_Min, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Rayl_Mean_Emitted_Freq_Min  = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Rayl_Meas_Screening_Params%L1B_Rayl_Mean_Emitted_Freq_Max, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Rayl_Mean_Emitted_Freq_Max  = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Rayl_Meas_Screening_Params%L1B_Rayl_EmittedFreqStdevThresh, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Rayl_EmittedFreqStdevThresh = "//&
         trim(str_FAdoxy)//" ["//unit_Laser_Frequency//"]"

    call SetFAdoFull_or_Missing(&
         L1B_Rayl_Meas_Screening_Params%L1B_Rayleigh_SNR_Min, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Rayleigh_SNR_Min            = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         L1B_Rayl_Meas_Screening_Params%L1B_Rayleigh_SNR_Max, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L1B_Rayleigh_SNR_Max            = "//&
         trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         L1B_Rayl_Meas_Screening_Params%Rayl_Ground_Bin_ThicknessThresh, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayl_Ground_Bin_ThicknessThresh = "//&
         trim(str_FAdoxy)//" ["//unit_bin_thickness_thresh//"]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAs_or_Missing(&
         L1B_Rayl_Meas_Screening_Params%Pixel_Saturation_Thresh,&
         str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Pixel_Saturation_Thresh         = "//&
         trim(str_IntAs)//" ["//unit_Pixel_Saturation_Thresh//"]"

    call SetBoolXML(L1B_Rayl_Meas_Screening_Params%&
                    Ignore_Rayl_Meas_Invalid_Switch,str_Bool)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ignore_Rayl_Meas_Invalid_Switch = "//&
         trim(str_Bool)

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L1BRaylMeasScrParams "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return
   
  end subroutine AsciiWrite_L1BRaylMeasScrParams
    !  #]
  subroutine GetL1BRayMeasScrParsFromXmlTree(xml_tree, xml_path, &
                L1B_Rayl_Meas_Screening_Params, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    TYPE(L1B_Rayl_Meas_Scr_Params_type), &
                         intent(out) :: L1B_Rayl_Meas_Screening_Params
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in GetL1BRayMeasScrParsFromXmlTree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the L1B_Rayl_Meas_Screening_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/L1B_Rayleigh_Meas_Invalid_Ref_Pulses_Threshold"
    call GetIntAl_from_xml_tree(xml_tree,path,&
         L1B_Rayl_Meas_Screening_Params%L1B_RayMeasInvalidRefPlssThresh,&
         error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Avg_Laser_Freq_Offset_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Rayl_Meas_Screening_Params%L1B_Avg_Laser_Freq_Offset_Min,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Avg_Laser_Freq_Offset_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Rayl_Meas_Screening_Params%L1B_Avg_Laser_Freq_Offset_Max,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Avg_UV_Energy_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Rayl_Meas_Screening_Params%L1B_Avg_UV_Energy_Min,&
         error_flag,unit=unit_Laser_UV_Energy)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Avg_UV_Energy_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Rayl_Meas_Screening_Params%L1B_Avg_UV_Energy_Max,&
         error_flag,unit=unit_Laser_UV_Energy)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Laser_Freq_Offset_Stdev_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Rayl_Meas_Screening_Params%L1B_Laser_FreqOffsetStdevThresh,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_UV_Energy_Stdev_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Rayl_Meas_Screening_Params%L1B_UV_Energy_Stdev_Thresh,&
         error_flag,unit=unit_Laser_UV_Energy)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Vel_of_Att_Uncertainty_Error_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Rayl_Meas_Screening_Params%L1B_VelOfAttUncertaintyErrorMin,&
         error_flag,unit=unit_Vel_of_Att_uncertainty)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Vel_of_Att_Uncertainty_Error_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Rayl_Meas_Screening_Params%L1B_VelOfAttUncertaintyErrorMax,&
         error_flag,unit=unit_Vel_of_Att_uncertainty)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Rayleigh_Mean_Emitted_Freq_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Rayl_Meas_Screening_Params%L1B_Rayl_Mean_Emitted_Freq_Min,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Rayleigh_Mean_Emitted_Freq_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Rayl_Meas_Screening_Params%L1B_Rayl_Mean_Emitted_Freq_Max,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Rayleigh_Emitted_Freq_Stdev_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Rayl_Meas_Screening_Params%L1B_Rayl_EmittedFreqStdevThresh,&
         error_flag,unit=unit_Laser_Frequency)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Rayleigh_SNR_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Rayl_Meas_Screening_Params%L1B_Rayleigh_SNR_Min,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L1B_Rayleigh_SNR_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Rayl_Meas_Screening_Params%L1B_Rayleigh_SNR_Max,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Rayleigh_Ground_Bin_Thickness_Threshold"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_Rayl_Meas_Screening_Params%Rayl_Ground_Bin_ThicknessThresh,&
         error_flag,unit=unit_bin_thickness_thresh)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Pixel_Saturation_Threshold"
    call GetIntAs_from_xml_tree(xml_tree,path,&
         L1B_Rayl_Meas_Screening_Params%Pixel_Saturation_Thresh,&
         error_flag,unit=unit_Pixel_Saturation_Thresh)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Ignore_Rayleigh_Meas_Invalid_Switch"
    call GetBoolean_from_xml_tree(xml_tree,path,&
         L1B_Rayl_Meas_Screening_Params%Ignore_Rayl_Meas_Invalid_Switch,&
         error_flag)
    IF (error_flag .ne. no_error) return

    return

  end subroutine GetL1BRayMeasScrParsFromXmlTree
    !  #]
  !-----------------------------------------------------
  subroutine Init_Sat_Char_Data_Scr_Params(Sat_Char_Data_Scr_Params)
    !  #[
    TYPE(Sat_Char_Data_Scr_Params_type), &
         intent(out) :: Sat_Char_Data_Scr_Params

    Sat_Char_Data_Scr_Params%Tripod_Obscur_Corr_Min = missing_indicator_FAdoxy
    Sat_Char_Data_Scr_Params%Tripod_Obscur_Corr_Max = missing_indicator_FAdoxy

  end subroutine Init_Sat_Char_Data_Scr_Params
    !  #]
  subroutine AsciiWrite_SatCharData_Scr_Pars(Sat_Char_Data_Scr_Params,&
                                                 fileunit, prefix, error_flag)
    !  #[
    TYPE(Sat_Char_Data_Scr_Params_type), &
                      intent(in)  :: Sat_Char_Data_Scr_Params
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag
    
    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy

    error_flag = no_error
    
    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Sat_Char_Data_Scr_Params%Tripod_Obscur_Corr_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Tripod_Obscur_Corr_Min   = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Sat_Char_Data_Scr_Params%Tripod_Obscur_Corr_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Tripod_Obscur_Corr_Max   = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_SatCharData_Scr_Pars "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_SatCharData_Scr_Pars
    !  #]
  subroutine Get_SatCharDataScrPars_fr_xml(xml_tree, xml_path, &
                Sat_Char_Data_Scr_Params, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    TYPE(Sat_Char_Data_Scr_Params_type), &
                         intent(out) :: Sat_Char_Data_Scr_Params
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_SatCharDataScrPars_fr_xml():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the Sat_Char_Data_Scr_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/Tripod_Obscur_Corr_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Sat_Char_Data_Scr_Params%Tripod_Obscur_Corr_Min,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Tripod_Obscur_Corr_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Sat_Char_Data_Scr_Params%Tripod_Obscur_Corr_Max,error_flag)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Get_SatCharDataScrPars_fr_xml
    !  #]
  !-----------------------------------------------------
  subroutine Init_MieResp_CalibData_Scr_Pars(Mie_Resp_Calib_Data_Scr_Params)
    !  #[
    TYPE(Mie_RespCalibDataScrParams_type), &
         intent(out) :: Mie_Resp_Calib_Data_Scr_Params
    
    Mie_Resp_Calib_Data_Scr_Params%Meas_Resp_Min = missing_indicator_FAdoxy
    Mie_Resp_Calib_Data_Scr_Params%Meas_Resp_Max = missing_indicator_FAdoxy
    Mie_Resp_Calib_Data_Scr_Params%Meas_Err_Resp_Min = &
         missing_indicator_FAdoxy
    Mie_Resp_Calib_Data_Scr_Params%Meas_Err_Resp_Max = &
         missing_indicator_FAdoxy
    Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Resp_Min = missing_indicator_FAdoxy
    Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Resp_Max = missing_indicator_FAdoxy
    Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Err_Resp_Min = &
         missing_indicator_FAdoxy
    Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Err_Resp_Max = &
         missing_indicator_FAdoxy
    Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Zero_Freq_Min = &
         missing_indicator_FAdoxy
    Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Zero_Freq_Max = &
         missing_indicator_FAdoxy
    Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Mean_Sensitivity_Min = &
         missing_indicator_FAdoxy
    Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Mean_Sensitivity_Max = &
         missing_indicator_FAdoxy
    Mie_Resp_Calib_Data_Scr_Params%Meas_Zero_Freq_Min = missing_indicator_FAdoxy
    Mie_Resp_Calib_Data_Scr_Params%Meas_Zero_Freq_Max = missing_indicator_FAdoxy
    Mie_Resp_Calib_Data_Scr_Params%Meas_Mean_Sensitivity_Min = &
         missing_indicator_FAdoxy
    Mie_Resp_Calib_Data_Scr_Params%Meas_Mean_Sensitivity_Max = &
         missing_indicator_FAdoxy

  end subroutine Init_MieResp_CalibData_Scr_Pars
    !  #]
    !        1234567890123456789012345678901
  subroutine AsciiWr_MieRespCalData_ScrPars(Mie_Resp_Calib_Data_Scr_Params,&
                                            fileunit, prefix, error_flag)
    !  #[
    TYPE(Mie_RespCalibDataScrParams_type), &
                      intent(in) :: Mie_Resp_Calib_Data_Scr_Params
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag
    
    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy

    error_flag = no_error
    
    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Mie_Resp_Calib_Data_Scr_Params%Meas_Resp_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Resp_Min                  = "//trim(str_FAdoxy)//&
         " ["//unit_response//"]"
    call SetFAdoFull_or_Missing(Mie_Resp_Calib_Data_Scr_Params%Meas_Resp_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Resp_Max                  = "//trim(str_FAdoxy)//&
         " ["//unit_response//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Resp_Calib_Data_Scr_Params%Meas_Err_Resp_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Err_Mie_Resp_Min          = "//trim(str_FAdoxy)//&
         " ["//unit_response//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Resp_Calib_Data_Scr_Params%Meas_Err_Resp_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Err_Mie_Resp_Max          = "//trim(str_FAdoxy)//&
         " ["//unit_response//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Resp_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Resp_Min             = "//trim(str_FAdoxy)//&
         " ["//unit_response//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Resp_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Resp_Max             = "//trim(str_FAdoxy)//&
         " ["//unit_response//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Err_Resp_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Err_Mie_Resp_Min     = "//trim(str_FAdoxy)//&
         " ["//unit_response//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Err_Resp_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Err_Mie_Resp_Max     = "//trim(str_FAdoxy)//&
         " ["//unit_response//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Zero_Freq_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Zero_Freq_Min        = "//&
         trim(str_FAdoxy)//" ["//unit_response//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Zero_Freq_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Zero_Freq_Max        = "//&
         trim(str_FAdoxy)//" ["//unit_response//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Mean_Sensitivity_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Mean_Sensitivity_Min = "//trim(str_FAdoxy)//&
         " ["//unit_sensitivity//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Mean_Sensitivity_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Mean_Sensitivity_Max = "//trim(str_FAdoxy)//&
         " ["//unit_sensitivity//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Resp_Calib_Data_Scr_Params%Meas_Zero_Freq_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Zero_Freq_Min             = "//&
         trim(str_FAdoxy)//" ["//unit_response//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Resp_Calib_Data_Scr_Params%Meas_Zero_Freq_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Zero_Freq_Max             = "//&
         trim(str_FAdoxy)//" ["//unit_response//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Resp_Calib_Data_Scr_Params%Meas_Mean_Sensitivity_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Mean_Sensitivity_Min      = "//trim(str_FAdoxy)//&
         " ["//unit_sensitivity//"]"

    call SetFAdoFull_or_Missing(&
         Mie_Resp_Calib_Data_Scr_Params%Meas_Mean_Sensitivity_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Mean_Sensitivity_Max      = "//trim(str_FAdoxy)//&
         " ["//unit_sensitivity//"]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_SatCharData_Scr_Pars "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWr_MieRespCalData_ScrPars
    !  #]
  subroutine Get_MieRespCalibDataScrPars_xml(xml_tree, xml_path, &
                Mie_Resp_Calib_Data_Scr_Params, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    TYPE(Mie_RespCalibDataScrParams_type), &
                         intent(out) :: Mie_Resp_Calib_Data_Scr_Params
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_MieRespCalibDataScrPars_xml():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the Mie_Resp_Calib_Data_Scr_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/Meas_Resp_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Resp_Calib_Data_Scr_Params%Meas_Resp_Min,error_flag,&
         unit=unit_response)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Meas_Resp_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Resp_Calib_Data_Scr_Params%Meas_Resp_Max,error_flag,&
         unit=unit_response)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Meas_Err_Mie_Resp_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Resp_Calib_Data_Scr_Params%Meas_Err_Resp_Min,error_flag,&
         unit=unit_response)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Meas_Err_Mie_Resp_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Resp_Calib_Data_Scr_Params%Meas_Err_Resp_Max,error_flag,&
         unit=unit_response)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Ref_Pulse_Resp_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Resp_Min,error_flag,&
         unit=unit_response)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Ref_Pulse_Resp_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Resp_Max,error_flag,&
         unit=unit_response)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Ref_Pulse_Err_Mie_Resp_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Err_Resp_Min,error_flag,&
         unit=unit_response)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Ref_Pulse_Err_Mie_Resp_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Err_Resp_Max,error_flag,&
         unit=unit_response)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Ref_Pulse_Zero_Freq_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Zero_Freq_Min,&
         error_flag,unit=unit_response)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Ref_Pulse_Zero_Freq_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Zero_Freq_Max,&
         error_flag,unit=unit_response)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Ref_Pulse_Mean_Sensitivity_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Mean_Sensitivity_Min,&
         error_flag,unit=unit_sensitivity)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Ref_Pulse_Mean_Sensitivity_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Resp_Calib_Data_Scr_Params%Ref_Pulse_Mean_Sensitivity_Max,&
         error_flag,unit=unit_sensitivity)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Meas_Zero_Freq_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Resp_Calib_Data_Scr_Params%Meas_Zero_Freq_Min,&
         error_flag,unit=unit_response)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Meas_Zero_Freq_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Resp_Calib_Data_Scr_Params%Meas_Zero_Freq_Max,&
         error_flag,unit=unit_response)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Meas_Mean_Sensitivity_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Resp_Calib_Data_Scr_Params%Meas_Mean_Sensitivity_Min,error_flag,&
         unit=unit_sensitivity)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Meas_Mean_Sensitivity_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         Mie_Resp_Calib_Data_Scr_Params%Meas_Mean_Sensitivity_Max,error_flag,&
         unit=unit_sensitivity)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Get_MieRespCalibDataScrPars_xml
    !  #]
  !-----------------------------------------------------
  subroutine Init_L1B_CalCharData_Scr_Params(L1B_Cal_Char_Data_Scr_Params)
    !  #[
    TYPE(L1B_CalCharData_Scr_Params_type), &
         intent(out):: L1B_Cal_Char_Data_Scr_Params

    call Init_Sat_Char_Data_Scr_Params(&
         L1B_Cal_Char_Data_Scr_Params%Sat_Char_Data_Scr_Params)
    call Init_MieResp_CalibData_Scr_Pars(&
         L1B_Cal_Char_Data_Scr_Params%Mie_Resp_Calib_Data_Scr_Params)

  end subroutine Init_L1B_CalCharData_Scr_Params
    !  #]
  subroutine AsciiWr_L1BCalCharData_ScrPars(L1B_Cal_Char_Data_Scr_Params, &
                                            fileunit, prefix, error_flag)
    !  #[
    TYPE(L1B_CalCharData_Scr_Params_type), &
                      intent(in) :: L1B_Cal_Char_Data_Scr_Params
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag
    
    error_flag = no_error

    call AsciiWrite_SatCharData_Scr_Pars(&
         L1B_Cal_Char_Data_Scr_Params%Sat_Char_Data_Scr_Params, fileunit, &
         trim(prefix)//"%Sat_Char_Data_Scr_Params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWr_MieRespCalData_ScrPars(&
         L1B_Cal_Char_Data_Scr_Params%Mie_Resp_Calib_Data_Scr_Params,fileunit, &
         trim(prefix)//"%Mie_Resp_Calib_Data_Scr_Params", error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine AsciiWr_L1BCalCharData_ScrPars
    !  #]
  subroutine GetL1BCalCharDataScPrs_xml_tree(xml_tree, xml_path, &
                             L1B_Cal_Char_Data_Scr_Params, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    TYPE(L1B_CalCharData_Scr_Params_type), &
                         intent(out) :: L1B_Cal_Char_Data_Scr_Params
    integer,             intent(out) :: error_flag

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in GetL1BCalCharDataScPrs_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the L1B_Cal_Char_Data_Scr_Params XML elements
    !------------------------------

    call Get_SatCharDataScrPars_fr_xml(xml_tree, &
         trim(xml_path)//"/Sat_Char_Data_Screening_Params", &
         L1B_Cal_Char_Data_Scr_Params%Sat_Char_Data_Scr_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call Get_MieRespCalibDataScrPars_xml(xml_tree, &
         trim(xml_path)//"/Mie_Resp_Calib_Data_Screening_Params", &
         L1B_Cal_Char_Data_Scr_Params%Mie_Resp_Calib_Data_Scr_Params, error_flag)
    IF (error_flag .ne. no_error) return

    return

  end subroutine GetL1BCalCharDataScPrs_xml_tree
    !  #]
  !-----------------------------------------------------
  subroutine Init_L1B_GWD_ADS_Scr_Params(L1B_GWD_ADS_Screening_Params)
    !  #[
    TYPE(L1B_GWD_ADS_Scr_Params_type), &
         intent(out) :: L1B_GWD_ADS_Screening_Params

    L1B_GWD_ADS_Screening_Params%Zero_Wind_Corr_Min = missing_indicator_FAdoxy
    L1B_GWD_ADS_Screening_Params%Zero_Wind_Corr_Max = missing_indicator_FAdoxy
    L1B_GWD_ADS_Screening_Params%Zero_Wind_Corr_WeightFactor_Min = &
         missing_indicator_FAdoxy
    L1B_GWD_ADS_Screening_Params%Zero_Wind_Corr_WeightFactor_Max = &
         missing_indicator_FAdoxy
    L1B_GWD_ADS_Screening_Params%Mie_Rayl_Correction_Offset_Min = &
         missing_indicator_FAdoxy
    L1B_GWD_ADS_Screening_Params%Mie_Rayl_Correction_Offset_Max = &
         missing_indicator_FAdoxy

  end subroutine Init_L1B_GWD_ADS_Scr_Params
    !  #]
  subroutine AsciiWrite_L1B_GWD_ADS_Scr_Pars(L1B_GWD_ADS_Screening_Params,&
                                             fileunit, prefix, error_flag)
    !  #[
    TYPE(L1B_GWD_ADS_Scr_Params_type), &
                      intent(in)  :: L1B_GWD_ADS_Screening_Params
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag
    
    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy

    error_flag = no_error
    
    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(&
         L1B_GWD_ADS_Screening_Params%Zero_Wind_Corr_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Zero_Wind_Corr_Min              = "//&
         trim(str_FAdoxy)//" ["//trim(unit_zero_wind_correction)//"]"

    call SetFAdoFull_or_Missing(&
         L1B_GWD_ADS_Screening_Params%Zero_Wind_Corr_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Zero_Wind_Corr_Max              = "//&
         trim(str_FAdoxy)//" ["//trim(unit_zero_wind_correction)//"]"

    call SetFAdoFull_or_Missing(&
         L1B_GWD_ADS_Screening_Params%Zero_Wind_Corr_WeightFactor_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Zero_Wind_Corr_WeightFactor_Min = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         L1B_GWD_ADS_Screening_Params%Zero_Wind_Corr_WeightFactor_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Zero_Wind_Corr_WeightFactor_Max = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         L1B_GWD_ADS_Screening_Params%Mie_Rayl_Correction_Offset_Min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Rayl_Correction_Offset_Min  = "//&
         trim(str_FAdoxy)//" ["//trim(unit_zero_wind_correction)//"]"

    call SetFAdoFull_or_Missing(&
         L1B_GWD_ADS_Screening_Params%Mie_Rayl_Correction_Offset_Max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Rayl_Correction_Offset_Max  = "//&
         trim(str_FAdoxy)//" ["//trim(unit_zero_wind_correction)//"]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L1B_GWD_ADS_Scr_Pars "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L1B_GWD_ADS_Scr_Pars
    !  #]
  subroutine Get_L1B_GWD_ADS_Scr_Pars_fr_xml(xml_tree, xml_path, &
                L1B_GWD_ADS_Screening_Params, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    TYPE(L1B_GWD_ADS_Scr_Params_type), &
                         intent(out) :: L1B_GWD_ADS_Screening_Params
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_L1B_GWD_ADS_Scr_Pars_fr_xml():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the L1B_GWD_ADS_Screening_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/Zero_Wind_Corr_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GWD_ADS_Screening_Params%Zero_Wind_Corr_Min,error_flag,&
         unit=unit_zero_wind_correction)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Zero_Wind_Corr_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GWD_ADS_Screening_Params%Zero_Wind_Corr_Max,error_flag,&
         unit=unit_zero_wind_correction)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Zero_Wind_Corr_Weight_Factor_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GWD_ADS_Screening_Params%Zero_Wind_Corr_WeightFactor_Min,&
         error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Zero_Wind_Corr_Weight_Factor_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GWD_ADS_Screening_Params%Zero_Wind_Corr_WeightFactor_Max,&
         error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Mie_Rayl_Correction_Offset_Min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GWD_ADS_Screening_Params%Mie_Rayl_Correction_Offset_Min,error_flag,&
         unit=unit_zero_wind_correction)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/Mie_Rayl_Correction_Offset_Max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L1B_GWD_ADS_Screening_Params%Mie_Rayl_Correction_Offset_Max,error_flag,&
         unit=unit_zero_wind_correction)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Get_L1B_GWD_ADS_Scr_Pars_fr_xml
    !  #]
  !-----------------------------------------------------
  subroutine Init_L1B_Screening_Params(L1B_Screening_Params)
    !  #[
    TYPE(L1B_Screening_Params_type), intent(out) :: L1B_Screening_Params

    call Init_L1B_GeolocScreening_Params(&
         L1B_Screening_Params%L1B_GeolocScreening_Params)
    call Init_L1B_Obs_Screening_Params(&
         L1B_Screening_Params%L1B_Obs_Screening_Params)
    call Init_L1B_Mie_Meas_Scr_Params(&
         L1B_Screening_Params%L1B_Mie_Meas_Screening_Params)
    call Init_L1B_Rayl_Meas_Scr_Params(&
         L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params)
    call Init_L1B_CalCharData_Scr_Params(&
         L1B_Screening_Params%L1B_Cal_Char_Data_Scr_Params)
    call Init_L1B_GWD_ADS_Scr_Params(&
         L1B_Screening_Params%L1B_GWD_ADS_Screening_Params)

  end subroutine Init_L1B_Screening_Params
    !  #]
  subroutine AsciiWrite_L1B_Screening_Params(L1B_Screening_Params, fileunit,&
                                             prefix, error_flag)
    !  #[
    TYPE(L1B_Screening_Params_type), intent(in)  :: L1B_Screening_Params
    integer,                         intent(in)  :: fileunit
    character(len=*),                intent(in)  :: prefix
    integer,                         intent(out) :: error_flag
    
    error_flag = no_error

    call AsciiWrite_L1B_GeolocScr_Params(&
         L1B_Screening_Params%L1B_GeolocScreening_Params, fileunit, &
         trim(prefix)//"%L1B_GeolocScreening_Params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_L1B_Obs_Scr_Params(&
         L1B_Screening_Params%L1B_Obs_Screening_Params, fileunit, &
         trim(prefix)//"%L1B_Obs_Screening_Params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_L1B_MieMeasScrParams(&
         L1B_Screening_Params%L1B_Mie_Meas_Screening_Params, fileunit, &
         trim(prefix)//"%L1B_Mie_Meas_Screening_Params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_L1BRaylMeasScrParams(&
         L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params, fileunit, &
         trim(prefix)//"%L1B_Rayl_Meas_Screening_Params", error_flag)
    IF (error_flag .ne. no_error) return
    
    call AsciiWr_L1BCalCharData_ScrPars(&
         L1B_Screening_Params%L1B_Cal_Char_Data_Scr_Params, fileunit, &
         trim(prefix)//"%L1B_Cal_Char_Data_Scr_Params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_L1B_GWD_ADS_Scr_Pars(&
         L1B_Screening_Params%L1B_GWD_ADS_Screening_Params, fileunit, &
         trim(prefix)//"%L1B_GWD_ADS_Screening_Params", error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine AsciiWrite_L1B_Screening_Params
    !  #]
  subroutine Get_L1BScrParams_from_xml_tree(xml_tree, xml_path, &
                                 L1B_Screening_Params, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    TYPE(L1B_Screening_Params_type), &
                         intent(out) :: L1B_Screening_Params
    integer,             intent(out) :: error_flag

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_L1BScrParams_from_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the L1B_Screening_Params XML elements
    !------------------------------

    call Get_L1BGeolocScrPars_fr_xmltree(xml_tree, &
         trim(xml_path)//"/L1B_Geolocation_Screening_Params", &
         L1B_Screening_Params%L1B_GeolocScreening_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call Get_L1BObsScrPars_from_xmltree(xml_tree, &
         trim(xml_path)//"/L1B_Obs_Screening_Params", &
         L1B_Screening_Params%L1B_Obs_Screening_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call GetL1BMieMeasScrParsFromXmlTree(xml_tree, &
         trim(xml_path)//"/L1B_Mie_Meas_Screening_Params", &
         L1B_Screening_Params%L1B_Mie_Meas_Screening_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call GetL1BRayMeasScrParsFromXmlTree(xml_tree, &
         trim(xml_path)//"/L1B_Rayleigh_Meas_Screening_Params", &
         L1B_Screening_Params%L1B_Rayl_Meas_Screening_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call GetL1BCalCharDataScPrs_xml_tree(xml_tree, &
         xml_path//"/L1B_Cal_Char_Data_Screening_Params", &
         L1B_Screening_Params%L1B_Cal_Char_Data_Scr_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call Get_L1B_GWD_ADS_Scr_Pars_fr_xml(xml_tree, &
         xml_path//"/L1B_GWD_ADS_Screening_Params", &
         L1B_Screening_Params%L1B_GWD_ADS_Screening_Params, error_flag)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Get_L1BScrParams_from_xml_tree
    !  #]
  !-----------------------------------------------------
  subroutine Init_L2B_AMD_Screening_Params(L2B_AMD_Screening_Params)
    !  #[
    TYPE(L2B_AMD_Screening_Params_type), &
         intent(out) :: L2B_AMD_Screening_Params

    L2B_AMD_Screening_Params%L2B_AMD_p_min = &
         missing_indicator_FAdoxy
    L2B_AMD_Screening_Params%L2B_AMD_p_max = &
         missing_indicator_FAdoxy
    L2B_AMD_Screening_Params%L2B_AMD_T_min = &
         missing_indicator_FAdoxy
    L2B_AMD_Screening_Params%L2B_AMD_T_max = &
         missing_indicator_FAdoxy

  end subroutine Init_L2B_AMD_Screening_Params
    !  #]
  subroutine AsciiWrite_L2B_AMD_Scr_Params(&
              L2B_AMD_Screening_Params,fileunit, prefix, error_flag)
    !  #[
    TYPE(L2B_AMD_Screening_Params_type), &
                      intent(in)  :: L2B_AMD_Screening_Params
    integer,          intent(in)  :: fileunit
    character(len=*), intent(in)  :: prefix
    integer,          intent(out) :: error_flag
    
    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy

    error_flag = no_error
    
    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(&
         L2B_AMD_Screening_Params%L2B_AMD_p_min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L2B_AMD_p_min                  = "//&
         trim(str_FAdoxy)//" ["//unit_L2B_AMD_p//"]"

    call SetFAdoFull_or_Missing(&
         L2B_AMD_Screening_Params%L2B_AMD_p_max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L2B_AMD_p_max                  = "//&
         trim(str_FAdoxy)//" ["//unit_L2B_AMD_p//"]"

    call SetFAdoFull_or_Missing(&
         L2B_AMD_Screening_Params%L2B_AMD_T_min,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L2B_AMD_T_min                  = "//&
         trim(str_FAdoxy)//" ["//unit_L2B_AMD_T//"]"

    call SetFAdoFull_or_Missing(&
         L2B_AMD_Screening_Params%L2B_AMD_T_max,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%L2B_AMD_T_max                  = "//&
         trim(str_FAdoxy)//" ["//unit_L2B_AMD_T//"]"

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_AMD_Scr_Params "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return
   
  end subroutine AsciiWrite_L2B_AMD_Scr_Params
    !  #]

  subroutine Get_L2BAMDScrParamsFromXmlTree(xml_tree, xml_path, &
              L2B_AMD_Screening_Params, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    TYPE(L2B_AMD_Screening_Params_type), &
                         intent(out) :: L2B_AMD_Screening_Params
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len)  :: path

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_L2BAMDScrParamsFromXmlTree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the L2B_AMD_Screening_Params XML elements
    !------------------------------

    path = trim(xml_path)//"/L2B_AMD_p_min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L2B_AMD_Screening_Params%L2B_AMD_p_min,&
         error_flag,unit=unit_L2B_AMD_p)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L2B_AMD_p_max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L2B_AMD_Screening_Params%L2B_AMD_p_max,&
         error_flag,unit=unit_L2B_AMD_p)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L2B_AMD_T_min"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L2B_AMD_Screening_Params%L2B_AMD_T_min,&
         error_flag,unit=unit_L2B_AMD_T)
    IF (error_flag .ne. no_error) return

    path = trim(xml_path)//"/L2B_AMD_T_max"
    call GetFAdoxy_from_xml_tree(xml_tree,path,&
         L2B_AMD_Screening_Params%L2B_AMD_T_max,&
         error_flag,unit=unit_L2B_AMD_T)
    IF (error_flag .ne. no_error) return

    return

  end subroutine Get_L2BAMDScrParamsFromXmlTree
    !  #]
  !-----------------------------------------------------
  subroutine Init_Screening_Params(Screening_Params)
    !  #[
    TYPE(Screening_Params_type), intent(out) :: Screening_Params

    call Init_L1B_Screening_Params(&
                   Screening_Params%L1B_Screening_Params)
    call Init_L2B_AMD_Screening_Params(&
                   Screening_Params%L2B_AMD_Screening_Params)

  end subroutine Init_Screening_Params
    !  #]
  subroutine AsciiWrite_Screening_Params(Screening_Params, fileunit, &
                                         prefix, error_flag)
    !  #[
    TYPE(Screening_Params_type), intent(in)  :: Screening_Params
    integer,                     intent(in)  :: fileunit
    character(len=*),            intent(in)  :: prefix
    integer,                     intent(out) :: error_flag
    
    error_flag = no_error

    call AsciiWrite_L1B_Screening_Params(&
         Screening_Params%L1B_Screening_Params, fileunit, &
         trim(prefix)//"%L1B_Screening_Params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_L2B_AMD_Scr_Params(&
         Screening_Params%L2B_AMD_Screening_Params,fileunit,&
         trim(prefix)//"%L2B_AMD_Screening_Params",error_flag)
    IF (error_flag .ne. no_error) return

    return

  end subroutine AsciiWrite_Screening_Params
    !  #]
  subroutine Get_Scr_Params_from_xml_tree(xml_tree, xml_path, &
                                          Screening_Params, error_flag)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    TYPE(Screening_Params_type), &
                         intent(out) :: Screening_Params
    integer,             intent(out) :: error_flag

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_Scr_Params_from_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the Screening_Params XML elements
    !------------------------------

    call Get_L1BScrParams_from_xml_tree(xml_tree, &
         trim(xml_path)//"/L1B_Screening_Params", &
         Screening_Params%L1B_Screening_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call Get_L2BAMDScrParamsFromXmlTree(xml_tree, &
         trim(xml_path)//"/L2B_AMD_Screening_Params", &
         Screening_Params%L2B_AMD_Screening_Params, error_flag)
    IF (error_flag .ne. no_error) return

    !    1234567890123456789012345678901

    return

  end subroutine Get_Scr_Params_from_xml_tree
    !  #]
  !  #]
  !-----------------------------------------------------
  !  #[ main data structures
  subroutine Init_L2B_AuxPar_Data(Data,error_flag)
    !  #[
    TYPE(L2B_AuxParData_type), pointer     :: Data       ! input/output
    integer,                   intent(out) :: error_flag ! output

    error_flag = no_error

    IF (.not. associated(Data)) THEN
       call logmsg(log_error,"ERROR in Init_L2B_AuxPar_Data: "//&
            "the pointer to Data seems not associated")
       error_flag = error_programming
       return
    END IF
    
    call Init_FH_Default_Fields( Data%FH_Default_Fields)
    call Init_MPH_Default_Fields(Data%MPH_Default_Fields)
    call Init_WVM_Params(        Data%WVM_Params)
    call Init_Screening_Params(  Data%Screening_Params)

  end subroutine Init_L2B_AuxPar_Data
    !  #]
  subroutine Delete_L2B_AuxPar_Data(Data)
    !  #[
    TYPE(L2B_AuxParData_type), pointer     :: Data       ! input/output

    IF (.not. associated(Data)) return ! nothing to do
    
    call Delete_WVM_Params(Data%WVM_Params)

  end subroutine Delete_L2B_AuxPar_Data
    !  #]
  subroutine AsciiWrite_L2B_AuxPar_Data(Data, fileunit, prefix, error_flag)
    !  #[
    TYPE(L2B_AuxParData_type), pointer     :: Data
    integer,                   intent(in)  :: fileunit
    character(len=*),          intent(in)  :: prefix
    integer,                   intent(out) :: error_flag
    
    error_flag = no_error

    IF (.not. associated(Data)) THEN
       write(fileunit,"(a)",err=999) trim(prefix)//" [seems not associated]"
       return
    END IF

    call AsciiWrite_FH_Default_Fields(Data%FH_Default_Fields, fileunit, &
         trim(prefix)//"%FH_Default_Fields", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_MPH_Default_Fields(Data%MPH_Default_Fields, fileunit, &
         trim(prefix)//"%MPH_Default_Fields", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_WVM_Params(Data%WVM_Params, fileunit, &
         trim(prefix)//"%WVM_Params", error_flag)
    IF (error_flag .ne. no_error) return

    call AsciiWrite_Screening_Params(Data%Screening_Params, fileunit, &
         trim(prefix)//"%Screening_Params", error_flag)
    IF (error_flag .ne. no_error) return

    return

999 call logmsg(log_error,"ERROR in AsciiWrite_L2B_AuxPar_Data "//&
                          "error while writing to outputfile")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_AuxPar_Data
    !  #]
  subroutine Get_L2BAuxParData_from_xml_tree(xml_tree,xml_path,Data,error_flag)
    !  #[
    TYPE(xml_node_type),       pointer     :: xml_tree
    character(len=*),          intent(in)  :: xml_path
    TYPE(L2B_AuxParData_type), pointer     :: Data       ! input/output
    integer,                   intent(out) :: error_flag ! output

    ! init
    error_flag = no_error

    IF (.not. associated(xml_tree)) THEN
       call logmsg(log_error,"ERROR in Get_L2BAuxParData_from_xml_tree():"//&
            "the pointer xml_tree seems not associated !!!")
       error_flag = error_programming
       return
    END IF

    !------------------------------
    ! copying the Data XML elements
    !------------------------------

    IF (.not. associated(Data)) THEN
       call logmsg(log_error,"ERROR in Init_L2B_AuxPar_Data: "//&
            "the pointer to Data seems not associated")
       error_flag = error_programming
       return
    END IF
    
    call  Get_FH_Def_Flds_from_xml_tree(xml_tree, &
         trim(xml_path)//"/FH_Default_Fields", &
         Data%FH_Default_Fields, error_flag)
    IF (error_flag .ne. no_error) return

    call  Get_MPH_Def_Flds_from_xml_tree(xml_tree, &
         trim(xml_path)//"/MPH_Default_Fields", &
         Data%MPH_Default_Fields, error_flag)
    IF (error_flag .ne. no_error) return

    call  Get_WVM_Params_from_xml_tree(xml_tree, &
         trim(xml_path)//"/WVM_Params", &
         Data%WVM_Params, error_flag)
    IF (error_flag .ne. no_error) return

    call  Get_Scr_Params_from_xml_tree(xml_tree, &
         trim(xml_path)//"/Screening_Params", &
         Data%Screening_Params, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine Get_L2BAuxParData_from_xml_tree
    !  #]
  !-----------------------------------------------------
  subroutine Init_L2B_AuxPar(L2B_AuxPar,error_flag)
    !  #[
    TYPE(L2B_AuxPar_Type), intent(out) :: L2B_AuxPar ! output
    integer,               intent(out) :: error_flag ! output

    error_flag = no_error

    ! init the datastructure
    nullify(L2B_AuxPar%FH)
    nullify(L2B_AuxPar%MPH)
    nullify(L2B_AuxPar%SPH)

     ! the attached dataset
    nullify(L2B_AuxPar%Data)

  end subroutine Init_L2B_AuxPar
    !  #]
  subroutine Delete_L2B_AuxPar(L2B_AuxPar)
    !  #[
    TYPE(L2B_AuxPar_Type), intent(inout) :: L2B_AuxPar ! input/output

    ! clean up the header datastructures
    IF (associated(L2B_AuxPar%SPH)) call Delete_L2B_AuxPar_SPH(L2B_AuxPar%SPH)

    ! init the datastructure
    IF (associated(L2B_AuxPar%FH))  deallocate(L2B_AuxPar%FH)
    IF (associated(L2B_AuxPar%MPH)) deallocate(L2B_AuxPar%MPH)
    IF (associated(L2B_AuxPar%SPH)) deallocate(L2B_AuxPar%SPH)

    ! the attached dataset
    IF (associated(L2B_AuxPar%Data)) THEN
       call Delete_L2B_AuxPar_Data(L2B_AuxPar%Data)
       deallocate(L2B_AuxPar%Data)
    END IF

  end subroutine Delete_L2B_AuxPar
    !  #]
  subroutine Print_L2B_AuxPar(L2B_AuxPar, prefix, error_flag)
    !  #[ ascii output to screen
    TYPE(L2B_AuxPar_Type), intent(in)  :: L2B_AuxPar ! input
    character(len=*),      intent(in)  :: prefix     ! input
    integer,               intent(out) :: error_flag ! output

    error_flag = no_error

    call AsciiWrite_L2B_AuxPar(L2B_AuxPar,fileunit_stdout,prefix,error_flag)
    IF (error_flag .ne. no_error) return
    
  end subroutine Print_L2B_AuxPar
  !  #]                           
  subroutine AsciiWrite_L2B_AuxPar(L2B_AuxPar, fileunit, prefix, error_flag)
    !  #[
    TYPE(L2B_AuxPar_Type), intent(in)  :: L2B_AuxPar ! input
    integer,               intent(in)  :: fileunit   ! input
    character(len=*),      intent(in)  :: prefix     ! input
    integer,               intent(out) :: error_flag ! output
    
    error_flag = no_error

    write(fileunit,"(a)",err=999) "=================================="
    write(fileunit,"(a)",err=999) &
         "contents of the "//trim(prefix)//" datastructure:"
    write(fileunit,"(a)",err=999) "=================================="

    call AsciiWrite_FH( L2B_AuxPar%FH, fileunit,&
                        prefix=trim(prefix)//"%FH",error_flag=error_flag)
    IF(error_flag .ne. no_error) return
    call AsciiWrite_MPH(L2B_AuxPar%MPH,fileunit,&
                        prefix=trim(prefix)//"%MPH",error_flag=error_flag)
    IF(error_flag .ne. no_error) return
    call AsciiWrite_L2B_AuxPar_SPH(L2B_AuxPar%SPH,&
                        fileunit,trim(prefix)//"%SPH",error_flag=error_flag)
    IF(error_flag .ne. no_error) return

    ! the attached dataset
    call AsciiWrite_L2B_AuxPar_Data(L2B_AuxPar%Data, fileunit, &
                                    prefix=trim(prefix)//"%Data",&
                                    error_flag=error_flag)
    IF(error_flag .ne. no_error) return

    return

999 call logmsg(log_error,"error writing to ascii file")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L2B_AuxPar
    !  #]
  !  #]
  !-----------------------------------------------------
  !  #[ routines to get threshold profiles
  subroutine Get_Threshold_Profile_SR_Mie(Classification_Params,&
                 Threshold_Profile_SR_Mie, error_flag)
    !  #[
    TYPE(Classification_Params_Type), &
                        intent(in)  :: Classification_Params    ! input
    TYPE(profile_type), intent(out) :: Threshold_Profile_SR_Mie ! result
    integer,            intent(out) :: error_flag               ! output
    
    error_flag = no_error

    IF (.not. associated(Classification_Params%Threshold_SR_Mie)) THEN
       call logmsg(log_error,"ERROR in Get_Threshold_Profile_SR_Mie: "//&
            "Classification_Params%Threshold_SR_mie(:) "//&
            "seems not associated")
       error_flag = error_programming
       return
    END IF

    ! init the profile and convert altitude from [km] to [m]
    call init_profile(Threshold_Profile_SR_Mie,&
         Classification_Params%Threshold_SR_Mie(:)%Altitude*1.e3_r8_,&
         Classification_Params%Threshold_SR_Mie(:)%Threshold_Value,&
         size(Classification_Params%Threshold_SR_Mie),&
         "Threshold_Profile_SR_mie", error_flag, &
         interpolation_type      = interp_type_linear,&
         extrapolation_type_down = extrap_type_linear,&
         extrapolation_type_up   = extrap_type_linear)
    IF (error_flag .ne. no_error) return

  end subroutine Get_Threshold_Profile_SR_Mie
    !  #]
  subroutine Get_Threshold_Profile_SR_Rayl(Classification_Params,&
                 Threshold_Profile_SR_Rayl, error_flag)
    !  #[
    TYPE(Classification_Params_Type), &
                        intent(in)  :: Classification_Params     ! input
    TYPE(profile_type), intent(out) :: Threshold_Profile_SR_Rayl ! result
    integer,            intent(out) :: error_flag                ! output
    
    error_flag = no_error

    IF (.not. associated(Classification_Params%Threshold_SR_Rayl)) THEN
       call logmsg(log_error,"ERROR in Get_Threshold_Profile_SR_Rayl: "//&
            "Classification_Params%Threshold_SR_Rayl(:) "//&
            "seems not associated")
       error_flag = error_programming
       return
    END IF

    ! init the profile and convert altitude from [km] to [m]
    call init_profile(Threshold_Profile_SR_Rayl,&
         Classification_Params%Threshold_SR_Rayl(:)%Altitude*1.e3_r8_,&
         Classification_Params%Threshold_SR_Rayl(:)%Threshold_Value,&
         size(Classification_Params%Threshold_SR_Rayl),&
         "Threshold_Profile_SR_Rayl", error_flag, &
         interpolation_type      = interp_type_linear,&
         extrapolation_type_down = extrap_type_linear,&
         extrapolation_type_up   = extrap_type_linear)
    IF (error_flag .ne. no_error) return

  end subroutine Get_Threshold_Profile_SR_Rayl
    !  #]
  subroutine Get_Threshold_Profile_Ext_Mie(Classification_Params,&
                 Threshold_Profile_Ext_Mie, error_flag)
    !  #[
    TYPE(Classification_Params_Type), &
                        intent(in)  :: Classification_Params     ! input
    TYPE(profile_type), intent(out) :: Threshold_Profile_Ext_Mie ! result
    integer,            intent(out) :: error_flag                ! output
    
    error_flag = no_error

    IF (.not. associated(Classification_Params%Threshold_Ext_Mie)) THEN
       call logmsg(log_error,"ERROR in Get_Threshold_Profile_Ext_Mie: "//&
            "Classification_Params%Threshold_Ext_mie(:) "//&
            "seems not associated")
       error_flag = error_programming
       return
    END IF

    ! init the profile and convert altitude from [km] to [m]
    call init_profile(Threshold_Profile_Ext_Mie,&
         Classification_Params%Threshold_Ext_Mie(:)%Altitude*1.e3_r8_,&
         Classification_Params%Threshold_Ext_Mie(:)%Threshold_Value,&
         size(Classification_Params%Threshold_Ext_Mie),&
         "Threshold_Profile_Ext_mie", error_flag, &
         interpolation_type      = interp_type_linear,&
         extrapolation_type_down = extrap_type_linear,&
         extrapolation_type_up   = extrap_type_linear)
    IF (error_flag .ne. no_error) return
    
  end subroutine Get_Threshold_Profile_Ext_Mie
    !  #]
  subroutine Get_Threshold_Profile_Ext_Rayl(Classification_Params,&
                 Threshold_Profile_Ext_Rayl, error_flag)
    !  #[
    TYPE(Classification_Params_Type), &
                        intent(in)  :: Classification_Params      ! input
    TYPE(profile_type), intent(out) :: Threshold_Profile_Ext_Rayl ! result
    integer,            intent(out) :: error_flag                 ! output
    
    error_flag = no_error

    IF (.not. associated(Classification_Params%Threshold_Ext_Rayl)) THEN
       call logmsg(log_error,"ERROR in Get_Threshold_Profile_Ext_Rayl: "//&
            "Classification_Params%Threshold_Ext_Rayl(:) "//&
            "seems not associated")
       error_flag = error_programming
       return
    END IF

    ! init the profile and convert altitude from [km] to [m]
    call init_profile(Threshold_Profile_Ext_Rayl,&
         Classification_Params%Threshold_Ext_Rayl(:)%Altitude*1.e3_r8_,&
         Classification_Params%Threshold_Ext_Rayl(:)%Threshold_Value,&
         size(Classification_Params%Threshold_Ext_Rayl),&
         "Threshold_Profile_Ext_Rayl", error_flag, &
         interpolation_type      = interp_type_linear,&
         extrapolation_type_down = extrap_type_linear,&
         extrapolation_type_up   = extrap_type_linear)
    IF (error_flag .ne. no_error) return

  end subroutine Get_Threshold_Profile_Ext_Rayl
    !  #]
  !  #]
  !-----------------------------------------------------
end module L2B_AuxPar_DataStructure
