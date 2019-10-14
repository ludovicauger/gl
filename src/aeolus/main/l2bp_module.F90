module L2BP_module
  !  #[ Description
  !
  !        this module contains the
  !        subroutines performing the main tasks of the L2B processor
  !     
  !     created 26-07-2005 by: J. de Kloe, KNMI, and David Tan, ECMWF
  !     mostly copied from the L2B_processor.F90 file
  !
  ! Modifications:
  ! 26-jul-2005 J. de Kloe  initial version
  ! 04-aug-2005 D. Tan,     Read raw AMD in EE-format
  ! 26-aug-2005 D. Tan,     Specify skip of zero in interface to
  !                         reading of AMD profiles in ODB ascii format
  ! 29-sep-2005 J. de Kloe, adapted to change in datastruct definition
  ! 06-oct-2005 D. Tan,     Use L1B file(EE-format)in primary processing
  ! 26-oct-2005 J. de Kloe, removed memory leaks for multiple BRC's
  ! 04-Nov-2005 J. de Kloe, added use of Rayleigh MDS
  ! 15-Nov-2005 J. de Kloe, added different classification possibilities
  !                         and change the architecture to allow
  !                         choosing between them
  ! 28-Nov-2005 P. Poli     added call to WriteL2B and adequate wrapper
  ! 30-Nov-2005 P. Poli     changed L2B variable into an array so that
  !                         it can store several BRCs (important for
  !                         writing out!)
  ! 19-Dec-2005 J. de Kloe  small correction on allocatable L2B array
  ! 02-Jan-2006 J. de Kloe, added code to allow using the actual 
  !                         numbers from the L1B inputfile
  ! 11-Jan-2006 J. de Kloe  added use of new DateTime type
  ! 12-Jan-2006 J. de Kloe  added use of new OpticalProperties module
  ! 12-Jan-2006 J. de Kloe  added new methods switch for backscat calc.
  ! 11-Jan-2006 J. de Kloe  added use of the new DateTime type
  ! 16-Jan-2006 J. de Kloe  corrected determining of Num_BRC 
  ! 18-Jan-2006 J. de Kloe  corrected a bug in the use of btest()
  ! 22-Feb-2006 P. Poli     upgrade to DLR IODD L1B-IODD.231105
  ! 22-Feb-2006 J. de Kloe  Precision changes, r_/r8_.
  ! 04-Apr-2006 J. de Kloe  added Logging module, 
  !                         removed temporary ascii outputfile
  ! 11-Apr-2006 P. Poli     added use of RBC file in EE-CFI format
  ! 12-Apr-2006 D. Tan      Switches use_ECF_AX and use_ECF_truncated.
  ! 21-Apr-2006 D. Tan      Interface to AUX_MET EE-format
  ! 28-Apr-2006 P. Poli     Pass RBCfilename to WriteL2Bfile
  ! 02-May-2006 J. de Kloe  added Copy_JobOrderData_Items 
  ! 23-May-2006 D. Tan,     Include L2B_AuxPar argument to subroutines
  ! 22-Jun-2006 D. Tan      Prepare for matchup of L2B BRC and AMD DSR.
  ! 03-Jul-2006 D. Tan      Bugfix to indexing of Raw_Profiles
  ! 20-Jul-2006 J. de Kloe  big reshuffle of code to create a clear 
  !                         interface to the L2BP_primary subroutine 
  !                         and enable creating a dummy 
  !                         Find_Matching_AMD_Profile() routine
  ! 09-Aug-2006 J. de Kloe  added more use of JobOrder and AuxPar items
  !                         and reorganised classification calls
  ! 24-Jul-2006 D. Tan      Change workaround in Load_All_AMD_Profiles
  ! 17-Aug-2006 P. Poli     Removed obsolete variables
  ! 31-Aug-2006 D. Tan      Use HLOS_retrieval module
  ! 08-Sep-2006 J. de Kloe  disabled a test print
  ! 15-Sep-2006 J. de Kloe  moved copy routines for extinction and
  !                         backscatter into the Opt. Properties module,
  !                         added Mie hlos profile printing
  ! 05-Oct-2006 J. de Kloe  added use of the WorkingDataStructure
  ! 23-Oct-2006 D. Tan      Use of WorkingDataStructure for old
  !                         L2B-working data elements
  ! 01-Nov-2006 J. de Kloe  implemented Find_Matching_AMD_Profile()
  ! 10-Nov_2006 J. de Kloe  moved the Load_All_AMD_Profiles routine 
  !                         to readamddata.F90, and moved 
  !                         Copy_L1B_fields2WorkingArrays to 
  !                         working_datastructure.F90, and moved 
  !                         Copy_JobOrderData_Items to l2b_proc_settings
  ! 10-Nov_2006 J. de Kloe  moved the Find_Matching_AMD_Profile()
  !                         routine into its own module in a new
  !                         directory named Match_AMD
  ! 13-Nov-2006 J. de Kloe  renamed Format_L2B_Output to 
  !                         Format_and_Copy_WD_to_L2B_Outp and copying
  !                         now from the working data struct
  ! 19-Feb-2007 J. de Kloe  added some lines to copy N_Obs_*_Actual
  ! 17-Apr-2007 D. Tan      Remove obsolete routine from Use statement
  ! 18-Apr-2007 D. Tan      Geoid in Copy_RawNWP_Prof_to_WorkingData
  ! 24-Apr-2007 D. Tan      Remove obsolete use of AuxPreProc_ecmwf_module.
  ! 24-Apr-2007 J. de Kloe  phase out the SummaryVars code
  ! 03-May-2007 D. Tan      Simplification: Copy_AMD_to_WorkingData()
  ! 29-May-2007 D. Tan      Move Copy_AMD_to_WorkingData() and
  !                            subsidiary routines to auxiliary module.
  ! 06-Jun-2007 P. Poli     Suggest to Phase out WorkingData in 
  !                         Screen_L1B_Data
  !                         Add L2B%PCD_ADS as input of Classify
  ! 18-Jul-2007 D. Tan      Import aeolus_l2bp_setup and
  !                         aeolus_l2bp_unsetup from L2B_processor.F90
  ! 27-Jul-2007 J. de Kloe  moved call InitLatLonRanges() from the
  !                         aeolus_l2bp_setup routine to the main loop
  !                         in L2B_processor.F90
  !                         Added Init_Headers=.false. in call to
  !                         Init_L2BC_DataStructure.
  ! 30-Jul-2007 P. Poli     Make RBC dataflow explicit
  ! 22-Aug-2007 P. Poli     Move matching and screening from
  !                         L2BP_primary to aeolus_l2bp_prepare_primary
  ! 28-Aug-2007 D. Tan      Remove references to obsolete routines.
  ! 03-Sep-2007 P. Poli     Introduced L1B_Headers and L2B_Headers,
  !                         change L1B_DataType to L1B_BRC_DataType and
  !                         L1B_HDR_DataType, change L2BC_DataType to 
  !                         L2BC_BRC_DataType and L2BC_HDR_DataType
  ! 02-Oct-2007 J. de Kloe  added RBC parameter to InitOpticalProperties
  ! 05-Oct-2007 J. de Kloe  added use of the new Meas_Selection_Weighting 
  !                         module. And some cleaning up: changed a number
  !                         of print statements into logmsg() calls
  ! 10-Oct-2007 J. de Kloe  adapted Fill_L2BC_FH to take into account the 
  !                         FH_Default_Fields
  ! 18-Oct-2007 J. de Kloe  adapted Fill_Remaining_L2BC_MPH_Items to take
  !                         into account the MPH_Default_Fields
  ! 19-Oct-2007 P. Poli     Split AMD_DataType in two parts:
  !                         AMD_HDR_DataType and AMD_BRC_DataType
  !                         Add import/export routines for AMD and
  !                         export routine for L2B BRC data
  ! 06-Dec-2007 J. de Kloe  changed the interface for 
  !                         Fill_Remaining_L2BC_MPH_Items to allow use
  !                         of proper values in stead, needed in case 
  !                         only a selection of BRC's has been processed
  ! 07-Dec-2007 J. de Kloe  changed interface for subroutine 
  !                         aeolus_l2bp_fill_L2B_Headers to allow passing
  !                         JobOrder items to the filling routines for
  !                         FH/MPH and changed Fill_Remaining_L2BC_MPH_Items
  !                         to have L2BP_Settings as input
  ! 21-Dec-2007 P. Poli     added aeolus_l2bp_load_data_to_vdas and
  !                         aeolus_l2bp_clear_vdas
  ! 03-Jan-2008 J. de Kloe  removed several memory leaks from the virtual das
  ! 16-Jan-2008 J. de Kloe  phase out integer kind i_
  ! 17-Jan-2008 J. de Kloe  removed a last few 64bit incompatibilities
  ! 21-Feb-2008 P. Poli     add optional flag_init_only in routines
  !                         aeolus_l2bp_import_one_[AMD/L1B]_BRC
  ! 28-Feb-2008 J. de Kloe  changed some hardcoded reals to r8_ type
  ! 12-Mar-2008 J. de Kloe  adapt to changed interface of DirectBinaryIO
  ! 27-Mar-2008 J. de Kloe  added a call to Close_Logging
  ! 17-Jul-2008 J. de Kloe  add a call to CheckWarmupPulsesUsed, just 
  !                         before the Select_And_Weigh_*_Meas steps
  ! 23-Jul-2008 D. Tan      Allow unequal Num_DSRs for nadir/off-nadir AMD
  ! 11-Aug-2008 Tan/Poli    Optional args for
  !                         aeolus_l2bp_import_one_[AMD/L1B]_BRC
  ! 08-Sep-2008 J. de Kloe  added calls to LogWrite_RayleighSelectionMap
  !                         and to LogWrite_MieSelectionMap
  ! 30-Sep-2008 J. de Kloe  add usage of new routine Screen_RBC_Data
  ! 01-Oct-2008 J. de Kloe  remove unused workaround in ReadJobOrderFile
  ! 23-Oct-2008 J. de Kloe  adapted to changed InitWorkingdata call
  ! 27-Oct-2008 J. de Kloe  adapted to new interface 
  !                         of Init_L1B_BRC_DataStructure
  ! 01-Dec-2008 J. de Kloe  adapted call to Process_Rayleigh_Observations
  !                         to changed interface (addition of L2B_AuxPar)
  ! 02-Dec-2008 D. Tan      Correct typos in 2 prefix settings
  ! 08 Dec-2008 J. de Kloe  added standalone_version switch to
  !                         Copy_JobOrderData_Items
  ! 27-Jan-2009 J. de Kloe  moved the Close_Logging() routine to be at the 
  !                         bottom of the main program in L2B_processor.F90
  !                         (in case of standalone processing)
  ! 30-Jan-2009 D. Tan      Shift setting of local variables (Num_Records_*)
  !                         in aeolus_l2bp_import_one_AMD_BRC
  ! 13-Feb-2009 J. de Kloe  change standalone_version parameter in 
  !                         aeolus_l2bp_unsetup to be no longer optional
  ! 16-Apr-2009 J. de Kloe  fixed lat,lon,alt problem with L1B v1.11 and
  !                         newer
  ! 06-May-2009 J. de Kloe  add new switch Allow_Old_L1B_FileFormats
  !                         to ReadL1Bfile call
  ! 06-Jan-2010 J. de Kloe  phased out use_dummy_lat_lon option
  ! 08-Jan-2010 J. de Kloe  some cleaning up
  ! 31-Mar-2010 J. de Kloe  changed parameters in call to 
  !                         Copy_L1B_fields2WorkingArrays()
  ! 25-Jun-2010 J. de Kloe  removed some is_available switches
  ! 24-Nov-2010 J. de Kloe  added a logmsg before staring to read the
  !                         L2B AuxPar file
  ! 22-Mar-2011 J. de Kloe  import get_N_Meas_Max from L1B_SPH
  ! 24-Mar-2011 J. de Kloe  added a sanity check on M_Meas0
  ! 28-Mar-2011 J. de Kloe  adapt to changed datasetdescriptor interface
  ! 27-May-2011 J. de Kloe  add call to stop_buffering_logmsgs
  ! 22-Jun-2011 J. de Kloe  add TaskName parameter to ReadJobOrderFile()
  ! 07-Jul-2011 J. de Kloe  remove workarounds to read old L1B file versions
  ! 21-Jul-2011 J. de Kloe  start moving meas. loopt from subroutines
  !                         into the L2BP_primary main subroutine
  ! 29-Aug-2011 J. de Kloe  implement grouping algorithm
  ! 01-Sep-2011 J. de Kloe  phase out handling of lite data
  ! 21-Sep-2011 J. de Kloe  a number of grouping related changes
  ! 03-Nov-2011 J. de Kloe  remove Allow_Old_L1B_FileFormats switch
  ! 14-Nov-2011 J. de Kloe  add filling of N_Meas_in_group and N_BRC_in_group
  !                         fields in the L2B datasets and cleanup the 
  !                         classification subroutine Print_Constr_Obs_Matched
  ! 24-Nov-2011 J. de Kloe  adapted to l2b_pcd changes
  ! 01-Dec-2011 J. de Kloe  adapted to workingdata changes
  ! 08-Dec-2011 J. de Kloe  moved several code blocks around
  ! 04-Jan-2012 J. de Kloe  adapted to workingdata changes
  ! 18-Jan-2012 J. de Kloe  add _from_geoid to altitude field names
  !                         and move geoid correction from hlos_retrievel to
  !                         Copy_L1B_fields_to_WorkingData in this module
  ! 20-Jan-2012 J. de Kloe  small bugfix in filling Alt_of_DEM_Intersection
  ! 23-Jan-2012 J. de Kloe  small bugfix in filling LOS_Elevation fields
  ! 26-Jan-2012 J. de Kloe  adapted to workingdata changes (Mie channel)
  ! 03-Jan-2012 J. de Kloe  adapted to workingdata changes (Rayleigh channel)
  ! 01-Mar-2012 J. de Kloe  adapted to changes in l2bc_datastructure
  ! 09-Mar-2012 J. de Kloe  adapted to more changes in l2bc_datastructure
  ! 15-Mar-2012 J. de Kloe  a last few bug fixes needed to get the new
  !                         CM datastructure to working order
  ! 20-Mar-2012 J. de Kloe  added filling of L2B_Grouping_ADS
  ! 22-Mar-2012 J. de Kloe  make some integer conversions explicit
  ! 26-Mar-2012 J. de Kloe  correct scaling mistake for Integration_Length
  ! 18-Apr-2012 J. de Kloe  redefine SPH handling
  ! 19-Apr-2012 J. de Kloe  bugfix: add forgotten index in copying group
  !                         results to the L2B product structure
  ! 19-Apr-2012 J. de Kloe  extract surface detection information from L1B
  ! 05-May-2012 J. de Kloe  implement importing MieCore settings from L1B file
  ! 05-Mar-2013 M. Rennie   bugfix: ensure L1B MieCore settings are
  !                         set correctly
  ! 25-Sep-2013 J. de Kloe  bugfix: make sure L1B%MieCorePars_ADS pointer
  !                         to VDAS system is defined before using it.
  ! 11-Feb-2014 J. de Kloe  make method types consistent
  ! 14-Feb-2014 M. Rennie   bugfix: classify etc. was called for every group
  ! 27-Feb-2014 J. de Kloe  adapt to changes in DirectBinary module
  ! 02-Apr-2014 J. de Kloe  fix missing handling for matching_AMD_profile
  ! 15-Apr-2014 J. de Kloe  phase out standalone_version variable
  ! 16-Apr-2014 J. de Kloe  add handling/filling of SatRange fields
  ! 10-Apr-2014 M. Rennie   Include Ray int ref SNR values in workingdata
  ! 29-Apr-2014 J. de Kloe  rename IncAngle to IncAngle_bottom/vcog/top
  ! 13-May-2014 J. de Kloe  use Ref_Doc_L2BC, software_version from 
  !                         support/aeolusconstants.F90
  ! 04-Nov-2014 J. de Kloe  adapt to new baseline field in mph
  ! 13-Nov-2014 M. Rennie   Some updates for AMD screening
  ! 06-Feb-2015 M. Rennie   Use L1B laser wavelength since now reliable
  ! 13-May-2015 M. Rennie   Add radiometric gains to Working_Data
  ! 03-Jun-2015 J. de Kloe  removed the last few *_is_available switches
  ! 24-Jun-2015 J. de Kloe  less verbose: don't print out joborder and
  !                         l2b_auxpar unless loglevel is DEBUG
  ! 25-Jun-2015 J. de Kloe  bugfix in handling of CAL and MieCorePars DSRs
  ! 07-Oct-2015 J. de Kloe  fill the new Measurement_Length variable
  ! 19-Nov-2015 J. de Kloe  change log levels as suggested by PDGS
  ! 17-Mar-2016 J. de Kloe  change order of AMD matching and vcog calculation
  ! 13-Jul-2016 J. de Kloe  add a number of safety checks (range checks)
  ! 18-Jul-2016 J. de Kloe  fill Meas_Map_ADS(m)%Start_of_Obs_DateTime
  ! 19-Jul-2016 J. de Kloe  add code to allow reading of optional cal. files
  ! 04-Oct-2016 M. Rennie   Fill WorkingData with RDB coefficients
  ! 09-Mar-2017 J. de Kloe  Fill laser_energy_per_measurement in WorkingData
  ! 14-Jul-2017 J. de Kloe  add reading of AuxCal
  ! 08-Aug-2017 J. de Kloe  Fill new Workingdata mcpars_rp struct
  !                         and add a validity check for Mie non-linearity
  !                         correction data.
  ! 17-Aug-2017 J. de Kloe  add exporting of Optical Properties results
  !                         to the L2B product
  !
  !  #]
  !  #[ modules used


  ! modules defining L2B algoritms

  ! a module to read the L1B xml/kvt/binary files
  USE ReadL1Bdata, only: InitReadL1BfileModule, ReadL1Bfile

  ! define types and functions for auxiliary data
  ! rename the profile_type, to prevent confusion with the other profile_type 
  ! defined in profileinterpolate.F90
  USE AuxiliaryModule, only: &
                             InitAuxiliaryModule, &
                             Copy_AMD_to_WorkingData

  USE AMD_DataStructure, only: AMD_HDR_DataType, &
                               AMD_BRC_DataType, &
                               Init_AMD_HDR_DataStructure, &
                               Init_AMD_BRC_DataStructure, &
                               Delete_AMD_HDR_DataStructure, &
                               Delete_AMD_BRC_DataStructure
  USE ReadAMDdata, only: ReadAMDfile, InitReadAMDfileModule
  USE RBC_DataStructure, only: RBC_DataType
  USE AUX_MRC_DataStructure, only: AUX_MRC_DataType, num_freq
  USE Read_AUX_MRC, only: InitRead_AUX_MRC_fileModule, Read_AUX_MRC_file
  USE AuxCal_DataStructure, only: AuxCal_DataType, Init_AuxCal_DataStructure, &
       Delete_AuxCal_DataStructure
  USE ReadAuxCaldata, only: InitReadAuxCalfileModule, ReadAuxCalfile
  
  ! routines to classify the atmosphere into cloud/no_cloud etc.
  USE OpticalProperties, only: InitOpticalProperties

  ! routines to classify the atmosphere into cloud/no_cloud etc.
  USE Classification, only: InitClassification, CloseClassification
  USE Construct_Obs, only:  Construct_Rayleigh_Obs, Construct_Mie_Obs
  USE HLOS_retrieval, only: determine_vcog, &
                            Process_Mie_Observations, &
                            Process_Rayleigh_Observations

  ! a routine to define the globally used L1B data struct
  USE L1B_DataStructure, only: L1B_HDR_DataType, &
                               L1B_BRC_DataType, &
                               Init_L1B_HDR_DataStructure, &
                               Init_L1B_BRC_DataStructure, &
                               Delete_L1B_HDR_DataStructure, &
                               Delete_L1B_BRC_DataStructure
  USE L1B_SPH, only: get_N_Meas_Max

  USE L1B_DataStructure, only: L1B_BRC_DataType
  USE L1B_Geoloc_ADS, only: Rangebin_Meas_Geoloc_type, &
                            Rangebin_Obs_Geoloc_type
  USE L1B_PCD_ADS, only: Meas_Alt_Bin_PCD_type, Obs_Alt_Bin_PCD_type
  USE L1B_GWD_ADS, only: Surface_undefined, Surface_not_found

  USE L2B_Meas_PCD_ADS, only: L1B_Mie_Bin_OK, L1B_Rayl_Bin_OK
  USE L2B_Parameters, only: nr_of_classes, Obs_Type_undefined
  USE L2B_AuxPar_DataStructure, only: L2B_AuxPar_Type, &
       Mie_Core_Algorithm_Params_type
  ! a routine to define the globally used L2B data struct
  USE L2BC_DataStructure, only: &
       L2BC_HDR_DataType, L2BC_BRC_DataType, &
       Init_L2BC_HDR_DataStructure, Init_L2BC_BRC_DataStructure, &
       Allocate_L2BC_BRC_DataStructure, &
       Delete_L2BC_HDR_DataStructure, Delete_L2BC_BRC_DataStructure, &
       Fill_L2BC_FH, Fill_Remaining_L2BC_MPH_Items, &
       Fill_L2B_SPH, Fill_L2C_SPH, &
       GetStatisticsL2BMie, GetStatisticsL2BRayleigh, &
       Print_L2B_Rayleigh_hlos_profile, Print_L2B_Mie_hlos_profile
  USE L2B_Rayleigh_MDS, only: L2B_RayleighWindResult_type
  USE L2B_Mie_MDS, only: L2B_MieWindResult_type
  USE L2B_AMD_PCD_ADS, only: L2B_AMD_OK, L2B_AMD_Unlikely_Profile
  USE L2B_Geoloc_ADS, only: WindResult_Geolocation_type
  USE L2B_Mie_Wind_PCD_ADS, only: Mie_Wind_QC_Type
  USE L2B_Rayleigh_Wind_PCD_ADS, only: Rayleigh_Wind_QC_type, &
       Scat_Ratio_Meth_UseAverage
  USE L2B_Meas_Map_ADS, only: Meas_Map_type, Print_Meas_Map
  USE L2B_Wind_Profiles_MDS, only: L2B_Wind_Profile_MDS_type
  USE L2B_Proc_Settings, only: L2BP_Settings_type, &
                               Init_L2B_Proc_Settings, &
                               Delete_L2B_Proc_Settings, &
                               Set_Derived_L2B_Proc_Settings, &
                               Print_L2B_Proc_Settings, &
                               Get_JobOrderName_from_CmdLine, &
                               Get_Additional_Cmdline_Options, &
                               Print_L2B_Proc_Settings, &
                               Copy_JobOrderData_Items
  USE Working_DataStructure, only: WorkingDataType, &
                      InitWorkingData, & ! DeleteWorkingData, &
                      WD_MieWindResultType=>MieWindResultType, &
                      WD_MieProfileType=>MieProfileType, &
                      WD_RayleighWindResultType=>RayleighWindResultType, &
                      WD_RayleighProfileType=>RayleighProfileType, &
                      MieRangeGateType, RayleighRangeGateType, &
                      Meas_Level_Data_Type, Mie_Core_Pars_Type, &
                      AllocateMieGroupResults, AllocateRaylGroupResults
  USE EE_CFI_Datatypes, only: IntAs, IntAc, IntAuc, IntAus, IntAl, &
       FAdoxy_to_IntAl, &
       GetIntAl, IntAul, FAdoxy, SetFAdoFull_or_Missing, DateTime2String, &
       get_averaged_datetime, get_time_difference, DateTimeType, &
       missing_indicator_IntAl, missing_indicator_FAdoxy, &
       FAdoxy_to_IntAus, FAdoxy_to_IntAl, FAdoxy_to_IntAs, FAdoxy_to_IntAul, &
       DateTimeMissing, DateTime_1_after_or_eq_2, InitDateTime, &
       IncrementDateTime, missing_indicator_IntAus, do_range_check
  USE Match_AMD_Module, only: Find_Matching_AMD_Profile
  USE virtual_das, only: DAS_L1B_Headers, DAS_L1B_BRCs, &
                         DAS_AMD_Headers, DAS_AMD_BRCs, &
                         virtual_das_initialised
  USE BrcGrouping, only: meas_group_type, Mie_channel, Rayleigh_channel, &
       print_group, get_num_meas_in_group, get_nr_of_defined_Mie_groups, &
       get_nr_of_defined_Rayl_groups

  ! L2B output
  USE WriteL2BCdata, only: InitWriteL2BCfileModule
  USE ErrorHandler, only: no_error, error_programming, &
       error_writing_file, error_reading_file, &
       error_opening_file, error_allocate
  USE Screening_L1B_Data, only: Screen_L1B_Data
  USE Screening_RBC_Data, only: Screen_RBC_Data

  ! Set up datastructures etc
  USE JobOrder_DataStructure, only: JobOrderData_type, Print_JobOrderData, &
                                    Init_JobOrderData, Delete_JobOrderData
  USE ReadJobOrderData, only: ReadJobOrderFile
  USE Read_L2B_AuxPar_data, only: InitRead_L2B_AuxPar_fileModule, &
                                  Read_L2B_AuxPar_file
  USE RayleighBrillouinProcessing, only: Load_Rayl_Brill_Tables, &
                                         Unload_Rayl_Brill_Tables

  ! routines to fill header structures
  USE MainProductHeader, only: Fill_L2B_MPH_From_L1B_MPH
  USE DataSetDescriptor, only: get_nr_of_dataset_records

  ! support modules
  USE ProfileInterpolate, only: interp_type_linear, extrap_type_linear, &
       extrap_type_none, init_profile, delete_profile

  ! define the default integer and real to be used by the program
  USE Numerics, only: r8_, &
                      missing_indicator_real, missing_real
  ! define error parameters
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
                          error_writing_file, error_opening_file
  USE LunManager, only: get_lun, free_lun
  USE LatLon_Handling, only: get_midpoint, get_distance, get_distance_grcircle
  USE Logging, only: Init_Logging, logmsg, Close_Logging, &
                     log_debug,log_info,log_progress,log_warn,log_error, &
                     log_science_warn, stop_buffering_logmsgs
  USE AeolusConstants, only: N_range_gates, software_TaskName_L2BP, &
                             Ref_Doc_L2BC, software_version

  !  #]
  !  #[ Variables

  implicit none

  !  #]
contains
  !---------------------------------------------------------
  ! helper routines called by aeolus_l2bp_setup/unsetup
  !---------------------------------------------------------
  subroutine Init_Modules(L2BP_Settings,error_flag)
    !  #[ initialise the modules used by the program

    TYPE(L2BP_Settings_type), intent(in)  :: L2BP_Settings
    integer,                  intent(out) :: error_flag

    error_flag = no_error

    IF (trim(L2BP_Settings%LogFilename) .eq. "[undefined]") THEN
       call Init_Logging(L2BP_Settings%Stdout_Log_Level,&
                         L2BP_Settings%Stderr_Log_Level,error_flag)
       if (error_flag .ne. no_error) return
    ELSE
       call Init_Logging(L2BP_Settings%Stdout_Log_Level,&
                         L2BP_Settings%Stderr_Log_Level,error_flag,&
                         OptionalLogFile_in = L2BP_Settings%LogFilename)
       if (error_flag .ne. no_error) return
    END IF

    call InitAuxiliaryModule(error_flag=error_flag)
    IF (error_flag .ne. no_error) return
    
    call InitReadAMDfileModule(error_flag)
    IF (error_flag .ne. no_error) return

    call InitRead_AUX_MRC_fileModule(error_flag)
    IF (error_flag .ne. no_error) return

    call InitReadAuxCalfileModule(error_flag)
    IF (error_flag .ne. no_error) return
    
    call InitClassification(&
              L2BP_Settings%L2B_AuxPar%Data%WVM_Params%Classification_Params, &
              error_flag)
    IF (error_flag .ne. no_error) return

    ! Initialize reading of L1B file (EE-format)
    call InitReadL1BfileModule(error_flag)
    IF (error_flag .ne. no_error) return

    call InitWriteL2BCfileModule(error_flag)
    IF (error_flag .ne. no_error) return

    ! GJM
    call InitOpticalProperties() !&
    ! only calls InitMolScatModule at the moment
!             L2BP_Settings%L2B_AuxPar%Data%WVM_Params%&
!                      Optical_Properties_Params%PartExt_Method, &
!             error_flag, RBC=RBC)
!    IF (error_flag .ne. no_error) return

    
  end subroutine Init_Modules
    !  #]
  subroutine Close_Modules(error_flag)
    !  #[ close the modules used by the program
    integer,                  intent(out) :: error_flag

    error_flag = no_error

    !  free the memory allocated by this module
    call CloseClassification(error_flag)
    if (error_flag .ne. no_error) return

    !call CloseOpticalProperties()

  end subroutine Close_Modules
    !  #]
  !---------------------------------------------------------
  ! general setup and unsetup routines
  !---------------------------------------------------------
  subroutine aeolus_l2bp_setup(filename_JobOrder, &
                               JobOrderData, L2BP_settings, &
                               RBC, MRC, CAL,&
                               error_flag, standalone_version)
    !  #[ set up of the following datastructures

    !       - JobOrder
    !       - L2BP_Settings, including L2B_AuxPar
    !       - RBC
    !       - CLM ! TODO
    !       - CAL
    !       - initialise modules that need this 

    character(len=256),       intent(out) :: filename_JobOrder
    TYPE(JobOrderData_type),  intent(out) :: JobOrderData
    TYPE(L2BP_Settings_type), intent(out) :: L2BP_Settings
    TYPE(RBC_DataType),       intent(out) :: RBC
    TYPE(AuxCal_DataType),    intent(out) :: CAL
    integer,                  intent(out) :: error_flag
    logical, optional,        intent(in)  :: standalone_version
    TYPE(AUX_MRC_DataType),   pointer     :: MRC ! optional output

    ! local variables
    logical :: is_standalone_version
    integer :: TaskNumber, AllocStatus

    ! init
    error_flag = no_error
    nullify(MRC)
    
    is_standalone_version = .false.
    IF (present(standalone_version)) is_standalone_version = standalone_version

    !  #[ Set the default L2B Processor Settings

    call Init_L2B_Proc_Settings(L2BP_Settings,error_flag)
    IF (error_flag .ne.  no_error) return

    !  #]

    !  #[ read the JobOrder file

    filename_JobOrder='JobOrder.AeolusL2BP.xml' ! Default for subroutine version
    IF (is_standalone_version) THEN
       call Get_JobOrderName_from_CmdLine(filename_JobOrder,error_flag)
       IF (error_flag .ne.  no_error) return
    END IF

    ! initialise the JobOrder datastructure
    call Init_JobOrderData(JobOrderData)

    ! load the JobOrder file
    call logmsg(log_progress, "Reading Joborder file: "//&
         trim(filename_JobOrder))
    call ReadJobOrderFile(JobOrderData,filename_JobOrder,&
                          software_TaskName_L2BP, TaskNumber,error_flag)
    IF (error_flag .ne. no_error) return
    call logmsg(log_progress,"Joborder file: "//&
         trim(filename_JobOrder)//" loaded")

    if (JobOrderData%Global_Configuration%Stdout_Log_Level .eq. 'DEBUG') then
       ! do a test print of these settings
       call Print_JobOrderData(JobOrderData,TaskNumber,&
            "JobOrderData",error_flag)
       IF (error_flag .ne. no_error) return
    end if
    
    ! copy items from the JobOrderData to the variables in the
    ! L2B_Proc_Settings module, so the processor will use them
    call Copy_JobOrderData_Items(JobOrderData,L2BP_Settings,&
                                 is_standalone_version,error_flag)
    IF (error_flag .ne. no_error) return

    !  #]

    !  #[ read the AuxPar file

    ! load the L2BAuxPar input file

    ! NOTE: dont move this InitRead_L2B_AuxPar_fileModule into
    !       Init_Modules ! That wont work.
    !       Init_Modules is only called below after
    !       Set_Derived_L2B_Proc_Settings, so Read_L2B_AuxPar_file would
    !       get an uninitialised version of  this module, and it does
    !       not allow that.
    call InitRead_L2B_AuxPar_fileModule(error_flag)
    IF (error_flag .ne. no_error) return

    call logmsg(log_progress, "Reading L2B_AuxPar file: "//&
         trim(L2BP_Settings%L2BAuxParfile%name))

    call Read_L2B_AuxPar_file(L2BP_Settings%L2B_AuxPar, &
                              L2BP_Settings%L2BAuxParfile%name,error_flag)
    IF (error_flag .ne. no_error) return

    call logmsg(log_progress,"L2B_AuxPar file: "//&
                trim(L2BP_Settings%L2BAuxParfile%name)//" loaded")
    !  #]

    !  #[ cmdline options and derived settings
    IF (is_standalone_version) THEN
      call logmsg(log_progress,"Reading commandline options")
      ! remark: the commandline switches can be used to override
      !         the settings from the JobOrder and AuxPar files
      !         that have been read above.
      call Get_Additional_Cmdline_Options(L2BP_Settings,error_flag)
      IF (error_flag .ne.  no_error) return
    END IF

    call Set_Derived_L2B_Proc_Settings(L2BP_Settings,error_flag)
    IF (error_flag .ne. no_error) return

    !  #]

    ! init all modules used by primary or preprocessing
    ! remind that this initialisation uses Stdout_Log_Level, Stderr_Log_Level
    ! and PartExt_Method as input so it must be called after determining 
    ! all settings.
    call Init_Modules(L2BP_Settings,error_flag)
    IF (error_flag .ne. no_error) return
  
    ! REMARK: only after the above call to Init_Modules the settings 
    !         Stdout_Log_Level, Stderr_Log_Level from the JobOrder file
    !         have been activated.
    !         Therefore at this point we can release the buffered
    !         log messages.
    call stop_buffering_logmsgs()

    ! a debug log message, intended to demonstrate that the L2BP 
    ! properly reacts to the log level defined in the JobOrder file
    ! We need at least one debug message for the FAT testing
    call logmsg(log_debug,"JobOrder loaded and initialisation was successfull")

    if (L2BP_Settings%Stdout_Log_Level .eq. 'DEBUG') then
       ! print the settings defined in Set_L2B_Proc_Settings
       ! and any changed added to them by the command line options
       call Print_L2B_Proc_Settings(L2BP_Settings,"L2BP_Settings",error_flag)
       IF (error_flag .ne. no_error) return
    end if
    
    ! load RBC, CLM, CAL data files
    
    ! this routine loads the auxiliary data needed for primary processing
    ! i.e. the RBC, CLM and CAL data.
    
    call logmsg(log_progress,"Loading EE-auxiliary files")
    
    ! Load RBC tables in memory (EE-format)
    call Load_Rayl_Brill_Tables(RBC,L2BP_Settings%RBCfile%name,&
                                error_flag)
    IF (error_flag .ne. no_error) return
    
    call logmsg(log_progress,"RBC file: "//&
                trim(L2BP_Settings%RBCfile%name)//" loaded")
    
    ! screen the RBC input data
    call Screen_RBC_Data(RBC,error_flag)
    IF (error_flag .ne. no_error) return

    ! TODO: load CLM data

    call Init_AuxCal_DataStructure(CAL, error_flag)
    IF (error_flag .ne. no_error) return
    
    call ReadAuxCalfile(CAL, L2BP_Settings%AuxCalfile%name, error_flag)
    IF (error_flag .ne. no_error) return

    call logmsg(log_progress,"CAL file: "//&
                trim(L2BP_Settings%AuxCalfile%name)//" loaded")

    ! screening the CAL input data is not yet implemented
    
    ! load optional input files
    
    if (trim(L2BP_Settings%AUX_MRC_file%name) .ne.  "[undefined]") then
       allocate(MRC, stat=AllocStatus)
       IF (AllocStatus.ne.0) then
          error_flag=error_allocate
          return
       end IF
       
       call logmsg(log_progress,"loading optional MRC file: "//&
            trim(L2BP_Settings%AUX_MRC_file%name))

       call Read_AUX_MRC_file(MRC, &
                              L2BP_Settings%AUX_MRC_file%name, error_flag)
       IF (error_flag .ne. no_error) return

       call logmsg(log_progress,"MRC file: "//&
            trim(L2BP_Settings%AUX_MRC_file%name)//" loaded")
    end if

    if (trim(L2BP_Settings%AUX_RDB_file%name) .ne.  "[undefined]") then
       call logmsg(log_error, 'Sorry, reading of the optional AUX_RDB '//&
            'input file has not yet been implemented')
       error_flag = error_reading_file
       return
    end if

    if (trim(L2BP_Settings%AUX_DCMZ_file%name) .ne.  "[undefined]") then
       call logmsg(log_error, 'Sorry, reading of the optional AUX_DCMZ '//&
            'input file has not yet been implemented')
       error_flag = error_reading_file
       return
    end if

    if (trim(L2BP_Settings%AUX_HBE_file%name) .ne.  "[undefined]") then
       call logmsg(log_error, 'Sorry, reading of the optional AUX_HBE '//&
            'input file has not yet been implemented')
       error_flag = error_reading_file
       return
    end if
    
  end subroutine aeolus_l2bp_setup
    !  #]
  subroutine aeolus_l2bp_unsetup( &
                               JobOrderData, L2BP_settings, RBC, CAL, &
                               error_flag, standalone_version)
    !  #[ un-setup, in reverse order, of the following datastructures

    !       - close down modules that need this 
    !       - JobOrder
    !       - L2BP_Settings%L2B_AuxPar
    !       - RBC
    !       - CLM ! TODO
    !       - CAL
    !       - close down the logging system

    TYPE(JobOrderData_type),  intent(inout) :: JobOrderData  ! to be deleted
    TYPE(L2BP_Settings_type), intent(inout) :: L2BP_Settings ! to be deleted
    TYPE(RBC_DataType),       intent(inout) :: RBC           ! to be deleted
    TYPE(AuxCal_DataType),    intent(inout) :: CAL           ! to be deleted
    integer,                  intent(out)   :: error_flag
    logical,                  intent(in)    :: standalone_version

    ! local variables
    ! none

    ! init
    error_flag = no_error

    call Close_Modules(error_flag)
    if (error_flag .ne. no_error) return    

    ! the next code unloads the auxiliary data needed for primary processing
    ! i.e. the RBC, CLM and CAL data.
    
    call logmsg(log_progress,"Unloading EE-auxiliary files")
    
    ! TODO: unload CAL data
    
    ! TODO: unload CLM data
    
    ! Unload RBC tables in memory
    call Unload_Rayl_Brill_Tables(RBC)

    ! Unload the CAL tables
    call Delete_AuxCal_DataStructure(CAL)
    
    call Delete_L2B_Proc_Settings(L2BP_Settings)
    call Delete_JobOrderData(JobOrderData)

    if (.not. standalone_version) then
       ! this one must be closed as last one, since it closes the optional
       ! logfile, that the other close routines might write to.
       call Close_Logging()
       ! Note that the standalone program may issue some error messages
       ! and will issue the progress message "Finished L2B-Processor"
       ! after calling aeolus_l2bp_unsetup, so Close_Logging needs to be
       ! called in the bottom of the main L2B_processor program 
       ! for that case.
    end if

  end subroutine aeolus_l2bp_unsetup
    !  #]
  !---------------------------------------------------------
  ! routines for (un)loading L1B Header and BRC data from file or vdas
  !---------------------------------------------------------
  subroutine aeolus_l2bp_import_L1B_Headers &
    (L1B_Headers, Num_BRC, error_flag, L1B_filename)
    !  #[
    TYPE(L1B_HDR_DataType),     intent(out) :: L1B_Headers
    integer,                    intent(out) :: Num_BRC
    integer,                    intent(out) :: error_flag
    character(len=*), optional, intent(in)  :: L1B_filename ! without extension

    ! no local variables

    error_flag = no_error

    IF (present(L1B_filename)) THEN

       ! initialise the L1B HDR datastructure (FH, MPH, SPH)
       call Init_L1B_HDR_DataStructure(L1B_Headers, error_flag)
       IF (error_flag .ne. no_error) THEN
          call logmsg(log_error,"aborted Init_L1B_HDR_DataStructure")
          return
       END IF

       ! read the headers of the L1B file.
       call ReadL1Bfile(L1B_Headers, L1B_filename, error_flag, &
                        Which_DSR =  1, ReadHeaders=.true.)
       IF (error_flag .ne. no_error) THEN
          call logmsg(log_error,"aborted ReadL1Bfile")
          return
       END IF

    ELSE
       ! import the L1B headers from memory
       IF (.not.associated(DAS_L1B_Headers)) THEN
          call logmsg(log_error,"aeolus_l2bp_import_L1B_Headers: ERROR!! "//&
               "L1B_Headers data are not available in the virtual DAS")
          error_flag = error_programming
          return
       ELSE
          ! JK: DO NOT allocate this struct here!
          ! since this introduces memory leaks in the system.
          ! The pointers to the allocated FH/MPH/SPH blocks in the L1B_Headers
          ! are redirected to the virtual das below, so the allocated memory
          ! will no longer be accessible....

          ! initialise the L1B HDR datastructure (FH, MPH, SPH)
          !call Init_L1B_HDR_DataStructure(L1B_Headers, error_flag)
          !IF (error_flag .ne. no_error) THEN
          !   call logmsg(log_error,"aborted Init_L1B_HDR_DataStructure")
          !   return
          !END IF

          !L1B_Headers = DAS_L1B_Headers
          ! make explicit what happens here:
          L1B_Headers%FH  => DAS_L1B_Headers%FH
          L1B_Headers%MPH => DAS_L1B_Headers%MPH
          L1B_Headers%SPH => DAS_L1B_Headers%SPH
       ENDIF
    ENDIF

    ! Set the number of BRCs
    Num_BRC = get_nr_of_dataset_records(L1B_Headers%SPH%Geolocation_DSD)
    ! remind that the JobOrder system allows defining a timewindow,
    ! which enables selecting only part of the BRC's available in the
    ! L1B file, so the number of processed BRC's may be less than Num_BRC

  end subroutine aeolus_l2bp_import_L1B_Headers
    !  #]
  subroutine aeolus_l2bp_export_L1B_Headers (L1B_Headers, error_flag)
    !  #[
    TYPE(L1B_HDR_DataType), intent(inout) :: L1B_Headers
    integer,                intent(out)   :: error_flag

    ! no local variables

    error_flag = no_error

    ! this would be the proper place to export to memory, if needed

    if (virtual_das_initialised) then
       ! the pointers inside L1B_Headers currently point to the virtual DAS
       ! so all we have to do is nullify them.
       ! The actual deallocation is done in subroutine aeolus_l2bp_clear_vdas
       nullify(L1B_Headers%FH)
       nullify(L1B_Headers%MPH)
       nullify(L1B_Headers%SPH)
    else
       call Delete_L1B_HDR_DataStructure(L1B_Headers)
    end if

  end subroutine aeolus_l2bp_export_L1B_Headers
    !  #]
  subroutine aeolus_l2bp_import_one_L1B_BRC( &
       L1B, error_flag, L1B_Headers, iBRC, L1B_filename, flag_init_only)
    !  #[

    TYPE(L1B_BRC_DataType),     intent(out)   :: L1B
    integer,                    intent(out)   :: error_flag
    TYPE(L1B_HDR_DataType), optional, intent(inout) :: L1B_Headers
    integer,                optional, intent(in)    :: iBRC
    character(len=*), optional, intent(in)  :: L1B_filename ! without extension
    logical,          optional, intent(in)  :: flag_init_only ! optional

    ! local variables

    logical :: do_init_only, UseCal, UseMieCorePars

    error_flag = no_error

    do_init_only = .FALSE.
    IF (present(flag_init_only)) do_init_only=flag_init_only

    IF (do_init_only.or.present(L1B_filename)) THEN
       ! initialise the L1B BRC datastructure (no headers, datasets only)
       ! NF_Order is only known after reading the SPH, so is filled
       ! only inside the ReadL1Bfile() subroutine
       call Init_L1B_BRC_DataStructure (L1B)
    END IF

    IF (.not.(do_init_only)) THEN

       IF (.not.present(iBRC)) THEN
          call logmsg(log_error,"aeolus_l2bp_import_one_L1B_BRC: ERROR!! "//&
               "iBRC argument should be present")
          error_flag = error_programming
          return
       END IF

       UseCal         = .true.
       UseMieCorePars = .true.
       if (iBRC .gt. 1) then
          UseMieCorePars = .false.
          UseCal = .false.
       end if
          
       IF (present(L1B_filename)) THEN
          ! read the L1B file

          IF (.not.present(L1B_Headers)) THEN
             call logmsg(log_error,"aeolus_l2bp_import_one_L1B_BRC: ERROR!! "//&
                  "L1B_Headers argument should be present")
             error_flag = error_programming
             return
          END IF

          call ReadL1Bfile(L1B_Headers, L1B_filename, error_flag, &
                 L1B = L1B, Which_DSR =  iBRC, &
                 ReadHeaders=.false., ReadGeoloc=.true., ReadPCD=.true., & 
                 ReadGWD=.true., ReadMeas=.true., ReadUS=.true., &
                 ReadWV=.true., ReadCal=UseCal, ReadMieCorePars=UseMieCorePars)
          ! TODO:
          !     ReadAll=.true., ReadHeaders=.false.) 
          ! this does not yet work because ReadAll overwrites the ReadHeaders
          ! setting. To fix this the order of the optional argument handling
          ! in ReadL1Bfile needs to be changed.
          IF (error_flag .ne. no_error) THEN
             call logmsg(log_error,"aborted ReadL1Bfile")
          return
          END IF

       ELSE
          !  import from memory
          IF (.not.associated(DAS_L1B_BRCs)) THEN
             call logmsg(log_error,"aeolus_l2bp_import_one_L1B_BRC: ERROR!! "//&
                  "L1B data are not available in the virtual DAS")
             error_flag = error_programming
             return
          ELSE
             IF (iBRC > size(DAS_L1B_BRCs)) THEN
                call logmsg(log_error,"aeolus_l2bp_import_one_L1B_BRC: ERROR!! "//&
                     "requested BRC is beyond available range")
                error_flag = error_programming
                return
             ELSE
                ! JK: DO NOT initialise this struct again for now,
                ! since this introduces memory leaks in the system.
                ! It will allocate the binary datasets, after which the pointers
                ! to them are lost, because they are redirected to the
                ! virtual das below !
   
                ! initialise the L1B BRC datastructure (no headers, datasets only)
                !call Init_L1B_BRC_DataStructure (L1B, error_flag)
                !IF (error_flag .ne. no_error) THEN
                !   call logmsg(log_error,"aborted Init_L1B_BRC_DataStructure")
                !   return
                !END IF
                
                !L1B = DAS_L1B_BRCs(iBRC)
                ! make explicit what happens here:
                ! (see remark in aeolus_l2bp_import_L1B_Headers for details)
                L1B%Geoloc_ADS      => DAS_L1B_BRCs(iBRC)%Geoloc_ADS
                L1B%PCD_ADS         => DAS_L1B_BRCs(iBRC)%PCD_ADS
                L1B%GWD_ADS         => DAS_L1B_BRCs(iBRC)%GWD_ADS
                L1B%Meas_ADS        => DAS_L1B_BRCs(iBRC)%Meas_ADS
                if (UseMieCorePars) &
                     L1B%MieCorePars_ADS => DAS_L1B_BRCs(iBRC)%MieCorePars_ADS
                if (UseCal) &
                     L1B%Cal_ADS         => DAS_L1B_BRCs(iBRC)%Cal_ADS
                L1B%US_MDS          => DAS_L1B_BRCs(iBRC)%US_MDS
                L1B%WV_MDS          => DAS_L1B_BRCs(iBRC)%WV_MDS
             ENDIF
          ENDIF
       ENDIF
    ENDIF

  end subroutine aeolus_l2bp_import_one_L1B_BRC
    !  #]
  subroutine aeolus_l2bp_export_one_L1B_BRC (L1B, error_flag)
    !  #[
    TYPE(L1B_BRC_DataType), intent(inout) :: L1B
    integer,                intent(out)   :: error_flag

    ! no local variables

    error_flag = no_error
    
    ! this would be the proper place to export to memory, if needed

    if (virtual_das_initialised) then
       ! the pointers inside L1B currently point to the virtual DAS
       ! so all we have to do is nullify them.
       ! The actual deallocation is done in subroutine aeolus_l2bp_clear_vdas
       nullify(L1B%Geoloc_ADS)
       nullify(L1B%PCD_ADS)
       nullify(L1B%GWD_ADS)
       nullify(L1B%Meas_ADS)
       nullify(L1B%MieCorePars_ADS)
       nullify(L1B%Cal_ADS)
       nullify(L1B%US_MDS)
       nullify(L1B%WV_MDS)
    else
! not needed, is called from within Delete_L1B_BRC_DataStructure()
!       call Empty_L1B_BinaryDatasets (L1B)

       call Delete_L1B_BRC_DataStructure(L1B)
    end if

  end subroutine aeolus_l2bp_export_one_L1B_BRC
    !  #]
  !---------------------------------------------------------
  ! routines for (un)loading AMD Header and BRC data from file or vdas
  !---------------------------------------------------------
  subroutine aeolus_l2bp_import_AMD_Headers &
    (AMD_Headers, Num_AMD_BRC, error_flag, AMD_filename, iAMD_file, DSR_info)
    !  #[
    TYPE(AMD_HDR_DataType),     intent(out) :: AMD_Headers
    integer,                    intent(out) :: Num_AMD_BRC
    integer,                    intent(out) :: error_flag
    character(len=*), optional, intent(in)  :: AMD_filename ! without extension
    integer,          optional, intent(in)  :: iAMD_file
    integer,          optional, intent(out) :: DSR_info(3)

    ! local variables
    integer(IntAl) :: Temp_Num_AMD_BRC_DS1, Temp_Num_AMD_BRC_DS2

    error_flag = no_error

    IF (present(AMD_filename)) THEN
       call logmsg(log_progress,"aeolus_l2bp_import_AMD_Headers: "//&
            "reading aux met data from EE(.hdr, .dbl): "//trim(AMD_filename))
        
       ! initialise the AMD HDR datastructure (FH, MPH, SPH)
       call Init_AMD_HDR_DataStructure(AMD_Headers, error_flag)
       IF (error_flag .ne. no_error) THEN
          call logmsg(log_error,"aborted Init_AMD_HDR_DataStructure")
          return
       END IF

       ! read the headers of the AMD file.
       call ReadAMDfile(AMD_Headers, AMD_filename, error_flag, &
                        Which_DSR =  1, ReadHeaders=.true.)
       IF (error_flag .ne. no_error) THEN
          call logmsg(log_error,"aborted ReadAMDfile")
          return
       END IF

    ELSE
       !  import the AMD headers from memory
       IF (.not.associated(DAS_AMD_Headers)) THEN
          call logmsg(log_error,"aeolus_l2bp_import_AMD_Headers: ERROR!! "//&
               "AMD_Headers data are not available in the virtual DAS")
          error_flag = error_programming
          return
       ELSE IF (.not.present(iAMD_file)) THEN
             call logmsg(log_error,"aeolus_l2bp_import_AMD_Headers: ERROR!! "//&
                  "iAMD_file argument is missing")
             error_flag = error_programming
             return
       ELSE
          IF (iAMD_file > size(DAS_L1B_BRCs)) THEN
             call logmsg(log_error,"aeolus_l2bp_import_AMD_Headers: ERROR!! "//&
                  "requested iAMD_file is beyond available range")
             error_flag = error_programming
             return
          ELSE
             ! JK: DO NOT initialise this struct again for now,
             ! since this introduces memory leaks in the system.
             ! It will allocate the FH/MPH/SPH blocks, after which the pointers
             ! to them are lost, because they are redirected to the
             ! virtual das below !

             ! initialise the AMD HDR datastructure (FH, MPH, SPH)
             !call Init_AMD_HDR_DataStructure(AMD_Headers, error_flag)
             !IF (error_flag .ne. no_error) THEN
             !   call logmsg(log_error,"aborted Init_AMD_HDR_DataStructure")
             !   return
             !END IF

             !AMD_Headers = DAS_AMD_Headers(iAMD_file)
             ! make explicit what happens here:
             ! (see remark in aeolus_l2bp_import_L1B_Headers for details)
             AMD_Headers%FH  => DAS_AMD_Headers(iAMD_file)%FH
             AMD_Headers%MPH => DAS_AMD_Headers(iAMD_file)%MPH
             AMD_Headers%SPH => DAS_AMD_Headers(iAMD_file)%SPH
          ENDIF
       ENDIF
    ENDIF

    ! Set the number of AMD BRCs

    ! retrieve number of off-nadir profiles
    call GetIntAl(AMD_Headers%SPH%Num_Records_in_DS1, &
                  Temp_Num_AMD_BRC_DS1, error_flag)
    IF (error_flag .ne. no_error) THEN
       call logmsg(log_error,"conversion error for "//&
            "AMD_Headers%SPH%Num_Records_in_DS1; "//&
            "Aborted aeolus_l2bp_import_AMD_Headers")
       return
    END IF

    ! retrieve number of nadir profiles
    call GetIntAl(AMD_Headers%SPH%Num_Records_in_DS2, &
                  Temp_Num_AMD_BRC_DS2, error_flag)
    IF (error_flag .ne. no_error) THEN
       call logmsg(log_error,"conversion error for "//&
            "AMD_Headers%SPH%Num_Records_in_DS2; "//&
            "Aborted aeolus_l2bp_import_AMD_Headers")
       return
    END IF

     ! For allocation purposes, use the larger value
    Num_AMD_BRC = max( int(Temp_Num_AMD_BRC_DS1), &
                       int(Temp_Num_AMD_BRC_DS2)  )

    if (present(DSR_info)) then 
      !information useful for AMD screening
      DSR_info(1)=Num_AMD_BRC
      DSR_info(2)=Temp_Num_AMD_BRC_DS1
      DSR_info(3)=Temp_Num_AMD_BRC_DS2
    end if

  end subroutine aeolus_l2bp_import_AMD_Headers
    !  #]
  subroutine aeolus_l2bp_export_AMD_Headers (AMD_Headers, error_flag)
    !  #[
    TYPE(AMD_HDR_DataType), intent(inout) :: AMD_Headers
    integer,                intent(out)   :: error_flag

    ! no local variables

    error_flag = no_error
    
    ! this would be the proper place to export to memory, if needed

    if (virtual_das_initialised) then
       ! the pointers inside AMD_Headers currently point to the virtual DAS
       ! so all we have to do is nullify them.
       ! The actual deallocation is done in subroutine aeolus_l2bp_clear_vdas
       nullify(AMD_Headers%FH)
       nullify(AMD_Headers%MPH)
       nullify(AMD_Headers%SPH)
    else
       call Delete_AMD_HDR_DataStructure (AMD_Headers)
    end if

  end subroutine aeolus_l2bp_export_AMD_Headers
    !  #]
  subroutine aeolus_l2bp_import_one_AMD_BRC &
    (AMD, error_flag, AMD_Headers, N_model_layers_in, &
     AMD_iBRC, AMD_filename, iAMD_file, flag_init_only)
    !  #[

    TYPE(AMD_BRC_DataType),     intent(out)   :: AMD
    integer,                    intent(out)   :: error_flag
    TYPE(AMD_HDR_DataType), optional, intent(inout) :: AMD_Headers
    integer,                optional, intent(in)    :: N_model_layers_in
    integer,                optional, intent(in)    :: AMD_iBRC
    character(len=*), optional, intent(in)    :: AMD_filename ! without extension
    integer,          optional, intent(in)    :: iAMD_file
    logical,          optional, intent(in)    :: flag_init_only ! optional

    ! local variables

    integer :: N_model_layers
    logical :: do_init_only
    integer(IntAl) :: Num_Records_in_DS1, Num_Records_in_DS2

    error_flag = no_error

    N_model_layers=0
    IF (present(N_model_layers_in)) &
       N_model_layers=N_model_layers_in

    do_init_only = .FALSE.
    IF (present(flag_init_only)) do_init_only=flag_init_only

    IF (do_init_only.or.present(AMD_filename)) THEN
       ! initialise the AMD BRC datastructure (no headers, datasets only)
       call Init_AMD_BRC_DataStructure (AMD, N_model_layers, error_flag, &
                                        Do_Init_with_N_model_levels = .true.)
       IF (error_flag .ne. no_error) THEN
          call logmsg(log_error,"aborted Init_AMD_BRC_DataStructure")
          return
       END IF
    ENDIF

    IF (.not.(do_init_only)) THEN

       IF (.not.present(AMD_iBRC)) THEN
          call logmsg(log_error,"aeolus_l2bp_import_one_AMD_BRC: ERROR!! "//&
               "AMD_iBRC argument should be present")
          error_flag = error_programming
          return
       END IF

       IF (present(AMD_filename)) THEN
          ! read the AMD file

          IF (.not.present(AMD_Headers)) THEN
             call logmsg(log_error,"aeolus_l2bp_import_one_AMD_BRC: ERROR!! "//&
                  "AMD_Headers argument should be present")
             error_flag = error_programming
             return
          END IF

          ! get the nr of off-nadir profiles in this file
          call GetIntAl(AMD_Headers%SPH%Num_Records_in_DS1,&
                                        Num_Records_in_DS1,error_flag)
          IF (error_flag .ne. no_error) return

          ! get the nr of nadir profiles in this file
          call GetIntAl(AMD_Headers%SPH%Num_Records_in_DS2,&
                                        Num_Records_in_DS2,error_flag)
          IF (error_flag .ne. no_error) return

          ! To preserve testoutputs, read in both geolocations before
          ! reading both met profiles, at expense of four calls.

          ! Geolocation, off-nadir
          IF ( AMD_iBRC .le. Num_Records_in_DS1 ) THEN
          call ReadAMDfile(AMD_Headers, AMD_filename, error_flag, &
                 AMD = AMD, Which_DSR =  AMD_iBRC, &
                 ReadHeaders=.false., &
                 ReadGeoloc_offnadir=.true., &
                    ReadGeoloc_nadir=.false., & 
                    ReadMet_offnadir=.false., &
                    ReadMet_nadir=.false.)
             ! TODO:
             !     ReadAll=.true., ReadHeaders=.false.) 
             ! this does not yet work because ReadAll overwrites the ReadHeaders
             ! setting. To fix this the order of the optional argument handling
             ! in ReadL1Bfile needs to be changed.
          END IF

          ! Geolocation, nadir
          IF ( AMD_iBRC .le. Num_Records_in_DS2 ) THEN
             call ReadAMDfile(AMD_Headers, AMD_filename, error_flag, &
                    AMD = AMD, Which_DSR =  AMD_iBRC, &
                    ReadHeaders=.false., &
                    ReadGeoloc_offnadir=.false., &
                 ReadGeoloc_nadir=.true., & 
                    ReadMet_offnadir=.false., &
                    ReadMet_nadir=.false.)
             ! TODO:
             !     ReadAll=.true., ReadHeaders=.false.) 
             ! this does not yet work because ReadAll overwrites the ReadHeaders
             ! setting. To fix this the order of the optional argument handling
             ! in ReadL1Bfile needs to be changed.
          END IF

          ! Met profile, off-nadir
          IF ( AMD_iBRC .le. Num_Records_in_DS1 ) THEN
             call ReadAMDfile(AMD_Headers, AMD_filename, error_flag, &
                    AMD = AMD, Which_DSR =  AMD_iBRC, &
                    ReadHeaders=.false., &
                    ReadGeoloc_offnadir=.false., &
                    ReadGeoloc_nadir=.false., & 
                 ReadMet_offnadir=.true., &
                    ReadMet_nadir=.false.)
             ! TODO:
             !     ReadAll=.true., ReadHeaders=.false.) 
             ! this does not yet work because ReadAll overwrites the ReadHeaders
             ! setting. To fix this the order of the optional argument handling
             ! in ReadL1Bfile needs to be changed.
          END IF

          ! TODO: replace met reads below with 
          !       ReadMet_[off]nadir=.true. in above, but
          !       only when testoutput changes are convenient

          ! Met profile, nadir
          IF ( AMD_iBRC .le. Num_Records_in_DS2 ) THEN
             call ReadAMDfile(AMD_Headers, AMD_filename, error_flag, &
                    AMD = AMD, Which_DSR =  AMD_iBRC, &
                    ReadHeaders=.false., &
                    ReadGeoloc_offnadir=.false., &
                    ReadGeoloc_nadir=.false., & 
                    ReadMet_offnadir=.false., &
                 ReadMet_nadir=.true.)
          ! TODO:
          !     ReadAll=.true., ReadHeaders=.false.) 
          ! this does not yet work because ReadAll overwrites the ReadHeaders
          ! setting. To fix this the order of the optional argument handling
          ! in ReadL1Bfile needs to be changed.
          END IF

          IF (error_flag .ne. no_error) THEN
             call logmsg(log_error,"aborted ReadAMDfile")
             return
          END IF

       ELSE
          !  import from memory
          IF (.not.associated(DAS_AMD_BRCs)) THEN
             call logmsg(log_error,"aeolus_l2bp_import_one_AMD_BRC: ERROR!! "//&
                  "AMD_BRCs data are not available in the virtual DAS")
             error_flag = error_programming
             return
          ELSE IF (.not.present(iAMD_file)) THEN
                call logmsg(log_error,"aeolus_l2bp_import_one_AMD_BRC: ERROR!! "//&
                     "iAMD_file argument is missing")
                error_flag = error_programming
                return
          ELSE
             IF (iAMD_file > size(DAS_AMD_BRCs,1)) THEN
                call logmsg(log_error,"aeolus_l2bp_import_one_AMD_BRC: ERROR!! "//&
                     "requested iAMD_file is beyond available range")
                error_flag = error_programming
                return
             ELSE
                IF (AMD_iBRC > size(DAS_AMD_BRCs,2)) THEN
                   call logmsg(log_error,"aeolus_l2bp_import_one_AMD_BRC: ERROR!! "//&
                        "requested AMD_iBRC is beyond available range")
                   error_flag = error_programming
                   return
                ELSE
                   ! JK: DO NOT initialise this struct again for now,
                   ! since this introduces memory leaks in the system.
                   ! It will allocate the binary blocks, after which the pointers
                   ! to them are lost, because they are redirected to the
                   ! virtual das below !
   
                   ! initialise the AMD BRC datastructure (no headers, datasets only)
                   !call Init_AMD_BRC_DataStructure (AMD, 0, error_flag)
                   !IF (error_flag .ne. no_error) THEN
                   !   call logmsg(log_error,"aborted Init_AMD_BRC_DataStructure")
                   !   return
                   !END IF

                   !AMD = DAS_AMD_BRCs (iAMD_file,AMD_iBRC)
                   ! make explicit what happens here:
                   ! (see remark in aeolus_l2bp_import_L1B_Headers for details)
                   AMD%Geoloc_ADS_off_nadir => DAS_AMD_BRCs (iAMD_file,AMD_iBRC)%Geoloc_ADS_off_nadir
                   AMD%Geoloc_ADS_nadir     => DAS_AMD_BRCs (iAMD_file,AMD_iBRC)%Geoloc_ADS_nadir
                   AMD%Met_MDS_off_nadir    => DAS_AMD_BRCs (iAMD_file,AMD_iBRC)%Met_MDS_off_nadir
                   AMD%Met_MDS_nadir        => DAS_AMD_BRCs (iAMD_file,AMD_iBRC)%Met_MDS_nadir
                ENDIF
             ENDIF
          ENDIF
       ENDIF
    ENDIF

  end subroutine aeolus_l2bp_import_one_AMD_BRC
    !  #]
  subroutine aeolus_l2bp_export_one_AMD_BRC (AMD, error_flag)
    !  #[
    TYPE(AMD_BRC_DataType), intent(inout) :: AMD
    integer,                intent(out)   :: error_flag

    ! no local variables

    error_flag = no_error
    
    ! this would be the proper place to export to memory, if needed

    if (virtual_das_initialised) then
       ! the pointers inside AMD currently point to the virtual DAS
       ! so all we have to do is nullify them.
       ! The actual deallocation is done in subroutine aeolus_l2bp_clear_vdas
       nullify(AMD%Geoloc_ADS_off_nadir)
       nullify(AMD%Geoloc_ADS_nadir)
       nullify(AMD%Met_MDS_off_nadir)
       nullify(AMD%Met_MDS_nadir)
    else
       call Delete_AMD_BRC_DataStructure(AMD)
    end if

  end subroutine aeolus_l2bp_export_one_AMD_BRC
    !  #]
  !---------------------------------------------------------
  ! routines to setup/clear the vdas
  !---------------------------------------------------------
  subroutine aeolus_l2bp_load_data_to_vdas &
      (L2BP_Settings, error_flag)
    !  #[

    TYPE(L2BP_Settings_type), intent(in)  :: L2BP_Settings
    integer,                  intent(out) :: error_flag

    ! local variables
    integer                  :: AMD_file, AllocStatus, AMD_iBRC, iBRC
    ! intermediate data necessary to load the virtual data assimilation system
!    TYPE(L1B_HDR_DataType)   :: preDAS_L1B_Headers
!    TYPE(L1B_BRC_DataType)   :: preDAS_L1B
!    TYPE(AMD_HDR_DataType)   :: preDAS_AMD_Headers
!    TYPE(AMD_BRC_DataType)   :: preDAS_AMD
    integer                  :: DAS_Num_BRC
    integer, allocatable, dimension(:) :: DAS_Num_AMD_BRC

    error_flag = no_error

    ! read the L1B Headers and transfer to virtual DAS
    allocate(DAS_L1B_Headers,stat=AllocStatus)
    IF (AllocStatus.ne.0) error_flag=error_allocate

    call aeolus_l2bp_import_L1B_Headers (DAS_L1B_Headers, &
               DAS_Num_BRC, error_flag, &
               L1B_filename= L2BP_Settings%L1Bfile%name)
    IF (error_flag.ne.no_error) return
    call logmsg(log_progress,"finished aeolus_l2bp_import_L1B_Headers")

!    DAS_L1B_Headers = preDAS_L1B_Headers

! this logmsg is located in a strange place now,
! but I'll leave it here for now to not break any tests
! TODO: move in upwards to the allocate statement
    call logmsg(log_progress,"finished allocate DAS_L1B_Headers")

    ! read the L1B BRCs and transfer to virtual DAS
    allocate(DAS_L1B_BRCs(DAS_Num_BRC),stat=AllocStatus)
    IF (AllocStatus.ne.0) error_flag=error_allocate
    IF (error_flag.ne.no_error) return
    call logmsg(log_progress,"finished allocate DAS_L1B_BRCs(preDAS_Num_BRC)")
! TODO: replace with
!    call logmsg(log_progress,"finished allocate DAS_L1B_BRCs(DAS_Num_BRC)")

    DO iBRC = 1, DAS_Num_BRC
          call aeolus_l2bp_import_one_L1B_BRC (DAS_L1B_BRCs(iBRC), &
                       error_flag, &
                       L1B_Headers=DAS_L1B_Headers, iBRC=iBRC, &
                       L1B_filename=L2BP_Settings%L1Bfile%name)
          IF (error_flag.ne.no_error) return
          call logmsg(log_progress,"finished aeolus_l2bp_import_one_L1B_BRC")
!          DAS_L1B_BRCs(iBRC) = preDAS_L1B
    ENDDO

    ! read the AMD Headers and transfer to virtual DAS
    allocate(DAS_AMD_Headers(L2BP_Settings%NumNWPfiles),stat=AllocStatus)
    IF (AllocStatus.ne.0) error_flag=error_allocate
    IF (error_flag.ne.no_error) return
    call logmsg(log_progress,"finished allocate DAS_AMD_Headers(L2BP_Settings%NumNWPfiles)")

    allocate(DAS_Num_AMD_BRC(L2BP_Settings%NumNWPfiles),stat=AllocStatus)
    IF (AllocStatus.ne.0) error_flag=error_allocate
    IF (error_flag.ne.no_error) return
    call logmsg(log_progress,"finished allocate preDAS_Num_AMD_BRC"//&
         & "(L2BP_Settings%NumNWPfiles)")
! TODO: replace with
!    call logmsg(log_progress,"finished allocate DAS_Num_AMD_BRC"//&
!         & "(L2BP_Settings%NumNWPfiles)")

    DO AMD_file = 1, L2BP_Settings%NumNWPfiles
          call aeolus_l2bp_import_AMD_Headers (DAS_AMD_Headers(AMD_file), &
                       DAS_Num_AMD_BRC(AMD_file), error_flag, &
                       AMD_filename=L2BP_Settings%NWPfile(AMD_file)%name)
          IF (error_flag.ne.no_error) return
          call logmsg(log_progress,"finished aeolus_l2bp_import_AMD_Headers")
!          DAS_AMD_Headers(AMD_file) = preDAS_AMD_Headers
    ENDDO

    ! read the AMD BRCs and transfer to virtual DAS
    allocate(DAS_AMD_BRCs(L2BP_Settings%NumNWPfiles, &
        maxval(DAS_Num_AMD_BRC)),stat=AllocStatus)
    IF (AllocStatus.ne.0) error_flag=error_allocate
    IF (error_flag.ne.no_error) return
    call logmsg(log_progress,"finished allocate DAS_AMD_BRCs" //&
         & "(L2BP_Settings%NumNWPfiles,maxval(preDAS_Num_AMD_BRC))")
! TODO: replace with
!    call logmsg(log_progress,"finished allocate DAS_AMD_BRCs" //&
!         & "(L2BP_Settings%NumNWPfiles,maxval(DAS_Num_AMD_BRC))")

    DO AMD_file = 1, L2BP_Settings%NumNWPfiles
          DO AMD_iBRC = 1, DAS_Num_AMD_BRC(AMD_file)
!                  preDAS_AMD_Headers = DAS_AMD_Headers(AMD_file)
                  call aeolus_l2bp_import_one_AMD_BRC &
                             ( DAS_AMD_BRCs(AMD_file,AMD_iBRC), &
                               error_flag,  &
                               AMD_Headers=DAS_AMD_Headers(AMD_file), &
                               AMD_iBRC=AMD_iBRC, &
                               AMD_filename= L2BP_Settings%NWPfile(AMD_file)%name)
                  IF (error_flag.ne.no_error) return
                  call logmsg(log_progress,"finished aeolus_l2bp_import_one_AMD_BRC")
!                  DAS_AMD_BRCs (AMD_file,AMD_iBRC) = preDAS_AMD
          ENDDO
    ENDDO

    virtual_das_initialised = .true.

  end subroutine aeolus_l2bp_load_data_to_vdas

    !  #]
  subroutine aeolus_l2bp_clear_vdas  (error_flag)
    !  #[
    integer, intent(out)    :: error_flag

    ! local variables
    integer :: iBRC, iAMD_file, iAMD_BRC
    integer :: Num_BRCs, Num_AMD_files, Num_AMD_BRCs

    error_flag = no_error

    
    virtual_das_initialised = .false.

    if (associated(DAS_L1B_Headers)) then
       call Delete_L1B_HDR_DataStructure(DAS_L1B_Headers)
       deallocate(DAS_L1B_Headers)
    end if

    if (associated(DAS_L1B_BRCs)) then
       Num_BRCs = size(DAS_L1B_BRCs)
       DO iBRC=1,Num_BRCs
          call Delete_L1B_BRC_DataStructure(DAS_L1B_BRCs(iBRC))
       END DO
       deallocate(DAS_L1B_BRCs)
    end if

    if (associated(DAS_AMD_BRCs)) then
       Num_AMD_files = size(DAS_AMD_BRCs(:,1))
       Num_AMD_BRCs  = size(DAS_AMD_BRCs(1,:))
       DO iAMD_file=1,Num_AMD_files
          DO iAMD_BRC=1,Num_AMD_BRCs
             call Delete_AMD_BRC_DataStructure(DAS_AMD_BRCs(iAMD_file,iAMD_BRC))
          END DO
       END DO
       deallocate(DAS_AMD_BRCs)
    end if

    if (associated(DAS_AMD_Headers)) then
       Num_AMD_files = size(DAS_AMD_Headers)
       DO iAMD_file=1,Num_AMD_files
          call Delete_AMD_HDR_DataStructure(DAS_AMD_Headers(iAMD_file))
       END DO
       deallocate(DAS_AMD_Headers)
    end if

  end subroutine aeolus_l2bp_clear_vdas
    !  #]
  !---------------------------------------------------------
  ! routines to define and clear L2B data
  !---------------------------------------------------------
  subroutine aeolus_l2bp_fill_L2B_Headers (L1B_Headers, L2B, L2B_Headers, &
       L2BP_Settings, DateTimeStart, DateTimeStop, &
       lat_start, lat_stop, lon_start, lon_stop, error_flag)
    !  #[

    TYPE(L1B_HDR_DataType),        intent(in)  :: L1B_Headers   ! input
    TYPE(L2BC_BRC_DataType),       intent(in)  :: L2B           ! input
    TYPE(L2BC_HDR_DataType),       intent(out) :: L2B_Headers ! output
    TYPE(L2BP_Settings_type),      intent(in)  :: L2BP_Settings ! input
    type(DateTimeType),            intent(in)  :: DateTimeStart ! input
    type(DateTimeType),            intent(in)  :: DateTimeStop  ! input
    real(FAdoxy),                  intent(in)  :: lat_start     ! input
    real(FAdoxy),                  intent(in)  :: lat_stop      ! input
    real(FAdoxy),                  intent(in)  :: lon_start     ! input
    real(FAdoxy),                  intent(in)  :: lon_stop      ! input
    integer,                       intent(out) :: error_flag  ! output

    ! local variables
    integer :: NumMeasurements, NumMieGroups, NumRayleighGroups
    integer(IntAul) :: NumMieWindResults, NumRayleighWindResults
    integer(IntAul) :: NumMieProfiles, NumRayleighProfiles
    integer :: NumAMDprofiles
    real(r8_)       :: Sat_Track
    integer :: Num_Valid_Clear_Mie_Profiles, Num_Valid_Clear_Rayleigh_Prof
    integer :: Num_Valid_Cloud_Mie_Profiles, Num_Valid_Cloud_Rayleigh_Prof
    integer :: Num_Invalid_Clear_Mie_Profiles, Num_Invalid_Clear_Rayleigh_Prof
    integer :: Num_Invalid_Cloud_Mie_Profiles, Num_Invalid_Cloud_Rayleigh_Prof
    integer :: Num_Profiles_Surface_Mie, Num_Profiles_Surface_Ray
    integer :: Num_Valid_Clear_Winds_L2B_Mie, Num_Valid_Clear_Winds_L2B_Ray
    integer :: Num_Valid_Cloud_Winds_L2B_Mie, Num_Valid_Cloud_Winds_L2B_Ray
    integer :: Num_Invalid_Clear_Winds_L2B_Mie, Num_Invalid_Clear_Winds_L2B_Ray
    integer :: Num_Invalid_Cloud_Winds_L2B_Mie, Num_Invalid_Cloud_Winds_L2B_Ray
    character(len=4) :: baseline
    
    error_flag = no_error
    
    ! initialise the L2B_Headers datastructure (FH,MPH,SPH)
    call Init_L2BC_HDR_DataStructure (L2B_Headers, error_flag)
    IF (error_flag .ne. no_error) THEN
       call logmsg(log_error,"aborted Init_L2BC_BRC_DataStructure")
       return
    END IF

    ! fill the L2B FH
    ! NOTE: see SPR 28 for details on these items
    ! System is taken from the <Processing_Station> field of the job order file
    ! Creator is hardcoded to ProcName / TaskName copied from <Processor_Name> 
    !            and <Task_Name> fields of the job order file.
    ! Creator_Version is copied from the <Version> field in the job order file.
    ! Notes it is recommended to write in the <Notes> field a reference to
    !            the actual processor name and version (e.g. hardcoded)
    ! File_Class is based on the <Test> flag of the job order file
    !            if (Test == TRUE) then file_class = TEST
    !            else file_class =<order_type> field value from job order type
    ! 
    call Fill_L2BC_FH(L2B_Headers, &
         L2BP_Settings%L2B_AuxPar%Data%FH_Default_Fields%File_Description, &
         L2BP_Settings%L2B_AuxPar%Data%FH_Default_Fields%File_Version, &
         !L2BP_Settings%L2B_AuxPar%Data%FH_Default_Fields%System, &
         L2BP_Settings%System, &
         !L2BP_Settings%L2B_AuxPar%Data%FH_Default_Fields%Creator, &
         L2BP_Settings%Creator, &
         !L2BP_Settings%L2B_AuxPar%Data%FH_Default_Fields%Creator_Version, &
         L2BP_Settings%Creator_Version, &
         !L2BP_Settings%L2B_AuxPar%Data%FH_Default_Fields%Notes, &
         L2BP_Settings%Notes, &
         !L2BP_Settings%L2B_AuxPar%Data%FH_Default_Fields%File_Class, &
         L2BP_Settings%File_Class, &
         DateTimeStart, DateTimeStop, error_flag)
    IF (error_flag .ne. no_error) THEN
       call logmsg(log_error,"aborted Fill_L2BC_FH")
       return
    END IF

    ! fill the L2B MPH  
    call Fill_L2B_MPH_From_L1B_MPH(L1B_Headers%MPH,L2B_Headers%MPH,error_flag)
    IF (error_flag .ne. no_error) THEN
       call logmsg(log_error,"aborted Fill_L2B_MPH_From_L1B_MPH")
       return
    END IF

    ! this one is copied from the JobOrder file and stored in
    ! the settings script.
    baseline = L2BP_Settings%Baseline(1:4)
    
    ! this routine fills the MPH items that have not yet been copied
    ! from the L1B MPH (by subroutine Fill_L2B_MPH_From_L1B_MPH)
    ! Note the L2BC_Headers%FH is an input for Fill_Remaining_L2BC_MPH_Items
    ! so it MUST be called after Fill_L2BC_FH

    ! NOTE: see SPR 28 for details on these items
    ! <Proc_Center> should be identical to <System> in the fixed header
    call Fill_Remaining_L2BC_MPH_Items(L2B_Headers%MPH,L2B_Headers%FH,&
         !L2BP_Settings%L2B_AuxPar%Data%FH_Default_Fields%System, &
         L2BP_Settings%System,&
         Ref_Doc_L2BC,&
         !L2BP_Settings%L2B_AuxPar%Data%MPH_Default_Fields%Ref_Doc, &
         software_version, baseline, &
         !L2BP_Settings%L2B_AuxPar%Data%MPH_Default_Fields%Software_Ver, &
         DateTimeStart, DateTimeStop, &
         error_flag)
    IF (error_flag .ne. no_error) THEN
       call logmsg(log_error,"aborted Fill_L2BC_MPH")
       return
    END IF

    NumMeasurements        = size(L2B%Meas_Map_ADS)
    NumMieGroups           = size(L2B%Mie_Grouping_ADS)
    NumRayleighGroups      = size(L2B%Rayleigh_Grouping_ADS)
    NumMieWindResults      = size(L2B%Mie_Wind_MDS)
    NumRayleighWindResults = size(L2B%Rayleigh_Wind_MDS)
    NumMieProfiles         = size(L2B%Mie_Wind_Profile_MDS)
    NumRayleighProfiles    = size(L2B%Rayleigh_Wind_Profile_MDS)
    NumAMDprofiles         = size(L2B%AMD_PCD_ADS)

    ! gather statistics for the L2B SPH
    call GetStatisticsL2BMie(L2B, &
         Num_Valid_Clear_Mie_Profiles, Num_Valid_Cloud_Mie_Profiles, &
         Num_Invalid_Clear_Mie_Profiles, Num_Invalid_Cloud_Mie_Profiles, &
         Num_Profiles_Surface_Mie, Num_Valid_Clear_Winds_L2B_Mie, &
         Num_Valid_Cloud_Winds_L2B_Mie, Num_Invalid_Clear_Winds_L2B_Mie, &
         Num_Invalid_Cloud_Winds_L2B_Mie, error_flag)
    IF (error_flag .ne. no_error) THEN
       call logmsg(log_error,"aborted GetStatisticsL2BMie")
       return
    END IF

    call GetStatisticsL2BRayleigh(L2B, &
         Num_Valid_Clear_Rayleigh_Prof, Num_Valid_Cloud_Rayleigh_Prof, &
         Num_Invalid_Clear_Rayleigh_Prof, Num_Invalid_Cloud_Rayleigh_Prof, &
         Num_Profiles_Surface_Ray, Num_Valid_Clear_Winds_L2B_Ray, &
         Num_Valid_Cloud_Winds_L2B_Ray, Num_Invalid_Clear_Winds_L2B_Ray, &
         Num_Invalid_Cloud_Winds_L2B_Ray, error_flag)
    IF (error_flag .ne. no_error) THEN
       call logmsg(log_error,"aborted GetStatisticsL2BRayleigh")
       return
    END IF

    ! grab info from the L1B_Headers%SPH
    read (L1B_Headers%SPH%Sat_Track,*) Sat_Track

    ! fill the L2B SPH
    call Fill_L2B_SPH(L2B_Headers, NumMeasurements, &
           NumMieGroups, NumRayleighGroups, NumMieWindResults, &
           NumRayleighWindResults, NumMieProfiles, NumRayleighProfiles, &
           NumAMDprofiles, &
           nint(lat_start*1e6,IntAl), & ! convert [deg] to [10-6deg]
           nint(lat_stop*1e6,IntAl),  & ! convert [deg] to [10-6deg]
           nint(lon_start*1e6,IntAl), & ! convert [deg] to [10-6deg]
           nint(lon_stop*1e6,IntAl),  & ! convert [deg] to [10-6deg]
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
    IF (error_flag .ne. no_error) THEN
       call logmsg(log_error,"aborted Fill_L2B_SPH")
       return
    END IF

  end subroutine aeolus_l2bp_fill_L2B_Headers
   !  #]
  subroutine aeolus_l2bp_export_L2B_Headers(L2B_Headers, error_flag)
    !  #[
    TYPE(L2BC_HDR_DataType), intent(inout) :: L2B_Headers
    integer,                 intent(out)   :: error_flag

    ! no local variables

    error_flag = no_error

    ! this would be the proper place to export to memory, if needed

    call Delete_L2BC_HDR_DataStructure (L2B_Headers)

  end subroutine aeolus_l2bp_export_L2B_Headers
    !  #]
  subroutine aeolus_l2bp_export_L2B_data(L2B)
    !  #[
    TYPE(L2BC_BRC_DataType), intent(inout) :: L2B

    ! no local variables
    
    ! this would be the proper place to export to memory, if needed

    call Delete_L2BC_BRC_DataStructure(L2B)

  end subroutine aeolus_l2bp_export_L2B_data
    !  #]
  !---------------------------------------------------------
  ! routines to copy to and from WorkingData
  !---------------------------------------------------------
  subroutine Copy_L1B_fields_to_WorkingData(L1B, Meas_level_data, &
                                            imeas_l1b, error_flag)
    !  #[ a routine to copy all relevant L1B data to the working data.
    ! In addition it converts missing values to our own convention
    ! and applies some multiplicative range factors
    
    TYPE(L1B_BRC_DataType),     intent(in)  :: L1B        ! source
    TYPE(Meas_Level_Data_Type),  &
         target, intent(out) :: Meas_level_data           ! destination
    integer,                    intent(in)  :: imeas_l1b  ! L1B meas. index
    integer,                    intent(out) :: error_flag ! output

    ! local variables
    TYPE(Rangebin_Meas_Geoloc_type), pointer :: MieGeolocation
    TYPE(Rangebin_Meas_Geoloc_type), pointer :: RayleighGeolocation

    TYPE(Rangebin_Meas_Geoloc_type), pointer :: MieGeolocation_next
    TYPE(Rangebin_Meas_Geoloc_type), pointer :: RayleighGeolocation_next

    TYPE(Rangebin_Obs_Geoloc_type),  pointer :: MieObsGeolocation
    TYPE(Rangebin_Obs_Geoloc_type),  pointer :: RayleighObsGeolocation

    TYPE(Rangebin_Obs_Geoloc_type),  pointer :: MieObsGeolocation_next
    TYPE(Rangebin_Obs_Geoloc_type),  pointer :: RayleighObsGeolocation_next

    TYPE(Meas_Alt_Bin_PCD_type),     pointer :: MeasPCD
    TYPE(Obs_Alt_Bin_PCD_type),      pointer :: ObsPCD

    TYPE(MieRangeGateType),          pointer :: WD_MieRangeGate 
    TYPE(RayleighRangeGateType),     pointer :: WD_RayleighRangeGate 

    integer :: r, r_next, gnd_bin, n
    real(FAdoxy) :: meas_lat_start, meas_lat_stop
    real(FAdoxy) :: meas_lon_start, meas_lon_stop
    integer(IntAuc)   :: Surface
    character(len=35) :: text_m, text_r

    ! init
    error_flag = no_error

    !=============================================================
    ! copy the needed measurement level Geolocation data
    !=============================================================

    Meas_Level_Data%meas_centroid_datetime = & ! [UTC]
         L1B%Geoloc_ADS%Meas_AOCS(imeas_l1b)%meas_centroid_datetime
    Meas_Level_Data%AOCS_LOS_Velocity = &
         L1B%Geoloc_ADS%Meas_Geoloc(imeas_l1b)%AOCS_LOS_Velocity
    
    !=============================================================
    ! copy the needed BRC level Geolocation data
    !=============================================================
    ! this item is used in the lines below, so must be copied first!
    Meas_Level_Data%copied_BRC_level_data%Geoid_Separation = &
         L1B%Geoloc_ADS%Obs_Geoloc%Geoid_Separation ! [m]

    Meas_Level_Data%copied_BRC_level_data%start_of_obs_datetime = &
         L1B%Geoloc_ADS%start_of_obs_datetime ! [UTC]
    Meas_Level_Data%copied_BRC_level_data%lat_of_DEM_intersection = &
         L1B%Geoloc_ADS%Obs_Geoloc%&
         Geoloc_of_DEM_Intersection%lat_of_DEM_intersection*1.e-6_FAdoxy ! [deg]
    Meas_Level_Data%copied_BRC_level_data%lon_of_DEM_intersection = &
         L1B%Geoloc_ADS%Obs_Geoloc%&
         Geoloc_of_DEM_Intersection%lon_of_DEM_intersection*1.e-6_FAdoxy ! [deg]
    Meas_Level_Data%copied_BRC_level_data%alt_of_DEM_intersect_from_geoid = &
         L1B%Geoloc_ADS%Obs_Geoloc%&
         Geoloc_of_DEM_Intersection%alt_of_DEM_intersection - &
         Meas_Level_Data%copied_BRC_level_data%Geoid_Separation ! [m]

    !=============================================================
    ! calc. integration length of a single measurement
    !=============================================================

    ! assume this length is identical for all rangebins
    ! and take rangebin number 12 to calculate it
    n = L1B%PCD_ADS%nmeas
    meas_lat_start = &
         L1B%Geoloc_ADS%Meas_Geoloc(1)%Mie_Rangebin_Geoloc(12)%&
             lat_of_height_bin * 1.e-6_FAdoxy
    meas_lat_stop = &
         L1B%Geoloc_ADS%Meas_Geoloc(n)%Mie_Rangebin_Geoloc(12)%&
             lat_of_height_bin * 1.e-6_FAdoxy

    meas_lon_start = &
         L1B%Geoloc_ADS%Meas_Geoloc(1)%Mie_Rangebin_Geoloc(12)%&
             lon_of_height_bin * 1.e-6_FAdoxy
    meas_lon_stop = &
         L1B%Geoloc_ADS%Meas_Geoloc(n)%Mie_Rangebin_Geoloc(12)%&
             lon_of_height_bin * 1.e-6_FAdoxy
    
    Meas_Level_Data%copied_BRC_level_data%Measurement_Length = &
         get_distance_grcircle(meas_lat_start,&
                               meas_lon_start,&
                               meas_lat_stop, &
                               meas_lon_stop) / (n-1)
    
    !print *,"Meas_Level_Data%copied_BRC_level_data%Measurement_Length = ",&
    !     Meas_Level_Data%copied_BRC_level_data%Measurement_Length,' [km]'
    !print *,'meas_lat_start = ', meas_lat_start,' [deg]'
    !print *,'meas_lat_stop  = ', meas_lat_stop, ' [deg]'
    !print *,'meas_lon_start = ', meas_lon_start,' [deg]'
    !print *,'meas_lon_stop  = ', meas_lon_stop, ' [deg]'
    !print *,'L1B%PCD_ADS%nmeas = ', L1B%PCD_ADS%nmeas
    !print *,'BRC size = ', get_distance_grcircle(meas_lat_start,&
    !                           meas_lon_start,&
    !                           meas_lat_stop, &
    !                           meas_lon_stop)
    
    !=============================================================
    ! copy the needed BRC level PCD data
    !=============================================================

    Meas_Level_Data%nr_of_pulses = L1B%PCD_ADS%npulses
 
    !=============================================================
    ! copy the needed measurement level PCD data
    !=============================================================

    Meas_Level_Data%laser_energy_per_measurement = &
         L1B%PCD_ADS%Measurement_PCD(imeas_l1b)%avg_UV_energy ! [mJ]
    
    !=============================================================
    ! copy the needed BRC level GWD data
    !=============================================================

    Meas_Level_Data%copied_BRC_level_data%Mie_ground_corr_velocity = &
         L1B%GWD_ADS%Mie_ground_corr_velocity
    Meas_Level_Data%copied_BRC_level_data%Rayleigh_ground_corr_velocity = &
         L1B%GWD_ADS%Rayleigh_ground_corr_velocity
    Meas_Level_Data%copied_BRC_level_data%Mie_grnd_corr_wght_factor = &
         L1B%GWD_ADS%Mie_grnd_corr_wght_factor
    Meas_Level_Data%copied_BRC_level_data%Rayleigh_grnd_corr_wght_factor = &
         L1B%GWD_ADS%Rayleigh_grnd_corr_wght_factor
    Meas_Level_Data%copied_BRC_level_data%Rayl_Corr_With_Mie_Wght_Factor = &
         L1B%GWD_ADS%Rayl_Corr_With_Mie_Wght_Factor
    Meas_Level_Data%copied_BRC_level_data%Mie_Harmonic_Corr_Factor = &
         L1B%GWD_ADS%Mie_Harmonic_Corr_Factor
    Meas_Level_Data%copied_BRC_level_data%Rayl_Harmonic_Corr_Factor = &
         L1B%GWD_ADS%Rayl_Harmonic_Corr_Factor
    Meas_Level_Data%copied_BRC_level_data%Rayl_Corr_With_MH_Wght_Factor = &
         L1B%GWD_ADS%Rayl_Corr_With_MH_Wght_Factor
    Meas_Level_Data%copied_BRC_level_data%Mie_Rayl_Correction_Offset = &
         L1B%GWD_ADS%Mie_Rayl_Correction_Offset
    Meas_Level_Data%copied_BRC_level_data%HBE_Mie_grnd_corr_vel = &
         L1B%GWD_ADS%HBE_Mie_grnd_corr_vel
    Meas_Level_Data%copied_BRC_level_data%HBE_Rayl_grnd_corr_vel = &
         L1B%GWD_ADS%HBE_Rayl_grnd_corr_vel
    Meas_Level_Data%copied_BRC_level_data%Mie_ch_tot_zero_wind_corr = &
         L1B%GWD_ADS%Mie_ch_tot_zero_wind_corr
    Meas_Level_Data%copied_BRC_level_data%Rayl_ch_tot_zero_wind_corr = &
         L1B%GWD_ADS%Rayl_ch_tot_zero_wind_corr

    ! see for which range_bin ground surface was detected for this meas.
    Surface = L1B%GWD_ADS%Meas_GWD(imeas_l1b)%Mie_Meas_GWD%Surface
    if ( ( Surface .ne. Surface_not_found ) .and. &
         ( Surface .ne. Surface_undefined ) ) then
       gnd_bin = 25
       do r=1,5
          if (L1B%GWD_ADS%Meas_GWD(imeas_l1b)%Mie_Meas_GWD%&
                  Ground_Bin_Properties(r)%Ground_Bin_Num .lt. gnd_bin) then
             gnd_bin = L1B%GWD_ADS%Meas_GWD(imeas_l1b)%Mie_Meas_GWD%&
                           Ground_Bin_Properties(r)%Ground_Bin_Num
          end if
       end do
       Meas_Level_Data%surface_range_bin_mie = gnd_bin
    end if

    Surface = L1B%GWD_ADS%Meas_GWD(imeas_l1b)%Rayleigh_Meas_GWD%Surface
    if ( ( Surface .ne. Surface_not_found ) .and. &
         ( Surface .ne. Surface_undefined ) ) then
       gnd_bin = 25
       do r=1,5
          if (L1B%GWD_ADS%Meas_GWD(imeas_l1b)%Rayleigh_Meas_GWD%&
                  Ground_Bin_Properties(r)%Ground_Bin_Num .lt. gnd_bin) then
             gnd_bin = L1B%GWD_ADS%Meas_GWD(imeas_l1b)%Rayleigh_Meas_GWD%&
                           Ground_Bin_Properties(r)%Ground_Bin_Num
          end if
       end do
       Meas_Level_Data%surface_range_bin_rayleigh = gnd_bin
    end if

    !=============================================================
    ! copy the needed measurement level US data
    !=============================================================

    Meas_Level_Data%RayleighMeas%ref_pulses_A_spectr_count = &
         L1B%Meas_ADS%Rayleigh_reference_pulses_A(imeas_l1b)%spectrometer_count
    Meas_Level_Data%RayleighMeas%ref_pulses_B_spectr_count = &
         L1B%Meas_ADS%Rayleigh_reference_pulses_B(imeas_l1b)%spectrometer_count

    Meas_Level_Data%RayleighMeas%ref_pulses_A_SNR = &
         L1B%PCD_ADS%Measurement_PCD(imeas_l1b)%Rayl_Ref_Pulse_SNR_Channel_A

    if (Meas_Level_Data%RayleighMeas%ref_pulses_A_SNR .lt. -0.99) then
      Meas_Level_Data%RayleighMeas%ref_pulses_A_SNR = &
          missing_indicator_FAdoxy
    end if

    Meas_Level_Data%RayleighMeas%ref_pulses_B_SNR = &
         L1B%PCD_ADS%Measurement_PCD(imeas_l1b)%Rayl_Ref_Pulse_SNR_Channel_B

    if (Meas_Level_Data%RayleighMeas%ref_pulses_B_SNR .lt. -0.99) then
      Meas_Level_Data%RayleighMeas%ref_pulses_B_SNR = &
          missing_indicator_FAdoxy
    end if

    !=============================================================
    ! copy the needed Meas ADS data (Mie)
    !=============================================================
    
    Meas_Level_Data%MieMeas%ref_pulses_spectr_count(:) = &
         L1B%Meas_ADS%Mie_reference_pulses(imeas_l1b)%spectrometer_count(:)

    !=============================================================
    ! copy the needed rangebin level data
    !=============================================================

    rangegate_loop: DO r=1,N_range_gates
       !  #[

       ! remember the 1st element of Rayleigh_Rangebin_Geoloc(:) contains
       ! the upper edge of the highest rangebin, while elements 2:25
       ! contain the lower edge of rangebins 1:24

       !=============================================================
       ! set some pointers for shorter notation to the L1B data
       !=============================================================

       RayleighGeolocation => &
            L1B%Geoloc_ADS%Meas_Geoloc(imeas_l1b)%Rayleigh_Rangebin_Geoloc(r+1)
       MieGeolocation => &
            L1B%Geoloc_ADS%Meas_Geoloc(imeas_l1b)%Mie_Rangebin_Geoloc(r+1)

       MieObsGeolocation => &
            L1B%Geoloc_ADS%Obs_Geoloc%Mie_Rangebin_Geoloc(r+1)
       RayleighObsGeolocation =>  &
            L1B%Geoloc_ADS%Obs_Geoloc%Rayleigh_Rangebin_Geoloc(r+1)

       r_next = r
       RayleighGeolocation_next => &
            L1B%Geoloc_ADS%Meas_Geoloc(imeas_l1b)%&
            Rayleigh_Rangebin_Geoloc(r_next)
       MieGeolocation_next => &
            L1B%Geoloc_ADS%Meas_Geoloc(imeas_l1b)%Mie_Rangebin_Geoloc(r_next)

       MieObsGeolocation_next => &
            L1B%Geoloc_ADS%Obs_Geoloc%Mie_Rangebin_Geoloc(r)
       RayleighObsGeolocation_next =>  &
            L1B%Geoloc_ADS%Obs_Geoloc%Rayleigh_Rangebin_Geoloc(r)

       MeasPCD => L1B%PCD_ADS%Measurement_PCD(imeas_l1b)%Meas_Alt_Bin_PCD(r)
       ObsPCD => L1B%PCD_ADS%Observation_PCD%Obs_Alt_Bin_PCD(r)

       ! set some pointers for shorter notation to the working data structs
       WD_RayleighRangeGate => Meas_Level_Data%RayleighMeas%RangeGate(r)
       WD_MieRangeGate      => Meas_Level_Data%MieMeas%RangeGate(r)

       !=============================================================
       ! copy the needed Rayleigh Geolocation data
       !=============================================================

       ! to do: apply geoid offset here
       WD_RayleighRangeGate%alt_bottom_from_geoid = & ! [m]
            RayleighGeolocation%alt_of_height_bin - &
            Meas_Level_Data%copied_BRC_level_data%Geoid_Separation

       WD_RayleighRangeGate%alt_top_from_geoid = &   ! [m]
            RayleighGeolocation_next%alt_of_height_bin - &
            Meas_Level_Data%copied_BRC_level_data%Geoid_Separation

       ! copy lat,lon taking the scaling 1.e-6 into account
       WD_RayleighRangeGate%lat = &       ! [deg]
            RayleighGeolocation%lat_of_height_bin * 1.e-6_FAdoxy
       WD_RayleighRangeGate%lon = &       ! [deg]
            RayleighGeolocation%lon_of_height_bin * 1.e-6_FAdoxy

       ! Distance along the LOS between the instrument and
       ! the lower edge of the height bin.
       WD_RayleighRangeGate%SatRange_bottom = &  ! [m]
            RayleighObsGeolocation%satellite_range_of_height_bin

       ! Distance along the LOS between the instrument and
       ! the upper edge of the height bin.
       WD_RayleighRangeGate%SatRange_top = &  ! [m]
            RayleighObsGeolocation_next%satellite_range_of_height_bin

       if (missing_real(RayleighObsGeolocation%topoc_elev_of_height_bin)) then
          WD_RayleighRangeGate%IncAngle_bottom = missing_indicator_FAdoxy
       else
          WD_RayleighRangeGate%IncAngle_bottom = &  ! [deg]
               90._FAdoxy - RayleighObsGeolocation%topoc_elev_of_height_bin
       end if

       if (missing_real(RayleighObsGeolocation_next%&
                                     topoc_elev_of_height_bin)) then
          WD_RayleighRangeGate%IncAngle_top = missing_indicator_FAdoxy
       else
          WD_RayleighRangeGate%IncAngle_top = &  ! [deg]
               90._FAdoxy - RayleighObsGeolocation_next%topoc_elev_of_height_bin
       end if

       WD_RayleighRangeGate%AziAngle = &  ! [deg]
            RayleighObsGeolocation%topoc_azim_of_height_bin
       
       !=============================================================
       ! copy the needed Rayleigh US data
       !=============================================================

       if ( Meas_Level_Data%L1B_Input_Screening%Rayl_Meas%&
            Bin_Screening(r)%Bin_QC .eq. L1B_Rayl_Bin_OK) then
          ! unit is said to be "PixelLevel", what does this mean?
          ! is this a number of detected photons?
          WD_RayleighRangeGate%obs_signal_level = &
               L1B%US_MDS%Meas_US(imeas_l1b)%Rayleigh(r)%&
                   Useful_Signal_Channel_A + &
               L1B%US_MDS%Meas_US(imeas_l1b)%Rayleigh(r)%&
                   Useful_Signal_Channel_B
          ! check for negative US values
          IF (WD_RayleighRangeGate%obs_signal_level .lt. 0.) THEN
             write(text_m,*,err=998) imeas_l1b
             write(text_r,*,err=999) r
             call logmsg(log_science_warn, &
                  "WARNING: Rayleigh signal below 0 found"//&
                  " for measurement "//trim(adjustl(text_m))//&
                  " and rangebin "//trim(adjustl(text_r))//&
                  ". Assuming this is missing data...")
             WD_RayleighRangeGate%obs_signal_level = missing_indicator_FAdoxy
          END IF
       else
          WD_RayleighRangeGate%obs_signal_level = missing_indicator_FAdoxy
       end if

       WD_RayleighRangeGate%Useful_Signal_Channel_A = &
            L1B%US_MDS%Meas_US(imeas_l1b)%Rayleigh(r)%Useful_Signal_Channel_A
       WD_RayleighRangeGate%Useful_Signal_Channel_B = &
            L1B%US_MDS%Meas_US(imeas_l1b)%Rayleigh(r)%Useful_Signal_Channel_B

       !=============================================================
       ! copy the needed Mie Geolocation data
       !=============================================================
       
       WD_MieRangeGate%alt_bottom_from_geoid = & ! [m]
            MieGeolocation%alt_of_height_bin - &
            Meas_Level_Data%copied_BRC_level_data%Geoid_Separation

       WD_MieRangeGate%alt_top_from_geoid   = & ! [m]
            MieGeolocation_next%alt_of_height_bin - &
            Meas_Level_Data%copied_BRC_level_data%Geoid_Separation
       
       ! copy lat,lon taking the scaling 1.e-6 into account
       WD_MieRangeGate%lat      = & ! [deg]
            MieGeolocation%lat_of_height_bin * 1.e-6_FAdoxy
       WD_MieRangeGate%lon      = & ! [deg]
            MieGeolocation%lon_of_height_bin * 1.e-6_FAdoxy
       
       ! Distance along the LOS between the instrument and
       ! the lower edge of the height bin.
       WD_MieRangeGate%SatRange_bottom = & ! [m]
            MieObsGeolocation%satellite_range_of_height_bin

       ! Distance along the LOS between the instrument and
       ! the upper edge of the height bin.
       WD_MieRangeGate%SatRange_top = & ! [m]
            MieObsGeolocation_next%satellite_range_of_height_bin

       if (missing_real(MieObsGeolocation%topoc_elev_of_height_bin)) then
          WD_MieRangeGate%IncAngle_bottom = missing_indicator_FAdoxy
       else
          WD_MieRangeGate%IncAngle_bottom = & ! [deg]
               90._FAdoxy - MieObsGeolocation%topoc_elev_of_height_bin
       end if
       if (missing_real(MieObsGeolocation_next%topoc_elev_of_height_bin)) then
          WD_MieRangeGate%IncAngle_top = missing_indicator_FAdoxy
       else
          WD_MieRangeGate%IncAngle_top = & ! [deg]
               90._FAdoxy - MieObsGeolocation_next%topoc_elev_of_height_bin
       end if

       WD_MieRangeGate%AziAngle = & ! [deg]
            MieObsGeolocation%topoc_azim_of_height_bin

       !=============================================================
       ! copy the needed Mie US data
       !=============================================================
       
       if ( Meas_Level_Data%L1B_Input_Screening%Mie_Meas%&
            Bin_Screening(r)%Bin_QC .eq. L1B_Mie_Bin_OK) then
          ! unit is said to be "PixelLevel", what does this mean?
          ! is this a number of detected photons?
          WD_MieRangeGate%obs_signal_level = &
               L1B%US_MDS%Meas_US(imeas_l1b)%Mie(r)%Useful_Signal
          ! check for negative US values
          IF (WD_MieRangeGate%obs_signal_level .lt. 0.) THEN
             write(text_m,*,err=998) imeas_l1b
             write(text_r,*,err=999) r
             call logmsg(log_science_warn, &
                  "WARNING: Mie signal below 0 found"//&
                  " for measurement "//trim(adjustl(text_m))//&
                  " and rangebin "//trim(adjustl(text_r))//&
                  ". Assuming this is missing data...")
             WD_MieRangeGate%obs_signal_level = missing_indicator_FAdoxy
          END IF
       ELSE
          WD_MieRangeGate%obs_signal_level = missing_indicator_FAdoxy
       END IF

       !=============================================================
       ! copy the needed Mie PCD data
       !=============================================================

       ! these next 6 items use a value of -1 for missing
       if (MeasPCD%scattering_ratio .lt. -0.99) then
          WD_MieRangeGate%scattering_ratio = missing_indicator_FAdoxy
       else
          WD_MieRangeGate%scattering_ratio = MeasPCD%scattering_ratio
       end if

       if (MeasPCD%refined_scattering_ratio .lt. -0.99) then
          WD_MieRangeGate%refined_scattering_ratio = missing_indicator_FAdoxy
       else
          WD_MieRangeGate%refined_scattering_ratio = &
               MeasPCD%refined_scattering_ratio
       end if

       if (MeasPCD%Mie_snr .lt. -0.99) then
          WD_MieRangeGate%Mie_snr = missing_indicator_FAdoxy
       else
          WD_MieRangeGate%Mie_snr = MeasPCD%Mie_snr
       end if

       if (MeasPCD%refined_Mie_snr .lt. -0.99) then
          WD_MieRangeGate%refined_Mie_snr = missing_indicator_FAdoxy
       else
          WD_MieRangeGate%refined_Mie_snr = MeasPCD%refined_Mie_snr
       end if

       if (ObsPCD%Mie_snr .lt. -0.99) then
          WD_MieRangeGate%Obs_Mie_snr = missing_indicator_FAdoxy
       else
          WD_MieRangeGate%Obs_Mie_snr = ObsPCD%Mie_snr
       end if


       !=============================================================
       ! copy the needed Rayleigh PCD data
       !=============================================================

       if (MeasPCD%Rayleigh_snr_channel_A .lt. -0.99) then
          WD_RayleighRangeGate%Rayleigh_snr_channel_A = &
               missing_indicator_FAdoxy
       else
          WD_RayleighRangeGate%Rayleigh_snr_channel_A = &
               MeasPCD%Rayleigh_snr_channel_A
       end if

       if (MeasPCD%Rayleigh_snr_channel_B .lt. -0.99) then
          WD_RayleighRangeGate%Rayleigh_snr_channel_B = &
               missing_indicator_FAdoxy
       else
          WD_RayleighRangeGate%Rayleigh_snr_channel_B = &
               MeasPCD%Rayleigh_snr_channel_B
       end if

       !=============================================================
       ! copy the needed Meas ADS data (Mie)
       !=============================================================

       WD_MieRangeGate%spectrometer_count(:) = &
            L1B%Meas_ADS%Mie_measurement_data(imeas_l1b)%&
                Mie_spectra_alt_bin(r)%spectrometer_count(:)

       !  #]
    END DO rangegate_loop

    return

998 call logmsg(log_error,"ERROR in Copy_L1B_fields_to_WorkingData: "//&
         "could not convert variable m from integer to string")
    return

999 call logmsg(log_error,"ERROR in Copy_L1B_fields_to_WorkingData: "//&
         "could not convert variable r from integer to string")
    return

  end subroutine Copy_L1B_fields_to_WorkingData
  !  #]
  subroutine Copy_L1B_Calib_to_WorkingData(L1B,&
                      L2B_AuxPar,WorkingData,error_flag)
    !  #[ copy items from L1B%Cal_ADS to workingdata
    ! make sure only DSR number 1 is used to retrieve this data
    ! since there will be just a single DSR for this dataset
    ! in any L1B file
    
    TYPE(L1B_BRC_DataType), intent(in)    :: L1B         ! input
    TYPE(L2B_AuxPar_Type),  intent(in)    :: L2B_AuxPar  ! input
    TYPE(WorkingDataType),  target, &
                            intent(inout) :: WorkingData ! input, output
    integer,                intent(out)   :: error_flag  ! output

    ! local variables
    integer         :: interp_type, extrap_type
    integer         :: status, ifreq, n_freq_steps
    type(Mie_Core_Pars_Type), pointer :: mcpars, mcpars_rp
    type(Mie_Core_Algorithm_Params_type), &
         pointer :: l2bauxpar_mcpars, l2bauxpar_mcpars_rp
    real(FAdoxy), dimension(:), pointer :: copied_Meas_Resp
    real(FAdoxy), dimension(:), pointer :: copied_Meas_Err_Mie_Resp
    real(FAdoxy), dimension(:), pointer :: copied_Ref_Pulse_Resp
    real(FAdoxy), dimension(:), pointer :: copied_Ref_Pulse_Err_Mie_Resp

    error_flag = no_error

    if (missing_real(L1B%Cal_ADS%L1B_Char_Data%Sat_Char_Data%Laser_Wavelength)) then
      WorkingData%L1B_File_Level_Data%Frequency_to_Wind_Factor = &
           missing_indicator_FAdoxy
    else
      ! Note conversion of wavelength from nm to m
      WorkingData%L1B_File_Level_Data%Frequency_to_Wind_Factor = &
           (-0.5_FAdoxy) * &
           L1B%Cal_ADS%L1B_Char_Data%Sat_Char_Data%Laser_Wavelength*1.e-9_FAdoxy
    end if

    allocate(WorkingData%L1B_File_Level_Data%mie_meas_nonlin_correct_data,&
             WorkingData%L1B_File_Level_Data%mie_intref_nonlin_correct_data,&
             STAT=status)
    if (status .ne. 0) then
       call logmsg(log_error,"Allocation failure in subroutine "//&
                   "Copy_L1B_Calib_to_WorkingData")
       error_flag = error_allocate
       return
    end if

    ! Note that the naming convention in the interpolate module still
    ! uses the name "profile" but this routine is in fact more generic 
    ! and can be used for any 2D function described by discrete points
    ! We could rename it to something like interpolate_data or
    ! something similar.

    interp_type = interp_type_linear

    if ( L2B_AuxPar%Data%WVM_Params%&
         Mie_Algorithm_Params%Extrapolate_Mie_CalibrationData) then
       extrap_type = extrap_type_linear
    else
       extrap_type = extrap_type_none
    end if

    ! check validity of MRC data
    n_freq_steps = size(L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%&
                            Mie_Freq_Step_Res)
    allocate(copied_Meas_Resp(n_freq_steps), &
             copied_Meas_Err_Mie_Resp(n_freq_steps), &
             copied_Ref_Pulse_Resp(n_freq_steps), &
             copied_Ref_Pulse_Err_Mie_Resp(n_freq_steps), &
             stat=status)
    if (status .ne. 0) then
       call logmsg(log_error, &
                   "Allocation error in Copy_L1B_Calib_to_WorkingData")
       error_flag = error_allocate
       return
    end if

    copied_Meas_Resp(:) = L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%&
                              Mie_Freq_Step_Res(:)%Meas_Resp
    
    copied_Meas_Err_Mie_Resp(:) = missing_indicator_FAdoxy

    do ifreq=1, n_freq_steps
       ! only include valid frequencies
       if (L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%&
                   Mie_Freq_Step_Res(ifreq)%Meas_Resp_Valid .and. &
           L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%&
                   Mie_Freq_Step_Res(ifreq)%Freq_Valid ) then
          copied_Meas_Err_Mie_Resp(ifreq) = &
               L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%&
               Mie_Freq_Step_Res(ifreq)%Meas_Err_Mie_Resp
       end if
    end do

    copied_Ref_Pulse_Resp(:) = L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%&
                                   Mie_Freq_Step_Res(:)%Ref_Pulse_Resp

    do ifreq=1, n_freq_steps
       ! only include valid frequencies
       if (L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%&
                   Mie_Freq_Step_Res(ifreq)%Ref_Pulse_Resp_Valid .and. &
           L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%&
                   Mie_Freq_Step_Res(ifreq)%Freq_Valid ) then
          copied_Ref_Pulse_Err_Mie_Resp(ifreq) = &
               L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%&
                   Mie_Freq_Step_Res(ifreq)%Ref_Pulse_Err_Mie_Resp
       end if
    end do
    
    ! Note that Meas_Err_Mie_Resp is the difference of raw response from the
    ! straight-line fit
    call init_profile( &
         WorkingData%L1B_File_Level_Data%mie_meas_nonlin_correct_data, &
         copied_Meas_Resp, & ! raw_response
         copied_Meas_Err_Mie_Resp,& ! correction
         size=n_freq_steps, &
         name="meas_correction_data", &
         error_flag=error_flag,&
         SkipMissingData         = .true., &
         interpolation_type      = interp_type,&
         extrapolation_type_up   = extrap_type, &
         extrapolation_type_down = extrap_type)
    if (error_flag .ne. no_error) return

    call init_profile( &
         WorkingData%L1B_File_Level_Data%mie_intref_nonlin_correct_data, &
         L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%&
         Mie_Freq_Step_Res(:)%Ref_Pulse_Resp, & ! raw_response
         L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%&
         Mie_Freq_Step_Res(:)%Ref_Pulse_Err_Mie_Resp,& ! corr.
         size=size(L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%&
         Mie_Freq_Step_Res(:)%Ref_Pulse_Resp), &
         name="intref_correction_data", &
         error_flag=error_flag,&
         SkipMissingData         = .true., &
         interpolation_type      = interp_type,&
         extrapolation_type_up   = extrap_type, &
         extrapolation_type_down = extrap_type)
    if (error_flag .ne. no_error) return

    deallocate(copied_Meas_Resp, &
               copied_Meas_Err_Mie_Resp, &
               copied_Ref_Pulse_Resp, &
               copied_Ref_Pulse_Err_Mie_Resp)

    ! copy the error quantifiers
    WorkingData%L1B_File_Level_Data%Error_Quantifiers = &
         L1B%Cal_ADS%L1B_Char_Data%Sat_Char_Data%Err_Quant

    ! copy tripod obscuration correction numbers
    WorkingData%L1B_File_Level_Data%Tripod_Obscur_Corr(:) = &
         L1B%Cal_ADS%L1B_Char_Data%Sat_Char_Data%Tripod_Obscur_Corr(:)

    ! copy the zero frequencies
    WorkingData%L1B_File_Level_Data%Mie_Ref_Pulse_Zero_Freq = &
         L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%&
         Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Zero_Freq

    WorkingData%L1B_File_Level_Data%Mie_Meas_Zero_Freq = &
         L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%&
         Mie_Meas_Resp_Calib%Meas_Zero_Freq

    ! copy the sensitivities
    ! and convert response slope from units PixelIndex/GHz
    ! to PixelIndex/Hz.
    WorkingData%L1B_File_Level_Data%Ref_Pulse_Mean_Sensitivity = &
         L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%&
         Mie_Ref_Pulse_Resp_Calib%Ref_Pulse_Mean_Sensitivity * &
         1.e-9_FAdoxy
 
    WorkingData%L1B_File_Level_Data%Meas_Mean_Sensitivity = &
         L1B%Cal_ADS%L1B_Char_Data%Mie_Resp_Calib_Data%&
         Mie_Meas_Resp_Calib%Meas_Mean_Sensitivity * &
         1.e-9_FAdoxy

    ! copy the radiometric gains
    WorkingData%L1B_File_Level_Data%Mie_Radiometric_Gain = &
         L1B%Cal_ADS%L1B_Char_Data%Sat_Char_Data%&
         Radiometric_Gain_Mie

    WorkingData%L1B_File_Level_Data%Ray_Radiometric_Gain = &
         L1B%Cal_ADS%L1B_Char_Data%Sat_Char_Data%&
         Radiometric_Gain_Rayleigh

    ! copy the range dependent bias (RDB) coefficients
    WorkingData%L1B_File_Level_Data%Rayleigh_Slope_OffNadir &
    = L1B%Cal_ADS%L1B_Char_Data%RDB_Char_Data%&
      Rayleigh_Slope_OffNadir
    WorkingData%L1B_File_Level_Data%Mie_Slope_OffNadir &
    = L1B%Cal_ADS%L1B_Char_Data%RDB_Char_Data%&
      Mie_Slope_OffNadir
    WorkingData%L1B_File_Level_Data%Rayleigh_Slope_Nadir &
    = L1B%Cal_ADS%L1B_Char_Data%RDB_Char_Data%&
      Rayleigh_Slope_Nadir
    WorkingData%L1B_File_Level_Data%Mie_Slope_Nadir &
    = L1B%Cal_ADS%L1B_Char_Data%RDB_Char_Data%&
      Mie_Slope_Nadir
    WorkingData%L1B_File_Level_Data%Zero_Reference_Range_OffNadir &
    = L1B%Cal_ADS%L1B_Char_Data%RDB_Char_Data%&
      Zero_Reference_Range_OffNadir
    WorkingData%L1B_File_Level_Data%Zero_Reference_Range_Nadir &
    = L1B%Cal_ADS%L1B_Char_Data%RDB_Char_Data%&
      Zero_Reference_Range_Nadir


    ! use pointers for sake of shorter notation
    mcpars => WorkingData%L1B_File_Level_Data%Mie_Core_Pars_To_Use
    mcpars_rp => WorkingData%L1B_File_Level_Data%Mie_Core_Pars_To_Use_rp

    if ( .not. L2B_AuxPar%Data%WVM_Params%Mie_Algorithm_Params%&
                          Copy_L1B_Mie_Core_Algo_Params ) then
       ! use the settings from the L2B AuxPar file
       ! to define the MieCore parameters
       
       ! use pointers for sake of shorter notation
       l2bauxpar_mcpars => L2B_AuxPar%Data%WVM_Params%&
                       Common_Processing_Params%Mie_Core_Algorithm_Params
       l2bauxpar_mcpars_rp => L2B_AuxPar%Data%WVM_Params%&
                       Common_Processing_Params%Mie_Core_Algorithm_Params_rp

       ! copy settings as defined in the L2B AuxPar file
       mcpars%SNR_threshold               = &
            l2bauxpar_mcpars%SNR_Threshold
       mcpars%start_FWHM                  = &
            l2bauxpar_mcpars%Start_FWHM
       mcpars%residual_error_threshold    = &
            l2bauxpar_mcpars%Residual_Error_Threshold
       mcpars%max_iterations_Lorentz_fit  = &
            l2bauxpar_mcpars%Max_Iterations_Lorentz_Fit
       mcpars%FWHM_upper_threshold        = &
            l2bauxpar_mcpars%FWHM_Upper_Threshold
       mcpars%FWHM_lower_threshold        = &
            l2bauxpar_mcpars%FWHM_Lower_Threshold
       mcpars%peak_height_upper_threshold = &
            l2bauxpar_mcpars%Peak_Height_Upper_Threshold
       mcpars%peak_height_lower_threshold = &
            l2bauxpar_mcpars%Peak_Height_Lower_Threshold
       mcpars%peak_location_threshold     = &
            l2bauxpar_mcpars%Peak_Location_Threshold
       mcpars%nonlinear_opt_threshold     = &
            l2bauxpar_mcpars%Nonlinear_Optimization_Thresh
       mcpars%max_iterations_nonlin_opt   = &
            l2bauxpar_mcpars%Max_Iter_Nonlinear_Optimization
       mcpars%num_spectral_sub_samples    = &
            l2bauxpar_mcpars%Num_Spectral_Sub_Samples

       ! copy settings as defined in the L2B AuxPar file
       mcpars_rp%SNR_threshold               = &
            l2bauxpar_mcpars_rp%SNR_Threshold
       mcpars_rp%start_FWHM                  = &
            l2bauxpar_mcpars_rp%Start_FWHM
       mcpars_rp%residual_error_threshold    = &
            l2bauxpar_mcpars_rp%Residual_Error_Threshold
       mcpars_rp%max_iterations_Lorentz_fit  = &
            l2bauxpar_mcpars_rp%Max_Iterations_Lorentz_Fit
       mcpars_rp%FWHM_upper_threshold        = &
            l2bauxpar_mcpars_rp%FWHM_Upper_Threshold
       mcpars_rp%FWHM_lower_threshold        = &
            l2bauxpar_mcpars_rp%FWHM_Lower_Threshold
       mcpars_rp%peak_height_upper_threshold = &
            l2bauxpar_mcpars_rp%Peak_Height_Upper_Threshold
       mcpars_rp%peak_height_lower_threshold = &
            l2bauxpar_mcpars_rp%Peak_Height_Lower_Threshold
       mcpars_rp%peak_location_threshold     = &
            l2bauxpar_mcpars_rp%Peak_Location_Threshold
       mcpars_rp%nonlinear_opt_threshold     = &
            l2bauxpar_mcpars_rp%Nonlinear_Optimization_Thresh
       mcpars_rp%max_iterations_nonlin_opt   = &
            l2bauxpar_mcpars_rp%Max_Iter_Nonlinear_Optimization
       mcpars_rp%num_spectral_sub_samples    = &
            l2bauxpar_mcpars_rp%Num_Spectral_Sub_Samples       
    else

       ! copy settings as defined in the L1B product file
       ! to define the MieCore parameters
       
       if ( .not. L1B%MieCorePars_ADS%downhill_simplex_on) then
          call logmsg(log_science_warn, &
               "Beware: currently you are importing L1B "//&
               "Mie Core algorithm downhill simplex settings from the L1B "//&
               "Product file, BUT the L1B processor is not set to use them "//&
               "(downhill_simplex is switched off!)")
       end if

       mcpars%SNR_threshold               = &
            L1B%MieCorePars_ADS%SNR_threshold
       mcpars%start_FWHM                  = &
            L1B%MieCorePars_ADS%start_FWHM
       mcpars%residual_error_threshold    = &
            L1B%MieCorePars_ADS%residual_error_threshold
       mcpars%max_iterations_Lorentz_fit  = &
            L1B%MieCorePars_ADS%max_iterations_Lorentz_fit
       mcpars%FWHM_upper_threshold        = &
            L1B%MieCorePars_ADS%FWHM_upper_threshold
       mcpars%FWHM_lower_threshold        = &
            L1B%MieCorePars_ADS%FWHM_lower_threshold
       mcpars%peak_height_upper_threshold = &
            L1B%MieCorePars_ADS%peak_height_upper_threshold
       mcpars%peak_height_lower_threshold = &
            L1B%MieCorePars_ADS%peak_height_lower_threshold
       mcpars%peak_location_threshold     = &
            L1B%MieCorePars_ADS%peak_location_threshold
       mcpars%nonlinear_opt_threshold     = &
            L1B%MieCorePars_ADS%nonlinear_opt_threshold
       mcpars%max_iterations_nonlin_opt   = &
            L1B%MieCorePars_ADS%max_iterations_nonlin_opt
       mcpars%num_spectral_sub_samples    = &
            L1B%MieCorePars_ADS%num_spectral_sub_samples

       if (L2B_AuxPar%Data%WVM_Params%Mie_Algorithm_Params%&
                      Copy_MieCoreAlgParams_to_IntRef) then
          ! copy the measurement MieCore algoritmh parameters over
          ! to the internal reference MieCore algorithm parameters
          ! this is needed for now, since the L1BP does not yet fill
          ! this intref values with proper values
          mcpars_rp = mcpars
       else
          ! copy settings as defined in the L1B product file
          ! to define the MieCore parameters for the int.ref. pulses
          mcpars_rp%SNR_threshold               = &
               L1B%MieCorePars_ADS%SNR_threshold_r_p
          mcpars_rp%start_FWHM                  = &
               L1B%MieCorePars_ADS%start_FWHM_r_p
          mcpars_rp%residual_error_threshold    = &
               L1B%MieCorePars_ADS%residual_error_threshold_r_p
          mcpars_rp%max_iterations_Lorentz_fit  = &
               L1B%MieCorePars_ADS%max_iterations_Lorentz_fit_r_p
          mcpars_rp%FWHM_upper_threshold        = &
               L1B%MieCorePars_ADS%FWHM_upper_threshold_r_p
          mcpars_rp%FWHM_lower_threshold        = &
               L1B%MieCorePars_ADS%FWHM_lower_threshold_r_p
          mcpars_rp%peak_height_upper_threshold = &
               L1B%MieCorePars_ADS%peak_height_upper_threshold_r_p
          mcpars_rp%peak_height_lower_threshold = &
               L1B%MieCorePars_ADS%peak_height_lower_threshold_r_p
          mcpars_rp%peak_location_threshold     = &
               L1B%MieCorePars_ADS%peak_location_threshold_r_p
          mcpars_rp%nonlinear_opt_threshold     = &
               L1B%MieCorePars_ADS%nonlinear_opt_threshold_r_p
          mcpars_rp%max_iterations_nonlin_opt   = &
               L1B%MieCorePars_ADS%max_iterations_nonlin_opt_r_p
          mcpars_rp%num_spectral_sub_samples    = &
               L1B%MieCorePars_ADS%num_spectral_sub_samples_r_p
       end if
    end if

  end subroutine Copy_L1B_Calib_to_WorkingData
  !  #]

  subroutine Copy_MRC_to_WorkingData(MRC, L2B_AuxPar, WorkingData, error_flag)
    !  #[ copy MRC data to workingdata
    TYPE(AUX_MRC_DataType), pointer       :: MRC         ! input
    TYPE(L2B_AuxPar_Type),  intent(in)    :: L2B_AuxPar  ! input
    TYPE(WorkingDataType),  intent(inout) :: WorkingData ! input/output
    integer,                intent(out)   :: error_flag  ! output

    ! local variables
    integer         :: interp_type, extrap_type
    integer         :: status, ifreq
    real(FAdoxy), dimension(num_freq) :: Meas_Resp
    real(FAdoxy), dimension(num_freq) :: Meas_Err_Mie_Response
    real(FAdoxy), dimension(num_freq) :: Ref_Pulse_Resp
    real(FAdoxy), dimension(num_freq) :: Ref_Pulse_Err_Mie_Resp
    
    ! delete the data that was copied from the L1B product file
    if (associated(WorkingData%L1B_File_Level_Data%&
                               mie_meas_nonlin_correct_data)) then
       call delete_profile(WorkingData%L1B_File_Level_Data%&
                                       mie_meas_nonlin_correct_data, &
                           error_flag)
       deallocate(WorkingData%L1B_File_Level_Data%&
                              mie_meas_nonlin_correct_data)
       nullify(WorkingData%L1B_File_Level_Data%&
                           mie_meas_nonlin_correct_data)
    end if

    if (associated(WorkingData%L1B_File_Level_Data%&
                               mie_intref_nonlin_correct_data)) then
       call delete_profile(WorkingData%L1B_File_Level_Data%&
                                       mie_intref_nonlin_correct_data, &
                           error_flag)
       deallocate(WorkingData%L1B_File_Level_Data%&
                              mie_intref_nonlin_correct_data)
       nullify(WorkingData%L1B_File_Level_Data%&
                           mie_intref_nonlin_correct_data)

    end if
    
    allocate(WorkingData%L1B_File_Level_Data%mie_meas_nonlin_correct_data,&
             WorkingData%L1B_File_Level_Data%mie_intref_nonlin_correct_data,&
             STAT=status)
    if (status .ne. 0) then
       call logmsg(log_error,"Allocation failure in subroutine "//&
                   "Copy_MRC_to_WorkingData")
       error_flag = error_allocate
       return
    end if

    ! Note that the naming convention in the interpolate module still
    ! uses the name "profile" but this routine is in fact more generic 
    ! and can be used for any 2D function described by discrete points
    ! We could rename it to something like interpolate_data or
    ! something similar.

    interp_type = interp_type_linear

    if ( L2B_AuxPar%Data%WVM_Params%&
         Mie_Algorithm_Params%Extrapolate_Mie_CalibrationData) then
       extrap_type = extrap_type_linear
    else
       extrap_type = extrap_type_none
    end if

    Meas_Err_Mie_Response(:) = missing_indicator_FAdoxy
    
    Meas_Resp              = MRC%AUX_MRC_DS%Frequency_Step_Result(:)%&
                                            Measurement_Response
    do ifreq=1,num_freq
       if (MRC%AUX_MRC_DS%Frequency_Step_Result(ifreq)%&
               Measurement_Response_Valid .and. &
           MRC%AUX_MRC_DS%Frequency_Step_Result(ifreq)%&
               Frequency_Valid) then
          Meas_Err_Mie_Response(ifreq) = &
               MRC%AUX_MRC_DS%Frequency_Step_Result(ifreq)%&
               Measurement_Error_Mie_Response
       end if
    end do

    Ref_Pulse_Resp         = MRC%AUX_MRC_DS%Frequency_Step_Result(:)%&
                                            Reference_Pulse_Response

    do ifreq=1,num_freq
       if (MRC%AUX_MRC_DS%Frequency_Step_Result(ifreq)%&
               Reference_Pulse_Response_Valid .and. &
           MRC%AUX_MRC_DS%Frequency_Step_Result(ifreq)%&
               Frequency_Valid) then
          Ref_Pulse_Err_Mie_Resp = &
               MRC%AUX_MRC_DS%Frequency_Step_Result(ifreq)%&
               Reference_Pulse_Error_Mie_Resp
       end if
    end do
    
    ! Note that Meas_Err_Mie_Resp is the difference of raw response from the
    ! straight-line fit
    call init_profile( &
         WorkingData%L1B_File_Level_Data%mie_meas_nonlin_correct_data, &
         Meas_Resp, & ! raw_response
         Meas_Err_Mie_Response,& ! correction
         size=size(Meas_Resp), &
         name="meas_correction_data", &
         error_flag=error_flag,&
         SkipMissingData         = .true., &
         interpolation_type      = interp_type,&
         extrapolation_type_up   = extrap_type, &
         extrapolation_type_down = extrap_type)
    if (error_flag .ne. no_error) return

     call init_profile( &
         WorkingData%L1B_File_Level_Data%mie_intref_nonlin_correct_data, &
         Ref_Pulse_Resp, & ! raw_response
         Ref_Pulse_Err_Mie_Resp,& ! corr.
         size=size(Ref_Pulse_Resp), &
         name="intref_correction_data", &
         error_flag=error_flag,&
         SkipMissingData         = .true., &
         interpolation_type      = interp_type,&
         extrapolation_type_up   = extrap_type, &
         extrapolation_type_down = extrap_type)
    if (error_flag .ne. no_error) return

    ! copy the sensitivities
    ! and convert response slope from units PixelIndex/GHz
    ! to PixelIndex/Hz.
    WorkingData%L1B_File_Level_Data%Ref_Pulse_Mean_Sensitivity = &
         MRC%AUX_MRC_DS%Ref_Pulse_Response_Calibration%&
         Ref_Pulse_Mean_Sensitivity * 1.e-9_FAdoxy

     WorkingData%L1B_File_Level_Data%Meas_Mean_Sensitivity = &
          MRC%AUX_MRC_DS%Meas_Response_Calibration%&
          Measurement_Mean_Sensitivity * 1.e-9_FAdoxy
    
  end subroutine Copy_MRC_to_WorkingData
    !  #]
  
  subroutine Format_and_Copy_WD_to_L2B_Outp(WorkingData,L2B,error_flag)
    !  #[ a routine to copy all relevant L2B results to the L2B structure
    TYPE(WorkingDataType),  intent(in)    :: WorkingData   ! input 
    TYPE(L2BC_BRc_DataType),intent(inout) :: L2B           ! to be filled
    integer,                intent(out)   :: error_flag    ! output

    ! local variables
    TYPE(Meas_Map_type), pointer :: MieMap, RaylMap
    TYPE(WD_RayleighWindResultType), pointer :: WD_RayleighWindResult
    TYPE(WD_RayleighProfileType),    pointer :: WD_RayleighProfile
    TYPE(WD_MieWindResultType),      pointer :: WD_MieWindResult
    TYPE(WD_MieProfileType),         pointer :: WD_MieProfile

    TYPE(L2B_MieWindResult_type),      pointer :: L2B_Mie_WindResult
    TYPE(L2B_RayleighWindResult_type), pointer :: L2B_Rayleigh_WindResult
    TYPE(WindResult_Geolocation_type), pointer :: L2B_Mie_Geoloc
    TYPE(WindResult_Geolocation_type), pointer :: L2B_Rayleigh_Geoloc
    TYPE(Mie_Wind_QC_Type),            pointer :: L2B_Mie_Wind_QC
    TYPE(Rayleigh_Wind_QC_type),       pointer :: L2B_Rayleigh_Wind_QC
    TYPE(L2B_Wind_Profile_MDS_type),   pointer :: L2B_Mie_Profile_MDS
    TYPE(L2B_Wind_Profile_MDS_type),   pointer :: L2B_Rayleigh_Profile_MDS

    type(DateTimeType) :: avg_datetime, max_datetime, min_datetime, ref_datetime
    real(FAdoxy) :: avg_datetime_diff, sum_datetime_diffs, timediff
    integer :: mie_group_nr, rayl_group_nr
    integer :: amd_file_nr
    integer(IntAul) :: wind_profile_id, wind_result_id
    real(FAdoxy) :: min_lat, max_lat, sum_lat
    real(FAdoxy) :: min_lon, max_lon, sum_lon
    integer :: m,r,m1,m2

    error_flag = no_error

    ! allocation of the L2B winds and profiles arrays
    ! is done just before entering this subroutine

    ! loop over all Mie groups
    miegrouploop: do mie_group_nr=1, WorkingData%nr_of_Mie_groups

       ! store the Mie grouping results
       !  #[ fill: Mie_Grouping_ADS
       m1 = WorkingData%Mie_Group_Results(mie_group_nr)%first_Meas
       m2 = WorkingData%Mie_Group_Results(mie_group_nr)%last_Meas

       call do_range_check( &
            WorkingData%Mie_Group_Results(mie_group_nr)%group_result_id, &
            'group_result_id', 'IntAus', error_flag)
       if (error_flag .ne. no_error) goto 999 ! report the error and exit
       
       L2B%Mie_Grouping_ADS(mie_group_nr)%grouping_result_id = &
            int(WorkingData%Mie_Group_Results(mie_group_nr)%&
                            group_result_id, IntAus)

       L2B%Mie_Grouping_ADS(mie_group_nr)%Start_of_Obs_DateTime = &
            WorkingData%Meas_Level_Data(m1)%meas_centroid_datetime

       ! convert these overal meas. indices to local L1B ones
       call do_range_check( &
            WorkingData%Meas_Level_Data(m1)%Which_L1B_BRC, &
            'Which_L1B_BRC', 'IntAus', error_flag)
       if (error_flag .ne. no_error) goto 999 ! report the error and exit
       
       L2B%Mie_Grouping_ADS(mie_group_nr)%which_L1B_BRC1 = &
            int(WorkingData%Meas_Level_Data(m1)%&
                            Which_L1B_BRC, IntAus)

       call do_range_check( &
            WorkingData%Meas_Level_Data(m1)%Which_L1B_Meas_within_this_BRC, &
            'Which_L1B_Meas_within_this_BRC', 'IntAus', error_flag)
       if (error_flag .ne. no_error) goto 999 ! report the error and exit
       
       L2B%Mie_Grouping_ADS(mie_group_nr)%which_L1B_meas_within_this_BRC1 = &
            int(WorkingData%Meas_Level_Data(m1)%&
                            Which_L1B_Meas_within_this_BRC, IntAus)

       call do_range_check( &
            WorkingData%Meas_Level_Data(m2)%Which_L1B_BRC, &
            'Which_L1B_BRC', 'IntAus', error_flag)
       if (error_flag .ne. no_error) goto 999 ! report the error and exit
       
       L2B%Mie_Grouping_ADS(mie_group_nr)%which_L1B_BRC2 = &
            int(WorkingData%Meas_Level_Data(m2)%&
                            Which_L1B_BRC, IntAus)

       call do_range_check( &
            WorkingData%Meas_Level_Data(m2)%Which_L1B_Meas_within_this_BRC, &
            'Which_L1B_Meas_within_this_BRC', 'IntAus', error_flag)
       if (error_flag .ne. no_error) goto 999 ! report the error and exit

       L2B%Mie_Grouping_ADS(mie_group_nr)%which_L1B_meas_within_this_BRC2 = &
            int(WorkingData%Meas_Level_Data(m2)%&
                            Which_L1B_Meas_within_this_BRC, IntAus)

       call do_range_check( &
            WorkingData%Mie_Group_Results(mie_group_nr)%&
            reason_to_end_this_group, &
            'reason_to_end_this_group', 'IntAuc', error_flag)
       if (error_flag .ne. no_error) goto 999 ! report the error and exit
            
       L2B%Mie_Grouping_ADS(mie_group_nr)%reason_to_end_this_group = &
            int(WorkingData%Mie_Group_Results(mie_group_nr)%&
                            reason_to_end_this_group, IntAuc)

       call do_range_check( &
            WorkingData%Mie_Group_Results(mie_group_nr)%&
            rangebin_causing_group_to_end, &
            'rangebin_causing_group_to_end', 'IntAuc', error_flag)
       if (error_flag .ne. no_error) goto 999 ! report the error and exit
       
       L2B%Mie_Grouping_ADS(mie_group_nr)%rangebin_causing_group_to_end = &
            int(WorkingData%Mie_Group_Results(mie_group_nr)%&
                            rangebin_causing_group_to_end, IntAuc)
       !  #]

       ! loop over all Mie winds within this group
       WD_MieWindResult => &
            WorkingData%Mie_Group_Results(mie_group_nr)%first_wind_result
       miewindloop: do while (associated(WD_MieWindResult))
          wind_result_id = WD_MieWindResult%wind_result_id
          
          !  #[ fill: Mie_Geoloc_ADS

          ! create a pointer for sake of shorter notation
          L2B_Mie_Geoloc => L2B%Mie_Geoloc_ADS(wind_result_id)%&
                                 WindResult_Geolocation

          L2B_Mie_Geoloc%Altitude_Bottom  = & ! [m] above geoid
               FAdoxy_to_IntAl(WD_MieWindResult%alt_bottom_from_geoid)
          L2B_Mie_Geoloc%Altitude_VCOG    = & ! [m] above geoid
               FAdoxy_to_IntAl(WD_MieWindResult%alt_vcog_from_geoid)
          L2B_Mie_Geoloc%Altitude_Top     = & ! [m] above geoid
               FAdoxy_to_IntAl(WD_MieWindResult%alt_top_from_geoid)
          
          L2B_Mie_Geoloc%SatRange_Bottom  = & ! [m] satellite-to-rangebin
               FAdoxy_to_IntAul(WD_MieWindResult%satrange_bottom)
          L2B_Mie_Geoloc%SatRange_VCOG    = & ! [m] satellite-to-rangebin
               FAdoxy_to_IntAul(WD_MieWindResult%satrange_vcog)
          L2B_Mie_Geoloc%SatRange_Top     = & ! [m] satellite-to-rangebin
               FAdoxy_to_IntAul(WD_MieWindResult%satrange_top)

          L2B_Mie_Geoloc%Latitude_Start   = & ! [10^-6 degrees]
               FAdoxy_to_IntAl(WD_MieWindResult%lat_start, &
               scale=1.e6_r8_)
          L2B_Mie_Geoloc%Latitude_COG     = & ! [10^-6 degrees]
               FAdoxy_to_IntAl(WD_MieWindResult%lat_cog, &
               scale=1.e6_r8_)
          L2B_Mie_Geoloc%Latitude_Stop    = & ! [10^-6 degrees]
               FAdoxy_to_IntAl(WD_MieWindResult%lat_stop, &
               scale=1.e6_r8_)

          L2B_Mie_Geoloc%Longitude_Start  = & ! [10^-6 degrees]
               FAdoxy_to_IntAl(WD_MieWindResult%lon_start, &
               scale=1.e6_r8_)
          L2B_Mie_Geoloc%Longitude_COG    = & ! [10^-6 degrees]
               FAdoxy_to_IntAl(WD_MieWindResult%lon_cog, &
               scale=1.e6_r8_)
          L2B_Mie_Geoloc%Longitude_Stop   = & ! [10^-6 degrees]
               FAdoxy_to_IntAl(WD_MieWindResult%lon_stop, &
               scale=1.e6_r8_)

          L2B_Mie_Geoloc%DateTime_Start = WD_MieWindResult%datetime_start
          L2B_Mie_Geoloc%DateTime_COG   = WD_MieWindResult%datetime_cog
          L2B_Mie_Geoloc%DateTime_Stop  = WD_MieWindResult%datetime_stop

          L2B_Mie_Geoloc%LOS_Azimuth    = WD_MieWindResult%AziAngle

          if (missing_real(WD_MieWindResult%IncAngle_Bottom)) then
             L2B_Mie_Geoloc%LOS_Elevation_Bottom = missing_indicator_FAdoxy
          else
             L2B_Mie_Geoloc%LOS_Elevation_Bottom    = &
                  90._FAdoxy - WD_MieWindResult%IncAngle_Bottom
          end if
          if (missing_real(WD_MieWindResult%IncAngle_VCOG)) then
             L2B_Mie_Geoloc%LOS_Elevation_VCOG = missing_indicator_FAdoxy
          else
             L2B_Mie_Geoloc%LOS_Elevation_VCOG    = &
                  90._FAdoxy - WD_MieWindResult%IncAngle_VCOG
          end if
          if (missing_real(WD_MieWindResult%IncAngle_Top)) then
             L2B_Mie_Geoloc%LOS_Elevation_Top = missing_indicator_FAdoxy
          else
             L2B_Mie_Geoloc%LOS_Elevation_Top    = &
                  90._FAdoxy - WD_MieWindResult%IncAngle_Top
          end if

          L2B_Mie_Geoloc%LOS_Sat_Velocity = WD_MieWindResult%LOS_Sat_Velocity

          ! convert from [degN] to [10-6degN]
          L2B_Mie_Geoloc%Lat_of_DEM_Intersection = &
               FAdoxy_to_IntAl(WD_MieWindResult%&
                               lat_of_DEM_intersection, &
                               1.e6_FAdoxy) ! [IntAl, 10^-6 degN]
          ! convert from [degE] to [10-6degE]
          L2B_Mie_Geoloc%Lon_of_DEM_Intersection = &
               FAdoxy_to_IntAl(WD_MieWindResult%&
                               lon_of_DEM_intersection, &
                               1.e6_FAdoxy) ! [IntAl, 10^-6 degE]
          ! no scaling
          L2B_Mie_Geoloc%Alt_of_DEM_Intersection = &
               FAdoxy_to_IntAl(WD_MieWindResult%&
                               alt_of_DEM_intersect_from_geoid)
          ! [IntAl, m]
          L2B_Mie_Geoloc%WGS84_to_Geoid_Altitude = &
               FAdoxy_to_IntAl(WD_MieWindResult%&
                               Geoid_Separation) ! [IntAl, m]

          ! no longer needed since wind_result_id is IntAul now in WorkingData
          !call do_range_check(WD_MieWindResult%wind_result_id, &
          !                    'wind_result_id', 'IntAul', error_flag)
          !if (error_flag .ne. no_error) goto 999 ! report the error and exit
          L2B%Mie_Geoloc_ADS(wind_result_id)%wind_result_id = &
               !int(WD_MieWindResult%wind_result_id, IntAul)
               WD_MieWindResult%wind_result_id

          L2B%Mie_Geoloc_ADS(wind_result_id)%Start_of_Obs_DateTime = &
               WD_MieWindResult%datetime_start

          !  #] done with filling Mie geolocation
          !  #[ fill: Mie_Wind_PCD_ADS

          ! create a pointer for sake of shorter notation
          L2B_Mie_Wind_QC => L2B%Mie_Wind_PCD_ADS(wind_result_id)%Mie_Wind_QC

          L2B_Mie_Wind_QC%Hlos_Error_Estimate = &
               WD_MieWindResult%hlos_error ! [m/s]
          
          ! DON'T KNOW YET HOW TO FILL THIS ONE! Maybe it should be removed?
          !L2B_Mie_Wind_QC%Reliability_Number = ??

          L2B_Mie_Wind_QC%flags1 = WD_MieWindResult%flags1
          L2B_Mie_Wind_QC%flags2 = WD_MieWindResult%flags2
          L2B_Mie_Wind_QC%flags3 = WD_MieWindResult%flags3
          
          L2B_Mie_Wind_QC%IntRef_Fitting_Amplitude = &
               WD_MieWindResult%RefPulse_Fitting_Amplitude
          L2B_Mie_Wind_QC%IntRef_Fitting_Residual = &
               WD_MieWindResult%RefPulse_Fitting_Residual
          L2B_Mie_Wind_QC%IntRef_Fitting_Offset = &
               WD_MieWindResult%RefPulse_Fitting_Offset
          L2B_Mie_Wind_QC%IntRef_Fitting_FWHM = &
               WD_MieWindResult%RefPulse_Fitting_FWHM
          L2B_Mie_Wind_QC%Fitting_Amplitude = &
               WD_MieWindResult%Fitting_Amplitude
          L2B_Mie_Wind_QC%Fitting_Residual = &
               WD_MieWindResult%Fitting_Residual
          L2B_Mie_Wind_QC%Fitting_Offset = &
               WD_MieWindResult%Fitting_Offset
          L2B_Mie_Wind_QC%Fitting_FWHM = &
               WD_MieWindResult%Fitting_FWHM
          
          L2B_Mie_Wind_QC%Mie_SNR = WD_MieWindResult%SNR
          L2B_Mie_Wind_QC%Extinction = WD_MieWindResult%Extinction
          L2B_Mie_Wind_QC%Scattering_Ratio = &
               WD_MieWindResult%Scattering_Ratio
          
          ! DON'T KNOW YET HOW TO FILL THIS ONE! Maybe it should be removed?
          ! Is this different from SNR?
          !L2B_Mie_Wind_QC%Variability_Measure
          
          ! this one is not yet calculated and has not yet been added
          ! to the workingdata.
          ! TODO: check if we really want to calculate and report this.
          !L2B_Mie_Wind_QC%Mie_Background_High = ...

          ! no longer needed since wind_result_id is IntAul now in WorkingData
          !call do_range_check(WD_MieWindResult%wind_result_id, &
          !                    'wind_result_id', 'IntAul', error_flag)
          !if (error_flag .ne. no_error) goto 999 ! report the error and exit
          L2B%Mie_Wind_PCD_ADS(wind_result_id)%wind_result_id = &
               !int(WD_MieWindResult%wind_result_id, IntAul)
               WD_MieWindResult%wind_result_id
          
          L2B%Mie_Wind_PCD_ADS(wind_result_id)%Start_of_Obs_DateTime = &
               WD_MieWindResult%datetime_start
          !  #]
          !  #[ fill: Mie_Wind_MDS
          ! create a pointer for sake of shorter notation
          L2B_Mie_WindResult => L2B%Mie_Wind_MDS(wind_result_id)%WindResult

          call do_range_check(WD_MieWindResult%which_range_bin, &
                              'which_range_bin', 'IntAuc', error_flag)
          if (error_flag .ne. no_error) goto 999 ! report the error and exit
          
          L2B_Mie_WindResult%which_range_bin  = &
               int(WD_MieWindResult%which_range_bin, IntAuc)

          call do_range_check(WD_MieWindResult%observation_type, &
                              'observation_type', 'IntAuc', error_flag)
          if (error_flag .ne. no_error) goto 999 ! report the error and exit
          
          L2B_Mie_WindResult%observation_type = &
               int(WD_MieWindResult%observation_type, IntAuc)
          L2B_Mie_WindResult%Validity_Flag    = &
               WD_MieWindResult%Validity_Flag

          ! use FAdoxy_to_IntAs, FAdoxy_to_IntAus etc. since these 
          ! take missing into account, and do a proper rangecheck.

          ! convert from [m/s] to [cm/s] and convert to IntAs type
          L2B_Mie_WindResult%Mie_Wind_Velocity = &
               FAdoxy_to_IntAs(WD_MieWindResult%hlos_cog,&
               scale=100._FAdoxy)

          ! convert from [km] to [m] and convert to IntAul type
          L2B_Mie_WindResult%Integration_Length = &
               FAdoxy_to_IntAul(WD_MieWindResult%Integration_Length,&
               scale=1000._FAdoxy)

          ! already has IntAus type, so no type casting needed
          L2B_Mie_WindResult%N_Meas_in_class = &
               WD_MieWindResult%N_Meas_in_class

          ! no longer needed since wind_result_id is IntAul now in WorkingData
          !call do_range_check(WD_MieWindResult%wind_result_id, &
          !                    'wind_result_id', 'IntAul', error_flag)
          !if (error_flag .ne. no_error) goto 999 ! report the error and exit
          L2B%Mie_Wind_MDS(wind_result_id)%wind_result_id = &
               !int(WD_MieWindResult%wind_result_id, IntAul)
               WD_MieWindResult%wind_result_id
          
          L2B%Mie_Wind_MDS(wind_result_id)%Start_of_Obs_DateTime = &
               WD_MieWindResult%datetime_start
          !  #]

          ! step to the next Mie wind result in this group
          WD_MieWindResult => WD_MieWindResult%next_wind_result
       end do miewindloop

       ! loop over all Mie profiles within this group
       WD_MieProfile => &
            WorkingData%Mie_Group_Results(mie_group_nr)%first_profile
       mieprofileloop: do while (associated(WD_MieProfile))
          wind_profile_id = WD_MieProfile%profile_id

          !  #[ fill: Mie_Wind_Profile_MDS

          ! create a pointer for sake of shorter notation
          L2B_Mie_Profile_MDS => L2B%Mie_Wind_Profile_MDS(wind_profile_id)
          
          ! init
          L2B_Mie_Profile_MDS%L2B_Wind_Profile%Channel = Mie_Channel
          L2B_Mie_Profile_MDS%L2B_Wind_Profile%Obs_Type = Obs_Type_undefined
          min_lat = -999._FAdoxy
          max_lat =  999._FAdoxy
          sum_lat =    0._FAdoxy
          min_lon = -999._FAdoxy
          max_lon =  999._FAdoxy
          sum_lon =    0._FAdoxy
          call InitDateTime(min_datetime)
          call InitDateTime(max_datetime)
          call InitDateTime(ref_datetime)
          call InitDateTime(avg_datetime)
          sum_datetime_diffs = 0._FAdoxy
          avg_datetime_diff  = 0._FAdoxy

          do r=1,N_range_gates
             WD_MieWindResult => WD_MieProfile%wrp(r)%wind_result
             
             if (associated(WD_MieWindResult)) then
                if ( L2B_Mie_Profile_MDS%L2B_Wind_Profile%Obs_Type .eq. &
                     Obs_Type_undefined) &
                     L2B_Mie_Profile_MDS%L2B_Wind_Profile%Obs_Type = &
                     int(WD_MieWindResult%observation_type, IntAuc)

                if (WD_MieWindResult%lat_start .lt. min_lat) &
                     min_lat = WD_MieWindResult%lat_start
                if (WD_MieWindResult%lat_stop .gt. max_lat) &
                     max_lat = WD_MieWindResult%lat_stop
                sum_lat = sum_lat + WD_MieWindResult%lat_cog

                ! note: this code does not take the date-boundary into account
                ! TODO: if this would become important, reconsider
                ! this implementation (i.e. change it to a vector average
                ! or something similar, as is done in our module
                ! support/latlon_handling_simple.F90 in subroutine
                ! get_midpoint_vector
                if (WD_MieWindResult%lon_start .lt. min_lon) &
                     min_lon = WD_MieWindResult%lon_start
                if (WD_MieWindResult%lon_stop .lt. max_lon) &
                     max_lon = WD_MieWindResult%lon_stop
                sum_lon = sum_lon + WD_MieWindResult%lon_cog

                if (DateTimeMissing(min_datetime)) then
                   min_datetime = WD_MieWindResult%datetime_start
                else
                   if (DateTime_1_after_or_eq_2(&
                        min_datetime, WD_MieWindResult%datetime_start)) then
                      min_datetime = WD_MieWindResult%datetime_start
                   end if
                end if

                if (DateTimeMissing(max_datetime)) then
                   max_datetime = WD_MieWindResult%datetime_stop
                else
                   if (DateTime_1_after_or_eq_2(&
                        WD_MieWindResult%datetime_stop, max_datetime)) then
                      max_datetime = WD_MieWindResult%datetime_stop
                   end if
                end if

                ! no longer needed since wind_result_id is IntAul now
                !call do_range_check(WD_MieWindResult%wind_result_id, &
                !              'wind_result_id', 'IntAul', error_flag)
                !if (error_flag .ne. no_error) goto 999 ! report the error/exit
                L2B_Mie_Profile_MDS%L2B_Wind_Profile%&
                     wind_result_id_number(r) = &
                     !int(WD_MieWindResult%wind_result_id,IntAul)
                     WD_MieWindResult%wind_result_id
             end if
          end do

          L2B_Mie_Profile_MDS%Profile_lat_start   = &
               FAdoxy_to_IntAl(min_lat, &
               scale=1.e6_r8_) ! [10^-6 degN]
          L2B_Mie_Profile_MDS%Profile_lat_average = &
               FAdoxy_to_IntAl(sum_lat/WD_MieProfile%num_winds_in_profile, &
               scale=1.e6_r8_) ! [10^-6 degN]
          L2B_Mie_Profile_MDS%Profile_lat_stop    = &
               FAdoxy_to_IntAl(max_lat, &
               scale=1.e6_r8_) ! [10^-6 degN]
          L2B_Mie_Profile_MDS%Profile_lon_start   = &
               FAdoxy_to_IntAl(min_lon, &
               scale=1.e6_r8_) ! [10^-6 degE]
          L2B_Mie_Profile_MDS%Profile_lon_average = &
               FAdoxy_to_IntAl(sum_lon/WD_MieProfile%num_winds_in_profile, &
               scale=1.e6_r8_) ! [10^-6 degE]
          L2B_Mie_Profile_MDS%Profile_lon_stop    = &
               FAdoxy_to_IntAl(max_lon, &
               scale=1.e6_r8_) ! [10^-6 degE]

          L2B_Mie_Profile_MDS%Profile_DateTime_Start = min_datetime
          L2B_Mie_Profile_MDS%Profile_DateTime_Stop  = max_datetime

          ! loop again to retrieve the average datetime
          ref_datetime = min_datetime
          do r=1,N_range_gates
             WD_MieWindResult => WD_MieProfile%wrp(r)%wind_result
             if (associated(WD_MieWindResult)) then

                if (DateTimeMissing(WD_MieWindResult%datetime_stop)) then
                   call logmsg(log_error,&
                        "ERROR in Format_and_Copy_WD_to_L2B_Outp: "//&
                        "missing WD_MieWindResult%datetime_stop "//&
                        "detected! This should never happen!")
                   error_flag = error_programming
                   return
                end if
                timediff = get_time_difference(ref_datetime,&
                                            WD_MieWindResult%datetime_stop)
                sum_datetime_diffs = sum_datetime_diffs + timediff
             end if
          end do

          avg_datetime_diff = sum_datetime_diffs/&
                                 WD_MieProfile%num_winds_in_profile

          avg_datetime = ref_datetime
          call IncrementDateTime(avg_datetime, avg_datetime_diff)

          L2B_Mie_Profile_MDS%Profile_DateTime_Average = avg_datetime

          call do_range_check(WD_MieProfile%num_winds_in_profile, &
                              'num_winds_in_profile', 'IntAuc', error_flag)
          if (error_flag .ne. no_error) goto 999 ! report the error/exit
          
          L2B_Mie_Profile_MDS%L2B_Wind_Profile%num_winds_in_profile = &
               int(WD_MieProfile%num_winds_in_profile, IntAuc)

          ! no longer needed since profile_id is IntAul now in WorkingData
          !call do_range_check(WD_MieProfile%profile_id, &
          !                    'profile_id', 'IntAul', error_flag)
          !if (error_flag .ne. no_error) goto 999 ! report the error/exit
          L2B_Mie_Profile_MDS%L2B_Wind_Profile%profile_id_number = &
               !int(WD_MieProfile%profile_id, IntAul)
               WD_MieProfile%profile_id

          L2B_Mie_Profile_MDS%Start_of_Obs_DateTime = &
               min_datetime
          
          !  #]

          ! step to the next Mie Profile in this group
          WD_MieProfile => WD_MieProfile%next_profile
       end do mieprofileloop
    end do miegrouploop

    raylgrouploop: do rayl_group_nr=1, WorkingData%nr_of_Rayleigh_groups

       ! store the Rayleigh grouping results
       !  #[ fill: Rayleigh_Grouping_ADS
       m1 = WorkingData%Rayleigh_Group_Results(rayl_group_nr)%first_Meas
       m2 = WorkingData%Rayleigh_Group_Results(rayl_group_nr)%last_Meas

       call do_range_check( &
            WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
            group_result_id, &
            'group_result_id', 'IntAus', error_flag)
       if (error_flag .ne. no_error) goto 999 ! report the error/exit
       
       L2B%Rayleigh_Grouping_ADS(rayl_group_nr)%grouping_result_id = &
            int(WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                            group_result_id, IntAus)

       L2B%Rayleigh_Grouping_ADS(rayl_group_nr)%Start_of_Obs_DateTime = &
            WorkingData%Meas_Level_Data(m1)%meas_centroid_datetime

       ! convert these overal meas. indices to local L1B ones

       call do_range_check( &
            WorkingData%Meas_Level_Data(m1)%Which_L1B_BRC, &
            'Which_L1B_BRC', 'IntAus', error_flag)
       if (error_flag .ne. no_error) goto 999 ! report the error/exit
     
       L2B%Rayleigh_Grouping_ADS(rayl_group_nr)%which_L1B_BRC1 = &
            int(WorkingData%Meas_Level_Data(m1)%&
                            Which_L1B_BRC, IntAus)

       call do_range_check( &
            WorkingData%Meas_Level_Data(m1)%&
            Which_L1B_Meas_within_this_BRC, &
            'Which_L1B_Meas_within_this_BRC', 'IntAus', error_flag)
       if (error_flag .ne. no_error) goto 999 ! report the error/exit
       
       L2B%Rayleigh_Grouping_ADS(rayl_group_nr)%&
            which_L1B_meas_within_this_BRC1 = &
            int(WorkingData%Meas_Level_Data(m1)%&
                            Which_L1B_Meas_within_this_BRC, IntAus)

       call do_range_check( &
            WorkingData%Meas_Level_Data(m2)%&
            Which_L1B_BRC, &
            'Which_L1B__BRC', 'IntAus', error_flag)
       if (error_flag .ne. no_error) goto 999 ! report the error/exit

       L2B%Rayleigh_Grouping_ADS(rayl_group_nr)%which_L1B_BRC2 = &
            int(WorkingData%Meas_Level_Data(m2)%&
                            Which_L1B_BRC, IntAus)

       call do_range_check( &
            WorkingData%Meas_Level_Data(m2)%&
            Which_L1B_Meas_within_this_BRC, &
            'Which_L1B_Meas_within_this_BRC', 'IntAus', error_flag)
       if (error_flag .ne. no_error) goto 999 ! report the error/exit
       
       L2B%Rayleigh_Grouping_ADS(rayl_group_nr)%&
            which_L1B_meas_within_this_BRC2 = &
            int(WorkingData%Meas_Level_Data(m2)%&
                            Which_L1B_Meas_within_this_BRC, IntAus)

       call do_range_check( &
            WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
            reason_to_end_this_group, &
            'reason_to_end_this_group', 'IntAuc', error_flag)
       if (error_flag .ne. no_error) goto 999 ! report the error/exit
     
       L2B%Rayleigh_Grouping_ADS(rayl_group_nr)%reason_to_end_this_group = &
            int(WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                            reason_to_end_this_group, IntAuc)

       call do_range_check( &
            WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
            rangebin_causing_group_to_end, &
            'rangebin_causing_group_to_end', 'IntAuc', error_flag)
       if (error_flag .ne. no_error) goto 999 ! report the error/exit
       
       L2B%Rayleigh_Grouping_ADS(rayl_group_nr)%&
            rangebin_causing_group_to_end = &
            int(WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                            rangebin_causing_group_to_end, IntAuc)
       !  #]

       ! loop over all Rayleigh winds within this group
       WD_RayleighWindResult => &
            WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
               first_wind_result
       raylwindloop: do while (associated(WD_RayleighWindResult))
          wind_result_id = WD_RayleighWindResult%wind_result_id
          !  #[ fill: Rayleigh_Geoloc_ADS

          ! create a pointer for sake of shorter notation
          L2B_Rayleigh_Geoloc => L2B%Rayleigh_Geoloc_ADS(wind_result_id)%&
                                     WindResult_Geolocation

          L2B_Rayleigh_Geoloc%Altitude_Bottom  = & ! [m] above geoid
               FAdoxy_to_IntAl(WD_RayleighWindResult%alt_bottom_from_geoid)
          L2B_Rayleigh_Geoloc%Altitude_VCOG    = & ! [m] above geoid
               FAdoxy_to_IntAl(WD_RayleighWindResult%alt_vcog_from_geoid)
          L2B_Rayleigh_Geoloc%Altitude_Top     = & ! [m] above geoid
               FAdoxy_to_IntAl(WD_RayleighWindResult%alt_top_from_geoid)
          
          L2B_Rayleigh_Geoloc%SatRange_Bottom = &
               FAdoxy_to_IntAul(WD_RayleighWindResult%satrange_bottom)
          L2B_Rayleigh_Geoloc%SatRange_VCOG   = &
               FAdoxy_to_IntAul(WD_RayleighWindResult%satrange_vcog)
          L2B_Rayleigh_Geoloc%SatRange_Top    = &
               FAdoxy_to_IntAul(WD_RayleighWindResult%satrange_top)

          L2B_Rayleigh_Geoloc%Latitude_Start   = & ! [10^-6 degrees]
               FAdoxy_to_IntAl(WD_RayleighWindResult%lat_start, &
               scale=1.e6_r8_)
          L2B_Rayleigh_Geoloc%Latitude_COG     = & ! [10^-6 degrees]
               FAdoxy_to_IntAl(WD_RayleighWindResult%lat_cog, &
               scale=1.e6_r8_)
          L2B_Rayleigh_Geoloc%Latitude_Stop    = & ! [10^-6 degrees]
               FAdoxy_to_IntAl(WD_RayleighWindResult%lat_stop, &
               scale=1.e6_r8_)

          L2B_Rayleigh_Geoloc%Longitude_Start  = & ! [10^-6 degrees]
               FAdoxy_to_IntAl(WD_RayleighWindResult%lon_start, &
               scale=1.e6_r8_)
          L2B_Rayleigh_Geoloc%Longitude_COG    = & ! [10^-6 degrees]
               FAdoxy_to_IntAl(WD_RayleighWindResult%lon_cog, &
               scale=1.e6_r8_)
          L2B_Rayleigh_Geoloc%Longitude_Stop   = & ! [10^-6 degrees]
               FAdoxy_to_IntAl(WD_RayleighWindResult%lon_stop, &
               scale=1.e6_r8_)

          L2B_Rayleigh_Geoloc%DateTime_Start = &
               WD_RayleighWindResult%datetime_start
          L2B_Rayleigh_Geoloc%DateTime_COG   = &
               WD_RayleighWindResult%datetime_cog
          L2B_Rayleigh_Geoloc%DateTime_Stop  = &
               WD_RayleighWindResult%datetime_stop

          L2B_Rayleigh_Geoloc%LOS_Azimuth = WD_RayleighWindResult%AziAngle

          if (missing_real(WD_RayleighWindResult%IncAngle_Bottom)) then
             L2B_Rayleigh_Geoloc%LOS_Elevation_Bottom = missing_indicator_FAdoxy
          else
             L2B_Rayleigh_Geoloc%LOS_Elevation_Bottom = &
                  90._FAdoxy - WD_RayleighWindResult%IncAngle_Bottom
          end if
          if (missing_real(WD_RayleighWindResult%IncAngle_VCOG)) then
             L2B_Rayleigh_Geoloc%LOS_Elevation_VCOG = missing_indicator_FAdoxy
          else
             L2B_Rayleigh_Geoloc%LOS_Elevation_VCOG = &
                  90._FAdoxy - WD_RayleighWindResult%IncAngle_VCOG
          end if
          if (missing_real(WD_RayleighWindResult%IncAngle_Top)) then
             L2B_Rayleigh_Geoloc%LOS_Elevation_Top = missing_indicator_FAdoxy
          else
             L2B_Rayleigh_Geoloc%LOS_Elevation_Top = &
                  90._FAdoxy - WD_RayleighWindResult%IncAngle_Top
          end if

          L2B_Rayleigh_Geoloc%LOS_Sat_Velocity = &
               WD_RayleighWindResult%LOS_Sat_Velocity

          
          ! convert from [degN] to [10-6degN]
          L2B_Rayleigh_Geoloc%Lat_of_DEM_Intersection = &
               FAdoxy_to_IntAl(WD_RayleighWindResult%&
                               lat_of_DEM_intersection, &
                               1.e6_FAdoxy) ! [IntAl, 10^-6 degN]
          ! convert from [degE] to [10-6degE]
          L2B_Rayleigh_Geoloc%Lon_of_DEM_Intersection = &
               FAdoxy_to_IntAl(WD_RayleighWindResult%&
                               lon_of_DEM_intersection, &
                               1.e6_FAdoxy) ! [IntAl, 10^-6 degE]
          ! no scaling
          L2B_Rayleigh_Geoloc%Alt_of_DEM_Intersection = &
               FAdoxy_to_IntAl(WD_RayleighWindResult%&
                               alt_of_DEM_intersect_from_geoid)
          ! [IntAl, m]
          L2B_Rayleigh_Geoloc%WGS84_to_Geoid_Altitude = &
               FAdoxy_to_IntAl(WD_RayleighWindResult%&
                               Geoid_Separation) ! [IntAl, m]

          ! no longer needed since wind_result_id is IntAul now in WorkingData
          !call do_range_check(WD_RayleighWindResult%wind_result_id, &
          !                    'wind_result_id', 'IntAul', error_flag)
          !if (error_flag .ne. no_error) goto 999 ! report the error/exit
          L2B%Rayleigh_Geoloc_ADS(wind_result_id)%wind_result_id = &
               !int(WD_RayleighWindResult%wind_result_id, IntAul)
               WD_RayleighWindResult%wind_result_id

          L2B%Rayleigh_Geoloc_ADS(wind_result_id)%Start_of_Obs_DateTime = &
               WD_RayleighWindResult%datetime_start

          !  #]
          !  #[ fill: Rayleigh_Wind_PCD_ADS

          ! create a pointer for sake of shorter notation
          L2B_Rayleigh_Wind_QC => &
               L2B%Rayleigh_Wind_PCD_ADS(wind_result_id)%Rayleigh_Wind_QC

          L2B_Rayleigh_Wind_QC%Hlos_Error_Estimate = &
               WD_RayleighWindResult%hlos_error ! [m/s]
                
          L2B_Rayleigh_Wind_QC%flags1 = WD_RayleighWindResult%flags1
          L2B_Rayleigh_Wind_QC%flags2 = WD_RayleighWindResult%flags2
          L2B_Rayleigh_Wind_QC%flags3 = WD_RayleighWindResult%flags3

          ! extinction is not used for rayleigh processing, only for 
          ! classification on measurement level, so it does not belong here.
          ! TODO: remove these two items from l2b_rayleigh_mds.F90
          !L2B_Rayleigh_Wind_QC%Extinction ! = ???             ! [1/m]
          !L2B_Rayleigh_Wind_QC%Extinction_Method ! = ???      ! enum field

          ! DON'T KNOW YET HOW TO FILL THIS ONE! Maybe it should be removed?
          ! Is this different from SNR?
          !L2B_Rayleigh_Wind_QC%Variability_Measure ! = ???

          L2B_Rayleigh_Wind_QC%Scattering_Ratio = WD_RayleighWindResult%rho

          ! hardcoded since
          ! we only have one method for this one (average the meas. level
          ! scattering ratio values for the selected measurements)
          ! TODO: clean this inc ase we implement more methods.
          L2B_Rayleigh_Wind_QC%Scattering_Ratio_Method = &
               Scat_Ratio_Meth_UseAverage

          ! this one is not yet calculated and has not yet been added
          ! to the workingdata.
          ! TODO: check if we really want to calculate and report this.
          !L2B_Rayleigh_Wind_QC%Rayleigh_Background_High = ...

          ! no longer needed since wind_result_id is IntAul now in WorkingData
          !call do_range_check(WD_RayleighWindResult%wind_result_id, &
          !                    'wind_result_id', 'IntAul', error_flag)
          !if (error_flag .ne. no_error) goto 999 ! report the error/exit
          L2B%Rayleigh_Wind_PCD_ADS(wind_result_id)%wind_result_id = &
               !int(WD_RayleighWindResult%wind_result_id, IntAul)
               WD_RayleighWindResult%wind_result_id

          L2B%Rayleigh_Wind_PCD_ADS(wind_result_id)%Start_of_Obs_DateTime = &
               WD_RayleighWindResult%datetime_start

          !  #]
          !  #[ fill: Rayleigh_Wind_MDS
           ! create a pointer for sake of shorter notation
          L2B_Rayleigh_WindResult => &
               L2B%Rayleigh_Wind_MDS(wind_result_id)%WindResult

          call do_range_check(WD_RayleighWindResult%which_range_bin, &
                              'which_range_bin', 'IntAuc', error_flag)
          if (error_flag .ne. no_error) goto 999 ! report the error/exit
          
          L2B_Rayleigh_WindResult%which_range_bin  = &
               int(WD_RayleighWindResult%which_range_bin, IntAuc)

          call do_range_check(WD_RayleighWindResult%observation_type, &
                              'observation_type', 'IntAuc', error_flag)
          if (error_flag .ne. no_error) goto 999 ! report the error/exit
                    
          L2B_Rayleigh_WindResult%observation_type = &
               int(WD_RayleighWindResult%observation_type, IntAuc)

          L2B_Rayleigh_WindResult%Validity_Flag    = &
               WD_RayleighWindResult%Validity_Flag

          ! use FAdoxy_to_IntAs, FAdoxy_to_IntAus etc. since these 
          ! take missing into account, and do a proper rangecheck.

          ! convert from [m/s] to [cm/s] and convert to IntAs type
          L2B_Rayleigh_WindResult%Rayleigh_Wind_Velocity = &
               FAdoxy_to_IntAs(WD_RayleighWindResult%hlos_cog,&
               scale=100._FAdoxy)

          ! convert from [m/s/Pa] to [10-6m/s/Pa] and convert to IntAs type
          L2B_Rayleigh_WindResult%Rayleigh_Wind_to_Pressure = &
               FAdoxy_to_IntAs(WD_RayleighWindResult%dhlos_dp,&
               scale=1.e6_FAdoxy)

          ! convert from [m/s/K] to [cm/s/K] and convert to IntAs type
          L2B_Rayleigh_WindResult%Rayleigh_Wind_to_Temperature = &
               FAdoxy_to_IntAs(WD_RayleighWindResult%dhlos_dT,&
               scale=100._FAdoxy)

          ! convert from [m/s] to [cm/s] and convert to IntAs type
          L2B_Rayleigh_WindResult%Rayleigh_Wind_to_Backscat_Ratio = &
               FAdoxy_to_IntAs(WD_RayleighWindResult%dhlos_drho,&
               scale=100._FAdoxy)

          ! type is IntAul, unit [Pa], no scale
          L2B_Rayleigh_WindResult%Reference_Pressure = &
               FAdoxy_to_IntAul(WD_RayleighWindResult%p_ref)

          ! convert from [K] to [10-2K] and convert to IntAus type
          L2B_Rayleigh_WindResult%Reference_Temperature = &
               FAdoxy_to_IntAus(WD_RayleighWindResult%t_ref,&
               scale=100._FAdoxy)

          ! type is IntAul, scale is 10^-6
          L2B_Rayleigh_WindResult%Reference_Backscatter_Ratio     = &
               FAdoxy_to_IntAul(WD_RayleighWindResult%rho,&
               scale=1.e6_FAdoxy)

          ! convert from [km] to [m] and convert to IntAul type
          L2B_Rayleigh_WindResult%Integration_Length = &
               FAdoxy_to_IntAul(WD_RayleighWindResult%Integration_Length,&
          scale=1000._FAdoxy)

          ! already has IntAus type, so no type casting needed
          L2B_Rayleigh_WindResult%N_Meas_in_class = &
               WD_RayleighWindResult%N_Meas_in_class

          ! no longer needed since wind_result_id is IntAul now in WorkingData
          !call do_range_check(WD_RayleighWindResult%wind_result_id, &
          !                    'wind_result_id', 'IntAul', error_flag)
          !if (error_flag .ne. no_error) goto 999 ! report the error/exit
          L2B%Rayleigh_Wind_MDS(wind_result_id)%wind_result_id = &
               !int(WD_RayleighWindResult%wind_result_id, IntAul)
               WD_RayleighWindResult%wind_result_id
          
          L2B%Rayleigh_Wind_MDS(wind_result_id)%Start_of_Obs_DateTime = &
               WD_RayleighWindResult%datetime_start
          !  #]

          ! step to the next Rayleigh wind result in this group
          WD_RayleighWindResult => WD_RayleighWindResult%next_wind_result
       end do raylwindloop

       ! loop over all Rayleigh profiles within this group
       WD_RayleighProfile => &
            WorkingData%Rayleigh_Group_Results(rayl_group_nr)%first_profile
       raylprofilelooop: do while (associated(WD_RayleighProfile))
          wind_profile_id = WD_RayleighProfile%profile_id
          !  #[ fill: Rayleigh_Wind_Profile_MDS

          ! create a pointer for sake of shorter notation
          L2B_Rayleigh_Profile_MDS => &
               L2B%Rayleigh_Wind_Profile_MDS(wind_profile_id)

          ! init
          L2B_Rayleigh_Profile_MDS%L2B_Wind_Profile%Channel = Rayleigh_Channel
          L2B_Rayleigh_Profile_MDS%L2B_Wind_Profile%Obs_Type = &
               Obs_Type_undefined
          min_lat = -999._FAdoxy
          max_lat =  999._FAdoxy
          sum_lat =    0._FAdoxy
          min_lon = -999._FAdoxy
          max_lon =  999._FAdoxy
          sum_lon =    0._FAdoxy
          call InitDateTime(min_datetime)
          call InitDateTime(max_datetime)
          call InitDateTime(ref_datetime)
          call InitDateTime(avg_datetime)
          sum_datetime_diffs = 0._FAdoxy
          avg_datetime_diff  = 0._FAdoxy

          do r=1,N_range_gates
             WD_RayleighWindResult => WD_RayleighProfile%wrp(r)%wind_result

             if (associated(WD_RayleighWindResult)) then
                if ( L2B_Rayleigh_Profile_MDS%L2B_Wind_Profile%Obs_Type .eq. &
                     Obs_Type_undefined) &
                     L2B_Rayleigh_Profile_MDS%L2B_Wind_Profile%Obs_Type = &
                     int(WD_RayleighWindResult%observation_type, IntAuc)

                if (WD_RayleighWindResult%lat_start .lt. min_lat) &
                     min_lat = WD_RayleighWindResult%lat_start
                if (WD_RayleighWindResult%lat_stop .gt. max_lat) &
                     max_lat = WD_RayleighWindResult%lat_stop
                sum_lat = sum_lat + WD_RayleighWindResult%lat_cog

                ! note: this code does not take the date-boundary into account
                ! TODO: if this would become important, reconsider
                ! this implementation (i.e. change it to a vector average
                ! or something similar, as is done in our module
                ! support/latlon_handling_simple.F90 in subroutine
                ! get_midpoint_vector
                if (WD_RayleighWindResult%lon_start .lt. min_lon) &
                     min_lon = WD_RayleighWindResult%lon_start
                if (WD_RayleighWindResult%lon_stop .lt. max_lon) &
                     max_lon = WD_RayleighWindResult%lon_stop
                sum_lon = sum_lon + WD_RayleighWindResult%lon_cog

                if (DateTimeMissing(min_datetime)) then
                   min_datetime = WD_RayleighWindResult%datetime_start
                else
                   if (DateTime_1_after_or_eq_2(min_datetime, &
                        WD_RayleighWindResult%datetime_start)) then
                      min_datetime = WD_RayleighWindResult%datetime_start
                   end if
                end if

                if (DateTimeMissing(max_datetime)) then
                   max_datetime = WD_RayleighWindResult%datetime_stop
                else
                   if (DateTime_1_after_or_eq_2(&
                        WD_RayleighWindResult%datetime_stop, &
                        max_datetime)) then
                      max_datetime = WD_RayleighWindResult%datetime_stop
                   end if
                end if

                ! no longer needed since wind_result_id is IntAul now
                !call do_range_check(WD_RayleighWindResult%wind_result_id, &
                !              'wind_result_id', 'IntAul', error_flag)
                !if (error_flag .ne. no_error) goto 999 ! report the error/exit
                L2B_Rayleigh_Profile_MDS%L2B_Wind_Profile%&
                     wind_result_id_number(r) = &
                     !int(WD_RayleighWindResult%wind_result_id, IntAul)
                     WD_RayleighWindResult%wind_result_id
             end if
          end do

          L2B_Rayleigh_Profile_MDS%Profile_lat_start   = &
               FAdoxy_to_IntAl(min_lat, &
               scale=1.e6_r8_) ! [10^-6 degN]
          L2B_Rayleigh_Profile_MDS%Profile_lat_average = &
               FAdoxy_to_IntAl(sum_lat/&
                               WD_RayleighProfile%num_winds_in_profile, &
               scale=1.e6_r8_) ! [10^-6 degN]
          L2B_Rayleigh_Profile_MDS%Profile_lat_stop    = &
               FAdoxy_to_IntAl(max_lat, &
               scale=1.e6_r8_) ! [10^-6 degN]
          L2B_Rayleigh_Profile_MDS%Profile_lon_start   = &
               FAdoxy_to_IntAl(min_lon, &
               scale=1.e6_r8_) ! [10^-6 degE]
          L2B_Rayleigh_Profile_MDS%Profile_lon_average = &
               FAdoxy_to_IntAl(sum_lon/&
                               WD_RayleighProfile%num_winds_in_profile, &
               scale=1.e6_r8_) ! [10^-6 degE]
          L2B_Rayleigh_Profile_MDS%Profile_lon_stop    = &
               FAdoxy_to_IntAl(max_lon, &
               scale=1.e6_r8_) ! [10^-6 degE]

          L2B_Rayleigh_Profile_MDS%Profile_DateTime_Start = min_datetime
          L2B_Rayleigh_Profile_MDS%Profile_DateTime_Stop  = max_datetime

          ! loop again to retrieve the average datetime
          ref_datetime = min_datetime
          do r=1,N_range_gates
             WD_RayleighWindResult => WD_RayleighProfile%wrp(r)%wind_result
             if (associated(WD_RayleighWindResult)) then

                if (DateTimeMissing(WD_RayleighWindResult%datetime_stop)) then
                   call logmsg(log_error,&
                        "ERROR in Format_and_Copy_WD_to_L2B_Outp: "//&
                        "missing WD_RayleighWindResult%datetime_stop "//&
                        "detected! This should never happen!")
                   error_flag = error_programming
                   return
                end if
                timediff = get_time_difference(ref_datetime,&
                                       WD_RayleighWindResult%datetime_stop)
                sum_datetime_diffs = sum_datetime_diffs + timediff
             end if
          end do
          avg_datetime_diff = sum_datetime_diffs/&
                                 WD_RayleighProfile%num_winds_in_profile


          avg_datetime = ref_datetime
          call IncrementDateTime(avg_datetime, avg_datetime_diff)

          L2B_Rayleigh_Profile_MDS%Profile_DateTime_Average = avg_datetime

          call do_range_check(WD_RayleighProfile%num_winds_in_profile, &
                              'num_winds_in_profile', 'IntAuc', error_flag)
          if (error_flag .ne. no_error) goto 999 ! report the error/exit
          
          L2B_Rayleigh_Profile_MDS%L2B_Wind_Profile%num_winds_in_profile = &
               int(WD_RayleighProfile%num_winds_in_profile, IntAuc)

          ! no longer needed since profile_id is IntAul now in WorkingData
          !call do_range_check(WD_RayleighProfile%profile_id, &
          !                    'profile_id', 'IntAul', error_flag)
          !if (error_flag .ne. no_error) goto 999 ! report the error/exit
          L2B_Rayleigh_Profile_MDS%L2B_Wind_Profile%profile_id_number = &
               !int(WD_RayleighProfile%profile_id, IntAul)
               WD_RayleighProfile%profile_id

          L2B_Rayleigh_Profile_MDS%Start_of_Obs_DateTime = &
               min_datetime
          
          !  #]          
          
          ! step to the next Rayleigh Profile in this group
          WD_RayleighProfile => WD_RayleighProfile%next_profile
       end do raylprofilelooop
    end do raylgrouploop

    amdprofileloop: do amd_file_nr=1,WorkingData%nr_of_AMD_profiles
       !  #[ fill: AMD_PCD_ADS
       L2B%AMD_PCD_ADS(amd_file_nr)%Start_of_Obs_DateTime = &
            WorkingData%AMD_InputScreening(amd_file_nr)%profile_datetime

       if (WorkingData%AMD_InputScreening(amd_file_nr)%valid_profile) then
          L2B%AMD_PCD_ADS(amd_file_nr)%&
               L2B_AMD_Screening%L2B_AMD_Screening_QC = L2B_AMD_OK
          L2B%AMD_PCD_ADS(amd_file_nr)%&
               L2B_AMD_Screening%L2B_AMD_Screening_QC_Flags = 0
       else
          L2B%AMD_PCD_ADS(amd_file_nr)%&
               L2B_AMD_Screening%L2B_AMD_Screening_QC = L2B_AMD_Unlikely_Profile
          ! TODO: fill with proper values
          L2B%AMD_PCD_ADS(amd_file_nr)%&
               L2B_AMD_Screening%L2B_AMD_Screening_QC_Flags = &
               int(WorkingData%AMD_InputScreening(amd_file_nr)%&
                   detected_problem, IntAuc)
       end if
       !  #]
    end do amdprofileloop

    measloop: do m=1,WorkingData%total_nr_of_meas_in_L1B_file
       !  #[ fill: Meas_PCD_ADS
       L2B%Meas_PCD_ADS(m)%Start_of_Obs_DateTime = &
            WorkingData%Meas_Level_Data(m)%meas_centroid_datetime

       call do_range_check(WorkingData%Meas_Level_Data(m)%Which_L1B_BRC, &
                              'Which_L1B_BRC', 'IntAus', error_flag)
       if (error_flag .ne. no_error) goto 999 ! report the error/exit
       
       L2B%Meas_PCD_ADS(m)%L1B_BRC_number = &
            int(WorkingData%Meas_Level_Data(m)%Which_L1B_BRC, IntAus)

       call do_range_check( &
            WorkingData%Meas_Level_Data(m)%Which_L1B_Meas_within_this_BRC, &
            'Which_L1B_Meas_within_this_BRC', 'IntAus', error_flag)
       if (error_flag .ne. no_error) goto 999 ! report the error/exit
       
       L2B%Meas_PCD_ADS(m)%L1B_Meas_number = &
            int(WorkingData%Meas_Level_Data(m)%&
                            Which_L1B_Meas_within_this_BRC,IntAus)

       ! beware: WorkingData uses -1 to indicate a missing amd profile
       ! but this cannot be coded in an IntAus type, so convert this
       ! to the missing_indicator_IntAus for output
       if (WorkingData%Meas_Level_Data(m)%AMD_Matchup_Result%&
            matching_AMD_profile .ge. 0) then

          call do_range_check( &
               WorkingData%Meas_Level_Data(m)%AMD_Matchup_Result%&
               matching_AMD_profile, &
               'matching_AMD_profile', 'IntAus', error_flag)
          if (error_flag .ne. no_error) goto 999 ! report the error/exit
          
          L2B%Meas_PCD_ADS(m)%L2B_AMD_Collocation%matching_AMD_profile = &
               int(WorkingData%Meas_Level_Data(m)%AMD_Matchup_Result%&
               matching_AMD_profile, IntAus)
       else
          L2B%Meas_PCD_ADS(m)%L2B_AMD_Collocation%matching_AMD_profile = &
               missing_indicator_IntAus
       end if

       call do_range_check( &
               WorkingData%Meas_Level_Data(m)%AMD_Matchup_Result%&
                matchup_QC, &
               'matchup_QC', 'IntAuc', error_flag)
       if (error_flag .ne. no_error) goto 999 ! report the error/exit
       
       L2B%Meas_PCD_ADS(m)%L2B_AMD_Collocation%matchup_QC = &
            int(WorkingData%Meas_Level_Data(m)%AMD_Matchup_Result%&
            matchup_QC, IntAuc)
       
       L2B%Meas_PCD_ADS(m)%L2B_AMD_Collocation%distance = &
            WorkingData%Meas_Level_Data(m)%AMD_Matchup_Result%&
                        distance ! FAdoxy
       L2B%Meas_PCD_ADS(m)%L2B_AMD_Collocation%time_difference = &
            WorkingData%Meas_Level_Data(m)%AMD_Matchup_Result%&
                        time_difference ! FAdoxy

        L2B%Meas_PCD_ADS(m)%L1B_Input_Screening = &
             WorkingData%Meas_Level_Data(m)%L1B_Input_Screening

       do r=1,N_range_gates
          L2B%Meas_PCD_ADS(m)%Mie_Classification_QC%&
               L2B_Mie_Meas_Bin_Classific(r)%backscatter_ratio = &
               WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(r)%&
               selected_scattering_ratio ! FAdoxy
          L2B%Meas_PCD_ADS(m)%Mie_Classification_QC%&
               L2B_Mie_Meas_Bin_Classific(r)%Applied_ScatRatio_Method = &
               WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(r)%&
               Applied_ScatRatio_Method ! both are IntAuc
          !other items still to be filled or phased out in
          ! L2B%Meas_PCD_ADS(m)%Mie_Classification_QC%&
          !     L2B_Mie_Meas_Bin_Classific(r)%
          ! are: flag1, flag2, L2B_Reliability

          L2B%Meas_PCD_ADS(m)%Rayl_Classification_QC%&
               L2B_Rayl_Meas_Bin_Classific(r)%backscatter_ratio = &
               WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%&
               selected_scattering_ratio ! FAdoxy
          L2B%Meas_PCD_ADS(m)%Rayl_Classification_QC%&
               L2B_Rayl_Meas_Bin_Classific(r)%Applied_ScatRatio_Method = &
               WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%&
               Applied_ScatRatio_Method ! both are IntAuc
          !other items still to be filled or phased out in
          ! L2B%Meas_PCD_ADS(m)%Rayl_Classification_QC%&
          !     L2B_Rayl_Meas_Bin_Classific(r)%
          ! are: flag1, flag2, L2B_Reliability

          ! copy Optical Properties results
          L2B%Meas_PCD_ADS(m)%Opt_Prop_Result%Opt_Prop_Bin_Result(r)%&
               extinction_iterative = &
               WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%&
               extinction_iterative
          L2B%Meas_PCD_ADS(m)%Opt_Prop_Result%Opt_Prop_Bin_Result(r)%&
               scattering_ratio_iterative = &
               WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%&
               scattering_ratio_iterative
          L2B%Meas_PCD_ADS(m)%Opt_Prop_Result%Opt_Prop_Bin_Result(r)%&
               Xtalk_detected = &
               WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%&
               Xtalk_detected

          ! convert FAdoxy to IntAl
          if (missing_real(WorkingData%Meas_Level_Data(m)%RayleighMeas%&
                           RangeGate(r)%layer_top)) then
             L2B%Meas_PCD_ADS(m)%Opt_Prop_Result%Opt_Prop_Bin_Result(r)%&
                  layer_top = missing_indicator_IntAl
          else
             call do_range_check( &
                  int(WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%&
                  layer_top), &
                  'layer_top', 'IntAl', error_flag)
             if (error_flag .ne. no_error) goto 999 ! report the error/exit

             L2B%Meas_PCD_ADS(m)%Opt_Prop_Result%Opt_Prop_Bin_Result(r)%&
                  layer_top = &
                  int(WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%&
                  layer_top, IntAl)
          end if
          
          ! convert FAdoxy to IntAl
          if (missing_real(WorkingData%Meas_Level_Data(m)%RayleighMeas%&
               RangeGate(r)%layer_bottom)) then
             L2B%Meas_PCD_ADS(m)%Opt_Prop_Result%Opt_Prop_Bin_Result(r)%&
                  layer_bottom = missing_indicator_IntAl
          else
             call do_range_check( &
                  int(WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%&
                  layer_bottom), &
                  'layer_bottom', 'IntAl', error_flag)
             if (error_flag .ne. no_error) goto 999 ! report the error/exit
             
             L2B%Meas_PCD_ADS(m)%Opt_Prop_Result%Opt_Prop_Bin_Result(r)%&
                  layer_bottom = &
                  int(WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%&
                  layer_bottom, IntAl)
          end if
          
          ! convert integer to IntAc
          call do_range_check( &
               WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%&
               layer_method, &
               'layer_method', 'IntAc', error_flag)
          if (error_flag .ne. no_error) goto 999 ! report the error/exit
          
          L2B%Meas_PCD_ADS(m)%Opt_Prop_Result%Opt_Prop_Bin_Result(r)%&
               layer_method = &
               int(WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%&
                   layer_method, IntAc)

          ! not yet to the L2B product exported results are:
          ! tau_aerosol_rangegate, tau_layer_bin, attenuation_above
          ! attenuation_this_bin
       end do
       !  #]
       !  #[ fill: Meas_Map_ADS

       ! create pointers for sake of shorter notation
       MieMap  => L2B%Meas_Map_ADS(m)%Mie_Map_of_L1B_Meas_Used
       RaylMap => L2B%Meas_Map_ADS(m)%Rayleigh_Map_of_L1B_Meas_Used

       ! set the measurement datetime
       L2B%Meas_Map_ADS(m)%Start_of_Obs_DateTime = &
            WorkingData%Meas_Level_Data(m)%meas_centroid_datetime
       
       rangegateloop: DO r=1,N_range_gates
          
          ! take care of the missing value of -1 in workingdata
          if (WorkingData%Meas_Level_Data(m)%MieMeas%&
                          RangeGate(r)%Which_L2B_wind_result_id .gt. 0) then
             MieMap%Bin(r)%Weight = &
                  FAdoxy_to_IntAus(WorkingData%Meas_Level_Data(m)%MieMeas%&
                                               RangeGate(r)%weight)

             ! no longer needed since wind_result_id is IntAul now
             !call do_range_check( &
             !     WorkingData%Meas_Level_Data(m)%MieMeas%&
             !     RangeGate(r)%Which_L2B_wind_result_id, &
             !     'Which_L2B_wind_result_id', 'IntAul', error_flag)
             !if (error_flag .ne. no_error) goto 999 ! report the error/exit
             MieMap%Bin(r)%which_L2B_Wind_id = &
                  !int(WorkingData%Meas_Level_Data(m)%MieMeas%&
                  !                RangeGate(r)%Which_L2B_wind_result_id,IntAul)
                  WorkingData%Meas_Level_Data(m)%MieMeas%&
                                  RangeGate(r)%Which_L2B_wind_result_id
          end if

          ! take care of the missing value of -1 in workingdata
          if (WorkingData%Meas_Level_Data(m)%RayleighMeas%&
                          RangeGate(r)%Which_L2B_wind_result_id .gt. 0) then
             RaylMap%Bin(r)%Weight = &
                  FAdoxy_to_IntAus(WorkingData%Meas_Level_Data(m)%RayleighMeas%&
                                               RangeGate(r)%weight)

             ! no longer needed since wind_result_id is IntAul now
             !call do_range_check( &
             !     WorkingData%Meas_Level_Data(m)%RayleighMeas%&
             !     RangeGate(r)%Which_L2B_wind_result_id, &
             !     'Which_L2B_wind_result_id', 'IntAul', error_flag)
             !if (error_flag .ne. no_error) goto 999 ! report the error/exit
             RaylMap%Bin(r)%which_L2B_Wind_id = &
                  !int(WorkingData%Meas_Level_Data(m)%RayleighMeas%&
                  !           RangeGate(r)%Which_L2B_wind_result_id,IntAul)
                  WorkingData%Meas_Level_Data(m)%RayleighMeas%&
                             RangeGate(r)%Which_L2B_wind_result_id
          end if

       END DO rangegateloop
       !  #]
    end do measloop

    return

999 call logmsg(log_error,'ERROR in Format_and_Copy_WD_to_L2B_Outp: '//&
         'this data can not be stored in the current L2B file format!')
    return
    
  end subroutine Format_and_Copy_WD_to_L2B_Outp
    !  #]
  !---------------------------------------------------------
  ! routines to prepare and execute the actual processing
  !---------------------------------------------------------
  subroutine aeolus_l2bp_prepare_primary(AMD, L2B_Auxpar,&
                                         WorkingData,error_flag)
    !  #[
    TYPE(AMD_BRC_DataType),  dimension(:), pointer :: AMD
    TYPE(L2B_AuxPar_Type), intent(in)    :: L2B_AuxPar
    TYPE(WorkingDataType), intent(inout) :: WorkingData
    integer,               intent(out)   :: error_flag

    ! local variables
    integer          :: which_AMD_DSR, AMD_DSR_for_dummy_matchup
    character(len=6) :: txt_which_AMD_DSR
    character(len=6) :: txt_which_meas
    integer          :: m !, r, N_meas !, N_Meas_Actual

    
    ! Variables for handling of AMD_DataStructure
    ! TO BE PHASED OUT
    logical     :: from_off_nadir_flag

    ! init
    call logmsg(log_progress,"start of aeolus_l2bp_prepare_primary ...")

    error_flag = no_error

    ! do_matching to select the proper AMD struct
    ! remark: the result may be: which_AMD_DSR=-1 
    !         when no suitable profile was found !
    ! TODO: return logical parameter from_off_nadir_flag

    DO m=1,size(WorkingData%Meas_Level_Data)

       ! init
       which_AMD_DSR = 0

       ! TODO: this matchup routine now only considers off_nadir profiles.
       ! However, it may be the case for predicted orbit data that nadir 
       ! profiles actually are closer to the data. Therefore it would be 
       ! better I think to just remove this distinction between nadir and
       ! off-nadir in the AuxMet dataset, and just provide a single array
       ! of met. profiles that holds both locations

       AMD_DSR_for_dummy_matchup = &
            WorkingData%Meas_Level_Data(m)%Which_L1B_BRC

       call Find_Matching_AMD_Profile(AMD,WorkingData%Meas_Level_Data(m),&
            L2B_AuxPar%Data%WVM_Params%AMD_Matchup_Params,&
            which_AMD_DSR, error_flag, AMD_DSR_for_dummy_matchup)
            
       IF (error_flag .ne. no_error) return
       
       write(txt_which_AMD_DSR,"(i6)",err=998) which_AMD_DSR
       write(txt_which_meas,   "(i6)",err=998) m
       call logmsg(log_info,"Selected AMD profile nr.: "//&
                   trim(adjustl(txt_which_AMD_DSR))//&
                   " for measurement "//trim(adjustl(txt_which_meas)))

       if (which_AMD_DSR .gt. 0) then
          !  #[ Transfer from AMD to WorkingData - via interpolation
          
          from_off_nadir_flag = .true. ! TODO: phase out this parameter

          ! this call copies AuxMet data to the mid-altitudes of the rangebins
          ! for each measurement separately
          call Copy_AMD_to_WorkingData(from_off_nadir_flag, &
               AMD(which_AMD_DSR),&
               WorkingData%Meas_Level_Data(m), error_flag)
          IF (error_flag .ne. no_error) return

          ! as test print the AMD values just filled in WorkingData
          !if ( (m .eq. 1) .or. (m .eq. size(WorkingData%Meas_Level_Data)) ) then
          !   DO r=1,N_range_gates
          !      print *,"WorkingData%Meas_Level_Data(",m,&
          !           ")%RayleighMeas%RangeGate(",r,"):"
          !      print *,'p,T,u,v = ',&
          !           WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%p,&
          !           WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%T,&
          !           WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%u,&
          !           WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%v
          !      print *,"WorkingData%Meas_Level_Data(",m,&
          !           ")%MieMeas%RangeGate(",r,"):"
          !      print *,'p,T,u,v = ',&             
          !           WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(r)%p,&
          !           WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(r)%T,&
          !           WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(r)%u,&
          !           WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(r)%v
          !   END DO
          !end if

          !  #]
       else
          call logmsg(log_debug,"could not fill in AMD section of workingdata")
       end if

    END DO

    ! this sets the vcog altitudes halfway in the range-bins.
    ! which is used to determine the altitudes for the NWP data to use
    ! note: vcog calculation may depend on the p, T profiles from the AMD input
    ! file, so it must be done after the call to Find_Matching_AMD_Profile
    call determine_vcog(WorkingData, L2B_Auxpar, error_flag)
    IF (error_flag .ne. no_error) return

    call logmsg(log_progress,"end of aeolus_l2bp_prepare_primary ...")

    return

998 error_flag = error_programming
    call logmsg(log_error,"Error in aeolus_l2bp_prepare_primary: "//&
                "Could not convert the integer which_AMD_DSR to "//&
                "a 6 digit string")
    return
       
!999 error_flag = error_programming
!    call logmsg(log_error,"Error in aeolus_l2bp_prepare_primary: "//&
!                "Could not convert N_meas integer to a 6 digit string")
!          return
       
  end subroutine aeolus_l2bp_prepare_primary
    !  #]
  subroutine L2BP_primary(WorkingData,&
                          RBC,L2B_Auxpar,channel,group_nr,error_flag)
    !  #[
    TYPE(WorkingDataType),   intent(inout)  :: WorkingData
    TYPE(RBC_DataType),      intent(inout)  :: RBC
    TYPE(L2B_AuxPar_Type),   intent(in)     :: L2B_AuxPar ! input
    integer,                 intent(in)     :: channel
    integer,                 intent(in)     :: group_nr 
    integer,                 intent(out)    :: error_flag

    ! local variables
    !integer :: WD_fileunit
    !character(len=256) :: WorkingData_dumpfile
    !character(len=10)  :: channel_text
    !character(len=35)  :: group_nr_txt

    ! init
    select case (channel)
    case(Mie_channel)
       call logmsg(log_debug,"start of L2BP_primary for Mie channel...")
    case(Rayleigh_channel)
       call logmsg(log_debug,"start of L2BP_primary for Rayleigh channel...")
    case default
       call logmsg(log_progress,"ERROR at start of L2BP_primary: "//&
            "invalid channel number!")
       error_flag = error_programming
       return
    end select

    error_flag = no_error

    select case (channel)
    case(Rayleigh_channel)
       call logmsg(log_debug,"calling: Construct_Rayleigh_Obs")
       call Construct_Rayleigh_Obs(WorkingData, group_nr, error_flag)
       IF (error_flag .ne. no_error) return
    case(Mie_channel)
       call logmsg(log_debug,"calling: Construct_Mie_Obs")
       call Construct_Mie_Obs(WorkingData, group_nr, error_flag)
       IF (error_flag .ne. no_error) return
    end select

    ! TODO: add calculation of backscatter ratio on the observation level
    ! to be used as input for the Illiad scheme.
    ! -based on weighted average of signal levels?
    ! -or on weigted average of backscatter ratio's on measurement level ?

    select case (channel)
    case(Rayleigh_channel)
       call Process_Rayleigh_Observations(WorkingData, L2B_AuxPar, &
                                          RBC, group_nr, error_flag)
       IF (error_flag .ne. no_error) return
    case(Mie_channel)
       call Process_Mie_Observations(WorkingData, L2B_AuxPar, &
                                     group_nr, error_flag)
       IF (error_flag .ne. no_error) return
    end select

    !------------------------------------------------------------
    ! done with the L2BP algorithm for this BRC
    ! clean up to enable handling the next BRC
    !------------------------------------------------------------

    ! dump workingdata to a file for debugging purposes
    !if (channel .eq. Mie_Channel)      channel_text='Mie'
    !if (channel .eq. Rayleigh_Channel) channel_text='Rayleigh'
    !write(group_nr_txt,*,err=998) group_nr
    !WorkingData_dumpfile = &
    !     "WorkingData_dumpfile_groupnr_"//trim(adjustl(group_nr_txt))//&
    !     '_'//trim(channel_text)//'_channel.txt'
    !
    !WD_fileunit = get_lun()
    !if (WD_fileunit .lt. 0) then
    !   call logmsg(log_error,"ERROR: could not acquire free fileunit")
    !   error_flag = error_opening_file
    !   return
    !end if
    !open(unit=WD_fileunit,file=WorkingData_dumpfile,status="replace",&
    !     action="write",err=999)
    !call AsciiWriteWorkingData(WorkingData,WD_fileunit,prefix="WorkingData",&
    !                           PrintAll=.true.,error_flag=error_flag)
    !IF (error_flag .ne. no_error) return
    !close(unit=WD_fileunit)
    !CALL free_lun(WD_fileunit)

    call logmsg(log_debug,"end of L2BP_primary ...")

    return

!998 call logmsg(log_error,"ERROR: could not convert integer group_nr"//&
!                "to a string")
!    error_flag = error_programming
!    return
!
!999 call logmsg(log_error,"ERROR: Could not open file: "//&
!         trim(WorkingData_dumpfile))
!    error_flag = error_opening_file
!    return

  end subroutine L2BP_primary
    !  #]
  !---------------------------------------------------------
end module L2BP_module
