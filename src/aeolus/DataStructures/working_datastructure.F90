module Working_DataStructure
  !  #[ Description

  !  a module to define a working datastructure used by the L2B processor,
  !  for storing intermediate results
  !  and the routines needed for initialisation, allocation
  !  and deallocation of all data structs inside it.
  !  
  !  split from the L1B_DataStructure/L2B_DataStructure 
  !  on 15-Aug-2006, by: J. de Kloe, KNMI
  !
  !  Modifications:
  !  16-Aug-2006 J. de Kloe  print/AsciiWrite routines added
  !  05-Oct-2006 J. de Kloe  removed nr_of_measurements_max/actual
  !                          and replaced by nr_of_measurements
  !                          inside WorkingDataType
  !  31-Oct-2006 J. de Kloe  added datetime elements to Mie/Rayl.Meas
  !  10-Nov-2006 J. de Kloe  moved Copy_L1B_fields2WorkingArrays from 
  !                          l2bp_module.F90 to this file
  !  02-Mar-2007 J. de Kloe  adapted to parameter type change in call to 
  !                          GetObsTypeText()
  !  28-Aug-2007 D. Tan      Phase out L1B-working elements
  !  03-Sep-2007 P. Poli     Modified arguments of routine 
  !                          Copy_L1B_fields2WorkingArrays
  !                          change L1B_DataType to L1B_BRC_DataType
  !  03-Oct-2007 G.J. Marseille Use proper definitions for elevation and
  !                             incidence angle:
  !                             incidence angle = 90 - elevation angle
  !  27-Oct-2007 G.J. Marseille logical Xtalk_detected added to working 
  !                             structure
  !  16-Jan-2008 J. de Kloe  phase out integer kind i_
  !  17-Jul-2008 J. de Kloe  added WarmupPulsesUsed parameter on Meas
  !                          level for both channels
  !  25-Sep-2008 J. de Kloe  some small renames, to enable the L1B 
  !                          structure to be an exact copy of its file
  !  07-Oct-2008 J. de Kloe  force input parameters of the btest(), bset(),
  !                          bclr() functions to have identical integer 
  !                          type, to prevent a large number of 
  !                          ANSI warnings on SUNOS
  !  23-Oct-2008 J. de Kloe  added the nr_of_pulses field
  !  01-Dec-2009 D. Tan      Add Frequency_to_Wind_Factor
  !  06-Jan-2010 J. de Kloe  added %Applied_ScatRatio_Method fields to
  !                          Mie and Rayl. rangegate structures
  !  31-Mar-2010 J. de Kloe  add mie_meas_nonlin_correct_data and
  !                          mie_intref_nonlin_correct_data needed by
  !                          spectral_nonlinear_correction
  !  07-Apr-2010 D. Tan      Fix logmsg typo, delete stray return statement
  !  27-May-2011 J. de Kloe  added counters to Obs.level range bin structs
  !  29-Aug-2011 J. de Kloe  move the Copy_L1B_fields2WorkingArrays routine
  !                          from working_datastructure.F90 to BrcGrouping.F90
  !                          to prevent the DataStructures dir to become
  !                          dependent on the brc_group structure (which 
  !                          would make compilation impossible)
  !  01-Sep-2011 J. de Kloe  remove obsolete fields for pulses and range_gates
  !  07-Sep-2011 J. de Kloe  add Which_L1B_BRC, Which_L1B_Meas_within_this_BRC
  !                          to the Meas structure
  !  14-Nov-2011 J. de Kloe  change name nr_of_measurements in N_Meas_in_class
  !  16-Nov-2011 J. de Kloe  change IntAs to IntAus in a number of places, for
  !                          counters that never can become negative.
  !  01-Dec-2011 J. de Kloe added AMD and Group results
  !  08-Dec-2011 J. de Kloe added copies of more L1B fields
  !  14-Dec-2011 J. de Kloe added copies of more L1B fields
  !  04-Jan-2012 J. de Kloe added fields to store L2B results
  !  18-Jan-2012 J. de Kloe add _from_geoid to altitude field names
  !  23-Jan-2012 J. de Kloe added ground_corr_velocity and
  !                         meas_index_cog_int_in_group fields
  !  25-Jan-2012 J. de Kloe added flags fields for both channels
  !  26-Jan-2012 J. de Kloe combine some meas. level fields for both channels
  !                         and reorganise observation level results
  !  01-Feb-2012 J. de Kloe small extension of Which_L2B_Obs_to_Char
  !  01-Feb-2012 J. de Kloe reorganise Rayleigh channel as well to use
  !                         linked-lists for storuing wind results
  !  28-Feb-2012 J. de Kloe rename the last_used_*_id fields
  !  08-Mar-2012 J. de Kloe cleanup L1B_Input_Screening
  !  14-Mar-2012 J. de Kloe add forgotten update for num_winds_in_profile
  !  20-Mar-2012 J. de Kloe added group_result_id 
  !  20-Mar-2012 J. de Kloe added new reason_to_end_this_group and 
  !                         rangebin_causing_group_to_end fields
  !  22-Mar-2012 J. de Kloe add a forgotten init for the Extinction field
  !  26-Mar-2012 J. de Kloe add [km] to integration_length
  !                         and move Mie QC flags definition to
  !                         l2b_mie_wind_pcd_ads
  !  19-Apr-2012 J. de Kloe remove some no longer used constants
  !  19-Apr-2012 J. de Kloe add surface_range_bin_* fields
  !  04-May-2012 J. de Kloe add Mie_Core_Pars_To_Use, and reorganise a bit
  !  16-Apr-2014 J. de Kloe expand SatRange variables to bottom/top/cog
  !  10-Apr-2014 M. Rennie  Include Ray int ref SNR values in workingdata
  !  29-Apr-2014 J. de Kloe rename IncAngle to IncAngle_bottom/vcog/top
  !  13-Nov-2014 M. Rennie  Increased list of possible AMD errors
  !  13-May-2015 M. Rennie  Include radiometric gains
  !  07-Oct-2015 J. de Kloe add a Measurement_Length variable
  !  21-Mar-2016 J. de Kloe add variables needed to report results for the
  !                         new iterative Optical properties algorithm
  !  03-Oct-2016 M. Rennie  Include RDB coefficients
  !  18-Nov-2016 J. de Kloe fix mistake with REALACC commands in subroutine
  !                         AsciiWrite_L1B_File_Level_Data
  !  09-Mar-2017 J. de Kloe add laser_energy_per_measurement parameter
  !                         needed by the new Opt.Properties code
  !  16-Jun-2017 J. de Kloe make sure all *_id variables have type IntAul
  !  08-Aug-2017 J. de Kloe add Mie_Core_Pars_To_Use_rp
  !
  !
  !  #]
  !  #[ modules used
  USE L2B_Meas_PCD_ADS, only: L1B_Input_Screening_Type,&
       Init_L1B_Input_Screening, AsciiWrite_L1B_Input_Screening, &
       Matchup_Undefined, Matchup_QC_to_String
  USE L2B_parameters, only: not_yet_classified, GetClassTypeText, &
       Obs_Type_undefined, GetObsTypeText, &
       classified_as_cloud, classified_as_no_cloud
  USE EE_CFI_Datatypes, only: missing_indicator_FAdoxy, &
       FAdoxy, maxlen_FAdoxy_full, SetFadoFull_or_Missing, &
       IntAs,  maxlen_IntAs,       SetIntAs_or_Missing, &
       IntAus, maxlen_IntAus,      SetIntAus_or_Missing, &
       IntAc,  DateTimeType,       maxlen_DateTime_KVT, &
       IntAuc, IntAul, missing_indicator_IntAus, &
       Construct_KVT_DateTime, InitDateTime, &
       DateTimeType, DateTime_1_after_or_eq_2, &
       SetIntAucFlags, maxlen_IntAucFlags, maxlen_IntAuc, maxlen_IntAul, &
       SetIntAuc_or_missing, SetIntAul_or_missing
  USE L1B_CAL_ADS, only: Err_Quant_type, Init_Err_Quant, AsciiWrite_Err_Quant
  USE L1B_US_MDS, only: AsciiWrite_Data_Quality_Flags

  USE l2b_auxpar_datastructure, only: Scat_Ratio_Undefined, &
                                      Get_Scat_Ratio_Method_Text, &
                                      L2B_AuxPar_Type

  ! support modules
  USE AeolusConstants, only: N_range_gates, &
       Undefined_Channel, Mie_Channel, Rayleigh_Channel, &
       ENDGRP_to_text, ENDGRP_undefined

  USE Logging, only: logmsg, log_warn, log_error, log_info, log_debug
  USE ProfileInterpolate, only: profile_type, init_profile, delete_profile, &
                                AsciiWriteProfile

  USE numerics, only: missing_indicator_real
  USE ErrorHandler, only: no_error, error_allocate, error_writing_file, &
       error_programming
  USE LunManager, only: fileunit_stdout, get_filename
  USE StringTools, only: chararray2string
  !  #]
  !  #[ Parameter and data type definitions
  implicit none

  ! make all module contents public
  public

  TYPE Mie_Core_Pars_Type
     !  #[ actual Mie Core parameters used (simplex only)
     real(FAdoxy)    :: SNR_threshold               !
     real(FAdoxy)    :: start_FWHM                  ! ACCD pixel
     real(FAdoxy)    :: residual_error_threshold    ! a.u.
     integer(IntAuc) :: max_iterations_Lorentz_fit  !
     real(FAdoxy)    :: FWHM_upper_threshold        ! ACCD pixel
     real(FAdoxy)    :: FWHM_lower_threshold        ! ACCD pixel
     real(FAdoxy)    :: peak_height_upper_threshold ! ACCD counts
     real(FAdoxy)    :: peak_height_lower_threshold ! ACCD counts
     real(FAdoxy)    :: peak_location_threshold     ! ACCD pixel
     real(FAdoxy)    :: nonlinear_opt_threshold     ! a.u.
     integer(IntAul) :: max_iterations_nonlin_opt   ! a.u.
     integer(IntAul) :: num_spectral_sub_samples    ! a.u.
     !  #]
  END type Mie_Core_Pars_Type

  TYPE L1B_File_Level_Data_Type
     !  #[ a type to hold data that does not vary from BRC to BRC
     
     ! Calibration results that are constant for a given L1B input file

     ! these define working data structures for calibration data
     ! that only need to be initialised once for a L1B file
     ! (and which remains the same for all range bins, measurements 
     !  and observations)
     TYPE(profile_type), pointer :: mie_meas_nonlin_correct_data
     TYPE(profile_type), pointer :: mie_intref_nonlin_correct_data

     ! a value that should remain constant for a given L1B file
     real(FAdoxy)   :: Frequency_to_Wind_Factor

     ! error quantifier parameters copied from L1B CAL ADS
     TYPE(Err_Quant_type) :: Error_Quantifiers

     ! tripod obscuration copied from L1B CAL ADS
     real(FAdoxy), dimension(1:16) :: Tripod_Obscur_Corr
     ! note: this number of 16 must be identical to numUsefulACCDCols
     ! as defined in MieCoreProcessing/mieresponse.F90

     ! zero frequencies copied from L1B CAL ADS
     real(FAdoxy) :: Mie_Ref_Pulse_Zero_Freq
     real(FAdoxy) :: Mie_Meas_Zero_Freq
     real(FAdoxy) :: Ref_Pulse_Mean_Sensitivity
     real(FAdoxy) :: Meas_Mean_Sensitivity

     ! Radiometric gain factors copied from L1B CAL ADS
     real(FAdoxy) :: Mie_Radiometric_Gain
     real(FAdoxy) :: Ray_Radiometric_Gain

     ! Range dependent bias (RDB) coefficients from L1B CAL ADS
     real(FAdoxy) :: Rayleigh_Slope_OffNadir ! [MHz/km]
     real(FAdoxy) :: Mie_Slope_OffNadir      ! [MHz/km] 
     real(FAdoxy) :: Rayleigh_Slope_Nadir    ! [MHz/km]
     real(FAdoxy) :: Mie_Slope_Nadir         ! [MHz/km]
     real(FAdoxy) :: Zero_Reference_Range_OffNadir ! [km]
     real(FAdoxy) :: Zero_Reference_Range_Nadir    ! [km]
     
     ! actual Mie Core parameters used
     TYPE(Mie_Core_Pars_Type) :: Mie_Core_Pars_To_Use
     TYPE(Mie_Core_Pars_Type) :: Mie_Core_Pars_To_Use_rp ! copy for ref.pulse
     !  #]
  END type L1B_File_Level_Data_Type

  TYPE AMD_InputScreeningType
     !  #[
     type(DateTimeType) :: profile_datetime ! UTC
     logical :: valid_profile    ! overall validity
     integer :: detected_problem ! room to store nature of the problem
  END type AMD_InputScreeningType

  ! possible AMD problems to be reported as flags in the L2B product
  integer, parameter :: AMD_no_problem_detected         = 0
  integer, parameter :: AMD_missingdata_halfway_profile = 1
  integer, parameter :: AMD_T_out_of_bounds_off_nadir   = 2
  integer, parameter :: AMD_T_out_of_bounds_nadir       = 3
  integer, parameter :: AMD_P_out_of_bounds_off_nadir   = 4
  integer, parameter :: AMD_P_out_of_bounds_nadir       = 5
  !                     1234567890123456789012345678901

     !  #]

  TYPE BRC_Level_Data_Type
     !  #[ copied L1B BRC level data
     !
     ! geolocation related items
     !
     type(DateTimeType) :: start_of_obs_datetime ! UTC
     real(FAdoxy)       :: lat_of_DEM_intersection ! [deg N]
     real(FAdoxy)       :: lon_of_DEM_intersection ! [deg E]
     real(FAdoxy)       :: alt_of_DEM_intersect_from_geoid ! [m]
     real(FAdoxy)       :: Geoid_Separation        ! [m]
     !
     ! ground wind data related items
     !
     real(FAdoxy)       :: Mie_ground_corr_velocity        ! [m/s]
     real(FAdoxy)       :: Rayleigh_ground_corr_velocity   ! [m/s]
     real(FAdoxy)       :: Mie_grnd_corr_wght_factor       ! [no unit]
     real(FAdoxy)       :: Rayleigh_grnd_corr_wght_factor  ! [no unit]
     real(FAdoxy)       :: Rayl_Corr_With_Mie_Wght_Factor  ! [no unit]
     real(FAdoxy)       :: Mie_Harmonic_Corr_Factor        ! [no unit]
     real(FAdoxy)       :: Rayl_Harmonic_Corr_Factor       ! [no unit]
     real(FAdoxy)       :: Rayl_Corr_With_MH_Wght_Factor   ! [no unit]
     real(FAdoxy)       :: Mie_Rayl_Correction_Offset      ! [m/s]
     real(FAdoxy)       :: HBE_Mie_grnd_corr_vel           ! [m/s]
     real(FAdoxy)       :: HBE_Rayl_grnd_corr_vel          ! [m/s]
     real(FAdoxy)       :: Mie_ch_tot_zero_wind_corr       ! [m/s]
     real(FAdoxy)       :: Rayl_ch_tot_zero_wind_corr      ! [m/s]
     !
     ! needed to estimate integration length for wind results
     ! based on a single measurement
     ! Since this number depends on the N,P settings, it may change
     ! along the orbit between BRC's
     real(FAdoxy) :: Measurement_Length
     
  END type BRC_Level_Data_Type
     !  #]

  TYPE MieRangeGateType ! meas. level range bin data
     !  #[ copied L1B items (or missing if they failed InputScreening)
     ! 
     !copied L1B Geoloc items
     !
     real(FAdoxy) :: SatRange_bottom ! [m] value at range-bin bottom
     real(FAdoxy) :: SatRange_top    ! [m] value at range-bin top
     real(FAdoxy) :: IncAngle_bottom ! [deg] value at range-bin bottom
     real(FAdoxy) :: IncAngle_top    ! [deg] value at range-bin top
     real(FAdoxy) :: AziAngle   ! [deg] value in the centre of the range-bin
     real(FAdoxy) :: lat        ! [deg] latitude
     real(FAdoxy) :: lon        ! [deg] longitude
     real(FAdoxy) :: alt_bottom_from_geoid ! [m] bottom alt of this range gate
     real(FAdoxy) :: alt_top_from_geoid    ! [m]    top alt of this range gate

! obsolete? (only used in inactive optical properties code)
     real(FAdoxy) :: obs_signal_level ! signal level as observed

     ! copied L1B US items
     integer(IntAuc) :: Data_Quality_Flag ! 8 bits flag 
     real(FAdoxy)    :: Useful_Signal     ! PixelLevel
     ! is Useful_Signal identical to obs_signal_level above?
     integer(IntAus), dimension(20) :: spectrometer_count

     ! copied L1B PCD items;
     ! The original L1B values are set to -1.0 if missing
     ! but here this should already have been translated to our
     ! own missing_indicator_FAdoxy
     real(FAdoxy) :: scattering_ratio 
     real(FAdoxy) :: refined_scattering_ratio
     real(FAdoxy) :: Mie_snr
     real(FAdoxy) :: refined_Mie_snr

     ! temporary observation level result (to be phased out asap)
     real(FAdoxy) :: Obs_Mie_snr

     !
     ! copied AMD items (or missing if they failed InputScreening)
     !
     real(FAdoxy) :: p ! [Pa]  value in the centre of the range-bin
     real(FAdoxy) :: T ! [K]   value in the centre of the range-bin
     real(FAdoxy) :: u ! [m/s] value in the centre of the range-bin
     real(FAdoxy) :: v ! [m/s] value in the centre of the range-bin
     !
     ! generated intermediate data
     !
     ! the first and last rayleigh range-bins that overlap 
     ! with this mie range-bin (in case they have different definitions)
     ! (usefull when combining Mie and Rayleigh during the classification)
     integer(IntAs) :: first_rayleigh_rangebin
     integer(IntAs) :: last_rayleigh_rangebin
     !
     real(FAdoxy) :: alt_vcog_from_geoid
     real(FAdoxy) :: satrange_vcog
     real(FAdoxy) :: IncAngle_vcog
     real(FAdoxy) :: attenuation_above
     real(FAdoxy) :: attenuation_this_bin
     real(FAdoxy) :: extinction

     ! Information taken from Rayleigh Channel as derived by the
     ! Iterative Optical Properties algorithm by G.J. Marseille
     logical      :: Layer_present
     real(FAdoxy) :: layer_top
     real(FAdoxy) :: layer_bottom

     ! actual value to be used for further processing
     real(FAdoxy) :: selected_scattering_ratio 

     ! save the method used to determine the scattering_ratio
     integer(IntAuc) :: Applied_ScatRatio_Method
     !
     integer      :: class ! classification result
     ! can be: cloud, no_cloud (later also: dust? or others?)
     real(FAdoxy) :: weight 

     ! keep a reference to which L2B WindResult ID this rangebin for this
     ! measurement was assigned
     integer(IntAul) :: Which_L2B_wind_result_id

  END TYPE MieRangeGateType
     !  #]

  TYPE MieMeasurementType ! meas. level profile data
     !  #[
     TYPE(MieRangeGateType), dimension(N_range_gates) :: RangeGate
     integer(IntAus), dimension(20) :: ref_pulses_spectr_count
     !
  END TYPE MieMeasurementType
     !  #]

  TYPE RayleighRangeGateType ! meas. level range bin data
     !  #[ copied L1B items (or missing if they failed InputScreening)
     !
     ! copied L1B Geoloc items
     !
     real(FAdoxy) :: SatRange_bottom ! [m] value at range-bin bottom
     real(FAdoxy) :: SatRange_top    ! [m] value at range-bin top
     real(FAdoxy) :: IncAngle_bottom ! [deg] value at range-bin bottom
     real(FAdoxy) :: IncAngle_top    ! [deg] value at range-bin top
     real(FAdoxy) :: AziAngle   ! [deg] value in the centre of the range-bin
     real(FAdoxy) :: lat        ! [deg] latitude 
     real(FAdoxy) :: lon        ! [deg] longitude
     real(FAdoxy) :: alt_bottom_from_geoid ! [m] bottom alt of this range gate
     real(FAdoxy) :: alt_top_from_geoid    ! [m]    top alt of this range gate

     ! obsolete ? (seems not used)
     real(FAdoxy) :: obs_signal_level ! signal level as observed

     ! copied L1B US items
     integer(IntAuc) :: Data_Quality_Flag       ! 8 bits flag 
     real(FAdoxy)    :: Useful_Signal_Channel_A ! PixelLevel
     real(FAdoxy)    :: Useful_Signal_Channel_B ! PixelLevel

     ! copied L1B PCD items;
     ! The original L1B values are set to -1.0 if missing
     ! but here this should already have been translated to our
     ! own missing_indicator_FAdoxy
     real(FAdoxy) :: Rayleigh_snr_channel_A
     real(FAdoxy) :: Rayleigh_snr_channel_B

     !
     ! copied AMD items (or missing if they failed InputScreening)
     !
     real(FAdoxy) :: p ! [Pa]  value in the centre of the range-bin
     real(FAdoxy) :: T ! [K]   value in the centre of the range-bin
     real(FAdoxy) :: u ! [m/s] value in the centre of the range-bin
     real(FAdoxy) :: v ! [m/s] value in the centre of the range-bin
     !
     ! generated intermediate data
     !
     ! the first and last mie range-bins that overlap 
     ! with this rayleigh range-bin (in case they have different definitions)
     ! (usefull during estimation of Mie contamination)
     integer(IntAs) :: first_mie_rangebin
     integer(IntAs) :: last_mie_rangebin
     !
     real(FAdoxy) :: alt_vcog_from_geoid
     real(FAdoxy) :: satrange_vcog
     real(FAdoxy) :: IncAngle_vcog
     real(FAdoxy) :: calc_mol_backscatter ! can be calculated from P and T
     real(FAdoxy) :: calc_mol_extinction  ! can be calculated from P and T
     real(FAdoxy) :: attenuation_above
     real(FAdoxy) :: attenuation_this_bin
     real(FAdoxy) :: extinction
     real(FAdoxy) :: selected_scattering_ratio
     ! save the method used to determine the scattering_ratio
     integer(IntAuc) :: Applied_ScatRatio_Method

     ! results from the Optical Properties algorithm by G.J. Marseille
     real(FAdoxy) :: extinction_iterative
     real(FAdoxy) :: scattering_ratio_iterative
     logical      :: Xtalk_detected
     !real(FAdoxy) :: layer_size    ! Layer_Bin_fraction(i)*rangegate_size(i)*cos_incidence_angle
     real(FAdoxy) :: layer_top     ! Layer_Loc(r,1) = layer_top = bin_center + 0.5_r8_*layer_size(r)
     real(FAdoxy) :: layer_bottom  ! Layer_Loc(r,2) = layer_bottom = bin_center - 0.5_r8_*layer_size(r)
     !integer :: layer_cost   ! Flag(r,3) = Flag_Cost
     integer ::  layer_nbins  ! Flag(r,1) = nbins
     integer ::  layer_method ! Flag(r,2) = Flag_Method
     real(FAdoxy) :: tau_aerosol_rangegate ! old name: tau_aerosol_rangegate_2d
     real(FAdoxy) :: tau_layer_bin         ! old name: tau_layer_bin_2d
     !
     integer      :: class ! classification result
     ! can be: cloud, no_cloud (later also: dust? or others?)
     real(FAdoxy) :: weight 

     ! keep a reference to which L2B windResult ID this rangebin for this
     ! measurement was assigned
     integer(IntAul) :: Which_L2B_wind_result_id

  END TYPE RayleighRangeGateType
     !  #]

  TYPE RayleighMeasurementType ! meas. level profile data
     !  #[
     TYPE(RayleighRangeGateType), dimension(N_range_gates) :: RangeGate
     real(FAdoxy) :: ref_pulses_A_spectr_count ! as defined in L1B Meas ADS
     real(FAdoxy) :: ref_pulses_B_spectr_count ! as defined in L1B Meas ADS
     real(FAdoxy) :: ref_pulses_A_SNR
     real(FAdoxy) :: ref_pulses_B_SNR

     !
  END TYPE RayleighMeasurementType
     !  #]

  TYPE AMD_Matchup_Result_Type ! Aux.Met. data
     !  #[
     ! AMD profile that matches best with the current measurement
     ! both in distance and time
     integer :: matching_AMD_profile ! AMD profile number
     integer :: matchup_QC           ! remembers reason for failure
     real(FAdoxy) :: distance ! [km]
     real(FAdoxy) :: time_difference ! [s]
  END type AMD_Matchup_Result_Type
     !  #]

  TYPE Meas_Level_Data_Type
     !  #[
     ! this one is imported from l2b_meas_pcd_ads !
     TYPE(L1B_Input_Screening_Type) :: L1B_Input_Screening
     !
     TYPE(BRC_Level_Data_Type)      :: copied_BRC_level_data
     TYPE(MieMeasurementType)       :: MieMeas
     TYPE(RayleighMeasurementType)  :: RayleighMeas
     real(FAdoxy)                   :: AOCS_LOS_Velocity  ! [m/s]
     TYPE(AMD_Matchup_Result_Type)  :: AMD_Matchup_Result
     TYPE(DateTimeType) :: meas_centroid_datetime ! UTC
     !
     ! for each channel highest range_bin in which ground was detected
     ! (to be derived from Ground_Bin_Properties in l1b_gwd_ads.F90)
     integer :: surface_range_bin_mie
     integer :: surface_range_bin_rayleigh
     !
     real(FAdoxy) :: laser_energy_per_measurement ! [mJ]
     !
     integer :: nr_of_pulses ! in each measurement
     integer :: Which_L1B_BRC                  ! refers to input L1B file
     integer :: Which_L1B_Meas_within_this_BRC ! refers to input L1B file

  END type Meas_Level_Data_Type
     !  #]

  TYPE MieWindResultType ! range bin wind result data
     !  #[
     ! unique L2B wind result id for this L1B file
     integer(IntAul) :: wind_result_id

     ! store the range bin number this wind result belongs to
     integer :: which_range_bin
     ! note1: if we ever decide to do vertical accumulations as well
     !        this parameter becomes ambiguous. In that case just fill
     !        it with a code like '99' which signals that this range_bin
     !        value should not be used. Any algorithm (plotting or other)
     !        that needs a range_bin index should retrieve it from
     !        the measurement map information in this case.
     ! note2: also if we ever decide that we wish to combine different
     !        rangebins on both sides of a rangebin definition change,
     !        than this parameter becomes confusing.
     !        A similar solution is possible in that case.
     !
     integer :: observation_type ! cloud/no_cloud etc.
     !
     ! generated intermediate observation scale data
     !
     ! elements describing the start/cog/stop geolocation, for which
     ! the hlos for this observation is determined
     !
     ! vertical properties
     real(FAdoxy) :: alt_bottom_from_geoid ! [m] bottom alt. of this range gate
     real(FAdoxy) :: alt_vcog_from_geoid   ! [m] vert. center of gravity 
     real(FAdoxy) :: alt_top_from_geoid    ! [m] top alt. of this range gate
     !
     real(FAdoxy) :: satrange_bottom ! [m] satellite-to-rangebin
     real(FAdoxy) :: satrange_vcog   ! [m] satellite-to-rangebin
     real(FAdoxy) :: satrange_top    ! [m] satellite-to-rangebin
     
     ! horizontal/time properties
     real(FAdoxy) :: lat_start  ! [deg]
     real(FAdoxy) :: lat_cog    ! [deg]
     real(FAdoxy) :: lat_stop   ! [deg]
     real(FAdoxy) :: lon_start  ! [deg]
     real(FAdoxy) :: lon_cog    ! [deg]
     real(FAdoxy) :: lon_stop   ! [deg]
     TYPE(DateTimeType) :: datetime_start
     TYPE(DateTimeType) :: datetime_cog
     TYPE(DateTimeType) :: datetime_stop

     ! these next 4 are cog values for the current obs
     ! so they may be different for different rangebins 
     ! within the same observation/profile!
     real(FAdoxy) :: lat_of_DEM_intersection ! [deg N]
     real(FAdoxy) :: lon_of_DEM_intersection ! [deg E]
     real(FAdoxy) :: alt_of_DEM_intersect_from_geoid ! [m]
     real(FAdoxy) :: Geoid_Separation        ! [m]

     ! these are averages or cog values for the current obs
     real(FAdoxy) :: AziAngle
     real(FAdoxy) :: IncAngle_Bottom
     real(FAdoxy) :: IncAngle_VCOG
     real(FAdoxy) :: IncAngle_Top
     real(FAdoxy) :: LOS_Sat_Velocity
     real(FAdoxy) :: hlos_error ! = ?? Mie_Error_Quantifier
     real(FAdoxy) :: SNR
     real(FAdoxy) :: SNR_threshold_to_apply
!not yet filled:
     real(FAdoxy) :: Extinction ! (ACCUMULATION AVERAGE!)
!not yet filled:
     real(FAdoxy) :: Scattering_Ratio ! (ACCUMULATION AVERAGE!)
     real(FAdoxy) :: Integration_Length ! [km]
     real(FAdoxy) :: ground_corr_velocity
     logical      :: Validity_Flag
     ! flag definitions for these 3 flagfields is summarised 
     ! in l2b_mie_wind_pcd_ads.F90
     integer(IntAuc) :: flags1
     integer(IntAuc) :: flags2
     integer(IntAuc) :: flags3
     integer      :: meas_index_cog_int_in_group

     ! nr used to construct this observation for this group
     integer(IntAus) :: N_Meas_in_class

     ! the Mie core fitting results
     real(FAdoxy) :: RefPulse_Fitting_Amplitude
     real(FAdoxy) :: RefPulse_Fitting_Residual
     real(FAdoxy) :: RefPulse_Fitting_Offset
     real(FAdoxy) :: RefPulse_Fitting_FWHM
     real(FAdoxy) :: Fitting_Amplitude ! meas. accumulation result
     real(FAdoxy) :: Fitting_Residual
     real(FAdoxy) :: Fitting_Offset
     real(FAdoxy) :: Fitting_FWHM

     ! the final result of the L2B processor: the hlos wind component
     real(FAdoxy) :: hlos_cog

     ! define a pointer to create a simple linked list of wind results
     type(MieWindResultType), pointer :: next_wind_result
     
  END TYPE MieWindResultType

     !  #]

  TYPE MieWindResultPointer ! an extra layer to allow an array of pointers
     TYPE(MieWindResultType), pointer :: wind_result
  END TYPE MieWindResultPointer

  TYPE MieProfileType ! profile data
     !  #[
     ! unique L2B profile id for this L1B file
     integer(IntAul) :: profile_id
     integer :: num_winds_in_profile
     TYPE(MieWindResultPointer), dimension(N_range_gates) :: wrp
     TYPE(MieProfileType), pointer :: next_profile
  END TYPE MieProfileType
     !  #]

  TYPE RayleighWindResultType ! range bin wind result data
     !  #[
     ! unique L2B wind result id for this L1B file
     integer(IntAul) :: wind_result_id
     
     ! store the range bin number this wind result belongs to
     integer :: which_range_bin
     !
     integer :: observation_type ! cloud/no_cloud etc.
     !
     ! generated intermediate observation scale data
     !
     ! elements describing the start/cog/stop geolocation, for which
     ! the hlos for this observation is determined
     !
     ! vertical properties
     real(FAdoxy) :: alt_bottom_from_geoid ! [m] bottom alt. of this range gate
     real(FAdoxy) :: alt_vcog_from_geoid   ! [m] vert. center of gravity 
     real(FAdoxy) :: alt_top_from_geoid    ! [m] top alt. of this range gate
     !
     real(FAdoxy) :: satrange_bottom ! [m] satellite-to-rangebin
     real(FAdoxy) :: satrange_vcog   ! [m] satellite-to-rangebin
     real(FAdoxy) :: satrange_top    ! [m] satellite-to-rangebin

     ! horizontal/time properties
     real(FAdoxy) :: lat_start  ! [deg]
     real(FAdoxy) :: lat_cog    ! [deg]
     real(FAdoxy) :: lat_stop   ! [deg]
     real(FAdoxy) :: lon_start  ! [deg]
     real(FAdoxy) :: lon_cog    ! [deg]
     real(FAdoxy) :: lon_stop   ! [deg]
     TYPE(DateTimeType) :: datetime_start
     TYPE(DateTimeType) :: datetime_cog
     TYPE(DateTimeType) :: datetime_stop

     ! these next 4 are cog values for the current obs
     ! so they may be different for different rangebins 
     ! within the same observation/profile!
     real(FAdoxy) :: lat_of_DEM_intersection ! [deg N]
     real(FAdoxy) :: lon_of_DEM_intersection ! [deg E]
     real(FAdoxy) :: alt_of_DEM_intersect_from_geoid ! [m]
     real(FAdoxy) :: Geoid_Separation        ! [m]

     ! these are averages or center values for the current obs
     real(FAdoxy) :: AziAngle
     real(FAdoxy) :: IncAngle_Bottom
     real(FAdoxy) :: IncAngle_VCOG
     real(FAdoxy) :: IncAngle_Top
     real(FAdoxy) :: LOS_Sat_Velocity
     real(FAdoxy) :: hlos_error ! = ?? Rayleigh_Error_Quantifier
     real(FAdoxy) :: dhlos_dp
     real(FAdoxy) :: dhlos_dT
     real(FAdoxy) :: dhlos_drho
     real(FAdoxy) :: rho
     real(FAdoxy) :: Integration_Length ! [km]
     real(FAdoxy) :: ground_corr_velocity
     logical      :: Validity_Flag
     integer(IntAuc) :: flags1
     integer(IntAuc) :: flags2
     integer(IntAuc) :: flags3
     integer      :: meas_index_cog_int_in_group

     ! nr used to construct this observation for this group
     ! (filled in Classification/construct_obs.F90)
     integer(IntAus) :: N_Meas_in_class

     ! elements describing the reference temperature and pressure,
     ! as used for Rayleigh-Brillouin correction of the hlos
     real(FAdoxy) :: T_ref
     real(FAdoxy) :: p_ref

     ! the final result of the L2B processor: the hlos wind component
     real(FAdoxy) :: hlos_cog

     ! define a pointer to create a simple linked list of wind results
     type(RayleighWindResultType), pointer :: next_wind_result

  END TYPE RayleighWindResultType
     !  #]

  TYPE RayleighWindResultPointer ! an extra layer to allow an array of pointers
     TYPE(RayleighWindResultType), pointer :: wind_result
  END type RayleighWindResultPointer

  TYPE RayleighProfileType ! profile data
     !  #[
     ! unique L2B profile id for this L1B file
     integer(IntAul) :: profile_id
     integer :: num_winds_in_profile
     TYPE(RayleighWindResultPointer), dimension(N_range_gates) :: wrp
     TYPE(RayleighProfileType), pointer :: next_profile
  END TYPE RayleighProfileType
     !  #]

  TYPE Mie_Group_Results_Type
     !  #[ group definition
     ! unique L2B profile id for this L1B file
     integer :: group_result_id
     integer :: first_Meas
     integer :: last_Meas
     integer :: reason_to_end_this_group
     integer :: rangebin_causing_group_to_end

     integer :: nr_of_wind_results
     TYPE(MieWindResultType), pointer :: first_wind_result
     TYPE(MieWindResultType), pointer :: last_wind_result

     integer :: nr_of_profiles
     TYPE(MieProfileType), pointer :: first_profile
     TYPE(MieProfileType), pointer :: last_profile
  END type Mie_Group_Results_Type
     !  #]

  TYPE Rayleigh_Group_Results_Type
     !  #[ group definition
     ! unique L2B profile id for this L1B file
     integer :: group_result_id
     integer :: first_Meas
     integer :: last_Meas
     integer :: reason_to_end_this_group
     integer :: rangebin_causing_group_to_end

     ! some calibration results from optical properties code for this group
     real(FAdoxy) :: calibration_and_solid_angle
     real(FAdoxy) :: FP_On_Upper_Bin_mean
     real(FAdoxy) :: FP_On_Upper_Bin_stdv
     
     integer :: nr_of_wind_results
     TYPE(RayleighWindResultType), pointer :: first_wind_result
     TYPE(RayleighWindResultType), pointer :: last_wind_result

     integer :: nr_of_profiles
     TYPE(RayleighProfileType), pointer :: first_profile
     TYPE(RayleighProfileType), pointer :: last_profile
  END type Rayleigh_Group_Results_Type
     !  #]

  TYPE WorkingDataType ! struct to hold both meas. and obs. level data
     !  #[

     ! Contains numbers that are constant for a given L1B input file
     TYPE(L1B_File_Level_Data_Type) :: L1B_File_Level_Data

     ! data structures to store results for each AMD profile
     ! (i.e. AMD InputScreening)

     integer :: nr_of_AMD_profiles
     TYPE(AMD_InputScreeningType), dimension(:), pointer :: AMD_InputScreening

     ! data structures to store results on the L1B  measurement level
     ! (i.e. a copy all needed L1B input data, 
     !  the L1B InputScreening results, 
     !  and the L2B measurement classification results)
     integer :: total_nr_of_meas_in_L1B_file
     TYPE(Meas_Level_Data_Type), dimension(:), pointer :: Meas_Level_Data

     !integer :: nr_of_Mie_groups
     !TYPE(Group_Definition_Type), &
     !     dimension(:), pointer :: Mie_Group_Definition
     !integer :: nr_of_Rayleigh_groups
     !TYPE(Group_Definition_Type), &
     !     dimension(:), pointer :: Rayleigh_Group_Definition

     ! temporary structure, to be removed again once the L2B results
     ! are stored at wind-result level
     integer :: nr_of_Mie_groups
     integer :: nr_of_Rayleigh_groups
     TYPE(Mie_Group_Results_Type),&
          dimension(:), pointer :: Mie_Group_Results
     TYPE(Rayleigh_Group_Results_Type),&
          dimension(:), pointer :: Rayleigh_Group_Results

     ! highest used value for grouping_result_id
     integer :: last_used_mie_group_result_id
     integer :: last_used_rayl_group_result_id
     
     ! highest used value for (mie/rayleigh) wind_result_id
     ! (accumulated over all profiles)
     integer(IntAul) :: last_used_mie_wind_result_id
     integer(IntAul) :: last_used_rayl_wind_result_id
 
     ! highest used value for (mie/rayleigh) profile_id
     integer(IntAul) :: last_used_mie_profile_id
     integer(IntAul) :: last_used_rayl_profile_id

  END TYPE WorkingDataType
     !  #]

  !  #]
  !  #[ Module interface
  !     everything is public in this module
  !  #]
contains
  !---------------------------------------------
  subroutine Init_Mie_Core_Pars(Mie_Core_Pars)
    !  #[
    type(Mie_Core_Pars_Type), intent(out) :: Mie_Core_Pars

    Mie_Core_Pars%SNR_threshold               = missing_indicator_FAdoxy
    Mie_Core_Pars%start_FWHM                  = missing_indicator_FAdoxy
    Mie_Core_Pars%residual_error_threshold    = missing_indicator_FAdoxy
    Mie_Core_Pars%max_iterations_Lorentz_fit  = 0
    Mie_Core_Pars%FWHM_upper_threshold        = missing_indicator_FAdoxy
    Mie_Core_Pars%FWHM_lower_threshold        = missing_indicator_FAdoxy
    Mie_Core_Pars%peak_height_upper_threshold = missing_indicator_FAdoxy
    Mie_Core_Pars%peak_height_lower_threshold = missing_indicator_FAdoxy
    Mie_Core_Pars%peak_location_threshold     = missing_indicator_FAdoxy
    Mie_Core_Pars%nonlinear_opt_threshold     = missing_indicator_FAdoxy
    Mie_Core_Pars%max_iterations_nonlin_opt   = 0
    Mie_Core_Pars%num_spectral_sub_samples    = 0

  end subroutine Init_Mie_Core_Pars
    !  #]
  subroutine Print_Mie_Core_Pars(Mie_Core_Pars, prefix, error_flag)
    !  #[
    type(Mie_Core_Pars_Type), intent(in)  :: Mie_Core_Pars ! input
    character(len=*),         intent(in)  :: prefix        ! input
    integer,                  intent(out) :: error_flag    ! output

    call AsciiWrite_MieCorePars(Mie_Core_Pars, fileunit_stdout, &
                                prefix, error_flag)

  end subroutine Print_Mie_Core_Pars
    !  #]
  subroutine AsciiWrite_MieCorePars(Mie_Core_Pars, fileunit, &
                                    prefix, error_flag)
    !  #[
    type(Mie_Core_Pars_Type), intent(in)  :: Mie_Core_Pars ! input
    integer,                  intent(in)  :: fileunit      ! input
    character(len=*),         intent(in)  :: prefix        ! input
    integer,                  intent(out) :: error_flag    ! output

    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=maxlen_IntAuc)      :: str_IntAuc
    character(len=maxlen_IntAul)      :: str_IntAul

    ! init
    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Mie_Core_Pars%SNR_threshold,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%SNR_threshold               = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Core_Pars%start_FWHM,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_FWHM                  = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Core_Pars%residual_error_threshold,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%residual_error_threshold    = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAuc_or_missing(Mie_Core_Pars%max_iterations_Lorentz_fit,&
                              str_IntAuc,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%max_iterations_Lorentz_fit  = "//trim(str_IntAuc)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Mie_Core_Pars%FWHM_upper_threshold, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%FWHM_upper_threshold        = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Core_Pars%FWHM_lower_threshold, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%FWHM_lower_threshold        = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Core_Pars%peak_height_upper_threshold, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%peak_height_upper_threshold = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Core_Pars%peak_height_lower_threshold, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%peak_height_lower_threshold = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Core_Pars%peak_location_threshold, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%peak_location_threshold     = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(Mie_Core_Pars%nonlinear_opt_threshold, &
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nonlinear_opt_threshold     = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call SetIntAul_or_missing(Mie_Core_Pars%max_iterations_nonlin_opt,&
                              str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%max_iterations_nonlin_opt   = "//trim(str_IntAul)

    call SetIntAul_or_missing(Mie_Core_Pars%num_spectral_sub_samples,&
                              str_IntAul,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%num_spectral_sub_samples    = "//trim(str_IntAul)

    return

999 print *,"ERROR in AsciiWrite_MieCorePars"
    print *,"error while writing to outputfile with fileunit: ",fileunit
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_MieCorePars
    !  #]
  !---------------------------------------------
  subroutine Init_L1B_File_Level_Data(L1B_File_Level_Data)
    !  #[
    type(L1B_File_Level_Data_Type), intent(out) :: L1B_File_Level_Data

    nullify(L1B_File_Level_Data%mie_meas_nonlin_correct_data)
    nullify(L1B_File_Level_Data%mie_intref_nonlin_correct_data)
    L1B_File_Level_Data%Frequency_to_Wind_Factor = missing_indicator_FAdoxy

    call Init_Err_Quant(L1B_File_Level_Data%Error_Quantifiers)

    L1B_File_Level_Data%Tripod_Obscur_Corr(:) = missing_indicator_FAdoxy

    L1B_File_Level_Data%Mie_Ref_Pulse_Zero_Freq     = missing_indicator_FAdoxy
    L1B_File_Level_Data%Mie_Meas_Zero_Freq          = missing_indicator_FAdoxy
    L1B_File_Level_Data%Ref_Pulse_Mean_Sensitivity  = missing_indicator_FAdoxy
    L1B_File_Level_Data%Meas_Mean_Sensitivity       = missing_indicator_FAdoxy

    L1B_File_Level_Data%Mie_Radiometric_Gain = missing_indicator_FAdoxy
    L1B_File_Level_Data%Ray_Radiometric_Gain = missing_indicator_FAdoxy

    L1B_File_Level_Data%Rayleigh_Slope_OffNadir     = missing_indicator_FAdoxy
    L1B_File_Level_Data%Mie_Slope_OffNadir          = missing_indicator_FAdoxy
    L1B_File_Level_Data%Rayleigh_Slope_Nadir        = missing_indicator_FAdoxy
    L1B_File_Level_Data%Mie_Slope_Nadir             = missing_indicator_FAdoxy
    L1B_File_Level_Data%Zero_Reference_Range_OffNadir = missing_indicator_FAdoxy
    L1B_File_Level_Data%Zero_Reference_Range_Nadir   = missing_indicator_FAdoxy


    call Init_Mie_Core_Pars(L1B_File_Level_Data%Mie_Core_Pars_To_Use)
    call Init_Mie_Core_Pars(L1B_File_Level_Data%Mie_Core_Pars_To_Use_rp)

  end subroutine Init_L1B_File_Level_Data
    !  #]
  subroutine Print_L1B_File_Level_Data(L1B_File_Level_Data, prefix, &
                                       PrintAll, error_flag)
    !  #[
    type(L1B_File_Level_Data_Type), intent(in)  :: L1B_File_Level_Data ! input
    character(len=*),               intent(in)  :: prefix         ! input
    logical,                        intent(in)  :: PrintAll       ! input
    integer,                        intent(out) :: error_flag     ! output

    call AsciiWrite_L1B_File_Level_Data(L1B_File_Level_Data, fileunit_stdout, &
                                        prefix, PrintAll, error_flag)

  end subroutine Print_L1B_File_Level_Data
    !  #]
  subroutine AsciiWrite_L1B_File_Level_Data(L1B_File_Level_Data, fileunit, &
                                            prefix, PrintAll, error_flag)
    !  #[
    type(L1B_File_Level_Data_Type), intent(in)  :: L1B_File_Level_Data ! input
    integer,                        intent(in)  :: fileunit       ! input
    character(len=*),               intent(in)  :: prefix         ! input
    logical,                        intent(in)  :: PrintAll       ! input
    integer,                        intent(out) :: error_flag     ! output

    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    integer                        :: i,s,step
    character(len=6)               :: str_cntr

    ! init
    error_flag = no_error

    if (associated(L1B_File_Level_Data%mie_meas_nonlin_correct_data)) then
       call AsciiWriteProfile(&
            L1B_File_Level_Data%mie_meas_nonlin_correct_data,&
            fileunit, trim(prefix)//"%mie_meas_nonlin_correct_data",&
            PrintAll=.true., error_flag=error_flag)
       if (error_flag .ne. no_error) return
    else
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "%mie_meas_nonlin_correct_data(:)   [seems not associated]"
    end if

    if (associated(L1B_File_Level_Data%mie_intref_nonlin_correct_data)) then
       call AsciiWriteProfile(&
            L1B_File_Level_Data%mie_intref_nonlin_correct_data,&
            fileunit, trim(prefix)//"%mie_intref_nonlin_correct_data",&
            PrintAll=.true., error_flag=error_flag)
       if (error_flag .ne. no_error) return
    else
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "%mie_intref_nonlin_correct_data(:) [seems not associated]"
    end if

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(L1B_File_Level_Data%Frequency_to_Wind_Factor,&
                                str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Frequency_to_Wind_Factor        = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call AsciiWrite_Err_Quant(L1B_File_Level_Data%Error_Quantifiers, fileunit, &
         prefix=trim(prefix)//"%Error_Quantifiers", error_flag=error_flag)
    if (error_flag .ne. no_error) return

    write(fileunit,"(a)",err=999) "REALACC(12)"

    s = size(L1B_File_Level_Data%Tripod_Obscur_Corr)
    IF (PrintAll .or. (s .le. 1)) THEN
       step=1
    ELSE
       step = s - 1
    END IF
    DO i=1,s,step
       write(str_cntr,"(i6.6)",err=998) i
       call SetFAdoFull_or_Missing(L1B_File_Level_Data%Tripod_Obscur_Corr(i),&
                                   str_FAdoxy,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Tripod_Obscur_Corr("//trim(str_cntr)//&
            ") = "//trim(str_FAdoxy)
    END DO

    call SetFAdoFull_or_Missing(L1B_File_Level_Data%Mie_Ref_Pulse_Zero_Freq,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Ref_Pulse_Zero_Freq = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(L1B_File_Level_Data%Mie_Meas_Zero_Freq,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Meas_Zero_Freq = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(L1B_File_Level_Data%Ref_Pulse_Mean_Sensitivity,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ref_Pulse_Mean_Sensitivity = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(L1B_File_Level_Data%Meas_Mean_Sensitivity,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Meas_Mean_Sensitivity = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(L1B_File_Level_Data%Mie_Radiometric_Gain,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Radiometric_Gain = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(L1B_File_Level_Data%Ray_Radiometric_Gain,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Ray_Radiometric_Gain = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(L1B_File_Level_Data%Rayleigh_Slope_OffNadir,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_Slope_OffNadir = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(L1B_File_Level_Data%Mie_Slope_OffNadir,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Slope_OffNadir = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(L1B_File_Level_Data%Rayleigh_Slope_Nadir,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_Slope_Nadir = "//trim(str_FAdoxy)
    
    call SetFAdoFull_or_Missing(L1B_File_Level_Data%Mie_Slope_Nadir,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Slope_Nadir = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(L1B_File_Level_Data%Zero_Reference_Range_OffNadir,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Zero_Reference_Range_OffNadir = "//trim(str_FAdoxy)
    
    call SetFAdoFull_or_Missing(L1B_File_Level_Data%Zero_Reference_Range_Nadir,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Zero_Reference_Range_Nadir = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call AsciiWrite_MieCorePars(L1B_File_Level_Data%Mie_Core_Pars_To_Use, &
         fileunit, &
         prefix=trim(prefix)//"%Mie_Core_Pars_To_Use", error_flag=error_flag)
    if (error_flag .ne. no_error) return

    call AsciiWrite_MieCorePars(L1B_File_Level_Data%Mie_Core_Pars_To_Use_rp, &
         fileunit, &
         prefix=trim(prefix)//"%Mie_Core_Pars_To_Use_rp", error_flag=error_flag)
    if (error_flag .ne. no_error) return

    return

998 print *,"conversion error in AsciiWrite_L1B_File_Level_Data:"
    print *,"could not convert the counter ",i," to a string .."
    error_flag = error_writing_file
    return

999 print *,"ERROR in AsciiWrite_L1B_File_Level_Data"
    print *,"error while writing to outputfile with fileunit: ",fileunit
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_L1B_File_Level_Data
    !  #]
  subroutine Delete_L1B_File_Level_Data(L1B_File_Level_Data, error_flag)
    !  #[
    type(L1B_File_Level_Data_Type), &
         intent(inout) :: L1B_File_Level_Data ! to be deleted
    integer, intent(out) :: error_flag
    
    error_flag = no_error
    if (associated(L1B_File_Level_Data%mie_meas_nonlin_correct_data)) then
       call delete_profile(L1B_File_Level_Data%mie_meas_nonlin_correct_data,&
                           error_flag)
       deallocate(L1B_File_Level_Data%mie_meas_nonlin_correct_data)
    end if

    if (associated(L1B_File_Level_Data%mie_intref_nonlin_correct_data)) then
       call delete_profile(L1B_File_Level_Data%mie_intref_nonlin_correct_data,&
                           error_flag)
       deallocate(L1B_File_Level_Data%mie_intref_nonlin_correct_data)
    end if

  end subroutine Delete_L1B_File_Level_Data
    !  #]
  !---------------------------------------------
  subroutine Init_AMD_InputScreening(AMD_InputScreening)
    !  #[
    type(AMD_InputScreeningType), intent(out) :: AMD_InputScreening

    call InitDateTime(AMD_InputScreening%profile_datetime)
    AMD_InputScreening%valid_profile    = .true.
    AMD_InputScreening%detected_problem = AMD_no_problem_detected

  end subroutine Init_AMD_InputScreening
    !  #]
  subroutine Print_AMD_InputScreening(AMD_InputScreening, &
                                      prefix, error_flag)
    !  #[
    type(AMD_InputScreeningType), intent(in)  :: AMD_InputScreening
    character(len=*),             intent(in)  :: prefix         ! input
    integer,                      intent(out) :: error_flag     ! output

    call AsciiWrite_AMD_InputScreening(AMD_InputScreening, fileunit_stdout, &
                                       prefix, error_flag)

  end subroutine Print_AMD_InputScreening
    !  #]
  subroutine AsciiWrite_AMD_InputScreening(AMD_InputScreening, fileunit, &
                                           prefix, error_flag)
    !  #[
    type(AMD_InputScreeningType), intent(in)  :: AMD_InputScreening
    integer,                      intent(in)  :: fileunit       ! input
    character(len=*),             intent(in)  :: prefix         ! input
    integer,                      intent(out) :: error_flag     ! output

    ! local variable
    character(len=maxlen_DateTime_KVT) :: DateTime_KVT

    ! init
    error_flag = no_error

    DateTime_KVT = Construct_KVT_DateTime(AMD_InputScreening%profile_datetime)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%profile_datetime   = "//trim(DateTime_KVT)

    if (AMD_InputScreening%valid_profile) then
       write(fileunit,"(a)",err=999) trim(prefix)//"%valid_profile = .true."
    else
       write(fileunit,"(a)",err=999) trim(prefix)//"%valid_profile = .false."
    end if

    ! todo: add a little function to convert this code to a string
    if (AMD_InputScreening%detected_problem .eq. AMD_no_problem_detected) then
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%detected_problem = AMD_no_problem_detected"
    else if (AMD_InputScreening%detected_problem .eq. &
             AMD_missingdata_halfway_profile) then
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%detected_problem = AMD_missingdata_halfway_profile"
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%detected_problem = <UNKNOWN CODE>"
    end if

    return

999 print *,"ERROR in AsciiWrite_AMD_InputScreening"
    print *,"error while writing to outputfile with fileunit: ",fileunit
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_AMD_InputScreening
    !  #]
  !---------------------------------------------
  subroutine Init_BRC_level_data(BRC_level_data)
    !  #[

    TYPE(BRC_Level_Data_Type), intent(out) :: BRC_level_data ! output

    call InitDateTime(BRC_level_data%start_of_obs_datetime)
    BRC_level_data%lat_of_DEM_intersection = missing_indicator_FAdoxy
    BRC_level_data%lon_of_DEM_intersection = missing_indicator_FAdoxy
    BRC_level_data%alt_of_DEM_intersect_from_geoid = missing_indicator_FAdoxy
    BRC_level_data%Geoid_Separation        = missing_indicator_FAdoxy
    
    BRC_level_data%Mie_ground_corr_velocity       = missing_indicator_FAdoxy
    BRC_level_data%Rayleigh_ground_corr_velocity  = missing_indicator_FAdoxy
    BRC_level_data%Mie_grnd_corr_wght_factor      = missing_indicator_FAdoxy
    BRC_level_data%Rayleigh_grnd_corr_wght_factor = missing_indicator_FAdoxy
    BRC_level_data%Rayl_Corr_With_Mie_Wght_Factor = missing_indicator_FAdoxy
    BRC_level_data%Mie_Harmonic_Corr_Factor       = missing_indicator_FAdoxy
    BRC_level_data%Rayl_Harmonic_Corr_Factor      = missing_indicator_FAdoxy
    BRC_level_data%Rayl_Corr_With_MH_Wght_Factor  = missing_indicator_FAdoxy
    BRC_level_data%Mie_Rayl_Correction_Offset     = missing_indicator_FAdoxy
    BRC_level_data%HBE_Mie_grnd_corr_vel          = missing_indicator_FAdoxy
    BRC_level_data%HBE_Rayl_grnd_corr_vel         = missing_indicator_FAdoxy
    BRC_level_data%Mie_ch_tot_zero_wind_corr      = missing_indicator_FAdoxy
    BRC_level_data%Rayl_ch_tot_zero_wind_corr     = missing_indicator_FAdoxy

    BRC_level_data%Measurement_Length = missing_indicator_FAdoxy

  end subroutine Init_BRC_level_data
    !  #]
  subroutine Print_BRC_level_data(BRC_level_data,prefix,error_flag)
    !  #[
    TYPE(BRC_Level_Data_Type), intent(in)  :: BRC_level_data ! input
    character(len=*),          intent(in)  :: prefix         ! input
    integer,                   intent(out) :: error_flag     ! output

    call AsciiWrite_BRC_level_data(BRC_level_data,fileunit_stdout,&
                                   prefix,error_flag)

  end subroutine Print_BRC_level_data
    !  #]
  subroutine AsciiWrite_BRC_level_data(BRC_level_data,fileunit,&
                                       prefix,error_flag)
    !  #[
    TYPE(BRC_Level_Data_Type), intent(in)  :: BRC_level_data ! input
    integer,                   intent(in)  :: fileunit       ! input
    character(len=*),          intent(in)  :: prefix         ! input
    integer,                   intent(out) :: error_flag     ! output
    
    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=maxlen_DateTime_KVT) :: DateTime_KVT

    ! init
    error_flag = no_error

    DateTime_KVT = Construct_KVT_DateTime(BRC_level_data%start_of_obs_datetime)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%start_of_obs_datetime   = "//trim(DateTime_KVT)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(BRC_level_data%lat_of_DEM_intersection,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lat_of_DEM_intersection = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(BRC_level_data%lon_of_DEM_intersection,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lon_of_DEM_intersection = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(BRC_level_data%alt_of_DEM_intersect_from_geoid,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%alt_of_DEM_intersect_from_geoid = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(BRC_level_data%Geoid_Separation,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Geoid_Separation = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(BRC_level_data%Mie_ground_corr_velocity,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_ground_corr_velocity = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(BRC_level_data%Rayleigh_ground_corr_velocity,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_ground_corr_velocity = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(BRC_level_data%Mie_grnd_corr_wght_factor,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_grnd_corr_wght_factor = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(BRC_level_data%Rayleigh_grnd_corr_wght_factor,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayleigh_grnd_corr_wght_factor = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(BRC_level_data%Rayl_Corr_With_Mie_Wght_Factor,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayl_Corr_With_Mie_Wght_Factor = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(BRC_level_data%Mie_Harmonic_Corr_Factor,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Harmonic_Corr_Factor = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(BRC_level_data%Rayl_Harmonic_Corr_Factor,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayl_Harmonic_Corr_Factor = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(BRC_level_data%Rayl_Corr_With_MH_Wght_Factor,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayl_Corr_With_MH_Wght_Factor = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(BRC_level_data%Mie_Rayl_Correction_Offset,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_Rayl_Correction_Offset = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(BRC_level_data%HBE_Mie_grnd_corr_vel,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%HBE_Mie_grnd_corr_vel = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(BRC_level_data%HBE_Rayl_grnd_corr_vel,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%HBE_Rayl_grnd_corr_vel = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(BRC_level_data%Mie_ch_tot_zero_wind_corr,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_ch_tot_zero_wind_corr = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(BRC_level_data%Rayl_ch_tot_zero_wind_corr,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Rayl_ch_tot_zero_wind_corr = "//trim(str_FAdoxy)
    
    call SetFAdoFull_or_Missing(BRC_level_data%Measurement_Length, &
                                str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Measurement_Length        = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return

999 print *,"ERROR in AsciiWriteMieRangeGate"
    print *,"error while writing to outputfile with fileunit: ",fileunit
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_BRC_level_data
    !  #]
  !---------------------------------------------
  ! see also a similar routine in meas_map.F90
  function Which_L2B_id_to_Char(Which_L2B_id) result(c)
    !  #[
    integer,          intent(in) :: Which_L2B_id ! input
    character(len=1)             :: c            ! result

    ! copy the numerical value to a 1 digit string

    ! for values between 0-9 the digit is printed.
    ! for larger values characters 'A' through 'Z' are printed
    ! for even larger values characters 'a' through 'z' are printed
    ! if we have more than 61 wind results per group a '?' is 
    ! returned.

    c = ' '
    IF ( (which_L2B_id .ge. 0) .and. &
         (which_L2B_id .le. 9)       ) THEN
       c = achar(ichar('0')+which_L2B_id)
       !write(c,"(i1)") which_L2B_id
    ELSE IF ( (which_L2B_id .ge. 10) .and. &
              (which_L2B_id .le. 35)       ) THEN
       c = achar(ichar('A')+which_L2B_id-10)
    ELSE IF ( (which_L2B_id .ge. 36) .and. &
              (which_L2B_id .le. 61)       ) THEN
       c = achar(ichar('A')+which_L2B_id-36)
    ELSE IF (which_L2B_id .eq. -1) THEN
       c = '.' ! signals missing/unused
    ELSE
       c = '?' ! signals value out of range
    END IF

  end function Which_L2B_id_to_Char
    !  #]
  !---------------------------------------------
  subroutine InitMieRangeGate(MieRangegate)
    !  #[
    TYPE(MieRangeGateType), intent(out) :: MieRangegate

    MieRangegate%SatRange_bottom  = missing_indicator_FAdoxy
    MieRangegate%SatRange_top     = missing_indicator_FAdoxy
    MieRangegate%IncAngle_bottom  = missing_indicator_FAdoxy
    MieRangegate%IncAngle_top     = missing_indicator_FAdoxy
    MieRangegate%AziAngle         = missing_indicator_FAdoxy
    MieRangegate%lat              = missing_indicator_FAdoxy
    MieRangegate%lon              = missing_indicator_FAdoxy
    MieRangegate%alt_bottom_from_geoid = missing_indicator_FAdoxy
    MieRangegate%alt_top_from_geoid    = missing_indicator_FAdoxy
    MieRangegate%obs_signal_level      = missing_indicator_FAdoxy
    !
    MieRangegate%Data_Quality_Flag = 0
    MieRangegate%Useful_Signal     = missing_indicator_FAdoxy
    MieRangegate%spectrometer_count(:) = missing_indicator_IntAus
    !
    MieRangegate%scattering_ratio         = missing_indicator_FAdoxy
    MieRangegate%refined_scattering_ratio = missing_indicator_FAdoxy
    MieRangegate%Mie_snr                  = missing_indicator_FAdoxy
    MieRangegate%refined_Mie_snr          = missing_indicator_FAdoxy
    MieRangegate%Obs_Mie_snr              = missing_indicator_FAdoxy
    !
    MieRangegate%p                = missing_indicator_FAdoxy
    MieRangegate%T                = missing_indicator_FAdoxy
    MieRangegate%u                = missing_indicator_FAdoxy
    MieRangegate%v                = missing_indicator_FAdoxy
    !
    MieRangegate%first_rayleigh_rangebin   = -1
    MieRangegate%last_rayleigh_rangebin    = -1
    !
    MieRangegate%alt_vcog_from_geoid  = missing_indicator_FAdoxy
    MieRangegate%satrange_vcog        = missing_indicator_FAdoxy
    MieRangegate%IncAngle_vcog        = missing_indicator_FAdoxy
    MieRangegate%attenuation_above    = missing_indicator_FAdoxy
    MieRangegate%attenuation_this_bin = missing_indicator_FAdoxy
    MieRangegate%extinction           = missing_indicator_FAdoxy

    MieRangegate%Layer_present        = .false.
    MieRangegate%layer_top            = missing_indicator_FAdoxy
    MieRangegate%layer_bottom         = missing_indicator_FAdoxy
    
    MieRangegate%selected_scattering_ratio = missing_indicator_FAdoxy
    MieRangegate%Applied_ScatRatio_Method  = Scat_Ratio_Undefined
    MieRangegate%class                     = not_yet_classified
    MieRangegate%weight                    = missing_indicator_FAdoxy
    MieRangegate%Which_L2B_wind_result_id  = 0

  end subroutine InitMieRangeGate
    !  #]
  subroutine PrintMieRangeGate(MieRangegate,PrintAll,prefix,error_flag)
    !  #[
    TYPE(MieRangeGateType), intent(in)  :: MieRangegate ! input
    logical,                intent(in)  :: PrintAll     ! input
    character(len=*),       intent(in)  :: prefix       ! input
    integer,                intent(out) :: error_flag   ! output

    call AsciiWriteMieRangeGate(MieRangegate,fileunit_stdout,PrintAll,&
                                prefix,error_flag)

  end subroutine PrintMieRangeGate
    !  #]
  subroutine AsciiWriteMieRangeGate(MieRangegate,fileunit,PrintAll,&
                                    prefix,error_flag)
    !  #[

    TYPE(MieRangeGateType), intent(in)  :: MieRangegate ! input
    integer,                intent(in)  :: fileunit     ! input
    logical,                intent(in)  :: PrintAll     ! input
    character(len=*),       intent(in)  :: prefix       ! input
    integer,                intent(out) :: error_flag   ! output

    ! local variables
    character(len=maxlen_IntAs)       :: str_IntAs
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=256)                :: class_str
    character(len=256)                :: scat_ratio_meth_txt
    character(len=35)                 :: str_integer
    character(len=maxlen_IntAus) :: str_IntAus
    character(len=2)             :: str_cntr
    integer                      :: i, s, step

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(MieRangegate%SatRange_bottom,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%SatRange_bottom           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%SatRange_top,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%SatRange_top              = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%IncAngle_bottom,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%IncAngle_bottom           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%IncAngle_top,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%IncAngle_top              = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%AziAngle,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%AziAngle                  = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%lat,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lat                       = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%lon,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lon                       = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%alt_bottom_from_geoid,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%alt_bottom_from_geoid     = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%alt_top_from_geoid,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%alt_top_from_geoid        = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%obs_signal_level,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%obs_signal_level          = "//trim(str_FAdoxy)

    call AsciiWrite_Data_Quality_Flags(MieRangegate%Data_Quality_Flag,&
         fileunit, prefix=trim(prefix)//"%Data_Quality_Flag", &
         error_flag=error_flag)
    if (error_flag .ne. no_error) return

    call SetFAdoFull_or_Missing(MieRangegate%Useful_Signal,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Useful_Signal             = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    s = size(MieRangegate%spectrometer_count)
    IF (PrintAll .or. (s .le. 1) ) THEN
       step=1
    ELSE
       step = s-1
    END IF

    do i=1,s,step
       write(str_cntr,"(i2.2)",err=998) i
       
       call SetIntAus_or_missing(MieRangegate%spectrometer_count(i),&
                                 str_IntAus,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%spectrometer_count("//&
            trim(adjustl(str_cntr))//") = "//trim(str_IntAus)
    enddo

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(MieRangegate%scattering_ratio,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%scattering_ratio         = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%refined_scattering_ratio,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%refined_scattering_ratio  = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%Mie_snr,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Mie_snr                   = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%refined_Mie_snr,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%refined_Mie_snr           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%Obs_Mie_snr,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Obs_Mie_snr               = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%p,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%p                         = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%T,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%T                         = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%u,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%u                         = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%v,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%v                         = "//trim(str_FAdoxy)

    call SetIntAs_or_Missing(MieRangegate%first_rayleigh_rangebin,&
                             str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%first_rayleigh_rangebin   = "//trim(str_IntAs)

    call SetIntAs_or_Missing(MieRangegate%last_rayleigh_rangebin,&
                             str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%last_rayleigh_rangebin    = "//trim(str_IntAs)

    call SetFAdoFull_or_Missing(MieRangegate%alt_vcog_from_geoid,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%alt_vcog_from_geoid       = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%satrange_vcog,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%satrange_vcog             = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%IncAngle_vcog,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%IncAngle_vcog             = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%attenuation_above,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%attenuation_above         = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%attenuation_this_bin,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%attenuation_this_bin      = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%extinction,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%extinction                = "//trim(str_FAdoxy)

    if (MieRangegate%Layer_present) then
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"Layer_present              = .true."
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"Layer_present              = .false."
    end if
    
    call SetFAdoFull_or_Missing(MieRangegate%layer_top,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%layer_top                 = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieRangegate%layer_bottom,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%layer_bottom              = "//trim(str_FAdoxy)
    
    call SetFAdoFull_or_Missing(MieRangegate%selected_scattering_ratio,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%selected_scattering_ratio = "//trim(str_FAdoxy)

    call Get_Scat_Ratio_Method_Text(&
         MieRangegate%Applied_ScatRatio_Method,scat_ratio_meth_txt,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Applied_ScatRatio_Method  = "//&
         trim(scat_ratio_meth_txt)

    class_str = GetClassTypeText(MieRangegate%class)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%class                     = "//trim(class_str)

    call SetFAdoFull_or_Missing(MieRangegate%weight,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%weight                    = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    write(str_integer,*,err=997) MieRangegate%Which_L2B_wind_result_id
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Which_L2B_wind_result_id  = "//&
         trim(adjustl(str_integer))

    return

997 call logmsg(log_error,"ERROR in AsciiWriteMieRangeGate: "//&
         "could not convert integer MieRangegate%Which_L2B_wind_result_id "//&
         "to a string ..")
    error_flag = error_programming
    return

998 call logmsg(log_error,"ERROR in AsciiWriteMieRangeGate: "//&
         "could not convert the counter i to a string ...")
    error_flag = error_programming
    return

999 print *,"ERROR in AsciiWriteMieRangeGate"
    print *,"error while writing to outputfile with fileunit: ",fileunit
    error_flag = error_writing_file
    return

  end subroutine AsciiWriteMieRangeGate
    !  #]
  function MieRangeGate_WhichL2BObs2Char(WorkingData,m,r) result(c)
    !  #[
    TYPE(WorkingDataType), intent(in) :: WorkingData ! input
    integer,               intent(in) :: m, r
    character(len=1)                  :: c           ! result

    ! local variables
    integer :: nmeas, m1, m2
    integer(IntAul) :: this_id
    integer :: AllocStatus, code_to_use
    integer(IntAul), dimension(:), allocatable :: id_array, id_counts_array

    ! Which_L2B_wind_result_id can have much higher numbers than the
    ! old style Observation counter, so may easily run out of the range 
    ! of printable codes (0..9A..Za..z) defined in Which_L2B_id_to_Char
    ! Therefore this scheme is used now:
    ! 1) count how many different id's occur on this rangebin level for this
    !    group (can never be more than number of measurements in this group!)
    ! 2) map these id's to the occurrence count they have on this level
    !    (i.e. the 3rd unique id on this level get's code nr. 3)

    nmeas = size(WorkingData%Meas_Level_Data)
    allocate(id_array(nmeas),&
             id_counts_array(nmeas), stat=AllocStatus)
    id_array(:) = -1
    id_counts_array(:) = 0
    do m1=1,nmeas
       this_id = WorkingData%Meas_Level_Data(m1)%&
                             MieMeas%RangeGate(r)%Which_L2B_wind_result_id
       id_loop: do m2=1,nmeas
          ! id found, increment its counter
          if (id_array(m2) .eq. this_id) then
             id_counts_array(m2) = id_counts_array(m2)+1
             exit id_loop
          end if
          ! id not yet present in array, create a new entry for it
          if (id_array(m2)  .eq. -1) then
             id_array(m2)        = this_id
             id_counts_array(m2) = 1
             exit id_loop
          end if
       end do id_loop
    end do

    this_id = WorkingData%Meas_Level_Data(m)%&
                    MieMeas%RangeGate(r)%Which_L2B_wind_result_id
    code_to_use = -1
    meas_loop: do m1=1,nmeas
       if (id_array(m1) .eq. this_id) then
          code_to_use = m1
          exit meas_loop
       end if
    end do meas_loop

    ! temporary hack to allow visualisation of id numbers
    ! todo: remove this line
    !code_to_use = WorkingData%Meas_Level_Data(m)%&
    !                          MieMeas%RangeGate(r)%Which_L2B_wind_result_id

    c = Which_L2B_id_to_Char(code_to_use)

    deallocate(id_array, id_counts_array)

  end function MieRangeGate_WhichL2BObs2Char
    !  #]
  !---------------------------------------------
  subroutine InitMieMeasurement(MieMeas)
    !  #[
    TYPE(MieMeasurementType), intent(out) :: MieMeas ! output

    ! local variable
    integer :: i

    DO i=1,N_range_gates
       call InitMieRangeGate(MieMeas%RangeGate(i))
    END DO

    MieMeas%ref_pulses_spectr_count(:) = missing_indicator_IntAus

  end subroutine InitMieMeasurement
    !  #]
  subroutine PrintMieMeasurement(MieMeas,prefix,PrintAll,error_flag)
    !  #[
    TYPE(MieMeasurementType), intent(in)  :: MieMeas    ! input
    character(len=*),         intent(in)  :: prefix     ! input
    logical,                  intent(in)  :: PrintAll   ! input
    integer,                  intent(out) :: error_flag ! output

    call AsciiWriteMieMeasurement(MieMeas,fileunit_stdout,prefix,PrintAll,&
                                  error_flag)

  end subroutine PrintMieMeasurement
    !  #]
  subroutine AsciiWriteMieMeasurement(MieMeas,fileunit,prefix,PrintAll,&
                                      error_flag)
    !  #[

    TYPE(MieMeasurementType), intent(in)  :: MieMeas    ! input
    integer,                  intent(in)  :: fileunit   ! input
    character(len=*),         intent(in)  :: prefix     ! input
    logical,                  intent(in)  :: PrintAll   ! input
    integer,                  intent(out) :: error_flag ! output

    ! local variables
    integer :: i,s,step
    character(len=2)                   :: str_cntr
    character(len=maxlen_IntAus)       :: str_IntAus

    error_flag = no_error

    s=N_range_gates
    IF (PrintAll .or. (s .le. 1)) THEN
       step=1
    ELSE
       step = s - 1
    END IF
    DO i=1,s,step
       write(str_cntr,"(i2.2)",err=998) i
       call AsciiWriteMieRangeGate(&
            MieMeas%RangeGate(i), fileunit, PrintAll, &
            trim(prefix)//"%RangeGate("//trim(str_cntr)//")",error_flag)
       IF (error_flag .ne. no_error) goto 999
    END DO

    s = size(MieMeas%ref_pulses_spectr_count)
    IF (PrintAll .or. (s .le. 1) ) THEN
       step=1
    ELSE
       step = s-1
    END IF

    do i=1,s,step
       write(str_cntr,"(i2.2)",err=998) i
       
       call SetIntAus_or_missing(MieMeas%ref_pulses_spectr_count(i),&
                                 str_IntAus,error_flag)
       if (error_flag .ne. no_error) return
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%ref_pulses_spectr_count("//&
            trim(adjustl(str_cntr))//") = "//trim(str_IntAus)
    enddo

    return

998 call logmsg(log_error,"ERROR in AsciiWriteMieMeasurement: "//&
                "could not convert the counter i to a string ..")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWriteMieMeasurement: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWriteMieMeasurement
    !  #]
  !---------------------------------------------
  subroutine InitRayleighRangeGate(RayleighRangegate)
    !  #[

    TYPE(RayleighRangeGateType), intent(out) :: RayleighRangegate

    RayleighRangegate%SatRange_bottom = missing_indicator_FAdoxy
    RayleighRangegate%SatRange_top    = missing_indicator_FAdoxy
    RayleighRangegate%IncAngle_bottom = missing_indicator_FAdoxy
    RayleighRangegate%IncAngle_top    = missing_indicator_FAdoxy
    RayleighRangegate%AziAngle = missing_indicator_FAdoxy
    RayleighRangegate%lat      = missing_indicator_FAdoxy
    RayleighRangegate%lon      = missing_indicator_FAdoxy
    RayleighRangegate%alt_bottom_from_geoid = missing_indicator_FAdoxy
    RayleighRangegate%alt_top_from_geoid    = missing_indicator_FAdoxy
    RayleighRangegate%obs_signal_level      = missing_indicator_FAdoxy
    !
    RayleighRangegate%Data_Quality_Flag       = 0
    RayleighRangegate%Useful_Signal_Channel_A = missing_indicator_FAdoxy
    RayleighRangegate%Useful_Signal_Channel_B = missing_indicator_FAdoxy
    !
    RayleighRangegate%Rayleigh_snr_channel_A = missing_indicator_FAdoxy
    RayleighRangegate%Rayleigh_snr_channel_B = missing_indicator_FAdoxy
    !
    RayleighRangegate%p = missing_indicator_FAdoxy
    RayleighRangegate%T = missing_indicator_FAdoxy
    RayleighRangegate%u = missing_indicator_FAdoxy
    RayleighRangegate%v = missing_indicator_FAdoxy
    !
    RayleighRangegate%first_mie_rangebin = -1
    RayleighRangegate%last_mie_rangebin  = -1
    !
    RayleighRangegate%alt_vcog_from_geoid  = missing_indicator_FAdoxy
    RayleighRangegate%satrange_vcog        = missing_indicator_FAdoxy
    RayleighRangegate%IncAngle_vcog        = missing_indicator_FAdoxy
    RayleighRangegate%calc_mol_backscatter = missing_indicator_FAdoxy
    RayleighRangegate%calc_mol_extinction  = missing_indicator_FAdoxy
    RayleighRangegate%attenuation_above    = missing_indicator_FAdoxy
    RayleighRangegate%attenuation_this_bin = missing_indicator_FAdoxy
    RayleighRangegate%extinction           = missing_indicator_FAdoxy
    RayleighRangegate%selected_scattering_ratio  = missing_indicator_FAdoxy
    RayleighRangegate%Applied_ScatRatio_Method   = Scat_Ratio_Undefined
    RayleighRangegate%extinction_iterative       = missing_indicator_FAdoxy
    RayleighRangegate%scattering_ratio_iterative = missing_indicator_FAdoxy

    RayleighRangeGate%Xtalk_detected             = .false.
    RayleighRangeGate%layer_top    = missing_indicator_FAdoxy
    RayleighRangeGate%layer_bottom = missing_indicator_FAdoxy
    RayleighRangeGate%layer_nbins  = -1
    RayleighRangeGate%layer_method = -1
    RayleighRangeGate%tau_aerosol_rangegate = missing_indicator_FAdoxy
    RayleighRangeGate%tau_layer_bin         = missing_indicator_FAdoxy
    
    RayleighRangegate%class                      = not_yet_classified
    RayleighRangegate%weight                     = missing_indicator_FAdoxy
    RayleighRangegate%Which_L2B_wind_result_id   = 0

  end subroutine InitRayleighRangeGate
    !  #]
  subroutine PrintRayleighRangeGate(RayleighRangegate,prefix,error_flag)
    !  #[
    TYPE(RayleighRangeGateType), intent(in)  :: RayleighRangegate ! input
    character(len=*),            intent(in)  :: prefix     ! input
    integer,                     intent(out) :: error_flag ! output

    call AsciiWriteRayleighRangeGate(RayleighRangegate,fileunit_stdout,&
                                     prefix,error_flag)

  end subroutine PrintRayleighRangeGate
    !  #]
  subroutine AsciiWriteRayleighRangeGate(RayleighRangegate,fileunit,prefix,&
                                         error_flag)
    !  #[

    TYPE(RayleighRangeGateType), intent(in)  :: RayleighRangegate ! input
    integer,                     intent(in)  :: fileunit          ! input
    character(len=*),            intent(in)  :: prefix            ! input
    integer,                     intent(out) :: error_flag        ! output

    ! local variables
    character(len=maxlen_IntAs)       :: str_IntAs
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=256)                :: class_str
    character(len=256)                :: scat_ratio_meth_txt
    character(len=35)                 :: str_integer

    error_flag = no_error

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(RayleighRangegate%SatRange_bottom,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%SatRange_bottom             = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%SatRange_top,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%SatRange_top                = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%IncAngle_bottom,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%IncAngle_bottom             = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%IncAngle_top,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%IncAngle_top                = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%AziAngle,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%AziAngle                    = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%lat,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lat                         = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%lon,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lon                         = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%alt_bottom_from_geoid,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%alt_bottom_from_geoid       = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%alt_top_from_geoid,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%alt_top_from_geoid          = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%obs_signal_level,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%obs_signal_level            = "//trim(str_FAdoxy)

    call AsciiWrite_Data_Quality_Flags(RayleighRangegate%Data_Quality_Flag,&
         fileunit, prefix=trim(prefix)//"%Data_Quality_Flag", &
         error_flag=error_flag)
    if (error_flag .ne. no_error) return

    call SetFAdoFull_or_Missing(RayleighRangegate%Useful_Signal_Channel_A,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Useful_Signal_Channel_A   = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%Useful_Signal_Channel_B,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Useful_Signal_Channel_B   = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%p,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%p                           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%T,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%T                           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%u,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%u                           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%v,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%v                           = "//trim(str_FAdoxy)

    call SetIntAs_or_Missing(RayleighRangegate%first_mie_rangebin,&
                             str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%first_mie_rangebin          = "//trim(str_IntAs)

    call SetIntAs_or_Missing(RayleighRangegate%last_mie_rangebin,&
                             str_IntAs,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%last_mie_rangebin           = "//trim(str_IntAs)

    call SetFAdoFull_or_Missing(RayleighRangegate%alt_vcog_from_geoid,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%alt_vcog_from_geoid         = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%satrange_vcog,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%satrange_vcog               = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%IncAngle_vcog,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%IncAngle_vcog               = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%calc_mol_backscatter,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%calc_mol_backscatter        = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%calc_mol_extinction,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%calc_mol_extinction         = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%attenuation_above,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%attenuation_above           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%attenuation_this_bin,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%attenuation_this_bin        = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%extinction,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%extinction                  = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%extinction_iterative,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%extinction_iterative        = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%selected_scattering_ratio,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%selected_scattering_ratio   = "//trim(str_FAdoxy)

    call Get_Scat_Ratio_Method_Text(&
         RayleighRangegate%Applied_ScatRatio_Method,&
         scat_ratio_meth_txt,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Applied_ScatRatio_Method  = "//&
         trim(scat_ratio_meth_txt)

    call SetFAdoFull_or_Missing(RayleighRangegate%scattering_ratio_iterative,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%scattering_ratio_iterative = "//trim(str_FAdoxy)

    if (RayleighRangeGate%Xtalk_detected) then
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Xtalk_detected              = .true."
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Xtalk_detected              = .false."
    end if
    
    call SetFAdoFull_or_Missing(RayleighRangegate%layer_top,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%layer_top                   = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%layer_bottom,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%layer_bottom                = "//trim(str_FAdoxy)
    
    write(str_integer,*,err=997) RayleighRangegate%layer_nbins
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%layer_nbins                 = "//&
         trim(adjustl(str_integer))

    write(str_integer,*,err=997) RayleighRangegate%layer_method
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%layer_method                = "//&
         trim(adjustl(str_integer))

    call SetFAdoFull_or_Missing(RayleighRangegate%tau_aerosol_rangegate,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%tau_aerosol_rangegate       = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighRangegate%tau_layer_bin,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%tau_layer_bin               = "//trim(str_FAdoxy)

    class_str = GetClassTypeText(RayleighRangegate%class)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%class                       = "//trim(class_str)

    call SetFAdoFull_or_Missing(RayleighRangegate%weight,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%weight                      = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    write(str_integer,*,err=997) RayleighRangegate%Which_L2B_wind_result_id
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Which_L2B_wind_result_id    = "//&
         trim(adjustl(str_integer))

    return

997 call logmsg(log_error,"ERROR in AsciiWriteMieRangeGate: "//&
         "could not convert integer "//&
         "RayleighRangegate%Which_L2B_wind_result_id to a string ...")
    error_flag = error_programming
    return

999 print *,"ERROR in AsciiWriteRayleighRangeGate"
    print *,"error while writing to outputfile with fileunit: ",fileunit
    error_flag = error_writing_file
    return
    
  end subroutine AsciiWriteRayleighRangeGate

    !  #]
  function RaylRangeGate_WhichL2BObs2Char(WorkingData,m,r) result(c)
    !  #[
    TYPE(WorkingDataType), intent(in) :: WorkingData ! input
    integer,               intent(in) :: m, r
    character(len=1)                  :: c           ! result

    ! local variables
    integer :: nmeas, m1, m2
    integer(IntAul) :: this_id
    integer :: AllocStatus, code_to_use
    integer(IntAul), dimension(:), allocatable :: id_array, id_counts_array

    ! Which_L2B_wind_result_id can have much higher numbers than the
    ! old style Observation counter, so may easily run out of the range 
    ! of printable codes (0..9A..Za..z) defined in Which_L2B_id_to_Char
    ! Therefore this scheme is used now:
    ! 1) count how many different id's occur on this rangebin level for this
    !    group (can never be more than number of measurements in this group!)
    ! 2) map these id's to the occurrence count they have on this level
    !    (i.e. the 3rd unique id on this level get's code nr. 3)

    nmeas = size(WorkingData%Meas_Level_Data)
    allocate(id_array(nmeas),&
             id_counts_array(nmeas), stat=AllocStatus)
    ! deactivated for now, because it is not easy to export
    ! the error_flag as result of this function
    !if (AllocStatus .ne. 0) then
    !   call logmsg(log_error,"Allocation failure in subroutine "//&
    !               "RaylRangeGate_WhichL2BObs2Char")
    !   error_flag = error_allocate
    !   return
    !end if
    
    id_array(:) = -1
    id_counts_array(:) = 0
    do m1=1,nmeas
       this_id = WorkingData%Meas_Level_Data(m1)%&
                        RayleighMeas%RangeGate(r)%Which_L2B_wind_result_id
       id_loop: do m2=1,nmeas
          ! id found, increment its counter
          if (id_array(m2) .eq. this_id) then
             id_counts_array(m2) = id_counts_array(m2)+1
             cycle id_loop
          end if
          ! id not yet present in array, create a new entry for it
          if (id_array(m2)  .eq. -1) then
             id_array(m2)        = this_id
             id_counts_array(m2) = 1
             cycle id_loop
          end if
       end do id_loop
    end do

    this_id = WorkingData%Meas_Level_Data(m)%&
                    RayleighMeas%RangeGate(r)%Which_L2B_wind_result_id
    code_to_use = -1
    do m1=1,nmeas
       if (id_array(m1) .eq. this_id) then
          code_to_use = m1
       end if
    end do

    ! temporary hack to allow visualisation of id numbers
    ! todo: remove this line
    !code_to_use = WorkingData%Meas_Level_Data(m)%&
    !                     RayleighMeas%RangeGate(r)%Which_L2B_wind_result_id

    c = Which_L2B_id_to_Char(code_to_use)

  end function RaylRangeGate_WhichL2BObs2Char
    !  #]
  !---------------------------------------------
  subroutine InitRayleighMeasurement(RayleighMeas)
    !  #[
    TYPE(RayleighMeasurementType), intent(out) :: RayleighMeas    ! output

    ! local variable
    integer :: i

    DO i=1,N_range_gates
       call InitRayleighRangeGate(RayleighMeas%RangeGate(i))
    END DO

    RayleighMeas%ref_pulses_A_spectr_count = missing_indicator_FAdoxy
    RayleighMeas%ref_pulses_B_spectr_count = missing_indicator_FAdoxy
    RayleighMeas%ref_pulses_A_SNR = missing_indicator_FAdoxy
    RayleighMeas%ref_pulses_B_SNR = missing_indicator_FAdoxy

  end subroutine InitRayleighMeasurement
    !  #]
  subroutine PrintRayleighMeasurement(RayleighMeas,prefix,&
                                      PrintAll,error_flag)
    !  #[
    TYPE(RayleighMeasurementType), intent(in)  :: RayleighMeas    ! input
    character(len=*),              intent(in)  :: prefix     ! input
    logical,                       intent(in)  :: PrintAll   ! input
    integer,                       intent(out) :: error_flag ! output

    call AsciiWriteRayleighMeasurement(RayleighMeas,fileunit_stdout,prefix,&
                                       PrintAll,error_flag)

  end subroutine PrintRayleighMeasurement
    !  #]
  subroutine AsciiWriteRayleighMeasurement(RayleighMeas,fileunit,prefix,&
                                           PrintAll,error_flag)
    !  #[

    TYPE(RayleighMeasurementType), intent(in)  :: RayleighMeas    ! input
    integer,                       intent(in)  :: fileunit   ! input
    character(len=*),              intent(in)  :: prefix     ! input
    logical,                       intent(in)  :: PrintAll   ! input
    integer,                       intent(out) :: error_flag ! output

    ! local variables
    integer :: i,s,step
    character(len=2)                   :: str_cntr
    character(len=maxlen_FAdoxy_full)  :: str_FAdoxy

    error_flag = no_error

    s=N_range_gates
    IF (PrintAll .or. (s .le. 1)) THEN
       step=1
    ELSE
       step = s - 1
    END IF
    DO i=1,s,step
       write(str_cntr,"(i2.2)",err=998) i
       call AsciiWriteRayleighRangeGate(&
            RayleighMeas%RangeGate(i), fileunit, &
            trim(prefix)//"%RangeGate("//trim(str_cntr)//")",error_flag)
       IF (error_flag .ne. no_error) goto 999
    END DO

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(RayleighMeas%ref_pulses_A_spectr_count,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%ref_pulses_A_spectr_count = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighMeas%ref_pulses_B_spectr_count,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%ref_pulses_B_spectr_count = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"


    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(RayleighMeas%ref_pulses_A_SNR,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%ref_pulses_A_SNR = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighMeas%ref_pulses_B_SNR,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%ref_pulses_B_SNR = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"


    return

998 call logmsg(log_error,"ERROR in AsciiWriteRayleighMeasurement: "//&
                "could not convert the counter i to a string ..")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWriteRayleighMeasurement: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWriteRayleighMeasurement
    !  #]
  !---------------------------------------------
  subroutine Init_AMD_Matchup_Result(AMD_Matchup_Result)
    !  #[
     TYPE(AMD_Matchup_Result_Type), intent(out) :: AMD_Matchup_Result ! result

     AMD_Matchup_Result%matching_AMD_profile = -1
     AMD_Matchup_Result%matchup_QC           = Matchup_Undefined
     AMD_Matchup_Result%distance             = missing_indicator_FAdoxy
     AMD_Matchup_Result%time_difference      = missing_indicator_FAdoxy

  end subroutine Init_AMD_Matchup_Result
    !  #]
  subroutine Print_AMD_Matchup_Result(AMD_Matchup_Result, &
                                      prefix, error_flag)
    !  #[
     TYPE(AMD_Matchup_Result_Type), intent(in) :: AMD_Matchup_Result ! input
    character(len=*),             intent(in)  :: prefix         ! input
    integer,                      intent(out) :: error_flag     ! output

    call AsciiWrite_AMD_Matchup_Result(AMD_Matchup_Result, fileunit_stdout, &
                                       prefix, error_flag)

  end subroutine Print_AMD_Matchup_Result
    !  #]
  subroutine AsciiWrite_AMD_Matchup_Result(AMD_Matchup_Result, fileunit, &
                                           prefix, error_flag)
    !  #[
     TYPE(AMD_Matchup_Result_Type), intent(in) :: AMD_Matchup_Result ! input
    integer,                      intent(in)  :: fileunit       ! input
    character(len=*),             intent(in)  :: prefix         ! input
    integer,                      intent(out) :: error_flag     ! output

    ! local variables
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    character(len=35)  :: str_Integer
    character(len=256) :: matchup_QC_text

    write(str_Integer,*,err=998) AMD_Matchup_Result%matching_AMD_profile
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%matching_AMD_profile = "//&
         trim(adjustl(str_Integer))

    matchup_QC_text = Matchup_QC_to_String(AMD_Matchup_Result%matchup_QC)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%matchup_QC = "//trim(matchup_QC_text)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(AMD_Matchup_Result%distance, &
                                str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%distance             = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(AMD_Matchup_Result%time_difference, &
                                str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%time_difference      = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    return
998 print *,"conversion error in AsciiWrite_AMD_Matchup_Result:"
    print *,"could not convert a default integer to a string"
    error_flag = error_writing_file
    return

999 print *,"ERROR in AsciiWrite_AMD_Matchup_Result"
    print *,"error while writing to outputfile with fileunit: ",fileunit
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_AMD_Matchup_Result
    !  #]
  !---------------------------------------------
  subroutine InitMeasLevelData(Meas_Level_Data, error_flag)
    !  #[
    TYPE(Meas_Level_Data_Type), &
             intent(out) :: Meas_Level_Data ! output
    integer, intent(out) :: error_flag      ! output

    error_flag = no_error 

    call Init_L1B_Input_Screening(Meas_Level_Data%L1B_Input_Screening)
    call Init_BRC_Level_Data(Meas_Level_Data%copied_BRC_level_data)
    call InitMieMeasurement(Meas_Level_Data%MieMeas)
    call InitRayleighMeasurement(Meas_Level_Data%RayleighMeas)
    Meas_Level_Data%AOCS_LOS_Velocity = missing_indicator_FAdoxy
    call Init_AMD_Matchup_Result(Meas_Level_Data%AMD_Matchup_Result)
    call InitDateTime(Meas_Level_Data%meas_centroid_datetime)

    Meas_Level_Data%surface_range_bin_mie          = 0
    Meas_Level_Data%surface_range_bin_rayleigh     = 0

    Meas_Level_Data%laser_energy_per_measurement = missing_indicator_FAdoxy

    Meas_Level_Data%nr_of_pulses                   = 0
    Meas_Level_Data%Which_L1B_BRC                  = 0
    Meas_Level_Data%Which_L1B_Meas_within_this_BRC = 0

  end subroutine InitMeasLevelData
    !  #]
  subroutine PrintMeasLevelData(Meas_Level_Data,prefix,PrintAll,error_flag)
    !  #[
    TYPE(Meas_Level_Data_Type), intent(in)  :: Meas_Level_Data ! input
    character(len=*),         intent(in)  :: prefix     ! input
    logical,                  intent(in)  :: PrintAll   ! input
    integer,                  intent(out) :: error_flag ! output

    call AsciiWriteMeasLevelData(Meas_Level_Data,fileunit_stdout,&
                                 prefix,PrintAll,error_flag)

  end subroutine PrintMeasLevelData
    !  #]
  subroutine AsciiWriteMeasLevelData(Meas_Level_Data,fileunit,&
                                     prefix,PrintAll,error_flag)
    !  #[

    TYPE(Meas_Level_Data_Type), intent(in)  :: Meas_Level_Data ! input
    integer,                    intent(in)  :: fileunit   ! input
    character(len=*),           intent(in)  :: prefix     ! input
    logical,                    intent(in)  :: PrintAll   ! input
    integer,                    intent(out) :: error_flag ! output

    ! local variables
    character(len=maxlen_FAdoxy_full)  :: str_FAdoxy
    character(len=35)                  :: str_integer
    character(len=maxlen_DateTime_KVT) :: DateTime_KVT

    error_flag = no_error

    call AsciiWrite_L1B_Input_Screening(Meas_Level_Data%L1B_Input_Screening,&
         fileunit, trim(prefix)//"%L1B_Input_Screening",&
         PrintAll, error_flag)
    IF (error_flag .ne. no_error) goto 999

    call AsciiWrite_BRC_level_Data(Meas_Level_Data%copied_BRC_level_data,&
         fileunit, trim(prefix)//"%copied_BRC_level_data",error_flag)
    IF (error_flag .ne. no_error) goto 999

    call AsciiWriteMieMeasurement(Meas_Level_Data%MieMeas,fileunit, &
         trim(prefix)//"%MieMeas",PrintAll,error_flag)
    IF (error_flag .ne. no_error) goto 999

    call AsciiWriteRayleighMeasurement(Meas_Level_Data%RayleighMeas,fileunit, &
         trim(prefix)//"%RayleighMeas",PrintAll,error_flag)
    IF (error_flag .ne. no_error) goto 999

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Meas_Level_Data%AOCS_LOS_Velocity, &
                                str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%AOCS_LOS_Velocity = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    call AsciiWrite_AMD_Matchup_Result(Meas_Level_Data%AMD_Matchup_Result, &
         fileunit, trim(prefix)//"%AMD_Matchup_Result", error_flag)

    DateTime_KVT = Construct_KVT_DateTime(&
                           Meas_Level_Data%meas_centroid_datetime)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%meas_centroid_datetime         = "//trim(DateTime_KVT)

    write(str_integer,*,err=998) Meas_Level_Data%surface_range_bin_mie
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%surface_range_bin_mie          = "//&
         trim(adjustl(str_integer))

    write(str_integer,*,err=998) Meas_Level_Data%surface_range_bin_rayleigh
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%surface_range_bin_rayleigh     = "//&
         trim(adjustl(str_integer))

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(Meas_Level_Data%laser_energy_per_measurement, &
                                str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%laser_energy_per_measurement = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    write(str_integer,*,err=998) Meas_Level_Data%nr_of_pulses
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_of_pulses                   = "//&
         trim(adjustl(str_integer))

    write(str_integer,*,err=998) Meas_Level_Data%Which_L1B_BRC
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Which_L1B_BRC                  = "//&
         trim(adjustl(str_integer))

    write(str_integer,*,err=998) Meas_Level_Data%Which_L1B_Meas_within_this_BRC
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Which_L1B_Meas_within_this_BRC = "//&
         trim(adjustl(str_integer))

    return

998 call logmsg(log_error,"ERROR in AsciiWriteMeasLevelData: "//&
         "could not convert string to integer")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWriteMeasLevelData: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWriteMeasLevelData
    !  #]
  !---------------------------------------------
  subroutine InitMieWindResult(MieWindResult)
    !  #[
    TYPE(MieWindResultType), intent(out) :: MieWindResult

    MieWindResult%wind_result_id    = 0
    MieWindResult%which_range_bin   = 0
    MieWindResult%observation_type  = Obs_Type_undefined

    MieWindResult%alt_bottom_from_geoid = missing_indicator_FAdoxy
    MieWindResult%alt_vcog_from_geoid   = missing_indicator_FAdoxy
    MieWindResult%alt_top_from_geoid    = missing_indicator_FAdoxy

    MieWindResult%satrange_bottom = missing_indicator_FAdoxy
    MieWindResult%satrange_vcog   = missing_indicator_FAdoxy
    MieWindResult%satrange_top    = missing_indicator_FAdoxy

    MieWindResult%lat_start  = missing_indicator_FAdoxy
    MieWindResult%lat_cog    = missing_indicator_FAdoxy
    MieWindResult%lat_stop   = missing_indicator_FAdoxy
    MieWindResult%lon_start  = missing_indicator_FAdoxy
    MieWindResult%lon_cog    = missing_indicator_FAdoxy
    MieWindResult%lon_stop   = missing_indicator_FAdoxy

    call InitDateTime(MieWindResult%datetime_start)
    call InitDateTime(MieWindResult%datetime_cog)
    call InitDateTime(MieWindResult%datetime_stop)

    MieWindResult%lat_of_DEM_intersection         = missing_indicator_FAdoxy
    MieWindResult%lon_of_DEM_intersection         = missing_indicator_FAdoxy
    MieWindResult%alt_of_DEM_intersect_from_geoid = missing_indicator_FAdoxy
    MieWindResult%Geoid_Separation                = missing_indicator_FAdoxy

    MieWindResult%AziAngle               = missing_indicator_FAdoxy
    MieWindResult%IncAngle_Bottom        = missing_indicator_FAdoxy
    MieWindResult%IncAngle_VCOG          = missing_indicator_FAdoxy
    MieWindResult%IncAngle_Top           = missing_indicator_FAdoxy
    MieWindResult%LOS_Sat_Velocity       = missing_indicator_FAdoxy
    MieWindResult%hlos_error             = missing_indicator_FAdoxy
    MieWindResult%SNR                    = missing_indicator_FAdoxy
    MieWindResult%SNR_threshold_to_apply = missing_indicator_FAdoxy
    MieWindResult%Extinction             = missing_indicator_FAdoxy
    MieWindResult%Scattering_Ratio       = missing_indicator_FAdoxy
    MieWindResult%Integration_Length     = missing_indicator_FAdoxy
    MieWindResult%ground_corr_velocity   = missing_indicator_FAdoxy

    MieWindResult%Validity_Flag          = .false.
    MieWindResult%flags1                 = 0_IntAuc
    MieWindResult%flags2                 = 0_IntAuc
    MieWindResult%flags3                 = 0_IntAuc

    MieWindResult%meas_index_cog_int_in_group = -1
    MieWindResult%N_Meas_in_class        = 0

    MieWindResult%RefPulse_Fitting_Amplitude = missing_indicator_FAdoxy
    MieWindResult%RefPulse_Fitting_Residual  = missing_indicator_FAdoxy
    MieWindResult%RefPulse_Fitting_Offset    = missing_indicator_FAdoxy
    MieWindResult%RefPulse_Fitting_FWHM      = missing_indicator_FAdoxy
    MieWindResult%Fitting_Amplitude = missing_indicator_FAdoxy
    MieWindResult%Fitting_Residual  = missing_indicator_FAdoxy
    MieWindResult%Fitting_Offset    = missing_indicator_FAdoxy
    MieWindResult%Fitting_FWHM      = missing_indicator_FAdoxy

    MieWindResult%hlos_cog               = missing_indicator_FAdoxy

    nullify(MieWindResult%next_wind_result)

  end subroutine InitMieWindResult
    !  #]
  subroutine PrintMieWindResult(MieWindResult,prefix,error_flag)
    !  #[
    TYPE(MieWindResultType), intent(in)  :: MieWindResult ! input
    character(len=*),          intent(in)  :: prefix          ! input
    integer,                   intent(out) :: error_flag      ! output

    call AsciiWriteMieWindResult(MieWindResult,fileunit_stdout,&
                                   prefix,error_flag)

  end subroutine PrintMieWindResult
    !  #]
  subroutine AsciiWriteMieWindResult(MieWindResult,fileunit,prefix,&
                                     error_flag)
    !  #[
    TYPE(MieWindResultType), intent(in)  :: MieWindResult ! input
    integer,                   intent(in)  :: fileunit        ! input
    character(len=*),          intent(in)  :: prefix          ! input
    integer,                   intent(out) :: error_flag      ! output

    ! local variables
    character(len=35)                  :: str_Int
    character(len=maxlen_IntAus)       :: str_IntAus
    character(len=maxlen_FAdoxy_full)  :: str_FAdoxy
    character(len=maxlen_DateTime_KVT) :: DateTime_KVT
    character(len=maxlen_IntAucFlags)  :: str_value_IntAucFlags
    character(len=256)                 :: obs_type_str

    error_flag = no_error

    write(str_Int,*,err=998) MieWindResult%wind_result_id
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%wind_result_id  = "//&
         trim(adjustl(str_Int))

    write(str_Int,*,err=998) MieWindResult%which_range_bin
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%which_range_bin = "//&
         trim(adjustl(str_Int))

    obs_type_str = GetObsTypeText(MieWindResult%observation_type)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%observation_type  = "//trim(obs_type_str)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(MieWindResult%alt_bottom_from_geoid,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%alt_bottom_from_geoid  = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%alt_vcog_from_geoid,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%alt_vcog_from_geoid    = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%alt_top_from_geoid,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%alt_top_from_geoid     = "//trim(str_FAdoxy)
    
    call SetFAdoFull_or_Missing(MieWindResult%satrange_bottom,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%satrange_bottom        = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%satrange_vcog,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%satrange_vcog          = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%satrange_top,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%satrange_top           = "//trim(str_FAdoxy)
    
    call SetFAdoFull_or_Missing(MieWindResult%lat_start,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lat_start              = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%lat_cog,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lat_cog                = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%lat_stop,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lat_stop               = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%lon_start,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lon_start              = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%lon_cog,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lon_cog                = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%lon_stop,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lon_stop               = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    DateTime_KVT = Construct_KVT_DateTime(MieWindResult%datetime_start)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%datetime_start         = "//trim(DateTime_KVT)

    DateTime_KVT = Construct_KVT_DateTime(MieWindResult%datetime_cog)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%datetime_cog           = "//trim(DateTime_KVT)

    DateTime_KVT = Construct_KVT_DateTime(MieWindResult%datetime_stop)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%datetime_stop          = "//trim(DateTime_KVT)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(MieWindResult%lat_of_DEM_intersection,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lat_of_DEM_intersection = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%lon_of_DEM_intersection,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lon_of_DEM_intersection = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
                   MieWindResult%alt_of_DEM_intersect_from_geoid,&
                   str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%alt_of_DEM_intersect_from_geoid = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%Geoid_Separation,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Geoid_Separation        = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%AziAngle,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%AziAngle               = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%IncAngle_Bottom,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%IncAngle_Bottom        = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%IncAngle_VCOG,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%IncAngle_VCOG          = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%IncAngle_Top,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%IncAngle_Top           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%LOS_Sat_Velocity,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%LOS_Sat_Velocity       = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%hlos_error,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%hlos_error             = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%SNR,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%SNR                    = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%SNR_threshold_to_apply,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%SNR_threshold_to_apply = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%Extinction,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Extinction             = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%Scattering_Ratio,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Scattering_Ratio       = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%Integration_Length,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"% Integration_Length    = "//trim(str_FAdoxy)//" [km]"

    call SetFAdoFull_or_Missing(MieWindResult%ground_corr_velocity,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%ground_corr_velocity   = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    if (MieWindResult%Validity_Flag) then
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Validity_Flag      = .true."
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Validity_Flag      = .false."
    end if

    call SetIntAucFlags(MieWindResult%flags1,&
                        str_value_IntAucFlags,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags1                = "//trim(str_value_IntAucFlags)

    call SetIntAucFlags(MieWindResult%flags2,&
                        str_value_IntAucFlags,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2                = "//trim(str_value_IntAucFlags)

    call SetIntAucFlags(MieWindResult%flags3,&
                        str_value_IntAucFlags,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags3                = "//trim(str_value_IntAucFlags)

    write(str_Int,*,err=998) MieWindResult%meas_index_cog_int_in_group
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%meas_index_cog_int_in_group = "//&
         trim(adjustl(str_Int))

    call SetIntAus_or_Missing(MieWindResult%N_Meas_in_class,&
                              str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%N_Meas_in_class        = "//trim(str_IntAus)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(&
         MieWindResult%RefPulse_Fitting_Amplitude,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%RefPulse_Fitting_Amplitude = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         MieWindResult%RefPulse_Fitting_Residual,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%RefPulse_Fitting_Residual  = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         MieWindResult%RefPulse_Fitting_Offset,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%RefPulse_Fitting_Offset    = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
         MieWindResult%RefPulse_Fitting_FWHM,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%RefPulse_Fitting_FWHM      = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%Fitting_Amplitude,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Fitting_Amplitude      = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%Fitting_Residual,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Fitting_Residual       = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%Fitting_Offset,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Fitting_Offset         = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%Fitting_FWHM,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Fitting_FWHM           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(MieWindResult%hlos_cog,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%hlos_cog               = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    if (associated(MieWindResult%next_wind_result)) then
       write(str_Int,*,err=997) MieWindResult%next_wind_result%wind_result_id
       write(fileunit,"(a)",err=999) &
         trim(prefix)//"%next_wind_result [points to result with id: "//&
         trim(adjustl(str_Int))
    else
       write(fileunit,"(a)",err=999) &
         trim(prefix)//"%next_wind_result [seems not associated]"
    end if

    return

997 call logmsg(log_error,"Error in AsciiWriteMieWindResult: "//&
         "could not convert integer next_wind_result to a string")
    error_flag = error_programming
    return
    

998 call logmsg(log_error,"ERROR in AsciiWriteMieWindResult: "//&
         "could not convert integer meas_index_cog_int_in_group to string.")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWriteMieWindResult: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return
    
  end subroutine AsciiWriteMieWindResult
    !  #]
  !---------------------------------------------
  subroutine InitMieProfile(MieProfile,error_flag)
    !  #[
    TYPE(MieProfileType), intent(out) :: MieProfile ! output
    integer,              intent(out) :: error_flag ! output

    ! local variable
    integer :: i

    error_flag = no_error

    MieProfile%profile_id = 0

    MieProfile%num_winds_in_profile = 0

    DO i=1,N_range_gates
       nullify(MieProfile%wrp(i)%wind_result)
    END DO

    nullify(MieProfile%next_profile)

  end subroutine InitMieProfile
    !  #]
!  subroutine DeleteMieProfile(MieProfile)
    !  #[
!    TYPE(MieProfileType), intent(inout) :: MieProfile
!
    ! no deallocation needed here
!
!  end subroutine DeleteMieProfile
    !  #]
  subroutine PrintMieProfile(MieProfile,prefix,PrintAll,error_flag)
    !  #[
    TYPE(MieProfileType), intent(in)  :: MieProfile ! input
    character(len=*),     intent(in)  :: prefix     ! input
    logical,              intent(in)  :: PrintAll   ! input
    integer,              intent(out) :: error_flag ! output

    call AsciiWriteMieProfile(MieProfile,fileunit_stdout,prefix,PrintAll,&
                              error_flag)

  end subroutine PrintMieProfile
    !  #]
  subroutine AsciiWriteMieProfile(MieProfile,fileunit,prefix,PrintAll,&
                                  error_flag)
    !  #[
    TYPE(MieProfileType), intent(in)  :: MieProfile ! input
    integer,              intent(in)  :: fileunit   ! input
    character(len=*),     intent(in)  :: prefix     ! input
    logical,              intent(in)  :: PrintAll   ! input
    integer,              intent(out) :: error_flag ! output

    ! local variables
    integer           :: i,s,step
    character(len=2)  :: str_cntr
    character(len=35) :: str_integer

    error_flag = no_error

    write(str_integer,*,err=997) MieProfile%profile_id
    write(fileunit,"(a)",err=999) trim(prefix)//"%profile_id = "//&
         trim(adjustl(str_integer))

    write(str_integer,*,err=997) MieProfile%num_winds_in_profile
    write(fileunit,"(a)",err=999) trim(prefix)//"%num_winds_in_profile = "//&
         trim(adjustl(str_integer))

    s=N_range_gates
    IF (PrintAll .or. (s .le. 1)) THEN
       step=1
    ELSE
       step = s - 1
    END IF
    DO i=1,s,step
       write(str_cntr,"(i2.2)",err=998) i
       if (associated(MieProfile%wrp(i)%wind_result)) then
          ! only print the referred wind_result_id here since the
          ! actual content has already been printed above
          write(str_integer,*,err=997) &
               MieProfile%wrp(i)%wind_result%wind_result_id
          write(fileunit,"(a)",err=999) &
               trim(prefix)//"%wrp("//trim(str_cntr)//")%wind_result "//&
               "[points to windresult with id "//trim(adjustl(str_integer))//"]"
       else
          write(fileunit,"(a)",err=999) trim(prefix)//&
               "%wind_result("//trim(str_cntr)//") [is not defined]"
       end if
    END DO

    return

997 call logmsg(log_error,"ERROR in AsciiWriteMieProfile: "//&
                "could not convert an integer to a string ...")
    error_flag = error_writing_file
    return

998 call logmsg(log_error,"ERROR in AsciiWriteMieProfile: "//&
                "could not convert the counter i to a string ...")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWriteMieProfile: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWriteMieProfile
    !  #]
  !---------------------------------------------
  subroutine InitRayleighWindResult(RayleighWindResult)
    !  #[
    TYPE(RayleighWindResultType), intent(out) :: RayleighWindResult

    RayleighWindResult%wind_result_id  = 0
    RayleighWindResult%which_range_bin = 0

    RayleighWindResult%observation_type  = Obs_Type_undefined

    ! vertical
    RayleighWindResult%alt_bottom_from_geoid = missing_indicator_FAdoxy
    RayleighWindResult%alt_vcog_from_geoid   = missing_indicator_FAdoxy
    RayleighWindResult%alt_top_from_geoid    = missing_indicator_FAdoxy

    RayleighWindResult%satrange_bottom = missing_indicator_FAdoxy
    RayleighWindResult%satrange_vcog   = missing_indicator_FAdoxy
    RayleighWindResult%satrange_top    = missing_indicator_FAdoxy

    ! horizontal/time
    RayleighWindResult%lat_start  = missing_indicator_FAdoxy
    RayleighWindResult%lat_cog    = missing_indicator_FAdoxy
    RayleighWindResult%lat_stop   = missing_indicator_FAdoxy
    RayleighWindResult%lon_start  = missing_indicator_FAdoxy
    RayleighWindResult%lon_cog    = missing_indicator_FAdoxy
    RayleighWindResult%lon_stop   = missing_indicator_FAdoxy

    call InitDateTime(RayleighWindResult%datetime_start)
    call InitDateTime(RayleighWindResult%datetime_cog)
    call InitDateTime(RayleighWindResult%datetime_stop)

    RayleighWindResult%lat_of_DEM_intersection = missing_indicator_FAdoxy
    RayleighWindResult%lon_of_DEM_intersection = missing_indicator_FAdoxy
    RayleighWindResult%alt_of_DEM_intersect_from_geoid = &
                                                 missing_indicator_FAdoxy
    RayleighWindResult%Geoid_Separation        = missing_indicator_FAdoxy

    RayleighWindResult%AziAngle           = missing_indicator_FAdoxy
    RayleighWindResult%IncAngle_Bottom    = missing_indicator_FAdoxy
    RayleighWindResult%IncAngle_VCOG           = missing_indicator_FAdoxy
    RayleighWindResult%IncAngle_Top           = missing_indicator_FAdoxy
    RayleighWindResult%LOS_Sat_Velocity   = missing_indicator_FAdoxy
    RayleighWindResult%hlos_error         = missing_indicator_FAdoxy
    RayleighWindResult%dhlos_dp           = missing_indicator_FAdoxy
    RayleighWindResult%dhlos_dT           = missing_indicator_FAdoxy
    RayleighWindResult%dhlos_drho         = missing_indicator_FAdoxy
    RayleighWindResult%rho                = missing_indicator_FAdoxy
    RayleighWindResult%Integration_Length = missing_indicator_FAdoxy
    RayleighWindResult%ground_corr_velocity = missing_indicator_FAdoxy

    RayleighWindResult%Validity_Flag      = .false.
    RayleighWindResult%flags1             = 0_IntAuc
    RayleighWindResult%flags2             = 0_IntAuc
    RayleighWindResult%flags3             = 0_IntAuc

    RayleighWindResult%meas_index_cog_int_in_group = -1

    RayleighWindResult%N_Meas_in_class = 0
    RayleighWindResult%T_ref     = missing_indicator_FAdoxy
    RayleighWindResult%p_ref     = missing_indicator_FAdoxy
    RayleighWindResult%hlos_cog  = missing_indicator_FAdoxy

    nullify(RayleighWindResult%next_wind_result)

  end subroutine InitRayleighWindResult
    !  #]
  subroutine PrintRayleighWindResult(RayleighWindResult,prefix,error_flag)
    !  #[
    TYPE(RayleighWindResultType), intent(in)  :: RayleighWindResult ! input
    character(len=*),             intent(in)  :: prefix             ! input
    integer,                      intent(out) :: error_flag         ! output

    call AsciiWriteRaylWindResult(RayleighWindResult,fileunit_stdout,&
                                    prefix,error_flag)

  end subroutine PrintRayleighWindResult
    !  #]
  subroutine AsciiWriteRaylWindResult(RayleighWindResult,fileunit,prefix,&
                                      error_flag)
    !  #[
    TYPE(RayleighWindResultType), intent(in)  :: RayleighWindResult ! input
    integer,                      intent(in)  :: fileunit           ! input
    character(len=*),             intent(in)  :: prefix             ! input
    integer,                      intent(out) :: error_flag         ! output

    ! local variables
    character(len=35)                  :: str_Int
    character(len=maxlen_IntAus)       :: str_IntAus
    character(len=maxlen_FAdoxy_full)  :: str_FAdoxy
    character(len=maxlen_DateTime_KVT) :: DateTime_KVT
    character(len=maxlen_IntAucFlags)  :: str_value_IntAucFlags
    character(len=256)                 :: obs_type_str

    error_flag = no_error

    write(str_Int,*,err=998) RayleighWindResult%wind_result_id
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%wind_result_id  = "//&
         trim(adjustl(str_Int))

    write(str_Int,*,err=998) RayleighWindResult%which_range_bin
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%which_range_bin = "//&
         trim(adjustl(str_Int))

    obs_type_str = GetObsTypeText(RayleighWindResult%observation_type)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%observation_type  = "//trim(obs_type_str)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(RayleighWindResult%alt_bottom_from_geoid,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%alt_bottom_from_geoid   = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%alt_vcog_from_geoid,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%alt_vcog_from_geoid      = "//trim(str_FAdoxy)
    
    call SetFAdoFull_or_Missing(RayleighWindResult%satrange_bottom,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%satrange_bottom          = "//trim(str_FAdoxy)

   call SetFAdoFull_or_Missing(RayleighWindResult%satrange_vcog,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%satrange_vcog            = "//trim(str_FAdoxy)

   call SetFAdoFull_or_Missing(RayleighWindResult%satrange_top,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%satrange_top             = "//trim(str_FAdoxy)
    
    call SetFAdoFull_or_Missing(RayleighWindResult%alt_top_from_geoid,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%alt_top_from_geoid      = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%lat_start,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lat_start               = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%lat_cog,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lat_cog                 = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%lat_stop,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lat_stop                = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%lon_start,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lon_start               = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%lon_cog,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lon_cog                 = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%lon_stop,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lon_stop                = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    DateTime_KVT = Construct_KVT_DateTime(RayleighWindResult%datetime_start)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%datetime_start         = "//trim(DateTime_KVT)

    DateTime_KVT = Construct_KVT_DateTime(RayleighWindResult%datetime_cog)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%datetime_cog           = "//trim(DateTime_KVT)

    DateTime_KVT = Construct_KVT_DateTime(RayleighWindResult%datetime_stop)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%datetime_stop          = "//trim(DateTime_KVT)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(RayleighWindResult%lat_of_DEM_intersection,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lat_of_DEM_intersection = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%lon_of_DEM_intersection,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%lon_of_DEM_intersection = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
                     RayleighWindResult%alt_of_DEM_intersect_from_geoid,&
                     str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%alt_of_DEM_intersect_from_geoid = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
                     RayleighWindResult%Geoid_Separation,str_FAdoxy,&
                     error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Geoid_Separation        = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%AziAngle,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%AziAngle           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%IncAngle_Bottom,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%IncAngle_Bottom    = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%IncAngle_VCOG,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%IncAngle_VCOG      = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%IncAngle_Top,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%IncAngle_Top       = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%LOS_Sat_Velocity,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%LOS_Sat_Velocity   = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%hlos_error,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%hlos_error         = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%dhlos_dp,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%dhlos_dp           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%dhlos_dT,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%dhlos_dT           = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%dhlos_drho,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%dhlos_drho         = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%rho,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%rho                = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(&
                     RayleighWindResult%Integration_Length,str_FAdoxy,&
                     error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%Integration_Length = "//trim(str_FAdoxy)//" [km]"

    call SetFAdoFull_or_Missing(RayleighWindResult%ground_corr_velocity,&
                                str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%ground_corr_velocity = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"
    
    if (RayleighWindResult%Validity_Flag) then
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Validity_Flag      = .true."
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%Validity_Flag      = .false."
    end if

    call SetIntAucFlags(RayleighWindResult%flags1,&
                        str_value_IntAucFlags,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags1                = "//trim(str_value_IntAucFlags)

    call SetIntAucFlags(RayleighWindResult%flags2,&
                        str_value_IntAucFlags,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags2                = "//trim(str_value_IntAucFlags)

    call SetIntAucFlags(RayleighWindResult%flags3,&
                        str_value_IntAucFlags,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%flags3                = "//trim(str_value_IntAucFlags)

    write(str_Int,*,err=998) RayleighWindResult%meas_index_cog_int_in_group
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%meas_index_cog_int_in_group = "//&
         trim(adjustl(str_Int))

    call SetIntAus_or_Missing(RayleighWindResult%N_Meas_in_class,&
                             str_IntAus,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%N_Meas_in_class         = "//trim(str_IntAus)

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing(RayleighWindResult%T_ref,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%T_ref              = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%p_ref,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%p_ref              = "//trim(str_FAdoxy)

    call SetFAdoFull_or_Missing(RayleighWindResult%hlos_cog,str_FAdoxy,&
                                error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%hlos_cog           = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"

    if (associated(RayleighWindResult%next_wind_result)) then
       write(str_Int,*,err=997) &
            RayleighWindResult%next_wind_result%wind_result_id
       write(fileunit,"(a)",err=999) &
         trim(prefix)//"%next_wind_result [points to result with id: "//&
         trim(adjustl(str_Int))
    else
       write(fileunit,"(a)",err=999) &
         trim(prefix)//"%next_wind_result [seems not associated]"
    end if

    return

997 call logmsg(log_error,"Error in AsciiWriteRaylWindResult: "//&
         "could not convert integer next_wind_result to a string")
    error_flag = error_programming
    return

998 call logmsg(log_error,"ERROR in AsciiWriteRaylWindResult: "//&
         "could not convert integer meas_index_cog_int_in_group to string.")
    error_flag = error_programming
    return

999 call logmsg(log_error,"ERROR in AsciiWriteRaylWindResult: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWriteRaylWindResult
    !  #]
  !---------------------------------------------
  subroutine InitRayleighProfile(RayleighProfile,error_flag)
    !  #[
    TYPE(RayleighProfileType), intent(out) :: RayleighProfile ! output
    integer,                   intent(out) :: error_flag      ! output

    ! local variable
    integer :: i

    error_flag = no_error

    RayleighProfile%profile_id = -1

    RayleighProfile%num_winds_in_profile = 0

    DO i=1,N_range_gates
       nullify(RayleighProfile%wrp(i)%wind_result)
    END DO

    nullify(RayleighProfile%next_profile)

  end subroutine InitRayleighProfile
    !  #]
!  subroutine DeleteRayleighProfile(RayleighProfile)
    !  #[
!    TYPE(RayleighProfileType), intent(inout) :: RayleighProfile
!
    ! no deallocation needed here
!
!  end subroutine DeleteRayleighProfile
    !  #]
  subroutine PrintRayleighProfile(RayleighProfile,prefix,PrintAll,error_flag)
    !  #[
    TYPE(RayleighProfileType), intent(in)  :: RayleighProfile ! input
    character(len=*),          intent(in)  :: prefix          ! input
    logical,                   intent(in)  :: PrintAll        ! input
    integer,                   intent(out) :: error_flag      ! output

    call AsciiWriteRayleighProfile(RayleighProfile,fileunit_stdout,&
                                   prefix,PrintAll,error_flag)

  end subroutine PrintRayleighProfile
    !  #]
  subroutine AsciiWriteRayleighProfile(RayleighProfile,fileunit,&
                                       prefix,PrintAll,error_flag)
    !  #[
    TYPE(RayleighProfileType), intent(in)  :: RayleighProfile ! input
    integer,                   intent(in)  :: fileunit        ! input
    character(len=*),          intent(in)  :: prefix          ! input
    logical,                   intent(in)  :: PrintAll        ! input
    integer,                   intent(out) :: error_flag      ! output

    ! local variables
    integer           :: i,s,step
    character(len=2)  :: str_cntr
    character(len=35) :: str_integer

    error_flag = no_error

    write(str_integer,*,err=997) RayleighProfile%profile_id
    write(fileunit,"(a)",err=999) trim(prefix)//"%profile_id = "//&
         trim(adjustl(str_integer))

    write(str_integer,*,err=997) RayleighProfile%num_winds_in_profile
    write(fileunit,"(a)",err=999) trim(prefix)//"%num_winds_in_profile = "//&
         trim(adjustl(str_integer))

    s=N_range_gates
    IF (PrintAll .or. (s .le. 1)) THEN
       step=1
    ELSE
       step = s - 1
    END IF
    DO i=1,s,step
       write(str_cntr,"(i2.2)",err=998) i
       if (associated(RayleighProfile%wrp(i)%wind_result)) then
          ! only print the referred wind_result_id here since the
          ! actual content has already been printed above
          write(str_integer,*,err=997) &
               RayleighProfile%wrp(i)%wind_result%wind_result_id
          write(fileunit,"(a)",err=999) &
               trim(prefix)//"%wrp("//trim(str_cntr)//")%wind_result "//&
               "[points to windresult with id "//trim(adjustl(str_integer))//"]"

       else
          write(fileunit,"(a)",err=999) trim(prefix)//&
               "%wind_result("//trim(str_cntr)//") [is not defined]"
       end if
    END DO

    return

997 call logmsg(log_error,"ERROR in AsciiWriteRayleighProfile: "//&
                "could not convert an integer to a string ...")
    error_flag = error_writing_file
    return

998 call logmsg(log_error,"ERROR in AsciiWriteRayleighProfile: "//&
                "could not convert the counter i to a string ...")
    error_flag = error_writing_file
    return

999 call logmsg(log_error, "ERROR in AsciiWriteRayleighProfile: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return
    
  end subroutine AsciiWriteRayleighProfile
    !  #]
  !---------------------------------------------
  subroutine InitMieGroupResults(Mie_Group_Results)
    !  #[
    type(Mie_Group_Results_Type), intent(out) :: Mie_Group_Results ! output

    Mie_Group_Results%group_result_id = -1
    Mie_Group_Results%first_Meas = 0
    Mie_Group_Results%last_Meas  = 0
    Mie_Group_Results%reason_to_end_this_group = ENDGRP_undefined
    Mie_Group_Results%rangebin_causing_group_to_end = 0

    Mie_Group_Results%nr_of_wind_results = 0
    nullify(Mie_Group_Results%first_wind_result)
    nullify(Mie_Group_Results%last_wind_result)

    Mie_Group_Results%nr_of_profiles = 0
    nullify(Mie_Group_Results%first_profile)
    nullify(Mie_Group_Results%last_profile)

  end subroutine InitMieGroupResults
    !  #]
  subroutine DeleteMieGroupResults(Mie_Group_Results)
    !  #[
    type(Mie_Group_Results_Type), intent(inout) :: Mie_Group_Results ! deleted

    ! local variables
    type(MieWindResultType), pointer :: this_wind_result
    type(MieWindResultType), pointer :: wind_result_to_delete
    type(MieProfileType),    pointer :: this_profile
    type(MieProfileType),    pointer :: profile_to_delete

    ! delete all wind results
    this_wind_result => Mie_Group_Results%first_wind_result
    do while ( associated(this_wind_result) )
       wind_result_to_delete => this_wind_result
       this_wind_result => this_wind_result%next_wind_result
       deallocate(wind_result_to_delete)
    end do

    ! delete all profiles
    this_profile => Mie_Group_Results%first_profile
    do while ( associated(this_profile) )
       profile_to_delete => this_profile
       this_profile => this_profile%next_profile
       ! this call is not needed since the referred wind results
       ! have already been deleted above
       !call DeleteMieProfile(profile_to_delete)
       deallocate(profile_to_delete)
    end do

  end subroutine DeleteMieGroupResults
    !  #]
  subroutine PrintMieGroupResults(Mie_Group_Results,prefix,&
                                  PrintAll,error_flag)
    !  #[
    type(Mie_Group_Results_Type), intent(in)  :: Mie_Group_Results ! input
    character(len=*),             intent(in)  :: prefix     ! input
    logical,                      intent(in)  :: PrintAll   ! input
    integer,                      intent(out) :: error_flag ! output

    call AsciiWriteMieGroupResults(Mie_Group_Results,fileunit_stdout,&
                                   prefix,PrintAll,error_flag)

  end subroutine PrintMieGroupResults
    !  #]
  subroutine AsciiWriteMieGroupResults(Mie_Group_Results,fileunit,prefix,&
                                       PrintAll,error_flag)
    !  #[
    type(Mie_Group_Results_Type), intent(in)  :: Mie_Group_Results ! input
    integer,                      intent(in)  :: fileunit   ! input
    character(len=*),             intent(in)  :: prefix     ! input
    logical,                      intent(in)  :: PrintAll   ! input
    integer,                      intent(out) :: error_flag ! output

    ! local variables
    integer            :: wind_result_counter, profile_counter
    character(len=35)  :: str_Integer
    character(len=6)   :: str_cntr
    character(len=256) :: ENDGRP_text
    type(MieWindResultType), pointer :: this_wind_result
    type(MieProfileType), pointer :: this_profile

    error_flag = no_error

    write(str_Integer,*,err=998) Mie_Group_Results%group_result_id
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%group_result_id = "//&
         trim(adjustl(str_Integer))

    write(str_Integer,*,err=998) Mie_Group_Results%first_Meas
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%first_Meas = "//&
         trim(adjustl(str_Integer))

    write(str_Integer,*,err=998) Mie_Group_Results%last_Meas
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%last_Meas = "//&
         trim(adjustl(str_Integer))

    ENDGRP_text = ENDGRP_to_text(Mie_Group_Results%reason_to_end_this_group)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%reason_to_end_this_group = "//trim(ENDGRP_text)

    write(str_Integer,*,err=998) Mie_Group_Results%rangebin_causing_group_to_end
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%rangebin_causing_group_to_end = "//&
         trim(adjustl(str_Integer))

    write(str_Integer,*,err=998) Mie_Group_Results%nr_of_wind_results
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_of_wind_results = "//&
         trim(adjustl(str_Integer))

    if ( associated(Mie_Group_Results%first_wind_result) ) then
       write(str_cntr,"(i6)",err=998) &
            Mie_Group_Results%first_wind_result%wind_result_id
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%first_wind_result = [points to wind result "//&
            "with id nr.] "//trim(str_cntr)
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%first_wind_result = [seems not defined]"
    end if

    if ( associated(Mie_Group_Results%last_wind_result) ) then
       write(str_cntr,"(i6)",err=998) &
            Mie_Group_Results%last_wind_result%wind_result_id
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%last_wind_result = [points to wind result "//&
            "with id nr.] "//trim(str_cntr)
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%last_wind_result = [seems not defined]"
    end if

    wind_result_counter = 1
    this_wind_result => Mie_Group_Results%first_wind_result
    do while( associated(this_wind_result))
       write(str_cntr,"(i6.6)",err=998) wind_result_counter
       call AsciiWriteMieWindResult(this_wind_result,fileunit,&
            trim(prefix)//"%wind_result("//trim(str_cntr)//")",error_flag)
       this_wind_result => this_wind_result%next_wind_result
       wind_result_counter = wind_result_counter+1
    end do

    write(str_Integer,*,err=998) Mie_Group_Results%nr_of_profiles
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_of_profiles = "//&
         trim(adjustl(str_Integer))

    if ( associated(Mie_Group_Results%first_profile) ) then
       write(str_cntr,"(i6)",err=998) &
            Mie_Group_Results%first_profile%profile_id
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%first_profile = [points to a profile "//&
            "with id nr.] "//trim(str_cntr)
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%first_profile = [seems not defined]"
    end if

    if ( associated(Mie_Group_Results%last_profile) ) then
       write(str_cntr,"(i6)",err=998) &
            Mie_Group_Results%last_profile%profile_id
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%last_profile = [points to a profile "//&
            "with id nr.] "//trim(str_cntr)
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%last_profile = [seems not defined]"
    end if

    profile_counter = 1
    this_profile => Mie_Group_Results%first_profile
    do while( associated(this_profile))
       write(str_cntr,"(i6.6)",err=998) profile_counter
       call AsciiWriteMieProfile(this_profile,fileunit,&
            trim(prefix)//"%profile("//trim(str_cntr)//")",&
            PrintAll,error_flag)
       if (error_flag .ne. no_error) return
       this_profile => this_profile%next_profile
       profile_counter = profile_counter+1
    end do

    return

998 call logmsg(log_error,"ERROR in AsciiWriteMieGroupResults: "//&
         "could not convert a default integer to a string")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWriteMieGroupResults: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWriteMieGroupResults
    !  #]
  subroutine AddMieProfileToGroup(Mie_Group_Results,new_MieProfile,error_flag)
    !  #[
    type(Mie_Group_Results_Type), &
                          intent(inout) :: Mie_Group_Results ! modified
    type(MieProfileType), pointer       :: new_MieProfile    ! output
    integer,              intent(out)   :: error_flag        ! output

    ! local variables
    integer :: AllocStatus

    error_flag = no_error

    ! allocate and initialise the new profile
    allocate(new_MieProfile, STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error,"Allocation failure in subroutine "//&
                   "AddMieProfileToGroup")
       error_flag = error_allocate
       return
    END IF
    call InitMieProfile(new_MieProfile,error_flag)
    if (error_flag .ne. no_error) return
    
    ! add the new profile to the data structure
    if (.not. associated(Mie_Group_Results%first_profile)) then
       Mie_Group_Results%first_profile => new_MieProfile
    end if

    if (associated(Mie_Group_Results%last_profile)) then
       Mie_Group_Results%last_profile%next_profile => new_MieProfile
    end if    
    Mie_Group_Results%last_profile => new_MieProfile

    Mie_Group_Results%nr_of_profiles = &
         Mie_Group_Results%nr_of_profiles + 1
    
  end subroutine AddMieProfileToGroup
    !  #]
  subroutine AddMieWindResultToGroup(Mie_Group_Results,MieProfile,&
                                     new_wind_result,range_bin_nr,error_flag)
    !  #[
    type(Mie_Group_Results_Type), &
                             intent(inout) :: Mie_Group_Results ! modified
    ! possible todo: make this profile optional, since it should also
    ! be possible to process without defining any profiles
    type(MieProfileType),    pointer       :: MieProfile        ! modified
    type(MieWindResultType), pointer       :: new_wind_result   ! output
    integer,                 intent(in)    :: range_bin_nr      ! input
    integer,                 intent(out)   :: error_flag        ! output

    ! local variables
    integer :: AllocStatus

    error_flag = no_error

    ! allocate and initialise the new wind result
    allocate(new_wind_result, STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error,"Allocation failure in subroutine "//&
                   "AddMieWindResultToGroup")
       error_flag = error_allocate
       return
    END IF
    call InitMieWindResult(new_wind_result)
    
    ! add the new wind result to the data structure
    if (.not. associated(Mie_Group_Results%first_wind_result)) then
       Mie_Group_Results%first_wind_result => new_wind_result
    end if

    if (associated(Mie_Group_Results%last_wind_result)) then
       Mie_Group_Results%last_wind_result%next_wind_result => new_wind_result
    end if
    Mie_Group_Results%last_wind_result => new_wind_result

    ! add the new wind result to the profile
    MieProfile%wrp(range_bin_nr)%wind_result => new_wind_result
    MieProfile%num_winds_in_profile = MieProfile%num_winds_in_profile + 1

    ! store the rangebin number for this wind result
    new_wind_result%which_range_bin = range_bin_nr
    
    Mie_Group_Results%nr_of_wind_results = &
         Mie_Group_Results%nr_of_wind_results + 1

  end subroutine AddMieWindResultToGroup
    !  #]
  !---------------------------------------------
  subroutine InitRaylGroupResults(Rayleigh_Group_Results)
    !  #[
    type(Rayleigh_Group_Results_Type), &
         intent(out) :: Rayleigh_Group_Results ! output

    Rayleigh_Group_Results%group_result_id = -1
    Rayleigh_Group_Results%first_Meas = 0
    Rayleigh_Group_Results%last_Meas  = 0
    Rayleigh_Group_Results%reason_to_end_this_group = ENDGRP_undefined
    Rayleigh_Group_Results%rangebin_causing_group_to_end = 0

    Rayleigh_Group_Results%calibration_and_solid_angle = &
         missing_indicator_FAdoxy
    Rayleigh_Group_Results%FP_On_Upper_Bin_mean = missing_indicator_FAdoxy
    Rayleigh_Group_Results%FP_On_Upper_Bin_stdv = missing_indicator_FAdoxy
    
    Rayleigh_Group_Results%nr_of_wind_results = 0
    nullify(Rayleigh_Group_Results%first_wind_result)
    nullify(Rayleigh_Group_Results%last_wind_result)

    Rayleigh_Group_Results%nr_of_profiles = 0
    nullify(Rayleigh_Group_Results%first_profile)
    nullify(Rayleigh_Group_Results%last_profile)

  end subroutine InitRaylGroupResults
    !  #]
  subroutine DeleteRaylGroupResults(Rayleigh_Group_Results)
    !  #[
    type(Rayleigh_Group_Results_Type), &
         intent(inout) :: Rayleigh_Group_Results ! deleted

    ! local variable
    type(RayleighWindResultType), pointer :: this_wind_result
    type(RayleighWindResultType), pointer :: wind_result_to_delete
    type(RayleighProfileType),    pointer :: this_profile
    type(RayleighProfileType),    pointer :: profile_to_delete

    ! delete all wind results
    this_wind_result => Rayleigh_Group_Results%first_wind_result
    do while ( associated(this_wind_result) )
       wind_result_to_delete => this_wind_result
       this_wind_result => this_wind_result%next_wind_result
       deallocate(wind_result_to_delete)
    end do

    ! delete all profiles
    this_profile => Rayleigh_Group_Results%first_profile
    do while ( associated(this_profile) )
       profile_to_delete => this_profile
       this_profile => this_profile%next_profile
       ! this call is not needed since the referred wind results
       ! have already been deleted above
       !call DeleteRayleighProfile(profile_to_delete)
       deallocate(profile_to_delete)
    end do

  end subroutine DeleteRaylGroupResults
    !  #] 
  subroutine PrintRaylGroupResults(Rayleigh_Group_Results,prefix,&
                                   PrintAll,error_flag)
    !  #[
    type(Rayleigh_Group_Results_Type), &
         intent(in) :: Rayleigh_Group_Results ! input
    character(len=*),              intent(in)  :: prefix     ! input
    logical,                       intent(in)  :: PrintAll   ! input
    integer,                       intent(out) :: error_flag ! output

    call AsciiWriteRaylGroupResults(Rayleigh_Group_Results,fileunit_stdout,&
                                    prefix,PrintAll,error_flag)

  end subroutine PrintRaylGroupResults
    !  #]
  subroutine AsciiWriteRaylGroupResults(Rayleigh_Group_Results,fileunit,prefix,&
                                        PrintAll,error_flag)
    !  #[
    type(Rayleigh_Group_Results_Type), &
         intent(in) :: Rayleigh_Group_Results ! input
    integer,                       intent(in)  :: fileunit   ! input
    character(len=*),              intent(in)  :: prefix     ! input
    logical,                       intent(in)  :: PrintAll   ! input
    integer,                       intent(out) :: error_flag ! output

    ! local variables
    integer            :: wind_result_counter, profile_counter
    character(len=35)  :: str_Integer
    character(len=maxlen_FAdoxy_full)  :: str_FAdoxy
    character(len=6)   :: str_cntr
    character(len=256) :: ENDGRP_text
    type(RayleighWindResultType), pointer :: this_wind_result
    type(RayleighProfileType),    pointer :: this_profile

    error_flag = no_error

    write(str_Integer,*,err=998) Rayleigh_Group_Results%group_result_id
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%group_result_id = "//&
         trim(adjustl(str_Integer))

    write(str_Integer,*,err=998) Rayleigh_Group_Results%first_Meas
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%first_Meas = "//&
         trim(adjustl(str_Integer))

    write(str_Integer,*,err=998) Rayleigh_Group_Results%last_Meas
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%last_Meas = "//&
         trim(adjustl(str_Integer))

    ENDGRP_text = ENDGRP_to_text(Rayleigh_Group_Results%&
                                      reason_to_end_this_group)
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%reason_to_end_this_group = "//trim(ENDGRP_text)

    write(str_Integer,*,err=998) &
         Rayleigh_Group_Results%rangebin_causing_group_to_end
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%rangebin_causing_group_to_end = "//&
         trim(adjustl(str_Integer))

    write(fileunit,"(a)",err=999) "REALACC(12)"

    call SetFAdoFull_or_Missing( &
         Rayleigh_Group_Results%calibration_and_solid_angle,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%calibration_and_solid_angle = "//trim(str_FAdoxy)
    
    call SetFAdoFull_or_Missing(Rayleigh_Group_Results%FP_On_Upper_Bin_mean,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%FP_On_Upper_Bin_mean        = "//trim(str_FAdoxy)
    
    call SetFAdoFull_or_Missing(Rayleigh_Group_Results%FP_On_Upper_Bin_stdv,&
         str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%FP_On_Upper_Bin_stdv        = "//trim(str_FAdoxy)

    write(fileunit,"(a)",err=999) "ENDREALACC"
    
    write(str_Integer,*,err=998) &
         Rayleigh_Group_Results%nr_of_wind_results
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_of_wind_results = "//&
         trim(adjustl(str_Integer))

    if (associated(Rayleigh_Group_Results%first_wind_result)) THEN
       write(str_cntr,"(i6)",err=998) &
            Rayleigh_Group_Results%first_wind_result%wind_result_id
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%first_wind_result = [points to wind result "//&
            "with id nr.] "//trim(str_cntr)
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%first_wind_result = [seems not defined]"
    end if
    
    if (associated(Rayleigh_Group_Results%last_wind_result)) THEN
       write(str_cntr,"(i6)",err=998) &
            Rayleigh_Group_Results%last_wind_result%wind_result_id
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%last_wind_result = [points to wind result "//&
            "with id nr.] "//trim(str_cntr)
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%last_wind_result = [seems not defined]"
    end if

    wind_result_counter = 1
    this_wind_result => Rayleigh_Group_Results%first_wind_result
    do while( associated(this_wind_result))
       write(str_cntr,"(i6.6)",err=998) wind_result_counter
       call AsciiWriteRaylWindResult(this_wind_result,fileunit,&
            trim(prefix)//"%wind_result("//trim(str_cntr)//")",error_flag)
       this_wind_result => this_wind_result%next_wind_result
       wind_result_counter = wind_result_counter+1
    end do

    write(str_Integer,*,err=998) Rayleigh_Group_Results%nr_of_profiles
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_of_profiles = "//&
         trim(adjustl(str_Integer))

    if ( associated(Rayleigh_Group_Results%first_profile) ) then
       write(str_cntr,"(i6)",err=998) &
            Rayleigh_Group_Results%first_profile%profile_id
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%first_profile = [points to a profile "//&
            "with id nr.] "//trim(str_cntr)
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%first_profile = [seems not defined]"
    end if

    if ( associated(Rayleigh_Group_Results%last_profile) ) then
       write(str_cntr,"(i6)",err=998) &
            Rayleigh_Group_Results%last_profile%profile_id
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%last_profile = [points to a profile "//&
            "with id nr.] "//trim(str_cntr)
    else
       write(fileunit,"(a)",err=999) &
            trim(prefix)//"%last_profile = [seems not defined]"
    end if

    profile_counter = 1
    this_profile => Rayleigh_Group_Results%first_profile
    do while( associated(this_profile))
       write(str_cntr,"(i6.6)",err=998) profile_counter
       call AsciiWriteRayleighProfile(this_profile,fileunit,&
            trim(prefix)//"%profile("//trim(str_cntr)//")",&
            PrintAll,error_flag)
       if (error_flag .ne. no_error) return
       this_profile => this_profile%next_profile
       profile_counter = profile_counter+1
    end do

    return

998 call logmsg(log_error,"ERROR in AsciiWriteRaylGroupResults: "//&
         "could not convert a default integer to a string")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"ERROR in AsciiWriteRaylGroupResults: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine AsciiWriteRaylGroupResults
    !  #]
  subroutine AddRaylProfileToGroup(Rayleigh_Group_Results,&
                                   new_RayleighProfile,error_flag)
    !  #[
    type(Rayleigh_Group_Results_Type), &
                          intent(inout) :: Rayleigh_Group_Results ! modified
    type(RayleighProfileType), pointer       :: new_RayleighProfile ! output
    integer,                   intent(out)   :: error_flag          ! output

    ! local variables
    integer :: AllocStatus

    error_flag = no_error

    ! allocate and initialise the new profile
    allocate(new_RayleighProfile, STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error,"Allocation failure in subroutine "//&
                   "AddRaylProfileToGroup")
       error_flag = error_allocate
       return
    END IF
    call InitRayleighProfile(new_RayleighProfile,error_flag)
    if (error_flag .ne. no_error) return
    
    ! add the new profile to the data structure
    if (.not. associated(Rayleigh_Group_Results%first_profile)) then
       Rayleigh_Group_Results%first_profile => new_RayleighProfile
    end if

    if (associated(Rayleigh_Group_Results%last_profile)) then
       Rayleigh_Group_Results%last_profile%next_profile => new_RayleighProfile
    end if    
    Rayleigh_Group_Results%last_profile => new_RayleighProfile

    Rayleigh_Group_Results%nr_of_profiles = &
         Rayleigh_Group_Results%nr_of_profiles + 1
    
  end subroutine AddRaylProfileToGroup
    !  #]
  subroutine AddRaylWindResultToGroup(Rayleigh_Group_Results,RayleighProfile,&
                                      new_wind_result,range_bin_nr,error_flag)
    !  #[
    type(Rayleigh_Group_Results_Type), &
                             intent(inout) :: Rayleigh_Group_Results ! modified
    ! possible todo: make this profile optional, since it should also
    ! be possible to process without defining any profiles
    type(RayleighProfileType),    pointer  :: RayleighProfile        ! modified
    type(RayleighWindResultType), pointer  :: new_wind_result   ! output
    integer,                 intent(in)    :: range_bin_nr      ! input
    integer,                 intent(out)   :: error_flag        ! output

    ! local variables
    integer :: AllocStatus

    error_flag = no_error

    ! allocate and initialise the new wind result
    allocate(new_wind_result, STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       call logmsg(log_error,"Allocation failure in subroutine "//&
                   "AddRaylWindResultToGroup")
       error_flag = error_allocate
       return
    END IF
    call InitRayleighWindResult(new_wind_result)
    
    ! add the new wind result to the data structure
    if (.not. associated(Rayleigh_Group_Results%first_wind_result)) then
       Rayleigh_Group_Results%first_wind_result => new_wind_result
    end if

    if (associated(Rayleigh_Group_Results%last_wind_result)) then
       Rayleigh_Group_Results%last_wind_result%next_wind_result => &
            new_wind_result
    end if
    Rayleigh_Group_Results%last_wind_result => new_wind_result

    ! add the new wind result to the profile
    RayleighProfile%wrp(range_bin_nr)%wind_result => new_wind_result
    RayleighProfile%num_winds_in_profile = &
         RayleighProfile%num_winds_in_profile + 1

    ! store the rangebin number for this wind result
    new_wind_result%which_range_bin = range_bin_nr
    
    Rayleigh_Group_Results%nr_of_wind_results = &
         Rayleigh_Group_Results%nr_of_wind_results + 1

  end subroutine AddRaylWindResultToGroup
    !  #]
  !---------------------------------------------
  subroutine InitWorkingData(WorkingData)
    !  #[
    TYPE(WorkingDataType), intent(out) :: WorkingData        ! output

    call Init_L1B_File_Level_Data(WorkingData%L1B_File_Level_Data)

    WorkingData%nr_of_AMD_profiles = 0
    nullify(WorkingData%AMD_InputScreening)

    WorkingData%total_nr_of_meas_in_L1B_file = 0
    nullify(WorkingData%Meas_Level_Data)

    WorkingData%nr_of_Mie_groups = 0
    WorkingData%nr_of_Rayleigh_groups = 0
    nullify(WorkingData%Mie_Group_Results)
    nullify(WorkingData%Rayleigh_Group_Results)

    ! init to 0, since the first valid bin obs will have count 1
    WorkingData%last_used_mie_group_result_id = 0
    WorkingData%last_used_rayl_group_result_id = 0
    WorkingData%last_used_mie_wind_result_id = 0
    WorkingData%last_used_rayl_wind_result_id = 0
    WorkingData%last_used_mie_profile_id = 0
    WorkingData%last_used_rayl_profile_id = 0

  END subroutine InitWorkingData
  !  #]
  subroutine AllocateAMDinputScreening(WorkingData,nr_of_AMD_profiles, &
                                       error_flag)
    !  #[
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! modified
    integer,               intent(in)    :: nr_of_AMD_profiles ! input
    integer,               intent(out)   :: error_flag         ! output

    ! local variables
    integer :: i, AllocStatus

    ! init
    error_flag = no_error
    nullify(WorkingData%AMD_InputScreening)

    if (nr_of_AMD_profiles .lt. 0) then
       call logmsg(log_error,"Error in AllocateAMDinputScreening: "//&
            "negative number of AMD profiles is not allowed!")
       error_flag = error_programming
       return
    end if

    if (nr_of_AMD_profiles .gt. 0) then
       allocate(WorkingData%AMD_InputScreening(nr_of_AMD_profiles),&
                STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation error in AllocateAMDinputScreening")
          error_flag = error_allocate
          return
       END IF

       ! init the allocated memory
       do i=1,nr_of_AMD_profiles
          call Init_AMD_InputScreening(WorkingData%AMD_InputScreening(i))
       end do

       WorkingData%nr_of_AMD_profiles = nr_of_AMD_profiles
    end if
    
  end subroutine AllocateAMDinputScreening
    !  #]
  subroutine AllocateMeasLevelData(WorkingData, nr_of_measurements, &
                                   error_flag)
    !  #[
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! modified
    integer,               intent(in)    :: nr_of_measurements ! input
    integer,               intent(out)   :: error_flag         ! output

    ! local variables
    integer :: i, AllocStatus

    ! init
    error_flag = no_error
    nullify(WorkingData%Meas_Level_Data)

    if (nr_of_measurements .lt. 0) then
       call logmsg(log_error,"Error in AllocateMeasLevelData: "//&
            "negative number of measurements is not allowed!")
       error_flag = error_programming
       return
    end if

    if (nr_of_measurements .gt. 0) then
       allocate(WorkingData%Meas_Level_Data(nr_of_measurements),&
                STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation error in AllocateMeasLevelData")
          error_flag = error_allocate
          return
       END IF

       ! init the allocated memory
       do i=1,nr_of_measurements
          call InitMeasLevelData(WorkingData%Meas_Level_Data(i), error_flag)
          if (error_flag .ne. no_error) return
       end do

       WorkingData%total_nr_of_meas_in_L1B_file = nr_of_measurements
    end if
    
  end subroutine AllocateMeasLevelData
    !  #]
  subroutine AllocateMieGroupResults(WorkingData, nr_of_mie_groups, &
                                     error_flag)
    !  #[
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! modified
    integer,               intent(in)    :: nr_of_mie_groups ! input
    integer,               intent(out)   :: error_flag       ! output

    ! local variables
    integer :: i, AllocStatus

    ! init
    error_flag = no_error
    nullify(WorkingData%Mie_Group_Results)

    if (nr_of_mie_groups .lt. 0) then
       call logmsg(log_error,"Error in AllocateMieGroupResults: "//&
            "negative number of Mie groups is not allowed!")
       error_flag = error_programming
       return
    end if

    if (nr_of_mie_groups .gt. 0) then
       allocate(WorkingData%Mie_Group_Results(nr_of_mie_groups),&
                STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation error in AllocateMieGroupResults")
          error_flag = error_allocate
          return
       END IF

       ! init the allocated memory
       do i=1,nr_of_mie_groups
          call InitMieGroupResults(WorkingData%Mie_Group_Results(i))
       end do

       WorkingData%nr_of_mie_groups = nr_of_mie_groups
    end if
    
  end subroutine AllocateMieGroupResults
    !  #]
  subroutine AllocateRaylGroupResults(WorkingData, nr_of_rayleigh_groups, &
                                      error_flag)
    !  #[
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! modified
    integer,               intent(in)    :: nr_of_rayleigh_groups ! input
    integer,               intent(out)   :: error_flag       ! output

    ! local variables
    integer :: i, AllocStatus

    ! init
    error_flag = no_error
    nullify(WorkingData%Rayleigh_Group_Results)

    if (nr_of_rayleigh_groups .lt. 0) then
       call logmsg(log_error,"Error in AllocateRaylGroupResults: "//&
            "negative number of Rayleigh groups is not allowed!")
       error_flag = error_programming
       return
    end if

    if (nr_of_rayleigh_groups .gt. 0) then
       allocate(WorkingData%Rayleigh_Group_Results(nr_of_Rayleigh_groups),&
                STAT=AllocStatus)
       IF (AllocStatus .ne. 0) THEN
          call logmsg(log_error,"Allocation error in AllocateRaylGroupResults")
          error_flag = error_allocate
          return
       END IF

       ! init the allocated memory
       do i=1,nr_of_rayleigh_groups
          call InitRaylGroupResults(WorkingData%Rayleigh_Group_Results(i))
       end do

       WorkingData%nr_of_rayleigh_groups = nr_of_rayleigh_groups
    end if
    
  end subroutine AllocateRaylGroupResults
    !  #]
  subroutine DeleteWorkingData(WorkingData, error_flag)
    !  #[

    TYPE(WorkingDataType), intent(out) :: WorkingData ! input/output
    integer, intent(out) :: error_flag
    
    ! local variable
    integer :: i

    call Delete_L1B_File_Level_Data(WorkingData%L1B_File_Level_Data, &
                                    error_flag)

    if (associated(WorkingData%AMD_InputScreening)) then
       deallocate(WorkingData%AMD_InputScreening)
       nullify(WorkingData%AMD_InputScreening)
    end if
    WorkingData%nr_of_AMD_profiles = 0

    if (associated(WorkingData%Meas_Level_Data)) then
       deallocate(WorkingData%Meas_Level_Data)
       nullify(WorkingData%Meas_Level_Data)
    end if
    WorkingData%total_nr_of_meas_in_L1B_file = 0

    if (associated(WorkingData%Mie_Group_Results)) then
       do i =1,size(WorkingData%Mie_Group_Results)
          call DeleteMieGroupResults(WorkingData%Mie_Group_Results(i))
       end do
       deallocate(WorkingData%Mie_Group_Results)
       nullify(WorkingData%Mie_Group_Results)
    end if
    WorkingData%nr_of_Mie_groups = 0

    if (associated(WorkingData%Rayleigh_Group_Results)) then
       do i =1,size(WorkingData%Rayleigh_Group_Results)
          call DeleteRaylGroupResults(WorkingData%Rayleigh_Group_Results(i))
       end do
       deallocate(WorkingData%Rayleigh_Group_Results)
       nullify(WorkingData%Rayleigh_Group_Results)
    end if
    WorkingData%nr_of_Rayleigh_groups = 0

  END subroutine DeleteWorkingData
  !  #]
  subroutine PrintWorkingData(WorkingData,prefix,PrintAll,error_flag)
    !  #[
    TYPE(WorkingDataType), intent(in)  :: WorkingData ! input
    character(len=*),      intent(in)  :: prefix     ! input
    logical,               intent(in)  :: PrintAll   ! input
    integer,               intent(out) :: error_flag ! output

    call AsciiWriteWorkingData(WorkingData,fileunit_stdout,prefix,&
                               PrintAll,error_flag)

  end subroutine PrintWorkingData
    !  #]
  subroutine AsciiWriteWorkingData(WorkingData,fileunit,prefix,&
                                   PrintAll,error_flag)
    !  #[

    TYPE(WorkingDataType), intent(in)  :: WorkingData ! input
    integer,               intent(in)  :: fileunit    ! input
    character(len=*),      intent(in)  :: prefix      ! input
    logical,               intent(in)  :: PrintAll    ! input
    integer,               intent(out) :: error_flag  ! output

    ! local variables
    integer                        :: i,s,step
    character(len=35)              :: str_Integer
    character(len=6)               :: str_cntr
    !character(len=maxlen_FAdoxy_full) :: str_FAdoxy

    error_flag = no_error

    call AsciiWrite_L1B_File_Level_Data(&
         WorkingData%L1B_File_Level_Data, fileunit, &
         trim(prefix)//"%L1B_File_Level_Data", PrintAll, error_flag)

    write(str_Integer,*,err=996) WorkingData%nr_of_AMD_profiles
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_of_AMD_profiles              = "//&
         trim(adjustl(str_Integer))

    if (associated(WorkingData%AMD_InputScreening)) then
       s=size(WorkingData%AMD_InputScreening)
       IF (PrintAll .or. (s .le. 1)) THEN
          step=1
       ELSE
          step = s - 1
       END IF
       DO i=1,s,step
          write(str_cntr,"(i6.6)",err=998) i
          call AsciiWrite_AMD_InputScreening(&
               WorkingData%AMD_InputScreening(i), fileunit, &
               trim(prefix)//"%AMD_InputScreening("//trim(str_cntr)//")",&
               error_flag)
          IF (error_flag .ne. no_error) goto 999
       END DO
    else
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "%AMD_InputScreening(:) [seems not associated]"
    end if

    write(str_Integer,*,err=997) WorkingData%total_nr_of_meas_in_L1B_file
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_of_measurements              = "//&
         trim(adjustl(str_Integer))

    IF (associated(WorkingData%Meas_Level_Data)) THEN
       s=size(WorkingData%Meas_Level_Data)
       IF (PrintAll .or. (s .le. 1)) THEN
          step=1
       ELSE
          step = s - 1
       END IF
       DO i=1,s,step
          write(str_cntr,"(i6.6)",err=998) i
          call AsciiWriteMeasLevelData(&
               WorkingData%Meas_Level_Data(i), fileunit, &
               trim(prefix)//"%Meas_Level_Data("//trim(str_cntr)//")",&
               PrintAll,error_flag)
          IF (error_flag .ne. no_error) goto 999
       END DO
    ELSE
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "%Meas_Level_Data(:) [seems not associated]"
    END IF

    write(str_Integer,*,err=997) WorkingData%nr_of_Mie_groups
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_of_Mie_groups = "//&
         trim(adjustl(str_Integer))

    IF (associated(WorkingData%Mie_Group_Results)) THEN
       s=size(WorkingData%Mie_Group_Results)
       IF (PrintAll .or. (s .le. 1)) THEN
          step=1
       ELSE
          step = s - 1
       END IF
       DO i=1,s,step
          write(str_cntr,"(i6.6)",err=998) i
          call AsciiWriteMieGroupResults(&
               WorkingData%Mie_Group_Results(i), fileunit, &
               trim(prefix)//"%Mie_Group_Results("//trim(str_cntr)//")",&
               PrintAll,error_flag)
          IF (error_flag .ne. no_error) goto 999
       END DO
    ELSE
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "%Mie_Group_Results(:) [seems not associated]"
    END IF

    write(str_Integer,*,err=997) WorkingData%nr_of_Rayleigh_groups
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%nr_of_Rayleigh_groups = "//&
         trim(adjustl(str_Integer))

    IF (associated(WorkingData%Rayleigh_Group_Results)) THEN
       s=size(WorkingData%Rayleigh_Group_Results)
       IF (PrintAll .or. (s .le. 1)) THEN
          step=1
       ELSE
          step = s - 1
       END IF
       DO i=1,s,step
          write(str_cntr,"(i6.6)",err=998) i
          call AsciiWriteRaylGroupResults(&
               WorkingData%Rayleigh_Group_Results(i), fileunit, &
               trim(prefix)//"%Rayleigh_Group_Results("//trim(str_cntr)//")",&
               PrintAll,error_flag)
          IF (error_flag .ne. no_error) goto 999
       END DO
    ELSE
       write(fileunit,"(a)",err=999) trim(prefix)//&
            "%Rayleigh_Group_Results(:) [seems not associated]"
    END IF

    write(str_Integer,*,err=997) WorkingData%last_used_mie_group_result_id
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%last_used_mie_group_result_id = "//&
         trim(adjustl(str_Integer))

    write(str_Integer,*,err=997) WorkingData%last_used_rayl_group_result_id
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%last_used_rayl_group_result_id = "//&
         trim(adjustl(str_Integer))

    write(str_Integer,*,err=997) WorkingData%last_used_mie_wind_result_id
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%last_used_mie_wind_result_id = "//&
         trim(adjustl(str_Integer))

    write(str_Integer,*,err=997) WorkingData%last_used_rayl_wind_result_id
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%last_used_rayl_wind_result_id = "//&
         trim(adjustl(str_Integer))

    write(str_Integer,*,err=997) WorkingData%last_used_mie_profile_id
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%last_used_mie_profile_id = "//&
         trim(adjustl(str_Integer))

    write(str_Integer,*,err=997) WorkingData%last_used_rayl_profile_id
    write(fileunit,"(a)",err=999) &
         trim(prefix)//"%last_used_rayl_profile_id = "//&
         trim(adjustl(str_Integer))

    return

996 print *,"conversion error in AsciiWriteWorkingData:"
    print *,"could not convert the integer ",&
         WorkingData%nr_of_AMD_profiles," to a string .."
    error_flag = error_writing_file
    return

997 print *,"conversion error in AsciiWriteWorkingData:"
    print *,"could not convert a default integer to a string"
    error_flag = error_writing_file
    return

998 print *,"conversion error in AsciiWriteWorkingData:"
    print *,"could not convert the counter ",i," to a string .."
    error_flag = error_writing_file
    return

999 print *,"ERROR in AsciiWriteWorkingData"
    print *,"error while writing to outputfile with fileunit: ",fileunit
    error_flag = error_writing_file
    return

  end subroutine AsciiWriteWorkingData
    !  #]
  subroutine custom_write(txt,fileunit,log_write,error_flag)
    !  #[
    ! writes to plain text file or logfile, depending on log_write switch
    character(len=*), intent(in)  :: txt         ! input
    integer,          intent(in)  :: fileunit    ! input
    logical,          intent(in)  :: log_write   ! input
    integer,          intent(out) :: error_flag  ! output

    error_flag = no_error
    if (log_write) then
       ! add a dot to disable the adjustl call in logmsg
       ! which destroys the table layout
       call logmsg(log_debug,'.'//txt)
    else
       write(fileunit,"(a)",err=999) txt
    end if

    return

999 call logmsg(log_error,"ERROR in custom_write: "//&
         "error while writing to outputfile: "//trim(get_filename(fileunit)))
    error_flag = error_writing_file
    return

  end subroutine custom_write
    !  #]
  subroutine AsciiWrite_WhichL2BObs_Map(WorkingData,fileunit,&
                                        channel,log_write,error_flag)
    !  #[
    TYPE(WorkingDataType), intent(in)  :: WorkingData ! input
    integer,               intent(in)  :: fileunit    ! input
    integer,               intent(in)  :: channel     ! input
    logical,               intent(in)  :: log_write   ! input
    integer,               intent(out) :: error_flag  ! output

    ! local variables
    character(len=1), dimension(:), pointer :: BinRowString
    character(len=1), dimension(:), pointer :: MeasString1
    character(len=1), dimension(:), pointer :: MeasString2
    character(len=1), dimension(:), pointer :: MeasString3
    character(len=1), dimension(:), pointer :: MeasString4
    character(len=1) :: c
    character(len=2) :: str_cntr
    integer          :: r,m
    integer          :: a100, a10, a1
    integer          :: N_Meas, AllocStatus

    ! init
    error_flag = no_error

    ! print the map in 2 dimensional layout
    
    ! allocate
    N_Meas = size(WorkingData%Meas_Level_Data)
    allocate(BinRowString(N_Meas), &
             MeasString1(N_Meas), MeasString2(N_Meas), &
             MeasString3(N_Meas), MeasString4(N_Meas), &
             stat=AllocStatus)
    if (AllocStatus .ne. 0) then
       error_flag = error_allocate
       return
    end if

    ! init
    BinRowString(:)=' '
    MeasString1(:)=' '
    MeasString2(:)=' '
    MeasString3(:)=' '
    
    DO m=1,N_Meas
       a100 = m/100
       write(MeasString1(m),"(i1)",err=998) a100
       a10 = (m-100*a100)/10
       write(MeasString2(m),"(i1)",err=998) a10
       a1 = (m-100*a100-10*a10)
       write(MeasString3(m),"(i1)",err=998) a1
       write(MeasString4(m),"(a1)",err=998) '-'
    END DO

    call custom_write('       '//chararray2string(MeasString4(1:N_Meas)),&
                      fileunit,log_write,error_flag)
    call custom_write('Meas:  '//chararray2string(MeasString1(1:N_Meas)),&
                      fileunit,log_write,error_flag)
    call custom_write('       '//chararray2string(MeasString2(1:N_Meas)),&
                      fileunit,log_write,error_flag)
    call custom_write('       '//chararray2string(MeasString3(1:N_Meas)),&
                      fileunit,log_write,error_flag)
    call custom_write('       '//chararray2string(MeasString4(1:N_Meas)),&
                      fileunit,log_write,error_flag)
    
    DO r=1,N_Range_Gates
       DO m=1,N_Meas
          if (channel .eq. Mie_Channel) then
             c = MieRangeGate_WhichL2BObs2Char(WorkingData,m,r)
          else
             c = RaylRangeGate_WhichL2BObs2Char(WorkingData,m,r)
          end if
          BinRowString(m) = c
       END DO

       write(str_cntr,"(i2)",err=999) r
       call custom_write('bin '//trim(str_cntr)//':'//&
                         chararray2string(BinRowString(1:N_Meas)),&
                         fileunit,log_write,error_flag)
    END DO
       
    call custom_write('       '//chararray2string(MeasString4(1:N_Meas)),&
                      fileunit,log_write,error_flag)
    call custom_write('Meas:  '//chararray2string(MeasString1(1:N_Meas)),&
                      fileunit,log_write,error_flag)
    call custom_write('       '//chararray2string(MeasString2(1:N_Meas)),&
                      fileunit,log_write,error_flag)
    call custom_write('       '//chararray2string(MeasString3(1:N_Meas)),&
                      fileunit,log_write,error_flag)
    call custom_write('       '//chararray2string(MeasString4(1:N_Meas)),&
                      fileunit,log_write,error_flag)

    ! deallocate
    deallocate(BinRowString, MeasString1, MeasString2, &
               MeasString3, MeasString4)

    return

998 call logmsg(log_error,"conversion error in AsciiWrite_WhichL2BObs_Map: "//&
         "could not write data to the MeasString variable ...")
    error_flag = error_writing_file
    return

999 call logmsg(log_error,"conversion error in AsciiWrite_WhichL2BObs_Map: "//&
         "could not write integer r to the str_cntr variable ...")
    error_flag = error_writing_file
    return

  end subroutine AsciiWrite_WhichL2BObs_Map
    !  #]
  !---------------------------------------------
  ! a small routines which can be used for determining
  ! lat-lon and DateTime ranges for all processed data
  ! (needed for filling the L2B FH and SPH)
  subroutine DetermineLatLonDateTimeRanges(WorkingData, &
                  lat_start, lat_stop, lon_start, lon_stop, &
                  DateTimeStart, DateTimeStop, error_flag)
    !  #[
    TYPE(WorkingDataType), intent(in)  :: WorkingData ! input
    real(FAdoxy),          intent(out) :: lat_start     ! output
    real(FAdoxy),          intent(out) :: lat_stop      ! output
    real(FAdoxy),          intent(out) :: lon_start     ! output
    real(FAdoxy),          intent(out) :: lon_stop      ! output
    type(DateTimeType),    intent(out) :: DateTimeStart ! output
    type(DateTimeType),    intent(out) :: DateTimeStop  ! output
    integer,               intent(out) :: error_flag    ! output

    ! local variable
    integer :: N

    error_flag = no_error

    N = size(WorkingData%Meas_Level_Data)

    lat_start = WorkingData%Meas_Level_Data(1)%&
                      copied_BRC_level_data%lat_of_DEM_intersection
    lon_start = WorkingData%Meas_Level_Data(1)%&
                      copied_BRC_level_data%lon_of_DEM_intersection

    lat_stop = WorkingData%Meas_Level_Data(N)%&
                      copied_BRC_level_data%lat_of_DEM_intersection
    lon_stop = WorkingData%Meas_Level_Data(N)%&
                      copied_BRC_level_data%lon_of_DEM_intersection

    DateTimeStart = WorkingData%Meas_Level_Data(1)%meas_centroid_datetime
    DateTimeStop  = WorkingData%Meas_Level_Data(N)%meas_centroid_datetime

    ! sanity check
    if (DateTime_1_after_or_eq_2(DateTimeStart,DateTimeStop)) then
       call logmsg(log_error, "ERROR in DetermineLatLonDateTimeRanges: "//&
            "order of datetime fields for first and last measurement seems "//&
            "wrong! Please debug your code ...")
       error_flag = error_programming
       return
    end if
         
  end subroutine DetermineLatLonDateTimeRanges
    !  #]
  !---------------------------------------------
  ! routines to construct test strings for printing
  !---------------------------------------------
  function Count_Nr_Points_On_Level(WorkingData,channel,class,group_nr,bin_nr) &
                                    result(nr_of_points)
    !  #[ 
    TYPE(WorkingDataType), intent(in) :: WorkingData  ! input
    integer,               intent(in) :: channel      ! input
    integer,               intent(in) :: class        ! input
    integer,               intent(in) :: group_nr     ! input
    integer,               intent(in) :: bin_nr       ! input
    integer                           :: nr_of_points ! result
 
    ! local variables
    integer :: m,m1,m2

    ! the counts are not stored as such, so use a little loop 
    ! to construct the numbers
    nr_of_points = 0
    m1=0
    m2=0
    if (channel .eq. Mie_Channel) then
       m1 = WorkingData%Mie_Group_Results(group_nr)%first_meas
       m2 = WorkingData%Mie_Group_Results(group_nr)%last_meas
    end if
    if (channel .eq. Rayleigh_channel) then
       m1 = WorkingData%Rayleigh_Group_Results(group_nr)%first_meas
       m2 = WorkingData%Rayleigh_Group_Results(group_nr)%last_meas
    end if

    if ( (m1 .lt. 1) .or. &
         (m2 .lt. 1) .or. &
         (m1 .gt. size(WorkingData%Meas_Level_Data)) .or. &
         (m2 .gt. size(WorkingData%Meas_Level_Data))      ) then
       print *,"ERROR: invalid values for first_meas, last_meas!"
       print *,"first_meas = ",m1
       print *,"lasst_meas = ",m2
       print *,"They should be in the range: 1,",&
            size(WorkingData%Meas_Level_Data)
       print *,"It seems your workingdata is not properly filled!"
       print *,"Probably this is a programming error in one of our"
       print *,"test programs..."
       !error_flag = error_programming
       !return
       ! error_flag is not available in functions, so signal by returning -1
       nr_of_points = -1
       return
    end if

    do m=m1,m2
       ! count the nr of rangebins on this level that contributed
       ! to the requested observation type
       if (channel .eq. Mie_Channel) then
          if (WorkingData%Meas_Level_Data(m)%MieMeas%&
               RangeGate(bin_nr)%class .eq. class) &
               nr_of_points = nr_of_points + 1
       end if
       if (channel .eq. Rayleigh_channel) then
          if (WorkingData%Meas_Level_Data(m)%RayleighMeas%&
               RangeGate(bin_nr)%class .eq. class) &
               nr_of_points = nr_of_points + 1
       end if
    end do

  end function Count_Nr_Points_On_Level
  !  #]
  function get_Mie_nr_of_cloud_points(WorkingData,group_nr,r) result(n)
    !  #[
    TYPE(WorkingDataType), intent(in)  :: WorkingData ! input
    integer, intent(in) :: group_nr ! input
    integer, intent(in) :: r ! input
    integer             :: n ! result

    n = Count_Nr_Points_On_Level(WorkingData,Mie_Channel,&
                                 classified_as_cloud,group_nr,r) 
    
  end function get_Mie_nr_of_cloud_points
    !  #]
  function get_Mie_nr_of_clear_points(WorkingData,group_nr,r) result(n)
    !  #[
    TYPE(WorkingDataType), intent(in)  :: WorkingData ! input
    integer, intent(in) :: group_nr ! input
    integer, intent(in) :: r ! input
    integer             :: n ! result

    n = Count_Nr_Points_On_Level(WorkingData,Mie_Channel,&
                                 classified_as_no_cloud,group_nr,r) 
    
  end function get_Mie_nr_of_clear_points
    !  #]
  function get_Mie_nr_of_missing_points(WorkingData,group_nr,r) result(n)
    !  #[
    TYPE(WorkingDataType), intent(in)  :: WorkingData ! input
    integer, intent(in) :: group_nr ! input
    integer, intent(in) :: r ! input
    integer             :: n ! result

    ! local variables
    integer :: n1,n2,m1,m2

    n1 = get_Mie_nr_of_cloud_points(WorkingData,group_nr,r)
    n2 = get_Mie_nr_of_clear_points(WorkingData,group_nr,r)
    m1 = WorkingData%Mie_Group_Results(group_nr)%first_meas
    m2 = WorkingData%Mie_Group_Results(group_nr)%last_meas

    n = m2-m1+1-n1-n2

  end function get_Mie_nr_of_missing_points
    !  #]
  function get_Rayl_nr_of_cloud_points(WorkingData,group_nr,r) result(n)
    !  #[
    TYPE(WorkingDataType), intent(in)  :: WorkingData ! input
    integer, intent(in) :: group_nr ! input
    integer, intent(in) :: r ! input
    integer             :: n ! result

    n = Count_Nr_Points_On_Level(WorkingData,Rayleigh_Channel,&
                                 classified_as_cloud,group_nr,r) 
    
  end function get_Rayl_nr_of_cloud_points
    !  #]
  function get_Rayl_nr_of_clear_points(WorkingData,group_nr,r) result(n)
    !  #[
    TYPE(WorkingDataType), intent(in)  :: WorkingData ! input
    integer, intent(in) :: group_nr ! input
    integer, intent(in) :: r ! input
    integer             :: n ! result

    n = Count_Nr_Points_On_Level(WorkingData,Rayleigh_Channel,&
                                 classified_as_no_cloud,group_nr,r) 
    
  end function get_Rayl_nr_of_clear_points
    !  #]
  function get_Rayl_nr_of_missing_points(WorkingData,group_nr,r) result(n)
    !  #[
    TYPE(WorkingDataType), intent(in)  :: WorkingData ! input
    integer, intent(in) :: group_nr ! input
    integer, intent(in) :: r ! input
    integer             :: n ! result

    ! local variables
    integer :: n1,n2,m1,m2

    n1 = get_Rayl_nr_of_cloud_points(WorkingData,group_nr,r)
    n2 = get_Rayl_nr_of_clear_points(WorkingData,group_nr,r)
    m1 = WorkingData%Rayleigh_Group_Results(group_nr)%first_meas
    m2 = WorkingData%Rayleigh_Group_Results(group_nr)%last_meas
 
    n = m2-m1+1-n1-n2

  end function get_Rayl_nr_of_missing_points
    !  #]
  !---------------------------------------------
end module Working_DataStructure
